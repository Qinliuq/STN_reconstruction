"""Open-loop (hard-coded) GPe->STN input: cfg.input_version 4, configuration F (src/configs.py).

Premise: parkinsonian beta originates upstream (striatum-GPe loop) and reaches the STN through the prototypic GPe
(GP-TI) neurons, so the GPe drive is imposed and the STN does not feed back (no STN->GPe coupling at all).

Connectivity is that of gpe_feedback_v3 (same groups, same Gaussian group->cell connections, same draws, so the
coverage normalisation F2 of configuration E applies unchanged). Each group->cell connection is treated as one GP-TI
neuron's spike train: an inhomogeneous Poisson process drawn independently per connection.

  healthy       independent homogeneous Poisson trains at rate_hz (no beta, no episodes).
  parkinsonian  rate_hz lower; during beta episodes a fraction locked_fraction of the trains (fixed per connection) is
                rate-modulated, rate_hz * (1 + beta_depth * cos(2 pi beta_hz t + phi_ep + psi_k)), with a common phase
                phi_ep drawn anew at each episode onset and a fixed per-train phase offset psi_k ~ N(0, phase_sd_rad).
                Unlocked trains stay homogeneous Poisson. The modulation keeps the mean rate.
                Episodes: durations min + Exp(mean - min); onsets as a Poisson process outside episodes with the hazard
                that gives episode_rate_hz episodes per second of recording (1/hazard = 1/episode_rate - mean duration).
No spatial topography: every train has the same parameters, wherever it projects.

Configuration F2 options (both off by default = configuration F, bit-identical):
  n_trains  every STN cell receives exactly n_trains independent GP-TI trains (convergence from data, Baufreton et al.
            2009; results/gpe_openloop_F2/parameters.md) instead of the ~3 v3 group connections. The v3 connections are
            still drawn (same draws) and exposed as reference_inputs_per_stn, so stn_inputs.GPeFeedback keeps each
            cell's total GPe weight (rate x trains x unitary weight) equal to configuration F's: unitary weight x n_F / n.
  duty      'episodes' (F: Poisson episodes) or 'sustained' (beta 100 % of the time: back-to-back phase segments with
            the episode duration distribution and a new common phase in each, i.e. F's phase dynamics at 100 % duty).
Parameter values and sources: STATES below and results/gpe_openloop/parameters.md.
"""

from __future__ import annotations

import numpy as np

import gpe_feedback_v3

# Values marked PROPOSED are not given by the sources and await review (results/gpe_openloop/parameters.md).
STATES = {
    "healthy": dict(
        rate_hz=33.7,          # pooled control GP rate, cortical activation (Mallet 2008b; control GP-TI rate not reported), chosen 2026-12-03
        locked_fraction=0.0,   # independent Poisson (control: 0.6 % of GP pairs beta-coherent, Mallet 2008b)
        synapse_scale=1.0,
    ),
    "parkinsonian": dict(
        rate_hz=14.1,          # lesioned GP-TI during beta oscillations, 14.1 +- 0.5 Hz (Mallet 2008b, Fig 6)
        locked_fraction=0.82,  # 44.2 % beta-coherent GP pairs (Mallet 2008b) reproduced with 0.5-1 s segments (range 0.70-1.0), coherence_calib
        beta_depth=1.0,        # not reported numerically; required by 44.2 % coherent pairs (depth 0.5 gives <= 6 % at any f), coherence_calib
        beta_hz=20.5,          # cortical beta peak in lesioned rats, 20.5 +- 0.4 Hz (Mallet 2008b, n = 11 rats)
        phase_sd_rad=0.94,     # GP-TI preferred phase 37 +- 7 deg (mean +- SEM, n = 59; Mallet 2008b): SD = 7 deg x sqrt(59)
        episode_rate_hz=0.70,  # STN-LFP beta bursts OFF levodopa, 0.70 +- 0.03 /s (Tinkhauser et al. 2017)
        episode_mean_s=0.406,  # mean burst duration OFF, 0.406 +- 0.030 s (Tinkhauser et al. 2017)
        episode_min_s=0.10,    # bursts shorter than 0.1 s not counted (Tinkhauser et al. 2017)
        synapse_scale=1.45,    # GPe->STN mIPSC frequency x amplitude, x1.42-1.47 (Chu et al. 2015)
    ),
}


class GPeInputGenerator(gpe_feedback_v3.GPeInputGenerator):
    """Hard-coded GP-TI trains on the v3 connectivity; no STN feedback."""

    def __init__(self, n_stn, dt_s, stn_axis, rate_hz=33.7, locked_fraction=0.0, beta_depth=0.0, beta_hz=20.5,
                 phase_sd_rad=0.0, episode_rate_hz=0.0, episode_mean_s=0.0, episode_min_s=0.0, n_trains=None,
                 duty='episodes', pause_deg=0.0, fb_gain=0.0, fb_ref_hz=13.0, fb_tau_s=0.020, **kw):
        for k in ('stn_to_gpe_gain', 'gpe_baseline_hz', 'beta_modulation', 'burst_rate_hz', 'burst_duration_s'):
            if k in kw:
                raise ValueError(f'{k} is not used by the open-loop GPe (gpe_openloop.py)')
        if not 0 <= locked_fraction <= 1 or not 0 <= beta_depth <= 1:
            raise ValueError('locked_fraction and beta_depth must be in [0, 1]')
        if episode_rate_hz > 0 and not 0 <= episode_min_s < episode_mean_s < 1 / episode_rate_hz:
            raise ValueError('need episode_min_s < episode_mean_s < 1 / episode_rate_hz')
        if duty not in ('episodes', 'sustained'):
            raise ValueError("duty must be 'episodes' or 'sustained'")
        if duty == 'sustained' and not 0 <= episode_min_s < episode_mean_s:
            raise ValueError('sustained duty needs episode_min_s < episode_mean_s (segment durations)')
        # v3 connectivity with the feedback gain at 0 and no v3 beta; the rate stays at rate_hz exactly
        super().__init__(n_stn, dt_s, stn_axis, gpe_baseline_hz=rate_hz, stn_to_gpe_gain=0.0, beta_modulation=0.0,
                         beta_floor=0.0, burst_rate_hz=0.0, burst_duration_s=0.0, **kw)
        self.open_rate_hz = float(rate_hz)
        self.beta_hz = beta_hz
        self.beta_depth_ol = beta_depth
        # independent stream for everything open-loop specific, so the v3 connectivity draws are untouched
        self.rng_ol = np.random.default_rng([kw.get('seed', 1), 4])
        self.reference_inputs_per_stn = np.asarray(self.inputs_per_stn, dtype=float).copy()  # F's train count per cell
        self.n_trains_per_cell = n_trains
        if n_trains is not None:  # F2: exactly n_trains trains per cell; train j of every cell is "group" j (bookkeeping only)
            n_trains = int(n_trains)
            if n_trains < 1:
                raise ValueError('n_trains must be >= 1')
            self.targets_by_gpe_group = [np.arange(n_stn, dtype=np.int32) for _ in range(n_trains)]
            self.inputs_per_stn = np.full(n_stn, n_trains)
        self.locked = [self.rng_ol.random(len(t)) < locked_fraction for t in self.targets_by_gpe_group]
        self.psi = [self.rng_ol.normal(0.0, phase_sd_rad, len(t)) for t in self.targets_by_gpe_group]
        self.duty = duty
        if n_trains is not None:  # vectorised step (trains x cells)
            self.locked_m = np.array(self.locked)
            self.psi_m = np.array(self.psi)
        self.n_trains = int(sum(len(t) for t in self.targets_by_gpe_group))
        self.n_locked = int(sum(l.sum() for l in self.locked))
        self.episode_rate_hz, self.episode_mean_s, self.episode_min_s = episode_rate_hz, episode_mean_s, episode_min_s
        self.onset_prob = 0.0
        if duty == 'sustained' and beta_depth > 0 and locked_fraction > 0:
            self.onset_prob = 1.0  # a new phase segment starts as soon as the previous one ends
        elif episode_rate_hz > 0 and beta_depth > 0 and locked_fraction > 0:
            hazard = 1.0 / (1.0 / episode_rate_hz - episode_mean_s)
            self.onset_prob = 1.0 - np.exp(-hazard * dt_s)
        self.steps_left = 0
        self.phi_ep = 0.0
        self.beta_phase = np.zeros(self.n_groups)  # common phase reference (logged by stn_inputs.GPeFeedback)
        self.in_burst = False
        self.episodes = []  # (start step, length in steps)
        # pause structure (results/pd_direction, step 2; off at 0): during beta, a locked train is silent for pause_deg
        # of each beta cycle, centred on the phase where the sinusoidal modulation has its minimum, and fires at
        # rate / (1 - pause_deg/360) for the rest, so its mean rate is kept (replaces the sinusoid; needs n_trains)
        if not 0 <= pause_deg < 360:
            raise ValueError('pause_deg must be in [0, 360)')
        if pause_deg > 0 and n_trains is None:
            raise ValueError('pause_deg needs n_trains (configuration F2 layout)')
        self.pause_frac = pause_deg / 360.0
        # STN -> GPe feedback (results/pd_direction, step 4; off at 0): every GP-TI train's rate is
        # rate_hz + fb_gain x (delayed STN population rate - fb_ref_hz), low-pass filtered with fb_tau_s, clipped at 0;
        # delay = the v3 feedback_delay_s. Global (no topography: the F2 trains have none). Needs n_trains
        if fb_gain and n_trains is None:
            raise ValueError('fb_gain needs n_trains (configuration F2 layout)')
        self.fb_gain, self.fb_ref_hz, self.fb_tau_s = float(fb_gain), float(fb_ref_hz), float(fb_tau_s)
        self.fb_rate_hz = float(rate_hz)
        self.fb_hist = np.full(self.delay_steps + 1, self.fb_ref_hz)
        self.fb_log = []

    def step(self, stn_spiked_ids):
        if self.steps_left == 0 and self.onset_prob > 0 and (self.onset_prob >= 1.0 or self.rng_ol.random() < self.onset_prob):
            dur = self.episode_min_s + self.rng_ol.exponential(self.episode_mean_s - self.episode_min_s)
            self.steps_left = max(1, int(round(dur / self.dt_s)))
            self.phi_ep = self.rng_ol.uniform(0, 2 * np.pi)
            self.beta_phase[:] = self.phi_ep
            self.episodes.append((self.step_index, self.steps_left))
        self.in_burst = self.steps_left > 0
        if self.in_burst:
            self.steps_left -= 1
        t = self.step_index * self.dt_s
        p0 = self.open_rate_hz * self.dt_s
        if self.fb_gain:
            ids = np.asarray(stn_spiked_ids)
            self.fb_hist[self.step_index % len(self.fb_hist)] = len(ids) / self.n_stn / self.dt_s
            delayed = self.fb_hist[(self.step_index - self.delay_steps) % len(self.fb_hist)] if self.step_index >= self.delay_steps else self.fb_ref_hz
            target = max(0.0, self.open_rate_hz + self.fb_gain * (delayed - self.fb_ref_hz))
            self.fb_rate_hz += (1.0 - np.exp(-self.dt_s / self.fb_tau_s)) * (target - self.fb_rate_hz)
            self.fb_log.append(self.fb_rate_hz)
            p0 = self.fb_rate_hz * self.dt_s
        if self.n_trains_per_cell is not None:
            if self.in_burst and self.pause_frac > 0:
                th = 2 * np.pi * self.beta_hz * t + self.phi_ep + self.psi_m
                inPause = np.cos(th) < -np.cos(np.pi * self.pause_frac)
                lam = np.where(self.locked_m, np.where(inPause, 0.0, p0 / (1.0 - self.pause_frac)), p0)
            elif self.in_burst:
                lam = np.where(self.locked_m, p0 * (1.0 + self.beta_depth_ol * np.cos(2 * np.pi * self.beta_hz * t + self.phi_ep + self.psi_m)), p0)
            else:
                lam = np.full(self.locked_m.shape, p0)
            countsTC = self.rng.poisson(lam)  # arrivals per (train, cell)
            self.last_counts_tc = countsTC   # read by stn_inputs for per-connection synapses (cfg.gpe_per_train)
            counts = countsTC.sum(axis=0)    # arrivals per cell (trains summed)
            self.emitted_rate_hz = np.full(self.n_groups, p0 / self.dt_s)
            self.rate_hz = self.emitted_rate_hz
            self.step_index += 1
            return np.repeat(np.arange(self.n_stn, dtype=np.int32), counts)
        chunks = []
        for g, targets in enumerate(self.targets_by_gpe_group):
            if self.in_burst:
                lam = np.where(self.locked[g], p0 * (1.0 + self.beta_depth_ol * np.cos(2 * np.pi * self.beta_hz * t + self.phi_ep + self.psi[g])), p0)
            else:
                lam = p0
            counts = self.rng.poisson(lam, size=len(targets))
            if np.any(counts):
                chunks.append(np.repeat(targets, counts))
        self.emitted_rate_hz = np.full(self.n_groups, self.open_rate_hz)
        self.rate_hz = self.emitted_rate_hz
        self.step_index += 1
        return np.concatenate(chunks).astype(np.int32, copy=False) if chunks else np.empty(0, dtype=np.int32)


def common_phase_schedule(n_stn, n_steps, dt_s, seed, n_trains, phase_sd_rad=0.0, locked_fraction=0.0, beta_depth=0.0,
                          beta_hz=20.5, episode_rate_hz=0.0, episode_mean_s=0.0, episode_min_s=0.0, duty='episodes', **_):
    """Replica of GPeInputGenerator's episode/common-phase draws (cfg.gpe_n_trains set), without generating spikes.

    The episode onsets, durations and common phases phi_ep use only the generator's rng_ol stream (seed [seed, 4]),
    after its per-train 'locked' and 'psi' draws, so they can be reproduced before the simulation (T3b cortical motor
    beta, src/stn_inputs.py). Returns (in_burst per step, phi_ep per step, episodes [(start step, length)], beta_hz).
    stn_inputs.GPeFeedback.save checks the episodes against the live generator."""
    if n_trains is None:
        raise ValueError('common_phase_schedule needs the F2 train layout (cfg.gpe_n_trains)')
    rng = np.random.default_rng([seed, 4])
    n_trains = int(n_trains)
    for _k in range(n_trains):
        rng.random(n_stn)
    for _k in range(n_trains):
        rng.normal(0.0, phase_sd_rad, n_stn)
    onset_prob = 0.0
    if duty == 'sustained' and beta_depth > 0 and locked_fraction > 0:
        onset_prob = 1.0
    elif episode_rate_hz > 0 and beta_depth > 0 and locked_fraction > 0:
        onset_prob = 1.0 - np.exp(-dt_s / (1.0 / episode_rate_hz - episode_mean_s))
    in_burst = np.zeros(n_steps, bool)
    phi = np.zeros(n_steps)
    episodes, left, phi_ep = [], 0, 0.0
    for k in range(n_steps):
        if left == 0 and onset_prob > 0 and (onset_prob >= 1.0 or rng.random() < onset_prob):
            dur = episode_min_s + rng.exponential(episode_mean_s - episode_min_s)
            left = max(1, int(round(dur / dt_s)))
            phi_ep = rng.uniform(0, 2 * np.pi)
            episodes.append((k, left))
        if left > 0:
            in_burst[k] = True
            left -= 1
        phi[k] = phi_ep
    return in_burst, phi, episodes, beta_hz
