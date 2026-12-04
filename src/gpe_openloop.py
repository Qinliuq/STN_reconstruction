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
                 phase_sd_rad=0.0, episode_rate_hz=0.0, episode_mean_s=0.0, episode_min_s=0.0, **kw):
        for k in ('stn_to_gpe_gain', 'gpe_baseline_hz', 'beta_modulation', 'burst_rate_hz', 'burst_duration_s'):
            if k in kw:
                raise ValueError(f'{k} is not used by the open-loop GPe (gpe_openloop.py)')
        if not 0 <= locked_fraction <= 1 or not 0 <= beta_depth <= 1:
            raise ValueError('locked_fraction and beta_depth must be in [0, 1]')
        if episode_rate_hz > 0 and not 0 <= episode_min_s < episode_mean_s < 1 / episode_rate_hz:
            raise ValueError('need episode_min_s < episode_mean_s < 1 / episode_rate_hz')
        # v3 connectivity with the feedback gain at 0 and no v3 beta; the rate stays at rate_hz exactly
        super().__init__(n_stn, dt_s, stn_axis, gpe_baseline_hz=rate_hz, stn_to_gpe_gain=0.0, beta_modulation=0.0,
                         beta_floor=0.0, burst_rate_hz=0.0, burst_duration_s=0.0, **kw)
        self.open_rate_hz = float(rate_hz)
        self.beta_hz = beta_hz
        self.beta_depth_ol = beta_depth
        # independent stream for everything open-loop specific, so the v3 connectivity draws are untouched
        self.rng_ol = np.random.default_rng([kw.get('seed', 1), 4])
        self.locked = [self.rng_ol.random(len(t)) < locked_fraction for t in self.targets_by_gpe_group]
        self.psi = [self.rng_ol.normal(0.0, phase_sd_rad, len(t)) for t in self.targets_by_gpe_group]
        self.n_trains = int(sum(len(t) for t in self.targets_by_gpe_group))
        self.n_locked = int(sum(l.sum() for l in self.locked))
        self.episode_rate_hz, self.episode_mean_s, self.episode_min_s = episode_rate_hz, episode_mean_s, episode_min_s
        self.onset_prob = 0.0
        if episode_rate_hz > 0 and beta_depth > 0 and locked_fraction > 0:
            hazard = 1.0 / (1.0 / episode_rate_hz - episode_mean_s)
            self.onset_prob = 1.0 - np.exp(-hazard * dt_s)
        self.steps_left = 0
        self.phi_ep = 0.0
        self.beta_phase = np.zeros(self.n_groups)  # common phase reference (logged by stn_inputs.GPeFeedback)
        self.in_burst = False
        self.episodes = []  # (start step, length in steps)

    def step(self, stn_spiked_ids):
        if self.steps_left == 0 and self.onset_prob > 0 and self.rng_ol.random() < self.onset_prob:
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
