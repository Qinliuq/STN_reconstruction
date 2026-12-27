from netpyne import specs

cfg = specs.SimConfig()
cfg.hParams['celsius'] = 37 # to reproduce fast bursting, set to 36 (along with other parameters described in Fig 6A)
cfg.hParams['v_init'] = -60.0
cfg.duration = 750
cfg.seeds['conn'] = 4
cfg.dt = 0.05
cfg.recordStim = True
# cfg.recordCellsSpikes = [0, 1]
cfg.recordCells = [('PVP_pop', 0), ('PVN_pop', 0)]
cfg.recordTraces = {'V_soma': {'sec':'soma', 'loc':0.5, 'var':'v'},
                    # 'gHCN': {'sec':'soma', 'loc':0.5, 'mech': 'Ih', 'var': 'gk'},
                    # 'gMaxHCN': {'sec':'soma', 'loc':0.5, 'mech': 'Ih', 'var': 'gmax_k'}
                    }
# network dimensions (um), also used by netParams.py
cfg.sizeX = 850 # 8.5 * 1e3
cfg.sizeY = 850 # 8.5 * 1e3
cfg.sizeZ = 100 # 3 * 1e3
# LFP electrodes placed along the STN (diagonal) axis
cfg.recordLFP = [[f*cfg.sizeX, f*cfg.sizeY, cfg.sizeZ/2] for f in (0.2, 0.4, 0.6, 0.8)]

# ion channel conductance scaling per cell type (relative to default values in cells/sth-data)
# PV+ "best candidate" (bursting); this combo gives burst-pause like behavior during 20Hz input: cat, cal, hcn, sk = 1.4, 0.86, 0.65, 0.9
cfg.PVP_gCaT_scale = 1.4
cfg.PVP_gCaL_scale = 0.85
cfg.PVP_gHCN_scale = 0.65
cfg.PVP_gSK_scale = 0.9
cfg.PVP_gKir_scale = 0.3 # equal in both types (mean of the earlier 0.5 / 0.1); bursting phenotype is independent of Kir (results/kir_equal_single_cell/)
cfg.PVP_gKv31_scale = 1.2 # lowest scale keeping PV+ out of depolarization block at +0.8 nA (threshold 1.1-1.15), + margin
# PV- (single-spiking)
cfg.PVN_gCaT_scale = 1.2 # tonic firing at rest (silent at <= 1.0, bursts at -0.16 nA at 1.4)
cfg.PVN_gCaL_scale = 0.8 # short rebound (1.2 gives a ~250 ms rebound plateau)
cfg.PVN_gHCN_scale = 0.6
cfg.PVN_gSK_scale = 1.0
cfg.PVN_gKir_scale = 0.3
cfg.PVN_gKv31_scale = 1.15 # same for PV- (threshold 1.05-1.1); see results/kv31_single_cell/

# STN network size: popOrder in netParams.py (number of STN cells ~ pop_order - 2 after placement rounding)
cfg.pop_order = 60
cfg.stn_stn_ref_cells = None # scale-up: keep the STN-STN in-degree of this many cells (netParams.py); None = off
cfg.pvp_placement = 'gradient' # PV+ cells concentrated around axis ~0.67 ('gradient') or spread evenly ('uniform'); tools.generate_locs
# cells per position bin (12 bins along the axis): None = the original 0.3/0.7/1/.../1/0.7/0.3 profile; or a list of 12
# positive weights (same total N; results/sweetspot S5, ventromedial-high density gradient)
cfg.cell_density = None

# STN->STN collateral excitation (uS per connection)
cfg.stn_stn_weight = 0.0002 # 0.001 gave a loop-driven 6-8 Hz bursting state that masked the input differences

# STN inputs
# input models: 1 = cortical_arrivals.py + gpe_feedback.py (beta from cortex);
# 2 = cortical_arrivals_v2.py + gpe_feedback_v2.py (GPe is the primary beta source, cortical beta a supplement)
# 3 = cortical_arrivals_v2.py + gpe_feedback_v3.py (topographic GPe-STN loops, parkinsonian beta graded along the axis)
cfg.input_version = 3
# cortex (src/cortical_arrivals.py): open-loop arrival events, generated before the simulation
cfg.ctx_state = 'healthy' # 'healthy' or 'parkinsonian' (STATES in cortical_arrivals[_v2].py)
# override fields of the state's InputParams (applied to both states), e.g. {'rate_hz': 60}. The v2 states use 1 nS per
# arrival (calibrated with input_version 2); with input_version 3 (sparse GPe input, larger network) 0.7 nS keeps
# STN rates lower and the parkinsonian beta peak robust (sweeps/topo_pd_confirm.py); 0.8 nS with the raised Kv3.1
# scales (sweeps/kv31_topo_calib.py). For v1 use {'conductance_nS': 1.0}.
cfg.ctx_overrides = {'conductance_nS': 0.8}
# topography: per-cell rate scale = intercept + slope * position along the STN axis (0..1), normalized to mean 1;
# None for uniform input. Jeon et al. Fig 7H.2 (Gria): 0.55 - 0.3x; default is the previous, exaggerated rule 0.65 - 0.5x
cfg.ctx_topography = (0.65, -0.5)
# cortical topography variants T0-T3 (src/ctx_topography.py, results/ctx_topography); None = off (cfg.ctx_topography
# applies). When set, replaces cfg.ctx_topography; rate and conductance scales are mean 1, same in healthy and PD
cfg.ctx_topo_variant = None
cfg.ctx_cells_per_assembly = 31 # STN cells sharing one cortical assembly (2000 cells / 64 assemblies in cortical_arrivals.py)
cfg.ctx_dt = 0.001 # s, time bin of the arrival generator
cfg.ctx_delay = 1 # ms, synaptic delay
cfg.ctx_seed = 1
# GPe (src/gpe_feedback.py): closed loop, stepped during the simulation with the STN spikes of the previous step
cfg.gpe_state = 'healthy' # 'healthy' or 'parkinsonian' (STATES in gpe_feedback_v2/v3.py; input_version >= 2)
cfg.gpe_dt = 0.001 # s, GPe update step
cfg.gpe_feedback_delay = 0.005 # s, total STN->GPe feedback delay (includes the one-step lag of the coupling)
cfg.gpe_conductance_nS = 1.0 # per inhibitory arrival (input_version 3; v2 used 0.5 with all-to-all GPe input); x synapse_scale of the GPe state
# per-type factor on the GPe->STN (GABA) conductance; cortical (glutamate) input is the same for both types, so this
# sets a GABA:glutamate ratio 1.13 / 0.87 = 1.3x higher in PV+ than PV-, split around 1 to keep the calibrated rates
cfg.gpe_gaba_scale = {'PVP': 1.13, 'PVN': 0.87}
cfg.gpe_syn = {'tau2': 8.0} # overrides of the GABA synapse for GPe input (netParams 'GABA' has tau2 = 15 ms, which filters out GPe beta)
# optional measured receptor profiles (off by default; results/emergent_peak, params/jeon2022_profiles.json):
# cfg.ctx_gscale = {'x': [...], 'y': [...]}: per-cell cortical conductance factor along the STN axis (mean 1)
# cfg.gpe_gscale = {'profile': {'x','y'} or None, 'type_ratio': {'PVP': r, 'PVN': r} or None, 'pv_frac_sigma': 0.1}:
#   per-cell GPe->STN conductance factor (mean 1), replaces cfg.gpe_gaba_scale; see stn_inputs.gpe_cell_scale
cfg.ctx_gscale = None
cfg.gpe_gscale = None
# cfg.pd_drive (off by default; results/drive_topography): data-derived PD drive topography, PD state only.
#   {'drive': kwargs of stn_drive_topography.drive_scaling, 'hooks': 'both' | 'gpe' | 'beta', 'depth_mean': M, 'depth_base': 0.1}
#   GPe->STN synapse scale of cell i = 1 + (synapse_scale - 1) * s(x_i) (hooks 'both' / 'gpe'; else uniform);
#   GPe group beta depth = depth_base + (M - depth_base) * s(c_g) (s = 1 for hooks 'gpe'), normalized so that the
#   connection-weighted mean depth received by the cells is M; overrides the state's graded beta depth.
cfg.pd_drive = None
# Edge / coverage bias fixes (results/edge_artefacts; all off by default = configuration D):
#   cfg.loc_grid: 'original' (cells around bins i/12, axis clipped) or 'centred' (F1: around (i + 0.5)/12, reflected)
#   cfg.gpe_coverage_norm (F2): GPe->STN per-arrival weight x 1 / (groups received), population-mean total kept
#   cfg.gpe_drive_ref (F3): e.g. {'n_groups': 12} with cfg.gpe_params {'n_gpe_groups': 48, 'home_range': [1/24, 23/24]}:
#     total GPe weight scaled to the 12-group layout's expected total at the realised positions
cfg.loc_grid = 'original'
cfg.gpe_coverage_norm = False
cfg.gpe_drive_ref = None
cfg.gpe_params = {} # other GPeInputGenerator arguments, e.g. {'n_gpe_groups': 12, 'target_probability': 0.35, 'stn_to_gpe_gain': 0.5}
cfg.gpe_n_trains = None # open-loop GPe (input_version 4) only: GP-TI trains per STN cell (None = v3 connections, configuration F); total GPe weight per cell kept (configuration F2)
cfg.save_gpe_arrivals = False # save per-cell GPe arrivals per gpe_dt step (gpe_arrival_counts in _spikes.npz; volley readout)
cfg.gpe_duty = 'episodes' # open-loop GPe only: 'episodes' (configuration F) or 'sustained' (beta 100 % of the time, configuration F2)
cfg.gpe_seed = 2

# time-varying input rates (held-out validation hooks, src/input_modulation.py); None = off (the default model).
# e.g. {'type': 'slow_osc', 'freq_hz': 1.0, 'depth': 0.9, 'duty': 0.5} for anesthesia-like cortical up/down states, or
# {'type': 'blocks', 'pre_s': 1, 'on_s': 2, 'post_s': 2, 'factor': 0.5, 't_start_s': 0.5} for a repeating stimulation protocol
cfg.ctx_rate_mod = None # multiplies the cortical arrival rate
cfg.gpe_rate_mod = None # multiplies the GPe baseline (target) rate; 'blocks' only, factor scalar or one per GPe group

# Ca2+-gated K_ATP current (mod/katp_stn.mod, Kir6.2/SUR1), uniform in all sections; 0 = not inserted.
# pdscale > 1 models its augmented expression after dopamine depletion (Shen & Johnson 2012)
cfg.katp_gbar = 0.0 # S/cm2; scalar (both types) or per type, e.g. {'PVP': 3e-5, 'PVN': 0.0}
cfg.katp_pdscale = 1.0
# K_ATP density x katp_state_scale[state]: upregulated after dopamine depletion, so absent in the healthy state.
# state = cfg.katp_state if set, else 'parkinsonian' when ctx_state and gpe_state are both parkinsonian (tools.katp_density)
cfg.katp_state_scale = {'healthy': 0.0, 'parkinsonian': 1.0}
cfg.katp_state = None
# half-activating [Ca]i (mM). The mod default (5e-4 = 0.5 uM) is far below this model's Cacum range
# (~0.1-1 uM when silent, ~30-80 uM when firing), which keeps K_ATP almost fully open in any active cell
cfg.katp_kca = 5e-4
# per-cell K_ATP densities (results/pd_state_E): None (off) or {'median': m, 'sigma': s, 'seed': k}, a lognormal shared by
# both types, stratified quantiles per type (tools.katp_cell_densities), x katp_state_scale; replaces katp_gbar when set
cfg.katp_dist = None
# PD-only factor on the cortical conductance per arrival (Chu et al. 2017; results/pd_state_E); 1.0 = unchanged
cfg.ctx_pd_gscale = 1.0
# factor on the cortical conductance per arrival in every state (arrival statistics unchanged); 1.0 = off (configuration F2c)
cfg.ctx_drive_scale = 1.0
# configuration F3 (results/gpe_openloop_F3/parameters.md); all off by default (F2c unchanged)
cfg.gpe_per_train = False   # one NetCon per (GP train, STN cell) onto mod/Exp2SynD (needs cfg.gpe_n_trains)
cfg.gpe_unitary_nS = None   # per-train peak conductance of a rested connection (x the PD synapse scale); None = current totals
cfg.gpe_std = None          # short-term depression {'U': u, 'tau_rec_ms': t}; None = none
cfg.gpe_kinetics = None     # Exp2SynD overrides {'tau1', 'tau2', 'e'}; None = the GPe GABA synapse (cfg.gpe_syn)
cfg.gpe_placement = None    # None = current (PV+ dendrites, PV- soma); dict = stn_inputs.synapse_sites spec
cfg.ctx_placement = None    # None = soma; dict = stn_inputs.synapse_sites spec
cfg.ctx_n_trains = None     # F3b: cortical trains per cell (None = one stream per cell); needs ctx_placement
cfg.ctx_unitary_nS = None   # F3b: cortical conductance per arrival with ctx_n_trains (replaces conductance_nS)
cfg.ctx_rate_scale = 1.0    # F3b: factor on the total cortical arrival rate (with ctx_n_trains)
# T3b (results/sweetspot): motor-territory cortical beta on the GPe common phase, depth d_i = D T_motor(x_i) with mean
# depth_mean, e.g. {'depth_mean': 0.2}; set in PD conditions only (stn_inputs.motor_beta_setup). None = off
cfg.ctx_motor_beta = None
# LFP proxy contacts (results/sweetspot): axis position and row label of each cfg.recordLFP contact (logging only)
cfg.lfp_contact_axis = []
cfg.lfp_contact_row = []
# LFP soft-boundary shell (results/sweetspot): PV- cells beyond both axis ends, e.g. {'width': 0.2, 'stn_input': True};
# own beta-free cortical input, tonic healthy GPe, receive-only STN -> shell excitation (stn_inputs.add_lfp_shell). None = off
cfg.lfp_shell = None

# PD components (results/pd_direction; all off by default, set in PD conditions only):
#   G3 cfg.gpe_release_scale: GPe->STN release probability U x f with the rested amplitude x f (Baufreton & Bevan 2008)
#   C1 cfg.ctx_corr {'c': c}: pairwise correlation c of a cell's cortical trains (MIP, same mean rate; with
#      cfg.ctx_motor_beta for the shared beta-phase drive); optional 'jitter_ms': SD of an independent Gaussian time
#      shift of each copied spike, wrapped at the run edges (default 0 = off; results/burst_jitter)
#   C2 cfg.ctx_syn_scale: factor on the cortical conductance per arrival (synapse loss, Chu et al. 2017)
#   pause structure cfg.gpe_pause and closed loop cfg.gpe_stn_feedback: see src/gpe_openloop.py
cfg.gpe_release_scale = 1.0
cfg.ctx_corr = None
cfg.ctx_syn_scale = 1.0

# pharmacology: factor per conductance scale applied to all STN cells, e.g. {'gKir': 0.5} = 50% Kir block;
# prefix with PVP_ / PVN_ to block in one cell type only, e.g. {'PVP_gKir': 0.5}
cfg.channel_block = {}

# network metrics (src/network_metrics.py) saved after each run to <filename>_metrics.json; computed from t >= metrics_t0 (ms)
cfg.metrics_t0 = 500
# False: save spikes / LFP only; metrics later with python src/network_metrics.py <run dir> (large MPI runs, src/parallel.py)
cfg.metrics_in_run = True

# named configuration label (src/configs.py: 'D' = these defaults, 'E' = D + F1 + F2 + T1); checked by init.py and
# written into <filename>_metrics.json. Set via configs.overrides(name) in sweep specs.
cfg.config_name = 'D'

cfg.savePickle = True
# cfg.verbose = True
tRange = [0, cfg.duration]
cfg.analysis['plotTraces'] = {'saveFig': True, 'timeRange': tRange, 'oneFigPer': 'trace'}
cfg.analysis['plot2Dnet'] = {'include': ['PVP_pop', 'PVN_pop'], 'saveFig': True, 'showConns': False}
cfg.analysis['plotRaster'] = {'saveFig': True}
cfg.analysis['plotLFP'] = {'plots': ['timeSeries',  'locations', 'PSD', 'spectrogram'], 'figSize': (7.5,13.5), 'saveFig': True}