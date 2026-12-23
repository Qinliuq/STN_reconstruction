from neuron import h
import numpy as np
import matplotlib.pyplot as plt

def set_values_from_file(cell, conductance, modifier=None, soma_scale=1.0, dend_scale=1.0):
    # use `modifier` to replicate some of paper result.
    # Using `soma_scale` and/or `dend_scale` should theoretically have the same effect, although in practice it's not always the case

    modif = f'-{modifier}' if modifier else ''
    f = open(f'cells/sth-data/cell-{conductance}{modif}', 'r')
    totval=0
    numval = 0
    for line in f:
        tree, sec, loc, val = line.strip().split(' ')
        loc = float(loc)
        val = float(val)

        if tree == '-1': # 'soma'
            hObj = cell.secs.soma.hObj
            val *= soma_scale
        else:
            hObj = getattr(cell.secs, f'dend{tree}_{sec}').hObj
            val *= dend_scale
            totval += val
            numval += 1
        setattr(hObj(loc), conductance, val)
    # print(f"Cond {conductance} avg {totval/numval} (n. {numval})")

def set_conductances(cell, cfg, overrides=None):
    # set channel conductances of a PV+ or PV- cell; per-type scales are defined in cfg.py (cfg.PVP_* / cfg.PVN_*)
    # `overrides` (e.g. {'gCaT': 1.2}) replaces individual scales for this cell only
    prefix = 'PVP' if cell.tags['cellType'] == 'PVP_cell' else 'PVN'
    # cfg.channel_block (e.g. {'gKir': 0.5}) multiplies a scale in all cells, like a drug applied to the whole STN;
    # a 'PVP_' / 'PVN_' prefixed key (e.g. {'PVP_gKir': 0.5}) blocks it in one cell type only
    block = getattr(cfg, 'channel_block', {})
    scale = lambda name: ((overrides or {}).get(name, getattr(cfg, f'{prefix}_{name}_scale'))
                          * block.get(name, 1.0) * block.get(f'{prefix}_{name}', 1.0))
    gCaT_scale = scale('gCaT')
    gCaL_scale = scale('gCaL')
    gHCN_scale = scale('gHCN')
    gSK_scale = scale('gSK')
    gKir_scale = scale('gKir')
    gKv31_scale = scale('gKv31')

    # Na
    default_gNa_soma = 1.483419823e-02
    default_gNa_dend = 1.0e-7
    cell.secs.soma.hObj.gna_Na = default_gNa_soma
    # NaL (can interchange with the Do & Bean model)
    default_gNaL_soma = 1.108670852e-05
    default_gNaL_dend = 0.81e-5
    cell.secs.soma.hObj.gna_NaL = default_gNaL_soma

    # linear conductances (loaded from files)...
    set_values_from_file(cell, "gk_KDR")
    set_values_from_file(cell, "gk_Kv31", soma_scale=gKv31_scale, dend_scale=gKv31_scale)
    set_values_from_file(cell, "gcaN_HVA")
    set_values_from_file(cell, "gk_Ih", soma_scale=gHCN_scale, dend_scale=gHCN_scale)
    set_values_from_file(cell, "gcaT_CaT", soma_scale=gCaT_scale, dend_scale=gCaT_scale)
    # set_values_from_file(cell, "gcaT_CaT", dend_scale=1.2) # modulate CaT as e.g. in Fig. 6C
    set_values_from_file(cell, "gk_sKCa", soma_scale=gSK_scale, dend_scale=gSK_scale)
    set_values_from_file(cell, "gk_Kir", soma_scale=gKir_scale, dend_scale=gKir_scale)

    # set_values_from_file(cell, "gk_sKCa", "apamin0.9") # apply apamin
    set_values_from_file(cell, "gcaL_HVA", soma_scale=gCaL_scale, dend_scale=gCaL_scale)
    # set_values_from_file(cell, "gcaL_HVA", "dl0.9") # 10% decrease in dendritic linear CaL (see Figure 6A, 8A)

def katp_density(cfg, cell_type):
    """Effective K_ATP gbar (S/cm2) for cell_type 'PVP' or 'PVN' in this run.

    cfg.katp_gbar is a scalar (both types) or a dict {'PVP': x, 'PVN': y}; it is multiplied by
    cfg.katp_state_scale[state] (dopamine-depletion dependence). state = cfg.katp_state if set, otherwise
    'parkinsonian' when both cfg.ctx_state and cfg.gpe_state are 'parkinsonian', else 'healthy'.
    """
    g = cfg.katp_gbar
    g = g.get(cell_type, 0.0) if isinstance(g, dict) else g
    state = getattr(cfg, 'katp_state', None) or \
        ('parkinsonian' if cfg.ctx_state == 'parkinsonian' and cfg.gpe_state == 'parkinsonian' else 'healthy')
    scale = getattr(cfg, 'katp_state_scale', None) or {}
    return float(g) * scale.get(state, 1.0)

def katp_state_factor(cfg):
    """cfg.katp_state_scale[state] for this run (state as in katp_density)."""
    state = getattr(cfg, 'katp_state', None) or \
        ('parkinsonian' if cfg.ctx_state == 'parkinsonian' and cfg.gpe_state == 'parkinsonian' else 'healthy')
    return (getattr(cfg, 'katp_state_scale', None) or {}).get(state, 1.0)

def katp_cell_densities(cfg, cell_type, n):
    """Per-cell K_ATP densities (S/cm2) for n cells of cell_type 'PVP' / 'PVN' from cfg.katp_dist (results/pd_state_E):
    {'median': m, 'sigma': s, 'seed': k}: lognormal with median m and log-sd s, the SAME distribution for both types.
    Stratified draw: the n quantiles (i + 0.5)/n, randomly permuted over the type's cells (rng seeded by seed and type,
    independent of the input seeds), times the state factor (katp_state_scale). Returns None if cfg.katp_dist is not set."""
    spec = getattr(cfg, 'katp_dist', None)
    if not spec:
        return None
    from scipy.stats import norm
    q = spec['median'] * np.exp(spec['sigma'] * norm.ppf((np.arange(n) + 0.5) / n))
    rng = np.random.default_rng([spec.get('seed', 1), {'PVP': 0, 'PVN': 1}[cell_type]])
    return rng.permutation(q) * katp_state_factor(cfg)

def add_katp(cellParams, gbar, pdscale=1.0, kca=5e-4, force=False):
    # insert the Ca2+-gated K_ATP current (mod/katp_stn.mod) uniformly in all sections (gbar in S/cm2);
    # skipped when gbar is 0 (unless force), so the model is unchanged by default
    if not gbar and not force:
        return
    for sec in cellParams.secs.values():
        sec['mechs']['katp_stn'] = {'gbar': gbar, 'pdscale': pdscale, 'kca': kca}

def set_ion_styles():
    for sec in h.allsec():
        sec.push()
        h.ion_style("na_ion",1,2,1,0,1)
        h.ion_style("k_ion",1,2,1,0,1)
        h.ion_style("ca_ion",3,2,1,1,1)
        h.pop_section()

def apply_CSF_Beurrier():
    print("Setting in vitro parameters based on Beurrier et al (1999)")

    h.nai0_na_ion = 15
    h.nao0_na_ion = 150

    h.ki0_k_ion = 140
    h.ko0_k_ion = 3.6

    h.cai0_ca_ion = 1e-04
    h.cao0_ca_ion = 2.4

    # # This was in original model, but seems to be not relevant
    # h.cli0_cl_ion = 4
    # h.clo0_cl_ion = 135

def apply_CSF_Bevan():
    print("Setting in vitro parameters based on Bevan & Wilson (1999)")

    h.nai0_na_ion = 15
    h.nao0_na_ion = 128.5

    h.ki0_k_ion = 140
    h.ko0_k_ion = 2.5

    h.cai0_ca_ion = 1e-04
    h.cao0_ca_ion = 2.0

    # # This was in original model, but seems to be not relevant
    # cli0_cl_ion = 4
    # clo0_cl_ion = 132.5

def generate_locs(num, pv_percent, seed=0, plot=True, pvp_placement='gradient', pvp_profile=None, grid='original',
                  bin_weights=None):
    # pvp_placement: 'gradient' = PV+ cells concentrated around axis ~0.67 (skew-normal over the 12 grids);
    # 'uniform' = PV+ cells spread in proportion to the cells per grid (same total cells per grid, only the
    # PV+ / PV- mix along the axis changes); 'profile' = PV+ share of each grid proportional to a measured local PV+
    # fraction profile pvp_profile {'x': axis positions, 'y': fraction} (e.g. Jeon et al. 2022 Fig. 7H Pvalb), same
    # cells per grid and same PV+ total; largest-remainder rounding (deterministic), positions from `seed` as before
    # grid: 'original' = cells drawn around bin centres i/12 (0..0.917; positions clipped to 0..1 later, in the axis);
    # 'centred' (fix F1, results/edge_artefacts; cfg.loc_grid) = cells drawn around (i + 0.5)/12 and x, y reflected at 0
    # and 1 instead of clipped. Cells per bin and PV+ per bin are unchanged (the placement rules still use the original
    # bin positions i/12), and the random draws are the same, so every cell moves by +1/24 (then reflected).

    from scipy.stats import skewnorm

    randGen = np.random.default_rng(seed=seed)
    #rawLocsX = randGen.uniform(0, netParams.sizeX, int(num))
    #rawLocsY = randGen.uniform(0, netParams.sizeY, int(num))

    # now we can apply any transform to the raw locations (maybe multiply with some matrix, or use any custom rule)
    # ...
    # ...
    # Total number of PV neurons
    total_points = num*pv_percent

    # Define parameters for the skew normal distribution
    n_grids = 12
    peak_grid = 9 # 8
    mean = (peak_grid - 1) / n_grids
    std_dev = 0.15  # Standard deviation
    a = .2  # Skewness parameter: positive for right skew, negative for left skew

    # Generate the skew normal distribution values
    grid_centers = np.linspace(0, 1, n_grids+1)
    skewed_dist = skewnorm.pdf(grid_centers, a, loc=mean, scale=std_dev)
    skewed_dist /= skewed_dist.sum()  # Normalize to make it a probability distribution

    temp = num/(n_grids-2)
    points_per_grid = [temp*.3,temp*.7,temp,temp,temp,temp,temp,temp,temp,temp,temp*.7,temp*.3] #a temporary hack!!
    if bin_weights is not None:
        # cfg.cell_density (results/sweetspot S5; None = the profile above, unchanged): cells per grid proportional to
        # bin_weights (12 values), same total as above (sum = num), largest-remainder rounding to integers
        w = np.asarray(bin_weights, float)
        if w.shape != (n_grids,) or (w <= 0).any():
            raise ValueError('bin_weights needs 12 positive values')
        share = w / w.sum() * sum(points_per_grid)
        n_int = np.floor(share).astype(int)
        n_int[np.argsort(-(share - n_int), kind='stable')[:int(round(sum(points_per_grid))) - n_int.sum()]] += 1
        points_per_grid = [float(v) for v in n_int]

    if pvp_placement == 'gradient':
        # Allocate the number of data points to each grid based on the skewed distribution
        pvp_points_per_grid = (skewed_dist * total_points).astype(int)
        error = total_points - pvp_points_per_grid.sum()
        pvp_points_per_grid[6]+= error
    elif pvp_placement == 'uniform':
        # PV+ share of each grid = pv_percent (largest-remainder rounding to the same PV+ total)
        share = pv_percent * np.array(points_per_grid)
        pvp_points_per_grid = np.floor(share).astype(int)
        extra = int(round(total_points)) - pvp_points_per_grid.sum()
        pvp_points_per_grid[np.argsort(-(share - pvp_points_per_grid), kind='stable')[:extra]] += 1
    elif pvp_placement == 'profile':
        if pvp_profile is None:
            raise ValueError("pvp_placement 'profile' needs pvp_profile = {'x': [...], 'y': [...]}")
        n_g = np.array(points_per_grid)
        frac = np.interp(grid_centers[:n_grids], pvp_profile['x'], pvp_profile['y'])
        share = frac * n_g
        share *= total_points / share.sum()
        share = np.minimum(share, n_g)
        pvp_points_per_grid = np.floor(share).astype(int)
        extra = int(round(total_points)) - pvp_points_per_grid.sum()
        pvp_points_per_grid[np.argsort(-(share - pvp_points_per_grid), kind='stable')[:extra]] += 1
    else:
        raise ValueError(f"pvp_placement must be 'gradient', 'uniform' or 'profile', not {pvp_placement!r}")
    pvn_points_per_grid = np.array([int(points_per_grid[i]-pvp_points_per_grid[i]) for i in range(n_grids)])
    if grid == 'original':
        place_centers = grid_centers
    elif grid == 'centred':
        place_centers = (np.arange(n_grids) + 0.5) / n_grids
    else:
        raise ValueError(f"grid must be 'original' or 'centred', not {grid!r}")

    pvp_x = np.zeros(pvp_points_per_grid.sum(),)
    pvp_y = np.zeros(pvp_points_per_grid.sum(),)
    pvn_x = np.zeros(pvn_points_per_grid.sum(),)
    pvn_y = np.zeros(pvn_points_per_grid.sum(),)

    start_idx = 0
    for i in range(n_grids):
        end_idx = start_idx + pvp_points_per_grid[i]
        if end_idx > start_idx:  # Avoid empty ranges
            pvp_x[start_idx:end_idx] = randGen.normal(loc=place_centers[i], scale=0.05, size=(end_idx - start_idx))
            pvp_y[start_idx:end_idx] = randGen.normal(loc=place_centers[i], scale=0.05, size=(end_idx - start_idx))
        start_idx = end_idx
        
    start_idx = 0
    for i in range(n_grids):
        end_idx = start_idx + pvn_points_per_grid[i]
        if end_idx > start_idx:  # Avoid empty ranges
            pvn_x[start_idx:end_idx] = randGen.normal(loc=place_centers[i], scale=0.05, size=(end_idx - start_idx))
            pvn_y[start_idx:end_idx] = randGen.normal(loc=place_centers[i], scale=0.05, size=(end_idx - start_idx))
        start_idx = end_idx

    if grid == 'centred':  # reflect at 0 and 1 (sd 0.05: one reflection suffices; asserted)
        reflect = lambda v: 1 - np.abs(1 - np.abs(v))
        pvp_x, pvp_y, pvn_x, pvn_y = (reflect(v) for v in (pvp_x, pvp_y, pvn_x, pvn_y))
        assert all(((v >= 0) & (v <= 1)).all() for v in (pvp_x, pvp_y, pvn_x, pvn_y))
    pvp_z = randGen.uniform(0, 1, len(pvp_x))
    pvn_z = randGen.uniform(0, 1, len(pvn_x))

    if plot:
        plt.figure(dpi=200)
        plt.scatter(pvn_x, pvn_y, marker='.', label=f'PV- ({len(pvn_x)} cells)', color='tab:blue')
        plt.scatter(pvp_x, pvp_y, marker='.', label=f'PV+ ({len(pvp_x)} cells)', color='tab:green')
        plt.legend()
        plt.xlabel('x')
        plt.ylabel('y')
        plt.title(f'STN ({num} cells, PV+ fraction = {pv_percent}, seed = {seed})')
        plt.savefig(f'net2D-n{num}-frac{pv_percent}-seed{seed}.png')

    return [{'xnorm': x, 'ynorm': y, 'znorm': z} for x, y, z in zip(pvp_x, pvp_y, pvp_z)], \
           [{'xnorm': x, 'ynorm': y, 'znorm': z} for x, y, z in zip(pvn_x, pvn_y, pvn_z)]