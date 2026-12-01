"""Named model configurations (cfg overrides on top of src/cfg.py).

  D  the src/cfg.py defaults (original position grid, no GPe coverage normalisation, cortical rate topography
     0.65 - 0.5x). Kept unchanged so every earlier configuration-D result stays reproducible.
  E  D + F1 (cfg.loc_grid 'centred': positions drawn around (i + 0.5)/12, reflected at the axis ends instead of
     clipped) + F2 (cfg.gpe_coverage_norm: per-cell GPe->STN weight normalised so that every cell's total equals the
     population mean) + T1 (cfg.ctx_topo_variant 'T1': uniform cortical arrival rate). Every other parameter as in D,
     not recalibrated (T1 moved mean rates by at most 8.4%, results/ctx_topography).

Usage in a sweep spec:  cfg = {**configs.overrides('E'), ...}  (sets cfg.config_name too, so outputs are labelled).
init.py checks that cfg matches its cfg.config_name (configs.check) before running, so a label cannot drift from the
parameters it names.
"""

CONFIGS = {
    'D': {'loc_grid': 'original', 'gpe_coverage_norm': False, 'ctx_topo_variant': None},
    'E': {'loc_grid': 'centred', 'gpe_coverage_norm': True, 'ctx_topo_variant': 'T1'},
}


def overrides(name):
    return {'config_name': name, **CONFIGS[name]}


def check(cfg):
    name = getattr(cfg, 'config_name', None)
    if name is None:
        return
    if name not in CONFIGS:
        raise ValueError(f'unknown configuration {name!r} (known: {list(CONFIGS)})')
    bad = {k: (getattr(cfg, k, None), v) for k, v in CONFIGS[name].items() if getattr(cfg, k, None) != v}
    if bad:
        raise ValueError(f'cfg does not match configuration {name}: ' + ', '.join(f'{k}={a!r} (expected {b!r})' for k, (a, b) in bad.items()))
