import json, pathlib, numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[1]; TAB, DAT = ROOT/'results/tables', ROOT/'results/datasets'
from src.models import zero_d as z
# Two confinement conventions used throughout (see theory/assumptions.md)
A = z.P0(n=1e20, alpha=0.0, rad_in_tau=False)                 # constant transport tau_E, bremsstrahlung explicit
B = z.P0(n=1e20, alpha=0.69, rad_in_tau=True)                 # ITPA-type tau_E (total loss power, radiation inside)
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, np.ndarray): return clean(o.tolist())
    if isinstance(o, (np.floating, float)): return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o
def table(name, d): TAB.mkdir(parents=True, exist_ok=True); (TAB/f'{name}.json').write_text(json.dumps(clean(d), indent=1), encoding='utf8')
def data(name, **k): DAT.mkdir(parents=True, exist_ok=True); np.savez_compressed(DAT/f'{name}.npz', **k)
def slope(x, y):
    """log-log slope with its standard error."""
    x, y = np.log(x), np.log(y); X = np.column_stack([x, np.ones_like(x)]); c, *_ = np.linalg.lstsq(X, y, rcond=None); r = y-X@c
    return float(c[0]), float(np.sqrt(r@r/max(len(x)-2, 1)*np.linalg.inv(X.T@X)[0, 0]))
