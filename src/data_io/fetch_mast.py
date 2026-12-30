"""Fetch a small systematic sample of MAST level-2 signals from the public UKAEA/STFC S3 store.

Shots are taken at a regular stride from the full listing, so the sample does not depend on outcome.
Zarr v3 arrays (zstd-compressed little-endian chunks) are decoded directly.
"""
import argparse, itertools, json, math, pathlib, re, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor
import numpy as np, zstandard
BASE = 'https://s3.echo.stfc.ac.uk/mast/'
OUT = pathlib.Path(__file__).resolve().parents[2]/'data/experimental/mast'
SIG = ['summary/time','summary/ip','summary/line_average_n_e','summary/power_nbi','summary/power_ohm','summary/power_radiated',
       'equilibrium/time','equilibrium/wmhd','equilibrium/volume','equilibrium/minor_radius','equilibrium/geometric_axis_r',
       'equilibrium/elongation','equilibrium/bvac_val','equilibrium/magnetic_axis_r']
def get(u):
    for a in range(3):
        try:
            with urllib.request.urlopen(u, timeout=30) as r: return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404: return None
        except Exception: pass
    raise IOError(u)
def listing(lo, hi):
    out, after = [], f'level2/shots/{lo}.zarr'
    while True:
        t = get(f'{BASE}?list-type=2&prefix=level2/shots/&delimiter=/&max-keys=1000&start-after={after}').decode()
        s = sorted({int(x) for x in re.findall(r'shots/(\d+)\.zarr/</Prefix>', t)})
        s = [x for x in s if not out or x > out[-1]]
        out += s
        if not s or s[-1] >= hi or '<IsTruncated>true' not in t: return [x for x in out if lo <= x <= hi]
        after = f'level2/shots/{s[-1]}.zarr0'
def array(shot, name, m):
    shape, ch = m['shape'], m['chunk_grid']['configuration']['chunk_shape']
    dt = np.dtype(m['data_type']); out = np.full(shape, np.nan)
    for idx in itertools.product(*[range(math.ceil(s/c)) for s, c in zip(shape, ch)]):
        b = get(f'{BASE}level2/shots/{shot}.zarr/{name}/c/' + '/'.join(map(str, idx)))
        if b is None: continue
        a = np.frombuffer(zstandard.ZstdDecompressor().decompressobj().decompress(b), dt).reshape(ch)
        sl = tuple(slice(i*c, min((i+1)*c, s)) for i, c, s in zip(idx, ch, shape))
        out[sl] = a[tuple(slice(0, s.stop-s.start) for s in sl)]
    return out
def fetch(shot):
    f = OUT/f'{shot}.npz'
    if f.exists(): return shot, 'cached'
    try:
        meta = json.loads(get(f'{BASE}level2/shots/{shot}.zarr/zarr.json'))['consolidated_metadata']['metadata']
        if 'summary/power_nbi' not in meta: return shot, 'no power_nbi signal'
        miss = [s for s in SIG if s not in meta]
        if miss: return shot, 'missing '+','.join(miss)
        np.savez_compressed(f, **{s.replace('/', '__'): array(shot, s, meta[s]) for s in SIG})
        return shot, 'ok'
    except Exception as e: return shot, 'error '+repr(e)[:100]
if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--n', type=int, default=150); p.add_argument('--lo', type=int, default=27000); p.add_argument('--hi', type=int, default=30473)
    a = p.parse_args(); s = listing(a.lo, a.hi); pick = s[::max(1, len(s)//a.n)]
    with ThreadPoolExecutor(8) as ex: res = list(ex.map(fetch, pick))
    (OUT/'manifest.json').write_text(json.dumps({'source': BASE+'level2/shots/', 'licence': 'CC BY-SA 4.0 (FAIR-MAST)', 'n_listed': len(s), 'stride': max(1, len(s)//a.n), 'status': {str(k): v for k, v in res}}, indent=1))
    from collections import Counter; print(len(s), len(pick), Counter(v.split(' ')[0] if v.startswith('error') else v for _, v in res).most_common(8))
