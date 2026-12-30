"""Dynamic test of the NON-FUSION part of Model 1 on MAST time series (deuterium; no alpha heating).

    dW/dt = P_heat(t) - W/tau_E(t),   tau_E = H C n^an Ip^ai (P)^-alpha
P_heat = P_ohm + P_nbi (as stored; shine-through and orbit losses are not subtracted, so H absorbs them).
Parameters are fitted on training shots and scored on held-out shots only (split by shot number).
"""
import glob, json, pathlib, numpy as np
from scipy.optimize import least_squares
D = pathlib.Path(__file__).resolve().parents[2]/'data/experimental/mast'
def load(tmin=0.1, ipmin=3e5, minlen=0.08, dt=2.5e-3):
    out, rej = [], {}
    for f in sorted(glob.glob(str(D/'*.npz'))):
        s = int(pathlib.Path(f).stem); d = np.load(f); ts, te = d['summary__time'], d['equilibrium__time']; W, ip = d['equilibrium__wmhd'], abs(d['summary__ip'])
        ok = np.isfinite(W) & (W > 1e3)
        if ok.sum() < 10: rej[s] = 'no valid W_mhd'; continue
        g = np.arange(max(tmin, te[ok][0]), te[ok][-1], dt); I = np.interp(g, ts, np.nan_to_num(ip))
        k = I > 0.8*np.nanmax(ip)                                     # current flat-top only
        if I.max() < ipmin or k.sum()*dt < minlen: rej[s] = 'short or low-current flat-top'; continue
        i0 = np.argmax(k); i1 = i0+np.argmin(k[i0:]) if not k[i0:].all() else len(k); g = g[i0:i1]
        if len(g)*dt < minlen: rej[s] = 'short contiguous flat-top'; continue
        n = np.interp(g, ts, np.nan_to_num(d['summary__line_average_n_e'])); nb = np.interp(g, ts, np.nan_to_num(d['summary__power_nbi'])); oh = np.interp(g, ts, np.nan_to_num(d['summary__power_ohm']))
        if not (np.all(n > 1e18) and np.all(n < 2e20)): rej[s] = 'invalid density (interferometer)'; continue
        oh = np.convolve(np.pad(oh, 4, 'edge'), np.ones(9)/9, 'valid'); P = nb+np.clip(oh, 0, None)
        if P.min() < 5e4: rej[s] = 'heating power below 50 kW'; continue
        out.append(dict(shot=s, t=g, W=np.interp(g, te[ok], W[ok]), n=n/3e19, I=np.interp(g, ts, ip)/7e5, P=P, nbi=nb.max()))
    return out, rej
def sim(q, s, mode):
    C = np.exp(q[0]); a, an, ai = {'constant': lambda: (0, 0, 0), 'no_power': lambda: (0, q[1], q[2]), 'power_only': lambda: (q[1], 0, 0), 'degraded': lambda: (q[1], q[2], q[3])}[mode]()
    tau = 1e-3*C*(s['P']/2e6)**(-a)*s['n']**an*s['I']**ai; W = np.empty_like(s['W']); W[0] = s['W'][0]; dt = s['t'][1]-s['t'][0]
    for i in range(len(W)-1):
        k = 0.5*(1/tau[i]+1/tau[i+1]); Pm = 0.5*(s['P'][i]+s['P'][i+1]); W[i+1] = Pm/k+(W[i]-Pm/k)*np.exp(-k*dt)
    return W
def score(sh, fn):
    y = np.concatenate([s['W'] for s in sh]); f = np.concatenate([fn(s) for s in sh]); per = [np.sqrt(np.mean((fn(s)-s['W'])**2))/s['W'].mean() for s in sh]
    return dict(rmse_kJ=float(np.sqrt(np.mean((f-y)**2))/1e3), mae_kJ=float(np.mean(abs(f-y))/1e3), nrmse=float(np.sqrt(np.mean((f-y)**2))/y.mean()), r2=float(1-np.sum((f-y)**2)/np.sum((y-y.mean())**2)), median_shot_nrmse=float(np.median(per)))
def analyse(k=5, seed=0, nboot=60):
    sh, rej = load(); rng = np.random.default_rng(seed); fold = rng.permutation(len(sh))%k; q0 = dict(constant=[3.0], no_power=[3.0, .3, .5], power_only=[3.0, .5], degraded=[3.0, .5, .3, .5])
    res = lambda q, S, m: np.concatenate([(sim(q, s, m)-s['W'])/s['W'].mean()/np.sqrt(len(s['W'])) for s in S])
    ft = lambda S, m: least_squares(res, q0[m], args=(S, m), loss='soft_l1', f_scale=0.1).x
    out = dict(n_shots=len(sh), shots=[s['shot'] for s in sh], rejected={str(a): b for a, b in rej.items()}, cv={}); pred = {}
    for m in q0:
        P = {}
        for j in range(k):
            q = ft([s for i, s in enumerate(sh) if fold[i] != j], m); P.update({s['shot']: sim(q, s, m) for i, s in enumerate(sh) if fold[i] == j})
        out['cv'][m] = score(sh, lambda s: P[s['shot']]); pred[m] = P
    out['cv']['persistence_W0'] = score(sh, lambda s: np.full_like(s['W'], s['W'][0]))
    out['cv']['global_mean'] = score(sh, lambda s: np.full_like(s['W'], np.mean([x['W'].mean() for x in sh if x['shot'] != s['shot']])))
    q = ft(sh, 'degraded'); B = np.array([ft([sh[i] for i in rng.integers(0, len(sh), len(sh))], 'degraded') for _ in range(nboot)])
    out['fit'] = dict(zip(['ln_tau_ms', 'alpha', 'a_n', 'a_I'], q.tolist())); out['fit_ci95'] = {n: np.percentile(B[:, i], [2.5, 97.5]).tolist() for i, n in enumerate(['ln_tau_ms', 'alpha', 'a_n', 'a_I'])}
    return out, sh, pred
if __name__ == '__main__':
    import time; t = time.time(); o, _, _ = analyse(nboot=10); o.pop('shots'); print(json.dumps(o), time.time()-t)
