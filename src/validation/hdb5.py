"""Power-degradation exponent alpha from the ITPA database (experimental data, H-mode, SELDB5 selection)."""
import pathlib, numpy as np, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]
VAR = ['Ip', 'B', 'n', 'P', 'R', 'kappa', 'eps', 'M']
IPB98 = dict(logC=np.log(0.0562), Ip=.93, B=.15, n=.41, P=-.69, R=1.97, kappa=.78, eps=.58, M=.19)
def load():
    f = ROOT/'data/processed/hdb5_all.pkl'
    if not f.exists(): pd.read_excel(ROOT/'data/experimental/hdb5/HDB5V2.3.xlsx').to_pickle(f)
    d = pd.read_pickle(f); d = d[d.SELDB5 == 1]
    num = [c for c in ['TAUTH','IP','BT','NEL','PLTH','RGEO','KAREA','AMIN','MEFF']]; d = d.assign(**{c: pd.to_numeric(d[c], errors='coerce').astype(float) for c in num})
    o = pd.DataFrame(dict(tok=d.TOK, shot=d.SHOT, phase=d.PHASE, wall=d.WALMAT, tau=d.TAUTH, Ip=d.IP.abs()/1e6, B=d.BT.abs(), n=d.NEL/1e19, P=d.PLTH/1e6, R=d.RGEO, kappa=d.KAREA, eps=d.AMIN/d.RGEO, M=d.MEFF))
    n0 = len(o); o = o.replace([np.inf, -np.inf], np.nan).dropna(subset=['tau']+VAR); o = o[(o[['tau']+VAR] > 0).all(axis=1)]
    o.attrs = dict(n_selected=n0, n_used=len(o)); return o
def design(d): return np.column_stack([np.ones(len(d))]+[np.log(d[v]) for v in VAR])
def fit(d, w=None):
    X, y = design(d), np.log(d.tau.values)
    if w is not None: s = np.sqrt(w); X, y = X*s[:, None], y*s
    return np.linalg.lstsq(X, y, rcond=None)[0]
def predict(b, d): return np.exp(design(d)@b)
def metrics(y, f):
    r = np.log(f/y); return dict(rmse_s=float(np.sqrt(np.mean((f-y)**2))), mae_s=float(np.mean(abs(f-y))), rmsle=float(np.sqrt(np.mean(r**2))), bias_ln=float(r.mean()), r2_ln=float(1-np.sum(r**2)/np.sum((np.log(y)-np.log(y).mean())**2)))
def analyse(nboot=1000, seed=0):
    d = load(); g = {t: x for t, x in d.groupby('tok')}; toks = list(g); rng = np.random.default_rng(seed)
    w = 1/d.tok.map(d.tok.value_counts()).values.astype(float)
    b, bw = fit(d), fit(d, w); ip = np.array([IPB98['logC']]+[IPB98[v] for v in VAR])
    boot = np.array([fit(pd.concat([g[t] for t in rng.choice(toks, len(toks))])) for _ in range(nboot)])
    loto = {}
    for t in toks:
        o = d[d.tok != t]; c = fit(o); loto[t] = dict(n=len(g[t]), alpha=float(-c[4]), **metrics(g[t].tau.values, predict(c, g[t])))
    within = {}
    for t in toks:                                                    # within-device alpha, only where P and the others vary
        x = g[t]
        if len(x) >= 80:
            V = ['Ip', 'B', 'n', 'P']; X = np.column_stack([np.ones(len(x))]+[np.log(x[v]) for v in V]); c, *_ = np.linalg.lstsq(X, np.log(x.tau.values), rcond=None)
            r = np.log(x.tau.values)-X@c; se = np.sqrt(r@r/(len(x)-5)*np.linalg.pinv(X.T@X)[4, 4]); within[t] = dict(n=len(x), alpha=float(-c[4]), se_iid=float(se))
    a = -boot[:, 4]
    return dict(n_selected=d.attrs['n_selected'], n_used=len(d), n_dev=len(toks), counts=d.tok.value_counts().to_dict(), coef=dict(zip(['logC']+VAR, b.tolist())), coef_devweighted=dict(zip(['logC']+VAR, bw.tolist())),
        alpha=float(-b[4]), alpha_devweighted=float(-bw[4]), alpha_boot_ci95=np.percentile(a, [2.5, 97.5]).tolist(), alpha_boot_median=float(np.median(a)), alpha_boot=a.tolist(),
        metrics_ols=metrics(d.tau.values, predict(b, d)), metrics_ipb98=metrics(d.tau.values, predict(ip, d)), loto=loto, within=within), d, predict(ip, d), predict(b, d)
if __name__ == '__main__':
    r = analyse(300)[0]; r.pop('alpha_boot')
    import json; print(json.dumps(r, indent=0)[:6000])
