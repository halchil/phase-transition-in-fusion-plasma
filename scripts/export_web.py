"""python -m scripts.export_web : 計算結果を web/public/data に軽量JSONとして書き出し、PDFと図をコピーする。"""
import json, pathlib, re, shutil, zipfile, numpy as np, pandas as pd
from experiments.common import A, B, clean
from experiments.ext import lawson_tables
from src.models import zero_d as z, multi_d as m
from src.physics.reactivity import sigmav, log_slope
from scipy.integrate import solve_ivp
R = pathlib.Path(__file__).resolve().parents[1]; O = R/'web/public/data'; O.mkdir(parents=True, exist_ok=True)
rd = lambda o, d=5: [rd(x, d) for x in o] if isinstance(o, list) else {k: rd(v, d) for k, v in o.items()} if isinstance(o, dict) else (float(f'{o:.{d}g}') if isinstance(o, float) else o)
def put(n, o): (O/f'{n}.json').write_text(json.dumps(rd(clean(o)), ensure_ascii=False, separators=(',', ':')), encoding='utf8'); print(n, (O/f'{n}.json').stat().st_size//1024, 'kB')
T_ = lambda n: json.loads((R/f'results/tables/{n}.json').read_text(encoding='utf8')); D_ = lambda n: np.load(R/f'results/datasets/{n}.npz', allow_pickle=True)
def main():
    put('critical', dict(slow=dict(eps=D_('exp11')['eps'], fold=D_('exp11')['fold'], cusp=D_('exp11')['cusp']), fluct=T_('exp12'), escape=T_('exp13'), size=T_('exp15'), hyst=T_('exp07'), exps=T_('exp16')))
    s = D_('exp14'); i = slice(None, None, 4)
    disc = {k: np.round(s['d_'+k][::2, ::2, ::2], 1) for k in ('ignite', 'quench')}
    put('spatial', dict(r=s['r'][i], t=s['t'], T=np.round(s['T'][:, i], 2), fx=s['fr'][::5], ft=s['ft'][::3], fT=np.round(s['fT'][::3, ::5], 1), disc=disc, disc_dt=12/40*2, info=T_('exp14')))
    t, q = lawson_tables(); a = t.dropna(subset=['Ti', 'ntau']); a = a[~a.device.isin(['SPARC', 'ITER'])]; T = np.geomspace(1, 100, 120); pr = A.with_(tau=1.); C = {}
    for Q in (1, 10): net = z.p_alpha(T, pr)+z.p_fusion(T, pr)/Q-z.p_brem(T, pr); C[f'Q{Q}'] = np.where(net > 0, pr.cw*T/np.where(net > 0, net, 1), np.nan)*1e20
    C['ign'] = z.ignition_tau(T, A)*1e20; e = T_('exp20'); d = D_('exp20'); sh = {}
    for k in d.files:
        if k.startswith('m2') or k.startswith('m3'): x = d[k]; sh[k[1:]] = dict(t=x[0], W=x[1]/1e3, full=x[2]/1e3, P=x[3]/1e6, n=x[4]/1e19, I=x[5]/1e6)
    mm = e['mast']; put('experiments', dict(lawson=dict(T=T, **C, cusp=z.cusp(A)['tau']*1e20, points=[dict(device=r.device, shot=str(r.shot), date=str(r.date), Ti=r.Ti, ntau=r.ntau, tau=r.tau) for r in a.itertuples()]), Q=e['Q'], mast=sh, cv=mm['cv'], fit=mm['fit'], fit_ci=mm['fit_ci95'], rejected=len(mm['rejected']), hdb5=dict(loto=e['hdb5']['loto'], within=e['hdb5']['within'], alpha=e['hdb5']['alpha'], ci=e['hdb5']['alpha_boot_ci95'], n=e['hdb5']['n_used'])))
    put('numbers', json.loads((R/'results/tables/quoted_numbers.json').read_text())); shutil.copy(R/'theory/equations/equations.json', O/'equations.json')
    bib = (R/'literature/references.bib').read_text(encoding='utf8'); P = pd.read_csv(R/'literature/papers.csv').fillna(''); put('papers', P.to_dict('records')); print(list(P.columns), bib.count('@'))
    # reference values for the TypeScript port
    ref = dict(sv=[[x, float(sigmav(x)), float(log_slope(x))] for x in (.5, 1., 5., 10., 25., 60.)], cases=[])
    for p in (A.with_(tau=2., paux=5e4), A.with_(tau=1.25, paux=2e5), A.with_(tau=1.8, paux=5e4, f_imp=.02, f_he=.05, fD=.4, f_dep=.95), B.with_(tau=4.2, paux=1e3), A.with_(tau=2., paux=1e5, alpha=.5), A.with_(tau=1., paux=1e5)):
        ref['cases'].append(dict(p={k: getattr(p, k) for k in p.__dataclass_fields__}, fixed=z.fixed_points(p), folds=z.folds(p), cusp=(lambda c: [c['T'], c['tau'], c['paux'], c['Q']])(z.cusp(p)), ign=z.ignition_fold(p)))
    ref['traj'] = []
    for kw in (dict(tau=2., paux=1.2e5), dict(tau=1.25, paux=2.5e5, f_he=.03, f_imp=.01), dict(tau=3., paux=0., alpha=.3)):
        q = m.P2(**kw); o = solve_ivp(m.rhs2, (0, 20), [12., 10.], args=(q,), method='LSODA', rtol=1e-9, atol=1e-10, t_eval=[1, 2, 5, 10, 20]); ref['traj'].append(dict(p={k: getattr(q, k) for k in ('ne', 'paux', 'tau', 'alpha', 'pref', 'fe_aux', 'f_dep', 'fD', 'f_imp', 'z_imp', 'f_he')}, y0=[12., 10.], t=o.t, Te=o.y[0], Ti=o.y[1]))
    w = R/'web/tests'; w.mkdir(exist_ok=True); (w/'reference.json').write_text(json.dumps(clean(ref)), encoding='utf8')
    f = R/'web/public/figures'; f.mkdir(exist_ok=True); [shutil.copy(x, f/x.name) for x in (R/'results/figures').glob('*.svg')]
    g = R/'web/public/papers'; g.mkdir(exist_ok=True); [shutil.copy(x, g/x.name) for x in (R/'dist').glob('*.pdf')]
    with zipfile.ZipFile(R/'dist/figures.zip', 'w', zipfile.ZIP_DEFLATED) as Z: [Z.write(x, x.name) for x in sorted((R/'results/figures').glob('fig*')) if x.suffix in ('.pdf', '.svg')]
if __name__ == '__main__': main()
