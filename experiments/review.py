"""模擬査読で追加した実験。exp24: tau_E の閉包(加熱パワー P か損失パワー P_L=w/tau_E か)が結論を変えるか。
  heating: tau=tau0 (P/P0)^-alpha,  dw/dt = P - w/tau      -> lambda tau_E = (1-a) f S - 1
  loss   : tau=tau0 (P_L/P0)^-alpha, dw/dt = P - P_L(T)     -> lambda tau_E = f S - 1/(1-a)
固定点・折れ点・カスプは同じ。緩和時間の絶対値は (1-a) 倍違い、Q->0 の値で割った伸びは同じ。"""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from experiments.common import B, table
from src.models import zero_d as z
from src.validation import mast
from src.physics.reactivity import log_slope
def relax(T, Q, a, closure):
    """非線形方程式に 0.1 % の摂動を与えて測る tau_relax/tau_E"""
    p = B.with_(alpha=a, tau=1.); pa = float(z.p_alpha(T, p)); px = pa*5/Q*(z.E_FUS/z.E_ALPHA/5); P = px+pa; tE = p.cw*T/P; t0 = tE*(P/p.pref)**a
    q = p.with_(paux=px, tau=t0)
    f = (lambda t, y: [float(z.dTdt(y[0], q))]) if closure == 'heating' else (lambda t, y: [(px+float(z.p_alpha(y[0], q))-float(z.loss_nu(y[0], q)))/q.cw])
    t = np.linspace(0, 3*tE, 40); s = solve_ivp(f, (0, t[-1]), [T*1.001], t_eval=t, method='LSODA', rtol=1e-11, atol=1e-13); d = np.log(abs(s.y[0]/T-1)); k = d > d[0]-4; return float(-1/np.polyfit(t[k], d[k], 1)[0]/tE)
def sim_loss(q, s):
    C, a = np.exp(q[0]), q[1]; k = 1/(1-a); t1 = 1e-3*C*s['n']**q[2]*s['I']**q[3]; W = np.empty_like(s['W']); W[0] = s['W'][0]; dt = s['t'][1]-s['t'][0]; m = 4
    for i in range(len(W)-1):
        w = W[i]
        for j in range(m):                          # exponential Euler on the linearised loss
            x = (j+.5)/m; tt = t1[i]+(t1[i+1]-t1[i])*x; P = s['P'][i]+(s['P'][i+1]-s['P'][i])*x; L = 2e6*(max(w, 1.)/(tt*2e6))**k; g = k*L/max(w, 1.); w += (P-L)*(-np.expm1(-g*dt/m))/g
        W[i+1] = w
    return W
R0 = {'heating': lambda q, s: mast.sim(q, s, 'degraded'), 'loss': sim_loss}
def fold(a):
    c, tr = a; f = R0[c]; r = lambda q: np.concatenate([(f(q, s)-s['W'])/s['W'].mean()/np.sqrt(len(s['W'])) for s in tr])
    return least_squares(r, [3., .5, .3, .5], bounds=([0, -.5, -3, -3], [8, .97, 3, 4]), loss='soft_l1', f_scale=.1).x
def exp24(full):
    R = dict(relax=[]); T = 10.
    for a in (.5, .69):
        for Q in (.05, .65, 2., 5., 10.):
            h, l = relax(T, Q, a, 'heating'), relax(T, Q, a, 'loss'); f = Q/(Q+z.E_FUS/z.E_ALPHA); th = 1/(1-(1-a)*f*float(log_slope(T))); R['relax'].append(dict(alpha=a, Q=Q, heating=h, loss=l, theory_heating=th, theory_loss=(1-a)*th))
    sh, _ = mast.load(); k = np.random.default_rng(0).permutation(len(sh))%5; J = [(c, [s for i, s in enumerate(sh) if k[i] != j]) for c in R0 for j in range(5)]+[(c, sh) for c in R0]
    with ProcessPoolExecutor(6) as ex: q = list(ex.map(fold, J))
    for n, c in enumerate(R0): P = {s['shot']: R0[c](q[5*n+k[i]], s) for i, s in enumerate(sh)}; R['mast_'+c] = dict(mast.score(sh, lambda s: P[s['shot']]), fit=q[10+n], fold_alpha=[float(q[5*n+j][1]) for j in range(5)])
    table('exp24', R); return R
if __name__ == '__main__':
    import json; r = exp24(True); [print({a: round(b, 4) for a, b in x.items()}) for x in r['relax']]; print(r['mast_heating'], '\n', r['mast_loss'])
