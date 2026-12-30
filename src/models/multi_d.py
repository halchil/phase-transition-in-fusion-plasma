"""Model 2 (T_e, T_i) and Model 3 (T_e, T_i, n_D, n_T, n_He, W_fast). SI units, T in keV."""
from dataclasses import dataclass, replace
import numpy as np
from scipy.optimize import fsolve
from ..physics.constants import KEV, E_ALPHA, E_FUS, C_BREM
from ..physics.reactivity import sigmav
from ..physics import collisions as co

@dataclass(frozen=True)
class P2:
    ne: float = 1e20; paux: float = 5e4; tau: float = 3.0; alpha: float = 0.0; pref: float = 1e5
    tau_ratio: float = 1.0      # tau_i/tau_e
    fe_aux: float = 0.5         # share of p_aux to electrons
    f_dep: float = 1.0; fD: float = 0.5; f_imp: float = 0.0; z_imp: float = 4.0; f_he: float = 0.0
    rho_p: float = 3.0          # tau_p,fuel/tau_E   (Model 3)
    rho_he: float = 5.0         # tau_He*/tau_E      (Model 3)
    hold_ne: bool = True        # density feedback; otherwise the fuel source `sfuel` is fixed
    t_fb: float = 0.5           # density-feedback time [s] (assumed)
    sfuel: float = 0.0          # fuelling [m^-3 s^-1] if hold_ne is False
    def with_(self, **k): return replace(self, **k)

def terms2(y, p):
    Te, Ti = np.maximum(y[0], 0.02), np.maximum(y[1], 0.02)
    fu = 1-p.z_imp*p.f_imp-2*p.f_he; ni = p.ne*(fu+p.f_imp+p.f_he); zeff = fu+p.z_imp**2*p.f_imp+4*p.f_he
    We, Wi = 1.5*p.ne*Te*KEV, 1.5*ni*Ti*KEV
    pa = p.f_dep*p.fD*(1-p.fD)*(fu*p.ne)**2*sigmav(Ti, True)*E_ALPHA
    fi = co.ion_heating_fraction(Te); pei = 1.5*p.ne*co.nu_eq(p.ne, Te)*(Te-Ti)*KEV
    tE = p.tau*(np.maximum(p.paux+pa, 1e-3)/p.pref)**(-p.alpha)
    return dict(We=We, Wi=Wi, pa=pa, fi=fi, pei=pei, pb=C_BREM*p.ne**2*zeff*np.sqrt(Te), Le=We/tE, Li=Wi/(tE*p.tau_ratio), ce=1.5*p.ne*KEV, ci=1.5*ni*KEV, tE=tE)
def rhs2(t, y, p):
    m = terms2(y, p)
    de = p.paux*p.fe_aux+m['pa']*(1-m['fi'])-m['Le']-m['pei']-m['pb']
    di = p.paux*(1-p.fe_aux)+m['pa']*m['fi']-m['Li']+m['pei']
    return np.array([de/m['ce'], di/m['ci']])

def terms3(y, p):
    Te, Ti, nD, nT, nH, Wf = y; nimp = p.f_imp*p.ne
    nD, nT, nH = max(nD, 0), max(nT, 0), max(nH, 0); Te, Ti = max(Te, 0.02), max(Ti, 0.02)
    ne = max(nD+nT+2*nH+p.z_imp*nimp, 1e15); ni = nD+nT+nH+nimp
    R = nD*nT*float(sigmav(Ti, True)); ts = float(co.alpha_slowing_time(ne, Te)); pa = max(Wf, 0)/ts
    fi = float(co.ion_heating_fraction(Te)); pei = 1.5*ne*float(co.nu_eq(ne, Te))*(Te-Ti)*KEV
    tE = p.tau*(max(p.paux+pa, 1e-3)/p.pref)**(-p.alpha)
    zeff = (nD+nT+4*nH+p.z_imp**2*nimp)/ne
    lossfuel = (nD+nT)/(p.rho_p*tE); lossHe = nH/(p.rho_he*tE)
    # density feedback: feed-forward of the losses plus proportional control towards p.ne (fixes a unique steady state)
    S = lossfuel+2*lossHe+(p.ne-ne)/p.t_fb if p.hold_ne else p.sfuel
    return dict(ne=ne, ni=ni, R=R, ts=ts, pa=pa, fi=fi, pei=pei, tE=tE, pb=C_BREM*ne**2*zeff*np.sqrt(Te), S=S, zeff=zeff)
def rhs3(t, y, p):
    m = terms3(y, p); Te, Ti, nD, nT, nH, Wf = y; k = 1/m['tE']
    dD = p.fD*m['S']-nD*k/p.rho_p-m['R']; dT = (1-p.fD)*m['S']-nT*k/p.rho_p-m['R']; dH = m['R']-nH*k/p.rho_he
    dne = dD+dT+2*dH; dni = dD+dT+dH
    We, Wi = 1.5*m['ne']*Te*KEV, 1.5*m['ni']*Ti*KEV
    de = p.paux*p.fe_aux+m['pa']*(1-m['fi'])-We*k-m['pei']-m['pb']; di = p.paux*(1-p.fe_aux)+m['pa']*m['fi']-Wi*k/p.tau_ratio+m['pei']
    return np.array([(de/KEV-1.5*Te*dne)/(1.5*m['ne']), (di/KEV-1.5*Ti*dni)/(1.5*m['ni']), dD, dT, dH, p.f_dep*m['R']*E_ALPHA-m['pa']])
SCALE3 = np.array([1, 1, 1e20, 1e20, 1e20, 1e5])

def jac(f, y, p, scale=None):
    """Central-difference Jacobian in scaled variables (eigenvalues are independent of the scaling)."""
    y = np.asarray(y, float); s = np.ones_like(y) if scale is None else scale; n = len(y); J = np.zeros((n, n))
    for j in range(n):
        h = 1e-5*max(abs(y[j]/s[j]), 1e-3); d = np.zeros(n); d[j] = h*s[j]
        J[:, j] = (f(0, y+d, p)-f(0, y-d, p))/(2*h)/s
    return J
def steady(f, y0, p, scale=None):
    s = np.ones(len(y0)) if scale is None else scale
    z, info, ok, _ = fsolve(lambda z: f(0, z*s, p)/s, np.asarray(y0)/s, full_output=True, xtol=1e-12)
    return (z*s if ok == 1 and np.max(np.abs(info['fvec'])) < 1e-8 else None)

def continuation(f, y0, p, name, mu0, ds=0.02, steps=600, scale=None, mu_scale=1.0, bounds=(0, np.inf)):
    """Pseudo-arclength continuation of f(y;mu)=0. Passes folds and follows unstable branches."""
    s = np.ones(len(y0)) if scale is None else scale; n = len(y0)
    G = lambda X: f(0, X[:n]*s, p.with_(**{name: X[n]*mu_scale}))/s
    def DG(X):
        J = np.zeros((n, n+1))
        for j in range(n+1):
            h = 1e-6*max(abs(X[j]), 1e-2); d = np.zeros(n+1); d[j] = h; J[:, j] = (G(X+d)-G(X-d))/(2*h)
        return J
    X = np.append(np.asarray(y0)/s, mu0/mu_scale); t = np.linalg.svd(DG(X))[2][-1]; t *= np.sign(t[n]) or 1
    out = []
    for _ in range(steps):
        out.append(X.copy()); ok = False
        while not ok and ds > 1e-6:
            Y = X+ds*t
            for _ in range(12):
                R = np.append(G(Y), t@(Y-X)-ds); d = np.linalg.solve(np.vstack([DG(Y), t]), -R); Y = Y+d
                if np.max(np.abs(d)) < 1e-10: ok = True; break
            if not ok: ds /= 2
        if not ok: break
        tn = np.linalg.svd(DG(Y))[2][-1]; t = tn*np.sign(tn@t); X = Y; ds = min(ds*1.1, 0.05)
        if not bounds[0] <= X[n]*mu_scale <= bounds[1]: break
    A = np.array(out); return A[:, :n]*s, A[:, n]*mu_scale
