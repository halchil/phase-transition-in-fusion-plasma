"""Model 1: single-temperature 0-D power balance, plus its fixed points, fold and cusp.

    dw/dt = p_aux + p_alpha - w/tau_E [- p_brem]          w = 3/2 (n_e+n_i) T

tau_E = tau_ref H (n/n_ref)^a_n (p_heat/p_ref)^(-alpha). With `rad_in_tau=True` tau_E is defined from the
total loss power, as in the ITPA scalings, and radiation is NOT subtracted again (no double counting).
"""
from dataclasses import dataclass, replace
import numpy as np
from scipy.optimize import brentq
from ..physics.constants import KEV, E_ALPHA, E_FUS, C_BREM
from ..physics.reactivity import sigmav, dsigmav, _sv

@dataclass(frozen=True)
class P0:
    n: float = 1.0e20          # electron density [m^-3]
    paux: float = 0.0          # auxiliary heating density [W/m^3]
    tau: float = 3.0           # tau_ref*H [s]
    alpha: float = 0.0         # power-degradation exponent
    pref: float = 1.0e5        # p_ref [W/m^3]
    f_dep: float = 1.0         # deposited alpha fraction
    fD: float = 0.5            # D fraction of the hydrogenic fuel
    f_imp: float = 0.0         # n_imp/n_e
    z_imp: float = 4.0         # impurity charge (default Be)
    f_he: float = 0.0          # n_He/n_e
    rad_in_tau: bool = False
    def with_(self, **k): return replace(self, **k)
    @property
    def fuel(self): return 1-self.z_imp*self.f_imp-2*self.f_he      # (n_D+n_T)/n_e from quasi-neutrality
    @property
    def ntot(self): return self.n*(1+self.fuel+self.f_imp+self.f_he)
    @property
    def zeff(self): return self.fuel+self.z_imp**2*self.f_imp+4*self.f_he
    @property
    def cw(self): return 1.5*self.ntot*KEV                           # w = cw T

def p_alpha(T, p):
    return p.f_dep*p.fD*(1-p.fD)*(p.fuel*p.n)**2*sigmav(T, True)*E_ALPHA
def p_fusion(T, p): return p.fD*(1-p.fD)*(p.fuel*p.n)**2*sigmav(T, True)*E_FUS
def p_brem(T, p): return C_BREM*p.n**2*p.zeff*np.sqrt(np.maximum(T, 0))
def tau_E(T, p):
    if p.alpha == 0: return p.tau*np.ones_like(np.asarray(T, float))
    return p.tau*(np.maximum(p.paux+p_alpha(T, p), 1e-3)/p.pref)**(-p.alpha)
def p_transport(T, p): return p.cw*T/tau_E(T, p)
def rhs(T, p):
    """dw/dt [W/m^3]."""
    r = p.paux+p_alpha(T, p)-p_transport(T, p)
    return r if p.rad_in_tau else r-p_brem(T, p)
def dTdt(T, p): return rhs(T, p)/p.cw
def growth(T, p):
    """lambda = d(dT/dt)/dT [1/s] (analytic)."""
    pa = p_alpha(T, p); dpa = pa*dsigmav(T)/_sv(T); tE = tau_E(T, p)
    ph = p.paux+pa
    g = dpa-p.cw/tE*(1+p.alpha*T*dpa/ph)
    if not p.rad_in_tau: g = g-0.5*p_brem(T, p)/T
    return g/p.cw
def Q(T, p): return p_fusion(T, p)/p.paux if p.paux > 0 else np.inf

GRID = np.geomspace(0.05, 100, 4000)
def fixed_points(p, lo=0.05, hi=100.0):
    """All roots of rhs in [lo,hi] with stability; list of (T, lambda)."""
    g = GRID[(GRID >= lo) & (GRID <= hi)]; f = rhs(g, p)
    out = []
    for i in np.flatnonzero(np.sign(f[:-1])*np.sign(f[1:]) < 0):
        T = brentq(lambda x: float(rhs(x, p)), g[i], g[i+1], xtol=1e-13, rtol=1e-13); out.append((T, float(growth(T, p))))
    return out

# ---------------------------------------------------------------- analytic structure in (T, paux)
def loss_nu(T, p):
    """Heating density needed for steady state, L(T), so that fixed points solve paux + p_alpha = L(T).
    For power-degraded confinement the implicit balance p_heat = w/tau(p_heat) is solved in closed form
    if radiation is inside tau, else by iteration on p_heat = p_brem + w/tau(p_heat)."""
    T = np.asarray(T, float); w = p.cw*T
    if p.alpha == 0: return w/p.tau+(0 if p.rad_in_tau else p_brem(T, p))
    k = w*p.pref**(-p.alpha)/p.tau
    x = k**(1/(1-p.alpha))
    if p.rad_in_tau: return x
    b = p_brem(T, p); x = x+b
    for _ in range(80):                                              # Newton on x - b - k x^alpha = 0
        x = np.maximum(x-(x-b-k*x**p.alpha)/(1-p.alpha*k*x**(p.alpha-1)), b+1e-30)
    return x
def paux_of_T(T, p):
    """Steady-state auxiliary power as an explicit function of T: every fixed point lies on this curve."""
    return loss_nu(T, p)-p_alpha(T, p)
def folds(p, lo=1.0, hi=90.0, n=6000):
    """Extrema of paux(T): saddle-node points. Returns list of (T, paux)."""
    T = np.geomspace(lo, hi, n); d = lambda x: (paux_of_T(x*1.0001, p)-paux_of_T(x/1.0001, p))
    f = d(T); return [(t, float(paux_of_T(t, p))) for t in (brentq(d, T[i], T[i+1], xtol=1e-12) for i in np.flatnonzero(f[:-1]*f[1:] < 0))]
def ignition_tau(T, p):
    """tau_ref that makes T a paux=0 fixed point (inverse of the ignition contour)."""
    pa = p_alpha(T, p); net = pa-(0 if p.rad_in_tau else p_brem(T, p))
    return np.where(net > 0, p.cw*T/np.where(net > 0, net, 1)*(pa/p.pref)**p.alpha, np.nan)
def ignition_fold(p):
    """Minimum-tau point of the ignition contour (T, tau): the saddle-node at paux = 0."""
    from scipy.optimize import minimize_scalar
    T = np.geomspace(4.4 if not p.rad_in_tau else 1, 90, 3000); y = ignition_tau(T, p); i = int(np.nanargmin(y))
    r = minimize_scalar(lambda x: float(ignition_tau(x, p)), bounds=(T[max(i-1, 0)], T[min(i+1, 2999)]), method='bounded', options={'xatol': 1e-10})
    return float(r.x), float(r.fun)
def fold_tau(T, p):
    """tau_ref(T) for which T is a fold, i.e. d paux/dT = 0 at fixed tau_ref (NaN if none).
    With L = b + t (b = bremsstrahlung or 0, t = w/tau_E) implicit differentiation of L = b + k T L^alpha gives
    T L' = (b/2 + t)/(1 - alpha t/L), and the fold condition is T L' = S(T) p_alpha. Solved for t by bisection."""
    T = np.asarray(T, float); b = 0*T if p.rad_in_tau else p_brem(T, p); g = p_alpha(T, p)*T*dsigmav(T)/_sv(T)
    if p.rad_in_tau: t = (1-p.alpha)*g
    else:
        lo, hi = np.full(T.shape, 1e-9), np.maximum(g, 1e-6)*2
        F = lambda t: (0.5*b+t)/(1-p.alpha*t/(b+t))-g
        for _ in range(200):
            m = .5*(lo+hi); up = F(m) > 0; hi = np.where(up, m, hi); lo = np.where(up, lo, m)
        t = np.where(g > 0.5*b, .5*(lo+hi), np.nan)
    L = b+t; return np.where(t > 0, p.cw*T/np.where(t > 0, t, 1)*(L/p.pref)**p.alpha, np.nan)
def cusp(p):
    """Cusp in the (paux, tau_ref) plane at fixed density. Along the fold curve d tau/dT = -p_TT/p_Ttau, so the
    cusp (p_T = p_TT = 0) is the minimum of fold_tau(T). Returns dict, or None if there is no interior minimum."""
    T = np.geomspace(1.5, 75, 600); y = fold_tau(T, p)
    if not np.isfinite(y).any(): return None
    i = int(np.nanargmin(y))
    if i in (0, len(T)-1) or not np.isfinite(y[i-1]*y[i+1]): return None
    h = 2e-3; d = lambda x: float(np.log(fold_tau(x*np.exp(h), p)/fold_tau(x*np.exp(-h), p)))
    Tc = brentq(d, T[i-1], T[i+1], xtol=1e-9); t = float(fold_tau(Tc, p)); q = p.with_(tau=t); pa = float(paux_of_T(Tc, q)); Tf, tf = ignition_fold(p)
    return dict(T=float(Tc), tau=t, paux=pa, Q=float(p_fusion(Tc, q)/pa) if pa > 0 else np.inf, T_ign=Tf, tau_ign=tf, ratio=t/tf)
