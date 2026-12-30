"""Model 5: conservative finite-volume radial transport (reaction-diffusion; NOT an MHD tokamak simulation).

    d/dt(w) = (1/r) d/dr( r chi dw/dr ) + p_aux(r) + p_alpha(T) - p_brem(T) - w/tau_loc,   w = c_w T, uniform n
geom=1: cylinder (radius a), geom=0: slab. Inner boundary: zero flux; edge: T = T_edge (or zero flux).
"""
from dataclasses import dataclass, replace
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded, eigh_tridiagonal
from . import zero_d as z
from ..physics.reactivity import dsigmav, _sv

@dataclass(frozen=True)
class PS:
    base: z.P0 = z.P0(alpha=0.0, tau=1e9)
    a: float = 2.0; chi: float = 0.3; tau_loc: float = np.inf; N: int = 200; geom: int = 1; T_edge: float = 0.2
    edge: str = 'dirichlet'; aux_width: float = np.inf
    def with_(self, **k): return replace(self, **k)
class Radial:
    def __init__(s, p):
        s.p = p; N = p.N; s.h = p.a/N; s.rf = np.linspace(0, p.a, N+1); s.r = 0.5*(s.rf[1:]+s.rf[:-1])
        A = s.rf**p.geom; s.V = (s.rf[1:]**(p.geom+1)-s.rf[:-1]**(p.geom+1))/(p.geom+1)
        s.g = p.chi*A[1:-1]/s.h; s.ge = p.chi*A[-1]/(s.h/2) if p.edge == 'dirichlet' else 0.0
        sh = np.exp(-(s.r/p.aux_width)**2); s.paux = p.base.paux*sh/(np.sum(sh*s.V)/np.sum(s.V))
        d = np.zeros(N); d[:-1] -= s.g; d[1:] -= s.g; d[-1] -= s.ge; s.dia = d/s.V-1/p.tau_loc
    def src(s, T): return (s.paux+z.p_alpha(T, s.p.base)-z.p_brem(T, s.p.base))/s.p.base.cw
    def dsrc(s, T): return (z.p_alpha(T, s.p.base)*dsigmav(T)/_sv(T)-0.5*z.p_brem(T, s.p.base)/T)/s.p.base.cw
    def f(s, t, T):
        T = np.maximum(T, 0.02); q = s.g*(T[1:]-T[:-1]); o = np.zeros_like(T); o[:-1] += q; o[1:] -= q; o[-1] += s.ge*(s.p.T_edge-T[-1])
        return o/s.V-T/s.p.tau_loc+s.src(T)
    def bands(s, T):
        ab = np.zeros((3, s.p.N)); ab[0, 1:] = s.g/s.V[:-1]; ab[1] = s.dia+s.dsrc(np.maximum(T, 0.05)); ab[2, :-1] = s.g/s.V[1:]; return ab
    def evolve(s, T0, t, **k):
        k = {'method': 'BDF', 'rtol': 1e-7, 'atol': 1e-9, **k}
        if k['method'] in ('BDF', 'LSODA'): k.setdefault('lband', 1); k.setdefault('uband', 1)
        if k['method'] == 'BDF':
            from scipy.sparse import diags; k.pop('lband'); k.pop('uband')
            k['jac'] = lambda _, T: diags([(b := s.bands(T))[2, :-1], b[1], b[0, 1:]], [-1, 0, 1], format='csc')
        return solve_ivp(s.f, (0, t[-1]), np.broadcast_to(T0, s.p.N).astype(float), t_eval=t, **k)
    def steady(s, T0, it=60):
        T = np.broadcast_to(T0, s.p.N).astype(float).copy()
        for _ in range(it):
            d = solve_banded((1, 1), s.bands(T), -s.f(0, T)); a = min(1, 0.3/np.max(np.abs(d/T))) ; T = T+a*d
            if np.max(np.abs(d/T)) < 1e-11: return T
        return None
    def relax(s, T0, t=60.):
        """Steady state reached dynamically from T0 (stable branch), polished by Newton."""
        return s.steady(s.evolve(T0, np.array([0., t])).y[:, -1])
    def modes(s, T, k=4):
        """Leading eigenvalues/vectors of the linearised operator (symmetrised by cell volumes)."""
        o = s.g/np.sqrt(s.V[:-1]*s.V[1:]); w, v = eigh_tridiagonal(s.dia+s.dsrc(T), o); return w[::-1][:k], (v/np.sqrt(s.V)[:, None])[:, ::-1][:, :k]
    def avg(s, x): return np.sum(x*s.V)/np.sum(s.V)
    def tauE(s, T): return s.avg(T)/(s.ge*(T[-1]-s.p.T_edge)/np.sum(s.V)+s.avg(T)/s.p.tau_loc)
    def balance(s, T):
        """Volume-averaged (dT/dt, source, edge loss, local loss): residual is a discrete conservation check."""
        return s.avg(s.f(0, T)), s.avg(s.src(T)), s.ge*(T[-1]-s.p.T_edge)/np.sum(s.V), s.avg(T)/s.p.tau_loc
