"""Model 4: stochastic Model 1 (alpha=0 or >0, radiation separate or in tau), numba kernels.

Noise enters through measurable quantities, each a relative fluctuation z(t) with standard deviation `sig`
and correlation time `tc` (Ornstein-Uhlenbeck). For tc -> 0 at fixed intensity 2 sig^2 tc the Wong-Zakai limit is the
STRATONOVICH equation; `ito=True` omits the corresponding drift correction, so both readings can be compared.
"""
import numpy as np, numba as nb
from scipy.integrate import cumulative_trapezoid as ct
from ..physics.reactivity import C1, C2, C3, C4, C5, C6, C7, BG, MRC2
from ..physics.constants import E_ALPHA, C_BREM
from . import zero_d as z

@nb.njit(fastmath=True, cache=True)
def sv(T):
    T = min(max(T, 0.05), 100.0)
    th = T/(1-T*(C2+T*(C4+T*C6))/(1+T*(C3+T*(C5+T*C7)))); xi = (BG*BG/(4*th))**(1/3)
    return 1e-6*C1*th*np.sqrt(xi/(MRC2*T**3))*np.exp(-3*xi)
def pack(p):
    """(cw, paux, A_alpha, 1/tau, alpha, pref, brem)"""
    return np.array([p.cw, p.paux, p.f_dep*p.fD*(1-p.fD)*(p.fuel*p.n)**2*E_ALPHA, 1/p.tau, p.alpha, p.pref, 0.0 if p.rad_in_tau else C_BREM*p.n**2*p.zeff])
@nb.njit(fastmath=True, cache=True)
def drift(T, c, zp, zt):
    """dT/dt with relative perturbations zp of p_aux and zt of the loss rate 1/tau."""
    pa = c[2]*sv(T); ph = c[1]*(1+zp)+pa
    k = c[3]*(1+zt)*((max(ph, 1e-3)/c[5])**c[4] if c[4] != 0 else 1.0)
    return (ph-c[6]*np.sqrt(max(T, 0.0)))/c[0]-T*k
@nb.njit(fastmath=True, cache=True)
def path(T0, c, sp, st, tc, dt, n, every, seed, white, ito, Tlo, Thi):
    """One trajectory. Returns (samples, first time T<Tlo or T>Thi, or -1)."""
    np.random.seed(seed); T = T0; zp = zt = 0.0; out = np.empty(n//every); hit = -1.0; a = np.exp(-dt/tc); b = np.sqrt(1-a*a); sq = np.sqrt(2*tc*dt)
    for i in range(n):
        if white:
            gp = sp*c[1]/c[0]*sq; gt = -st*T*c[3]*sq
            T += drift(T, c, 0.0, 0.0)*dt+gp*np.random.randn()+gt*np.random.randn()+(0.0 if ito else 0.5*(st*c[3])**2*2*tc*T*dt)
        else:
            zp = a*zp+b*sp*np.random.randn(); zt = a*zt+b*st*np.random.randn(); T += drift(T, c, zp, zt)*dt
        T = max(T, 0.05)
        if (i+1) % every == 0: out[(i+1)//every-1] = T
        if hit < 0 and (T < Tlo or T > Thi): hit = (i+1)*dt; 
        if hit > 0 and every >= n: break
    return out, hit
@nb.njit(parallel=True, cache=True)
def exits(T0, c, sp, st, tc, dt, n, seeds, white, ito, Tlo, Thi):
    h = np.empty(len(seeds))
    for k in nb.prange(len(seeds)): h[k] = path(T0, c, sp, st, tc, dt, n, n, seeds[k], white, ito, Tlo, Thi)[1]
    return h

def fokker_planck(p, sp, st, tc, ito=False, lo=0.3, hi=90, m=40001):
    """Stationary density on [lo,hi] with reflecting walls for white noise (alpha = 0), analytic quadrature."""
    x = np.linspace(lo, hi, m); f = z.dTdt(x, p); g2 = 2*tc*((sp*p.paux/p.cw)**2+(st*x/p.tau)**2)
    if not ito: f = f+0.5*2*tc*(st/p.tau)**2*x
    lnp = 2*ct(f/g2, x, initial=0)-np.log(g2); d = np.exp(lnp-lnp.max()); return x, d/np.trapezoid(d, x)
def mfpt(p, sp, st, tc, T0, Texit, ito=False, lo=0.3, hi=90, m=40001):
    """Mean first-passage time T0 -> Texit from the backward equation (white noise), reflecting far wall."""
    up = Texit > T0; x = np.linspace(lo, Texit, m) if up else np.linspace(Texit, hi, m)
    f = z.dTdt(x, p); g2 = 2*tc*((sp*p.paux/p.cw)**2+(st*x/p.tau)**2)
    if not ito: f = f+0.5*2*tc*(st/p.tau)**2*x
    U = 2*ct(f/g2, x, initial=0)                                      # psi = exp(U)
    if up: I = np.logaddexp.accumulate(np.log(2/g2*np.gradient(x))+U); y = np.exp(I-U); s = x >= T0
    else: I = np.logaddexp.accumulate((np.log(2/g2*np.gradient(x))+U)[::-1])[::-1]; y = np.exp(I-U); s = x <= T0
    return float(np.trapezoid(y[s], x[s]))
