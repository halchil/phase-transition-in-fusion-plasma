"""Model 6 (EXPLORATORY): Kim-Diamond predator-prey L-H model, PRL 90 (2003) 185006, coupled to Model 1.

Turbulence E, zonal flow V, pressure gradient N (dimensionless; coefficients are those commonly used with that
model, not fitted to any device). Coupling assumptions introduced here (not from the literature):
  Q_drive = q0 * p_heat/p_LH ;  tau_E = tau_L [1 + (H-1) h],  dh/dt = (h_inf(E)-h)/t_h.
"""
import numpy as np
from scipy.integrate import solve_ivp
from . import zero_d as z
C = dict(a1=0.2, a2=0.7, a3=0.7, b1=1.5, b2=1.0, b3=1.0, c1=1.0, c2=0.5, d=1.0)
def kd(E, V, N, Q, c=C):
    s = c['d']*N*N
    # constant seed 1e-7: background fluctuations that keep E and V from decaying to numerical zero in H-mode
    return np.array([1e-7+E*N-c['a1']*E*E-c['a2']*s*s*E-c['a3']*V*V*E, 1e-7+c['b1']*E*V/(1+c['b2']*s*s)-c['b3']*V, -c['c1']*E*N-c['c2']*N+Q])
def kd_ramp(Qf, tend, y0=(0.01, 0.01, 0.0), n=4000):
    """Ramp of the drive Q."""
    f = lambda t, y: kd(y[0], y[1], y[2], Qf(t)); t = np.linspace(0, tend, n)
    return solve_ivp(f, (0, tend), y0, t_eval=t, method='LSODA', rtol=1e-8, atol=1e-10)
def coupled(p, paux_t, tend, y0, H=2.0, p_LH=6e4, q0=0.55, t_fast=0.01, t_h=0.3, coupled_to_alpha=True, n=4000):
    """y = [T, h, E, V, N]. With coupled_to_alpha=False only p_aux drives the L-H model."""
    def f(t, y):
        T, h, E, V, N = y; pa = float(z.p_alpha(max(T, 0.05), p)); px = paux_t(t)
        ph = px+(pa if coupled_to_alpha else 0.0); q = p.with_(paux=px, tau=p.tau*(1+(H-1)*h)); k = kd(E, V, N, q0*ph/p_LH)/t_fast
        return [float(z.dTdt(max(T, 0.05), q)), (1/(1+(E/0.1)**2)*(N > 0.5)-h)/t_h, *k]
    return solve_ivp(f, (0, tend), y0, t_eval=np.linspace(0, tend, n), method='LSODA', rtol=1e-6, atol=1e-9, max_step=0.05)
