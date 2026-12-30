"""D-T reactivity: Bosch & Hale, Nucl. Fusion 32 (1992) 611, Table VII (reactivity) and Table IV (cross section).

Fit range: 0.2 <= T_i <= 100 keV (stated maximum deviation 0.25 %). Outside that range the functions
return NaN unless `extrapolate=True`, which is used only inside ODE right-hand sides for T < 0.2 keV,
where the reactivity is below 1e-26 m^3/s and dynamically irrelevant.
"""
import numpy as np
BG, MRC2 = 34.3827, 1124656.0
C1, C2, C3, C4, C5, C6, C7 = 1.17302e-9, 1.51361e-2, 7.51886e-2, 4.60643e-3, 1.35000e-2, -1.06750e-4, 1.36600e-5
T_MIN, T_MAX = 0.2, 100.0

def _sv(T):
    r = T*(C2+T*(C4+T*C6))/(1+T*(C3+T*(C5+T*C7)))
    th = T/(1-r)
    xi = (BG**2/(4*th))**(1/3)
    return 1e-6*C1*th*np.sqrt(xi/(MRC2*T**3))*np.exp(-3*xi)

def sigmav(T, extrapolate=False):
    """<sigma v>_DT [m^3/s] for ion temperature T [keV]."""
    T = np.asarray(T, float)
    if extrapolate:
        return _sv(np.clip(T, 0.05, T_MAX))
    return np.where((T >= T_MIN) & (T <= T_MAX), _sv(np.clip(T, T_MIN, T_MAX)), np.nan)

def dsigmav(T):
    """d<sigma v>/dT by 4th-order central difference in ln T (relative error < 1e-9)."""
    T = np.asarray(T, float); h = 1e-3
    f = lambda k: np.log(_sv(T*np.exp(k*h)))
    return _sv(T)/T*(8*(f(1)-f(-1))-(f(2)-f(-2)))/(12*h)

def log_slope(T):
    """S(T) = d ln<sigma v> / d ln T."""
    return np.asarray(T, float)*dsigmav(T)/_sv(np.asarray(T, float))

def cross_section(E):
    """D-T fusion cross section [m^2], E = centre-of-mass energy [keV], valid 0.5-550 keV."""
    A = (6.927e4, 7.454e8, 2.050e6, 5.2002e4, 0.0); B = (6.38e1, -9.95e-1, 6.981e-5, 1.728e-4)
    S = (A[0]+E*(A[1]+E*(A[2]+E*(A[3]+E*A[4]))))/(1+E*(B[0]+E*(B[1]+E*(B[2]+E*B[3]))))
    return 1e-31*S/(E*np.exp(BG/np.sqrt(E)))

def sigmav_integral(T):
    """Independent check: Maxwellian average of cross_section."""
    from scipy.integrate import quad
    c = 2.99792458e8
    I = quad(lambda E: cross_section(E)*E*np.exp(-E/T), 0.5, 550, limit=400, points=[20, 64, 120])[0]
    return np.sqrt(8/(np.pi*MRC2))*c*T**-1.5*I

def sigmav_quadratic(T):
    """Common textbook approximation, 1.1e-24 T^2 m^3/s, intended for 10-20 keV only."""
    return 1.1e-24*np.asarray(T, float)**2
