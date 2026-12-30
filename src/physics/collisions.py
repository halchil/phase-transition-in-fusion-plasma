"""Coulomb-collision quantities: e-i equilibration (NRL formulary form) and alpha slowing down (Stix 1972)."""
import numpy as np
from .constants import E_ALPHA_KEV

def coulomb_log(ne, Te):
    """NRL electron-ion Coulomb logarithm for Te > 10 eV; ne [m^-3], Te [keV]."""
    return 24 - np.log(np.sqrt(ne*1e-6)/(np.maximum(Te, 0.05)*1e3))

def nu_eq(ne, Te, A=2.5, Z2n_over_ne=1.0):
    """Temperature equilibration rate [1/s], dTe/dt = nu (Ti-Te), using Te >> (me/mi) Ti."""
    me, mi = 9.1093837e-28, A*1.67262192e-24
    return 1.8e-19*np.sqrt(me*mi)*ne*1e-6*Z2n_over_ne*coulomb_log(ne, Te)/(mi*np.maximum(Te, 0.05)*1e3)**1.5

def critical_energy(Te, zbar=0.4133):
    """Alpha critical energy [keV]; zbar = sum n_j Z_j^2/(A_j n_e) (= 0.4133 for 50:50 D-T with A = 2.014, 3.016)."""
    return 14.8*4.0*zbar**(2/3)*np.maximum(Te, 0.05)

def ion_heating_fraction(Te, zbar=0.4133):
    """Fraction of alpha energy given to ions: (1/x) int_0^x dy/(1+y^1.5), x = E_alpha/E_crit (closed form)."""
    x = E_ALPHA_KEV/critical_energy(Te, zbar); u = np.sqrt(x)
    F = 2*(np.log((1-u+u*u)/(1+u)**2)/6 + (np.arctan((2*u-1)/np.sqrt(3))+np.pi/6)/np.sqrt(3))
    return F/x

def alpha_slowing_time(ne, Te):
    """Time [s] for an alpha to slow from birth energy to thermal."""
    ts = 6.27e8*4*(np.maximum(Te, 0.05)*1e3)**1.5/(4*ne*1e-6*coulomb_log(ne, Te))
    return ts/3*np.log(1+(E_ALPHA_KEV/critical_energy(Te))**1.5)
