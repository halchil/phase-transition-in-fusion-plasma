"""Cusp normal form with diffusive coupling and local white noise on a periodic 1-D or 2-D lattice:
    d phi = [ r phi - phi^3 + h + D lap(phi) ] dt + sqrt(2 theta dt) xi
Used to ask what WOULD be needed for a statistical phase transition; it is not a tokamak model."""
import numpy as np, numba as nb
@nb.njit(parallel=True, fastmath=True, cache=True)
def run(L, dim, r, h, D, theta, dt, nburn, nsamp, every, seeds):
    """Returns magnetisation samples [seed, sample]."""
    out = np.empty((len(seeds), nsamp))
    for s in nb.prange(len(seeds)):
        np.random.seed(seeds[s]); My = L if dim == 2 else 1; f = np.random.randn(My, L)*0.3; g = np.empty_like(f); a = np.sqrt(2*theta*dt)
        for i in range(nburn+nsamp*every):
            m = 0.0
            for y in range(My):
                u = f[y-1 if y else My-1]; d = f[y+1 if y < My-1 else 0]; c = f[y]; o = g[y]
                for x in range(L):
                    v = c[x]; lap = c[x-1 if x else L-1]+c[x+1 if x < L-1 else 0]-2*v
                    if dim == 2: lap += u[x]+d[x]-2*v
                    v = v+dt*(r*v-v*v*v+h+D*lap)+a*np.random.randn(); o[x] = v; m += v
            f, g = g, f
            j = i-nburn+1
            if j > 0 and j % every == 0: out[s, j//every-1] = m/(L*My)
    return out
