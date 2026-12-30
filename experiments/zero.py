"""Experiments 01-11, 16(0-D), 18, 19: deterministic 0-D models."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from .common import *
from src.physics import reactivity as rx
from src.models import multi_d as m
from src.visualization.style import *

def exp01(full):
    T = np.geomspace(.2, 100, 400); s = rx.sigmav(T); Ti = np.array([1, 2, 5, 10, 20, 50.]); num = np.array([rx.sigmav_integral(t) for t in Ti]); quad = rx.sigmav_quadratic(T)
    f, (a, b) = fig(); a.loglog(T, s, label='Bosch-Hale fit'); a.loglog(T, quad, '--', label=r'$1.1\times10^{-24}T^2$'); a.plot(Ti, num, 'o', c=C[2], ms=5, label=r'Integral of $\sigma(E)$'); a.set(ylim=(1e-32, 3e-21), xlabel=r'$T_i$ [keV]', ylabel=r'$\langle\sigma v\rangle$ [m$^3$/s]', title='(a) D-T reactivity'); a.legend()
    b.semilogx(T, rx.log_slope(T)); b.set(ylim=(-.5, 8), xlabel=r'$T_i$ [keV]', ylabel=r'$S=d\ln\langle\sigma v\rangle/d\ln T$', title='(b) Logarithmic slope')
    r = {}
    for sv, l in [(1, r'$s=0$: $n\tau$'), (2, r'$s=1$: $nT\tau$'), (3.226, r'$s=2.23$: $\alpha=0.69$')]:
        t = brentq(lambda x: rx.log_slope(x)-sv, .5, 60); r[str(sv)] = t; b.plot(t, sv, 'o', c=C[1], ms=5); b.annotate(f'{l}\n{t:.1f} keV', (t, sv), xytext=(5, 5), textcoords='offset points', fontsize=7)
    save(f, 'fig01_reactivity'); k = (T > 10) & (T < 20)
    table('exp01', dict(T_at_slope=r, integral_ratio=dict(zip(Ti, num/rx.sigmav(Ti))), quad_maxerr_10_20=np.max(abs(quad[k]/s[k]-1)), quad_err_at_5=float(rx.sigmav_quadratic(5)/rx.sigmav(5)-1), T_peak=T[np.argmax(s)])); data('exp01', T=T, sigmav=s, quad=quad, S=rx.log_slope(T))

def exp02(full):
    T = np.geomspace(1, 100, 500); f, (a, b) = fig(); Tf, tf = z.ignition_fold(A); p = A
    a.loglog(T, z.p_alpha(T, p)/1e6, label=r'$p_\alpha$'); a.loglog(T, z.p_brem(T, p)/1e6, label=r'$p_{\rm br}$', c=C[2])
    out = {}
    for k, ls in [(.6, ':'), (1, '-'), (1.5, '--')]:
        q = A.with_(tau=tf*k); a.loglog(T, (z.p_transport(T, q)+z.p_brem(T, q))/1e6, c=C[1], ls=ls, label=rf'loss, $n\tau_E/(n\tau_E)_c={k:g}$'); out[k] = [dict(T=t, lam=l) for t, l in z.fixed_points(q)]
    a.plot(Tf, float(z.p_alpha(Tf, p))/1e6, 'ko', ms=5); a.set(ylim=(1e-5, 5), xlabel='$T$ [keV]', ylabel=r'Power density [MW/m$^3$]', title=r'(a) Power balance, $p_{\rm aux}=0$'); a.legend(fontsize=6.5)
    for s, l, c in [(0, r'$n\tau_E$', C[0]), (1, r'$nT\tau_E$', C[1])]:
        y = z.ignition_tau(T, A)*1e20*T**s; i = np.nanargmin(y); b.semilogx(T, y/np.nanmin(y), c=c, label=f'{l}: min at {T[i]:.1f} keV'); b.plot(T[i], 1, 'o', c=c)
    y = z.ignition_tau(T, B); i = np.nanargmin(y); b.semilogx(T, y/np.nanmin(y), c=C[2], label=rf'$\tau_{{\rm ref}}$ at $\alpha=0.69$: min at {T[i]:.1f} keV'); b.plot(T[i], 1, 'o', c=C[2])
    b.set(ylim=(.9, 7), xlabel='$T$ [keV]', ylabel='Ignition requirement / minimum', title='(b) Ignition contours'); b.legend(fontsize=6.3, loc='upper left', facecolor='w', frameon=True, framealpha=1, edgecolor='none'); save(f, 'fig02_balance')
    tt = np.linspace(8, 30, 22001); table('exp02', dict(T_fold=Tf, ntau_fold=tf*1e20, lam_at_fold=float(z.growth(Tf, A.with_(tau=tf))), T_triple=tt[np.argmin(z.ignition_tau(tt, A)*tt)], triple_min=np.min(z.ignition_tau(tt, A)*tt)*1e20, T_ideal=brentq(lambda x: float(z.p_alpha(x, A)-z.p_brem(x, A)), 2, 8), fixed=out)); data('exp02', T=T, ntau=z.ignition_tau(T, A)*1e20)

BI = A.with_(tau=2.0, paux=5e4)                                 # reference bistable case
def exp03(full):
    p = BI; fp = z.fixed_points(p); f, (a, b) = fig(); D = {}
    for T0 in (1, 3, 5, 6, 6.5, 7, 8, 12, 60, 90):
        s = solve_ivp(lambda t, y: z.dTdt(y, p), (0, 30), [T0], method='DOP853', rtol=1e-10, atol=1e-12, t_eval=np.linspace(0, 30, 400)); a.semilogy(s.t, s.y[0], c=C[0] if T0 < fp[1][0] else C[1], lw=1.1); D[f'T{T0}'] = s.y[0]
    for t, l in fp: a.axhline(t, c=INK, lw=.8, ls='--' if l > 0 else '-')
    a.set(xlabel='$t$ [s]', ylabel='$T$ [keV]', title='(a) Evolution from different $T_0$')
    T = np.linspace(.5, 80, 2000); V = -np.concatenate([[0], np.cumsum(.5*(z.dTdt(T[1:], p)+z.dTdt(T[:-1], p))*np.diff(T))])
    b.plot(T, V); [b.plot(t, np.interp(t, T, V), 'o', c=C[0] if l < 0 else 'w', mec=C[0], ms=6) for t, l in fp]; b.set(xlabel='$T$ [keV]', ylabel=r'$V(T)=-\int F\,dT$ [keV$^2$/s]', title='(b) Effective potential'); save(f, 'fig03_evolution')
    table('exp03', dict(fixed=fp, n_folds=z.folds(p), params='n=1e20, tau=2 s, paux=0.05 MW/m3')); data('exp03', t=np.linspace(0, 30, 400), T=T, V=V, **D)

def nfix(p, taus, pas):
    """Number of paux(T) crossings on a grid."""
    T = np.geomspace(.3, 100, 1500); N = np.zeros((len(pas), len(taus)), int); Th = np.full(N.shape, np.nan)
    for j, t in enumerate(taus):
        y = z.paux_of_T(T, p.with_(tau=t))
        for i, pa in enumerate(pas):
            c = np.flatnonzero((y[:-1]-pa)*(y[1:]-pa) < 0); N[i, j] = len(c); Th[i, j] = T[c[-1]] if len(c) else np.nan
    return N, Th
def fold_lines(p, taus):
    c = z.cusp(p); L = []
    for t in taus:
        F = [x for x in z.folds(p.with_(tau=t)) if x[1] > -1e9]
        if len(F) >= 2: L.append((t, F[0][0], F[0][1], F[1][0], F[1][1]))
    return c, np.array(L)
def exp04(full):
    """Density: fixed tau_E and p_aux, T-n plane of net heating; n scan at three densities."""
    T = np.geomspace(1, 80, 200); n = np.geomspace(1e19, 1e21, 160); tau = 2.0; F = np.array([z.rhs(T, A.with_(n=x, tau=tau, paux=5e4)) for x in n]); f, (a, b) = fig()
    cs = a.contourf(T, n, np.sign(F), levels=[-2, 0, 2], colors=['#dfe9f7', '#fbe0d2']); a.contour(T, n, F, [0], colors=INK, linewidths=1.2); a.set(xscale='log', yscale='log', xlabel='$T$ [keV]', ylabel=r'$n_e$ [m$^{-3}$]', title=r'(a) Sign of $dT/dt$ ($\tau_E=2$ s)'); a.text(1.15, 1.25e19, 'warming ($p_{aux}$)', fontsize=7); a.text(2.2, 1.1e20, 'cooling', fontsize=8); a.text(13, 4e20, 'warming ($p_\\alpha$)', fontsize=7)
    nc = {}
    for i, t in enumerate((1.0, 2.0, 4.0)):
        N = np.geomspace(2e19, 3e20, 200); lo, hi = [], []
        for x in N:
            Fd = [q for q in z.folds(A.with_(n=x, tau=t))]; lo.append(Fd[0][1] if len(Fd) > 1 else np.nan)
        b.loglog(N, np.array(lo)/1e6, label=rf'$\tau_E={t:g}$ s'); nc[t] = z.cusp(A)['tau']*1e20/t
    b.set(xlabel=r'$n_e$ [m$^{-3}$]', ylabel=r'Threshold $p_{\rm aux}$ [MW/m$^3$]', title='(b) Cold-branch fold vs density'); b.legend(); save(f, 'fig04_density'); table('exp04', dict(n_cusp=nc, note='bistability starts at n tau_E = (n tau_E)_cusp; curves begin there')); data('exp04', T=T, n=n, F=F)
def exp05(full):
    f, ax = fig(); R = {}; D = {}
    for a, p, nm, l in [(ax[0], A, 'A', r'(a) constant $\tau_E$, explicit bremsstrahlung'), (ax[1], B, 'B', r'(b) $\tau_E\propto P^{-0.69}$, radiation in $\tau_E$')]:
        c, L = fold_lines(p, np.geomspace(z.cusp(p)['tau']*1.0005, z.ignition_fold(p)[1]*(1.6 if nm == 'A' else 1.06), 120)); t = L[:, 0]/c['tau_ign']; up = np.maximum(L[:, 4], 0)/1e6
        a.fill_between(t, up, L[:, 2]/1e6, color='#fbe0d2', lw=0); a.plot(t, L[:, 2]/1e6, c=C[1], label='cold-branch fold'); a.plot(t[L[:, 4] > 0], L[L[:, 4] > 0, 4]/1e6, c=C[0], label='hot-branch fold'); a.plot(c['ratio'], c['paux']/1e6, 'o', c=INK, ms=6); a.annotate(f"cusp: $T={c['T']:.1f}$ keV, $Q_c={c['Q']:.1f}$", (c['ratio'], c['paux']/1e6), xytext=(8, 6), textcoords='offset points', fontsize=7.5)
        a.axvline(1, c=MUT, lw=.8, ls=':'); a.set(xlabel=r'$\tau_{\rm ref}/\tau_{\rm ref,ign}$', ylabel=r'$p_{\rm aux}$ [MW/m$^3$]', title=l, xlim=(t[0]-(t[-1]-t[0])*.25, t[-1]), ylim=(0, c['paux']/1e6*1.6)); a.legend(loc='upper right', fontsize=6.8); R[nm] = c; D[f'folds_{nm}'] = L
    ax[0].text(1.15, .04, 'bistable', fontsize=8); save(f, 'fig05_phase_diagram')
    ta = np.geomspace(.5, 3, 60); pa = np.linspace(0, 5e5, 60); N, Th = nfix(A, ta, pa); data('exp05', taus=ta, paux=pa, N=N, Thot=Th, **D); table('exp05', R)
def exp06(full):
    f, (a, b) = fig(); R = {}
    for i, k in enumerate((.55, .8, 1.0, 1.3)):
        q = A.with_(tau=z.cusp(A)['tau_ign']*k); T = np.geomspace(1, 90, 1500); y = z.paux_of_T(T, q); s = np.gradient(y, T) > 0; a.plot(np.where(s, y, np.nan)/1e6, T, c=C[i], label=rf'$n\tau_E/(n\tau_E)_{{ign}}={k:g}$'); a.plot(np.where(~s, y, np.nan)/1e6, T, c=C[i], ls=':'); Fd = z.folds(q); R[k] = dict(folds=Fd, Q=[float(z.p_fusion(t, q)/pa) if pa > 0 else None for t, pa in Fd])
    a.set(xlim=(0, .5), yscale='log', ylim=(1, 90), xlabel=r'$p_{\rm aux}$ [MW/m$^3$]', ylabel='$T$ [keV]', title='(a) Steady states (dotted: unstable)'); a.legend(fontsize=6.8)
    T = np.geomspace(3, 60, 600); S = rx.log_slope(T)
    for al, c in [(0, C[0]), (.5, C[1]), (.69, C[2])]:
        fa = 1/((1-al)*S); Qm = np.where(fa < 1, 5*fa/(1-np.minimum(fa, .99999)), np.nan); b.loglog(T, Qm, c=c, label=rf'$\alpha={al:g}$')
        cu = z.cusp(A.with_(alpha=al, rad_in_tau=True)); b.plot(cu['T'], cu['Q'], 'o', c=c, ms=5)
    b.set(ylim=(1, 300), xlim=(2.7, 60), xlabel='$T$ [keV]', ylabel=r'Marginal $Q$', title=r'(b) Marginal stability $f_\alpha(1-\alpha)S=1$'); b.legend(title='circles: cusp', title_fontsize=7, loc='lower right'); save(f, 'fig06_aux'); table('exp06', R)
def loop(p, lo, hi, tr, T0):
    """Triangular sweep of paux; returns up/down T on a common paux grid and loop area."""
    P = lambda t: lo+(hi-lo)*(t/tr if t < tr else 2-t/tr); s = solve_ivp(lambda t, y: z.dTdt(y, p.with_(paux=P(t))), (0, 2*tr), [T0], method='LSODA', rtol=1e-9, atol=1e-10, dense_output=True, max_step=tr/50); g = np.linspace(0, 1, 1500)
    u, d = s.sol(g*tr)[0], s.sol((2-g)*tr)[0]; x = lo+(hi-lo)*g; return x, u, d, float(np.trapezoid(d-u, x)/(hi-lo))
def exp07(full):
    c = z.cusp(A); R = {}; f, ax = fig(3, w=6.9, h=2.5); D = {}; rates = np.geomspace(30, 3e4 if full else 3e3, 10 if full else 6)
    for i, (k, l) in enumerate([(.85, r'monostable, $\tau=0.85\,\tau_{\rm cusp}$'), (1.15, r'bistable, $\tau=1.15\,\tau_{\rm cusp}$')]):
        p = A.with_(tau=c['tau']*k); lo, hi = .3*c['paux'], 1.7*c['paux']; T0 = z.fixed_points(p.with_(paux=lo))[0][0]; ar = []
        for j, tr in enumerate(rates):
            x, u, d, s = loop(p, lo, hi, tr, T0); ar.append(s)
            if j in (0, len(rates)-1): q = C[1] if j == 0 else C[0]; ax[i].plot(x/1e6, u, c=q, label=f'ramp {tr:.0f} s'); ax[i].plot(x/1e6, d, c=q, ls='--'); D[f'k{k}_{j}'] = np.array([x, u, d])
        ax[i].set(xlabel=r'$p_{\rm aux}$ [MW/m$^3$]', ylabel='$T$ [keV]', title='('+'ab'[i]+') '+l.split(',')[0]); ax[i].legend(fontsize=6.5); ar = np.array(ar)
        F = z.folds(p); A0 = 0.0
        if len(F) == 2:                                             # exact quasi-static area
            g = np.linspace(F[1][1], F[0][1], 4001)[1:-1]; h = []
            for pa in g: e = z.fixed_points(p.with_(paux=pa)); h.append(e[-1][0]-e[0][0])
            A0 = float(np.trapezoid(h, g)/(hi-lo))
        ax[2].loglog(1/rates, ar, 'o-', c=C[1-i], label=l.split(',')[0]); ax[2].axhline(A0, c=C[1-i], ls=':') if A0 else None; m_ = -4
        R[k] = dict(ramp=rates, area=ar, static_area=A0, exponent_excess=slope(1/rates[m_:], ar[m_:]-A0))
    ax[2].set(xlabel='1/ramp time [1/s]', ylabel='Loop area [keV]', title='(c) Area vs sweep rate'); ax[2].legend(fontsize=6.5); save(f, 'fig07_hysteresis'); table('exp07', R); data('exp07', **D)
def exp08(full):
    c = z.cusp(A); f, (a, b) = fig(); R = {}
    for i, k in enumerate((.9, .98, 1.02, 1.3)):
        p = A.with_(tau=c['tau_ign']*k); P = lambda t: 5e5 if t < 8 else 0.; s1 = solve_ivp(lambda t, y: z.dTdt(y, p.with_(paux=5e5)), (0, 8), [1.], rtol=1e-9, t_eval=np.linspace(0, 8, 100)); s2 = solve_ivp(lambda t, y: z.dTdt(y, p), (8, 80), s1.y[:, -1], rtol=1e-9, method='LSODA', t_eval=np.linspace(8, 80, 700)); t, T = np.r_[s1.t, s2.t], np.r_[s1.y[0], s2.y[0]]; a.plot(t, T, c=C[i], label=rf'$n\tau_E/(n\tau_E)_{{ign}}={k:g}$'); R[k] = dict(T_off=float(s1.y[0, -1]), T_end=float(T[-1]))
    a.axvline(8, c=MUT, lw=.8, ls=':'); a.set(xlabel='$t$ [s]', ylabel='$T$ [keV]', title='(a) Heating switched off at 8 s'); a.legend(fontsize=6.8)
    eps = np.geomspace(1e-6, 1e-3, 7 if full else 4); tb = []                # bottleneck (ghost) time below the fold
    for e in eps:
        p = A.with_(tau=c['tau_ign']*(1-e)); ev = lambda t, y: y[0]-15; ev.terminal = True; s = solve_ivp(lambda t, y: z.dTdt(y, p), (0, 1e5), [40.], rtol=1e-9, atol=1e-11, method='LSODA', events=ev); tb.append(s.t[-1])
    ex = slope(eps, np.array(tb)); b.loglog(eps, tb, 'o'); b.loglog(eps, tb[0]*(eps/eps[0])**-.5, '--', c=MUT, label=r'slope $-1/2$'); b.set(xlabel=r'$1-n\tau_E/(n\tau_E)_{ign}$', ylabel='Decay time 40$\\to$15 keV [s]', title='(b) Delayed quench past the fold'); b.legend(); save(f, 'fig08_shutdown'); table('exp08', dict(cases=R, bottleneck_exponent=ex)); data('exp08', eps=eps, tb=tb)
def branch(f, y0, p, scale=None, top=6e5, steps=900):
    Y, mu = m.continuation(f, y0, p, 'paux', p.paux, ds=.02, steps=steps, scale=scale, mu_scale=1e5, bounds=(0, top)); ev = np.array([np.sort_complex(np.linalg.eigvals(m.jac(f, y, p.with_(paux=u), scale)))[::-1] for y, u in zip(Y, mu)]); return Y, mu, ev
def exp09(full):
    f, ax = fig(3, w=6.9, h=2.6); R = {}; D = {}
    p1 = A.with_(tau=1.25); T = np.geomspace(1, 90, 1500); y = z.paux_of_T(T, p1); s = np.gradient(y, T) > 0
    ax[0].plot(np.where(s, y, np.nan)/1e6, T); ax[0].plot(np.where(~s, y, np.nan)/1e6, T, ':', c=C[1]); R['M1'] = dict(folds=z.folds(p1))
    p2 = m.P2(tau=1.25, paux=5e4); Y, mu, ev = branch(m.rhs2, m.steady(m.rhs2, [2., 2.], p2), p2); st = ev.real.max(1) < 0; D.update(Y2=Y, mu2=mu, ev2=ev)
    for i, c in ((0, C[0]), (1, C[2])): ax[1].plot(np.where(st, mu, np.nan)/1e6, Y[:, i], c=c, label=('$T_e$', '$T_i$')[i]); ax[1].plot(np.where(~st, mu, np.nan)/1e6, Y[:, i], ':', c=c)
    k = np.flatnonzero(np.diff(np.sign(np.diff(mu))))+1; R['M2'] = dict(folds=[[*Y[i], mu[i]] for i in k], hopf=int(np.sum((np.abs(np.diff((ev.real > 0).sum(1))) == 2))))
    p3 = m.P2(tau=2.2, paux=5e4, hold_ne=False); g = p3.with_(hold_ne=True); y3 = None
    for paux in (5e4, 1e5):
        s3 = solve_ivp(m.rhs3, (0, 400), [3, 3, .48e20, .48e20, .02e20, 1e4], args=(g.with_(paux=paux),), method='LSODA', rtol=1e-9, atol=1e-6); y3 = s3.y[:, -1]; break
    S0 = float(m.terms3(y3, g)['S']); g = g.with_(hold_ne=False, sfuel=S0); y3 = m.steady(m.rhs3, y3, g, m.SCALE3); Y, mu, ev = branch(m.rhs3, y3, g, m.SCALE3, top=8e5); nu = (ev.real > 1e-9).sum(1); st = nu == 0; D.update(Y3=Y, mu3=mu, ev3=ev, sfuel=S0)
    ax[2].plot(np.where(st, mu, np.nan)/1e6, Y[:, 1], c=C[0], label='stable'); ax[2].plot(np.where(nu == 1, mu, np.nan)/1e6, Y[:, 1], ':', c=C[1], label='1 unstable mode'); ax[2].plot(np.where(nu >= 2, mu, np.nan)/1e6, Y[:, 1], '--', c=C[6], label='2 unstable modes')
    R['M3'] = dict(sfuel=S0, max_unstable=int(nu.max()), hopf_points=[dict(Ti=float(Y[i, 1]), paux=float(mu[i]), omega=float(np.abs(ev[i].imag).max())) for i in np.flatnonzero(np.abs(np.diff(nu)) == 2)], folds=[[float(Y[i, 1]), float(mu[i])] for i in np.flatnonzero(np.diff(np.sign(np.diff(mu))))+1])
    for a, t, x in zip(ax, ('(a) Model 1', '(b) Model 2', '(c) Model 3, fixed fuelling'), ((0, .4), (0, .4), (0, .2))): a.set(xlabel=r'$p_{\rm aux}$ [MW/m$^3$]', ylabel='$T$ [keV]', title=t, xlim=x); 
    ax[1].legend(); ax[2].legend(fontsize=6.3); save(f, 'fig09_bifurcation'); table('exp09', R); data('exp09', **D)
def exp10(full):
    """Eigenvalues; Hopf search in Model 3 over ash retention at p_aux=0 with density feedback."""
    f, ax = fig(3, w=6.9, h=2.6); d = np.load(DAT/'exp09.npz') if (DAT/'exp09.npz').exists() else None
    if d is None: exp09(full); d = np.load(DAT/'exp09.npz')
    ax[0].plot(d['Y2'][:, 1], d['ev2'].real[:, 0], label='slow'); ax[0].plot(d['Y2'][:, 1], d['ev2'].real[:, 1], label='fast', c=C[1]); ax[0].axhline(0, c=INK, lw=.7); ax[0].set(xscale='log', ylim=(-12, 1.5), xlabel='$T_i$ [keV]', ylabel=r'Re $\lambda$ [1/s]', title='(a) Model 2 along branch'); ax[0].legend()
    R = dict(scan=[]); rh = np.linspace(2, 14, 49 if full else 13); osc = None; tau = 3.5
    for r in rh:
        p = m.P2(paux=0., tau=tau, rho_he=r, rho_p=3); best = None
        for T0 in (60, 40, 25, 15): 
            y = m.steady(m.rhs3, [T0, T0, .4e20, .4e20, .1e20, 4e5], p, m.SCALE3)
            if y is not None and y[1] > 6 and np.all(y > 0): best = y if best is None or y[1] > best[1] else best
        if best is None: R['scan'].append(dict(rho=r, T=None)); continue
        e = np.linalg.eigvals(m.jac(m.rhs3, best, p, m.SCALE3)); e = e[np.abs(e) > 1e-8]; q = e[np.argmax(e.real)]; R['scan'].append(dict(rho=r, T=best[1], fHe=best[4]/(best[2]+best[3]+2*best[4]), re=q.real, im=abs(q.imag)))
    s = [x for x in R['scan'] if x['T']]; ax[1].plot([x['rho'] for x in s], [x['re'] for x in s], 'o-', ms=3, label=r'Re $\lambda_1$'); ax[1].plot([x['rho'] for x in s], [x['im'] for x in s], 's--', ms=3, c=C[1], label=r'|Im $\lambda_1$|'); ax[1].axhline(0, c=INK, lw=.7); ax[1].set(xlabel=r'$\tau^*_{He}/\tau_E$', ylabel='[1/s]', title='(b) Model 3, ignited', ylim=(-.11, .13)); ax[1].legend(fontsize=6.5, ncol=2)
    cross = [i for i in range(len(s)-1) if s[i]['re'] < 0 <= s[i+1]['re'] and s[i+1]['im'] > 0]; R['hopf_rho'] = s[cross[0]+1]['rho'] if cross else None; R['last_rho_with_burn'] = s[-1]['rho'] if s else None
    base = s[min(len(s)-1, cross[0]+1 if cross else len(s)//2)]; p = m.P2(paux=0., tau=tau, rho_he=base['rho']); y = m.steady(m.rhs3, [base['T']]*2+[.4e20, .4e20, .1e20, 4e5], p, m.SCALE3); T_ = np.linspace(0, 3000, 12000)
    o = solve_ivp(m.rhs3, (0, 3000), y*np.array([1.03, 1.03, 1, 1, 1, 1]), args=(p,), method='LSODA', rtol=1e-9, atol=1e-6, t_eval=T_); ax[2].plot(o.t, o.y[1], lw=1); ax[2].set(xlabel='$t$ [s]', ylabel='$T_i$ [keV]', title='(c) 3 % kick past Hopf', xlim=(0, 700)); R['kick'] = dict(rho=base['rho'], T0=float(y[1]), Tend=float(o.y[1, -1]), Tmin=float(o.y[1].min())); save(f, 'fig10_eigen'); table('exp10', R); data('exp10', t=o.t, Ti=o.y[1])
def exp11(full):
    c = z.cusp(A); f, (a, b) = fig(); R = {}; eps = np.geomspace(1e-5, 1e-1, 13)
    def relax(p, T):                                                # measured from the nonlinear ODE
        l = float(z.growth(T, p)); s = solve_ivp(lambda t, y: z.dTdt(y, p), (0, 3/abs(l)), [T*(1+1e-6)], rtol=1e-12, atol=1e-13, method='DOP853', t_eval=np.linspace(0, 3/abs(l), 30)); d = (s.y[0]-T); return -1/np.polyfit(s.t, np.log(np.abs(d)), 1)[0], -1/l
    t1 = np.array([relax(q := A.with_(tau=c['tau_ign']*(1+e)), z.fixed_points(q, lo=c['T_ign'])[-1][0]) for e in eps]); R['fold'] = slope(eps[:7], t1[:7, 0]); R['maxdev_ode_vs_eig'] = float(np.max(abs(t1[:, 0]/t1[:, 1]-1)))
    def onset(e): q = A.with_(tau=c['tau']*(1-e)); T = z.brentq(lambda x: float(z.growth(x*1.0005, q.with_(paux=float(z.paux_of_T(x*1.0005, q))))-z.growth(x/1.0005, q.with_(paux=float(z.paux_of_T(x/1.0005, q))))), c['T']*.7, c['T']*1.3); q = q.with_(paux=float(z.paux_of_T(T, q))); return relax(q, T)
    t2 = np.array([onset(e) for e in eps]); R['cusp'] = slope(eps[:7], t2[:7, 0])
    a.loglog(eps, t1[:, 0], 'o', label=rf"fold: slope {R['fold'][0]:.3f}"); a.loglog(eps, t2[:, 0], 's', c=C[1], label=rf"cusp: slope {R['cusp'][0]:.3f}"); a.loglog(eps, t1[:, 1], c=C[0], lw=.8); a.loglog(eps, t2[:, 1], c=C[1], lw=.8); a.set(xlabel=r'Relative distance in $n\tau_E$', ylabel='Relaxation time [s]', title='(a) Critical slowing down (ODE vs $-1/\\lambda$)'); a.legend()
    Q = np.geomspace(.1, 100, 300); fa = Q/(Q+5)
    for al, T, k in [(0, 10, 0), (.69, 10, 1), (.69, 7, 2), (.69, 15, 3)]:
        y = 1/(1-(1-al)*fa*rx.log_slope(T)); y[y < 0] = np.nan; b.semilogx(Q, y, c=C[k], label=rf'$\alpha={al:g}$, $T={T}$ keV'); R[f'enh_a{al}_T{T}'] = {q: float(1/(1-(1-al)*q/(q+5)*rx.log_slope(T))) for q in (.33, .65, 1, 2, 5, 10, 11)}
    b.set(ylim=(.9, 6), xlabel='$Q$', ylabel=r'$\tau_{\rm relax}/\tau_E$', title=r'(b) Predicted slowing at finite $Q$'); b.legend(fontsize=6.3, loc='upper left', facecolor='w', frameon=True, framealpha=1, edgecolor='none'); save(f, 'fig11_slowing'); table('exp11', R); data('exp11', eps=eps, fold=t1, cusp=t2)
def exp16(full):
    """Mean-field exponents at the 0-D cusp (beta, gamma, delta) with an explicit scaling window."""
    c = z.cusp(A); R = {}; f, ax = fig(3, w=6.9, h=2.5); e = np.geomspace(1e-4, 1e-1, 13); dT = []
    for x in e:                                                     # beta: half jump at the Maxwell-like midpoint of the two folds
        q = A.with_(tau=c['tau']*(1+x)); F = z.folds(q); r = z.fixed_points(q.with_(paux=.5*(F[0][1]+F[1][1]))); dT.append((r[-1][0]-r[0][0])/2/c['T'])
    dT = np.array(dT); R['beta'] = slope(e[:7], dT[:7]); h = np.geomspace(1e-5, 1e-1, 13); q = A.with_(tau=c['tau']); up = np.array([z.fixed_points(q.with_(paux=c['paux']*(1+x)))[-1][0]/c['T']-1 for x in h]); dn = np.array([1-z.fixed_points(q.with_(paux=c['paux']*(1-x)))[0][0]/c['T'] for x in h]); md = .5*(up+dn); R['delta_inv'] = slope(h[:7], md[:7])
    chi = []
    for x in e: q = A.with_(tau=c['tau']*(1-x)); T = np.linspace(.8, 1.2, 20001)*c['T']; chi.append(1/np.min(np.gradient(z.paux_of_T(T, q), T))*c['paux']/c['T'])
    chi = np.array(chi); R['gamma'] = slope(e[:9], chi[:9])
    for a, x, y, nm, l in [(ax[0], e, dT, 'beta', r'$\tau/\tau_c-1$'), (ax[1], h, md, 'delta_inv', r'$|p_{\rm aux}/p_c-1|$'), (ax[2], e, chi, 'gamma', r'$1-\tau/\tau_c$')]: a.loglog(x, y, 'o'); a.loglog(x, y[0]*(x/x[0])**R[nm][0], c=MUT, lw=1); a.set(xlabel=l, title={'beta': rf"(a) $\beta={R['beta'][0]:.3f}$", 'delta_inv': rf"(b) $1/\delta={R['delta_inv'][0]:.3f}$", 'gamma': rf"(c) $\gamma={-R['gamma'][0]:.3f}$"}[nm], ylabel={'beta': r'$\Delta T/2T_c$', 'delta_inv': r'$|T-T_c|/T_c$', 'gamma': r'max $\partial\ln T/\partial\ln p$'}[nm])
    save(f, 'fig16_exponents'); table('exp16', R)
def exp18(full):
    f, (a, b) = fig(); R = {}
    for i, (Z, nm, mx) in enumerate([(4, 'Be', .12), (6, 'C', .07), (10, 'Ne', .03)]):
        F = np.linspace(0, mx, 16); y = [z.ignition_fold(A.with_(f_imp=x, z_imp=Z)) for x in F]; a.plot(F*100, [v[1] for v in y], c=C[i], label=nm); R[nm] = dict(f=F, ntau=[v[1]*1e20 for v in y], T=[v[0] for v in y])
    F = np.linspace(0, .2, 16); y = [z.ignition_fold(A.with_(f_he=x)) for x in F]; a.plot(F*100, [v[1] for v in y], '--', c=C[3], label='He ash'); R['He'] = dict(f=F, ntau=[v[1]*1e20 for v in y]); a.set(xlabel='$n_Z/n_e$ [%]', ylabel=r'$(n\tau_E)_{ign}$ [$10^{20}$ s m$^{-3}$]', title='(a) Ignition fold vs dilution', ylim=(1, 6)); a.legend()
    Q = [z.cusp(A.with_(f_imp=x))['Q'] for x in np.linspace(0, .1, 6)]; Qb = [z.cusp(B.with_(f_imp=x))['Q'] for x in np.linspace(0, .1, 6)]; b.plot(np.linspace(0, 10, 6), Q, 'o-', label=r'const. $\tau_E$, explicit brems.'); b.plot(np.linspace(0, 10, 6), Qb, 's-', c=C[1], label=r'$\alpha=0.69$, radiation in $\tau_E$'); b.set(xlabel='Be fraction [%]', ylabel='$Q_c$ at cusp', title='(b) Critical $Q$ vs impurity', ylim=(0, None)); b.legend(); save(f, 'fig18_impurity'); R['Qc_A'] = Q; R['Qc_B'] = Qb; table('exp18', R)
def exp19(full):
    f, (a, b) = fig(); R = {}; p = m.P2(paux=0., tau=3.0, rho_he=5); y = m.steady(m.rhs3, [30, 30, .4e20, .4e20, .1e20, 5e5], p, m.SCALE3); R['steady'] = y; S0 = float(m.terms3(y, p)['S']); R['S0'] = S0; g = p.with_(hold_ne=False); t = np.linspace(0, 200, 1200); D = {}
    for i, k in enumerate((1.0, .8, .6, .4)):
        s = solve_ivp(m.rhs3, (0, 200), y, args=(g.with_(sfuel=S0*k),), method='LSODA', rtol=1e-9, atol=1e-6, t_eval=t); a.plot(t, s.y[1], c=C[i], label=f'fuelling {k*100:.0f} %'); R[f'fuel{k}'] = dict(Tend=float(s.y[1, -1]), nend=float((s.y[2]+s.y[3])[-1])); D[f'k{k}'] = s.y
    a.set(xlabel='$t$ [s]', ylabel='$T_i$ [keV]', title='(a) Step change of fuelling'); a.legend()
    rh = np.arange(1, 25, 1.0 if full else 2.0); mt = []
    for r in rh:
        t_ = None
        for tau in np.geomspace(1.4, 60, 60 if full else 30):
            q = m.P2(paux=0., tau=tau, rho_he=r); ok = any((v := m.steady(m.rhs3, [T0, T0, .4e20, .4e20, .08e20, 4e5], q, m.SCALE3)) is not None and v[1] > 5 and np.all(v > 0) for T0 in (12, 20, 35))
            if ok: t_ = tau; break
        mt.append(np.nan if t_ is None else t_)
    b.semilogy(rh, mt, 'o-', ms=3); b.set(xlabel=r'$\tau^*_{He}/\tau_E$', ylabel=r'Min. $\tau_E$ for ignition [s]', title='(b) Ash accumulation limit'); ok = np.isfinite(mt); R['rho_max_ignition'] = float(rh[ok].max()); R['min_tau'] = mt; R['rho'] = rh; save(f, 'fig19_ash'); table('exp19', R); data('exp19', t=t, **D)
def exp21(full):
    """Universal critical Q(alpha), propagation of the HDB5 alpha uncertainty, Sobol sensitivity."""
    from SALib.sample import sobol as ss; from SALib.analyze import sobol as sa
    al = np.linspace(0, .84, 22); q = {k: [z.cusp(A.with_(alpha=x, rad_in_tau=r)) for x in al] for k, r in (('sep', False), ('in', True))}; f, ax = fig(3, w=6.9, h=2.7)
    for k, c, l in (('sep', C[0], 'explicit brems.'), ('in', C[1], r'radiation in $\tau_E$')): ax[0].semilogy(al, [x['Q'] if x else np.nan for x in q[k]], c=c, label=l); ax[1].plot(al, [x['T'] if x else np.nan for x in q[k]], c=c, label=l); ax[1].plot(al, [x['T_ign'] if x else np.nan for x in q[k]], c=c, ls='--')
    R = dict(alpha=al, Q_sep=[x['Q'] if x else None for x in q['sep']], Q_in=[x['Q'] if x else None for x in q['in']], T_sep=[x['T'] if x else None for x in q['sep']], T_in=[x['T'] if x else None for x in q['in']])
    from src.validation.hdb5 import analyse; h = analyse(1000 if full else 200)[0]; ab = np.clip(np.array(h['alpha_boot']), 0, .84)
    for k in ('sep', 'in'): v = np.interp(ab, al, [x['Q'] if x else np.nan for x in q[k]]); R[f'Qc_ci_{k}'] = np.nanpercentile(v, [2.5, 50, 97.5])
    # independence of n, p_ref, tau units
    R['universality'] = [z.cusp(A.with_(alpha=.69, rad_in_tau=True, n=n, pref=pr))['Q'] for n, pr in ((3e19, 1e5), (1e20, 3e4), (4e20, 1e6))]
    ax[0].axvspan(*h['alpha_boot_ci95'], color='#e8e8e8', lw=0); ax[0].set(xlabel=r'power degradation $\alpha$', ylabel=r'$Q_c$', title='(a) Critical $Q$ (grey: 95 % CI)'); ax[0].legend(fontsize=6.5); ax[1].set(xlabel=r'power degradation $\alpha$', ylabel='$T$ [keV]', title='(b) Cusp (-), ignition fold (--)')
    P = dict(num_vars=5, names=['alpha', 'f_He', 'f_Be', 'f_dep', 'f_D'], bounds=[[.5, .75], [0, .08], [0, .03], [.85, 1], [.4, .6]]); X = ss.sample(P, 128 if full else 16, calc_second_order=False, seed=1); Y = []
    for x in X:
        c = z.cusp(A.with_(alpha=x[0], f_he=x[1], f_imp=x[2], f_dep=x[3], fD=x[4])); Y.append((np.log(c['Q']), np.log(c['tau_ign'])) if c else (np.nan, np.nan))
    Y = np.array(Y); R['sobol_nan'] = int(np.isnan(Y).any(1).sum()); Y = np.where(np.isnan(Y), np.nanmean(Y, 0), Y); w = .38
    for j, (nm, c) in enumerate((('ln Qc', C[0]), ('ln tau_ign', C[1]))): r = sa.analyze(P, Y[:, j], calc_second_order=False, seed=1); R['sobol_'+nm] = dict(names=P['names'], ST=r['ST'], ST_conf=r['ST_conf'], S1=r['S1']); ax[2].barh(np.arange(5)+(j-.5)*w, r['ST'], w*.9, xerr=r['ST_conf'], color=c, label=(r'$\ln Q_c$', r'$\ln\tau_{ign}$')[j], error_kw=dict(lw=.8))
    ax[2].set(yticks=range(5), yticklabels=[r'$\alpha$', '$f_{He}$', '$f_{Be}$', '$f_{dep}$', '$f_D$'], xlabel='Total Sobol index', title='(c) Sensitivity'); ax[2].legend(fontsize=6.5); save(f, 'fig21_universal'); table('exp21', R)
def exp23(full):
    """Model 2 phase plane."""
    p = m.P2(tau=1.6, paux=1.2e5); g = np.geomspace(1.5, 70, 70); X, Y = np.meshgrid(g, g); U, V = m.rhs2(0, np.array([X, Y]), p); f, (a, b) = fig(); a.contour(X, Y, U, [0], colors=C[0]); a.contour(X, Y, V, [0], colors=C[1]); R = []
    for T0 in (3, 9, 12, 16, 25, 40, 60):
        s = m.steady(m.rhs2, [T0, T0], p)
        if s is not None and not any(np.allclose(s, r['y'], rtol=1e-4) for r in R): e = np.linalg.eigvals(m.jac(m.rhs2, s, p)); R.append(dict(y=s, ev=e.real)); a.plot(*s, 'o', c=INK if e.real.max() < 0 else 'w', mec=INK, ms=6)
    for y0 in ([2, 20], [30, 3], [8, 14], [16, 9], [60, 20], [20, 60], [2, 9]): s = solve_ivp(m.rhs2, (0, 30), y0, args=(p,), rtol=1e-8); a.plot(*s.y, c=MUT, lw=.8)
    a.set(xscale='log', yscale='log', xlim=(1.5, 70), ylim=(1.5, 70), xlabel='$T_e$ [keV]', ylabel='$T_i$ [keV]', title='(a) Nullclines $T_e$ (blue), $T_i$ (orange)'); from src.physics import collisions as co; T = np.geomspace(1, 100, 200); b.semilogx(T, co.ion_heating_fraction(T)); b.set(xlabel='$T_e$ [keV]', ylabel='Fraction to ions', title='(b) Stix ion-heating fraction', ylim=(0, 1)); save(f, 'fig23_phase_plane'); table('exp23', dict(fixed=[dict(Te=r['y'][0], Ti=r['y'][1], ev=r['ev']) for r in R], fi_at_10=float(co.ion_heating_fraction(10.)), fi_at_20=float(co.ion_heating_fraction(20.))))
