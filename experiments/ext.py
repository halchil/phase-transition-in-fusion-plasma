"""Experiments 12-15, 17, 20, 22, 24, 25: stochastic, spatial, finite-size, L-H, data comparison, numerics."""
import re, time, numpy as np, pandas as pd
from scipy.integrate import solve_ivp
from scipy.signal import welch
from scipy.optimize import brentq
from .common import *
from src.models import stochastic as st, spatial as sp, lh, lattice as la, multi_d as m
from src.visualization.style import *

def exp12(full):
    """Variance, autocorrelation and spectra approaching the ignition fold from the burning side."""
    c = z.cusp(A); eps = np.array([.3, .1, .03, .01, .003]); sH, tc, dt = 0.001, .05, .005; R = dict(sig_loss=sH, tc=tc, eps=eps); f, ax = fig(3, w=6.9, h=2.6); V, Vt, TA, L = [], [], [], []; n = int(2e7 if full else 2e6)
    for j, e in enumerate(eps):
        p = A.with_(tau=c['tau_ign']*(1+e)); T, lam = z.fixed_points(p, lo=c['T_ign'])[-1]; k = -lam; g = sH*T/p.tau; X = [st.path(T, st.pack(p), 0., sH, tc, dt, n//4, 10, 100+s, False, False, 0., 1e9)[0][5000:] for s in range(4)]
        v = [x.var() for x in X]; V.append((np.mean(v), np.std(v)/2)); Vt.append(g*g*tc/(k*(1+k*tc))); L.append(k); lag = np.arange(0, int(6/k/.05), max(1, int(.05/k/.05))); ac = np.mean([[np.mean((x[:len(x)-l]-x.mean())*(x[l:]-x.mean()))/x.var() for l in lag] for x in X], 0); q = (ac > .1) & (lag*.05 > 3*tc); TA.append(-1/np.polyfit(lag[q]*.05, np.log(ac[q]), 1)[0]); ax[1].plot(lag*.05*k, ac, c=C[j], label=f'{e:g}')
        if j in (0, 2, 4): F, S = welch(X[0]-X[0].mean(), 20., nperseg=2**15 if full else 2**13); ax[2].loglog(F[1:], S[1:], c=C[j], lw=.9, label=rf'$\epsilon={e:g}$')
    V = np.array(V); ax[0].errorbar(eps, V[:, 0], V[:, 1], fmt='o', label='simulation'); ax[0].loglog(eps, Vt, c=MUT, lw=1, label='linear theory'); ax[0].set(xlabel=r'$\epsilon=n\tau_E/(n\tau_E)_{ign}-1$', ylabel=r'Var $T$ [keV$^2$]', title='(a) Variance', yscale='log', xscale='log'); ax[0].legend(); x = np.linspace(0, 6, 50); ax[1].plot(x, np.exp(-x), 'k:', lw=1); ax[1].set(xlabel=r'lag $\times|\lambda|$', ylabel='autocorrelation', title='(b) ACF'); ax[1].legend(title=r'$\epsilon$', fontsize=6.5); ax[2].set(xlabel='$f$ [Hz]', ylabel=r'PSD [keV$^2$/Hz]', title='(c) Spectra', ylim=(1e-9, None)); ax[2].legend(fontsize=6.5); save(f, 'fig12_fluctuations')
    R.update(var=V[:, 0], var_se=V[:, 1], var_theory=Vt, tau_ac=TA, inv_lambda=1/np.array(L), var_exp=slope(eps, V[:, 0]), tac_exp=slope(eps, np.array(TA))); table('exp12', R)

SB = A.with_(tau=1.15*1.0353444858890557, paux=2.95e5)           # bistable state used for escape statistics
def exp13(full):
    F = z.folds(SB); p = SB.with_(paux=.5*(F[0][1]+F[1][1])); fp = z.fixed_points(p); lo, un, hi = [x[0] for x in fp]; tc = .02; c = st.pack(p); ns = 1200 if full else 300; seeds = np.arange(ns)+7; f, ax = fig(3, w=6.9, h=2.6); R = dict(fixed=fp, tc=tc, paux=p.paux, tau=p.tau, n_seeds=ns, rows=[]); sg = np.array([.35, .4, .5, .6, .8]); dt = 2e-3; N = int(400/dt)
    kw = dict(Tlo=0., Thi=un)
    for s in sg:
        r = dict(sigma=s)
        for nm, w, it in (('colored', False, False), ('strat', True, False), ('ito', True, True)):
            h = st.exits(lo, c, 0., s, tc, dt, N, seeds, w, it, 0., un); nh = (h > 0).sum(); tot = h[h > 0].sum()+(h < 0).sum()*400; r[nm] = tot/max(nh, 1); r[nm+'_se'] = r[nm]/np.sqrt(max(nh, 1)); r[nm+'_n'] = nh
        r['fp_strat'] = st.mfpt(p, 0., s, tc, lo, un); r['fp_ito'] = st.mfpt(p, 0., s, tc, lo, un, ito=True); h = st.exits(hi, c, 0., s, tc, dt, N, seeds+10**5, True, False, un, 1e9); nh = (h > 0).sum(); r['quench'] = (h[h > 0].sum()+(h < 0).sum()*400)/max(nh, 1); r['quench_n'] = nh; r['fp_quench'] = st.mfpt(p, 0., s, tc, hi, un); R['rows'].append(r)
    q = R['rows']; q_ = q; q = [r for r in q if min(r['strat_n'], r['ito_n'], r['colored_n']) >= 20]; sg = np.array([r['sigma'] for r in q]); ax[0].errorbar(1/sg**2, [r['strat'] for r in q], [2*r['strat_se'] for r in q], fmt='o', label='white, Stratonovich'); ax[0].errorbar(1/sg**2, [r['ito'] for r in q], [2*r['ito_se'] for r in q], fmt='s', c=C[1], label='white, Itô'); ax[0].errorbar(1/sg**2, [r['colored'] for r in q], [2*r['colored_se'] for r in q], fmt='^', c=C[2], label='OU, 20 ms'); ax[0].semilogy(1/sg**2, [r['fp_strat'] for r in q], c=C[0], lw=1); ax[0].semilogy(1/sg**2, [r['fp_ito'] for r in q], c=C[1], lw=1); ax[0].set(xlabel=r'$1/\sigma^2$', ylabel='Mean time to runaway [s]', title='(a) Escape time'); ax[0].legend(fontsize=6)
    s = .6; X = np.concatenate([st.path(T0, c, 0., s, tc, dt, int((4e6 if full else 1e6)), 20, k, True, False, 0., 1e9)[0][500:] for k in range(4) for T0 in (lo, hi)]); ax[1].hist(X, np.linspace(2, 50, 80), density=True, color='#bcd5f5', label='simulation'); x, d = st.fokker_planck(p, 0., s, tc); ax[1].plot(x, d, c=C[0], label='Fokker-Planck'); x2, d2 = st.fokker_planck(p, 0., s, tc, ito=True); ax[1].plot(x2, d2, '--', c=C[1], label='Itô reading'); ax[1].set(xlim=(2, 50), xlabel='$T$ [keV]', ylabel='probability density', title=rf'(b) Density, $\sigma={s}$'); ax[1].legend(fontsize=6); R['burn_occupancy_fp'] = float(np.trapezoid(d[x > un], x[x > un])); R['burn_occupancy_mc'] = float((X > un).mean())
    g = np.linspace(F[1][1]*1.0002, F[0][1]*.9998, 15); tt = np.linspace(0, 10, 4)
    for i, sg_ in enumerate((.1, .2, .4)):
        o = []; gg = np.linspace(F[1][1]*.9, F[0][1]*1.1, 41)
        for pa in gg: x, d = st.fokker_planck(p.with_(paux=pa), 0., sg_, tc); r = z.fixed_points(p.with_(paux=pa)); cut = r[1][0] if len(r) == 3 else un; o.append(np.trapezoid(np.where(x > cut, d, 0), x))
        ax[2].plot(gg/1e6, o, c=C[i], label=rf'$\sigma={sg_}$'); R[f'occ_{sg_}'] = o
    R['occ_paux'] = gg; R['escape_small_noise'] = {q_: dict(runaway=st.mfpt(p, 0., q_, tc, lo, un), quench=st.mfpt(p, 0., q_, tc, hi, un)) for q_ in (.05, .1, .2, .3)}; ax[2].set(xlabel=r'$p_{\rm aux}$ [MW/m$^3$]', ylabel='burn-state occupancy', title='(c) Occupation'); ax[2].legend(fontsize=6.5); save(f, 'fig13_escape'); table('exp13', R)

def maxwell(tau_loc, n=1e20):
    """paux at which int F dT between the two stable roots vanishes (equal-area rule for constant heat capacity)."""
    b = A.with_(tau=tau_loc, n=n); Fd = z.folds(b)
    def area(pa): q = b.with_(paux=pa); r = z.fixed_points(q); T = np.linspace(r[0][0], r[-1][0], 4001); return np.trapezoid(z.dTdt(T, q), T)
    a, c = Fd[1][1]+1, Fd[0][1]-1
    return b, Fd, (brentq(area, a, c) if area(a)*area(c) < 0 else None)
def front(b, pa, chi=.2, a=12., N=600, T=None):
    q = b.with_(paux=pa); r = z.fixed_points(q); S = sp.Radial(sp.PS(base=q.with_(tau=1e9), a=a, chi=chi, tau_loc=b.tau, N=N, geom=0, edge='neumann')); T0 = np.where(S.r < a/2, r[-1][0], r[0][0]); t = np.linspace(0, 30, 121); s = S.evolve(T0, t); mid = r[1][0]; x = np.array([np.interp(-mid, -y, S.r) for y in s.y.T]); k = (x > .15*a) & (x < .85*a) & (t > 8); return S.r, t, s.y, x, (np.polyfit(t[k], x[k], 1)[0] if k.sum() > 4 else np.nan)
def exp14(full):
    f, ax = fig(3, w=6.9, h=2.6); R = {}; b0 = A.with_(paux=3e5, tau=1e9); S = sp.Radial(sp.PS(base=b0, a=2., chi=.6, N=200, aux_width=.8)); t = np.linspace(0, 12, 61); s = S.evolve(1.0, t); D = dict(r=S.r, t=t, T=s.y.T)
    for i, k in enumerate((0, 10, 20, 30, 60)): ax[0].plot(S.r, s.y[:, k], c=plt.cm.Blues(.35+.15*i), label=f'{t[k]:.0f} s')
    ax[0].set(xlabel='$r$ [m]', ylabel='$T$ [keV]', title='(a) Radial ignition, $a=2$ m'); ax[0].legend(fontsize=6.3); bal = S.balance(s.y[:, -1]); R['radial'] = dict(T0_end=s.y[0, -1], avg_end=S.avg(s.y[:, -1]), balance=bal, tauE_end=S.tauE(s.y[:, -1]))
    b, Fd, pm = maxwell(1.4); R['maxwell_paux'] = pm; R['folds'] = Fd; pas = np.linspace(Fd[1][1]*1.02, Fd[0][1]*.98, 9 if full else 5); v = []
    for pa in pas: v.append(front(b, pa)[4])
    v = np.array(v); ax[1].plot(pas/1e6, v, 'o-'); ax[1].axhline(0, c=INK, lw=.7); ax[1].axvline(pm/1e6, c=C[1], ls='--', label='equal-area point') if pm else None; ax[1].set(xlabel=r'$p_{\rm aux}$ [MW/m$^3$]', ylabel='front speed [m/s]', title='(b) Front speed (slab)'); ax[1].legend(fontsize=6.5); R['front'] = dict(paux=pas, v=v); k = np.flatnonzero(np.diff(np.sign(v))); R['v0_paux'] = float(np.interp(0, v[k[0]:k[0]+2], pas[k[0]:k[0]+2])) if len(k) else None
    pa = pas[-3 if full else -2]; ch = np.array([.05, .1, .2, .4]); vv = [front(b, pa, chi=x)[4] for x in ch]; R['v_chi_exponent'] = slope(ch, np.array(vv)); r, t, Y, x, _ = front(b, pa); D.update(fr=r, ft=t, fT=Y.T); im = ax[2].pcolormesh(r, t, Y.T, cmap='Blues', shading='auto', rasterized=True); plt.colorbar(im, ax=ax[2], label='$T$ [keV]'); ax[2].plot(x, t, c=C[1], lw=1); ax[2].set(xlabel='$x$ [m]', ylabel='$t$ [s]', title='(c) Propagating front', xlim=(0, 12)); ax[2].grid(False); save(f, 'fig14_spatial')
    # critical radius of a cylindrical hot region (bisection), compared with the curvature estimate chi/v
    q = b.with_(paux=pa); r_ = z.fixed_points(q); S = sp.Radial(sp.PS(base=q.with_(tau=1e9), a=8., chi=.2, tau_loc=b.tau, N=400, geom=1, edge='neumann')); lo_, hi_ = .1, 5.
    for _ in range(14):
        mid = .5*(lo_+hi_); T = S.evolve(np.where(S.r < mid, r_[-1][0], r_[0][0]), np.array([0, 25.])).y[:, -1]; grow = T[0] > r_[1][0]; lo_, hi_ = (lo_, mid) if grow else (mid, hi_)
    Rc = .5*(lo_+hi_); vf = front(b, pa)[4]; R['critical_radius'] = dict(Rc=Rc, chi_over_v=.2/vf, v=vf, paux=pa)
    # 2-D disc (Cartesian, explicit): off-centre hot spots of two radii -> ignite / extinguish
    N = 120; h = 9./N; g = (np.arange(N)+.5)*h-4.5; X, Y = np.meshgrid(g, g); mask = X**2+Y**2 < 4.4**2; q = b.with_(paux=pa); r_ = z.fixed_points(q); G = {}
    for nm, rad in (('ignite', 1.35*Rc), ('quench', .7*Rc)):
        T = np.where((X-1.)**2+Y**2 < rad**2, r_[-1][0], r_[0][0]); dt = .2*h*h/.2; nt = int(12/dt); fr = []
        for i in range(nt+1):
            if i % (nt//40) == 0: fr.append(np.where(mask, T, 0.).astype('f4').copy())
            lap = sum(np.where(np.roll(mask, sh, ax_), np.roll(T, sh, ax_)-T, 0) for sh, ax_ in ((1, 0), (-1, 0), (1, 1), (-1, 1)))/h**2; T = np.where(mask, T+dt*(.2*lap+z.dTdt(T, q)), r_[0][0])
        G[nm] = np.array(fr); R['disc_'+nm] = dict(radius=rad, T_mean_end=float(T[mask].mean()), hot_fraction=float((T[mask] > r_[1][0]).mean()))
    D.update(d_ignite=G['ignite'], d_quench=G['quench']); R['disc_grid'] = N; table('exp14', R); data('exp14', **D)

def exp15(full):
    """(a,b) physical radial model: spectrum at the ignition fold vs size a; (c,d) normal-form lattices in 1-D and 2-D."""
    f, ax = fig(2, 2, h=2.5); ax = ax.ravel(); R = dict(size=[]); chi = .45
    def ign_fold(a, tl, N=160):
        """largest-T branch followed down in density until Newton fails (fold), paux=0."""
        g = lambda n: sp.Radial(sp.PS(base=z.P0(n=n, tau=1e9), a=a, chi=chi, tau_loc=tl, N=N)); rate = 1/tl+5.78*chi/a**2; n = 4e20*rate; T = g(n).relax(40*(1-(np.arange(N)/N)**2)+1, 60/rate)
        if T is None or T[0] < 5: return None
        s = .9
        while 1-s > 1e-7:
            U = g(n*s).steady(T)
            if U is not None and U[0] > 6 and g(n*s).modes(U, 1)[0][0] < 0: T, n = U, n*s
            else: s = 1-(1-s)/2
        S = g(n); return n, T, S
    for tl, nm in ((np.inf, 'transport only'), (1.0, r'with local loss $\tau_{loc}=1$ s')):
        gp = []
        for a in ((.7, 1, 2, 4, 8, 16) if full else (1, 4)):
            r = ign_fold(a, tl)
            if r is None: continue
            n, T, S = r; w = S.modes(T)[0]; tE = S.tauE(T); R['size'].append(dict(kind=nm, a=a, n=n, tauE=tE, ntau=n*tE, Tavg=S.avg(T), lam=w)); gp.append((a, -w[1]*a*a/chi, -w[1]*tE))
        gp = np.array(gp); i = 0 if tl > 1e3 else 1; ax[0].loglog(gp[:, 0], gp[:, 2], 'os'[i]+'-', c=C[i], label=nm)
    ax[0].set(xlabel='minor radius $a$ [m]', ylabel=r'$|\lambda_1|\,\tau_E$ at the fold', title='(a) Gap to the second mode'); ax[0].legend(fontsize=6.8)
    for a_, c in ((1, C[0]), (4, C[1]), (16, C[2])):                 # order parameter vs reduced distance: collapse without sharpening
        r = ign_fold(a_, np.inf); n0, T, S = r; y = []; e = np.array([0, 1e-3, .01, .03, .1, .2, .4])
        for x in e: S2 = sp.Radial(sp.PS(base=z.P0(n=n0*(1+x), tau=1e9), a=a_, chi=chi, N=160)); T = S2.steady(T if x else r[1]); y.append(S2.avg(T))
        ax[1].plot(e, y, 'o-', c=c, ms=4-.8*[1, 4, 16].index(a_), label=f'$a={a_}$ m'); R[f'op_a{a_}'] = y
    ax[1].set(xlabel=r'$n/n_{\rm fold}-1$', ylabel=r'$\langle T\rangle$ [keV]', title='(b) Size collapse'); ax[1].legend(fontsize=6.8); R['lattice'] = {}
    ns = 16
    for k, dim, Ls, rs in ((2, 1, (32, 64, 128, 256), np.linspace(.4, 2.4, 6)), (3, 2, (8, 16, 32) if full else (8, 16), np.linspace(.6, 1.2, 9))):
        for i, L in enumerate(Ls):
            U = []; sc = (L/16)**2 if dim == 2 else 4
            for r in rs:
                M = la.run(L, dim, r, 0., 1., .5, .05, int(4000*max(sc, 1)), 1500, max(4, int(16*sc)), np.arange(ns)+int(r*1e4)+L); b = 1-(M**4).mean(1)/(3*(M**2).mean(1)**2); mm = 1-(M**4).mean()/(3*(M**2).mean()**2); jk = np.array([1-(np.delete(M, s, 0)**4).mean()/(3*(np.delete(M, s, 0)**2).mean()**2) for s in range(ns)]); U.append((mm, np.sqrt((ns-1)/ns*np.sum((jk-jk.mean())**2)), float(L**dim*((M**2).mean()-np.abs(M).mean()**2)/.5), np.abs(M).mean()))
            U = np.array(U); ax[k].errorbar(rs, U[:, 0], U[:, 1], fmt='o-', ms=3, lw=1, c=C[i], label=f'$L={L}$'); R['lattice'][f'{dim}D_L{L}'] = dict(r=rs, U=U[:, 0], U_se=U[:, 1], chi=U[:, 2], m=U[:, 3])
        ax[k].set(xlabel='$r$ (control)', ylabel='Binder cumulant $U_4$', title=['(c) Normal form, $d=1$: no crossing', '(d) Normal form, $d=2$: crossing'][k-2]); ax[k].legend(fontsize=6.3)
    cr = []; K = [k for k in R['lattice'] if k.startswith('2D')]
    for a_, b_ in zip(K, K[1:]):
        d = R['lattice'][b_]['U']-R['lattice'][a_]['U']; rs = R['lattice'][a_]['r']; i = np.flatnonzero((d[:-1] < 0) & (d[1:] >= 0)); cr.append(dict(pair=a_+'/'+b_, r=float(np.interp(0, d[i[-1]:i[-1]+2], rs[i[-1]:i[-1]+2])), U=float(np.interp(np.interp(0, d[i[-1]:i[-1]+2], rs[i[-1]:i[-1]+2]), rs, R['lattice'][a_]['U']))) if len(i) else None)
    R['crossings_2d'] = cr; save(f, 'fig15_fss'); table('exp15', R)

def exp17(full):
    f, ax = fig(3, w=6.9, h=2.6); R = {}; tr = 3000.; s = lh.kd_ramp(lambda t: 3*(t/tr if t < tr else 2-t/tr), 2*tr); q = 3*np.where(s.t < tr, s.t/tr, 2-s.t/tr); up = s.t < tr; ax[0].plot(q[up], s.y[0, up], label='ramp up'); ax[0].plot(q[~up], s.y[0, ~up], '--', c=C[1], label='ramp down'); ax[0].set(xlabel='drive $q$ (model units)', ylabel='turbulence $E$', title='(a) Kim-Diamond hysteresis'); ax[0].legend(fontsize=6.5)
    i = np.flatnonzero(up & (s.y[0] < 1e-3) & (q > .7)); j = np.flatnonzero(~up & (s.y[0] > .05)); R['q_LH'] = float(q[i[0]]); R['q_HL'] = float(q[j[0]]); R['q_HL_theory'] = .5*(1/.7)**(1/3); R['q_LH_theory'] = float(brentq(lambda N: N-.2*(1+N**4)/1.5-.7*N**4, .5, 1.5)); N = R['q_LH_theory']; R['q_LH_theory'] = N*((1+N**4)/1.5+.5)  # existence limit of the turbulence + zonal-flow state
    def lead(N): E = (1+N**4)/1.5; V = np.sqrt(max((N-.2*E-.7*N**4)/.7, 0)); y = np.array([E, V, N]); Q_ = N*(E+.5); J = np.array([(lh.kd(*(y+1e-6*e), Q_)-lh.kd(*(y-1e-6*e), Q_))/2e-6 for e in np.eye(3)]).T; return np.linalg.eigvals(J).real.max()
    Nh = brentq(lead, .5, .8); R['q_hopf'] = Nh*((1+Nh**4)/1.5+.5)
    tauL = 3.0; q0 = R['q_LH_theory']; p = A.with_(tau=tauL/1.0*.45); D = {}; Tr = 200.; pk = 3e5; P = lambda t: pk*(t/Tr if t < Tr else max(2-t/Tr, 0)); y0 = [1., 0., .5, .1, .3]; plh = 1.2e5
    for k, (nm, cp, H) in enumerate((('L-mode only', True, 1.0), ('independent: $q\\propto p_{aux}$', False, 2.0), (r'coupled: $q\propto p_{aux}+p_\alpha$', True, 2.0))):
        o = lh.coupled(p, P, 2*Tr, y0, H=H, p_LH=plh, q0=q0, coupled_to_alpha=cp, n=3000); pa = np.array([P(t) for t in o.t]); ax[1].plot(pa/1e6, o.y[0], c=C[k], label=nm.split(':')[0]); ax[2].plot(o.t, o.y[1], c=C[k], label=nm); D[f'c{k}'] = np.array([o.t, pa, *o.y]); hi = np.flatnonzero(o.y[0] > 15); lh_ = np.flatnonzero(o.y[1] > .5); R[nm] = dict(Tmax=o.y[0].max(), T_end=o.y[0, -1], paux_LH=float(pa[lh_[0]]) if len(lh_) else None, paux_burn=float(pa[hi[0]]) if len(hi) else None, t_quench=float(o.t[hi[-1]]) if len(hi) else None, paux_quench=float(pa[hi[-1]]) if len(hi) else None)
    ax[1].set(xlabel=r'$p_{\rm aux}$ [MW/m$^3$]', ylabel='$T$ [keV]', title='(b) Slow power cycle', ylim=(0, 130)); ax[1].legend(fontsize=5.8); ax[2].set(xlabel='$t$ [s]', ylabel='H-mode indicator $h$', title='(c) Confinement state'); save(f, 'fig17_lh'); R['params'] = dict(tau_L=p.tau, H=2, p_LH=plh, ramp=Tr); table('exp17', R); data('exp17', kd=np.array([s.t, q, *s.y]), **D)

def lawson_tables():
    """Tokamak (Table 6) and Q_sci (Table 9) rows from the arXiv source of Wurzel & Hsu 2025 (published values)."""
    b = ROOT/'literature/raw/src_2505.03834'; o = ROOT/'data/processed/wurzel_hsu_tokamak.csv'
    if o.exists(): return pd.read_csv(o), pd.read_csv(ROOT/'data/processed/wurzel_hsu_qsci.csv')
    def rows(f):
        for l in (b/f).read_text(encoding='utf8').splitlines():
            if l.count('&') < 8 or 'thead' in l: continue
            yield [re.sub(r'\\\\$|\\num\{([^}]*)\}|\$\^?\{?[^$]*\$', lambda q: q.group(1) or '', x).strip() for x in l.split('&')]
    n = lambda x: pd.to_numeric(x.replace('–', '').strip() or 'nan', errors='coerce')
    t = pd.DataFrame([dict(device=r[0], date=r[2], shot=r[3], Ti=n(r[5]), Te=n(r[6]), ni=n(r[7]), ne=n(r[8]), tau=n(r[9]), ntau=n(r[10]), ntriple=n(r[11])) for r in rows('table_6.tex')]); q = pd.DataFrame([dict(device=r[0], concept=r[1], date=r[2], shot=r[3], Pin=n(r[7]), Pf=n(r[8]), Q=n(r[9])) for r in rows('table_9.tex')]); (ROOT/'data/processed').mkdir(exist_ok=True); t.to_csv(o, index=False); q.to_csv(ROOT/'data/processed/wurzel_hsu_qsci.csv', index=False); return t, q
def q_pred(Ti, Te, ni, ne, tau, nu_n=.5, nu_T=1.0):
    """Thermal-only steady-state Q from peak values: profiles n0(1-x^2)^nu_n, T0(1-x^2)^nu_T; W/tau = P_heat."""
    from src.physics.reactivity import sigmav; from src.physics.constants import KEV, E_FUS, E_ALPHA
    x = (np.arange(400)+.5)/400; g = 1-x*x; w = 2*x/400; pf = np.sum(.25*(ni*g**nu_n)**2*sigmav(np.maximum(Ti*g**nu_T, .21))*w); W = 1.5*KEV*np.sum((ne*Te+ni*Ti)*g**(nu_n+nu_T)*w); return pf*E_FUS/(W/tau-pf*E_ALPHA)
def exp20(full):
    from src.validation import hdb5, mast; R = {}; t, q = lawson_tables(); f, ax = fig(2, 2, h=2.7); ax = ax.ravel()
    T = np.geomspace(1, 100, 300); y = z.ignition_tau(T, A)*1e20; ax[0].loglog(T, y, c=INK, label='ignition (Model 1)')
    pr = A.with_(tau=1.); 
    for Q_, ls in ((1, ':'), (10, '--')): pf = z.p_fusion(T, pr); net = z.p_alpha(T, pr)+pf/Q_-z.p_brem(T, pr); ax[0].loglog(T, np.where(net > 0, pr.cw*T/net, np.nan)*1e20, ls, c=MUT, label=f'$Q={Q_}$')
    dt = t.device.isin(['JET', 'TFTR']); a = t.dropna(subset=['Ti', 'ntau']); fut = a.device.isin(['SPARC', 'ITER']); R['excluded_future'] = a[fut].device.tolist(); a = a[~fut]; k = a.device.isin(['JET', 'TFTR']); ax[0].plot(a.Ti[~k], a.ntau[~k], 'o', c=C[0], ms=4, label='tokamaks, other'); ax[0].plot(a.Ti[k], a.ntau[k], 's', c=C[1], ms=4, label='JET, TFTR'); cu = z.cusp(A); ax[0].axhline(cu['tau']*1e20, c=C[2], lw=1, label='cusp (bistability onset)'); ax[0].set(ylim=(1e14, 1e22), xlabel='$T_{i0}$ [keV]', ylabel=r'$n_{i0}\tau_E^*$ [s m$^{-3}$]', title='(a) Published experiments vs. model'); ax[0].legend(fontsize=5.8, ncol=2)
    R['max_ntau_over_cusp'] = float((a.ntau/(cu['tau']*1e20)).max()); R['n_points'] = len(a); hot = a[a.Ti > 4.3]; R['max_ntau_over_cusp_Ti>4.3'] = float((hot.ntau/(cu['tau']*1e20)).max())
    M = q[q.concept.str.contains('Tokamak')].merge(t, on=['device', 'shot'], suffixes=('', '_t')).dropna(subset=['Ti', 'Te', 'ni', 'ne', 'tau', 'Q']); rows = []
    for _, r in M.iterrows():
        v = [q_pred(r.Ti, r.Te, r.ni, r['ne'], r.tau, nu_n=x, nu_T=y_) for x in (.3, .5, .8) for y_ in (.8, 1., 1.3)]; rows.append(dict(device=r.device, shot=str(r.shot), Ti=r.Ti, Q_meas=r.Pf/r.Pin, Q_table=r.Q, Q_pred=q_pred(r.Ti, r.Te, r.ni, r['ne'], r.tau), lo=min(v), hi=max(v)))
    R['Q'] = rows; W = pd.DataFrame(rows); i = np.arange(len(W)); ax[1].errorbar(i-.12, W.Q_pred, [W.Q_pred-W.lo, W.hi-W.Q_pred], fmt='o', label='Model (thermal only)'); ax[1].plot(i+.12, W.Q_meas, 's', c=C[1], label='measured $P_F/P_{in}$'); ax[1].set(xticks=i, ylim=(0, None), ylabel=r'$Q_{\rm sci}$', title='(b) D-T gain'); ax[1].set_xticklabels([f'{d}\n{s}' for d, s in zip(W.device, W.shot)], fontsize=5.5, rotation=45); ax[1].legend(fontsize=6.3); u = W[(W.Q_meas > .05)]; R['Q_rmse'] = float(np.sqrt(np.mean((u.Q_pred-u.Q_meas)**2))); R['Q_ratio_median'] = float(np.median(u.Q_pred/u.Q_meas))
    h, d, ip, ol = hdb5.analyse(1000 if full else 200); h.pop('alpha_boot'); R['hdb5'] = h; s = np.random.default_rng(0).choice(len(d), 2500, replace=False); ax[2].loglog(ol[s], d.tau.values[s], '.', ms=2, c=C[0], alpha=.35, rasterized=True); g = np.array([2e-3, 1.5]); ax[2].plot(g, g, c=INK, lw=.8); ax[2].set(xlabel=r'regression $\tau_{E,th}$ [s]', ylabel=r'measured $\tau_{E,th}$ [s]', title=rf"(c) HDB5, $\alpha={h['alpha']:.2f}$ [{h['alpha_boot_ci95'][0]:.2f}, {h['alpha_boot_ci95'][1]:.2f}]")
    m_, sh, pd_ = mast.analyse(nboot=40 if full else 5); R['mast'] = m_; S = max(sh, key=lambda s: np.ptp(s['W'])); md = sorted(sh, key=lambda s: np.sqrt(np.mean((pd_['degraded'][s['shot']]-s['W'])**2))/s['W'].mean()); 
    for l, s_ in enumerate((md[len(md)//10], md[len(md)//2], md[-len(md)//10])): ax[3].plot(s_['t'], s_['W']/1e3, c=C[l], label=f"{s_['shot']}"); ax[3].plot(s_['t'], pd_['degraded'][s_['shot']]/1e3, '--', c=C[l])
    ax[3].set(xlabel='$t$ [s]', ylabel='$W$ [kJ]', title='(d) MAST: EFIT (-), held-out model (--)'); ax[3].legend(title='10th/50th/90th pct. error', fontsize=6, title_fontsize=6); save(f, 'fig20_experiment')
    f, (a, b) = fig(); w = np.concatenate([(pd_['degraded'][s['shot']]-s['W'])/s['W'] for s in sh]); wn = np.concatenate([(pd_['no_power'][s['shot']]-s['W'])/s['W'] for s in sh]); B_ = np.linspace(-.8, .8, 61); a.hist(w, B_, density=True, color=C[0], alpha=.6, label='full model'); a.hist(wn, B_, density=True, histtype='step', color=C[1], label=r'$\alpha=0$'); a.set(xlabel=r'$(W_{\rm model}-W)/W$', ylabel='density', title='(a) MAST held-out residuals'); a.legend(); lt = sorted(h['loto'].items(), key=lambda x: x[1]['bias_ln']); b.barh(range(len(lt)), [x[1]['bias_ln'] for x in lt], color=[C[0] if abs(x[1]['bias_ln']) < h['metrics_ols']['rmsle'] else C[1] for x in lt]); b.set(yticks=range(len(lt)), xlabel=r'mean $\ln(\tau_{\rm pred}/\tau)$', title='(b) HDB5 leave-one-device-out bias'); b.set_yticklabels([f"{k} ({v['n']})" for k, v in lt], fontsize=6); save(f, 'fig20b_residuals'); R['mast_resid_pct'] = np.percentile(w, [2.5, 16, 50, 84, 97.5])
    data('exp20', mast_shots=[s['shot'] for s in sh], **{f"m{s['shot']}": np.array([s['t'], s['W'], pd_['degraded'][s['shot']], s['P'], s['n']*3e19, s['I']*7e5]) for s in sh}); table('exp20', R); exp20b(full)
def exp20b(full):
    """TCV L-H database: threshold power vs scaling. No D-T content; tests only the L-H threshold assumption of Model 6."""
    import h5py; F = h5py.File(ROOT/'data/experimental/tcv_lh/lhdatabase.h5'); g = lambda k: np.asarray(F[k][()], float).ravel(); P, n, B, S, lh_, tl, th = map(g, ('PLMW', 'NEL20', 'BT', 'SPLASMA', 'ILH', 'TIME', 'THL')); k = (lh_ == 1) & (P > 0) & np.isfinite(P*n*B*S); mt = .0488*n**.717*np.abs(B)**.803*S**.941; r = np.log(P[k]/mt[k]); f, (a, b) = fig(); a.loglog(mt[k], P[k], 'o', ms=4); x = np.array([.1, 1.2]); a.plot(x, x, c=INK, lw=.8); a.set(xlabel=r'Martin 2008 $P_{LH}$ [MW]', ylabel=r'TCV $P_{loss}$ at L-H [MW]', title='(a) TCV threshold vs scaling'); b.plot(n[k], P[k]/mt[k], 'o', ms=4); b.axhline(1, c=INK, lw=.8); b.set(xlabel=r'$\bar n_e$ [$10^{20}$ m$^{-3}$]', ylabel='$P_{loss}/P_{Martin}$', title='(b) Residual vs density'); save(f, 'fig20c_tcv'); d = th-tl
    table('exp20b', dict(n_total=len(P), n_used=int(k.sum()), n_shots=int(len(np.unique(g('SHOT')[k]))), median_ratio=float(np.exp(np.median(r))), rms_ln=float(np.sqrt(np.mean(r**2))), spearman_n=float(pd.Series(n[k]).corr(pd.Series(P[k]/mt[k]), method='spearman')), finite_THL=int(np.isfinite(d[k]).sum()), note='H-L back-transition POWER is not in the limited dataset, so hysteresis width cannot be tested'))

def exp22(full):
    """Numerical verification: solver, time step, grid, precision, conservation."""
    R = {}; p = A.with_(tau=2.0, paux=2e5); f, ax = fig(3, w=6.9, h=2.6); rf = solve_ivp(lambda t, y: z.dTdt(y, p), (0, 5), [2.], method='DOP853', rtol=1e-13, atol=1e-14).y[0, -1]
    for i, me in enumerate(('RK45', 'DOP853', 'Radau', 'BDF')): tol = 10.**-np.arange(3, 11); e = [abs(solve_ivp(lambda t, y: z.dTdt(y, p), (0, 5), [2.], method=me, rtol=x, atol=x*1e-2).y[0, -1]/rf-1)+1e-16 for x in tol]; ax[0].loglog(tol, e, 'o-', ms=3, c=C[i], label=me); R[me] = e
    ax[0].set(xlabel='rtol', ylabel='relative error at 5 s', title='(a) ODE solvers'); ax[0].legend(fontsize=6.5); b = A.with_(paux=3e5, tau=1e9); N = np.array([25, 50, 100, 200, 400, 1600]); v = [(S := sp.Radial(sp.PS(base=b, a=2., chi=.45, N=k))).avg(S.relax(30.)) for k in N]; e = abs(np.array(v[:-1])/v[-1]-1); ax[1].loglog(N[:-1], e, 'o-'); R['grid_order'] = slope(N[:-1], e); ax[1].set(xlabel='cells $N$', ylabel=r'relative error of $\langle T\rangle$', title=f"(b) FV grid, order {-R['grid_order'][0]:.2f}")
    F_ = z.folds(SB); q = SB.with_(paux=.5*(F_[0][1]+F_[1][1])); r = z.fixed_points(q); dts = np.array([.04, .02, .01, .005, .0025]); ns = 4000 if full else 800; mt = [];
    for d in dts: h = st.exits(r[0][0], st.pack(q), 0., .6, .02, d, int(400/d), np.arange(ns)+int(1e6*d), True, False, 0., r[1][0]); nh = (h > 0).sum(); e_ = (h[h > 0].sum()+(h < 0).sum()*400)/nh; mt.append((e_, e_/np.sqrt(nh)))
    mt = np.array(mt); ex = st.mfpt(q, 0., .6, .02, r[0][0], r[1][0]); ax[2].errorbar(dts, mt[:, 0], 2*mt[:, 1], fmt='o', label='Euler-Maruyama'); ax[2].axhline(ex, c=C[1], label='backward equation'); ax[2].set(xscale='log', xlabel=r'$\Delta t$ [s]', ylabel='Mean exit time [s]', title='(c) SDE step size'); ax[2].legend(fontsize=6.5); save(f, 'fig22_convergence'); R['em'] = dict(dt=dts, mean=mt[:, 0], se=mt[:, 1], exact=ex)
    T = np.linspace(1, 60, 400); R['float32_rhs_maxrel'] = float(np.max(abs(z.rhs(T.astype(np.float32), p).astype(float)-z.rhs(T, p))/np.max(abs(z.rhs(T, p)))))
    S = sp.Radial(sp.PS(base=b, a=2., chi=.45, N=200)); s = S.evolve(1., np.r_[0, np.geomspace(1e-5, 5, 8000)], rtol=1e-9); av = np.array([S.avg(x) for x in s.y.T]); net = np.array([S.balance(x)[0] for x in s.y.T]); R['energy_balance_rel'] = float(abs(av[-1]-av[0]-np.trapezoid(net, s.t))/(av[-1]-av[0])); g = m.P2(paux=5e4, tau=3., hold_ne=False, sfuel=1.2e19); s3 = solve_ivp(m.rhs3, (0, 20), [10, 10, .45e20, .45e20, .05e20, 1e5], args=(g,), method='LSODA', rtol=1e-10, atol=1e-8, t_eval=np.linspace(0, 20, 4001)); ne = s3.y[2]+s3.y[3]+2*s3.y[4]; fl = np.array([(lambda q_: q_['S']-(y[2]+y[3])/(g.rho_p*q_['tE'])-2*y[4]/(g.rho_he*q_['tE']))(m.terms3(y, g)) for y in s3.y.T]); R['particle_balance_rel'] = float(abs(ne[-1]-ne[0]-np.trapezoid(fl, s3.t))/ne[0])
    Tt, tc_ = [], []
    for ed in (.05, .2, 1.): Q_ = sp.Radial(sp.PS(base=b, a=2., chi=.45, T_edge=ed)); Tt.append(Q_.avg(Q_.relax(30.)))
    R['edge_T_sensitivity'] = Tt; table('exp22', R)
