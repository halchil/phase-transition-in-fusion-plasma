import numpy as np, pytest
from src.physics import reactivity as rx, collisions as co
from src.models import zero_d as z, multi_d as m, stochastic as st, spatial as sp, lh
P = z.P0(n=1e20)

# --- benchmarks against published values
@pytest.mark.parametrize('T,ref', [(1, 6.857e-27), (10, 1.136e-22), (20, 4.330e-22), (50, 8.649e-22)])
def test_reactivity_table(T, ref): assert rx.sigmav(T) == pytest.approx(ref, rel=1e-3)
def test_reactivity_range(): assert np.isnan(rx.sigmav(0.1)) and np.isnan(rx.sigmav(150))
@pytest.mark.parametrize('T', [2, 10, 50])
def test_reactivity_integral(T): assert rx.sigmav_integral(T) == pytest.approx(float(rx.sigmav(T)), rel=0.01)
def test_wurzel_hsu_minima():
    T, tau = z.ignition_fold(P); assert T == pytest.approx(26, abs=.5) and tau*1e20 == pytest.approx(1.6e20, rel=.05)
    x = np.linspace(8, 30, 5001); y = z.ignition_tau(x, P)*x; assert x[np.argmin(y)] == pytest.approx(14, abs=.5) and y.min()*1e20 == pytest.approx(2.9e21, rel=.03)
def test_ideal_ignition(): assert float(z.p_alpha(4.3, P)/z.p_brem(4.3, P)) == pytest.approx(1, abs=.02)

# --- dimensions and limits
def test_dimensions():
    """rescaling n -> c n with tau -> tau/c, paux -> c^2 paux multiplies every power density by c^2"""
    p = P.with_(paux=1e5, tau=2.); q = P.with_(n=3e20, paux=9e5, tau=2/3); T = np.array([3., 10, 40]); assert np.allclose(z.rhs(T, q), 9*z.rhs(T, p), rtol=1e-12)
def test_pure_transport_decay():
    from scipy.integrate import solve_ivp
    p = z.P0(n=1e10, tau=2., paux=0); s = solve_ivp(lambda t, y: z.dTdt(y, p), (0, 4), [10.], rtol=1e-11, atol=1e-13); assert s.y[0, -1] == pytest.approx(10*np.exp(-2), rel=1e-6)
def test_quasineutral(): p = P.with_(f_imp=.02, z_imp=6., f_he=.05); assert p.fuel+6*.02+2*.05 == pytest.approx(1)

# --- bifurcation structure
@pytest.mark.parametrize('a,r', [(0, False), (.5, True), (.69, True), (.69, False)])
def test_growth_is_derivative(a, r):
    p = P.with_(alpha=a, rad_in_tau=r, paux=1e5, tau=3.); T = 9.; h = 1e-4; assert float(z.growth(T, p)) == pytest.approx(float(z.dTdt(T+h, p)-z.dTdt(T-h, p))/(2*h), rel=1e-6)
@pytest.mark.parametrize('a,r', [(0, False), (.5, True), (.69, False)])
def test_fold_is_marginal(a, r):
    p = P.with_(alpha=a, rad_in_tau=r); T, tau = z.ignition_fold(p); assert abs(float(z.growth(T, p.with_(tau=tau))))*tau < 1e-5
def test_fold_slope_theorem():
    """radiation inside tau_E: ignition fold sits exactly where d ln<sv>/d ln T = 1/(1-alpha)"""
    for a in (0, .5, .69): assert float(rx.log_slope(z.ignition_fold(P.with_(alpha=a, rad_in_tau=True))[0])) == pytest.approx(1/(1-a), rel=1e-4)
def test_cusp_conditions_and_universality():
    p = P.with_(alpha=.5); c = z.cusp(p); q = p.with_(tau=c['tau']); T = c['T']; f = lambda x: float(z.paux_of_T(x, q)); h = .02*T
    assert abs(f(T+h)-f(T-h))/c['paux'] < 1e-3 and abs(f(T+h)+f(T-h)-2*f(T))/c['paux'] < 1e-4
    assert z.cusp(p.with_(n=4e20, pref=7e5))['Q'] == pytest.approx(c['Q'], rel=1e-5)
def test_fixed_point_count():
    c = z.cusp(P); assert len(z.folds(P.with_(tau=c['tau']*.98))) == 0 and len(z.folds(P.with_(tau=c['tau']*1.02))) == 2
def test_continuation_matches_folds():
    q = m.P2(tau=1.25, paux=5e4); Y, mu = m.continuation(m.rhs2, m.steady(m.rhs2, [2., 2.], q), q, 'paux', 5e4, steps=900, mu_scale=1e5, bounds=(0, 6e5)); assert np.sum(np.diff(np.sign(np.diff(mu))) != 0) == 2
    assert max(np.max(abs(m.rhs2(0, y, q.with_(paux=u)))) for y, u in zip(Y[::20], mu[::20])) < 1e-6

# --- two-fluid / particle models
def test_ion_fraction_limits():
    from scipy.integrate import quad
    x = co.E_ALPHA_KEV/co.critical_energy(10.); assert co.ion_heating_fraction(10.) == pytest.approx(quad(lambda y: 1/(1+y**1.5), 0, x)[0]/x, rel=1e-8)
def test_model2_reduces_to_model1():
    """strong coupling limit: total energy equation of Model 2 at Te=Ti equals Model 1"""
    q = m.P2(paux=1e5, tau=2.); T = 12.; d = m.rhs2(0, np.array([T, T]), q); t = m.terms2(np.array([T, T]), q); assert d[0]*t['ce']+d[1]*t['ci'] == pytest.approx(float(z.rhs(T, P.with_(paux=1e5, tau=2.))), rel=1e-9)
def test_model3_conservation():
    p = m.P2(hold_ne=False, sfuel=0., rho_p=1e12, rho_he=1e12, paux=0.); y = np.array([20, 20, .45e20, .45e20, .05e20, 1e5]); d = m.rhs3(0, y, p); assert d[2] == pytest.approx(-d[4], rel=1e-6) and abs(d[2]+d[3]+2*d[4]) < 1e-6*abs(d[2])
def test_nonnegative():
    from scipy.integrate import solve_ivp
    s = solve_ivp(m.rhs3, (0, 30), [15, 15, .45e20, .45e20, 0, 0], args=(m.P2(tau=3.),), method='LSODA', rtol=1e-8, atol=1e-6); assert s.success and (s.y > -1e-3).all()

# --- stochastic
def test_numba_drift():
    for a, r in ((0, False), (.69, True)): p = P.with_(alpha=a, rad_in_tau=r, paux=1e5); assert st.drift(11., st.pack(p), 0., 0.) == pytest.approx(float(z.dTdt(11., p)), rel=1e-10)
def test_ou_variance():
    p = P.with_(paux=2e5, tau=.5); T = z.fixed_points(p)[0][0]; k = -float(z.growth(T, p)); x = st.path(T, st.pack(p), 0., .02, .02, .002, 2_000_000, 5, 1, True, False, 0., 1e9)[0]; assert x.var() == pytest.approx((.02*T/p.tau)**2*.02/k, rel=.05)
def test_seed_reproducible(): a = [st.path(5., st.pack(P), .1, .1, .1, .01, 1000, 1, 3, False, False, 0., 1e9)[0] for _ in range(2)]; assert (a[0] == a[1]).all()

# --- spatial
def test_diffusion_eigenvalue():
    S = sp.Radial(sp.PS(base=z.P0(n=1e10), a=1., chi=1., N=400)); assert -S.modes(np.full(400, 5.))[0][0] == pytest.approx(5.7832, rel=1e-4)
def test_discrete_conservation():
    S = sp.Radial(sp.PS(base=P.with_(paux=2e5), tau_loc=2.)); T = 10*np.exp(-S.r**2)+1; f, s, e, l = S.balance(T); assert f == pytest.approx(s-e-l, abs=1e-10)
def test_exact_size_scaling():
    """transport-only model: a->b a, t->b^2 t, n->n/b^2 is an exact symmetry"""
    T = lambda S: 10*(1-(S.r/S.p.a)**2)+1; S1, S2 = (sp.Radial(sp.PS(base=z.P0(n=1e20/b**2), a=2.*b, N=100)) for b in (1, 3)); assert np.allclose(S1.f(0, T(S1)), 9*S2.f(0, T(S2)), rtol=1e-10)
def test_kd_hmode_threshold():
    N = (1/.7)**(1/3); d = lh.kd(1e-6, 0., N*1.01, .5*N*1.01); assert d[0]-1e-7 < 0
def test_lawson_data_consistency():
    from experiments.ext import lawson_tables
    t = lawson_tables()[0].dropna(subset=['ni', 'tau', 'ntau']); assert len(t) > 30 and (abs(np.log(t.ni*t.tau/t.ntau)) < .1).mean() > .9


def test_loss_power_closure_only_rescales_relaxation():
    """tau_E を損失パワーで定義すると緩和時間は (1-alpha) 倍になり、低Q値で割った伸びは変わらない"""
    from experiments.review import relax
    a = .69; h = [relax(10., Q, a, 'heating') for Q in (.01, 10.)]; l = [relax(10., Q, a, 'loss') for Q in (.01, 10.)]
    assert all(abs(y/x/(1-a)-1) < 2e-3 for x, y in zip(h, l)) and abs((l[1]/l[0])/(h[1]/h[0])-1) < 2e-3
