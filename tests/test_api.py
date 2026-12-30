from fastapi.testclient import TestClient
from api.main import app
from src.models import zero_d as z
c = TestClient(app)
def test_health(): assert c.get('/health').json()['status'] == 'ok'
def test_fixed_points_match_model():
    r = c.post('/fixed-points', json=dict(tau=1.6, paux=1.2e5)).json(); assert [x['T_keV'] for x in r['fixed_points']] == [t for t, _ in z.fixed_points(z.P0(tau=1.6, paux=1.2e5))]
def test_simulate():
    r = c.post('/simulate', json=dict(tau=2, paux=1.5e5, Te0=12, Ti0=12)).json(); assert r['kind'] == 'simulation' and len(r['t_s']) == 300 and r['Ti_keV'][-1] > 30
def test_rejects_bad_input():
    assert c.post('/simulate', json=dict(n=-1)).status_code == 422 and c.post('/fixed-points', json=dict(f_imp=.2)).status_code == 422 and c.get('/results/..%2F..%2Fpyproject').status_code == 404
