"""計算API(任意)。Web画面はこれがなくても動く。起動: uvicorn api.main:app --port 8000"""
import json, pathlib
import numpy as np
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel, Field
from scipy.integrate import solve_ivp
from src.models import multi_d as m, zero_d as z
R = pathlib.Path(__file__).resolve().parents[1]
app = FastAPI(title='Ignition model API', version='0.1.0')
app.add_middleware(CORSMiddleware, allow_origins=['http://localhost:3000', 'http://127.0.0.1:3000'], allow_methods=['GET', 'POST'], allow_headers=['content-type'])
class Par(BaseModel):
    n: float = Field(1e20, ge=1e18, le=1e22); paux: float = Field(5e4, ge=0, le=1e8); tau: float = Field(2.0, ge=0.01, le=100); alpha: float = Field(0.0, ge=0, le=0.9)
    f_dep: float = Field(1.0, ge=0, le=1); fD: float = Field(0.5, gt=0, lt=1); f_imp: float = Field(0.0, ge=0, le=0.1); f_he: float = Field(0.0, ge=0, le=0.25); rad_in_tau: bool = False
class Sim(Par):
    Te0: float = Field(10, ge=0.1, le=100); Ti0: float = Field(10, ge=0.1, le=100); t_end: float = Field(20, gt=0, le=1000); points: int = Field(300, ge=2, le=5000)
def p0(q): return z.P0(**{k: getattr(q, k) for k in Par.model_fields})
@app.get('/health')
def health(): return {'status': 'ok'}
@app.post('/fixed-points')
def fixed(q: Par):
    p = p0(q)
    c = z.cusp(p); return dict(fixed_points=[dict(T_keV=t, growth_per_s=l, stable=l < 0) for t, l in z.fixed_points(p)], folds=[dict(T_keV=t, paux_W_m3=x) for t, x in z.folds(p)], cusp=c and {k: (v if np.isfinite(v) else None) for k, v in c.items()})
@app.post('/simulate')
def simulate(q: Sim):
    if q.rad_in_tau: raise HTTPException(422, '2温度モデルは放射を別に引く規約だけに対応する')
    p = m.P2(ne=q.n, paux=q.paux, tau=q.tau, alpha=q.alpha, f_dep=q.f_dep, fD=q.fD, f_imp=q.f_imp, f_he=q.f_he)
    s = solve_ivp(m.rhs2, (0, q.t_end), [q.Te0, q.Ti0], args=(p,), method='LSODA', rtol=1e-8, atol=1e-9, t_eval=np.linspace(0, q.t_end, q.points))
    if not s.success: raise HTTPException(500, s.message)
    return dict(kind='simulation', t_s=s.t.tolist(), Te_keV=s.y[0].tolist(), Ti_keV=s.y[1].tolist())
@app.get('/results/{name}')
def results(name: str):
    f = {x.stem: x for x in (R/'results/tables').glob('*.json')}.get(name)
    if not f: raise HTTPException(404, '該当する結果がない')
    return json.loads(f.read_text(encoding='utf8'))
@app.get('/equations')
def equations(): return json.loads((R/'theory/equations/equations.json').read_text(encoding='utf8'))
