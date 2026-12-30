import test from 'node:test'; import assert from 'node:assert/strict'; import fs from 'node:fs';
import * as f from '../lib/physics.ts';
const R = JSON.parse(fs.readFileSync(new URL('./reference.json', import.meta.url), 'utf8')), near = (a: number, b: number, r: number, m = '') => assert.ok(Math.abs(a - b) <= r * Math.max(Math.abs(b), 1e-30), `${m}: ${a} vs ${b}`);
test('反応率と対数勾配', () => { for (const [T, s, k] of R.sv) { near(f.sv(T), s, 1e-12); near(f.slope(T), k, 1e-8); } });
R.cases.forEach((c: any, i: number) => test(`モデル1 条件${i}: 固定点・折れ点・カスプ・点火`, () => {
  const fp = f.fixedPoints(c.p); assert.equal(fp.length, c.fixed.length); fp.forEach((x, j) => { near(x.T, c.fixed[j][0], 1e-8, 'T'); near(x.lam, c.fixed[j][1], 1e-5, 'lam'); });
  const fd = f.folds(c.p); assert.equal(fd.length, c.folds.length); fd.forEach((x, j) => { near(x.T, c.folds[j][0], 1e-5, 'fold T'); near(x.paux, c.folds[j][1], 1e-6, 'fold p'); });
  const u = f.cusp(c.p); near(u.T, c.cusp[0], 2e-4, 'Tc'); near(u.tau, c.cusp[1], 1e-7, 'tau_c'); near(u.Q, c.cusp[3], 1e-3, 'Qc'); near(f.ignition(c.p).tau, c.ign[1], 1e-7, 'ign');
}));
R.traj.forEach((c: any, i: number) => test(`モデル2 軌道${i}`, () => {
  const p = { ...f.P0, ...c.p, n: c.p.ne }; let s: f.S = { t: 0, Te: c.y0[0], Ti: c.y0[1], z: 0 };
  c.t.forEach((t: number, j: number) => { while (s.t < t - 1e-9) s = f.step2(s, p, 0.05); near(s.Te, c.Te[j], 1e-4, `Te(${t})`); near(s.Ti, c.Ti[j], 1e-4, `Ti(${t})`); });
}));
test('モデル2の固定点では時間微分がゼロ', () => { const p = { ...f.P0, tau: 1.6, paux: 1.2e5 }, z = f.fixed2(p); assert.equal(z.length, 3); near(z[1].Ti, 15.5, 0.01); z.forEach((q) => { const m = f.terms2(q.Te, q.Ti, p); assert.ok(Math.abs(m.dTe) + Math.abs(m.dTi) < 1e-6); }); assert.ok(z[0].ev.re[0] < 0 && z[1].ev.re[0] > 0 && z[2].ev.re[0] < 0); });
