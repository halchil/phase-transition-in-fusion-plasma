// src/physics/reactivity.py, src/models/zero_d.py, src/models/multi_d.py の移植。tests/physics.test.ts でPython版と照合する。
export const KEV = 1.602176634e-16, E_ALPHA = 3.52e3 * KEV, E_FUS = 17.59e3 * KEV, C_BREM = 5.34e-37;
const BG = 34.3827, MRC2 = 1124656, C1 = 1.17302e-9, C2 = 1.51361e-2, C3 = 7.51886e-2, C4 = 4.60643e-3, C5 = 1.35e-2, C6 = -1.0675e-4, C7 = 1.366e-5;
export function sv(T0: number) {
  const T = Math.min(Math.max(T0, 0.05), 100), th = T / (1 - (T * (C2 + T * (C4 + T * C6))) / (1 + T * (C3 + T * (C5 + T * C7)))), xi = Math.cbrt(BG ** 2 / (4 * th));
  return 1e-6 * C1 * th * Math.sqrt(xi / (MRC2 * T ** 3)) * Math.exp(-3 * xi);
}
export function slope(T: number) { const h = 1e-3, f = (k: number) => Math.log(sv(T * Math.exp(k * h))); return (8 * (f(1) - f(-1)) - (f(2) - f(-2))) / (12 * h); }

export type P = { n: number; paux: number; tau: number; alpha: number; pref: number; f_dep: number; fD: number; f_imp: number; z_imp: number; f_he: number; rad_in_tau: boolean };
export const P0: P = { n: 1e20, paux: 5e4, tau: 2, alpha: 0, pref: 1e5, f_dep: 1, fD: 0.5, f_imp: 0, z_imp: 4, f_he: 0, rad_in_tau: false };
export const fuel = (p: P) => 1 - p.z_imp * p.f_imp - 2 * p.f_he;
export const cw = (p: P) => 1.5 * p.n * (1 + fuel(p) + p.f_imp + p.f_he) * KEV;
export const zeff = (p: P) => fuel(p) + p.z_imp ** 2 * p.f_imp + 4 * p.f_he;
export const pAlpha = (T: number, p: P) => p.f_dep * p.fD * (1 - p.fD) * (fuel(p) * p.n) ** 2 * sv(T) * E_ALPHA;
export const pFus = (T: number, p: P) => p.fD * (1 - p.fD) * (fuel(p) * p.n) ** 2 * sv(T) * E_FUS;
export const pBrem = (T: number, p: P) => C_BREM * p.n ** 2 * zeff(p) * Math.sqrt(Math.max(T, 0));
export const tauE = (ph: number, p: P) => (p.alpha === 0 ? p.tau : p.tau * (Math.max(ph, 1e-3) / p.pref) ** -p.alpha);
export function dTdt(T: number, p: P) { const pa = pAlpha(T, p); return (p.paux + pa - (cw(p) * T) / tauE(p.paux + pa, p) - (p.rad_in_tau ? 0 : pBrem(T, p))) / cw(p); }
export function growth(T: number, p: P) {
  const pa = pAlpha(T, p), d = (pa * slope(T)) / T, ph = p.paux + pa;
  return (d - (cw(p) / tauE(ph, p)) * (1 + (p.alpha * T * d) / ph) - (p.rad_in_tau ? 0 : (0.5 * pBrem(T, p)) / T)) / cw(p);
}
export const geom = (a: number, b: number, n: number) => Array.from({ length: n }, (_, i) => a * (b / a) ** (i / (n - 1)));
export function bisect(f: (x: number) => number, a: number, b: number) { let fa = f(a); for (let i = 0; i < 80; i++) { const m = (a + b) / 2, fm = f(m); if (fm === 0) return m; if (fa * fm < 0) b = m; else { a = m; fa = fm; } } return (a + b) / 2; }
function roots(f: (x: number) => number, g: number[]) { const y = g.map(f), o: number[] = []; for (let i = 0; i < g.length - 1; i++) if (y[i] * y[i + 1] < 0) o.push(bisect(f, g[i], g[i + 1])); return o; }
export type FP = { T: number; lam: number };
const G1 = geom(0.05, 100, 3000), G2 = geom(1, 90, 2000);
export const fixedPoints = (p: P): FP[] => roots((T) => dTdt(T, p), G1).map((T) => ({ T, lam: growth(T, p) }));
/** 定常に必要な加熱密度 L(T) */
export function loss(T: number, p: P) {
  const w = cw(p) * T, b = pBrem(T, p);
  if (p.alpha === 0) return w / p.tau + (p.rad_in_tau ? 0 : b);
  const k = (w * p.pref ** -p.alpha) / p.tau; let x = k ** (1 / (1 - p.alpha)); if (p.rad_in_tau) return x;
  x += b; for (let i = 0; i < 80; i++) x = Math.max(x - (x - b - k * x ** p.alpha) / (1 - p.alpha * k * x ** (p.alpha - 1)), b + 1e-30);
  return x;
}
export const pauxOf = (T: number, p: P) => loss(T, p) - pAlpha(T, p);
export const folds = (p: P) => roots((T) => pauxOf(T * 1.0001, p) - pauxOf(T / 1.0001, p), G2).map((T) => ({ T, paux: pauxOf(T, p) }));
/** T が折れ点となる tau */
export function foldTau(T: number, p: P) {
  const b = p.rad_in_tau ? 0 : pBrem(T, p), g = pAlpha(T, p) * slope(T); let t: number;
  if (p.rad_in_tau) t = (1 - p.alpha) * g;
  else { if (g <= 0.5 * b) return NaN; let lo = 1e-9, hi = Math.max(g, 1e-6) * 2; const F = (t: number) => (0.5 * b + t) / (1 - (p.alpha * t) / (b + t)) - g; for (let i = 0; i < 120; i++) { const m = (lo + hi) / 2; if (F(m) > 0) hi = m; else lo = m; } t = (lo + hi) / 2; }
  return t > 0 ? ((cw(p) * T) / t) * ((b + t) / p.pref) ** p.alpha : NaN;
}
export function ignTau(T: number, p: P) { const pa = pAlpha(T, p), net = pa - (p.rad_in_tau ? 0 : pBrem(T, p)); return net > 0 ? ((cw(p) * T) / net) * (pa / p.pref) ** p.alpha : NaN; }
function argmin(f: (T: number) => number, a: number, b: number) {
  const g = geom(a, b, 500); let k = -1, m = Infinity; g.forEach((T, i) => { const y = f(T); if (y < m) { m = y; k = i; } }); if (k <= 0 || k >= g.length - 1) return NaN;
  let lo = g[k - 1], hi = g[k + 1]; const r = (Math.sqrt(5) - 1) / 2; for (let i = 0; i < 60; i++) { const x = hi - r * (hi - lo), y = lo + r * (hi - lo); if (f(x) < f(y)) hi = y; else lo = x; } return (lo + hi) / 2;
}
export const ignition = (p: P) => { const T = argmin((x) => ignTau(x, p), p.rad_in_tau ? 1 : 4.35, 90); return { T, tau: ignTau(T, p) }; };
export function cusp(p: P) { const T = argmin((x) => foldTau(x, p), 1.5, 75), tau = foldTau(T, p), q = { ...p, tau }, paux = pauxOf(T, q); return { T, tau, paux, Q: paux > 0 ? pFus(T, q) / paux : Infinity }; }
export function potential(T: number[], p: P) { const F = T.map((x) => dTdt(x, p)); let s = 0; return T.map((x, i) => (i ? (s -= 0.5 * (F[i] + F[i - 1]) * (x - T[i - 1])) : 0)); }
export function run0(T0: number, p: P, t1: number, n = 300) { const dt = t1 / n, o = [T0]; let T = T0; for (let i = 0; i < n; i++) { const m = 8, h = dt / m; for (let j = 0; j < m; j++) { const a = dTdt(T, p), b = dTdt(T + (h / 2) * a, p), c = dTdt(T + (h / 2) * b, p), d = dTdt(T + h * c, p); T = Math.max(0.05, T + (h / 6) * (a + 2 * b + 2 * c + d)); } o.push(T); } return o; }

// ---- モデル2(電子温度とイオン温度) ----
const F_ = (x: number) => { const u = Math.sqrt(x); return (2 * (Math.log((1 - u + u * u) / (1 + u) ** 2) / 6 + (Math.atan((2 * u - 1) / Math.sqrt(3)) + Math.PI / 6) / Math.sqrt(3))) / x; };
export const ionFrac = (Te: number) => F_(3520 / (14.8 * 4 * 0.4133 ** (2 / 3) * Math.max(Te, 0.05)));
export function nuEq(ne: number, Te: number) { const me = 9.1093837e-28, mi = 2.5 * 1.67262192e-24, L = 24 - Math.log(Math.sqrt(ne * 1e-6) / (Math.max(Te, 0.05) * 1e3)); return (1.8e-19 * Math.sqrt(me * mi) * ne * 1e-6 * L) / (mi * Math.max(Te, 0.05) * 1e3) ** 1.5; }
export function terms2(Te0: number, Ti0: number, p: P, zeta = 0, fe = 0.5) {
  const Te = Math.max(Te0, 0.02), Ti = Math.max(Ti0, 0.02), ni = p.n * (fuel(p) + p.f_imp + p.f_he), pa = pAlpha(Ti, p), fi = ionFrac(Te), k = (1 + zeta) / tauE(p.paux + pa, p);
  const pei = 1.5 * p.n * nuEq(p.n, Te) * (Te - Ti) * KEV, pb = p.rad_in_tau ? 0 : pBrem(Te, p), Le = 1.5 * p.n * Te * KEV * k, Li = 1.5 * ni * Ti * KEV * k;
  return { dTe: (p.paux * fe + pa * (1 - fi) - Le - pei - pb) / (1.5 * p.n * KEV), dTi: (p.paux * (1 - fe) + pa * fi - Li + pei) / (1.5 * ni * KEV), pa, pb, ploss: Le + Li, pfus: pFus(Ti, p), W: 1.5 * KEV * (p.n * Te + ni * Ti) };
}
export type S = { t: number; Te: number; Ti: number; z: number };
/** dt だけ進める。熱交換が硬い低温では刻みを自動で細かくする。雑音は損失率のOU過程(標準偏差 sigma、相関時間 tc)。 */
export function step2(s: S, p: P, dt: number, sigma = 0, tc = 0.02, rnd: () => number = gauss): S {
  let { Te, Ti, z } = s, left = dt;
  while (left > 1e-12) {
    const h = Math.min(left, 0.6 / (nuEq(p.n, Te) * 2.2 + 1), sigma > 0 ? tc / 2 : 0.02);
    if (sigma > 0) { const a = Math.exp(-h / tc); z = a * z + Math.sqrt(1 - a * a) * sigma * rnd(); } else z = 0;
    const f = (a: number, b: number) => { const m = terms2(a, b, p, z); return [m.dTe, m.dTi]; };
    const a = f(Te, Ti), b = f(Te + (h / 2) * a[0], Ti + (h / 2) * a[1]), c = f(Te + (h / 2) * b[0], Ti + (h / 2) * b[1]), d = f(Te + h * c[0], Ti + h * c[1]);
    Te = Math.max(0.05, Te + (h / 6) * (a[0] + 2 * b[0] + 2 * c[0] + d[0])); Ti = Math.max(0.05, Ti + (h / 6) * (a[1] + 2 * b[1] + 2 * c[1] + d[1])); left -= h;
  }
  return { t: s.t + dt, Te, Ti, z };
}
export const gauss = () => Math.sqrt(-2 * Math.log(1 - Math.random())) * Math.cos(2 * Math.PI * Math.random());
export function jac2(Te: number, Ti: number, p: P) {
  const h = 1e-4, g = (a: number, b: number) => { const m = terms2(a, b, p); return [m.dTe, m.dTi]; }, x1 = g(Te * (1 + h), Ti), x0 = g(Te * (1 - h), Ti), y1 = g(Te, Ti * (1 + h)), y0 = g(Te, Ti * (1 - h));
  const J = [[(x1[0] - x0[0]) / (2 * h * Te), (y1[0] - y0[0]) / (2 * h * Ti)], [(x1[1] - x0[1]) / (2 * h * Te), (y1[1] - y0[1]) / (2 * h * Ti)]], tr = J[0][0] + J[1][1], det = J[0][0] * J[1][1] - J[0][1] * J[1][0], D = (tr * tr) / 4 - det;
  return { J, re: D >= 0 ? [tr / 2 + Math.sqrt(D), tr / 2 - Math.sqrt(D)] : [tr / 2, tr / 2], im: D >= 0 ? 0 : Math.sqrt(-D) };
}
/** モデル2の固定点: 格子の各点からNewton法 */
export function fixed2(p: P) {
  const out: { Te: number; Ti: number; ev: ReturnType<typeof jac2> }[] = [];
  for (const a of geom(0.3, 90, 26)) for (const q of [0.6, 0.9, 1.1]) {
    let x = a, y = a * q, ok = false;
    for (let i = 0; i < 60; i++) { const m = terms2(x, y, p), { J } = jac2(x, y, p), det = J[0][0] * J[1][1] - J[0][1] * J[1][0]; let dx = -(J[1][1] * m.dTe - J[0][1] * m.dTi) / det, dy = -(-J[1][0] * m.dTe + J[0][0] * m.dTi) / det; const s = Math.min(1, 0.3 / Math.max(Math.abs(dx / x), Math.abs(dy / y), 1e-12)); x += s * dx; y += s * dy; if (!(x > 0.06 && y > 0.06 && x < 100 && y < 100)) break; if (Math.abs(dx / x) + Math.abs(dy / y) < 1e-9) { ok = true; break; } }
    if (ok && !out.some((o) => Math.abs(o.Te / x - 1) < 1e-4 && Math.abs(o.Ti / y - 1) < 1e-4)) out.push({ Te: x, Ti: y, ev: jac2(x, y, p) });
  }
  return out.sort((a, b) => a.Ti - b.Ti);
}
