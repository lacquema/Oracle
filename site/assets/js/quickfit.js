// Oracle site: quick fit of all the data in the browser, to start the L-M of oracle run from a good first guess.
// It is not the Oracle fit: Keplerian orbits in Jacobi coordinates, the jitters held, not fitted with the orbits. The orbits
// are written in universal variables, as in the run: the periastron distance q and the eccentricity e, bound or not, so that
// the fit crosses e = 1 when the range of e allows it.
// The model follows tests/model.py, itself checked against the Fortran (positions: x toward north, y toward east;
// z toward the observer; masses in the units of the code).
//
// 1. For each companion with its own data (relative astrometry, relative radial velocities), a grid on (P, e, tp), and on
//    (tau, e, tp) for unbound orbits, tau = sqrt(q^3 / G M) the time scale of the periastron passage:
//    at each point the other elements enter linearly (Thiele-Innes constants, velocity coefficients) and are solved
//    by least squares. The best distinct minima are refined (Nelder-Mead) and kept as candidates.
// 2. The data of the star (absolute radial velocities, Gaia) are a sum over the companions: for each combination of
//    candidates they are solved linearly, so every file takes part in the choice.
// 3. A Levenberg-Marquardt on all the data at once, in the full model, from the best combinations and from both
//    (Omega, omega) and (Omega + 180, omega + 180). Solutions that fit almost as well are reported.
(function () {
  const KG = 0.01720209895, SMAS = KG * KG, MJUP = SMAS / 1047.355, AU_KM = 1.495978707e8, MPS = 86400 / AU_KM;
  const D2R = Math.PI / 180, TAU = 2 * Math.PI, YR = 365.25;

  // ---------- Kepler and the model ----------
  // the Stumpff functions C(z) and S(z) of the universal variables
  function stumpff(z) {
    if (Math.abs(z) < 0.1) return [0.5 - z / 24 + z * z / 720 - z * z * z / 40320, 1 / 6 - z / 120 + z * z / 5040 - z * z * z / 362880];
    if (z > 0) { const x = Math.sqrt(z); return [(1 - Math.cos(x)) / z, (x - Math.sin(x)) / (z * x)]; }
    const x = Math.sqrt(-z); return [(Math.cosh(x) - 1) / -z, (Math.sinh(x) - x) / (-z * x)];
  }
  // the motion in the plane of the orbit for any e, in units of q and of tau = sqrt(q^3 / G M): X along the periastron,
  // Y at 90 degrees in the direction of motion, and their derivatives in t / tau (b1, b2). The universal Kepler
  // equation u + e u^3 S((1 - e) u^2) = (t - tp) / tau, solved by Newton inside a bracket, is continuous across e = 1
  // the elliptic Kepler equation, faster, for the orbits well bound
  function kepler(M, e) {
    M = M - TAU * Math.floor((M + Math.PI) / TAU);
    let E = e > 0.8 ? Math.PI * Math.sign(M || 1) : M + e * Math.sin(M);
    for (let k = 0; k < 40; k++) {
      const d = (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
      E -= d;
      if (Math.abs(d) < 1e-12) break;
    }
    return E;
  }
  function basis(tau, e, tp, t) {
    if (e < 0.99) {                                                   // the same motion through the eccentric anomaly
      const g = Math.sqrt(1 - e), E = kepler(g * g * g * (t - tp) / tau, e), cE = Math.cos(E), sE = Math.sin(E), d = 1 - e * cE, h = Math.sqrt(1 + e);
      return { X: (cE - e) / (1 - e), Y: h / g * sE, b1: -g * sE / d, b2: (1 - e) * h * cE / d };
    }
    let M = (t - tp) / tau;
    if (e < 1) { const P = TAU / (1 - e) ** 1.5; M -= P * Math.round(M / P); }   // the turns of a bound orbit
    const al = 1 - e;
    // the left side grows with u, and S >= 1/6 when e >= 1: |u| <= min(|M|, (6 |M| / e)^(1/3))
    const ub = e >= 1 ? Math.min(Math.abs(M), Math.cbrt(6 * Math.abs(M) / e)) : Math.abs(M);
    let lo = M < 0 ? -ub : 0, hi = M < 0 ? 0 : ub, u = Math.sign(M) * Math.min(ub, Math.abs(M) / (1 + e)), C, S;
    for (let k = 0; k < 200; k++) {
      [C, S] = stumpff(al * u * u);
      const F = u + e * u * u * u * S - M;
      if (F > 0) hi = u; else lo = u;
      let nu = u - F / (1 + e * u * u * C);
      if (!(nu > lo && nu < hi)) nu = (lo + hi) / 2;
      if (Math.abs(nu - u) < 1e-14 * Math.max(1, Math.abs(u))) { u = nu; break; }
      u = nu;
    }
    [C, S] = stumpff(al * u * u);
    const r = 1 + e * u * u * C, s1 = Math.sqrt(1 + e);                // r / q
    return { X: 1 - u * u * C, Y: s1 * (u - al * u * u * u * S), b1: -u * (1 - al * u * u * S) / r, b2: s1 * (1 - al * u * u * C) / r };
  }
  // the time scale and the period (NaN when unbound) of an orbit of periastron q (au) around sigma = G M
  const tauOf = (q, sigma) => Math.sqrt(q * q * q / sigma);
  const periodOf = (tau, e) => (e < 1 ? TAU * tau / (1 - e) ** 1.5 : NaN);
  // position (au) and velocity along the line of sight (au/day) of one Jacobi orbit, as orbit_state of model.py
  function state(o, sigma, t) {
    const tau = tauOf(o.q, sigma), b = basis(tau, o.e, o.tp, t);
    const ci = Math.cos(o.i * D2R), si = Math.sin(o.i * D2R), cW = Math.cos(o.W * D2R), sW = Math.sin(o.W * D2R), cw = Math.cos(o.w * D2R), sw = Math.sin(o.w * D2R);
    const e1x = cw * cW - sw * ci * sW, e1y = cw * sW + sw * ci * cW, e2x = -sw * cW - cw * ci * sW, e2y = -sw * sW + cw * ci * cW;
    return [o.q * (b.X * e1x + b.Y * e2x), o.q * (b.X * e1y + b.Y * e2y), o.q / tau * si * (sw * b.b1 + cw * b.b2)];
  }
  // the system: central mass m0 and companions (masses in Msun), sigma and mass fractions of each Jacobi orbit
  function system(m0, orbits) {
    let tot = m0;
    return orbits.map((o) => { tot += o.m; return { o, sigma: tot * SMAS, frac: o.m / tot }; });
  }
  function relPos(sys, k, t) {                                         // companion k relative to the central body (au)
    let [x, y] = state(sys[k].o, sys[k].sigma, t);
    for (let j = 0; j < k; j++) { const s = state(sys[j].o, sys[j].sigma, t); x += sys[j].frac * s[0]; y += sys[j].frac * s[1]; }
    return [x, y];
  }
  function starRV(sys, v0, t) { let v = 0; sys.forEach((s) => { v += s.frac * state(s.o, s.sigma, t)[2]; }); return v0 + v / MPS; }
  function relRV(sys, k, t) {
    let v = -state(sys[k].o, sys[k].sigma, t)[2];
    for (let j = 0; j < k; j++) v -= sys[j].frac * state(sys[j].o, sys[j].sigma, t)[2];
    return v / MPS;
  }
  // what Gaia sees, from the barycenter: the central body, moved toward each companion by its flux fraction o.beta
  // times its position from the central body (the photocenter, GAIA_STAR in gaia.f)
  function starPos(sys, t) {
    let x = 0, y = 0;
    sys.forEach((s) => { const p = state(s.o, s.sigma, t); x -= s.frac * p[0]; y -= s.frac * p[1]; });
    sys.forEach((s, k) => { if (s.o.beta) { const r = relPos(sys, k, t); x += s.o.beta * r[0]; y += s.o.beta * r[1]; } });
    return [x, y];
  }
  function gaiaW(sys, g, t0, d) {
    const s = Math.sin(d.psi * D2R), c = Math.cos(d.psi * D2R), T = (d.t - t0) / YR, [sx, sy] = starPos(sys, d.t);
    return (g.dra + g.mura * T) * s + (g.ddec + g.mudec * T) * c + g.plx * (d.fplx + sy * s + sx * c);
  }

  // ---------- Linear algebra ----------
  function solve(A, b) {                                               // Gauss with partial pivoting; null if singular
    const n = b.length, M = A.map((r, i) => r.concat([b[i]]));
    for (let c = 0; c < n; c++) {
      let p = c;
      for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
      if (Math.abs(M[p][c]) < 1e-300) return null;
      [M[c], M[p]] = [M[p], M[c]];
      for (let r = c + 1; r < n; r++) { const f = M[r][c] / M[c][c]; for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k]; }
    }
    const x = new Array(n);
    for (let r = n - 1; r >= 0; r--) { let s = M[r][n]; for (let k = r + 1; k < n; k++) s -= M[r][k] * x[k]; x[r] = s / M[r][r]; }
    return x;
  }
  // weighted linear least squares: rows of the design, values, sigmas; returns coefficients and chi2
  function lls(rows, ys, sig) {
    const m = rows[0].length, A = Array.from({ length: m }, () => new Array(m).fill(0)), b = new Array(m).fill(0);
    rows.forEach((r, k) => { const w = 1 / (sig[k] * sig[k]); for (let i = 0; i < m; i++) { b[i] += w * r[i] * ys[k]; for (let j = 0; j < m; j++) A[i][j] += w * r[i] * r[j]; } });
    let tr = 0; for (let i = 0; i < m; i++) tr += A[i][i];
    for (let i = 0; i < m; i++) A[i][i] += 1e-12 * tr / m;
    const x = solve(A, b);
    if (!x) return { x: new Array(m).fill(0), chi2: Infinity };
    let chi2 = 0;
    rows.forEach((r, k) => { let f = 0; for (let i = 0; i < m; i++) f += r[i] * x[i]; chi2 += ((ys[k] - f) / sig[k]) ** 2; });
    return { x, chi2 };
  }
  // ---------- Step 1: a grid for each companion on its own data ----------
  // keep: the constants too; free: the data alone (no mass window), to find the orbits that the window sets aside
  function ownChi2(own, tau, e, tp, keep, free) {
    let chi2 = 0, pen = 0;
    const out = {}, inner = own.inner || [];
    const innerXY = (t) => [].concat(...inner.map((o) => { const b = basis(o.tau, o.e, o.tp, t); return [b.X, b.Y]; }));
    const innerV = (t) => [].concat(...inner.map((o) => { const b = basis(o.tau, o.e, o.tp, t); return [b.b1, b.b2]; }));
    if (own.astro.length) {
      const useInner = own.astro.length > 2 + 2 * inner.length;
      const B = own.astro.map((d) => basis(tau, e, tp, d.t)), rows = B.map((b, j) => [b.X, b.Y].concat(useInner ? innerXY(own.astro[j].t) : []));
      const fx = lls(rows, own.astro.map((d) => d.x), own.astro.map((d) => d.sx));
      const fy = lls(rows, own.astro.map((d) => d.y), own.astro.map((d) => d.sy));
      chi2 += fx.chi2 + fy.chi2;
      if (keep) out.ti = { A: fx.x[0], F: fx.x[1], B: fy.x[0], G: fy.x[1] };
      // the reflex of each inner orbit in these positions (relative to the central body): kept, it gives the share
      // of that inner companion in its mass, as Gaia and the velocities of the star do
      if (keep && useInner) out.reflex = inner.map((_, j) => ({ A: fx.x[2 + 2 * j], F: fx.x[3 + 2 * j], B: fy.x[2 + 2 * j], G: fy.x[3 + 2 * j] }));
      if (own.win) {                                                  // the mass inside the orbit, in its window (q^3 = G M tau^2)
        const k1 = Math.hypot(fx.x[0] + fy.x[1], fy.x[0] - fx.x[1]), k2 = Math.hypot(fx.x[0] - fy.x[1], fy.x[0] + fx.x[1]);
        const qAU = (k1 + k2) / 2 / own.plx, M = qAU ** 3 / (tau * tau * SMAS), [lo, hi] = own.win;
        if (keep) out.M = M;
        if (M < lo) pen = (Math.log(M / lo) / 0.1) ** 2; else if (M > hi) pen = (Math.log(M / hi) / 0.1) ** 2;
      }
      if (own.rel.length) {                                           // velocities tied to the orbit
        const el = thieleInnes(fx.x[0], fy.x[0], fx.x[1], fy.x[1]), v = el.a / own.plx / tau, si = Math.sin(el.i * D2R);   // q / tau
        const cs = v * si * Math.sin(el.w * D2R), cc = v * si * Math.cos(el.w * D2R);
        let c0 = 0, c1 = 0;                                            // chi2 for (Omega, omega) and for both + 180
        own.rel.forEach((d) => { const b = basis(tau, e, tp, d.t), v = -(cs * b.b1 + cc * b.b2) / MPS;
          c0 += ((d.v - v) / d.s) ** 2; c1 += ((d.v + v) / d.s) ** 2; });
        chi2 += Math.min(c0, c1);
        if (keep) out.flip = c1 < c0;
        out.tied = true;
      }
    }
    if (own.rel.length >= 3 && !own.astro.length) {                   // velocities alone: their own coefficients
      const useInner = own.rel.length > 2 + 2 * inner.length;
      const f = lls(own.rel.map((d) => { const b = basis(tau, e, tp, d.t); return [b.b1, b.b2].concat(useInner ? innerV(d.t) : []); }), own.rel.map((d) => d.v), own.rel.map((d) => d.s));
      chi2 += f.chi2;
      if (keep) out.rv = f.x.slice(0, 2);
    }
    if (!free) chi2 += pen;
    return keep ? Object.assign(out, { chi2, pen }) : chi2;
  }
  function nelderMead(f, x0, steps, iters) {
    let pts = [x0].concat(steps.map((s, i) => x0.map((v, j) => v + (i === j ? s : 0)))).map((p) => [p, f(p)]);
    for (let it = 0; it < iters; it++) {
      pts.sort((a, b) => a[1] - b[1]);
      const n = x0.length, c = x0.map((_, j) => pts.slice(0, n).reduce((s, p) => s + p[0][j], 0) / n), worst = pts[n];
      const at = (k) => c.map((v, j) => v + k * (worst[0][j] - v)), r = at(-1), fr = f(r);
      if (fr < pts[0][1]) { const ex = at(-2), fe = f(ex); pts[n] = fe < fr ? [ex, fe] : [r, fr]; }
      else if (fr < pts[n - 1][1]) pts[n] = [r, fr];
      else {
        const co = at(0.5), fc = f(co);
        if (fc < worst[1]) pts[n] = [co, fc];
        else { const b = pts[0][0]; pts = pts.map((p, k) => { if (!k) return p; const x = p[0].map((v, j) => b[j] + 0.5 * (v - b[j])); return [x, f(x)]; }); }   // shrink toward the best
      }
    }
    pts.sort((a, b) => a[1] - b[1]);
    return pts[0];
  }
  // the periods to try, from the dates of the data rather than from the allowed range (which may span 1 day to
  // 10^7 days): from twice the shortest gap between dates (below, the data cannot follow the motion) to 100 times
  // the time span (beyond, the arc seen is tiny and the orbits alike), inside the allowed range. The step is fine
  // enough in frequency for the time span. At most MAXP periods: with very dense data, the shortest periods are
  // left out (the longest keep their resolution) and the shortest period searched is reported.
  const MAXP = 2500;
  function periodGrid(ts, R) {
    const t = ts.slice().sort((a, b) => a - b), T = Math.max(1, t[t.length - 1] - t[0]);
    let gap = Infinity;
    for (let j = 1; j < t.length; j++) if (t[j] - t[j - 1] > 0.5) gap = Math.min(gap, t[j] - t[j - 1]);   // same night: one date
    const lo = Math.max(R.pmin, 1, Number.isFinite(gap) ? 2 * gap : T / 10), hi = Math.max(lo * 1.5, Math.min(R.pmax, 100 * T));
    let Ps = [];
    for (let P = lo; P <= hi; P *= 1 + Math.min(0.04, P / (6 * T))) Ps.push(P);
    if (Ps.length > MAXP) { Ps = Ps.slice(-MAXP); return { Ps, coarse: Ps[0] }; }
    return { Ps, coarse: 0 };
  }
  // the time scales to try for unbound orbits (tau = sqrt(q^3 / G M), about the time of the passage): from a twentieth to
  // twenty times the time span of the data, a step of 8 %
  function tauGrid(ts) {
    const T = Math.max(1, Math.max(...ts) - Math.min(...ts)), out = [];
    for (let x = T / 20; x <= 20 * T; x *= 1.08) out.push(x);
    return out;
  }
  const EH = [1, 1.25, 1.5, 2, 3, 5];                                 // the eccentricities of the unbound grid
  function candidates(own, R, tref, report) {
    const ts = own.astro.map((d) => d.t).concat(own.rel.map((d) => d.t)), T = Math.max(1, Math.max(...ts) - Math.min(...ts));
    const { Ps, coarse } = periodGrid(ts, R);
    if (coarse) R.coarse = Math.max(R.coarse || 0, coarse);
    // the grids of e, inside the allowed range: bound ones from its lower bound, unbound ones from 1 or from it
    const es = []; for (let e = 0; e <= Math.min(R.emax, 0.9) + 1e-9; e += 0.1) if (e >= R.emin - 1e-9) es.push(+e.toFixed(2));
    if (R.emax >= 0.95 && R.emin <= 0.95) es.push(0.95);
    if (R.emin > 0 && R.emin < 1 && !es.some((e) => Math.abs(e - R.emin) < 0.05)) es.unshift(R.emin);
    const eh = R.emax >= 1 ? [...new Set([...(R.emin > 1 ? [R.emin] : []), ...EH.filter((e) => e >= R.emin && e <= R.emax)])] : [], taus = eh.length ? tauGrid(ts) : [];
    // a point of the grid: [tau, e, phase, chi2, chi2 without the window, penalty of the window, unbound]. The phase is
    // that of tp in the period of a bound orbit, in the time span of the data around its start for an unbound one
    const NT = 24, grid = [], steps = Ps.length + taus.length;
    const tpOf = (g) => (g[6] ? tref - T + 3 * T * g[2] : tref + periodOf(g[0], g[1]) * g[2]);
    (es.length ? Ps : []).forEach((P, j) => {
      for (const e of es) { const tau = P * (1 - e) ** 1.5 / TAU;
        for (let k = 0; k < NT; k++) { const o = ownChi2(own, tau, e, tref + P * k / NT, true); grid.push([tau, e, k / NT, o.chi2, o.chi2 - o.pen, o.pen, 0]); } }
      report(0.8 * (j + 1) / steps);
    });
    taus.forEach((tau, j) => {
      for (const e of eh) for (let k = 0; k <= NT; k++) { const g = [tau, e, k / NT, 0, 0, 0, 1], o = ownChi2(own, tau, e, tpOf(g), true); g[3] = o.chi2; g[4] = o.chi2 - o.pen; g[5] = o.pen; grid.push(g); }
      report(0.8 * (Ps.length + j + 1) / steps);
    });
    grid.sort((a, b) => a[3] - b[3]);
    const far = (g, p) => Math.abs(Math.log(g[0] / p[0])) > 0.05 || Math.abs(g[1] - p[1]) > 0.15
      || (g[6] || p[6] ? Math.abs(tpOf(g) - tpOf(p)) > 0.1 * T : Math.min(Math.abs(g[2] - p[2]), 1 - Math.abs(g[2] - p[2])) > 0.1);
    const picked = [];
    for (const g of grid) {
      if (picked.length >= 6) break;
      if (picked.every((p) => far(g, p))) picked.push(g);
    }
    // refine each, inside the allowed ranges: a bound start in (ln P, e, phase), e below 1; an unbound one in
    // (ln tau, e, tp in units of the time span), e free in its range, so that it may come back below 1
    const emaxB = Math.max(Math.min(R.emax, 0.98), R.emin), emaxU = R.emax;
    const lpClamp = (x) => Math.min(Math.max(x, Math.log(R.pmin)), Math.log(R.pmax));
    const fromX = (x, unb) => {
      if (unb) { const tau = Math.exp(x[0]), e = Math.min(Math.max(x[1], R.emin), emaxU); return { tau, e, tp: tref + T * x[2] }; }
      const P = Math.exp(lpClamp(x[0])), e = Math.min(Math.max(x[1], R.emin), emaxB); return { tau: P * (1 - e) ** 1.5 / TAU, e, tp: tref + P * (x[2] - Math.floor(x[2])) };
    };
    const start = (g) => (g[6] ? [Math.log(g[0]), g[1], (tpOf(g) - tref) / T] : [Math.log(periodOf(g[0], g[1])), g[1], g[2]]);
    const done = (o, chi2) => ({ tau: o.tau, e: o.e, tp: o.tp, P: periodOf(o.tau, o.e), chi2 });
    const out = picked.map((g, j) => {
      report(0.8 + 0.2 * j / picked.length);
      const fx = (x) => { const o = fromX(x, g[6]); return ownChi2(own, o.tau, o.e, o.tp); };
      const [x, c] = nelderMead(fx, start(g), [0.02, 0.05, 0.02], 120);
      return done(fromX(x, g[6]), c);
    }).sort((a, b) => a.chi2 - b.chi2);
    const kept = out.filter((c, k) => out.slice(0, k).every((d) => Math.abs(Math.log(c.tau / d.tau)) > 0.01 || Math.abs(c.e - d.e) > 0.02)).slice(0, 3);
    // the orbits that fit the data about as well but are set aside by the mass window (aliases of the sampling, most
    // often: several turns between two dates, with an absurd mass): refined on the data alone, and reported
    own.aliases = [];
    if (own.win && kept.length) {
      const best = kept[0].chi2, tol = Math.max(9, 0.05 * best), seen = [];
      grid.filter((g) => g[5] > 0.01).sort((a, b) => a[4] - b[4]).slice(0, 400).forEach((g) => {
        if (seen.length >= 3 || seen.some((x) => Math.abs(Math.log(g[0] / x[0])) < 0.05)) return;
        seen.push(g);
      });
      seen.forEach((g) => {
        const fFree = (x) => { const o = fromX(x, g[6]); return ownChi2(own, o.tau, o.e, o.tp, false, true); };
        const [x, c] = nelderMead(fFree, start(g), [0.02, 0.05, 0.02], 120);
        const al = fromX(x, g[6]), o = ownChi2(own, al.tau, al.e, al.tp, true, true);
        const twice = own.aliases.some((y) => Math.abs(Math.log(y.tau / al.tau)) < 0.01 && Math.abs(y.e - al.e) < 0.02);   // two starts, one orbit
        if (!twice && c < best + tol && o.pen > 0.01 && Number.isFinite(o.M)) own.aliases.push(Object.assign(done(al, c), { M: o.M, dchi2: c - best }));
      });
    }
    return kept;
  }

  // ---------- Step 2: the data of the star, linear for a choice of (P, e, tp) of every companion ----------
  function starLinear(data, orb, t0) {
    let chi2 = 0;
    const out = {};
    if (data.rvStar.length) {
      const rows = data.rvStar.map((d) => [1].concat(...orb.map((o) => { const b = basis(o.tau, o.e, o.tp, d.t); return [b.b1, b.b2]; })));
      const f = lls(rows, data.rvStar.map((d) => d.v), data.rvStar.map((d) => d.s));
      chi2 += f.chi2; out.rv = f.x;
    }
    if (data.gaia.length) {
      const rows = data.gaia.map((d) => {
        const s = Math.sin(d.psi * D2R), c = Math.cos(d.psi * D2R), T = (d.t - t0) / YR;
        return [s, c, T * s, T * c, d.fplx].concat(...orb.map((o) => { const b = basis(o.tau, o.e, o.tp, d.t); return [c * b.X, c * b.Y, s * b.X, s * b.Y]; }));
      });
      const f = lls(rows, data.gaia.map((d) => d.w), data.gaia.map((d) => d.s));
      chi2 += f.chi2; out.gaia = f.x;
    }
    out.chi2 = chi2;
    return out;
  }

  // the same for Gaia, with the shape of the orbits that the relative astrometry draws (Thiele-Innes constants, mas): one
  // factor c per such orbit, that of its Jacobi vector in the motion of the photocenter, instead of four constants; its
  // deviation s follows the scatter of the residuals
  function gaiaScalars(data, orb, tis, t0) {
    const at = [];
    let m = 5;
    tis.forEach((t) => { at.push(m); m += t ? 1 : 4; });
    const rows = data.gaia.map((d) => {
      const s = Math.sin(d.psi * D2R), c = Math.cos(d.psi * D2R), T = (d.t - t0) / YR;
      return [s, c, T * s, T * c, d.fplx].concat(...orb.map((o, k) => { const b = basis(o.tau, o.e, o.tp, d.t), t = tis[k];
        return t ? [c * (t.A * b.X + t.F * b.Y) + s * (t.B * b.X + t.G * b.Y)] : [c * b.X, c * b.Y, s * b.X, s * b.Y]; }));
    });
    const f = lls(rows, data.gaia.map((d) => d.w), data.gaia.map((d) => d.s)), scale = Math.sqrt(Math.max(1, f.chi2 / Math.max(1, rows.length - m)));
    const A = Array.from({ length: m }, (_, i) => Array.from({ length: m }, (_, j) => rows.reduce((t, r, k) => t + r[i] * r[j] / data.gaia[k].s ** 2, 0)));
    const sd = (j) => { const e = Array(m).fill(0); e[j] = 1; const x = solve(A, e); return x && x[j] > 0 ? scale * Math.sqrt(x[j]) : Infinity; };
    return { plx: f.x[4], c: tis.map((t, k) => (t ? { v: f.x[at[k]], s: sd(at[k]) } : null)) };
  }

  // the jitter that makes residuals agree with their error bars (maximum likelihood), 0 when they already do
  function mlJitter(res, err) {
    const g = (j2) => res.reduce((a, r, k) => { const v = err[k] ** 2 + j2; return a + r * r / (v * v) - 1 / v; }, 0);
    if (!(g(0) > 0)) return 0;
    let lo = 0, hi = Math.max(...res.map((r) => r * r));
    for (let n = 0; n < 60; n++) { const mid = (lo + hi) / 2; if (g(mid) > 0) lo = mid; else hi = mid; }
    return Math.sqrt(lo);
  }
  // ---------- From the linear constants to the elements ----------
  function thieleInnes(A, B, F, G) {                                   // the convention of the model: x north, y east
    const k1 = Math.hypot(A + G, B - F), k2 = Math.hypot(A - G, B + F);
    const p = Math.atan2(B - F, A + G), m = Math.atan2(-(B + F), A - G);
    return { a: (k1 + k2) / 2, i: Math.acos(Math.max(-1, Math.min(1, (k1 - k2) / (k1 + k2)))) / D2R, w: ((p + m) / 2) / D2R, W: ((p - m) / 2) / D2R };
  }
  const norm360 = (x) => ((x % 360) + 360) % 360;

  // ---------- Step 3: Levenberg-Marquardt on everything ----------
  // ok(p): a step that leaves the plausible values (see sane in quickFit) is refused like a step that does not lower the
  // chi2, unless the start itself is outside them
  function lm(f, p0, iters, ok) {
    let p = p0.slice(), r = f(p), c = r.reduce((s, v) => s + v * v, 0), lam = 1e-3, inside = !ok || ok(p);
    const n = p.length;
    for (let it = 0; it < iters; it++) {
      const J = [];
      for (let j = 0; j < n; j++) {
        const h = 1e-6 * Math.max(1, Math.abs(p[j])), q = p.slice(); q[j] += h;
        const rq = f(q); J.push(rq.map((v, k) => (v - r[k]) / h));
      }
      const A = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => J[i].reduce((s, v, k) => s + v * J[j][k], 0)));
      const g = J.map((col) => col.reduce((s, v, k) => s + v * r[k], 0));
      let improved = false;
      while (lam < 1e12) {
        const M = A.map((row, i) => row.map((v, j) => v + (i === j ? lam * (A[i][i] || 1) : 0)));
        const dp = solve(M, g.map((v) => -v));
        if (dp && dp.every(Number.isFinite)) {
          const q = p.map((v, j) => v + dp[j]), qin = !ok || ok(q), rq = f(q), cq = rq.reduce((s, v) => s + v * v, 0);
          if (cq < c && (qin || !inside)) { inside = qin; const gain = c - cq; p = q; r = rq; c = cq; lam = Math.max(lam / 3, 1e-9); improved = true; if (gain < 1e-7 * c) it = iters; break; }
        }
        lam *= 4;
      }
      if (!improved) break;
    }
    return { p, chi2: c };
  }

  // ---------- The priors on the masses, as the run reads them (mcmc.f) ----------
  // p: { c: [c0, c1, ...] (central body first), law, a, b } in Msun. Its residual for the L-M; and, when it bears on
  // the mass inside an orbit (coefficients 1 up to that orbit, 0 beyond), the window of that mass for the grid.
  function priorResid(p, masses) {
    const M = p.c.reduce((s, c, j) => s + c * (masses[j] || 0), 0);
    if (p.law === 'normal') return (M - p.a) / p.b;
    if (p.law === 'lognormal') return M > 0 ? (Math.log(M) - Math.log(p.a)) / (p.b / p.a) : 1e3;
    if (p.law === 'fixed') return (M - p.a) / (1e-3 * p.a);                       // a steep normal law (0.1 % here, 1e-6 in the run)
    const w = 0.01 * (p.b - p.a);                                                  // uniform: flat between its bounds
    return M < p.a ? (p.a - M) / w : M > p.b ? (M - p.b) / w : 0;
  }
  function priorWindow(p) {
    if (p.law === 'normal') return [Math.max(p.a - 4 * p.b, 1e-6), p.a + 4 * p.b];
    if (p.law === 'lognormal') return [p.a * Math.exp(-4 * p.b / p.a), p.a * Math.exp(4 * p.b / p.a)];
    if (p.law === 'fixed') return [0.999 * p.a, 1.001 * p.a];
    return [Math.max(p.a, 1e-6), p.b];
  }
  const insideOf = (p, k) => p.c.every((c, j) => (j <= k + 1 ? c === 1 : c === 0));    // the mass inside orbit k + 1

  // ---------- The fit ----------
  // data: { astro: [{ k, t, x, y, sx, sy }] (mas, x = dec, y = ra), rvStar: [{ t, v, s }], rvRel: [{ k, t, v, s }],
  //         gaia: [{ t, w, s, psi, fplx }] } ; opt: { ncomp, dist (pc), m0 (Msun), pmin, pmax, emax, t0, priors,
  //         plxPrior: { mean, sigma } (mas), jitter: { rvStar, gaia } true where the run fits one,
  //         beta: [β1, ...] the flux fractions of the companions, with Gaia (0 if none) }
  function quickFit(data, opt) {
    // progress, from 0 to 1, through phases of given weights: opt.onProgress(fraction, what is being done)
    const phase = (k, label) => (f) => { if (opt.onProgress) opt.onProgress((k + Math.min(1, f) * (k < opt.ncomp ? 1 : 0.6)) / (opt.ncomp + 0.6), label); };
    const t0 = opt.t0, R = { pmin: opt.pmin || 100, pmax: opt.pmax || 1e5, emax: opt.emax ?? 0.95, emin: Math.max(0, opt.emin || 0) };
    const allT = [].concat(data.astro, data.rvStar, data.rvRel, data.gaia).map((d) => d.t), tref = Math.min(...allT);
    const nc = opt.ncomp, hasGaia = data.gaia.length > 0, hasRV = data.rvStar.length > 0;
    const relData = data.astro.length + data.rvRel.length > 0;
    // Gaia sees, along the Jacobi vector of orbit k, c_k = β_k − f_k (1 − Σ β of the orbits outside), f_k = m_k / (mass inside)
    const beta = Array.from({ length: nc }, (_, k) => (hasGaia && opt.beta && opt.beta[k] > 0 ? opt.beta[k] : 0));
    const lit = beta.map((_, k) => 1 - beta.slice(k + 1).reduce((a, b) => a + b, 0));
    // the parallax is fitted when the data measure it: Gaia, or relative astrometry with relative radial velocities
    // (a in mas by the positions, a sin i in au by the velocities)
    // (a in mas by the positions, a sin i in au by the velocities), or relative astrometry with a prior on a mass that
    // fixes its scale (opt.scale, the dynamical parallax: the page tells, by the same rule as oracle run)
    // the scale prior read here from the priors given, by the rule of oracle run (translate.py, scale_prior): any with
    // the velocities of the star, else one with the same coefficient for m0 and m1; opt.scale (the page) as well
    const scale = !!opt.scale || (opt.priors || []).some((q) => q.c.length === nc + 1 && q.c.some((c) => c) && (hasRV || q.c[0] === q.c[1]));
    // a prior on the distance given (opt.plxPrior): the parallax is fitted too, held by it, so that its uncertainty
    // reaches the masses, as in the run (a normal law, a free parallax with a gaussian prior, G020)
    const fitPlx = !hasGaia && data.astro.length > 0 && (data.rvRel.length > 0 || scale || !!opt.plxPrior);
    // step 1
    // the mass inside each orbit stays in a window: the one of a prior on that very mass when the form gives it,
    // else plausible masses around the central mass of the form (0.4 to 5 times; an alias of the sampling otherwise
    // fits as well with an absurd mass, see the aliases reported)
    const priors = (opt.priors || []).filter((p) => p.c.length === nc + 1);
    // the central mass: the one typed in the form, else the center of a prior on m0, else unknown (only a scale then)
    const pm0 = priors.find((q) => q.c[0] === 1 && q.c.slice(1).every((c) => c === 0));
    const m0ref = opt.m0 > 0 ? opt.m0 : pm0 ? (pm0.law === 'uniform' ? (pm0.a + pm0.b) / 2 : pm0.a) : null;
    const starOnlyData = !(data.astro.length + data.rvRel.length) && (data.rvStar.length + data.gaia.length > 0);
    // the data of the star alone with a prior on a mass: the central mass is fitted too, from the center of a prior
    // on it, else on the total mass, else 1 Msun, the priors in the residuals
    // (the central mass from a prior on it is fitted too, so that its uncertainty reaches the others; one typed stays)
    const freeStarM0 = starOnlyData && !(opt.m0 > 0) && priors.length > 0;
    if (starOnlyData && !m0ref && !freeStarM0) return { need: 'm0' };
    const pTot = priors.find((q) => q.c.every((c) => c === 1));
    const m0start = pTot ? 0.8 * (pTot.law === 'uniform' ? (pTot.a + pTot.b) / 2 : pTot.a) : 1;
    opt = Object.assign({}, opt, { m0: m0ref || (freeStarM0 ? m0start : 1) });
    // the distance to start from (opt.dist, pc): given, else with Gaia the parallax of Gaia alone, without orbit; with
    // relative velocities, the dynamical parallax of the first orbit seen on the sky (its size in mas against Kepler's
    // law with the central mass); without astrometry none is used. Relative astrometry alone needs it given
    if (!(opt.dist > 0)) {
      if (hasGaia) opt = Object.assign({}, opt, { dist: 1000 / Math.max(0.01, starLinear(data, [], t0).gaia[4]) });
      else if (fitPlx) {
        const k = data.astro[0].k, o = { astro: data.astro.filter((d) => d.k === k), rel: [], m0: opt.m0, plx: 1, win: null, inner: [] };
        const c = (candidates(o, Object.assign({}, R), tref, phase(0, 'Estimating the distance')) || [])[0];
        const ti = c && ownChi2(o, c.tau, c.e, c.tp, true).ti, el = ti && thieleInnes(ti.A, ti.B, ti.F, ti.G);
        const Mdyn = pTot ? (pTot.law === 'uniform' ? (pTot.a + pTot.b) / 2 : pTot.a) : opt.m0;   // the total mass, from its prior if any
        const qAU = c && Math.cbrt(Mdyn * SMAS * c.tau * c.tau), plx = el && el.a / qAU;
        opt = Object.assign({}, opt, { dist: plx > 0 && Number.isFinite(plx) ? 1000 / plx : 50 });
      } else if (data.astro.length) return { need: 'dist' };
      else opt = Object.assign({}, opt, { dist: 1000 });
    }
    const windows = Array.from({ length: nc }, (_, k) => { const p = priors.find((q) => insideOf(q, k));
      return p ? { win: priorWindow(p), why: 'prior' } : m0ref ? { win: [0.4 * m0ref, 5 * m0ref], why: 'central' } : { win: null, why: 'none' }; });
    const own = Array.from({ length: nc }, (_, k) => ({ astro: data.astro.filter((d) => d.k === k + 1), rel: data.rvRel.filter((d) => d.k === k + 1), m0: opt.m0, plx: 1000 / opt.dist, win: windows[k].win }));
    const cands = [];
    own.forEach((o, k) => {
      o.inner = cands.slice(0, k).map((c) => (c ? c[0] : null)).filter(Boolean);
      cands.push(o.astro.length || o.rel.length >= 3 ? candidates(o, R, tref, phase(k, `Searching the orbit of companion ${k + 1}`)) : null);
    });
    // a companion seen only through the star: its grid is on the data of the star, with the others at their best
    cands.forEach((c, k) => {
      if (c || !(hasRV || hasGaia)) return;
      const ts = data.rvStar.concat(data.gaia).map((d) => d.t), best = [];
      const { Ps, coarse } = periodGrid(ts, R);
      if (coarse) R.coarse = Math.max(R.coarse || 0, coarse);
      const report = phase(k, `Searching the orbit of companion ${k + 1} in the motion of the star`);
      for (const [jP, P] of Ps.entries()) { report((jP + 1) / Ps.length); for (let e = Math.min(R.emin, 0.9); e <= Math.min(R.emax, 0.9) + 1e-9; e += 0.1) for (let q = 0; q < 24; q++) {
        const x = { tau: P * (1 - e) ** 1.5 / TAU, P, e, tp: tref + P * q / 24 }, orb = cands.map((cc, j) => (j === k ? x : cc ? cc[0] : null)).filter(Boolean);
        best.push(Object.assign({}, x, { chi2: starLinear(data, orb, t0).chi2 }));
      } }
      best.sort((a, b) => a.chi2 - b.chi2);
      cands[k] = [Object.assign(best[0], { chi2: 0 })];
    });
    if (cands.some((c) => !c || !c.length)) return { error: 'Some companions have no data to fit.' };
    // step 2: every combination of candidates (at most 3 per companion), scored with all the data
    let combos = [[]];
    cands.forEach((c) => { combos = combos.flatMap((cb) => c.map((x) => cb.concat([x]))); });
    combos = combos.slice(0, 81);
    // the jitter of the data of the star (opt.jitter: those that the run fits one for): when they scatter well beyond their
    // errors around the best linear fit (reduced chi2 above 2), the one that brings it to 1, added to these errors for the first L-M only (its residuals give the jitter kept, below)
    const raw = data;                                                  // the error bars as given
    const jitter = {};
    ['rvStar', 'gaia'].forEach((key) => {
      const rows = data[key], dof = rows.length - (key === 'gaia' ? 5 + 4 * nc : 1 + 2 * nc);
      if (!(opt.jitter && opt.jitter[key]) || dof < 3) return;
      const at = (cb, J) => starLinear(Object.assign({ rvStar: [], gaia: [] }, { [key]: rows.map((d) => Object.assign({}, d, { s: Math.hypot(d.s, J) })) }), cb, t0).chi2;
      const cb = combos.map((x) => [x, at(x, 0)]).sort((a, b) => a[1] - b[1])[0][0];
      if (!(at(cb, 0) > 2 * dof)) return;
      let lo = 1e-4 * Math.min(...rows.map((d) => d.s)), hi = 10 * Math.max(...rows.map((d) => d.s));
      while (at(cb, hi) > dof && hi < 1e12) hi *= 4;
      for (let it = 0; it < 40; it++) { const J = Math.sqrt(lo * hi); if (at(cb, J) > dof) lo = J; else hi = J; }
      jitter[key] = hi;
    });
    const withJitter = () => Object.assign({}, raw, ...Object.entries(jitter).map(([k, J]) => ({ [k]: raw[k].map((d) => Object.assign({}, d, { s: Math.hypot(d.s, J) })) })));
    data = withJitter();
    combos = combos.map((cb) => { const st = starLinear(data, cb, t0); return { orb: cb, st, chi2: cb.reduce((s, x) => s + x.chi2, 0) + st.chi2 }; })
      .sort((a, b) => a.chi2 - b.chi2);
    // step 3: elements from the linear constants, then the L-M on everything
    const plx0 = hasGaia ? Math.max(0.01, combos[0].st.gaia[4]) : 1000 / opt.dist;
    // the data of the star alone (Gaia, its radial velocities): the central mass is the one of the form (the run needs a
    // prior on it), and each companion mass follows from the motion of the star, as for Gaia BH3
    const starOnly = !relData && (hasRV || hasGaia);
    const separate = !starOnly && ((relData && (hasRV || hasGaia)) || nc > 1);   // the masses separate (or the Jacobi coupling helps)
    const fixM1 = !separate && !starOnly;                              // relative data alone: only m0 + m1 is fitted, through m0
    const starts = [];
    // a companion that shines, whose orbit Gaia alone draws: the photocenter may be on the side of the central body (the
    // companion heavier than its light) or on its own side (lighter): both are tried (far: 1 for its own side)
    const lone = beta.map((b, k) => (b > 0 && !own[k].astro.length ? k : -1)).filter((k) => k >= 0).slice(0, 2);
    combos.slice(0, nc === 1 ? 3 : 2).forEach((cb) => { for (let far = 0; far < 1 << lone.length; far++) {
      const onOwn = (k) => lone.includes(k) && ((far >> lone.indexOf(k)) & 1) === 1;
      let noRoot = false;                                              // no mass gives this side
      const shapes = cb.orb.map((c, k) => { own[k].inner = cb.orb.slice(0, k); return ownChi2(own[k], c.tau, c.e, c.tp, true); });
      const gs = hasGaia && shapes.some((o) => o.ti) ? gaiaScalars(data, cb.orb, shapes.map((o) => o.ti), t0) : null;
      // the parallax to start from: its prior if any, else that of Gaia
      const plx = hasGaia ? (opt.plxPrior ? opt.plxPrior.mean : Math.max(0.01, gs ? gs.plx : cb.st.gaia[4])) : plx0;
      const base = cb.orb.map((c, k) => {
        own[k].inner = cb.orb.slice(0, k);
        const o = shapes[k];
        let el;
        if (o.ti) { el = thieleInnes(o.ti.A, o.ti.B, o.ti.F, o.ti.G); if (o.flip) { el.W += 180; el.w += 180; } }
        else if (hasGaia) { const g = cb.st.gaia.slice(5 + 4 * k, 9 + 4 * k); el = thieleInnes(-g[0], -g[2], -g[1], -g[3]); el.a = NaN; if (onOwn(k)) el.W += 180; }
        else el = { a: NaN, i: 60, W: 0, w: 0 };
        if (!o.ti && hasRV) {
          const q = cb.st.rv.slice(1 + 2 * k, 3 + 2 * k), w = Math.atan2(q[0], q[1]) / D2R;
          if (hasGaia && Math.cos((w - el.w) * D2R) < 0) el.W += 180;   // Gaia gives (Ω, ω) or both + 180: the one of the velocities
          el.w = w;
        }
        // q in au: from the relative orbit (its Thiele-Innes constants are in units of q), or from Kepler's third law
        // with the central mass, q^3 = G M tau^2
        const qAU = Number.isFinite(el.a) && o.ti ? el.a / plx : Math.cbrt(opt.m0 * SMAS * c.tau * c.tau);
        const Mtot = qAU ** 3 / (c.tau * c.tau * SMAS);
        // the share of the companion in the mass, from the motion of the star when there is one
        let frac = null;
        if (hasRV) { const q = cb.st.rv.slice(1 + 2 * k, 3 + 2 * k), si = Math.sin(el.i * D2R); if (si > 0.05) frac = Math.hypot(q[0], q[1]) * MPS * c.tau / (qAU * si); }
        else if (gs && gs.c[k] && gs.c[k].s < 0.2) frac = (beta[k] - gs.c[k].v) / lit[k];   // when Gaia tells it (an orbit much longer than its data looks like a proper motion)
        return { tau: c.tau, P: c.P, e: c.e, tp: c.tp, q: qAU, i: el.i, W: el.W, w: el.w, Mtot, ti: o.ti, reflex: o.reflex,
          frac: frac !== null && frac > 0 && frac < 0.9 ? frac : null };
      });
      // relative astrometry of an outer companion, measured from the central body, holds the reflex of each inner
      // orbit: its share f = m / (mass inside) is the projection of the reflex constants on those of the inner orbit
      base.forEach((b, j) => {
        if (b.frac !== null || !b.ti) return;
        const fs = base.slice(j + 1).map((o) => o.reflex && o.reflex[j]).filter(Boolean).map((r) => {
          const t = b.ti, n = t.A * t.A + t.B * t.B + t.F * t.F + t.G * t.G;
          return n > 0 ? (r.A * t.A + r.B * t.B + r.F * t.F + r.G * t.G) / n : NaN; }).filter((f) => f > 0 && f < 0.9);
        if (fs.length) b.frac = fs[0];
      });
      // the data of the star alone: from the size q1 of its orbit (au, at periastron), the companion mass with m0 known,
      // by Kepler's third law q^3 = G (M + m) tau^2 and q1 = q m / (M + m), so that m^3 / (M + m)^2 = q1^3 / (G tau^2)
      // (M: the mass inside)
      if (starOnly) {
        let inside = opt.m0;
        base.forEach((b, k) => {
          const t2 = b.tau * b.tau, si = Math.max(Math.sin(b.i * D2R), 0.3);
          let a1 = NaN;
          if (hasGaia) { const g = cb.st.gaia.slice(5 + 4 * k, 9 + 4 * k); a1 = thieleInnes(-g[0], -g[2], -g[1], -g[3]).a / plx; }
          else if (hasRV) { const q = cb.st.rv.slice(1 + 2 * k, 3 + 2 * k); a1 = Math.hypot(q[0], q[1]) * MPS * b.tau / si; }
          const f = a1 ** 3 / (t2 * SMAS);
          let lo = 1e-7, hi = 1e4 * opt.m0;
          if (hasGaia && (beta[k] > 0 || lit[k] < 1)) {                // with light: a (f_k (1 − Σ β outside) − β_k) = ±a1, rising with m
            const g1 = (m) => Math.cbrt((inside + m) * SMAS * t2) * (m / (inside + m) * lit[k] - beta[k]), to = onOwn(k) ? -a1 : a1;
            if (g1(lo) > to || g1(hi) < to) noRoot = true;
            else for (let it = 0; it < 200; it++) { const m = Math.sqrt(lo * hi); if (g1(m) < to) lo = m; else hi = m; }
          } else if (Number.isFinite(f) && f > 0) for (let it = 0; it < 200; it++) { const m = Math.sqrt(lo * hi); if (m ** 3 / (inside + m) ** 2 < f) lo = m; else hi = m; }
          b.m = Number.isFinite(f) && f > 0 ? Math.sqrt(lo * hi) : 1e-3 * opt.m0;
          b.Mtot = inside + b.m;
          b.q = Math.cbrt(b.Mtot * SMAS * t2);
          inside += b.m;
        });
      }
      if (noRoot && far > 0) continue;
      // masses, inner to outer
      let m0 = opt.m0;
      if (base[0].frac !== null && separate) m0 = Math.max(0.01, base[0].Mtot * (1 - base[0].frac));
      let inside = m0;
      if (!starOnly) base.forEach((b) => { b.m = Math.max(1e-5, b.frac !== null && separate ? b.frac * b.Mtot : b.Mtot - inside); inside += b.m; });
      if (fixM1) { base[0].m = Math.min(base[0].m, 1e-3); m0 = Math.max(0.01, base[0].Mtot - base[0].m); }
      // both (Omega, omega) and (Omega + 180, omega + 180) for each companion
      for (let flip = 0; flip < 1 << Math.min(nc, 3); flip++) {
        const st = { m0, plx, V0: cb.st.rv ? cb.st.rv[0] : 0, g: cb.st.gaia ? cb.st.gaia.slice(0, 4) : [0, 0, 0, 0],
          orb: base.map((b, k) => Object.assign({}, b, (flip >> k) & 1 ? { W: b.W + 180, w: b.w + 180 } : {})) };
        if (gs) {                                                      // the offsets and the proper motion that go with this orbit
          const sys = system(m0, st.orb.map((o, k) => Object.assign({ beta: beta[k] }, o)));
          const rows = data.gaia.map((d) => { const s = Math.sin(d.psi * D2R), c = Math.cos(d.psi * D2R), T = (d.t - t0) / YR; return [s, c, T * s, T * c]; });
          st.g = lls(rows, data.gaia.map((d) => d.w - gaiaW(sys, { dra: 0, ddec: 0, mura: 0, mudec: 0, plx }, t0, d)), data.gaia.map((d) => d.s)).x;
        }
        starts.push(st);
      }
    } });
    // the parameters of the L-M: per companion ln q, sqrt(e) cos omega, sqrt(e) sin omega, i, Omega, tp, ln m (q and not
    // a, which goes to infinity at e = 1: the L-M crosses it when the range of e allows unbound orbits);
    // then ln m0, V0, Gaia
    // e starts at 0.02 at least: at e = 0 exactly, sqrt(e) cos omega and sqrt(e) sin omega give no gradient
    const pack = (s) => [].concat(...s.orb.map((o) => { const se = Math.sqrt(Math.max(o.e, 0.02));
      return [Math.log(o.q), se * Math.cos(o.w * D2R), se * Math.sin(o.w * D2R), o.i, o.W, o.tp].concat(fixM1 ? [] : [Math.log(o.m)]); }),
      starOnly && !freeStarM0 ? [] : [Math.log(s.m0)], hasRV ? [s.V0] : [], hasGaia ? [s.plx].concat(s.g) : [], fitPlx ? [Math.log(s.plx)] : []);
    const m1fixed = () => starts[0].orb[0].m;
    const emaxLM = R.emax >= 1 ? R.emax : 0.99;                       // bound orbits only, unless the range of e goes beyond 1
    const unpack = (p) => {
      const L = fixM1 ? 6 : 7;
      let k = L * nc;
      const orbits = Array.from({ length: nc }, (_, j) => { const q = p.slice(L * j, L * j + L);
        return { q: Math.exp(q[0]), e: Math.max(Math.min(q[1] * q[1] + q[2] * q[2], emaxLM), R.emin), w: Math.atan2(q[2], q[1]) / D2R, i: q[3], W: q[4], tp: q[5], m: fixM1 ? m1fixed() : Math.exp(q[6]), beta: beta[j] }; });
      const m0 = starOnly && !freeStarM0 ? opt.m0 : Math.exp(p[k++]), V0 = hasRV ? p[k++] : 0;
      const plx = hasGaia ? p[k++] : 1000 / opt.dist, g = hasGaia ? { plx, dra: p[k++], ddec: p[k++], mura: p[k++], mudec: p[k++] } : null;
      return { orbits, m0, V0, plx: fitPlx ? Math.exp(p[k++]) : plx, g };
    };
    // relative data alone fit the total mass only (through m0, the companion held light): there, a prior is used only
    // when it bears on the total mass; elsewhere every prior is used as the run does
    const usable = priors.filter((q) => !fixM1 || q.c.every((c) => c === q.c[0]));
    // the residuals of the data alone, then the priors (unless set aside: the orbits out of the priors are fitted
    // on their data, to be shown, not hidden)
    const dataResid = (u) => {
      const sys = system(u.m0, u.orbits), r = [];
      data.astro.forEach((d) => { const [x, y] = relPos(sys, d.k - 1, d.t); const X = (d.x - u.plx * x) / d.sx, Y = (d.y - u.plx * y) / d.sy, rho = d.rho || 0;
        r.push(X, rho ? (Y - rho * X) / Math.sqrt(1 - rho * rho) : Y); });      // the correlation, so that the sum of the squares is the χ² of the run
      data.rvStar.forEach((d) => r.push((d.v - starRV(sys, u.V0, d.t)) / d.s));
      data.rvRel.forEach((d) => r.push((d.v - relRV(sys, d.k - 1, d.t)) / d.s));
      data.gaia.forEach((d) => r.push((d.w - gaiaW(sys, u.g, t0, d)) / d.s));
      return r;
    };
    // -2 ln of the factor in e of the prior of the run in universal variables, as the L-M of the run counts it (M079):
    // (1 - e)^1.5 for a bound orbit (the phase, 1/P at a given q), so that an orbit poorly covered, whose chi2 hardly
    // changes with e, is not drawn to the upper bound for nothing; for an unbound one, the factor of a passing star
    // (M068), rate (e - 1)^1.5 exp(-vinf^2 / 2 sigma^2), vinf^2 = G M (e - 1) / q, and nothing when sigma = 0 as in the
    // run. |e - 1| held at 0.01 at least, so that the fit still crosses e = 1. None in elliptic elements, whose prior is
    // uniform in e.
    const flySig = opt.unboundSigma ?? 2, flyRate = -2 * Math.log(opt.unboundRate ?? 1), eFactor = opt.eFactor ?? true;
    const eCost = (o, sg) => {
      if (!eFactor) return 0;
      if (o.e < 1) return -3 * Math.log(Math.max(1 - o.e, 0.01));
      if (!(flySig > 0)) return 0;
      const vinf = Math.sqrt(sg * (o.e - 1) / o.q) / MPS;               // km/s
      return flyRate - 3 * Math.log(Math.max(o.e - 1, 0.01)) + (vinf / flySig) ** 2;
    };
    const eShift = 3 * Math.log(Math.max(1, R.emax - 1));            // (e - 1)^1.5 above 1 when e > 2
    const eCosts = (u) => { const sys = system(u.m0, u.orbits); return u.orbits.map((o, j) => eCost(o, sys[j].sigma)); };
    const residWith = (withPriors) => (p) => {
      const u = unpack(p), r = dataResid(u);
      if (withPriors) { const masses = [u.m0].concat(u.orbits.map((o) => o.m)); usable.forEach((q) => r.push(priorResid(q, masses))); }
      // a prior on the parallax (mas), when the data measure it: as the run does
      if (withPriors && (hasGaia || fitPlx) && opt.plxPrior) r.push((u.plx - opt.plxPrior.mean) / opt.plxPrior.sigma);
      // the factor (1 - e)^1.5 of the default prior of the run, also for the aliases (not a prior given)
      eCosts(u).forEach((c) => r.push(Math.sqrt(Math.max(0, c + eShift))));   // shifted by a constant to stay above 0
      // the data of the star alone weigh the companion against the central mass: only absurd masses are held back
      if (starOnly) system(u.m0, u.orbits).forEach((x) => { const M = x.sigma / SMAS, lo = freeStarM0 ? u.m0 : opt.m0, hi = 1e3 * lo;
        r.push(M < lo ? Math.log(M / lo) / 0.1 : M > hi ? Math.log(M / hi) / 0.1 : 0); });
      return r.map((v) => (Number.isFinite(v) ? v : 1e6));
    };
    const resid = residWith(true);
    // the plausible values: every mass between 1e-7 Msun (a few hundredths of the Earth) and 1000 Msun, no orbit faster
    // than about a tenth of a day (tau of 0.01 day) nor a bound one slower than 1e9 days (some 3 million years), a
    // parallax positive and finite. Beyond them the L-M does not go
    // (with fewer measurements than parameters, it would follow any direction that fits them, up to 1e11 Msun), and a
    // solution outside them is not offered
    // (x > 1, for the solutions offered: one held at a limit, twice closer to it, is not a minimum)
    const sane = (u, x = 1) => { const ms = [u.m0].concat(u.orbits.map((o) => o.m));
      if (!ms.every((m) => m >= 1e-7 * x && m <= 1e3 / x) || !(u.plx > 0 && u.plx < 1e4)) return false;
      const sys = system(u.m0, u.orbits);
      return u.orbits.every((o, k) => { const tau = tauOf(o.q, sys[k].sigma);
        return o.q > 0 && o.q < 1e7 / x && tau >= 0.01 * x && !(periodOf(tau, o.e) > 1e9 / x); }); };
    const okP = (p) => sane(unpack(p));
    const lmReport = phase(nc, 'Fitting all the data together');
    const sols = starts.map((s, j) => { lmReport(j / starts.length); const f = lm(resid, pack(s), 200, okP); return Object.assign(unpack(f.p), { chi2: f.chi2 }); })
      .filter((s) => Number.isFinite(s.chi2)).sort((a, b) => a.chi2 - b.chi2);
    // the jitter of each type, from the residuals of the best orbit (the first guess of the run), and that orbit again,
    // until both agree; then every solution with it
    const jkeys = ['rvStar', 'gaia'].filter((k) => opt.jitter && opt.jitter[k] && raw[k].length);
    if (jkeys.length && sols.length) {
      const again = (s) => { const f = lm(resid, pack({ orb: s.orbits, m0: s.m0, V0: s.V0, plx: s.plx, g: s.g ? [s.g.dra, s.g.ddec, s.g.mura, s.g.mudec] : null }), 200, okP);
        return Number.isFinite(f.chi2) ? Object.assign(s, unpack(f.p), { chi2: f.chi2 }) : s; };
      const b = Object.assign({}, sols[0]);
      let moved = jkeys.some((k) => jitter[k] > 0);
      for (let it = 0; it < 12; it++) {
        const sys = system(b.m0, b.orbits), was = Object.assign({}, jitter);
        jkeys.forEach((k) => { jitter[k] = mlJitter(raw[k].map((d) => (k === 'gaia' ? d.w - gaiaW(sys, b.g, t0, d) : d.v - starRV(sys, b.V0, d.t))), raw[k].map((d) => d.s)); });
        if (jkeys.every((k) => Math.abs(jitter[k] - (was[k] || 0)) < 0.01 * Math.max(jitter[k], 0.1 * Math.min(...raw[k].map((d) => d.s))))) break;
        data = withJitter(); moved = true;
        again(b);
      }
      if (moved) { data = withJitter(); sols.forEach(again); sols.sort((x, y) => x.chi2 - y.chi2); }
    }
    // the elements in their usual ranges: i in [0, 180] ((-i, Omega + 180, omega + 180) is the same orbit), tp near t0
    // (after the aliases below, for all the solutions at once)
    // the orbits that the mass windows set aside (aliases of the sampling): fitted on all the data from there, without
    // the priors, to be shown in the choice of the solutions with what they would need
    own.forEach((o, k) => (o.aliases || []).forEach((al) => {
      const st = starts[0], plx = st.plx;
      o.inner = st.orb.slice(0, k);
      const oc = ownChi2(o, al.tau, al.e, al.tp, true, true);
      if (!oc.ti) return;
      const el = thieleInnes(oc.ti.A, oc.ti.B, oc.ti.F, oc.ti.G); if (oc.flip) { el.W += 180; el.w += 180; }
      const qAU = el.a / plx, Mtot = qAU ** 3 / (al.tau * al.tau * SMAS);
      const orb = st.orb.map((b) => Object.assign({}, b));
      orb[k] = Object.assign({}, orb[k], { tau: al.tau, P: al.P, e: al.e, tp: al.tp, q: qAU, i: el.i, W: el.W, w: el.w });
      let m0 = st.m0;
      if (fixM1) m0 = Math.max(0.01, Mtot - orb[0].m);
      else { const inside = st.m0 + orb.slice(0, k).reduce((a, b) => a + b.m, 0); orb[k].m = Math.max(1e-5, Mtot - inside); }
      const f = lm(residWith(false), pack(Object.assign({}, st, { m0, orb })), 200, okP);
      const u = Object.assign(unpack(f.p), { chi2: f.chi2, alias: k + 1 });
      if (Number.isFinite(u.chi2)) sols.push(u);
    }));
    sols.forEach((s) => s.orbits.forEach((o) => {
      let i = norm360(o.i); if (i > 180) { i = 360 - i; o.W += 180; o.w += 180; }
      o.i = i; o.W = norm360(o.W); o.w = norm360(o.w);
    }));
    // tau, and for a bound orbit its period, its semi-major axis and tp brought near t0 (NaN for P and a when unbound)
    sols.forEach((s) => system(s.m0, s.orbits).forEach((x, k) => {
      const o = s.orbits[k]; o.tau = tauOf(o.q, x.sigma); o.P = periodOf(o.tau, o.e); o.a = o.e < 1 ? o.q / (1 - o.e) : NaN;
      if (o.e < 1) o.tp -= o.P * Math.round((o.tp - t0) / o.P);
    }));
    lmReport(1);
    const nobs = 2 * data.astro.length + data.rvStar.length + data.rvRel.length + data.gaia.length;
    // the solutions: the distinct orbits that fit the data about as well, each with its mirror (Omega + 180, omega + 180
    // for every orbit) when no radial velocity tells them apart; the priors they break; the order to show them in
    const mirrored = !(data.rvStar.length || data.rvRel.length);
    const flipOf = (s) => Object.assign({}, s, { orbits: s.orbits.map((o) => Object.assign({}, o, { W: norm360(o.W + 180), w: norm360(o.w + 180) })) });
    const ang = (a, b) => Math.abs(((a - b) % 360 + 540) % 360 - 180);
    const sameShape = (a, b) => a.orbits.every((o, j) => { const q = b.orbits[j]; return Math.abs(Math.log(o.tau / q.tau)) < 0.01 && Math.abs(o.e - q.e) < 0.02 * Math.max(1, o.e) && ang(o.i, q.i) < 3; });
    sols.forEach((s) => {
      s.chi2data = dataResid(s).reduce((a, v) => a + v * v, 0);
      s.chi2e = s.chi2data + eCosts(s).reduce((a, c) => a + c, 0);   // with the factor in e: the order to show them
      const masses = [s.m0].concat(s.orbits.map((o) => o.m));
      s.broken = priors.map((q, j) => [j, priorResid(q, masses)]).filter(([, r]) => Math.abs(r) > 3).map(([j]) => j);
      s.mass = masses.reduce((a, b) => a + b, 0);
      // a companion that shines is brighter than it weighs (its flux fraction above its mass fraction): shown after the
      // others, the light of a star rising faster than its mass
      s.bright = system(s.m0, s.orbits).filter((x, k) => beta[k] > 0 && x.frac < beta[k]).length;
    });
    // a solution whose model cannot be computed at some date (a χ² not finite) is left out: one NaN would empty the list
    const finite = sols.filter((s) => Number.isFinite(s.chi2data));
    if (!finite.length) throw new Error('no orbit of the quick fit could be computed at every date of the data');
    const good = finite.filter((s) => sane(s, 2));
    if (!good.length) {
      const npar = pack(starts[0]).length;
      throw new Error(nobs < npar ? `only ${nobs} measurement${nobs > 1 ? 's' : ''} for ${npar} parameters` : 'no orbit of the quick fit has plausible masses and periods');
    }
    const groups = [];
    good.sort((a, b) => a.chi2data - b.chi2data).forEach((s) => {
      // without radial velocities each orbit has its mirror on its own (z and vz of one orbit change sign, nothing that
      // is seen changes): the same solution up to the mirror of any of its orbits
      const sameOrMirror = (g) => g.orbits.every((o, j) => { const q = s.orbits[j], d = (x, y) => ang(x, y) < 5;
        return (d(o.W, q.W) && d(o.w, q.w)) || (mirrored && d(o.W + 180, q.W) && d(o.w + 180, q.w)); });
      if (groups.some((g) => sameShape(g, s) && sameOrMirror(g))) return;
      groups.push(s);
    });
    const top = Math.min(...groups.map((g) => g.chi2data)), tol = Math.max(9, 0.05 * top);
    let list = groups.filter((g) => g.chi2data - top < tol);
    // an orbit stopped by a bound of e is where the L-M was held, not a minimum: left out while others remain
    const held = (g) => g.orbits.some((o) => o.e > emaxLM - 1e-3 || (R.emin > 0 && o.e < R.emin + 1e-3));
    if (list.some((g) => !held(g))) list = list.filter((g) => !held(g));
    // first those that agree with the priors; among them, of those that fit as well (within 9), the lightest first
    const part = (gs) => { if (!gs.length) return []; const m = Math.min(...gs.map((g) => g.chi2e));
      // among those that fit as well, the bound ones before the unbound, which the run weighs down by their own prior
      let near = gs.filter((g) => g.chi2e - m < 9);
      const bound = near.filter((g) => g.orbits.every((o) => o.e < 1)); if (bound.length) near = bound;
      near.sort((a, b) => a.bright - b.bright || a.mass - b.mass);
      const rest = gs.filter((g) => !near.includes(g)).sort((a, b) => a.chi2e - b.chi2e);
      return near.concat(rest); };
    list = part(list.filter((g) => !g.broken.length)).concat(part(list.filter((g) => g.broken.length))).slice(0, 6);
    const solutions = list.map((g) => ({ s: g, mirror: mirrored ? Object.assign(flipOf(g), { chi2data: g.chi2data, chi2: g.chi2 }) : null, dchi2: g.chi2data - Math.min(...list.map((h) => h.chi2data)),
      broken: g.broken, alias: g.alias || 0, mass: g.mass }));
    const best = solutions[0].s;
    // other solutions that fit almost as well (an ambiguity of the data, such as Omega and omega without velocities)
    const alt = sols.slice(1).filter((s) => s.chi2 - best.chi2 < Math.max(9, 0.05 * best.chi2))
      .filter((s, k, arr) => arr.slice(0, k).concat([best]).every((b) => s.orbits.some((o, j) => Math.abs(Math.log(o.tau / b.orbits[j].tau)) > 0.03 || Math.abs(((o.W - b.orbits[j].W + 540) % 360) - 180) > 20)));
    // the orbits set aside by a mass window, which fit the data of their companion about as well
    const aliases = [].concat(...own.map((o, k) => (o.aliases || []).map((a) => Object.assign({ k: k + 1, why: windows[k].why, win: windows[k].win }, a))));
    // how well the data, with the priors, weigh each mass and the parallax at the best fit: the standard deviations
    // from the curvature of the chi2 (the inverse of J^T J, the Laplace approximation, as the errors of the L-M of the
    // run). Masses and a fitted parallax are in logarithm, so their deviation is a relative uncertainty; with Gaia the
    // parallax is linear, divided by its value. Local only: beyond some 70 % it says that a mass is loosely weighed, not
    // how loosely. m: [m0, m1, ...], null where not a parameter; total: relative data of one orbit alone, where m0 holds
    // the total mass (m1 kept light); loose: the masses that the page warns of (several orbits in relative data alone:
    // each companion a difference of two masses inside orbits, m0 apart from m1 only by the Jacobi coupling)
    // sd: the standard deviation of every element of the solution (P and the size of each orbit, e, i, Omega, omega,
    // tp, its mass; m0, the parallax, V0), each in its own unit, through the covariance and the derivatives of the
    // element with respect to the parameters fitted (the delta method); null where the element is not fitted
    const L = fixM1 ? 6 : 7;
    const weighOf = (s) => {
      const pb = pack({ orb: s.orbits, m0: s.m0, V0: s.V0 || 0, plx: s.plx,
        g: s.g ? [s.g.dra, s.g.ddec, s.g.mura, s.g.mudec] : [0, 0, 0, 0] });
      const r = resid(pb), n = pb.length, hs = pb.map((v) => 1e-6 * Math.max(1, Math.abs(v)));
      const J = pb.map((v, j) => { const q = pb.slice(); q[j] += hs[j]; return resid(q).map((x, k) => (x - r[k]) / hs[j]); });
      const A = J.map((a) => J.map((b) => a.reduce((t, x, k) => t + x * b[k], 0)));
      const cols = pb.map((_, j) => { const e = Array(n).fill(0); e[j] = 1; return solve(A, e); });
      const C = cols.every(Boolean) ? cols : null;                    // C[j][k]: the covariance (A symmetric)
      const sd = (j) => (j === null ? null : C && C[j][j] > 0 ? Math.sqrt(C[j][j]) : Infinity);
      let k = L * nc;
      const iM0 = starOnly && !freeStarM0 ? null : k++;
      if (hasRV) k++;
      const iGaia = hasGaia ? k : null; if (hasGaia) k += 5;
      const iPlx = fitPlx ? k : null;
      const m = [sd(iM0)].concat(Array.from({ length: nc }, (_, j) => (fixM1 ? null : sd(L * j + 6))));
      const plx = iGaia !== null ? sd(iGaia) / s.plx : iPlx !== null ? sd(iPlx) : null;
      // an element f(u) of the unpacked solution: its deviation from the derivatives (angles taken modulo 360)
      const u0 = unpack(pb), wrap = (x) => ((x % 360) + 540) % 360 - 180;
      const dev = (f, angle) => {
        if (!C) return Infinity;
        const f0 = f(u0), g = pb.map((v, j) => { const q = pb.slice(); q[j] += hs[j]; const d = f(unpack(q)) - f0; return (angle ? wrap(d) : d) / hs[j]; });
        const v = g.reduce((t, gj, j) => t + gj * g.reduce((tt, gk, kk) => tt + C[j][kk] * gk, 0), 0);
        return v > 0 ? Math.sqrt(v) : 0;
      };
      const Pof = (u, j) => periodOf(tauOf(u.orbits[j].q, system(u.m0, u.orbits)[j].sigma), u.orbits[j].e);
      const bound = (j) => s.orbits[j].e < 1;
      const all = {
        orbits: s.orbits.map((_, j) => ({
          P: bound(j) ? dev((u) => Pof(u, j)) : null, a: bound(j) ? dev((u) => u.orbits[j].q / (1 - u.orbits[j].e)) : null, q: dev((u) => u.orbits[j].q), e: dev((u) => u.orbits[j].e),
          i: dev((u) => u.orbits[j].i, true), W: dev((u) => u.orbits[j].W, true), w: dev((u) => u.orbits[j].w, true), tp: dev((u) => u.orbits[j].tp),
          m: fixM1 ? null : dev((u) => u.orbits[j].m) })),
        m0: iM0 === null ? null : dev((u) => u.m0), mtot: fixM1 ? dev((u) => u.m0 + u.orbits[0].m) : null,
        plx: iGaia !== null || iPlx !== null ? dev((u) => u.plx) : null, V0: hasRV ? dev((u) => u.V0) : null,
      };
      return { m, plx, total: fixM1, loose: nc > 1 && relData && !hasRV && !hasGaia, sd: all };
    };
    // each solution its own (a mirror the same: Omega and omega shifted by 180 degrees only)
    solutions.forEach((x) => { x.weigh = weighOf(x.s); });
    const weigh = solutions[0].weigh;
    return { best, solutions, jitter, mirrored, alt, aliases, nobs, npar: pack(starts[0]).length, freeM0: separate, starOnly, t0, cands, coarse: R.coarse || 0,
      fitPlx: hasGaia || fitPlx, weigh };
  }

  // in the page and in a worker (quickfit-worker.js): self is the window in a page
  // the five constants of Gaia alone, without orbit (offsets, proper motion, parallax): a first parallax from the data
  const gaiaLinear = (gaia, t0) => starLinear({ rvStar: [], gaia }, [], t0).gaia;
  self.OracleQuickFit = { mlJitter, quickFit, gaiaLinear, MJUP_PER_MSUN: SMAS / MJUP, model: { system, relPos, starRV, relRV, gaiaW, starPos, state, basis } };
})();
