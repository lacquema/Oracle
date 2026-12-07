/* =====================================================================================================================
   Oracle site, Analyze page. The results file is read in a worker (analyse-worker.js), which hands over a random sample
   of the orbits as columns, the best orbit, the starting solution (the first of the file) and the data. Everything else happens here:
     1. orbit model (Kepler, Jacobi coordinates, reflex of the star, radial velocities, Gaia along the scan)
     2. quantities (parameters, derived ones written as formulas, the user's) and the formula compiler
     3. selection: families of conditions, hard (interval, outline, formula) or soft (a measurement, a χ²), as weights
     4. chart kit (frames, ticks, densities, filled contours, markers, tips, select / zoom / turn by drag, SVG export)
     5. one renderer per tab: summary, sky, time, hist, h2, corner, date, gaia
     6. page: file, selection bar, settings (gray defaults), dialogs, state kept in sessionStorage
   Made for a computer: mouse drags, pinch or Ctrl + wheel to zoom (the wheel alone under Zoom or once the plot is
   clicked), keys 1 to 8 for the tabs.
   Conventions (tests/model.py, checked against the former Python interface): x north, y east, z toward the observer.
   ===================================================================================================================== */
(function () {
  'use strict';
  const $ = (id) => document.getElementById(id);
  const esc = Oracle.esc;
  const D2R = Math.PI / 180, MPS = 86400 / 1.495978707e8, TAU = 2 * Math.PI, YR = 365.25;
  const thousands = (n) => String(n).replace(/\B(?=(\d{3})+(?!\d))/g, ' ');
  const cssVar = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
  const minus = (s) => String(s).replace(/^-/, '−').replace(/e-/, 'e−');
  const ICON = (n) => `<svg class="ic" viewBox="0 0 24 24" aria-hidden="true"><circle class="ring" cx="12" cy="12" r="10.6"/><use href="#i-${n}"/></svg>`;

  // ---------------------------------------------------------------------------------------------------------------
  // The run being analyzed (set by build())
  // ---------------------------------------------------------------------------------------------------------------
  let S = null;                     // { info, cols: {name: Float64Array}, best, lm }
  // TOTAL_ONLY: one orbit without data of the central body, where the run fits only the total mass (MULTIPLA false in
  // io.f). Its column m1 holds the total mass, m0 the value given: shown as the total mass alone, in Msun
  let TOTAL_ONLY = false;
  let N = 0, NB = 0, MSUN = 1, DATA = null, HAS_HEAD = false, HAS_DIST = false, NDATA = 0, NPAR = 0, T0G = 0;
  const has = (k) => !!(S && S.cols[k]);
  const val = (k, key) => (typeof k === 'number' ? S.cols[key][k] : S[k][key]);   // k: an orbit, 'best' or 'lm'

  // ---------------------------------------------------------------------------------------------------------------
  // 1. Orbit model
  // ---------------------------------------------------------------------------------------------------------------
  function kepler(M, e) {
    M %= TAU;
    let u = M + .85 * e * Math.sign(Math.sin(M));
    for (let it = 0; it < 50; it++) { const d = (u - e * Math.sin(u) - M) / (1 - e * Math.cos(u)); u -= d; if (Math.abs(d) < 1e-12) break; }
    return u;
  }
  function basis(k, j) {
    const i = val(k, 'i' + j) * D2R, W = val(k, 'W' + j) * D2R, w = val(k, 'w' + j) * D2R;
    const cw = Math.cos(w), sw = Math.sin(w), cW = Math.cos(W), sW = Math.sin(W), ci = Math.cos(i), si = Math.sin(i);
    return { e1: [cw * cW - sw * ci * sW, cw * sW + sw * ci * cW, sw * si], e2: [-sw * cW - cw * ci * sW, -sw * sW + cw * ci * cW, cw * si], si, cw, sw };
  }
  // the hyperbolic anomaly: e sinh H - H = M
  function keplerH(M, e) {
    let H = Math.asinh(M / e);
    for (let it = 0; it < 60; it++) { const d = (e * Math.sinh(H) - H - M) / (e * Math.cosh(H) - 1); H -= d; if (Math.abs(d) < 1e-12) break; }
    return H;
  }
  // an unbound orbit (e > 1, from the universal variables): |a| and its mean motion, from the Jacobi mass of orbit j
  // (m0 + ... + mj, in Msun; the period of the file gives the same law for the bound ones)
  const GK = 2.9591220828559115e-4;                                     // G Msun, in au^3/day^2 (io.f)
  function hyp(k, j) {
    let M = val(k, 'm0'); for (let l = 1; l <= j; l++) M += val(k, 'm' + l) * MSUN;
    const A = Math.abs(val(k, 'a' + j));
    return { A, n: Math.sqrt(GK * M / (A * A * A)) };
  }
  // own (Jacobi) vector of orbit j: [north, east, z] in au, then vz in au/day
  function own(k, j, t) {
    const P = val(k, 'P' + j) * YR, a = val(k, 'a' + j), e = val(k, 'e' + j), tp = val(k, 'tp' + j), B = basis(k, j);
    if (e >= 1) {                                                      // hyperbola
      const { A, n } = hyp(k, j), H = keplerH(n * (t - tp), e), ch = Math.cosh(H), sh = Math.sinh(H), sq = Math.sqrt(e * e - 1), hd = n / (e * ch - 1);
      const rx = A * (e - ch), ry = A * sq * sh, vx = -A * sh * hd, vy = A * sq * ch * hd;
      return [rx * B.e1[0] + ry * B.e2[0], rx * B.e1[1] + ry * B.e2[1], rx * B.e1[2] + ry * B.e2[2], vx * B.e1[2] + vy * B.e2[2]];
    }
    const n = TAU / P, u = kepler(n * (t - tp), e), cu = Math.cos(u), su = Math.sin(u), exq = Math.sqrt(1 - e * e);
    const rx = a * (cu - e), ry = a * exq * su, ud = n / (1 - e * cu);
    return [rx * B.e1[0] + ry * B.e2[0], rx * B.e1[1] + ry * B.e2[1], rx * B.e1[2] + ry * B.e2[2], a * B.si * ud * (-B.sw * su + exq * B.cw * cu)];
  }
  const mfrac = (k, j) => { let tot = val(k, 'm0'); for (let l = 1; l <= j; l++) tot += val(k, 'm' + l) * MSUN; return val(k, 'm' + j) * MSUN / tot; };
  function rel(k, j, t) {                                              // companion j relative to the central body
    const r = own(k, j, t);
    for (let l = 1; l < j; l++) { const o = own(k, l, t), f = mfrac(k, l); for (let c = 0; c < 4; c++) r[c] += f * o[c]; }
    return r;
  }
  // the central body itself relative to the barycenter (-G): what imaging resolves
  function starBody(k, t) {
    const r = [0, 0, 0, 0];
    for (let j = 1; j <= NB; j++) { const o = own(k, j, t), f = mfrac(k, j); for (let c = 0; c < 4; c++) r[c] -= f * o[c]; }
    return r;
  }
  // what Gaia sees, as gaia.f (GAIA_STAR): the central body plus the photocentre shift of companions with flux
  function star(k, t) {
    const r = starBody(k, t), beta = (S.info.gaiaBeta || []);
    // a fitted flux fraction (G024) is a column, its own for each orbit
    beta.forEach((b0, q) => { const b = has('beta' + (q + 1)) ? val(k, 'beta' + (q + 1)) : b0; if (b) { const p = rel(k, q + 1, t); for (let c = 0; c < 4; c++) r[c] += b * p[c]; } });   // the depth too, for the side and 3D views
    return r;
  }
  // an unbound orbit is drawn out to the farthest of 6 q and 2.5 times the farthest measurement of its companion, far
  // enough to see that it stays open
  let DATA_R = [];                                                      // per orbit, in au (set when the file is read)
  const hypH = (k, j) => { const { A } = hyp(k, j), e = val(k, 'e' + j), q = A * (e - 1), R = Math.max(6 * q, 2.5 * (DATA_R[j] || 0)); return Math.acosh((R / A + 1) / e); };
  function ellipse(k, j, n = 160) {                                   // the Jacobi orbit, for the sky (a branch for e > 1)
    const a = val(k, 'a' + j), e = val(k, 'e' + j), B = basis(k, j), exq = Math.sqrt(Math.max(0, 1 - e * e)), out = [];
    if (!Number.isFinite(a)) return out;                                // e = 1 exactly: nothing to draw
    if (e >= 1) {
      const A = Math.abs(a), sq = Math.sqrt(e * e - 1), Hm = hypH(k, j);
      for (let s = 0; s <= n; s++) {
        const H = -Hm + 2 * Hm * s / n, rx = A * (e - Math.cosh(H)), ry = A * sq * Math.sinh(H);
        out.push([rx * B.e1[0] + ry * B.e2[0], rx * B.e1[1] + ry * B.e2[1], rx * B.e1[2] + ry * B.e2[2]]);
      }
      return out;
    }
    for (let s = 0; s <= n; s++) {
      const u = s / n * TAU, rx = a * (Math.cos(u) - e), ry = a * exq * Math.sin(u);
      out.push([rx * B.e1[0] + ry * B.e2[0], rx * B.e1[1] + ry * B.e2[1], rx * B.e1[2] + ry * B.e2[2]]);
    }
    return out;
  }
  // orbit j as seen from the central body, over one of its periods: the Jacobi ellipse plus the wobble that the inner
  // orbits give the central body (rel). Sampled finely enough for the shortest inner period; when that would take too
  // many points, or with jacobi set, the plain Jacobi ellipse (null tells the caller).
  function skyPath(k, j, n, cap) {
    if (j === 1) return ellipse(k, j, n);
    let pin = Infinity, wob = 0;
    for (let l = 1; l < j; l++) { const Pl = val(k, 'P' + l); if (Pl > 0) pin = Math.min(pin, Pl); wob += mfrac(k, l) * Math.abs(val(k, 'a' + l)); }
    if (!(wob > 1e-4 * Math.abs(val(k, 'a' + j)))) return ellipse(k, j, n);   // no visible wobble (inner masses ≈ 0)
    // the time drawn: one period, or for an unbound orbit the passage out to the distance of ellipse()
    const e = val(k, 'e' + j), tp = val(k, 'tp' + j);
    let t0 = tp, span = val(k, 'P' + j) * YR;
    if (e >= 1) { const Hm = hypH(k, j), T = (e * Math.sinh(Hm) - Hm) / hyp(k, j).n; t0 = tp - T; span = 2 * T; }
    if (!(span > 0)) return ellipse(k, j, n);
    const N = Math.max(n, Number.isFinite(pin) ? Math.ceil(span / (pin * YR) * 12) : 0);   // 12 points per inner period
    if (N > cap) return null;
    const out = [];
    for (let s = 0; s <= N; s++) { const r = rel(k, j, t0 + s / N * span); out.push([r[0], r[1], r[2]]); }
    return out;
  }
  // around the barycenter: a companion over one of its own periods, the central body (and its photocentre) over one
  // period of the longest orbit, since every orbit moves it (for an unbound one, its passage as in ellipse()); sampled
  // finely enough for the shortest one, at most cap points (coarse tells the caller that the inner loops are cut)
  function baryTimes(k, nn, cap, only) {
    let t0 = NaN, span = 0, pin = Infinity;
    for (let j = 1; j <= NB; j++) {
      if (only > 0 && j !== only) { const sp = val(k, 'P' + j) * YR; if (val(k, 'e' + j) < 1 && sp > 0) pin = Math.min(pin, sp); continue; }
      const e = val(k, 'e' + j), tp = val(k, 'tp' + j);
      let a0 = tp, sp = val(k, 'P' + j) * YR;
      if (e >= 1) { const Hm = hypH(k, j), T = (e * Math.sinh(Hm) - Hm) / hyp(k, j).n; a0 = tp - T; sp = 2 * T; } else if (sp > 0) pin = Math.min(pin, sp);
      if (sp > span) { span = sp; t0 = a0; }
    }
    if (!(span > 0)) return null;
    // the central body with several orbits: its loops drift and close only over the longest period, so it is drawn
    // over the time of its own measurements on the sky, the Gaia transits (of all the data without Gaia), and 15 % of it
    // more on each side, as in Prepare; over the longest period without data
    if (!(only > 0) && NB > 1) {
      const ts = (DATA.gaia.length ? DATA.gaia : [...DATA.rel, ...DATA.rv, ...DATA.rvp]).map((d) => d.t);
      if (ts.length) { const a = Oracle.min(ts), b = Oracle.max(ts), m = .15 * ((b - a) || span * .1); t0 = a - m; span = b - a + 2 * m; }
    }
    // a bound companion with other orbits: its own period does not close, since the outer ones move its pair meanwhile.
    // Its turn is centred on the middle of its data (of all the data without its own), so that its two ends, where
    // the gap is, fall at the edges of the time it was measured
    if (only > 0 && NB > 1 && val(k, 'e' + only) < 1) {
      const own = DATA.rel.filter((d) => d.j === only).concat(DATA.rvp.filter((d) => d.j === only));
      const ts = (own.length ? own : [...DATA.rel, ...DATA.rv, ...DATA.rvp, ...DATA.gaia]).map((d) => d.t);
      if (ts.length) t0 = (Math.min(...ts) + Math.max(...ts)) / 2 - span / 2;
    }
    const need = Number.isFinite(pin) ? Math.ceil(span / pin * 12) : 0, N = Math.min(cap, Math.max(nn, need));
    return { ts: Array.from({ length: N + 1 }, (_, i) => t0 + i / N * span), coarse: need > cap };
  }
  // a body around the barycenter: 0 the central body, 'phot' its photocentre as Gaia sees it, j companion j
  function baryPos(k, j, t) {
    if (j === 'phot') return star(k, t);
    const s = starBody(k, t); if (j === 0) return s;
    const r = rel(k, j, t); return [s[0] + r[0], s[1] + r[1], s[2] + r[2]];
  }
  const hasBeta = () => (S.info.gaiaBeta || []).some((b, q) => b || has('beta' + (q + 1)));
  // mas per au: the fitted parallax with Gaia, the distance of the header otherwise
  const plx = (k) => (has('plx') ? val(k, 'plx') : (S.info.plxMas || 1));
  // along the scan (gaia.f): the five astrometric parameters, the orbit, the colour term
  function gaiaParts(k, g) {
    const T = (g.t - T0G) / YR, s = Math.sin(g.psi * D2R), c = Math.cos(g.psi * D2R), p = plx(k), st = star(k, g.t);
    const five = (val(k, 'dRA') + val(k, 'pmRA') * T) * s + (val(k, 'dDec') + val(k, 'pmDec') * T) * c + p * g.f - (has('dnu') ? g.col * val(k, 'dnu') : 0);
    return { five, orbit: p * (st[1] * s + st[0] * c) };
  }
  // Gaia transits are placed with the five astrometric parameters of the reference and each orbit has its own: an orbit
  // is moved by its offset and proper motion minus those of the reference [north, east] (its parallax apart, known along
  // the scan only), to be read against the same points
  function gaiaShift(k, ref, t, unit) {
    if (k === ref || !has('dRA')) return [0, 0];
    const T = (t - T0G) / YR, g = unit === 'mas' ? 1 : 1 / plx(ref), d = (a, m) => (val(k, a) - val(ref, a) + (val(k, m) - val(ref, m)) * T) * g;
    return [d('dDec', 'pmDec'), d('dRA', 'pmRA')];
  }
  // the reference epoch of Gaia is not in the results file: the one that best fits the best orbit (linear in T0)
  function gaiaEpoch() {
    let num = 0, den = 0;
    for (const g of DATA.gaia) {
      const save = T0G; T0G = 0; const pr = gaiaParts('best', g); T0G = save;
      const s = Math.sin(g.psi * D2R), c = Math.cos(g.psi * D2R), B = val('best', 'pmRA') * s + val('best', 'pmDec') * c, wt = 1 / (g.s * g.s);
      num += wt * (pr.five + pr.orbit - g.w) * B; den += wt * B * B;
    }
    return den ? num / den * YR : 57388.5;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // 2. Quantities and formulas
  // ---------------------------------------------------------------------------------------------------------------
  const SUBS = { 0: '₀', 1: '₁', 2: '₂', 3: '₃', 4: '₄', 5: '₅', 6: '₆', 7: '₇', 8: '₈', 9: '₉' };
  // a subscript in plain text (the menus): digits in Unicode subscripts, anything else as in LaTeX, _x or _{x,y}
  const subTxt = (s) => { const c = String(s).split(''); return c.every((x) => SUBS[x]) ? c.map((x) => SUBS[x]).join('') : c.length === 1 ? `_${s}` : `_{${s}}`; };
  // a label is a list of parts: [text, 'i' italic symbol | 's' subscript | '' plain]
  const lab = {
    html: (parts) => parts.map(([t, f]) => (f === 'i' ? `<span class="sym">${t}</span>` : f === 's' ? `<span class="sym-sub">${t}</span>` : t)).join(''),
    svg: (parts) => parts.map(([t, f]) => (f === 'i' ? `<tspan font-family="var(--serif)" font-style="italic" font-size="13">${t}</tspan>` : f === 's' ? `<tspan font-size="9" dy="3">${t}</tspan><tspan dy="-3"> </tspan>` : `<tspan>${t}</tspan>`)).join(''),
    txt: (parts) => parts.map(([t, f]) => (f === 's' ? subTxt(t) : t)).join(''),
  };
  let Q = {};
  function circ(arr, period) {                                         // circular mean, kept in [0, period)
    let s = 0, c = 0; const f = TAU / period;
    for (let k = 0; k < arr.length; k++) { s += Math.sin(arr[k] * f); c += Math.cos(arr[k] * f); }
    return ((Math.atan2(s, c) / f) + period) % period;
  }
  // angles centered on their circular mean, so that a distribution around 0° is not cut in two
  const wrapTo = (mu, period) => (x) => mu + ((((x - mu) % period) + 1.5 * period) % period) - period / 2;
  function addBase(key, parts, name, unit, group, period) {
    const raw = S.cols[key];
    const wrap = period ? wrapTo(circ(raw, period), period) : (x) => x;
    Q[key] = { key, parts, name, unit, group, arr: period ? raw.map(wrap) : raw, at: (kind) => wrap(S[kind][key]), period };
  }
  const ORBVARS = ['P', 'a', 'e', 'i', 'W', 'w', 'tp', 'm'];
  let SYSVARS = [];
  const FN = {
    sin: (x) => Math.sin(x * D2R), cos: (x) => Math.cos(x * D2R), tan: (x) => Math.tan(x * D2R),
    asin: (x) => Math.asin(x) / D2R, acos: (x) => Math.acos(x) / D2R, atan: (x) => Math.atan(x) / D2R, atan2: (y, x) => Math.atan2(y, x) / D2R,
    if: (c, a, b) => (c ? a : b),                                     // if(condition, value if true, value if false)
    sqrt: Math.sqrt, exp: Math.exp, log: Math.log, log10: Math.log10, abs: Math.abs, min: Math.min, max: Math.max, pow: Math.pow, hypot: Math.hypot,
  };
  const CONST = { nan: NaN, pi: Math.PI, G: 6.6743e-11, Msun: 1.98847e30, Mjup: 1.89818e27, au: 1.495978707e11, pc: 3.0857e16, yr: 3.15576e7, day: 86400 };
  // the variables of a formula: P a e i W w tp m with [n] for the orbit, then m0, chi2…; angles in degrees
  function compile(src) {
    const used = new Set(), js = exprJs(src, used, 0);
    let f;
    try { f = new Function('c', 'F', 'k', `"use strict"; return (${js});`); f(S.cols, FN, 0); } catch (e) { throw new Error('The formula is not complete.'); }
    const evalAll = () => { const out = new Float64Array(N); for (let k = 0; k < N; k++) out[k] = +f(S.cols, FN, k); return out; };
    const at = (kind) => { const c = {}; for (const x of used) c[x] = [S[kind][x]]; return +f(c, FN, 0); };
    return { evalAll, at };
  }
  // the user's quantities are written into the formula that uses them, so that a change to one reaches the others
  const isUser = (k) => !!(st && st.user && st.user.some((u) => u.key === k));
  const idOf = (nm) => String(nm).replace(/,/g, '');                 // R_cav,1 is called R_cav,1 or R_cav1 in a formula
  const userNamed = (id) => (st && st.user ? st.user.find((u) => idOf(u.name) === id) : null);
  const NAME_RE = /^[A-Za-z][A-Za-z0-9]*(_[A-Za-z0-9]([A-Za-z0-9,]*[A-Za-z0-9])?)?$/;   // one underscore at most: what follows is the subscript, commas allowed
  // a derived quantity by its name: q[1] for q1, irel12 as it is
  const derivedKey = (id, idx) => { const k = idx ? id + idx : Q[id] ? id : NB === 1 && Q[id + '1'] ? id + '1' : id; return Q[k] && Q[k].formula && Q[k].group !== 'Added' ? k : null; };   // a formula of Oracle, in Derived or an orbit
  const derivedTok = (k) => { const m = /^([A-Za-z]+)(\d)$/.exec(k); return m ? `${m[1]}[${m[2]}]` : k; };
  // a formula over several lines: each line but the last names a step (x = …), the last gives the value; # starts a comment
  function exprJs(src, used, depth) {
    let t = String(src || '');
    for (const u of (st && st.user) || []) if (u.name.includes(',')) t = t.split(u.name).join(idOf(u.name));
    const lines = t.split(/\n|;/).map((l) => l.replace(/#.*$/, '').trim()).filter(Boolean);
    if (!lines.length) throw new Error('Write a formula.');
    const locals = {};
    lines.slice(0, -1).forEach((l, n) => {
      const m = /^([A-Za-z][A-Za-z0-9_]*)\s*=(?!=)\s*(.*)$/.exec(l);
      if (!m) throw new Error(`Line ${n + 1} gives no name to its step.`);
      if (ORBVARS.includes(m[1]) || SYSVARS.includes(m[1]) || FN[m[1]] || CONST[m[1]] !== undefined) throw new Error(`“${m[1]}” is already a name of Oracle.`);
      locals[m[1]] = `(${toJs(m[2], used, depth, locals)})`;
    });
    if (/^[A-Za-z][A-Za-z0-9_]*\s*=(?!=)/.test(lines[lines.length - 1])) throw new Error('The last line gives the value, with no name.');
    return toJs(lines[lines.length - 1], used, depth, locals);
  }
  // a power and its exponent in parentheses, from the last one (2^3^2 is 2^(3^2)): JavaScript refuses -x**2, which is -(x**2)
  function powers(t) {
    const end = (i) => { let d = 0; do { if (t[i] === '(') d++; if (t[i] === ')') d--; i++; } while (d > 0 && i < t.length); return i; };
    for (let i = t.length - 1; i > 0; i--) {
      if (t[i] !== '**') continue;
      let a = i - 1, d = 0;
      if (t[a] === ')') { d = 1; while (d && a > 0) { a--; if (t[a] === ')') d++; if (t[a] === '(') d--; } }
      if (t[a] === '(' && /^F\./.test(t[a - 1] || '')) a--;            // the function the parenthesis belongs to
      let z = i + 1; while (/^[-+!]$/.test((t[z] || '').trim())) z++;
      if (/^F\./.test(t[z] || '')) z++;
      z = end(z);
      t.splice(a, z - a, '(' + powers(t.slice(a, i)).join('') + '**(' + t.slice(i + 1, z).join('') + '))');
      i = a + 1;
    }
    return t;
  }
  function toJs(src, used, depth, locals = {}) {
    const s = String(src || '').trim();
    if (!s) throw new Error('Write a formula.');
    const re = /\s*(?:(\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?)|([A-Za-z_][A-Za-z0-9_]*)\s*(?:\[\s*(\d*)\s*\])?|(<=|>=|==|!=|&&|\|\||\*\*|[-+*/^(),<>!%?:≤≥])|(=)|(\S))/g;
    const out = { list: [] }, add = (x) => out.list.push(x);
    let m;
    while ((m = re.exec(s))) {
      const [, num, id, idx, op, eq, bad] = m;
      if (num) add(num);
      else if (id) {
        const after = s.slice(re.lastIndex).trimStart();
        if (idx === undefined && locals[id]) add(locals[id]);
        else if (id === 'and') add(' && '); else if (id === 'or') add(' || '); else if (id === 'not') add(' !');
        else if (FN[id] && after[0] === '(' && idx === undefined) add(`F.${id}`);
        else if (CONST[id] !== undefined && idx === undefined) add(`(${CONST[id]})`);
        else if (ORBVARS.includes(id)) {
          const n = idx === undefined || idx === '' ? (NB === 1 ? 1 : null) : +idx;
          if (n === null) throw new Error(`Give the orbit of ${id} in brackets.`);
          if (n < 1 || n > NB) throw new Error(`There ${NB === 1 ? 'is only one orbit' : `are only ${NB} orbits`}.`);
          add(`c.${id}${n}[k]`); used.add(id + n);
        } else if (SYSVARS.includes(id)) { add(`c.${id}[k]`); used.add(id); }
        else if (id === 'plx' && HAS_DIST) add(`(${S.info.plxMas})`);           // the parallax of the header when Gaia does not fit it
        else if (id === 'dist' && HAS_DIST) add(has('plx') ? `(1000/c.plx[k])` : `(${S.info.distPc})`);
        else if (idx === undefined && userNamed(id)) { if (depth > 8) throw new Error(`“${id}” refers to itself.`); add(`(${exprJs(userNamed(id).formula, used, depth + 1)})`); }
        else if (derivedKey(id, idx)) { if (depth > 8) throw new Error(`“${id}” refers to itself.`); add(`(${exprJs(Q[derivedKey(id, idx)].formula, used, depth + 1)})`); }
        else throw new Error(`“${id}” is not a parameter of this run, a function or a constant.`);
      } else if (op) add(op === '^' ? '**' : op === '≤' ? '<=' : op === '≥' ? '>=' : op);
      else if (eq) throw new Error('Use == to compare.');
      else if (bad) throw new Error(`“${bad}” cannot be read here.`);
    }
    return powers(out.list).join('');
  }
  function addFormula(key, parts, name, unit, group, formula) {
    const c = compile(formula);
    Q[key] = { key, parts, name, unit, group, formula, arr: c.evalAll(), at: c.at };
  }
  const nameParts = (nm) => { const m = /^([^_]+)_(.+)$/.exec(nm); return m ? [[m[1], 'i'], [m[2], 's']] : [[nm, 'i']]; };   // R_cav1: R, cav1 in subscript
  function buildQuantities() {
    Q = {};
    const mu = TOTAL_ONLY ? 'Msun' : S.info.massUnit || 'Mjup';
    // the mass first, when the run fits it apart, then the elements
    const ORB = [['m', 'm', 'Mass', mu], ['P', 'P', 'Period', 'yr'], ['a', 'a', 'Semi-major axis', 'au'], ['e', 'e', 'Eccentricity', ''], ['i', 'i', 'Inclination', '°'],
      ['W', 'Ω', 'Longitude of ascending node', '°'], ['w', 'ω', 'Argument of periastron', '°'], ['tp', 't', 'Periastron time', 'MJD']];
    for (let j = 1; j <= NB; j++) for (const [k, s, name, unit] of ORB) if (!(TOTAL_ONLY && k === 'm')) addBase(k + j, k === 'tp' ? [[s, 'i'], ['p,' + j, 's']] : [[s, 'i'], [String(j), 's']], name, unit, `Orbit ${j}`, k === 'W' || k === 'w' ? 360 : 0);
    // P and a have no meaning for an unbound orbit, nor the apoastron and the angular semi-major axis: over the bound
    // ones only, as their name says (after the derived quantities)
    const boundOnly = (keys) => { for (let j = 1; j <= NB; j++) {
      const e = S.cols['e' + j]; let nb = 0; for (let k = 0; k < N; k++) if (e[k] < 1) nb++;
      if (nb === N) continue;
      for (const k of keys) {
        const q = Q[k + j]; if (!q) continue;
        const raw = q.arr, at = q.at;
        q.arr = Float64Array.from(raw, (x, i) => (e[i] < 1 ? x : NaN));
        q.at = (kind) => (S[kind]['e' + j] < 1 ? at(kind) : NaN);
        q.name += nb ? `, bound orbits only (${Math.round(nb / N * 100)}%)` : ', none bound';
      }
    } };
    boundOnly(['P', 'a']);
    const SYS = [['m0', [['m', 'i'], ['0', 's']], 'Central mass', 'Msun'], ['plx', [['ϖ', 'i']], 'Parallax', 'mas'],
      ['pmRA', [['μ', 'i'], ['α*', 's']], 'Proper motion in RA*', 'mas/yr'], ['pmDec', [['μ', 'i'], ['δ', 's']], 'Proper motion in Dec', 'mas/yr'],
      ['dRA', [['Δα*', 'i']], 'Offset in RA*', 'mas'], ['dDec', [['Δδ', 'i']], 'Offset in Dec', 'mas'], ['dnu', [['Δν', 'i'], ['eff', 's']], 'Color term', 'μm⁻¹'],
      ['V0', [['V', 'i'], ['0', 's']], 'Systemic velocity', 'km/s'], ['Jitter', [['σ', 'i'], ['RV', 's']], 'Radial velocity jitter', 'km/s'],
      ...[1, 2, 3, 4, 5].map((j) => ['beta' + j, [['β', 'i'], [String(j), 's']], `Flux fraction of companion ${j}`, '']),
      ['JitGaia', [['σ', 'i'], ['w', 's']], 'Gaia jitter', 'mas'], ['chi2', [['χ²', 'i']], 'Chi square', '']].filter(([k]) => has(k) && !(TOTAL_ONLY && k === 'm0'));
    SYSVARS = SYS.map((s) => s[0]);
    for (const [k, parts, name, unit] of SYS) addBase(k, parts, name, unit, 'System', 0);
    // derived quantities, written as formulas so that they show what a formula can do
    const mj = mu === 'Msun' ? 'Msun' : 'Mjup';
    // masses in Msun, as formula text: body l (0 = central) and the sum of bodies 0..l (Jacobi: orbit l goes around 0..l-1)
    const mS = (l) => (l === 0 ? 'm0' : mu === 'Msun' ? `m[${l}]` : `m[${l}]*Mjup/Msun`);
    const mSum = (l) => `(${Array.from({ length: l + 1 }, (_, n) => mS(n)).join(' + ')})`;
    // orbit after orbit, its sizes then its masses; then what joins two orbits; then the system
    for (let j = 1; j <= NB; j++) {
      addFormula('q' + j, [['q', 'i'], [String(j), 's']], 'Periastron distance', 'au', 'Derived', `a[${j}]*(1-e[${j}])`);
      addFormula('Qa' + j, [['Q', 'i'], [String(j), 's']], 'Apoastron distance', 'au', 'Derived', `a[${j}]*(1+e[${j}])`);
      if (HAS_DIST || has('plx')) addFormula('aang' + j, [['a', 'i'], [String(j), 's'], [' '], ['ϖ', 'i']], 'Angular semi-major axis', 'mas', 'Derived', `a[${j}]*plx`);
      addFormula('M' + j, [['M', 'i'], [NB === 1 ? 'tot' : String(j), 's']], NB === 1 ? 'Total mass' : `Mass of the bodies 0 to ${j}`, 'Msun', 'Derived', TOTAL_ONLY ? 'm[1]' : mSum(j).slice(1, -1));
      // the masses apart, not weighed when the run fits only the total mass
      if (TOTAL_ONLY) continue;
      addFormula('msini' + j, [['m', 'i'], [String(j), 's'], [' sin '], ['i', 'i'], [String(j), 's']], 'Minimum mass', mu, 'Derived', `m[${j}]*sin(i[${j}])`);
      addFormula('ratio' + j, [['m', 'i'], [String(j), 's'], ['/'], ['m', 'i'], ['0', 's']], 'Mass ratio', '', 'Derived', `m[${j}]*${mj}/(m0*Msun)`);
      // the semi-amplitude of the radial velocity of the central body caused by orbit j: (2πG/P)^(1/3) m_j sin i / M^(2/3) / √(1 − e²)
      addFormula('K' + j, [['K', 'i'], [String(j), 's']], 'Radial velocity semi-amplitude of the central body', 'km/s', 'Derived',
        `(2*pi*G/(P[${j}]*yr))^(1/3) * ${mS(j)}*Msun*sin(i[${j}]) / (${mSum(j)}*Msun)^(2/3) / sqrt(1 - e[${j}]^2) / 1000`);
    }
    boundOnly(['Qa', 'aang']);
    for (let j = 1; j < NB; j++) {
      addFormula(`irel${j}${j + 1}`, [['i', 'i'], [`${j},${j + 1}`, 's']], `Mutual inclination of orbits ${j} and ${j + 1}`, '°', 'Derived', `acos(cos(i[${j}])*cos(i[${j + 1}]) + sin(i[${j}])*sin(i[${j + 1}])*cos(W[${j}]-W[${j + 1}]))`);
      addFormula(`Pratio${j}${j + 1}`, [['P', 'i'], [String(j + 1), 's'], ['/'], ['P', 'i'], [String(j), 's']], 'Period ratio', '', 'Derived', `P[${j + 1}]/P[${j}]`);
    }
    // the masses that a prior bears on, when not one mass nor M_j: a quantity of their own, in Msun
    for (const x of massPriors().filter((y) => /^mp/.test(y.key))) addFormula(x.key, [['m', 'i'], ['prior ' + x.n, 's']], `Mass of prior ${x.n}`, 'Msun', 'Derived', x.on.map((i) => `${x.a[i]}*${mS(i)}`).join(' + '));
    if (has('plx')) addFormula('dist', [['d', 'i']], 'Distance', 'pc', 'Derived', '1000/plx');   // the parallax fitted
    if (HAS_HEAD && NDATA > NPAR) addFormula('chi2r', [['χ²', 'i'], ['red', 's']], `Reduced chi square (${NDATA} data, ${NPAR} parameters)`, '', 'Derived', `chi2/${NDATA - NPAR}`);
    grayQuantities();
    // a quantity without any finite value is grayed too: the period and the semi-major axis of unbound orbits
    for (const k of Object.keys(Q)) if (!Q[k].arr.some(Number.isFinite)) { GRAY.push({ g: Q[k].group, parts: Q[k].parts, name: Q[k].name }); delete Q[k]; }
    BUILTIN = Object.keys(Q);
    st.user = oneEach(st.user || []);
    for (const u of st.user) { try { addFormula(u.key, nameParts(u.name), u.desc || u.name, u.unit, 'Added', u.formula); } catch (e) { /* another run: kept, not shown */ } }
  }
  let BUILTIN = [];
  // the quantities the run cannot weigh, shown grayed in the menus: with the total mass only, the masses apart
  let GRAY = [];
  function grayQuantities() {
    const o = (g, parts, name) => ({ g, parts, name });
    GRAY = TOTAL_ONLY ? [o('Orbit 1', [['m', 'i'], ['1', 's']], 'Mass'), o('System', [['m', 'i'], ['0', 's']], 'Central mass'),
      o('Derived', [['m', 'i'], ['1', 's'], [' sin '], ['i', 'i'], ['1', 's']], 'Minimum mass'), o('Derived', [['m', 'i'], ['1', 's'], ['/'], ['m', 'i'], ['0', 's']], 'Mass ratio'),
      o('Derived', [['K', 'i'], ['1', 's']], 'Radial velocity semi-amplitude of the central body')] : [];
  }
  const grayOpts = (g) => GRAY.filter((x) => g === undefined || x.g === g).map((x) => `<option disabled>${esc(lab.txt(x.parts))}  ${esc(x.name)}</option>`).join('');
  const qParts = (key) => (Q[key] ? Q[key].parts : [[key, '']]);
  const qHtml = (key) => lab.html(qParts(key));
  const qSvg = (key, unit = true) => lab.svg(qParts(key)) + (unit && Q[key] && Q[key].unit ? `<tspan> (${esc(Q[key].unit)})</tspan>` : '');
  const qTxt = (key) => lab.txt(qParts(key));
  const qDef = (...keys) => keys.find((k) => Q[k]) || Object.keys(Q)[0];

  // ---------------------------------------------------------------------------------------------------------------
  // 3. State, selection (weights) and statistics
  // ---------------------------------------------------------------------------------------------------------------
  const KEY = 'oracle-analyze-v2';
  const FRESH = () => ({
    tab: 'summary', orbit: 1, skyOrbit: 'all', mode: {}, user: [], n: 50000, branch: 'one',
    families: [], active: 0, on: [], allOn: true, orbitFam: '', orbitFam2: '', views: {},
    summary: { group: 'Orbit 1', level: null, best: true, lm: true },
    sky: { view: 'sky', origin: 'star', ref: 'best', n: null, norm: true, unit: 'mas', best: true, lm: true, data: true, dates: false, jacobi: true, az: null, el: null },
    time: { what: 'dra', body: '1', origin: 'star', n: null, norm: true, unit: 'mas', ref: 'best', fold: false, t0: null, t1: null, best: true, lm: true, data: true },
    hist: { q: null, bins: null, level: null, med: true, best: true, lm: true, prior: false, log: false, norm: true, x0: null, x1: null },
    h2: { x: null, y: null, bins: null, style: 'density', contours: true, best: true, lm: true, equal: false, x0: null, x1: null, y0: null, y1: null },
    corner: { group: 'Orbit 1', vars: null, bins: null, best: true, lm: true, prior: false, contours: true, density: true, titles: true, ranges: 'all', zoom: {} },
    date: { mjd: null, bins: null, unit: 'mas', coords: 'radec', best: true, lm: true, data: false, orbitLine: true },
    trace: { q: 'chi2', best: true, lm: true, log: false, x0: null, x1: null },
  });
  let st;
  try { st = Object.assign(FRESH(), JSON.parse(sessionStorage.getItem(KEY) || 'null') || {}); } catch (e) { st = FRESH(); }
  st.trace = Object.assign(FRESH().trace, st.trace, { x0: null, x1: null });   // a state kept before the traces
  if (!Array.isArray(st.on)) st.on = st.compare ? st.families.map((_, f) => f) : [st.active || 0];   // a state kept before the families were chosen by a click
  delete st.compare;
  // a refresh starts from the whole view of every plot: the zooms, pans and turns are not kept, the values typed in
  // Settings are
  { const T = st.typed || {}; st.views = {}; st.corner.zoom = {};
    ['hist.x0', 'hist.x1', 'h2.x0', 'h2.x1', 'h2.y0', 'h2.y1', 'time.t0', 'time.t1', 'sky.az', 'sky.el'].forEach((p) => { const [a, b] = p.split('.'); if (!T[p] && st[a]) st[a][b] = null; }); }
  ['summary', 'corner'].forEach((t) => { if (st[t].group === 'Your quantities') st[t].group = 'Added'; });   // the user's quantities: the added formulas
  if (typeof st.allOn !== 'boolean') st.allOn = true;
  if (st.families.length === 1 && !st.families[0].conds.length) { st.families = []; st.on = []; }   // no family until one is made
  st.families.forEach((f) => { if (f.join === 'or') f.conds.forEach((c, n) => { if (n) c.op = 'or'; }); delete f.join; });                  // All orbits: chosen at first
  // the history, for the back and forward buttons: the view of the plots only (zooms and pans, the turn of the 3D view,
  // the ranges of time and of the axes), never the settings (what is shown, the reference, the unit...) nor the
  // selection nor the added formulas, so that a setting holds whatever view is brought back. Saves less than 0.6 s
  // apart (a pan, a wheel, typing) make one step. In this page only, 40 steps at most; emptied when a file is read.
  const HIST = [], FUT = []; let histLast = null, histT = 0, histMute = false;
  const VIEW_PATHS = ['time.t0', 'time.t1', 'hist.x0', 'hist.x1', 'h2.x0', 'h2.x1', 'h2.y0', 'h2.y1', 'sky.az', 'sky.el', 'trace.x0', 'trace.x1'];
  const snap = () => JSON.stringify({ views: st.views, corner: st.corner.zoom, at: VIEW_PATHS.map((p) => { const [t, k] = p.split('.'); return st[t][k]; }) });
  function histNote() {
    if (histMute) return;
    const x = snap(); if (histLast === null) { histLast = x; return; } if (x === histLast) return;
    const now = Date.now(); if (now - histT > 600 || !HIST.length) { HIST.push(histLast); if (HIST.length > 40) HIST.shift(); } histT = now; FUT.length = 0;
    histLast = x;
  }
  const histReset = () => { HIST.length = 0; FUT.length = 0; histLast = snap(); };
  function restore(x) {
    histMute = true;
    const v = JSON.parse(x);
    st.views = v.views || {}; st.corner.zoom = v.corner || {};
    VIEW_PATHS.forEach((p, i) => { const [t, k] = p.split('.'); st[t][k] = v.at[i] ?? null; });
    save(); all(); histMute = false; histLast = snap(); histT = 0;
  }
  function back() { const x = HIST.pop(); if (!x) return; FUT.push(snap()); restore(x); }
  function forward() { const x = FUT.pop(); if (!x) return; HIST.push(snap()); restore(x); }
  const save = () => { try { sessionStorage.setItem(KEY, JSON.stringify(st)); } catch (e) { /* private mode */ } histNote(); };

  // the added formulas outlive the session: in this browser (localStorage), and in ~/.oracle/formulas.json through
  // oracle serve, outside the code, so that no update of Oracle touches them. t (ms) dates the last change made by
  // hand: the newest list wins, so that a page left open cannot undo what another one did
  const FKEY = 'oracle-formulas';
  let fTime = 0;
  const fLocal = () => { try { const o = JSON.parse(localStorage.getItem(FKEY) || 'null'); return o && Array.isArray(o.formulas) ? o : null; } catch (e) { return null; } };
  const oneEach = (l) => [...new Map(l.map((u) => [u.key, u])).values()];   // a key once (lists of older versions repeat some)
  const fOut = () => ({ version: 1, t: fTime, formulas: st.user.map((u) => ({ key: u.key, name: u.name, unit: u.unit || '', formula: u.formula, desc: u.desc || '' })) });
  function fApply(o) {
    st.user = oneEach(o.formulas).map((x) => ({ key: x.key, name: x.name, unit: x.unit || '', formula: x.formula, desc: x.desc || '' }));
    fTime = +o.t || 0; save();
    try { localStorage.setItem(FKEY, JSON.stringify(fOut())); } catch (e) { /* private mode */ }
  }
  function persistFormulas(edited) {
    if (edited) fTime = Date.now();
    const o = fOut();
    try { localStorage.setItem(FKEY, JSON.stringify(o)); } catch (e) { /* private mode */ }
    save();
    if (Oracle.served) Oracle.api('api/formulas', { method: 'POST', body: JSON.stringify(o) })
      .then((r) => { if (r && r.stale) { fApply(r); if (S) { buildQuantities(); all(); } } }).catch(() => { /* kept in the browser */ });
  }
  { const o = fLocal(); if (o) fApply(o); }
  Oracle.ready.then(async () => {
    if (!Oracle.served) return;
    try {
      const r = await Oracle.api('api/formulas'), rt = +r.t || 0;
      if (r.none || rt < fTime) { if (st.user.length) persistFormulas(false); }
      else if (rt > fTime || (rt === 0 && fTime === 0 && !st.user.length)) { fApply(r); if (S) { buildQuantities(); all(); } }
    } catch (e) { /* oracle serve too old: the browser keeps them */ }
  });

  // a fixed random order of the orbits, and a fixed random number per orbit, so that drawn orbits never jump
  let PERM = null, RND = null;
  function shuffle() {
    let s = 20261117; const r = () => ((s = (s * 1664525 + 1013904223) >>> 0) / 4294967296);
    PERM = Array.from({ length: N }, (_, k) => k);
    for (let k = N - 1; k > 0; k--) { const j = Math.floor(r() * (k + 1)); [PERM[k], PERM[j]] = [PERM[j], PERM[k]]; }
    RND = new Float64Array(N); for (let k = 0; k < N; k++) RND[k] = r() || 1e-12;
  }
  const FAM_SHAPE = ['circle', 'square', 'triangle'];
  const famColor = (f) => `var(--c${f + 1})`;
  const pointIn = (x, y, poly) => { let c = false; for (let a = 0, b = poly.length - 1; a < poly.length; b = a++) { const [xa, ya] = poly[a], [xb, yb] = poly[b]; if ((ya > y) !== (yb > y) && x < (xb - xa) * (y - ya) / (yb - ya) + xa) c = !c; } return c; };
  const SOFT = (c) => c.type === 'measure' || c.type === 'chi2';
  const condCache = new Map();
  // a condition gives a weight to each orbit: 0 or 1 (hard), or a likelihood (soft)
  function condWeights(c) {
    const { op, on, ...core } = c, id = JSON.stringify(core); if (condCache.has(id)) return condCache.get(id);
    const w = new Float64Array(N).fill(1);
    try {
      if (c.type === 'range') {
        // an end left empty (null) is open: a ≥ x or a < y, so that e < 1 and e ≥ 1 share every orbit; a circular
        // interval, as 330 – 30 on an angle
        const a = Q[c.q].arr, lo = c.lo ?? -Infinity, hi = c.hi ?? Infinity, wrapAround = c.lo != null && c.hi != null && c.lo > c.hi;
        for (let k = 0; k < N; k++) w[k] = (wrapAround ? a[k] >= lo || a[k] <= hi : a[k] >= lo && (c.lo == null ? a[k] < hi : a[k] <= hi)) ? 1 : 0;
      } else if (c.type === 'lasso') { const ax = Q[c.qx].arr, ay = Q[c.qy].arr; for (let k = 0; k < N; k++) w[k] = pointIn(ax[k], ay[k], c.poly) ? 1 : 0; }
      else if (c.type === 'formula') { const a = compile(c.expr).evalAll(); for (let k = 0; k < N; k++) w[k] = a[k] ? 1 : 0; }
      else if (c.type === 'measure') { const a = Q[c.q].arr; for (let k = 0; k < N; k++) { const z = (a[k] - c.mu) / c.sigma; w[k] = Math.exp(-.5 * z * z); } }
      else if (c.type === 'chi2') { const a = compile(c.expr).evalAll(); let mn = Infinity; for (const v of a) if (v < mn) mn = v; for (let k = 0; k < N; k++) w[k] = Number.isFinite(a[k]) ? Math.exp(-.5 * (a[k] - mn)) : 0; }
    } catch (e) { /* a quantity removed: the condition keeps every orbit */ }
    condCache.set(id, w); return w;
  }
  // the conditions of a family, each joined to the one before by and or or (c.op), and before or as in the formulas:
  // A or B and C = A or (B and C). A run of and: the product of the weights; or between runs: the largest.
  function famWeights(f) {                                             // null = every orbit, with the same weight
    const F = st.families[f] || { conds: [] }, on = F.conds.filter((c) => c.on !== false);
    if (!on.length) return null;
    const terms = [[]]; on.forEach((c, n) => { if (n && c.op === 'or') terms.push([]); terms[terms.length - 1].push(c); });
    const w = new Float64Array(N);
    for (const t of terms) {
      const tw = new Float64Array(N).fill(1);
      for (const c of t) { const cw = condWeights(c); for (let k = 0; k < N; k++) tw[k] *= cw[k]; }
      for (let k = 0; k < N; k++) if (tw[k] > w[k]) w[k] = tw[k];
    }
    return w;
  }
  const famSoft = (f) => (st.families[f] || { conds: [] }).conds.some((c) => c.on !== false && SOFT(c));
  // orbits kept (weight > 0), and the effective number with the weights: (Σw)² / Σw²
  function counts(w) {
    if (!w) return { n: N, eff: N };
    let n = 0, s = 0, s2 = 0; for (let k = 0; k < N; k++) if (w[k] > 0) { n++; s += w[k]; s2 += w[k] * w[k]; }
    return { n, eff: s2 ? s * s / s2 : 0 };
  }
  const empty = (w) => w && counts(w).n === 0;
  // the families chosen (a click on a family chooses it or not): one, its orbits; several, compared; none, every orbit.
  // A selection is a family as soon as it has a condition.
  const chosen = () => (hasSel() ? st.families.map((_, f) => f).filter((f) => st.on.includes(f)) : []);   // a family without condition is not one yet
  // "All orbits" is a family too, in ink, chosen or not as the others, never removed
  const ALL_FAM = { f: -1, w: null, color: 'var(--ink)', shape: 'star', label: 'All orbits', tag: 'all' };
  function sets() {
    const on = chosen(), list = (st.allOn ? [ALL_FAM] : []).concat(on.map((f) => ({ f, w: famWeights(f), color: famColor(f), shape: FAM_SHAPE[f], label: `Family ${'ABC'[f]}`, tag: 'ABC'[f] })));
    if (!list.length) list.push(ALL_FAM);                              // nothing chosen: all orbits, as their family
    if (list.length > 1) return { compare: true, ghost: false, list };   // all orbits: the All orbits family, no gray layer under the others
    if (list[0] === ALL_FAM) return { compare: false, ghost: false, list };
    const f = on.length ? on[0] : -1, w = f >= 0 ? famWeights(f) : null;   // none chosen: every orbit
    return { compare: false, ghost: false, list: [{ f, w, color: f >= 0 ? famColor(f) : 'var(--c1)', shape: f >= 0 ? FAM_SHAPE[f] : 'circle', label: w ? 'Selected orbits' : 'All orbits' }] };   // a family alone: its own color and shape
  }
  // where orbits are drawn (Sky, Time) a color is a body: of several families, a main one is drawn in the colors of the
  // bodies, over a secondary one (or none) in gray, the color of no body and no reference (the central body is in gold)
  const FAM2 = 'var(--muted)';
  const famMain = (P) => P.list.find((s) => s.tag === st.orbitFam) || P.list.find((s) => s.f >= 0) || P.list[0];
  const famSecond = (P) => { const m = famMain(P), l = P.list.filter((s) => s !== m); return st.orbitFam2 === 'none' ? null : l.find((s) => s.tag === st.orbitFam2) || l.find((s) => s.f >= 0) || l[0]; };
  function orbitSets() {
    const P = sets(); if (!P.compare) return P;
    return { compare: false, ghost: false, list: [famMain(P)], second: famSecond(P), of: P };
  }
  const famFields = () => {
    const P = sets(); if (!P.compare) return '';
    const m = famMain(P), m2 = famSecond(P), opt = (l, cur) => l.map(([v, t]) => `<option value="${v}"${v === cur ? ' selected' : ''}>${t}</option>`).join('');
    return field('Main family', '', `<select data-s="orbitFam">${opt(P.list.map((s) => [s.tag, s.label]), m.tag)}</select>`)
      + field('Secondary family', '', `<select data-s="orbitFam2">${opt([...P.list.filter((s) => s !== m).map((s) => [s.tag, s.label]), ['none', 'None']], m2 ? m2.tag : 'none')}</select>`);
  };
  // the family in the legend, after each body: Orbit 1 (Family A)
  const famOf = (P) => (P.of ? ` (${P.list[0].label})` : P.list[0].f >= 0 ? ` (Family ${'ABC'[P.list[0].f]})` : '');
  // the last 60 of each family, where there is no room for all
  const last60 = (l) => [...l.filter((x) => x.c.c === FAM2).slice(-60), ...l.filter((x) => x.c.c !== FAM2).slice(-60)];
  const hasSel = () => st.families.length > 0;                         // a family made (by +, or by a first selection on a plot)
  const anySelection = () => st.families.some((_, f) => famWeights(f));
  // weighted quantiles (equal weights without a selection)
  // the order of each column is sorted once, then every quantile is a walk along it
  const ORDER = new WeakMap();
  function order(arr) {
    let o = ORDER.get(arr);
    if (!o) { const idx = []; for (let k = 0; k < arr.length; k++) if (Number.isFinite(arr[k])) idx.push(k); idx.sort((a, b) => arr[a] - arr[b]); o = Uint32Array.from(idx); ORDER.set(arr, o); }
    return o;
  }
  function stats(arr, w, level) {
    const o = order(arr), idx = w ? Array.prototype.filter.call(o, (k) => w[k] > 0) : o;
    if (!idx.length) return { n: 0, med: NaN, lo: NaN, hi: NaN, lo95: NaN, hi95: NaN, min: NaN, max: NaN };
    const cum = new Float64Array(idx.length); let s = 0;
    for (let q = 0; q < idx.length; q++) { s += w ? w[idx[q]] : 1; cum[q] = s; }
    const qf = (p) => { const tgt = p * s; let lo = 0, hi = idx.length - 1; while (lo < hi) { const m = (lo + hi) >> 1; if (cum[m] < tgt) lo = m + 1; else hi = m; } return arr[idx[lo]]; };
    const L = (level || 68) / 100;
    return { n: idx.length, med: qf(.5), lo: qf((1 - L) / 2), hi: qf((1 + L) / 2), lo95: qf(.025), hi95: qf(.975), min: arr[idx[0]], max: arr[idx[idx.length - 1]] };
  }
  // One median and one interval per family, never modes guessed from the shape of a distribution (thresholds that
  // fail on some runs, and cuts that differ from one quantity to the next): two modes are told apart by two families,
  // as bound and unbound orbits (splitE1).
  // the default range of a plot: 99.8% of the orbits, so that a long tail does not crush the rest (as the first page did)
  const qrange = (arr, w) => { const t = stats(arr, w, 99.8); return t.n ? [t.lo, t.hi] : [0, 1]; };
  const level = (x) => (x === null || x === undefined || !(x > 0 && x < 100) ? 68 : x);
  // the drawn orbits: the first ones of the fixed order among those kept; with weights, drawn in proportion to them
  // (Efraimidis and Spirakis: the n largest u^(1/w))
  function pick(w, n) {
    if (!w) return PERM.slice(0, n);
    let soft = false; for (let k = 0; k < N && !soft; k++) if (w[k] > 0 && w[k] < 1) soft = true;
    if (!soft) { const out = []; for (const k of PERM) { if (w[k] > 0) out.push(k); if (out.length >= n) break; } return out; }
    const keys = []; for (let k = 0; k < N; k++) if (w[k] > 0) keys.push([Math.log(RND[k]) / w[k], k]);
    keys.sort((a, b) => b[0] - a[0]); return keys.slice(0, n).map((x) => x[1]);
  }
  // numbers rounded to two significant digits of their error, as in a paper
  const dec = (err) => (!(err > 0) || !Number.isFinite(err) ? 3 : Math.max(0, Math.min(7, 1 - Math.floor(Math.log10(err)))));
  const fx = (x, d) => (Number.isFinite(x) ? minus(Math.abs(x) >= 1e7 || (x !== 0 && Math.abs(x) < 10 ** -d) ? x.toExponential(2) : x.toFixed(d)) : '–');
  function fmtG(x) { if (!Number.isFinite(x)) return '–'; const a = Math.abs(x); return minus(a !== 0 && (a < 1e-3 || a >= 1e6) ? x.toExponential(3) : String(Number(x.toPrecision(5)))); }
  // percentages of counts out of N, with decimals only as many as keep a count of some orbits above 0% and one short
  // of all below 100%; whole: the counts share all the orbits, rounded by the largest remainders to add up to 100
  const pcts = (ns, whole) => {
    let d = 0;
    const raw = () => ns.map((n) => n / N * 100 * 10 ** d);
    while (d < 4 && raw().some((x, i) => ns[i] > 0 && ns[i] < N && (x < 1 || x > 100 * 10 ** d - 1))) d++;
    const f = 10 ** d, x = raw();
    let r = x.map(Math.round);
    if (whole) {
      r = x.map(Math.floor);
      const left = 100 * f - r.reduce((a, b) => a + b, 0);
      x.map((v, i) => [v - r[i], i]).sort((a, b) => b[0] - a[0]).slice(0, left).forEach(([, i]) => { r[i]++; });
    }
    return r.map((v) => (v / f).toFixed(d));
  };
  const pct = (n) => pcts([n])[0];

  // ---------------------------------------------------------------------------------------------------------------
  // 4. Chart kit
  // ---------------------------------------------------------------------------------------------------------------
  function niceStep(raw) { const mag = 10 ** Math.floor(Math.log10(raw)), f = raw / mag; return (f >= 7.5 ? 10 : f >= 3.5 ? 5 : f >= 1.5 ? 2 : 1) * mag; }
  // round ticks; at least two, and none too close to the ends when asked (the cells of the corner touch each other)
  function ticks(lo, hi, n, inner) {
    const a = inner ? lo + (hi - lo) * .08 : lo, b = inner ? hi - (hi - lo) * .08 : hi;
    for (let k = n; k < n + 6; k++) {
      const step = niceStep((hi - lo) / k), d = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
      const out = []; for (let v = Math.ceil(a / step - 1e-9) * step; v <= b + step * 1e-9; v += step) out.push([+v.toFixed(d), minus(v.toFixed(d))]);
      if (out.length >= 2) return out.length > n + 1 ? out.filter((_, i) => i % 2 === 0) : out;
    }
    return [[(lo + hi) / 2, fmtG((lo + hi) / 2)]];
  }
  // round ticks, at most n of them and at least 2, kept off the edges (5%) so that the labels of two panels never touch,
  // all with the decimals of their step: the compromise between round values and the equally spaced ticks of the
  // an earlier notebook (GG Tau)
  function roundTicks(lo, hi, n) {
    const a = lo + (hi - lo) * .05, b = hi - (hi - lo) * .05, e0 = Math.floor(Math.log10(b - a || 1));
    for (let e = e0 - 2; e <= e0 + 1; e++) for (const m of [1, 2, 2.5, 5]) {          // the steps, from the smallest
      const step = m * 10 ** e;
      let d = 0; while (d < 12 && Math.abs(step * 10 ** d - Math.round(step * 10 ** d)) > 1e-6) d++;
      const out = []; for (let v = Math.ceil(a / step - 1e-9) * step; v <= b + step * 1e-9; v += step) out.push(v);
      if (out.length >= 2 && out.length <= n) return out.map((v) => [+v.toFixed(d), minus(v.toFixed(d))]);
    }
    const m = (lo + hi) / 2; return [[m, fmtG(m)]];
  }
  const r1 = (v) => Math.round(v * 10) / 10;
  const pad = (a, b, f = .05) => { const d = (b - a || Math.abs(a) || 1) * f; return [a - d, b + d]; };
  const starPath = (x, y, r = 7, w = 1.8) => `M${x} ${y - r} L${x + w} ${y - w} L${x + r} ${y} L${x + w} ${y + w} L${x} ${y + r} L${x - w} ${y + w} L${x - r} ${y} L${x - w} ${y - w} Z`;
  function marker(shape, color, x, y, r = 4.5) {
    const ring = 'stroke="var(--bg)" stroke-width="1.5"';
    switch (shape) {
      case 'star': return `<path d="${starPath(x, y, r * 1.45, r * .4)}" fill="var(--star)" stroke="var(--bg)" stroke-width="1"/>`;
      case 'square': return `<rect x="${x - r * .9}" y="${y - r * .9}" width="${r * 1.8}" height="${r * 1.8}" fill="${color}" ${ring}/>`;
      case 'triangle': return `<path d="M${x} ${y - r * 1.15} L${x + r} ${y + r * .75} L${x - r} ${y + r * .75} Z" fill="${color}" ${ring}/>`;
      case 'diamond': return `<path d="M${x} ${y - r * 1.2} L${x + r} ${y} L${x} ${y + r * 1.2} L${x - r} ${y} Z" fill="${color}" ${ring}/>`;
      case 'cross': return `<path d="M${x - r} ${y - r} L${x + r} ${y + r} M${x - r} ${y + r} L${x + r} ${y - r}" stroke="${color}" stroke-width="2.2" stroke-linecap="round"/>`;
      default: return `<circle cx="${x}" cy="${y}" r="${r}" fill="${color}" ${ring}/>`;
    }
  }
  const BODY_SHAPE = ['circle', 'square', 'triangle', 'diamond', 'cross'];
  const bodyColor = (j) => (j === 0 ? 'var(--star)' : `var(--c${(j - 1) % 5 + 1})`);
  const bodyShape = (j) => (j === 0 ? 'star' : BODY_SHAPE[(j - 1) % 5]);
  // the light Gaia sees: the central body and each companion with flux (β, fraction of the light in G), as
  // [colour variable, share, body]
  function lightMix() {
    const beta = S.info.gaiaBeta || [], mix = [];
    let rest = 1;
    beta.forEach((b, q) => { if (b > 0 && q < NB) { mix.push([`--c${q % 5 + 1}`, b, q + 1]); rest -= b; } });
    return [['--star', Math.max(0, rest), 0], ...mix].filter((m) => m[1] > 0);
  }
  const mixWho = (mix) => mix.map(([, , j]) => (j ? `companion ${j}` : 'central body')).join(' and ');
  // its colour: the colours of these bodies blended in proportion to their light, as the photocentre itself is placed,
  // so close to the brightest body when it dominates. Computed from the colours of the theme (the plots are drawn again
  // when it changes), and moved toward the ink while it comes close to the colour of another body or of a reference.
  const lightColor = (mix) => Oracle.lightColor(mix, NB);          // shared with the plots of Prepare (layout.js)

  // a Gaia transit: a hexagon (no body has it), in the colour of the light Gaia sees
  const hexPath = (x, y, r) => Oracle.hexPath(x, y, r);
  const hexMark = (x, y, fill, r = 5.2) => `<path d="${hexPath(x, y, r)}" fill="${fill}" stroke="var(--bg)" stroke-width="1.5"/>`;
  const gaiaMark = (x, y, mix, color) => (mix.length > 1 ? hexMark(x, y, color) : marker('star', 'var(--ink)', x, y, 4.4));
  const hexSw = (color) => `<svg class="swatch" viewBox="-7 -7 14 14" style="width:14px;height:14px">${hexMark(0, 0, color, 5)}</svg>`;
  // a body in a legend: its line with its marker on it (the star for the central body)
  const bodySw = (j) => `<svg class="swatch" viewBox="0 0 24 14" style="width:24px;height:14px"><path d="M2 7H22" stroke="${bodyColor(j)}" stroke-width="1.6"/>${marker(bodyShape(j), bodyColor(j), 12, 7, j === 0 ? 4.4 : 4)}</svg>`;
  // the photocentre in a legend: its line with a transit on it
  const photSw = (color) => `<svg class="swatch" viewBox="0 0 24 14" style="width:24px;height:14px"><path d="M2 7H22" stroke="${color}" stroke-width="1.6"/>${hexMark(12, 7, color, 5)}</svg>`;
  // the star: the very one of the central body in the legends of the plots
  const STAR_SW = `<svg class="swatch" viewBox="-8 -8 16 16"><path d="${starPath(0, 0)}" fill="var(--star)"/></svg>`;
  const swatch = (shape, color) => (shape === 'star' ? STAR_SW : `<svg class="swatch" viewBox="-6 -6 12 12">${marker(shape, color, 0, 0, 4)}</svg>`);
  const lineSw = (color, dash, w = 2) => `<svg class="swatch" viewBox="0 0 18 12" style="width:18px"><path d="M1 6 H17" stroke="${color}" stroke-width="${w}" ${dash ? `stroke-dasharray="${dash}"` : ''}/></svg>`;
  // the two reference solutions: on the orbits, in the color of the body, best fit solid and L-M dashed; elsewhere, in
  // raspberry, a cross and a circle. Each on a halo of the background so that they stand out of densities and drawn orbits
  const refIn = (k) => (k === 'lm' ? REF.lm.name : REF[k].name.toLowerCase());
  const REF = { best: { color: 'var(--best)', dash: '', w: 2.6, name: 'Best fit' }, lm: { color: 'var(--best)', dash: '6 4', w: 2.6, name: 'Starting solution' } };
  const MED_W = 1.6;                                                 // the lines of the median and its interval
  const BEST_M = (x, y) => `<path d="M${x - 6} ${y}H${x + 6}M${x} ${y - 6}V${y + 6}" stroke="var(--bg)" stroke-width="5" stroke-linecap="round"/><path d="M${x - 6} ${y}H${x + 6}M${x} ${y - 6}V${y + 6}" stroke="var(--best)" stroke-width="2.4" stroke-linecap="round"/>`;
  const LM_BG = (x, y, fill) => `<circle cx="${x}" cy="${y}" r="5" fill="${fill ? 'var(--bg)' : 'none'}" stroke="var(--bg)" stroke-width="4.5"/>`;
  const LM_RING = (x, y) => `<circle cx="${x}" cy="${y}" r="5" fill="none" stroke="var(--best)" stroke-width="2"/>`;
  const LM_M = (x, y) => LM_BG(x, y) + LM_RING(x, y);
  // both references at once, [kind, x, y] each: the background of the circle, then the cross, then the circle, so that
  // the cross of the best fit passes between the circle of the starting solution and its background. fill: the circle
  // filled with the background (on the axis of a histogram)
  const refMarks = (items, fill) => {
    const lm = items.filter(([k]) => k === 'lm'), best = items.filter(([k]) => k === 'best');
    return lm.map(([, x, y]) => LM_BG(x, y, fill)).join('') + best.map(([, x, y]) => BEST_M(x, y)).join('') + lm.map(([, x, y]) => LM_RING(x, y)).join('');
  };
  // a median and its interval: violet, or the color of the family when several are compared
  const medColor = (P, s) => (P.compare ? s.color : 'var(--med)');
  const REF_M = { best: BEST_M, lm: LM_M };
  const refHalo = (kind, d) => `<path d="${d}" fill="none" stroke="var(--bg)" stroke-width="${REF[kind].w + 4}" stroke-opacity=".95" stroke-linejoin="round"/>`;
  const refStroke = (kind, d, color) => `<path d="${d}" fill="none" stroke="${color}" stroke-width="${REF[kind].w}" ${REF[kind].dash ? `stroke-dasharray="${REF[kind].dash}"` : ''} stroke-linejoin="round"/>`;
  // the reference lines [kind, path, color]: every halo under every line, so that one never hides the other
  const refLines = (list) => list.map(([k, d]) => refHalo(k, d)).join('') + list.map(([k, d, c]) => refStroke(k, d, c)).join('');
  // in a legend: a line of the color given (the orbits), else the mark
  const refSw = (kind, color) => (color ? lineSw(color, REF[kind].dash, REF[kind].w) : `<svg class="swatch" viewBox="-7 -7 14 14" style="width:14px;height:14px">${REF_M[kind](0, 0)}</svg>`);

  // a frame: scales, grid, ticks and axis titles (titles are SVG strings with symbols)
  function frame(o) {
    const m = Object.assign({ l: 58, r: 14, t: 12, b: o.noX ? 22 : 44 }, o.m || {});
    const pw = o.W - m.l - m.r, ph = o.H - m.t - m.b;
    let [x0, x1, y0, y1] = [o.x0, o.x1, o.y0, o.y1];
    if (!(x1 > x0)) [x0, x1] = pad(x0, x0, .05); if (!(y1 > y0)) [y0, y1] = pad(y0, y0, .05);
    if (o.equal) { const k = Math.max((x1 - x0) / pw, (y1 - y0) / ph), cx = (x0 + x1) / 2, cy = (y0 + y1) / 2; [x0, x1, y0, y1] = [cx - k * pw / 2, cx + k * pw / 2, cy - k * ph / 2, cy + k * ph / 2]; }
    const lx = !!o.logx, tx = (v) => (lx ? Math.log10(v) : v);
    const X = (v) => m.l + (o.xrev ? (tx(x1) - tx(v)) : (tx(v) - tx(x0))) / (tx(x1) - tx(x0)) * pw, Y = (v) => m.t + (y1 - v) / (y1 - y0) * ph;
    const ix = (px) => { const f = (px - m.l) / pw, u = o.xrev ? tx(x1) - f * (tx(x1) - tx(x0)) : tx(x0) + f * (tx(x1) - tx(x0)); return lx ? 10 ** u : u; };
    const iy = (py) => y1 - (py - m.t) / ph * (y1 - y0);
    let g = '';
    const xt = lx ? ticks(Math.log10(x0), Math.log10(x1), 5).map(([v]) => [10 ** v, fmtG(10 ** v)]) : o.frac ? roundTicks(x0, x1, o.frac) : ticks(x0, x1, o.xt || 6, o.inner);
    for (const [v, l] of xt) {
      g += `<line x1="${r1(X(v))}" x2="${r1(X(v))}" y1="${m.t}" y2="${m.t + ph}" stroke="var(--border)"/>`;
      if (!o.noX) g += o.rotX ? `<text transform="translate(${r1(X(v)) + 3} ${m.t + ph + 9}) rotate(-35)" text-anchor="end">${l}</text>` : `<text x="${r1(X(v))}" y="${m.t + ph + 15}" text-anchor="middle">${l}</text>`;
    }
    if (!o.noGridY) for (const [v, l] of (o.fracY ? roundTicks(y0, y1, o.fracY) : ticks(y0, y1, o.yt || 5, o.inner && !o.noGridY && !o.yFull))) g += `<line x1="${m.l}" x2="${m.l + pw}" y1="${r1(Y(v))}" y2="${r1(Y(v))}" stroke="var(--border)"/>${o.noY ? '' : `<text x="${m.l - 6}" y="${r1(Y(v)) + 3.5}" text-anchor="end">${o.yLabel ? o.yLabel(v, l) : l}</text>`}`;
    if (o.xlab && !o.noX) g += `<text x="${m.l + pw / 2}" y="${o.H - 8}" text-anchor="middle" class="ax">${o.xlab}</text>`;
    if (o.ylab) g += `<text transform="translate(14 ${m.t + ph / 2}) rotate(-90)" text-anchor="middle" class="ax">${o.ylab}</text>`;
    return { X, Y, ix, iy, m, pw, ph, x0, x1, y0, y1, grid: g, box: [m.l, m.t, pw, ph] };
  }
  let clipN = 0;
  function svgChart(id, W, H, fr, body, extra = '') {
    const clip = 'cp' + (++clipN);
    return `<div class="plot-wrap"><svg class="chart" id="${id}" viewBox="0 0 ${W} ${H}" font-size="11" fill="var(--muted)" font-family="var(--sans)" role="img">
      <style>.ax{fill:var(--ink-soft);font-size:12px}</style>${fr ? `<clipPath id="${clip}"><rect x="${fr.m.l}" y="${fr.m.t}" width="${fr.pw}" height="${fr.ph}"/></clipPath>${fr.grid}<g clip-path="url(#${clip})">${body}</g>` : body}${extra}<g class="ov"></g></svg><div class="tip" hidden></div></div>`;
  }
  // densities: grids of weights drawn in a canvas, put in the SVG as an image
  const hexRgb = (h) => { h = (h || '#888888').replace('#', ''); if (h.length === 3) h = h.split('').map((c) => c + c).join(''); return [0, 2, 4].map((i) => parseInt(h.slice(i, i + 2), 16)); };
  function grid2(ax, ay, w, x0, x1, y0, y1, nx, ny) {
    const g = new Float64Array(nx * ny);
    for (let k = 0; k < N; k++) { const wk = w ? w[k] : 1; if (!(wk > 0)) continue; const i = Math.floor((ax[k] - x0) / (x1 - x0) * nx), j = Math.floor((ay[k] - y0) / (y1 - y0) * ny); if (i >= 0 && i < nx && j >= 0 && j < ny) g[j * nx + i] += wk; }
    return g;
  }
  function smooth(g, nx, ny) {
    const o = new Float64Array(nx * ny), K = [1, 2, 1];
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) { let s = 0, w = 0; for (let b = -1; b <= 1; b++) for (let a = -1; a <= 1; a++) { const ii = i + a, jj = j + b; if (ii < 0 || jj < 0 || ii >= nx || jj >= ny) continue; const q = K[a + 1] * K[b + 1]; s += g[jj * nx + ii] * q; w += q; } o[j * nx + i] = s / w; }
    return o;
  }
  // the 2D levels holding 0.5, 1, 1.5 and 2 σ of a 2D normal law: 1 − exp(−s²/2) (as corner.py)
  const SIG = [.5, 1, 1.5, 2].map((s) => 1 - Math.exp(-s * s / 2));
  function thresholds(sm, levels) {
    const sorted = Array.from(sm).sort((a, b) => b - a), tot = sorted.reduce((a, b) => a + b, 0);
    return levels.map((p) => { let cum = 0; for (const v of sorted) { cum += v; if (cum >= p * tot) return v; } return 0; });
  }
  // (a) the density itself: lapis ramp (one set), or one color growing with the density (all the orbits, in gray)
  // A density is drawn into a canvas, shown at once in a foreignObject: a PNG in an <image> is decoded again at every
  // redraw, so the densities vanished while the view was dragged. The export turns them back into images.
  const CV = new Map(); let cvN = 0;
  function cvTag(cv, box, pixelated) {
    const id = ++cvN; CV.set(id, cv);
    return `<foreignObject ${box.replace(' preserveAspectRatio="none"', '')} data-cv="${id}"${pixelated ? ' data-px="1"' : ''}></foreignObject>`;
  }
  function mountCv(root) {
    root.querySelectorAll('foreignObject[data-cv]').forEach((fo) => {
      const cv = CV.get(+fo.dataset.cv); if (!cv) return; CV.delete(+fo.dataset.cv);
      cv.style.cssText = `display:block;width:100%;height:100%;${fo.dataset.px ? 'image-rendering:pixelated;' : ''}`;
      fo.append(cv);
    });
    CV.clear();                                                        // those of a plot not shown
  }
  function densityImg(g, nx, ny, color, alpha = 1) {
    const cv = document.createElement('canvas'); cv.width = nx; cv.height = ny;
    const cx = cv.getContext('2d'), im = cx.createImageData(nx, ny);
    let max = 0; for (const v of g) if (v > max) max = v;
    const ramp = ['--q1', '--q2', '--q3', '--q4', '--q5'].map((v) => hexRgb(cssVar(v))), one = color ? hexRgb(cssVar(color)) : null;
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
      const v = g[j * nx + i]; if (!v) continue;
      const t = Math.pow(v / max, .6), p = ((ny - 1 - j) * nx + i) * 4;          // gamma .6, as PowerNorm in the notebook
      let c, a = 255 * alpha;
      if (one) { c = one; a = 255 * alpha * (.08 + .92 * t); }
      else { const u = t * 4, k = Math.min(3, Math.floor(u)), f = u - k; c = ramp[k].map((x, q) => x + (ramp[k + 1][q] - x) * f); }
      im.data[p] = c[0]; im.data[p + 1] = c[1]; im.data[p + 2] = c[2]; im.data[p + 3] = a;
    }
    cx.putImageData(im, 0, 0);
    return cv;
  }
  // (b) filled contours: bands between the levels of 0.5, 1, 1.5, 2 σ, smooth (interpolated at 4 times the grid)
  function bandsImg(sm, nx, ny, color, thr, scale = 1) {
    const F = 4, W = nx * F, Hh = ny * F, cv = document.createElement('canvas'); cv.width = W; cv.height = Hh;
    const cx = cv.getContext('2d'), im = cx.createImageData(W, Hh), c = hexRgb(cssVar(color)), A = [.2, .34, .5, .68];
    const at = (i, j) => sm[Math.max(0, Math.min(ny - 1, j)) * nx + Math.max(0, Math.min(nx - 1, i))];
    for (let py = 0; py < Hh; py++) for (let px = 0; px < W; px++) {
      const gx = (px + .5) / F - .5, gy = (Hh - 1 - py + .5) / F - .5, i = Math.floor(gx), j = Math.floor(gy), fx_ = gx - i, fy = gy - j;
      const v = (at(i, j) * (1 - fx_) + at(i + 1, j) * fx_) * (1 - fy) + (at(i, j + 1) * (1 - fx_) + at(i + 1, j + 1) * fx_) * fy;
      let b = -1; for (let q = 0; q < thr.length; q++) if (thr[q] > 0 && v >= thr[q]) { b = thr.length - 1 - q; break; }   // the inner level is the darkest
      if (b < 0) continue;
      const p = (py * W + px) * 4; im.data[p] = c[0]; im.data[p + 1] = c[1]; im.data[p + 2] = c[2]; im.data[p + 3] = 255 * A[b] * scale;
    }
    cx.putImageData(im, 0, 0);
    return cv;
  }
  // (c) contour lines, marching squares on the smoothed grid (padded with zeros, so that they close)
  // segments that share an end joined into polylines (the ends of two neighbouring cells are computed alike): a dashed
  // contour then has its dashes along the line, instead of restarting at every cell
  function chain(segs) {
    const key = (p) => p[0] + ',' + p[1], at = new Map(), used = new Uint8Array(segs.length);
    segs.forEach((sg, n) => { for (const p of sg) { const k = key(p); if (!at.has(k)) at.set(k, []); at.get(k).push(n); } });
    const next = (p) => { const l = at.get(key(p)) || []; for (const n of l) if (!used[n]) return n; return -1; };
    let d = '';
    for (let n0 = 0; n0 < segs.length; n0++) {
      if (used[n0]) continue;
      used[n0] = 1;
      const line = [segs[n0][0], segs[n0][1]];
      for (const back of [false, true]) {                               // grow at its end, then at its start
        for (;;) {
          const end = back ? line[0] : line[line.length - 1], n = next(end); if (n < 0) break;
          used[n] = 1; const [a, b] = segs[n], p = key(a) === key(end) ? b : a;
          if (back) line.unshift(p); else line.push(p);
        }
      }
      d += 'M' + line.map((p) => p[0] + ' ' + p[1]).join('L');
    }
    return d;
  }
  function contourLines(sm, nx, ny, X, Y, x0, x1, y0, y1, thr, color, widths, dashes) {
    const P = nx + 2, Qn = ny + 2, pg = new Float64Array(P * Qn);
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) pg[(j + 1) * P + i + 1] = sm[j * nx + i];
    const dx = (x1 - x0) / nx, dy = (y1 - y0) / ny, cxp = (i) => X(x0 + (i - .5) * dx), cyp = (j) => Y(y0 + (j - .5) * dy);
    let out = '';
    thr.forEach((t, li) => {
      if (!(t > 0)) return;
      const segs = [];
      for (let j = 0; j < Qn - 1; j++) for (let i = 0; i < P - 1; i++) {
        const a = pg[j * P + i], b = pg[j * P + i + 1], c = pg[(j + 1) * P + i + 1], e = pg[(j + 1) * P + i];
        const id = (a > t) | ((b > t) << 1) | ((c > t) << 2) | ((e > t) << 3); if (id === 0 || id === 15) continue;
        const lerp = (u, v) => (t - u) / (v - u || 1e-12);
        const E = [[cxp(i) + (cxp(i + 1) - cxp(i)) * lerp(a, b), cyp(j)], [cxp(i + 1), cyp(j) + (cyp(j + 1) - cyp(j)) * lerp(b, c)],
          [cxp(i) + (cxp(i + 1) - cxp(i)) * lerp(e, c), cyp(j + 1)], [cxp(i), cyp(j) + (cyp(j + 1) - cyp(j)) * lerp(a, e)]];
        const S2 = { 1: [[0, 3]], 2: [[0, 1]], 3: [[1, 3]], 4: [[1, 2]], 5: [[0, 1], [2, 3]], 6: [[0, 2]], 7: [[2, 3]], 8: [[2, 3]], 9: [[0, 2]], 10: [[0, 3], [1, 2]], 11: [[1, 2]], 12: [[1, 3]], 13: [[0, 1]], 14: [[0, 3]] }[id];
        for (const [u, v] of S2) segs.push([[r1(E[u][0]), r1(E[u][1])], [r1(E[v][0]), r1(E[v][1])]]);
      }
      const d = chain(segs);
      out += `<path d="${d}" fill="none" stroke="${color}" stroke-width="${widths[li]}" ${dashes[li] ? `stroke-dasharray="${dashes[li]}"` : ''} stroke-linecap="round" stroke-linejoin="round"/>`;
    });
    return out;
  }
  const poly = (pts, X, Y) => pts.map(([x, y], i) => (i ? 'L' : 'M') + r1(X(x)) + ' ' + r1(Y(y))).join('');
  const errBars = (x, y, ex, ey, X, Y) => {
    let d = ''; const cap = 3;
    if (ex) { const a = r1(X(x - ex)), b = r1(X(x + ex)), yy = r1(Y(y)); if (Math.abs(b - a) > 6) d += `M${a} ${yy}H${b}M${a} ${yy - cap}V${yy + cap}M${b} ${yy - cap}V${yy + cap}`; }
    if (ey) { const a = r1(Y(y - ey)), b = r1(Y(y + ey)), xx = r1(X(x)); if (Math.abs(b - a) > 6) d += `M${xx} ${a}V${b}M${xx - cap} ${a}H${xx + cap}M${xx - cap} ${b}H${xx + cap}`; }
    return d ? `<path d="${d}" stroke="var(--muted)" opacity=".8" fill="none"/>` : '';
  };
  // an error bar along any direction (a Gaia transit along its scan), with its caps across it, in pixels
  const segBar = (ax, ay, bx, by) => {
    const L = Math.hypot(bx - ax, by - ay); if (!(L > 6)) return '';
    const px = -(by - ay) / L * 3, py = (bx - ax) / L * 3;
    return `<path d="M${r1(ax)} ${r1(ay)}L${r1(bx)} ${r1(by)}M${r1(ax - px)} ${r1(ay - py)}L${r1(ax + px)} ${r1(ay + py)}M${r1(bx - px)} ${r1(by - py)}L${r1(bx + px)} ${r1(by + py)}" stroke="var(--muted)" opacity=".8" fill="none"/>`;
  };
  const hit = (x, y, tip, r = 8) => `<circle cx="${r1(x)}" cy="${r1(y)}" r="${r}" fill="transparent" data-tip="${esc(tip)}"/>`;
  const mjdDate = (mjd) => { const d = new Date((mjd - 40587) * 864e5); return Number.isNaN(+d) ? '–' : d.toISOString().slice(0, 10); };
  const toMJD = (s) => { const d = new Date(s + 'T00:00:00Z'); return Number.isNaN(+d) ? NaN : d / 864e5 + 40587; };
  const ramp = (id) => `<svg class="swatch" viewBox="0 0 30 12" style="width:30px"><defs><linearGradient id="${id}"><stop offset="0" stop-color="var(--q1)"/><stop offset="1" stop-color="var(--q5)"/></linearGradient></defs><rect x="0" y="2" width="30" height="8" rx="2" fill="url(#${id})"/></svg>`;
  const grayRamp = '<svg class="swatch" viewBox="0 0 30 12" style="width:30px"><defs><linearGradient id="lg-gray"><stop offset="0" stop-color="var(--muted)" stop-opacity=".1"/><stop offset="1" stop-color="var(--muted)" stop-opacity=".9"/></linearGradient></defs><rect x="0" y="2" width="30" height="8" rx="2" fill="url(#lg-gray)" stroke="var(--border)" stroke-width=".5"/></svg>';
  const bandSw = (color) => `<svg class="swatch" viewBox="0 0 30 12" style="width:30px">${[.12, .22, .34, .5].map((a, i) => `<rect x="${i * 7.5}" y="2" width="7.5" height="8" fill="${color}" fill-opacity="${a}"/>`).join('')}</svg>`;

  // interactions: each chart registers regions; a drag moves the view (by default), selects (brush or outline), zooms
  // (rectangle) or turns (3D); a pinch, Ctrl + wheel, or the wheel alone under Zoom, zooms in and out around the pointer
  const REG = {}, PINCH = { id: null };
  // a click on a plot gives it the wheel, which then zooms there; a click anywhere else gives the wheel back to the page
  let WHEEL = null;
  document.addEventListener('pointerdown', (e) => { const c = e.target.closest && e.target.closest('svg.chart'); WHEEL = c ? c.id : null; }, true);
  // the view of a chart zoomed by a factor around a point of the window, axes included (redrawn once a frame)
  let zoomPend = null;
  function zoomBy(id, cx, cy, f) {
    if (zoomPend && zoomPend.id === id) { zoomPend.f *= f; zoomPend.cx = cx; zoomPend.cy = cy; return; }
    zoomPend = { id, cx, cy, f };
    requestAnimationFrame(() => {
      const z = zoomPend; zoomPend = null;
      const svg = document.getElementById(z.id), R = REG[z.id]; if (!svg || !R) return;
      const p = svg.createSVGPoint(); p.x = z.cx; p.y = z.cy; const { x, y } = p.matrixTransform(svg.getScreenCTM().inverse());
      const reg = R.regions.find((r) => r.zoom && x >= r.box[0] && x <= r.box[0] + r.box[2] && y >= r.box[1] && y <= r.box[1] + r.box[3]); if (!reg) return;
      const [bx, by, bw, bh] = reg.box, at = (u, c) => c + (u - c) * z.f, s2 = (u, v) => [Math.min(u, v), Math.max(u, v)];
      const xs = s2(reg.ix(at(bx, x)), reg.ix(at(bx + bw, x))), ys = reg.xOnly ? null : s2(reg.iy(at(by, y)), reg.iy(at(by + bh, y)));
      if (![...xs, ...(ys || [])].every(Number.isFinite)) return;
      (reg.pan || reg.zoom)(xs, ys);
    });
  }
  document.addEventListener('keydown', (e) => {                         // ⌘Z or Ctrl+Z, out of the fields: back one step; with ⇧, forward
    if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === 'z' && !e.target.closest('input, textarea, select, dialog')) { e.preventDefault(); if (e.shiftKey) forward(); else back(); }
  });
  function bindChart(id) {
    const svg = document.getElementById(id), R = REG[id]; if (!svg || !R) return;
    const tip = svg.parentElement.querySelector('.tip');
    const pt = (e) => { const p = svg.createSVGPoint(); p.x = e.clientX; p.y = e.clientY; return p.matrixTransform(svg.getScreenCTM().inverse()); };
    const inBox = (p, b) => p.x >= b[0] && p.x <= b[0] + b[2] && p.y >= b[1] && p.y <= b[1] + b[3];
    const ov = svg.querySelector('.ov'), NS = 'http://www.w3.org/2000/svg';
    // Turn exists in 3D only: elsewhere it is Move
    const mode = () => { const m = st.mode[st.tab] || R.defaultMode || 'pan'; return m === 'rotate' && !R.rotate ? 'pan' : m; };
    svg.classList.toggle('sel-mode', mode() === 'select'); svg.classList.toggle('rot-mode', mode() === 'rotate'); svg.classList.toggle('pan-mode', mode() === 'pan'); svg.classList.toggle('point-mode', mode() === 'point');
    // Point: a cross-hair follows the mouse, and the values of the axes there are written in the top left corner of the
    // panel, out of the way
    let cross = null, read = null;
    const clearPoint = () => { if (cross) { cross.remove(); cross = null; } if (read) { read.remove(); read = null; } };
    const pointAt = (e) => {
      const p = pt(e), reg = R.regions.find((r) => inBox(p, r.box));
      if (!reg) { clearPoint(); return; }
      const [bx, by, bw, bh] = reg.box;
      if (!cross) { cross = document.createElementNS(NS, 'path'); cross.setAttribute('class', 'cross'); ov.append(cross); }
      cross.setAttribute('d', `M${p.x} ${by}V${by + bh}` + (reg.xOnly ? '' : `M${bx} ${p.y}H${bx + bw}`));
      const xv = fmtG(+reg.ix(p.x).toPrecision(5)), yv = fmtG(+reg.iy(p.y).toPrecision(5)), txt = reg.xOnly ? xv : `${xv}, ${yv}`;
      if (!read) { read = document.createElementNS(NS, 'g'); read.setAttribute('class', 'point-read'); read.innerHTML = '<rect rx="4"/><text/>'; ov.append(read); }
      const T = read.querySelector('text'), Rc = read.querySelector('rect');
      // measured once written, and smaller when the panel is narrow (the corner), so that it stays inside it
      T.textContent = txt; T.style.fontSize = '12px'; T.setAttribute('x', bx + 9);
      let w = T.getBBox().width, fs = 12;
      if (w > bw - 18) { fs = Math.max(6, 12 * (bw - 18) / w); T.style.fontSize = fs + 'px'; w = T.getBBox().width; }
      const h = fs + 7; T.setAttribute('y', by + 4 + h / 2 + fs * .35);
      Rc.setAttribute('x', bx + 4); Rc.setAttribute('y', by + 4); Rc.setAttribute('height', h); Rc.setAttribute('width', w + 10);
    };
    let drag = null;
    // a press on a plot never starts a selection of text (Safari starts it on mousedown, whatever pointerdown does)
    svg.addEventListener('mousedown', (e) => { if (e.button !== 0) return; e.preventDefault(); const s = getSelection(); if (s) s.removeAllRanges(); });
    svg.addEventListener('pointerdown', (e) => {
      if (e.button !== 0) return;
      const p = pt(e), reg = R.regions.find((r) => inBox(p, r.box)); if (!reg) return;
      const md = mode(); if (md === 'point') return; if (md === 'select' && !reg.select && !reg.lasso) return;
      if ((md === 'zoom' || md === 'pan') && !reg.zoom) return;
      e.preventDefault();
      if (md === 'pan') {                                            // the view follows the mouse, axes included (redrawn once a frame)
        const k = svg.viewBox.baseVal.width / svg.getBoundingClientRect().width, cx = e.clientX, cy = e.clientY, [bx, by, bw, bh] = reg.box;
        let pend = null, raf = 0;
        const apply = () => {
          raf = 0; if (!pend) return; const dx = pend.x, dy = reg.xOnly ? 0 : pend.y; pend = null;
          const xs = [reg.ix(bx - dx), reg.ix(bx + bw - dx)].sort((u, v) => u - v), ys = [reg.iy(by - dy), reg.iy(by + bh - dy)].sort((u, v) => u - v);
          (reg.pan || reg.zoom)(xs, reg.xOnly ? null : ys);
          const s2 = document.getElementById(id); if (s2) s2.classList.add('panning');
        };
        const mv = (ev) => { pend = { x: (ev.clientX - cx) * k, y: (ev.clientY - cy) * k }; if (!raf) raf = requestAnimationFrame(apply); };
        const up = () => { window.removeEventListener('pointermove', mv); window.removeEventListener('pointerup', up); if (raf) { cancelAnimationFrame(raf); apply(); } const s2 = document.getElementById(id); if (s2) s2.classList.remove('panning'); };
        window.addEventListener('pointermove', mv); window.addEventListener('pointerup', up);
        svg.classList.add('panning');
        return;
      }
      if (md === 'rotate') {                                         // the plot is redrawn as it turns: follow the mouse on the window
        let cx = e.clientX, cy = e.clientY, nx = cx, ny = cy, raf = 0;
        const turn = () => { raf = 0; const r = REG[id]; if (r && r.rotate) r.rotate(nx - cx, ny - cy, false); cx = nx; cy = ny; };   // one drawing a frame
        const mv = (ev) => { nx = ev.clientX; ny = ev.clientY; if (!raf) raf = requestAnimationFrame(turn); };
        const up = () => { window.removeEventListener('pointermove', mv); window.removeEventListener('pointerup', up); if (raf) { cancelAnimationFrame(raf); turn(); } const r = REG[id]; if (r && r.rotate) r.rotate(0, 0, true); };
        window.addEventListener('pointermove', mv); window.addEventListener('pointerup', up);
        return;
      }
      svg.setPointerCapture(e.pointerId);
      const el = document.createElementNS(NS, (md === 'select' && reg.lasso) || (md === 'zoom' && reg.preview) ? 'path' : 'rect'); el.setAttribute('class', 'lasso');
      if (md === 'zoom' && reg.preview) { const g = svg.querySelector('g[clip-path]'); g.insertBefore(el, g.firstChild); } else ov.append(el);   // the cube behind the curves
      drag = { reg, md, p0: p, pts: [p], el, cx: e.clientX, cy: e.clientY };
    });
    svg.addEventListener('pointermove', (e) => {
      if (!drag && mode() === 'point' && tip) { pointAt(e); return; }
      if (!drag) {
        const t = e.target.closest && e.target.closest('[data-tip]');
        if (t && tip) {
          tip.hidden = false; tip.innerHTML = t.dataset.tip.split('|').map((x, i) => (i ? `<div class="muted">${Oracle.tipHtml(x)}</div>` : `<div>${Oracle.tipHtml(x)}</div>`)).join('');
          const b = svg.parentElement.getBoundingClientRect(); let x = e.clientX - b.left + 12; const y = e.clientY - b.top + 12;
          if (x + tip.offsetWidth > b.width) x = e.clientX - b.left - tip.offsetWidth - 12; tip.style.left = x + 'px'; tip.style.top = y + 'px';
        } else if (tip) tip.hidden = true;
        return;
      }
      const p = pt(e), b = drag.reg.box, cl = (q) => ({ x: Math.max(b[0], Math.min(b[0] + b[2], q.x)), y: Math.max(b[1], Math.min(b[1] + b[3], q.y)) }), q = cl(p);
      if (drag.md === 'rotate') { R.rotate(e.clientX - drag.cx, e.clientY - drag.cy, false); drag.cx = e.clientX; drag.cy = e.clientY; return; }
      if (drag.md === 'select' && drag.reg.lasso) { drag.pts.push(q); drag.el.setAttribute('d', drag.pts.map((u, i) => (i ? 'L' : 'M') + u.x + ' ' + u.y).join('') + 'Z'); return; }
      if (drag.md === 'zoom' && drag.reg.preview) {
        const s2 = (u, v) => [Math.min(u, v), Math.max(u, v)], r = drag.reg; drag.q = q;
        drag.el.setAttribute('d', r.preview(s2(r.ix(drag.p0.x), r.ix(q.x)), s2(r.iy(drag.p0.y), r.iy(q.y)))); return;
      }
      const xOnly = drag.md === 'select' || drag.reg.xOnly, a = cl(drag.p0);
      drag.el.setAttribute('x', Math.min(a.x, q.x)); drag.el.setAttribute('width', Math.abs(q.x - a.x));
      drag.el.setAttribute('y', xOnly ? b[1] : Math.min(a.y, q.y)); drag.el.setAttribute('height', xOnly ? b[3] : Math.abs(q.y - a.y));
      drag.q = q;
    });
    const end = () => {
      if (!drag) return; const d = drag; drag = null; if (d.el) d.el.remove();
      if (d.md === 'rotate') { R.rotate(0, 0, true); return; }
      const r = d.reg;
      if (d.md === 'select' && r.lasso) { if (d.pts.length > 4) r.lasso(d.pts.map((u) => [r.ix(u.x), r.iy(u.y)])); return; }
      if (!d.q || Math.abs(d.q.x - d.p0.x) < 4) return;
      const xa = r.ix(d.p0.x), xb = r.ix(d.q.x);
      if (d.md === 'select') r.select(Math.min(xa, xb), Math.max(xa, xb));
      else r.zoom([Math.min(xa, xb), Math.max(xa, xb)], r.xOnly || Math.abs(d.q.y - d.p0.y) < 4 ? null : [Math.min(r.iy(d.p0.y), r.iy(d.q.y)), Math.max(r.iy(d.p0.y), r.iy(d.q.y))]);
    };
    svg.addEventListener('pointerup', end); svg.addEventListener('pointercancel', end);
    svg.addEventListener('pointerleave', () => { if (tip) tip.hidden = true; clearPoint(); });
    svg.addEventListener('dblclick', (e) => { const p = pt(e), reg = R.regions.find((r) => inBox(p, r.box)); if (reg && reg.reset) reg.reset(); });
    const over = (e) => { const p = pt(e); return R.regions.some((r) => r.zoom && inBox(p, r.box)); };
    svg.addEventListener('wheel', (e) => {
      const pinch = e.ctrlKey || e.metaKey;
      if ((!pinch && mode() !== 'zoom' && WHEEL !== id) || !over(e)) return;   // the plot not clicked, out of Zoom: the page scrolls
      e.preventDefault(); if (drag) return;
      const dy = e.deltaY * (e.deltaMode === 1 ? 16 : 1);              // in lines with a mouse in Firefox
      zoomBy(id, e.clientX, e.clientY, Math.exp(Math.max(-60, Math.min(60, dy)) * (pinch ? .01 : .004)));
    }, { passive: false });
    // Safari says a pinch by its own events, the scale counted from the start of the gesture
    svg.addEventListener('gesturestart', (e) => { if (!over(e)) return; e.preventDefault(); PINCH.id = id; PINCH.scale = 1; PINCH.x = e.clientX; PINCH.y = e.clientY; });
    svg.addEventListener('gesturechange', (e) => {
      if (PINCH.id !== id) return; e.preventDefault(); if (drag || !(e.scale > 0)) return;
      zoomBy(id, PINCH.x, PINCH.y, PINCH.scale / e.scale); PINCH.scale = e.scale;
    });
    svg.addEventListener('gestureend', (e) => { if (PINCH.id === id) { e.preventDefault(); PINCH.id = null; } });
  }
  function plotHead(title, o = {}) {
    let md = st.mode[st.tab] || o.def || 'pan'; if (md === 'rotate' && !o.turn) md = 'pan';
    const TURN = '<svg viewBox="0 0 16 16"><path d="M13 8 A5 5 0 1 1 11.5 4.4 M11.8 1.6 L11.6 4.6 L8.6 4.4"/></svg>';
    const MOVE = '<svg viewBox="0 0 16 16"><path d="M8 1.8 V14.2 M1.8 8 H14.2 M6.2 3.6 L8 1.8 L9.8 3.6 M6.2 12.4 L8 14.2 L9.8 12.4 M3.6 6.2 L1.8 8 L3.6 9.8 M12.4 6.2 L14.2 8 L12.4 9.8"/></svg>';
    const LASSO = '<svg viewBox="0 0 16 16"><path d="M8 3 C12.5 3 14 5 14 6.8 C14 8.8 11.5 10 8 10 C4.5 10 2 8.8 2 6.8 C2 5 3.5 3 8 3 Z" stroke-dasharray="2 1.6"/><path d="M5 9.6 C4.4 11 5 12.6 6.4 13.4"/></svg>';
    const ZOOM = '<svg viewBox="0 0 16 16"><circle cx="7" cy="7" r="4.2"/><path d="M10.2 10.2 L13.6 13.6 M5.2 7 H8.8 M7 5.2 V8.8"/></svg>';
    const DL = '<svg viewBox="0 0 16 16"><path d="M8 2.5 V10 M5 7.2 L8 10.2 L11 7.2 M3 12.8 H13"/></svg>';
    const POINT = '<svg viewBox="0 0 16 16"><circle cx="8" cy="8" r="3.2"/><path d="M8 1.5 V4.8 M8 11.2 V14.5 M1.5 8 H4.8 M11.2 8 H14.5"/></svg>';
    // no title: what the plot shows is plain; the head keeps only the tools, on the left
    return `<div class="plot-head"><div class="tools">
      <span class="seg">${o.nav === false ? '' : `<button type="button" class="tool-btn${md === 'pan' ? ' on' : ''}" data-mode="pan" title="Drag to move the view">${MOVE}Move</button>${o.turn ? `<button type="button" class="tool-btn${md === 'rotate' ? ' on' : ''}" data-mode="rotate" title="Drag to turn the view">${TURN}Turn</button>` : ''}<button type="button" class="tool-btn${md === 'zoom' ? ' on' : ''}" data-mode="zoom" title="Drag a rectangle to zoom, turn the wheel to zoom in or out">${ZOOM}Zoom</button>`}${o.select ? `<button type="button" class="tool-btn${md === 'select' ? ' on' : ''}" data-mode="select" title="Drag to keep only some orbits">${LASSO}Select</button>` : ''}${o.point === false ? '' : `<button type="button" class="tool-btn${md === 'point' ? ' on' : ''}" data-mode="point" title="Point at the plot to read the values there">${POINT}Point</button>`}</span>
      <span class="seg hist-btns"><button type="button" class="tool-btn icon" data-act="back" title="Back one step (⌘Z)" aria-label="Back one step"${HIST.length ? '' : ' disabled'}><svg viewBox="0 0 16 16"><path d="M5.5 3.5 L2.5 6.5 L5.5 9.5 M2.5 6.5 H10 A3.5 3.5 0 0 1 10 13.5 H7"/></svg></button><button type="button" class="tool-btn icon" data-act="fwd" title="Forward one step (⇧⌘Z)" aria-label="Forward one step"${FUT.length ? '' : ' disabled'}><svg viewBox="0 0 16 16"><path d="M10.5 3.5 L13.5 6.5 L10.5 9.5 M13.5 6.5 H6 A3.5 3.5 0 0 0 6 13.5 H9"/></svg></button><button type="button" class="tool-btn icon" data-act="unzoom" title="Reset the view" aria-label="Reset the view"${o.zoomed ? '' : ' disabled'}><svg viewBox="0 0 16 16"><path d="M3 8a5 5 0 1 0 1.5-3.5"/><path d="M3 2.5v2.7h2.7"/></svg></button></span>
      <span class="dl-btns"><button type="button" class="tool-btn" data-act="export" data-kind="svg" data-name="${esc(o.file || st.tab)}" title="Download this plot as SVG (vector), in day colors on white">${DL}SVG</button><button type="button" class="tool-btn" data-act="export" data-kind="png" data-name="${esc(o.file || st.tab)}" title="Download this plot as PNG at 4 times the screen size (about 600 dpi at the width of an article column), in day colors on white">${DL}PNG</button></span></div></div>`;
  }
  // A figure for an article: always in day colors on white, whatever the theme on screen. The plot is redrawn in the
  // light theme for the time of the copy (the densities are images painted with the theme's colors), then back.
  function exportPlot(btn) {
    const idx = [...$('plots').querySelectorAll('.plot-box')].indexOf(btn.closest('.plot-box')), kind = btn.dataset.kind, name = btn.dataset.name || 'plot';
    const root = document.documentElement, prev = root.dataset.theme;
    const dark = prev === 'dark' || (!prev && matchMedia('(prefers-color-scheme: dark)').matches);
    if (dark) { root.dataset.theme = 'light'; drawPlot(); }
    const box = $('plots').querySelectorAll('.plot-box')[idx], svgs = box ? [...box.querySelectorAll('svg.chart')] : [];
    let txt = '', W = 0, y = 0;
    if (svgs.length) {
      // strict XML, child by child: innerHTML writes &nbsp;, which an SVG read as an image cannot parse
      const parts = svgs.map((sv0) => {
        // a copy where each density canvas is an image again (a canvas does not serialize)
        const sv = sv0.cloneNode(true), src = [...sv0.querySelectorAll('foreignObject[data-cv]')];
        [...sv.querySelectorAll('foreignObject[data-cv]')].forEach((fo, n) => {
          const cv = src[n].querySelector('canvas'), im = document.createElementNS('http://www.w3.org/2000/svg', 'image');
          for (const a of ['x', 'y', 'width', 'height']) im.setAttribute(a, fo.getAttribute(a));
          im.setAttribute('preserveAspectRatio', 'none'); if (fo.dataset.px) im.setAttribute('style', 'image-rendering:pixelated');
          if (cv) im.setAttribute('href', cv.toDataURL());
          fo.replaceWith(im);
        });
        const [, , w, h] = sv.getAttribute('viewBox').split(' ').map(Number); const xs = new XMLSerializer(), g = `<g transform="translate(0 ${y})">${[...sv.childNodes].map((n) => xs.serializeToString(n)).join('')}</g>`; y += h + 8; W = Math.max(W, w); return g; });
      y -= 8;
      txt = `<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 ${W} ${y}" width="${W}" height="${y}" font-size="11" font-family="${cssVar('--sans').replace(/"/g, "'")}" fill="${cssVar('--muted')}"><rect width="100%" height="100%" fill="#ffffff"/>${parts.join('')}</svg>`;
      txt = txt.replace(/<g class="ov"><\/g>/g, '').replace(/var\((--[\w-]+)\)/g, (_, v) => cssVar(v).replace(/"/g, "'"));   // a font list has quotes, inside attributes
    }
    if (dark) { if (prev) root.dataset.theme = prev; else delete root.dataset.theme; drawPlot(); }
    if (!txt) return;
    const save = (blob, ext) => { const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = `${name}.${ext}`; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 2000); };
    const svgBlob = new Blob([txt], { type: 'image/svg+xml' });
    if (kind !== 'png') return save(svgBlob, 'svg');
    const img = new Image(), url = URL.createObjectURL(svgBlob), k = 4;
    img.onload = () => {
      const c = document.createElement('canvas'); c.width = W * k; c.height = y * k;
      const g = c.getContext('2d'); g.scale(k, k); g.drawImage(img, 0, 0, W, y); URL.revokeObjectURL(url);
      c.toBlob((b) => save(b, 'png'), 'image/png');
    };
    img.onerror = () => { URL.revokeObjectURL(url); btn.title = 'This plot could not be turned into a PNG. Download the SVG instead.'; btn.classList.add('off'); };
    img.src = url;
  }
  const legend = (items) => `<div class="legend">${items.filter(Boolean).map(([s, t]) => `<span>${s}${t}</span>`).join('')}</div>`;
  // a family by its name in its color, no icon (the shapes belong to the bodies)
  const famTag = (s) => `<span class="fam-tag" style="color:${s.color}">${s.label}</span>`;
  const famLegend = (P) => (P.compare ? P.list.map((s) => ['', `${famTag(s)} <span class="muted">${thousands(counts(s.w).n)}</span>`]) : []);
  const allLegend = (P, line) => (P.ghost ? [line ? lineSw('var(--ink)', '', 1.3) : grayRamp, 'All orbits'] : null);
  const refLegend = (o, color) => [o.best && [refSw('best', color), 'Best'], o.lm && [refSw('lm', color), 'Start']];   // short: named in full in Show

  // ---------------------------------------------------------------------------------------------------------------
  // 5. The tools
  // ---------------------------------------------------------------------------------------------------------------
  const TABS_ALL = [['summary', 'Summary'], ['sky', 'Sky'], ['time', 'Time'], ['hist', 'Histogram'], ['h2', 'Histogram 2D'], ['corner', 'Corner'], ['date', 'Prediction']];
  let TABS = TABS_ALL;
  const GROUPS = () => [...Array.from({ length: NB }, (_, j) => `Orbit ${j + 1}`), 'System', 'Derived', ...(st.user.some((u) => Q[u.key]) ? ['Added'] : [])];
  const keysOf = (g) => Object.keys(Q).filter((k) => Q[k].group === g);
  // at the top of the added formulas: the window that adds, changes, and removes them
  const ADD_ITEMS = () => '<option value="__manage">Formulas…</option>';
  const ADD_OPTS = () => `<optgroup label="Added">${ADD_ITEMS()}</optgroup>`;
  // a menu of quantities: the list gives each name with its description; once chosen, the name alone, and below it
  // the description and the formula (qInfo)
  // a formula in a preview: its lines without the comments (the whole text in its window)
  const fmlLines = (f) => String(f || '').split('\n').map((l) => l.replace(/#.*$/, '').trim()).filter(Boolean);
  const fmlPrev = (f) => fmlLines(f).map((l) => `<span class="fl-line">${esc(l)}</span>`).join('');
  const qInfo = (k) => (Q[k] ? `<span class="q-desc">${esc(Q[k].name)}</span>${Q[k].formula ? `<code class="q-fml">${fmlPrev(Q[k].formula)}</code>` : ''}` : '');
  function qSelect(path, cur, extra = '', withNew = true) {
    const gs = GROUPS(); if (withNew && !gs.includes('Added')) gs.push('Added');
    return `<span class="qpick"><select class="qsel" data-s="${path}" ${extra}>${gs.map((g) => `<optgroup label="${g}">${g === 'Added' && withNew ? ADD_ITEMS() : ''}${keysOf(g).map((k) => `<option value="${k}"${k === cur ? ' selected' : ''}>${esc(qTxt(k))}  ${esc(Q[k].name)}</option>`).join('')}${grayOpts(g)}</optgroup>`).join('')}</select><span class="qshow" aria-hidden="true">${Q[cur] ? qHtml(cur) : ''}</span></span>`;
  }
  const field = (label, unit, inner, hint) => `<div class="field"><label>${label}${unit ? `<span class="unit">${unit}</span>` : ''}</label>${inner}${hint ? `<div class="hint">${hint}</div>` : ''}</div>`;
  const get = (path) => path.split('.').reduce((o, k) => (o ? o[k] : undefined), st);
  const set = (path, v) => { const ks = path.split('.'), last = ks.pop(); ks.reduce((o, k) => o[k], st)[last] = v; save(); };
  // a number with a default: the default in gray, a typed value in ink (as the fields of Prepare)
  function num(path, def, attrs = '') {
    const v = get(path), set_ = v !== null && v !== undefined && String(v) !== String(def), ink = set_ && !!(st.typed || {})[path];   // a value from a zoom or a drag stays gray
    return `<input type="text" inputmode="decimal" data-s="${path}" data-def="${esc(def)}" value="${esc(set_ ? v : def)}" class="${ink ? '' : 'auto'}" ${attrs}>`;
  }
  // a costly number (bins, orbits drawn): applied on Enter or on leaving the field, never while typing, and capped
  const numE = (path, def, max) => num(path, def, `inputmode="numeric" data-enter="${max}" title="Up to ${max}"`);
  const lim = (v, def, max) => Math.max(1, Math.min(max, Math.round(+v || def)));
  const check = (path, text, dis) => `<label${dis ? ' class="off"' : ''}><input type="checkbox" data-s="${path}"${get(path) && !dis ? ' checked' : ''}${dis ? ' disabled' : ''}>${text}</label>`;
  // off: the choices grayed, that the run cannot give; cur: the choice shown, when another one stands for a grayed one
  const sel = (path, items, off = [], cur = get(path)) => `<select data-s="${path}">${items.map(([v, t]) => `<option value="${v}"${v === cur ? ' selected' : ''}${off.includes(v) ? ' disabled' : ''}>${t}</option>`).join('')}</select>`;
  const FRAMES = [['star', 'Central body'], ['bary', 'Barycenter']], UNITS = [['mas', 'mas'], ['au', 'au']];
  // the barycenter needs the masses apart, the milliarcseconds a distance
  const frameSel = (path) => sel(path, FRAMES, TOTAL_ONLY ? ['bary'] : [], TOTAL_ONLY ? 'star' : get(path));
  const unitSel = (path) => sel(path, UNITS, HAS_DIST ? [] : ['mas'], unitLen(get(path)));
  // the orbits drawn on the sky: any of them, chosen one by one (at least one)
  function skyOrbits() {
    const v = st.skyOrbit, all_ = Array.from({ length: NB }, (_, j) => j + 1);
    const l = Array.isArray(v) ? v.filter((j) => j >= 1 && j <= NB) : v === 'all' || v == null ? all_ : [Math.min(+v || 1, NB)];
    return l.length ? l.sort((a, b) => a - b) : all_;
  }
  const skyPills = () => `<div class="pills">${Array.from({ length: NB }, (_, j) => j + 1).map((j) => `<button type="button" class="pill${skyOrbits().includes(j) ? ' on' : ''}" data-skyo="${j}" aria-pressed="${skyOrbits().includes(j)}">${swatch(bodyShape(j), bodyColor(j))}${j}</button>`).join('')}</div>`;
  function orbitPills(path, withAll) {
    const cur = get(path), items = Array.from({ length: NB }, (_, j) => [j + 1, `${swatch(bodyShape(j + 1), bodyColor(j + 1))}${j + 1}`]);
    if (withAll && NB > 1) items.push(['all', 'All']);
    return `<div class="pills">${items.map(([v, t]) => `<button type="button" class="pill${String(cur) === String(v) ? ' on' : ''}" data-pill="${path}" data-v="${v}">${t}</button>`).join('')}</div>`;
  }
  // The default number of bins (Freedman–Diaconis): width 2 IQR / n^(1/3), from the orbits shown (each family with its
  // weights, the effective number for n) and only those in the visible range, so that a zoom refines the bins. The
  // families share the bins: the coarsest, so that the smallest family is not noise.
  function fdBins(arr, w, x0, x1) {
    const lo = Math.min(x0, x1), hi = Math.max(x0, x1), ww = new Float64Array(N);
    for (let k = 0; k < N; k++) { const v = arr[k]; ww[k] = v >= lo && v <= hi ? (w ? w[k] : 1) : 0; }
    const c = counts(ww); if (!(c.eff >= 2)) return null;
    const t = stats(arr, ww, 50), h = 2 * (t.hi - t.lo) / Math.cbrt(c.eff);
    return h > 0 ? (hi - lo) / h : null;
  }
  const autoBins = (P, quantities, min, max, def) => {
    const per = P.list.map((s) => { const v = quantities.map(([arr, x0, x1]) => fdBins(arr, s.w, x0, x1)).filter((x) => x); return v.length ? v.reduce((a, b) => a + b) / v.length : null; }).filter((x) => x);
    return per.length ? Math.max(min, Math.min(max, Math.round(Math.min(...per)))) : def;
  };
  function histAuto() { const P = sets(), o = st.hist, key = Q[o.q] ? o.q : qDef('e1'), [d0, d1] = qrange(Q[key].arr, null); return autoBins(P, [[Q[key].arr, o.x0 ?? d0, o.x1 ?? d1]], 20, 100, 40); }
  function h2Auto() { const P = sets(), o = st.h2, [kx, ky] = h2Keys(), [sx0, sx1] = qrange(Q[kx].arr, null), [sy0, sy1] = qrange(Q[ky].arr, null); return autoBins(P, [[Q[kx].arr, o.x0 ?? sx0, o.x1 ?? sx1], [Q[ky].arr, o.y0 ?? sy0, o.y1 ?? sy1]], 15, 80, 50); }
  function cornerRanges(P, o, vars) {                                  // from all the orbits, or from those kept, 5% margin; a zoom wins
    const wR = o.ranges === 'kept' && !P.compare ? P.list[0].w : null, zm = o.zoom || {};
    return vars.map((k) => (zm[k] ? zm[k].slice() : (() => { const [a, b] = qrange(Q[k].arr, wR); return pad(a, b, .05); })()));
  }
  function cornerAuto(vars) { const P = sets(), rng = cornerRanges(P, st.corner, vars); return autoBins(P, vars.map((k, i) => [Q[k].arr, rng[i][0], rng[i][1]]), 15, 60, 40); }
  const noneLeft = '<div class="empty-plot">No orbit is left in this selection. Loosen a condition or turn one off.</div>';
  const allEmpty = (P) => P.list.every((s) => empty(s.w));
  const tabMode = (def) => st.mode[st.tab] || def;
  const unitLen = (u) => (HAS_DIST ? u : 'au');
  const orbitSel = () => Math.min(Math.max(1, +st.orbit || 1), NB);

  // ---- Summary ----
  function spark(key, P) {
    const a = Q[key].arr, [x0, x1] = qrange(a, null), nb = 30, W = 112, H = 28;
    const h = (w) => { const c = new Float64Array(nb); for (let k = 0; k < N; k++) { const wk = w ? w[k] : 1; if (!(wk > 0)) continue; const i = Math.floor((a[k] - x0) / (x1 - x0 || 1) * nb); if (i >= 0 && i < nb) c[i] += wk; } return c; };
    const norm = (c) => { const m = Math.max(...c) || 1; return Array.from(c, (v) => v / m); };
    const X = (i) => i / nb * W, Y = (v) => H - 1 - v * (H - 3);
    const step = (c) => { let d = `M0 ${H - 1}`; c.forEach((v, i) => { d += `L${r1(X(i))} ${r1(Y(v))}L${r1(X(i + 1))} ${r1(Y(v))}`; }); return d + `L${W} ${H - 1}`; };
    let g = '';
    if (P.ghost) g += `<path d="${step(norm(h(null)))}" fill="none" stroke="var(--ink)" stroke-width="1"/>`;
    for (const s of P.list) { const c = norm(h(s.w)); g += P.compare || P.ghost ? `<path d="${step(c)}Z" fill="${s.color}" fill-opacity=".18"/><path d="${step(c)}" fill="none" stroke="${s.color}" stroke-width="1.4"/>` : `<path d="${step(c)}Z" fill="${s.color}" opacity=".85"/>`; }
    return `<svg class="spark" viewBox="0 0 ${W} ${H}" aria-hidden="true">${g}</svg>`;
  }
  const pmOnly = (s, d) => `<span class="pm"><span>+${fx(s.hi - s.med, d)}</span><span>−${fx(s.med - s.lo, d)}</span></span>`;
  // an eye on each line of the summary: a line hidden stays on screen, dimmed, but leaves the CSV and the LaTeX
  const EYE = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M1.5 8 C3.5 4.5 6 3.5 8 3.5 C10 3.5 12.5 4.5 14.5 8 C12.5 11.5 10 12.5 8 12.5 C6 12.5 3.5 11.5 1.5 8 Z"/><circle cx="8" cy="8" r="2"/></svg>', EYE_OFF = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M1.5 8 C3.5 4.5 6 3.5 8 3.5 C10 3.5 12.5 4.5 14.5 8 C12.5 11.5 10 12.5 8 12.5 C6 12.5 3.5 11.5 1.5 8 Z"/><circle cx="8" cy="8" r="2"/><path d="M2.5 2.5 L13.5 13.5"/></svg>';
  const hiddenRow = (k) => (st.summary.hidden || []).includes(k);
  // Summary always offers Added, where the formulas are managed, even when there is none yet
  const sumGroups = () => { const g = GROUPS(); return g.includes('Added') ? g : g.concat('Added'); };
  const sumGroup = () => (sumGroups().includes(st.summary.group) ? st.summary.group : 'Orbit 1');
  function drawSummary() {
    const P = sets(), L = level(st.summary.level), g = sumGroup();
    const keys = sumKeys(g), cmp = P.compare;
    if (!keys.length) { $('plots').innerHTML = '<div class="plot-box"><p class="plot-note">No formula added.</p></div>'; return; }
    const MD = new Map(keys.map((k) => [k, P.list.map((s) => ({ s, t: stats(Q[k].arr, s.w, L) }))]));
    const head = `<tr><th>Parameter</th><th colspan="2">Median and ${L}%</th>${st.summary.best ? `<th><span class="ref-key">${refSw('best')}</span>Best fit</th>` : ''}${st.summary.lm ? `<th><span class="ref-key">${refSw('lm')}</span>Start</th>` : ''}<th>Distribution</th><th></th></tr>`;
    const rows = keys.map((k, row) => {
      const q = Q[k], a = q.arr, sAll = stats(a, null, L), d = dec(Math.min(sAll.hi - sAll.med, sAll.med - sAll.lo));
      // the median and its errors in two columns: the values aligned on their right, the errors on their left, the
      // same gap between them on every line
      const medF = (t) => (t.n ? fx(t.med, d) : '–'), errF = (t) => (t.n ? pmOnly(t, d) : '');
      // one line per family (one when alone)
      const fams = MD.get(k);
      const sw = (s) => (row || !cmp ? '' : `<span class="lab">${famTag(s)}</span>`);   // the names of the families on the first row only
      const valCell = ({ s, t }) => `<span class="fl">${sw(s)}${medF(t)}</span>`;
      const errCell = ({ t }) => `<span class="fl">${errF(t)}</span>`;
      const nm = q.formula ? `${esc(q.name)}<span class="formula-cell">${fmlPrev(q.formula)}</span>` : esc(q.name);
      const off = hiddenRow(k);
      return `<tr class="row${off ? ' off' : ''}" data-q="${k}" title="Open its histogram"><td class="p">${qHtml(k)}${q.unit ? ` <span class="u">(${esc(q.unit)})</span>` : ''}<span class="nm">${nm}</span></td>
        <td class="v">${fams.map(valCell).join('')}</td>
        <td class="e">${fams.map(errCell).join('')}</td>${st.summary.best ? `<td class="c">${fx(q.at('best'), d)}</td>` : ''}${st.summary.lm ? `<td class="c">${fx(q.at('lm'), d)}</td>` : ''}<td class="c">${spark(k, P)}</td><td class="eye-c"><button type="button" class="eye" data-eye="${k}" title="${off ? 'Show this line, and put it back in the CSV and the LaTeX' : 'Hide this line from the CSV and the LaTeX'}" aria-label="${off ? 'Show' : 'Hide'} this line" aria-pressed="${off}">${off ? EYE_OFF : EYE}</button></td></tr>`;
    }).join('');
    $('plots').innerHTML = `<div class="plot-box"><div class="sum-wrap"><table class="sumtab">${head}${rows}</table></div>
      <p class="plot-note">Values rounded to two digits of their error${anySelection() ? ', weighted when a condition weighs the orbits' : ''}.${e1Split() ? ' The share of the unbound orbits is raised by the encounter rate of the run, far above the real one (<a href="docs/method.html#bound">bound or unbound</a>).' : ''}${S.info.foldAngles ? ' Without radial velocities, the orbit with 180° added to Ω and to ω fits equally well.' : ''} Ω in <span class="oracle">Oracle</span> is that of most catalogs plus 180° (<a href="docs/method.html#conventions">conventions</a>).</p></div>`;
    $('plots').querySelectorAll('[data-eye]').forEach((b) => b.addEventListener('click', (e) => { e.stopPropagation(); const k = b.dataset.eye, h = st.summary.hidden || [];
      st.summary.hidden = h.includes(k) ? h.filter((x) => x !== k) : h.concat(k); save(); drawSummary(); }));
    $('plots').querySelectorAll('tr.row').forEach((tr) => tr.addEventListener('click', (e) => { st.hist.q = tr.dataset.q; st.hist.x0 = st.hist.x1 = st.hist.bins = null; go('hist'); }));
  }
  const sumKeys = keysOf;
  function ctlSummary() {
    const fml = sumGroup() === 'Added', grp = sel('summary.group', sumGroups().map((g) => [g, g]));
    return `<legend>Settings</legend>${field('Quantities of', '', fml ? `<span class="sel-btn">${grp}<button type="button" class="btn" id="fml-open">Formulas…</button></span>` : grp)}
      ${field('Credible level', '%', num('summary.level', 68))}
      <div class="ctl-sub">Columns</div><div class="checks">${check('summary.best', 'Best fit')}${check('summary.lm', 'Starting solution')}</div>
      <div class="row-btns"><button type="button" class="btn" id="copy-tex">Copy as LaTeX</button><button type="button" class="btn" id="dl-csv">Download CSV</button></div>
      <p class="msg ok small" id="copied" hidden>${ICON('valide')}<span>Copied, one line per parameter${sets().compare ? ', one column per family' : ''}.</span></p>`;
  }
  const SUPS = '⁰¹²³⁴⁵⁶⁷⁸⁹⁻';
  const texUnit = (u) => u.replace(/°/g, '$^\\circ$').replace(/μm/g, '$\\mu$m').replace(/[⁰¹²³⁴-⁹⁻]+/g, (x) => `$^{${[...x].map((c) => '0123456789-'[SUPS.indexOf(c)]).join('')}}$`)
    .replace(/Msun/g, 'M$_\\odot$').replace(/Mjup/g, 'M$_\\mathrm{Jup}$').replace(/%/g, '\\%');
  function texLines() {
    const L = level(st.summary.level), P = sets();
    const sym = (k) => Q[k].parts.map(([t, f]) => (f === 's' ? `_{\\mathrm{${t}}}` : t.replace('Ω', '\\Omega').replace('ω', '\\omega').replace('ϖ', '\\varpi').replace('μ', '\\mu').replace('χ²', '\\chi^2').replace('σ', '\\sigma').replace('Δ', '\\Delta ').replace('α', '\\alpha').replace('δ', '\\delta').replace('ν', '\\nu').replace(' sin ', '\\sin '))).join('');
    return sumKeys(sumGroup()).filter((k) => !hiddenRow(k)).map((k) => {
      const cells = P.list.map((s) => { const t = stats(Q[k].arr, s.w, L), d = dec(Math.min(t.hi - t.med, t.med - t.lo)); return `$${t.med.toFixed(d)}^{+${(t.hi - t.med).toFixed(d)}}_{-${(t.med - t.lo).toFixed(d)}}$`; });
      return `$${sym(k)}$${Q[k].unit ? ` (${texUnit(Q[k].unit)})` : ''} & ${cells.join(' & ')} \\\\`;
    }).join('\n');
  }

  // ---- Sky (Space view): sky, side, 3D ----
  const SKY = { S: null, sig: '', cols: null, m: new Map() };
  // the orbits drawn of the main and the secondary family: n each, or with each set not normalized, n in all shared in
  // proportion to their sizes (their weights), one at least
  const famSize = (s) => { if (!s.w) return N; let t = 0; for (let k = 0; k < N; k++) t += s.w[k]; return t; };
  const drawShares = (P, n, norm) => {
    if (!P.second || norm) return [n, n];
    const a = famSize(P.list[0]), b = famSize(P.second), t = a + b || 1;
    return [Math.max(1, Math.round(n * a / t)), Math.max(1, Math.round(n * b / t))];
  };
  function drawSky() {
    const P = orbitSets(), o = st.sky, unit = unitLen(o.unit), n = lim(o.n, 150, 2000);
    if (allEmpty(P)) return noneLeft;
    const orbits = P.compare ? [orbitSel()] : skyOrbits();
    let plain = 0, coarse = 0;
    // around the barycenter: every body, the central one too, and its photocentre (reference only) when a companion shines
    const bary = o.origin === 'bary', beta = bary && DATA.gaia.length > 0 && hasBeta();
    const drawn = bary ? [0, ...orbits] : orbits, bodies = beta ? [...drawn, 'phot'] : drawn;
    const gref = o.ref === 'lm' ? 'lm' : 'best';                        // the reference the data are placed on
    // with Gaia, each orbit is moved as a whole (every body, in every view, with or without the data) to the astrometry of
    // the reference (gaiaShift): it is its barycenter that moves, so the bodies keep their places from one another. With
    // one companion, over one period around the middle of the transits, where the offset and proper motion are measured
    const gts = DATA.gaia.map((g) => g.t), ga = Math.min(...gts), gb = Math.max(...gts);
    const path0 = bary ? (k, j, nn, cap) => {
      const T = baryTimes(k, nn, cap, typeof j === 'number' ? j : 0); if (!T) return []; if (T.coarse) coarse++;
      if (!DATA.gaia.length) return T.ts.map((t) => baryPos(k, j, t));
      const dt = NB === 1 && val(k, 'e1') < 1 ? (ga + gb) / 2 - (T.ts[0] + T.ts[T.ts.length - 1]) / 2 : 0, f = sc(k);
      return T.ts.map((t) => { const r = baryPos(k, j, t + dt), d = gaiaShift(k, gref, t + dt, unit); return [r[0] + d[0] / f, r[1] + d[1] / f, r[2]]; });
    }
      : (k, j, nn, cap) => { if (o.jacobi) return ellipse(k, j, nn); const p = skyPath(k, j, nn, cap); if (p) return p; plain++; return ellipse(k, j, nn); };
    const view = o.view, sc = (k) => (unit === 'mas' ? plx(k) : 1);
    // the curves in space do not depend on the view: kept from one drawing to the next (turning, moving, zooming)
    const sig = JSON.stringify([o.origin, o.ref, o.jacobi, unit, st.branch]);
    if (SKY.S !== S || SKY.sig !== sig || SKY.m.size > 12000) { SKY.S = S; SKY.sig = sig; SKY.cols = S.cols; SKY.m = new Map(); }
    if (SKY.cols !== S.cols) { SKY.cols = S.cols; SKY.m = new Map(); }
    const path = (k, j, nn, cap) => {
      const id = `${k}|${j}|${nn}`; let c = SKY.m.get(id);
      if (!c) { const c0 = coarse, p0 = plain, pts_ = path0(k, j, nn, cap); c = { pts: pts_, coarse: coarse - c0, plain: plain - p0 }; coarse = c0; plain = p0; SKY.m.set(id, c); }
      coarse += c.coarse; plain += c.plain; return c.pts;
    };
    const az = (o.az ?? 35) * D2R, el = (o.el ?? 22) * D2R;
    const vk = `sky-${view}-${unit}-${orbits.join('.')}`, ck = `cube-${vk}`;   // a zoom per set of bodies shown (another body has its own scale), the same for both frames
    // in 3D: a point in the axes of the screen (right, up, toward the reader) for a direction of view
    const ca = Math.cos(az), sa = Math.sin(az), ce = Math.cos(el), se = Math.sin(el);
    const turned = (p, f) => { const x = -p[1] * f, y = p[0] * f, z = p[2] * f, x1 = x * ca + z * sa, z1 = -x * sa + z * ca; return [x1, y * ce - z1 * se, y * se + z1 * ce]; };
    const back = ([x1, y1, d]) => { const y = y1 * Math.cos(el) + d * Math.sin(el), z1 = -y1 * Math.sin(el) + d * Math.cos(el); return [y, -(x1 * Math.cos(az) - z1 * Math.sin(az)), x1 * Math.sin(az) + z1 * Math.cos(az)]; };   // and back
    const proj = view === 'sky' ? (p, k) => [p[1] * sc(k), p[0] * sc(k)] : view === 'side' ? (p, k) => [p[1] * sc(k), p[2] * sc(k)]
      : (p, k) => turned(p, sc(k));
    // the cube of a 3D zoom, along north, east and the observer: its center c (in the unit of the plot) and half side h;
    // the view turns around its center, and nothing is cut, so that one can move along the curves
    const cube = view === '3d' ? st.views[ck] : null;
    const curve = (raw, k) => { const f = sc(k); return [raw.map(view === '3d' ? (p) => turned(p, f) : (p) => proj(p, k))]; };
    const layers = [], pts = [];
    const [nMain, nSec] = drawShares(P, n, o.norm);
    if (P.second) for (const j of bodies) for (const k of pick(P.second.w, nSec)) { const e = curve(path(k, j, 160, 4000), k); layers.push({ e, c: FAM2, op: Math.max(.08, Math.min(.3, 24 / n)), w: .9 }); for (const g of e) for (const p of g) pts.push(p); }
    const mix = lightMix(), lc = lightColor(mix);
    // the barycenter known from the masses only: the inner bodies of the drawn orbits, spread with it, are lighter still
    const vague = bary && NB > 1 && !DATA.gaia.length && !has('V0');
    // light lines, the lighter the more there are, so that where they pile up shows the distribution
    const op = Math.max(.05, Math.min(.25, 20 / n)) * (P.compare ? 1.4 : 1);
    for (const s of P.list) for (const j of bodies) for (const k of pick(s.w, P.compare ? Math.round(n / P.list.length) : nMain)) { const e = curve(path(k, j, 160, 4000), k); layers.push({ e, c: P.compare ? s.color : j === 'phot' ? lc : bodyColor(j), op: vague && j < NB ? op * .4 : op, w: .9 }); for (const g of e) for (const p of g) pts.push(p); }
    const refs = [];
    for (const kind of ['lm', 'best']) if (o[kind]) for (const j of bodies) { const e = curve(path(kind, j, 400, 20000), kind); refs.push({ kind, e, c: j === 'phot' ? lc : bodyColor(j) }); for (const g of e) for (const p of g) pts.push(p); }
    // the data, on the sky only. Relative positions: as measured, or around the barycenter placed on the central body of
    // the reference at their date. Gaia transits (around the barycenter): one direction each, so each sits where the
    // reference puts the photocentre at its date, moved by its residual along the scan (sin psi, cos psi) in (RA, Dec),
    // its error bar along that direction. Both move with the reference.
    const dataOn = o.data && view === 'sky', fl = unit === 'mas' ? 1 : 1 / (S.info.plxMas || 1);
    const relPts = dataOn ? orbits.flatMap((j) => DATA.rel.filter((r) => r.j === j).map((d) => {
      const c = bary ? starBody(gref, d.t) : [0, 0], x = d.ra * fl + c[1] * sc(gref), y = d.dec * fl + c[0] * sc(gref);
      pts.push([x - d.sra * fl, y - d.sdec * fl], [x + d.sra * fl, y + d.sdec * fl]);
      return { j, d, x, y };
    })) : [];
    const gaiaPts = dataOn && bary ? DATA.gaia.map((g) => {
      const c = star(gref, g.t), q = gaiaParts(gref, g), res = g.w - q.five - q.orbit, f = unit === 'mas' ? 1 : 1 / plx(gref);
      const sn = Math.sin(g.psi * D2R), cs = Math.cos(g.psi * D2R), x = c[1] * sc(gref) + res * f * sn, y = c[0] * sc(gref) + res * f * cs;
      const A = [x - g.s * f * sn, y - g.s * f * cs], B = [x + g.s * f * sn, y + g.s * f * cs];
      pts.push(A, B);
      return { g, res, x, y, A, B };
    }) : [];
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const [x, y] of pts.concat([[0, 0]])) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); }
    const z = st.views[vk];
    // in 3D the whole view is a sphere around all the curves, the same from every side, so that the scale does not
    // change as it turns
    if (view === '3d') {
      const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity], all3 = pts.concat([[0, 0, 0]]).map(back);
      for (const p of all3) for (let c = 0; c < 3; c++) { if (p[c] < lo[c]) lo[c] = p[c]; if (p[c] > hi[c]) hi[c] = p[c]; }
      const m3 = lo.map((v, c) => (v + hi[c]) / 2); let r2 = 0;
      for (const p of all3) r2 = Math.max(r2, (p[0] - m3[0]) ** 2 + (p[1] - m3[1]) ** 2 + (p[2] - m3[2]) ** 2);
      const r = Math.sqrt(r2), mm = turned(m3, 1); x0 = mm[0] - r; x1 = mm[0] + r; y0 = mm[1] - r; y1 = mm[1] + r;
    }
    [x0, x1] = pad(x0, x1, .04); [y0, y1] = pad(y0, y1, .04);
    const C0 = cube ? turned(cube.c, 1) : [0, 0, 0];                       // with a cube, the view is kept around its center, which stays in place as it turns
    if (z) [x0, x1, y0, y1] = [z[0] + C0[0], z[1] + C0[0], z[2] + C0[1], z[3] + C0[1]];
    const W = 760, H = view === 'side' ? 440 : 600, U = unit;
    const dl = '<tspan font-family="var(--serif)" font-style="italic" font-size="13">δ</tspan>';
    const fr = frame({ W, H, x0, x1, y0, y1, equal: true, xrev: view !== '3d', xlab: view === '3d' ? '' : `${dl}RA (${U})`, ylab: view === 'sky' ? `${dl}Dec (${U})` : view === 'side' ? `Depth toward the observer (${U})` : '', noY: view === '3d', noX: view === '3d', m: view === '3d' ? { l: 14, b: 14 } : undefined });
    if (view === '3d') fr.grid = '';
    const { X, Y } = fr;
    let b = '';
    // the pieces of a curve that can be seen: a segment with both ends beyond the same side of the window is left out
    const polyIn = (g) => {
      if (!z) return poly(g, X, Y);
      const out = (p) => (p[0] < fr.x0 ? 1 : p[0] > fr.x1 ? 2 : 0) | (p[1] < fr.y0 ? 4 : p[1] > fr.y1 ? 8 : 0);
      let d = '', pen = false, a = g.length ? out(g[0]) : 0;
      for (let i = 1; i < g.length; i++) {
        const c = out(g[i]);
        if (a & c) pen = false;
        else { if (!pen) d += `M${r1(X(g[i - 1][0]))} ${r1(Y(g[i - 1][1]))}`; d += `L${r1(X(g[i][0]))} ${r1(Y(g[i][1]))}`; pen = true; }
        a = c;
      }
      return d;
    };
    for (const L of layers) b += `<path d="${L.e.map(polyIn).join('')}" fill="none" stroke="${L.c}" stroke-opacity="${L.op}" stroke-width="${L.w}"/>`;
    b += refLines(refs.map((r) => [r.kind, r.e.map(polyIn).join(''), r.c]));
    if (view === '3d' && fr.x0 <= 0 && fr.x1 >= 0 && fr.y0 <= 0 && fr.y1 >= 0) {   // the axes: north, east, toward the observer, when their origin is in the window
      const L = (fr.x1 - fr.x0) * .12 / sc('best');
      // arrows, each name past its tip in the direction of its arrow (never on the line), kept inside the frame
      const ox = X(0), oy = Y(0), bx0 = fr.m.l + 4, bx1 = fr.m.l + fr.pw - 4, by0 = fr.m.t + 12, by1 = fr.m.t + fr.ph - 4;
      for (const [nm, p] of [['N', [L, 0, 0]], ['E', [0, L, 0]], ['Observer', [0, 0, L]]]) {
        const [px, py] = proj(p, 'best'), tx = X(px), ty = Y(py), dx = tx - ox, dy = ty - oy, d = Math.hypot(dx, dy);
        if (d < 2) { b += `<circle cx="${r1(ox)}" cy="${r1(oy)}" r="3" fill="none" stroke="var(--ink-soft)" stroke-width="1.2"/><text x="${r1(ox) + 6}" y="${r1(oy) - 6}" class="ax">${nm}</text>`; continue; }   // seen end-on
        const ux = dx / d, uy = dy / d, h = Math.min(8, d * .4), w = h * .45;
        const bx = tx - ux * h, by = ty - uy * h;
        b += `<path d="M${r1(ox)} ${r1(oy)}L${r1(bx)} ${r1(by)}" stroke="var(--ink-soft)" stroke-width="1.2"/>`
          + `<path d="M${r1(tx)} ${r1(ty)}L${r1(bx - uy * w)} ${r1(by + ux * w)}L${r1(bx + uy * w)} ${r1(by - ux * w)}Z" fill="var(--ink-soft)"/>`;
        const lx = Math.max(bx0, Math.min(bx1, tx + ux * 8)), ly = Math.max(by0, Math.min(by1, ty + uy * 8 + 4));
        b += `<text x="${r1(lx)}" y="${r1(ly)}" class="ax" text-anchor="${ux > .35 ? 'start' : ux < -.35 ? 'end' : 'middle'}">${nm}</text>`;
      }
    }
    for (const { j, d, x, y } of relPts) {
      b += errBars(x, y, d.sra * fl, d.sdec * fl, X, Y) + marker(P.compare ? 'circle' : bodyShape(j), P.compare ? 'var(--ink-soft)' : bodyColor(j), r1(X(x)), r1(Y(y)));
      if (o.dates) b += `<text x="${r1(X(x)) + 7}" y="${r1(Y(y)) - 6}" font-size="10">${mjdDate(d.t).slice(0, 4)}</text>`;
      b += hit(X(x), Y(y), `${mjdDate(d.t)} (MJD ${fx(d.t, 2)})|` + (bary ? `measured from the central body: δRA ${fx(d.ra * fl, 2)}, δDec ${fx(d.dec * fl, 2)} ${U}` : `δRA ${fx(x, 2)}, δDec ${fx(y, 2)} ${U}`));
    }
    for (const p of gaiaPts) b += segBar(X(p.A[0]), Y(p.A[1]), X(p.B[0]), Y(p.B[1]))
      + gaiaMark(r1(X(p.x)), r1(Y(p.y)), mix, lc)
      + hit(X(p.x), Y(p.y), `Gaia transit of ${mjdDate(p.g.t)} (MJD ${fx(p.g.t, 2)})|scan angle ${fx(p.g.psi, 1)}°, residual ${fx(p.res, 3)} ± ${fx(p.g.s, 3)} mas (${fx(Math.abs(p.res / p.g.s), 1)}σ)`);
    b += bary ? `<path d="M${r1(X(0)) - 6} ${r1(Y(0))}H${r1(X(0)) + 6}M${r1(X(0))} ${r1(Y(0)) - 6}V${r1(Y(0)) + 6}" stroke="var(--ink)" stroke-width="1.3"/>`
      : `<path d="${starPath(r1(X(0)), r1(Y(0)))}" fill="var(--star)" stroke="var(--bg)" stroke-width="1"/>`;
    const compass = view === '3d' ? '' : `<text x="${fr.m.l + fr.pw - 4}" y="${fr.m.t + fr.ph - 6}" text-anchor="end" class="ax">${view === 'sky' ? 'N ↑' : 'Observer ↑'}  E ←</text>`;
    const setView = (v) => { st.views[vk] = [v[0] - C0[0], v[1] - C0[0], v[2] - C0[1], v[3] - C0[1]]; save(); drawPlot(); };
    const flat = (xr, yr) => setView([xr[0], xr[1], ...(yr || [fr.y0, fr.y1])]);
    // a rectangle in 3D: the cube along the axes whose picture fills it, its depth where most of what lies under the
    // rectangle is (an orbit may pass there twice, in front and behind: the fuller one). Drawn while the mouse moves.
    const spanX = Math.abs(Math.cos(az)) + Math.abs(Math.sin(az)), spanY = Math.abs(Math.cos(el)) + Math.abs(Math.sin(el)) * spanX;   // of a cube of side 1
    const cubeOf = (xr, yr) => ({ c: [(xr[0] + xr[1]) / 2, (yr[0] + yr[1]) / 2], h: Math.max((xr[1] - xr[0]) / spanX, (yr[1] - yr[0]) / spanY) / 2 });
    const cubeEdges = (xr, yr) => {
      const { c, h } = cubeOf(xr, yr), v = Array.from({ length: 8 }, (_, i) => { const q = turned([1, 2, 4].map((m) => (i & m ? h : -h)), 1); return [c[0] + q[0], c[1] + q[1], q[2]]; });
      const far = v.reduce((b, p, i) => (p[2] < v[b][2] - 1e-9 * h ? i : b), 0);   // the corner behind: its three edges are hidden by the cube itself
      // its outline (the convex hull of the corners), which takes the fill of the 2D rectangle, then its edges
      const sorted = [...v].sort((p, q) => p[0] - q[0] || p[1] - q[1]), half = (l) => { const o = []; for (const p of l) { while (o.length > 1 && (o[o.length - 1][0] - o[o.length - 2][0]) * (p[1] - o[o.length - 2][1]) <= (o[o.length - 1][1] - o[o.length - 2][1]) * (p[0] - o[o.length - 2][0])) o.pop(); o.push(p); } return o.slice(0, -1); };
      let d = poly([...half(sorted), ...half([...sorted].reverse())], X, Y) + 'Z'; for (const m of [1, 2, 4]) for (let i = 0; i < 8; i++) if (!(i & m) && i !== far && (i | m) !== far) d += poly([v[i], v[i | m]], X, Y);
      return d;
    };
    const toCube = (xr, yr) => {
      if (!yr) return;
      const { c, h } = cubeOf(xr, yr), ds = pts.filter(([x, y]) => x >= xr[0] && x <= xr[1] && y >= yr[0] && y <= yr[1]).map((p) => p[2]).sort((u, v) => u - v);
      let d = C0[2], most = 0;
      for (let i = 0, m = 0; i < ds.length; i++) { while (ds[i] - ds[m] > 2 * h) m++; if (i - m + 1 > most) { most = i - m + 1; d = (ds[m] + ds[i]) / 2; } }
      st.views[ck] = { c: back([...c, d]), h };
      st.views[vk] = [-h * spanX, h * spanX, -h * spanY, h * spanY]; save(); drawPlot();
    };
    REG['c-sky'] = { defaultMode: 'pan', regions: [{ box: fr.box, ix: fr.ix, iy: fr.iy,
      zoom: view === '3d' ? toCube : flat, pan: flat, preview: view === '3d' ? cubeEdges : null,
      reset: () => { delete st.views[vk]; delete st.views[ck]; save(); drawPlot(); } }] };
    if (view === '3d') REG['c-sky'].rotate = (dx, dy, done) => {
      o.az = ((o.az ?? 35) + dx * .5) % 360; o.el = Math.max(-90, Math.min(90, (o.el ?? 22) + dy * .5));
      if (done) { o.az = Math.round(o.az); o.el = Math.round(o.el); save(); renderCtl(); drawPlot(); } else drawPlot();
    };
    const title = view === 'sky' ? 'Orbits on the sky' : view === 'side' ? 'Orbits seen from the side (east to the left, the observer up)' : 'Orbits in space (drag to turn)';
    const CROSS = '<svg class="swatch" viewBox="-6 -6 12 12"><path d="M-5 0H5M0 -5V5" stroke="var(--ink)" stroke-width="1.3"/></svg>';
    // the bodies first, from the center of the system outward (the photocentre only when it is not the central body),
    // then the families and the references
    const items = [bary ? [CROSS, 'Barycenter'] : null, bary ? [bodySw(0), `Central body${famOf(P)}`] : [STAR_SW, 'Central body'],
      mix.length > 1 && (beta || gaiaPts.length) ? [photSw(lc), `Photocenter of the ${mixWho(mix)}${famOf(P)}`] : null,
      ...orbits.map((j) => [bodySw(j), `Orbit ${j}${famOf(P)}`]),
      P.second ? [lineSw(FAM2, '', 1.2), P.second.label] : null, ...refLegend(o, 'var(--ink)')];
    const R = refIn(gref), notes = [];
    if (bary) {
      if (relPts.length || gaiaPts.length) notes.push(`Data placed on the ${R}, so they move with it${gaiaPts.length ? ', each Gaia transit moved by its residual along its scan' : ''}.`);
      if (DATA.gaia.length) notes.push(`Each drawn orbit moved by its offsets and proper motion against those of the ${R}.`);
      if (!DATA.gaia.length && !has('V0')) notes.push(NB > 1 ? 'Nothing measures the barycenter itself, which follows from the masses and the priors.' : 'How the mass is shared between the two bodies comes from the priors.');
      if (coarse) notes.push(`${coarse} orbits have inner loops too short to draw over the longest period.`);
    } else if (NB > 1 && !o.jacobi && orbits.some((j) => j > 1)) notes.push(`Outer orbits, seen from the central body, carry the wobble of the inner ones${plain ? `, except ${plain} with an inner period too short to draw, shown as Jacobi ellipses` : ''}.`);
    return `<div class="plot-box">${plotHead(title, { zoomed: !!z, file: 'sky', point: view !== '3d', turn: view === '3d' })}${legend(items)}${svgChart('c-sky', W, H, fr, b, compass)}
      <p class="hint-line">${notes.join(' ')}</p></div>`;
  }
  function ctlSky() {
    const o = st.sky, P = orbitSets();
    return `<legend>Settings</legend>
      ${famFields()}
      ${field('View', '', sel('sky.view', [['sky', 'On the sky'], ['side', 'From the side'], ['3d', 'In 3D']]))}
      ${field('Frame', '', frameSel('sky.origin'))}
      ${o.origin === 'bary' ? field('Residuals of', '', sel('sky.ref', [['best', 'Best fit'], ['lm', 'Starting solution']])) : ''}
      ${field(P.compare ? 'Orbit' : 'Orbits', '', P.compare ? orbitPills('orbit', false) : skyPills())}
      ${field('Orbits drawn', '', numE('sky.n', 150, 2000))}
      ${field('Unit', '', unitSel('sky.unit'))}
      ${o.view === '3d' ? field('Azimuth', '°', num('sky.az', 35)) + field('Elevation', '°', num('sky.el', 22)) : ''}
      <div class="ctl-sub">Show</div><div class="checks">${check('sky.best', 'Best fit')}${check('sky.lm', 'Starting solution')}${check('sky.data', 'Data', o.view !== 'sky' || !(DATA.rel.length || (o.origin === 'bary' && DATA.gaia.length)))}${check('sky.dates', 'Years of the data', o.view !== 'sky' || !o.data || !DATA.rel.length)}${NB > 1 && o.origin !== 'bary' ? check('sky.jacobi', 'Jacobi ellipses') : ''}${check('sky.norm', 'Each set normalized', !P.second)}</div>`;
  }

  // ---- Time (Temporal view) ----
  const TIMEQ_ALL = [['dra', 'δRA'], ['ddec', 'δDec'], ['sep', 'Separation'], ['pa', 'Position angle'], ['rv', 'Radial velocity'], ['gaia', 'Gaia, along the scan']];
  const timeQ = () => TIMEQ_ALL.filter(([k]) => k !== 'gaia' || DATA.gaia.length);
  const POSQ = (w) => w === 'dra' || w === 'ddec' || w === 'sep' || w === 'pa';
  // Pages saved with the two former quantities of radial velocity (rvrel, rvstar) open on the same plot
  function normTime() {
    const o = st.time;
    if (o.what === 'rvrel') Object.assign(o, { what: 'rv', body: String(orbitSel()), origin: 'star' });
    else if (o.what === 'rvstar') Object.assign(o, { what: 'rv', body: '0', origin: 'bary' });
  }
  // the body plotted: 0 the central body, 'phot' the photocenter Gaia sees (offered when a companion shines, otherwise
  // it is the central body itself; positions only), k companion k
  const showPhot = () => DATA.gaia.length > 0 && lightMix().length > 1;
  function timeBody(what) {
    if (what === 'gaia') return 0;
    const b = String(st.time.body ?? '1');
    if (b === 'phot') return POSQ(what) && showPhot() ? 'phot' : 0;
    const v = Math.round(+b); return v >= (TOTAL_ONLY ? 1 : 0) && v <= NB ? v : 1;   // the central body moves only with the masses apart
  }
  // the frame: the central body (what relative data measure) or the barycenter; the central body and the photocenter
  // are seen around the barycenter only
  const timeFrame = (what) => { const j = timeBody(what); return j === 0 || j === 'phot' || st.time.origin === 'bary' ? 'bary' : 'star'; };
  // no folding on the central body, nor on an unbound orbit, which has no period
  const noFold = (what) => { const j = timeBody(what); return !(j > 0) || !(val('best', 'e' + j) < 1); };
  const bodyName = (j) => (j === 'phot' ? `photocenter of the ${mixWho(lightMix())}` : j ? `companion ${j}` : 'central body');
  // the transits on a position of this body: the photocenter (the central body when no companion shines), around the barycenter
  const gaiaOn = (what, j) => POSQ(what) && DATA.gaia.length > 0 && timeFrame(what) === 'bary' && (j === 'phot' || (j === 0 && !showPhot()));
  function timeModel(what, k, j, t, unit) {
    // a radial velocity is −dz/dt, z toward the observer (tests/model.py, as the Fortran): the star's is −(−Σ f vz)
    if (what === 'rv') {
      if (timeFrame(what) === 'star') return -rel(k, j, t)[3] / MPS;
      const s = starBody(k, t), vz = j === 0 ? s[3] : s[3] + rel(k, j, t)[3];
      return (has('V0') ? val(k, 'V0') : 0) - vz / MPS;
    }
    const r = timeFrame(what) === 'star' ? rel(k, j, t) : baryPos(k, j, t);
    const f = unit === 'mas' ? plx(k) : 1;
    let n = r[0] * f, e = r[1] * f;
    if (timeFrame(what) === 'bary' && DATA.gaia.length) { const d = gaiaShift(k, st.time.ref, t, unit); n += d[0]; e += d[1]; }   // every body: it is the barycenter that moves
    return what === 'dra' ? e : what === 'ddec' ? n : what === 'sep' ? Math.hypot(n, e) : ((Math.atan2(e, n) / D2R) + 360) % 360;
  }
  // a position (north n, east e) as the quantity plotted, with its error bar from the errors along north and east
  // (sn, se, of correlation rho) or along a single direction (dir = [north, east] of a Gaia scan, of length σ)
  function posQ(what, n, e, sn, se, dir, rho) {
    const sep = Math.hypot(n, e), y = what === 'dra' ? e : what === 'ddec' ? n : what === 'sep' ? sep : ((Math.atan2(e, n) / D2R) + 360) % 360;
    let s;
    if (dir) s = what === 'dra' ? Math.abs(dir[1]) : what === 'ddec' ? Math.abs(dir[0]) : what === 'sep' ? Math.abs(n * dir[0] + e * dir[1]) / sep : Math.abs(n * dir[1] - e * dir[0]) / (sep * sep) / D2R;
    else if (what === 'dra' || what === 'ddec') s = what === 'dra' ? se : sn;
    else { const p = Oracle.polar.of(n, e, sn, se, rho); s = what === 'sep' ? p.ssep : p.spa / D2R; }
    return { y, s };
  }
  function timeData(what, j, unit) {
    if (what === 'gaia') return DATA.gaia.map((g) => ({ t: g.t, y: g.w, s: g.s, g }));
    if (what === 'rv') {
      if (timeFrame(what) === 'star') return DATA.rvp.filter((d) => d.j === j).map((d) => ({ t: d.t, y: d.v, s: d.s }));
      return j === 0 && has('V0') ? DATA.rv.map((d) => ({ t: d.t, y: d.v, s: d.s, shape: 'star' })) : [];
    }
    const ref = st.time.ref, f = unit === 'mas' ? 1 : 1 / (S.info.plxMas || 1), sc = unit === 'mas' ? plx(ref) : 1;
    const bary = timeFrame(what) === 'bary';
    // Gaia: the photocenter (the central body when no companion shines), each transit where the reference puts it,
    // moved by its residual along the scan, its error bar along the scan projected on the quantity
    if (gaiaOn(what, j)) {
      const fg = unit === 'mas' ? 1 : 1 / plx(ref);
      return DATA.gaia.map((g) => {
        const c = star(ref, g.t), q = gaiaParts(ref, g), res = g.w - q.five - q.orbit, cs = Math.cos(g.psi * D2R), sn = Math.sin(g.psi * D2R);
        return { t: g.t, ...posQ(what, c[0] * sc + res * cs * fg, c[1] * sc + res * sn * fg, 0, 0, [g.s * cs * fg, g.s * sn * fg]), gaia: true };
      });
    }
    if (!(j > 0)) return [];
    // relative positions, as measured, or around the barycenter placed on the central body of the reference
    return DATA.rel.filter((d) => d.j === j).map((d) => {
      const c = bary ? starBody(ref, d.t) : [0, 0];
      return { t: d.t, ...posQ(what, d.dec * f + c[0] * sc, d.ra * f + c[1] * sc, d.sdec * f, d.sra * f, null, d.rho) };
    });
  }
  // the time span of a zoom, rounded to a thousandth of its width (to the day when it is wide): a span shorter than a
  // day, two Gaia transits apart, rounded to whole days, had no width and went back to the whole time
  function spanT([a, b]) {
    if (!(b > a)) return null;
    const q = 10 ** Math.min(0, Math.floor(Math.log10(b - a)) - 3), r = (v) => Math.round(v / q) * q, ra = r(a), rb = r(b);
    return rb > ra ? [+ra.toFixed(6), +rb.toFixed(6)] : null;
  }
  function timeDefault() {
    const j = timeBody(st.time.what), jo = j > 0 ? j : orbitSel();
    const d = timeData(st.time.what, j, unitLen(st.time.unit)).map((x) => x.t);
    if (!d.length) { const tp = val('best', 'tp' + jo), P = val('best', 'P' + jo) * YR; return [Math.round(tp - P * .1), Math.round(tp + P * 1.1)]; }
    const [a, b] = pad(Math.min(...d), Math.max(...d), .15); return [Math.round(a), Math.round(b)];
  }
  function drawTime() {
    normTime();
    const P = orbitSets(), o = st.time, what = timeQ().some(([k]) => k === o.what) ? o.what : 'dra', j = timeBody(what), unit = unitLen(o.unit), n = lim(o.n, 100, 1000), ref = o.ref;
    if (allEmpty(P)) return noneLeft;
    if (what === 'gaia') return drawTimeGaia(P, o, n, ref);
    const frm = timeFrame(what), data = timeData(what, j, unit);
    const U = what === 'rv' ? 'km/s' : what === 'pa' ? '°' : unit;
    const aroundV0 = what === 'rv' && frm === 'bary' && !has('V0');
    const [d0, d1] = timeDefault(), T0 = o.t0 ?? d0, T1 = o.t1 ?? d1;
    const fold = o.fold && !noFold(what), Pb = fold ? val(ref, 'P' + j) * YR : 0, tpb = fold ? val(ref, 'tp' + j) : 0;
    const xOf = (t) => (fold ? ((((t - tpb) / Pb) % 1) + 1) % 1 : t);
    // at least 40 points per shortest period, also once zoomed out, as long as it stays quick
    const pMin = Math.min(...Array.from({ length: NB }, (_, q) => val(ref, 'P' + (q + 1)) * YR).filter((v) => v > 0));
    const nt = Math.round(Math.min(Math.max(320, 40 * (T1 - T0) / pMin), Math.max(320, 300000 / n), 3000));
    const ts = fold ? Array.from({ length: 241 }, (_, i) => tpb + i / 240 * Pb) : Array.from({ length: nt }, (_, i) => T0 + (T1 - T0) * i / (nt - 1));
    const mix = lightMix(), lc = lightColor(mix), color = j === 'phot' ? lc : bodyColor(j);
    const mark = (d, x, y) => (d.gaia ? gaiaMark(x, y, mix, lc) : marker(d.shape || bodyShape(j), j === 'phot' ? lc : bodyColor(j), x, y));
    const curves = [];
    const [nMain, nSec] = drawShares(P, n, o.norm);
    if (P.second) for (const k of pick(P.second.w, nSec)) curves.push({ k, c: FAM2, op: .22 });
    for (const s of P.list) for (const k of pick(s.w, P.compare ? Math.round(n / P.list.length) : nMain)) curves.push({ k, c: P.compare ? s.color : color, op: P.compare ? .25 : .16 });
    const wrapPA = (y, yr) => (what === 'pa' ? yr + ((((y - yr) % 360) + 540) % 360) - 180 : y);
    const refC = ts.map((t) => timeModel(what, ref, j, t, unit));
    const ys = [], lines = curves.map((c) => { const pts = ts.map((t, i) => { const y = wrapPA(timeModel(what, c.k, j, t, unit), refC[i]); ys.push(y); return [xOf(t), y]; }); return { pts, c }; });
    data.forEach((d) => { d.ref = timeModel(what, ref, j, d.t, unit); d.y = wrapPA(d.y, d.ref); ys.push(d.y - d.s, d.y + d.s); });
    refC.forEach((y) => ys.push(y));
    let [y0, y1] = pad(Oracle.min(ys), Oracle.max(ys), .06);
    const zk = `time-${what}-${unit}-${j}-${frm}`; const z = st.views[zk]; if (z) [y0, y1] = z;
    const x0 = fold ? 0 : T0, x1 = fold ? 1 : T1, W = 760;
    const dl = '<tspan font-style="italic" font-family="var(--serif)" font-size="13">δ</tspan>';
    const ylab = { dra: `${dl}RA (${U})`, ddec: `${dl}Dec (${U})`, sep: `Separation (${U})`, pa: 'Position angle (°)', rv: frm === 'star' ? 'Radial velocity relative to the central body (km/s)' : 'Radial velocity (km/s)' }[what];
    const fr = frame({ W, H: 330, x0, x1, y0, y1, ylab, noX: true, yLabel: aroundV0 ? (v, l) => (Math.abs(v) < 1e-9 * (y1 - y0) ? 'V0' : v > 0 ? `+${l}` : l) : null });
    const cut = (pts) => { if (!fold) return [pts]; const out = [[]]; pts.forEach((p, i) => { if (i && p[0] < pts[i - 1][0]) out.push([]); out[out.length - 1].push(p); }); return out; };
    let b = '';
    for (const L of lines) for (const seg of cut(L.pts)) b += `<path d="${poly(seg, fr.X, fr.Y)}" fill="none" stroke="${L.c.c}" stroke-opacity="${L.c.op}" stroke-width="1"/>`;
    const rl0 = []; for (const kind of ['lm', 'best']) if (o[kind]) { const pts = ts.map((t, i) => [xOf(t), wrapPA(timeModel(what, kind, j, t, unit), refC[i])]); for (const seg of cut(pts)) rl0.push([kind, poly(seg, fr.X, fr.Y), color]); }
    b += refLines(rl0);
    if (o.data) for (const d of data) { const x = xOf(d.t); b += errBars(x, d.y, 0, d.s, fr.X, fr.Y) + mark(d, r1(fr.X(x)), r1(fr.Y(d.y))) + hit(fr.X(x), fr.Y(d.y), `${d.gaia ? 'Gaia transit of ' : ''}${mjdDate(d.t)} (MJD ${fx(d.t, 2)})|${fx(d.y, 3)} ± ${fx(d.s, 3)} ${U}`); }
    // residuals: data minus the reference solution, with the drawn orbits minus it, which shows how far they spread
    let rb = ''; const rs = [];
    const kept = last60(lines);
    const rl = kept.map((L) => L.pts.map(([x, y], i) => { const v = y - refC[i]; rs.push(v); return [x, v]; }));
    data.forEach((d) => rs.push(d.y - d.ref - d.s, d.y - d.ref + d.s));
    const ra = Oracle.max(rs.map(Math.abs), 1e-9) * 1.1;
    const fr2 = frame({ W, H: 150, x0, x1, y0: -ra, y1: ra, ylab: `Residual (${U})`, xlab: fold ? `Phase, from the periastron of the ${refIn(ref)}` : 'MJD', yt: 3 });
    rl.forEach((pts, i) => { for (const seg of cut(pts)) rb += `<path d="${poly(seg, fr2.X, fr2.Y)}" fill="none" stroke="${kept[i].c.c}" stroke-opacity="${kept[i].c.op}" stroke-width="1"/>`; });
    rb += `<line x1="${fr2.m.l}" x2="${fr2.m.l + fr2.pw}" y1="${r1(fr2.Y(0))}" y2="${r1(fr2.Y(0))}" stroke="${color}" stroke-width="1.4" ${REF[ref].dash ? `stroke-dasharray="${REF[ref].dash}"` : ''}/>`;
    if (o.data) for (const d of data) { const x = xOf(d.t), v = d.y - d.ref; rb += errBars(x, v, 0, d.s, fr2.X, fr2.Y) + mark(d, r1(fr2.X(x)), r1(fr2.Y(v))) + hit(fr2.X(x), fr2.Y(v), `${mjdDate(d.t)}|residual ${fx(v, 3)} ${U} (${fx(Math.abs(v / d.s), 1)}σ)`); }
    const zoomT = (xr, yr) => { if (fold) return; const t = spanT(xr); if (!t) return; [o.t0, o.t1] = t; if (yr) st.views[zk] = yr; save(); renderCtl(); drawPlot(); };
    const reset = () => { o.t0 = o.t1 = null; delete st.views[zk]; save(); renderCtl(); drawPlot(); };
    REG['c-time'] = { defaultMode: 'pan', regions: [{ box: fr.box, ix: fr.ix, iy: fr.iy, zoom: zoomT, reset }] };
    REG['c-time-r'] = { defaultMode: 'pan', regions: [{ box: fr2.box, ix: fr2.ix, iy: fr2.iy, zoom: (xr) => zoomT(xr, null), reset, xOnly: true }] };
    const name = timeQ().find(([k]) => k === what)[1];
    const items = [j === 'phot' ? [photSw(lc), `Photocenter of the ${mixWho(mix)}${famOf(P)}`] : j > 0 ? [bodySw(j), `${what === 'rv' ? 'Companion' : 'Orbit'} ${j}${famOf(P)}`] : [bodySw(0), `Central body${famOf(P)}`],
      P.second ? [lineSw(FAM2, '', 1.2), P.second.label] : null, ...refLegend(o, color)];
    const title = `${name} of the ${bodyName(j)}${frm === 'star' ? ', relative to the central body' : ', around the barycenter'} ${fold ? 'folded on the period' : 'against time'}`;
    const placed = frm === 'bary' && what !== 'rv' && data.length ? ` Data placed on the ${refIn(ref)}, so they move with it${data[0].gaia ? ', each Gaia transit moved by its residual along its scan' : ''}.` : '';
    return `<div class="plot-box">${plotHead(title[0].toUpperCase() + title.slice(1), { nav: !fold, zoomed: o.t0 !== null || !!z, file: 'time-' + what })}${legend(items)}
      ${svgChart('c-time', W, 330, fr, b)}${svgChart('c-time-r', W, 150, fr2, rb)}
      <p class="hint-line">Residuals from the ${refIn(ref)}, with the drawn orbits minus it.${placed}${data.length ? '' : ' No data of this kind in the file.'}</p></div>`;
  }
  // Gaia along the scan, the raw view of the transits: the residual of each one along its own scan direction (the
  // transit minus the reference, five astrometric parameters and orbit), with each drawn orbit minus the reference at
  // each transit (its own five parameters included); the χ² with the jitter of the run (as the Fortran) and the
  // reference epoch of Gaia. The model has a value only at a transit, with its scan angle, so it is no curve.
  function drawTimeGaia(P, o, n, ref) {
    const mix = lightMix(), lc = lightColor(mix);
    const [d0, d1] = timeDefault(), T0 = o.t0 ?? d0, T1 = o.t1 ?? d1, W = 760, U = 'mas';
    const model = (k, g) => { const q = gaiaParts(k, g); return q.five + q.orbit; };
    const rows = DATA.gaia.map((g) => { const m = model(ref, g); return { g, m, res: g.w - m }; });
    const curves = [];
    const [nMain, nSec] = drawShares(P, Math.round(n / 2), o.norm);
    if (P.second) for (const k of pick(P.second.w, nSec)) curves.push({ k, c: FAM2, op: .3 });
    for (const s of P.list) for (const k of pick(s.w, P.compare ? Math.round(n / P.list.length / 2) : nMain)) curves.push({ k, c: lc, op: .25 });
    const ticks = curves.map((c) => ({ c, v: DATA.gaia.map((g, i) => model(c.k, g) - rows[i].m) }));
    const other = ['lm', 'best'].filter((k) => o[k] && k !== ref).map((kind) => ({ kind, v: DATA.gaia.map((g, i) => model(kind, g) - rows[i].m) }));
    const ys = rows.flatMap((r) => [r.res - r.g.s, r.res + r.g.s]);
    last60(ticks).concat(other).forEach((L) => { for (const v of L.v) ys.push(v); });
    const ra = Oracle.max(ys.map(Math.abs), 1e-9) * 1.1;
    let [y0, y1] = [-ra, ra];
    const zk = 'time-gaia'; const z = st.views[zk]; if (z) [y0, y1] = z;
    const fr = frame({ W, H: 330, x0: T0, x1: T1, y0, y1, ylab: `Residual along the scan (${U})`, xlab: 'MJD' });
    const tick = (t, v, h = 3) => `M${r1(fr.X(t)) - h} ${r1(fr.Y(v))}h${2 * h}`;
    let b = '';
    for (const L of last60(ticks)) b += `<path d="${DATA.gaia.map((g, i) => tick(g.t, L.v[i])).join('')}" stroke="${L.c.c}" stroke-opacity="${L.c.op}" stroke-width="1.5"/>`;
    b += `<line x1="${fr.m.l}" x2="${fr.m.l + fr.pw}" y1="${r1(fr.Y(0))}" y2="${r1(fr.Y(0))}" stroke="${lc}" stroke-width="1.4" ${REF[ref].dash ? `stroke-dasharray="${REF[ref].dash}"` : ''}/>`;
    for (const L of other) b += `<path d="${DATA.gaia.map((g, i) => tick(g.t, L.v[i], 5)).join('')}" stroke="${lc}" stroke-width="2.4"/>`;
    if (o.data) for (const r of rows) b += errBars(r.g.t, r.res, 0, r.g.s, fr.X, fr.Y) + gaiaMark(r1(fr.X(r.g.t)), r1(fr.Y(r.res)), mix, lc) + hit(fr.X(r.g.t), fr.Y(r.res), `Transit of ${mjdDate(r.g.t)} (MJD ${fx(r.g.t, 2)})|scan angle ${fx(r.g.psi, 1)}°, residual ${fx(r.res, 3)} ± ${fx(r.g.s, 3)} mas (${fx(Math.abs(r.res / r.g.s), 1)}σ)`);
    const zoomT = (xr, yr) => { const t = spanT(xr); if (!t) return; [o.t0, o.t1] = t; if (yr) st.views[zk] = yr; save(); renderCtl(); drawPlot(); };
    const reset = () => { o.t0 = o.t1 = null; delete st.views[zk]; save(); renderCtl(); drawPlot(); };
    REG['c-time'] = { defaultMode: 'pan', regions: [{ box: fr.box, ix: fr.ix, iy: fr.iy, zoom: zoomT, reset }] };
    delete REG['c-time-r'];
    const jit = has('JitGaia') ? val(ref, 'JitGaia') : 0;
    const chi = rows.reduce((a, r) => a + r.res ** 2 / (r.g.s ** 2 + jit ** 2), 0);
    const TICK = (c, w) => `<svg class="swatch" viewBox="0 0 16 12" style="width:16px"><path d="M3 6H13" stroke="${c}" stroke-width="${w}"/></svg>`;
    const items = [mix.length > 1 ? [hexSw(lc), `Photocenter of the ${mixWho(mix)}`] : [STAR_SW, 'Central body'], [TICK(lc, 1.5), `Drawn orbits${famOf(P)}`], P.second ? [TICK(FAM2, 1.5), P.second.label] : null,
      [lineSw(lc, REF[ref].dash, 1.4), REF[ref].name], ...other.map((L) => [TICK(lc, 2.4), REF[L.kind].name])];
    const R = refIn(ref);
    return `<div class="plot-box">${plotHead('Gaia, along the scan, against time', { nav: true, zoomed: o.t0 !== null || !!z, file: 'time-gaia' })}${legend(items)}
      ${svgChart('c-time', W, 330, fr, b)}
      <div class="an-read"><span>χ² of the transits <span class="v">${fx(chi, 1)}</span> for ${DATA.gaia.length} transits${jit ? `, with a jitter of ${fx(jit, 3)} mas` : ''}</span><span>reference epoch <span class="v">${fx(T0G, 1)}</span> MJD (${mjdDate(T0G)}), fitted to the best orbit</span></div>
      <p class="hint-line">Each transit minus the ${R}, along its own scan, a short tick for each orbit since a model has a value only at a transit. The curves are under δRA and δDec of the ${mix.length > 1 ? 'photocenter' : 'central body'}.</p></div>`;
  }
  function ctlTime() {
    normTime();
    const o = st.time, what = o.what, j = timeBody(what);
    // the bodies, from the center outward: the central body, the photocenter when it is not the central body, the companions
    const mix = lightMix(), items = [['0', swatch('star', 'var(--star)')], ...(POSQ(what) && showPhot() ? [['phot', hexSw(lightColor(mix))]] : []),
      ...Array.from({ length: NB }, (_, i) => [String(i + 1), `${swatch(bodyShape(i + 1), bodyColor(i + 1))}${i + 1}`])];
    // the central body grayed when the run fits only the total mass: its motion needs the masses apart
    const pills = `<div class="pills">${items.map(([v, t]) => `<button type="button" class="pill${String(j) === v ? ' on' : ''}"${TOTAL_ONLY && v === '0' ? ' disabled' : ''} data-pill="time.body" data-v="${v}" title="${bodyName(v === 'phot' ? 'phot' : +v).replace(/^./, (c) => c.toUpperCase())}">${t}</button>`).join('')}</div>`;
    return `<legend>Settings</legend>
      ${famFields()}
      ${field('Quantity', '', sel('time.what', timeQ()))}
      ${what === 'gaia' ? '' : field('Orbit', '', pills)}
      ${what !== 'gaia' && j > 0 ? field('Frame', '', frameSel('time.origin')) : ''}
      ${field('Orbits drawn', '', numE('time.n', 100, 1000))}
      ${['dra', 'ddec', 'sep'].includes(what) ? field('Unit', '', unitSel('time.unit')) : ''}
      ${field('Residuals of', '', sel('time.ref', [['best', 'Best fit'], ['lm', 'Starting solution']]))}
      <div class="ctl-sub">Show</div><div class="checks">${check('time.best', 'Best fit')}${check('time.lm', 'Starting solution')}${check('time.data', 'Data')}${check('time.fold', 'Fold on the period', noFold(what))}${check('time.norm', 'Each set normalized', !orbitSets().second)}</div>`;
  }

  // ---- Histogram ----
  function hist1(arr, w, x0, x1, nb, logx) {
    const c = new Float64Array(nb), tf = logx ? Math.log10 : (v) => v, a0 = tf(x0), a1 = tf(x1);
    for (let k = 0; k < N; k++) { const wk = w ? w[k] : 1; if (!(wk > 0)) continue; const i = Math.floor((tf(arr[k]) - a0) / (a1 - a0) * nb); if (i >= 0 && i < nb) c[i] += wk; else if (i === nb && arr[k] === x1) c[nb - 1] += wk; }
    return c;
  }
  const edge = (x0, x1, nb, logx, i) => (logx ? 10 ** (Math.log10(x0) + (Math.log10(x1) - Math.log10(x0)) * i / nb) : x0 + (x1 - x0) * i / nb);
  // one histogram. Without a selection: bars of the first color. With one, as in an earlier notebook: every orbit
  // as an ink line, the orbits kept in color over it, both scaled to their peak (the shapes compare) unless asked not to.
  // the prior that the run puts on a quantity (docs, Priors): the default prior of the elements and of the global
  // parameters in their ranges, a prior given on a mass or a sum of masses (in place of the default one), the parallax
  // and the distance it gives. As a distribution function in the unit of the column, which gives what each bin would
  // hold if the orbits followed it. The mass priors are in the units of the Fortran (io.f); ranges: P (days), a or q
  // (au), e.
  const SMAS = 2.9591220828559115e-4;                                // the solar mass, G = 1 with au and days
  const erf = (x) => { const t = 1 / (1 + .3275911 * Math.abs(x)), y = 1 - t * (.254829592 + t * (-.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429)))) * Math.exp(-x * x); return x < 0 ? -y : y; };
  const Phi = (z) => .5 * (1 + erf(z / Math.SQRT2));
  const clip = (x, lo, hi) => Math.min(hi, Math.max(lo, x));
  const lnIn = (lo, hi, f = 1) => (x) => Math.log(clip(x * f, lo, hi));            // log-uniform between lo and hi
  const unIn = (lo, hi) => (x) => clip(x, lo, hi);                                  // uniform between lo and hi
  // the mass priors given, with the quantity each one bears on: m0, m_j, M_j (m0 + ... + m_j) or a mass of its own
  function massPriors() {
    const I = S.info, mu = I.massUnit || 'Mjup';
    const per = (i) => (i === 0 || mu === 'Msun' ? SMAS : (I.munit || [])[i - 1] === 'Msun' ? SMAS / 1047.348644 : SMAS / 1047.355);
    return (I.priors || []).map((p, n) => {
      const a = p.coefM || [], on = a.map((c, i) => (c ? i : -1)).filter((i) => i >= 0);
      if (!on.length) return null;
      const sum = on.length > 1 && on.every((i, k) => i === k && a[i] === a[0]);
      const key = on.length === 1 ? (on[0] === 0 ? 'm0' : 'm' + on[0]) : sum ? 'M' + on[on.length - 1] : 'mp' + (n + 1);
      // in the unit of the column: Msun for m0, M_j and a mass of its own (its formula is in Msun), else the page's
      const k = on.length === 1 ? a[on[0]] * per(on[0]) : sum ? a[0] * SMAS : SMAS;
      return { p, n: n + 1, a, on, key, k };
    }).filter(Boolean);
  }
  function priorOf(key) {
    const I = S.info, R = I.ranges || [], uni = !!I.universal;
    const mp = massPriors().find((x) => x.key === key);
    if (mp) {
      const { p, k } = mp, u = p.unit || SMAS, un = Math.abs(u - SMAS) < 1e-12 ? 'Msun' : 'Mjup', X = (x) => k * x, m = (v) => fmtG(v / u);
      switch (Math.round(p.typ[0])) {
        case 0: return { cdf: (x) => Math.log(Math.max(X(x), 1e-300)), text: 'logarithmic, given' };
        case 1: return { cdf: (x) => Phi((X(x) - p.mean) / p.sdev), text: `normal, ${m(p.mean)} ± ${m(p.sdev)} ${un}, given` };
        case 2: return { cdf: (x) => (X(x) > 0 ? Phi((Math.log(X(x)) - p.mean) / p.sdev) : 0), text: `log-normal, ${m(Math.exp(p.mean))} ${un} ± ${fmtG(p.sdev * 100)}%, given` };
        case 3: return { cdf: (x) => clip((X(x) - p.min) / (p.max - p.min), 0, 1), text: `uniform, ${m(p.min)} to ${m(p.max)} ${un}, given` };
        case 4: return { cdf: (x) => Phi((X(x) - p.mean) / (1e-6 * p.mean)), text: `fixed, ${m(p.mean)} ${un}, given` };
      }
    }
    const plxN = I.plxFree && I.sigPlx > 0;                          // a normal prior on the parallax (without Gaia)
    const m = /^([A-Za-z]+?)(\d*)$/.exec(key) || [], id = m[1], j = m[2];
    if (j && /^(P|a|q|e|i|W|w|tp)$/.test(id)) {
      if (id === 'P' && !uni && R[0]) return { cdf: lnIn(R[0][0], R[0][1], 365.25), text: `log-uniform, ${fmtG(R[0][0] / 365.25)} to ${fmtG(R[0][1] / 365.25)} yr` };
      if (((id === 'a' && !uni) || (id === 'q' && uni)) && R[1]) return { cdf: lnIn(R[1][0], R[1][1]), text: `log-uniform, ${fmtG(R[1][0])} to ${fmtG(R[1][1])} au` };
      if (id === 'e' && R[2]) { const hi = uni ? R[2][1] : Math.min(1, R[2][1]); return { cdf: unIn(R[2][0], hi), text: `uniform, ${fmtG(R[2][0])} to ${fmtG(hi)}` }; }
      if (id === 'i') return { cdf: (x) => (1 - Math.cos(clip(x, 0, 180) * D2R)) / 2, text: 'sin i, random orientation' };
      if (id === 'W' || id === 'w') return { cdf: unIn(-1e9, 1e9), text: 'uniform' };
      if (id === 'tp') return { cdf: unIn(-1e12, 1e12), text: 'uniform mean anomaly' };
      return null;
    }
    if (key === 'm0' && has('m0')) return { cdf: (x) => Math.log(Math.max(x, 1e-300)), text: 'log-uniform' };
    if (key === 'plx') return plxN ? { cdf: (x) => Phi((x - I.plxMas) / I.sigPlx), text: `normal, ${fmtG(I.plxMas)} ± ${fmtG(I.sigPlx)} mas, given` } : { cdf: unIn(-1e9, 1e9), text: 'uniform' };
    if (key === 'dist' && has('plx')) return plxN ? { cdf: (x) => (x > 0 ? 1 - Phi((1000 / x - I.plxMas) / I.sigPlx) : 0), text: `from the parallax, ${fmtG(I.plxMas)} ± ${fmtG(I.sigPlx)} mas` }
      : { cdf: (x) => (x > 0 ? -1000 / x : -Infinity), text: 'from a uniform parallax, a density 1/d²' };
    if (['V0', 'dRA', 'dDec', 'pmRA', 'pmDec', 'dnu'].includes(key)) return { cdf: unIn(-1e12, 1e12), text: 'uniform' };
    if (key === 'Jitter') return { cdf: (x) => Math.log(Math.max(x, 0) + .1), text: '1/(σ + 0.1 km/s)' };
    if (key === 'JitGaia') return { cdf: (x) => Math.log(Math.max(x, 0) + .01), text: '1/(σ + 0.01 mas)' };
    const bj = /^beta(\d)$/.exec(key);
    if (bj) { const m = (I.gaiaBeta || [])[bj[1] - 1], sg = (I.gaiaBetaSig || [])[bj[1] - 1]; if (sg > 0) return { cdf: (x) => Phi((clip(x, 0, 1) - m) / sg), text: `normal, ${fmtG(m)} ± ${fmtG(sg)}, given` }; }
    return null;
  }
  function histPanel(o) {
    const { key, P } = o, arr = Q[key].arr, nb = o.nb;
    const all = hist1(arr, null, o.x0, o.x1, nb, o.logx), fam = P.list.map((s) => ({ s, c: s.w ? hist1(arr, s.w, o.x0, o.x1, nb, o.logx) : all }));
    // All orbits are the reference, their peak at 1; the other sets (families, the prior) with the same factor, or each
    // at 1 when asked (and always in the corner)
    const ref = Math.max(...all) || 1, own = o.norm || o.corner;
    const norm = (c) => { const m = own ? Math.max(...c) || 1 : ref; return Array.from(c, (v) => v / m); };
    // the prior: what each bin would hold if the orbits shown followed it (as many as the first set holds in the range)
    let pc = null;
    const pr = o.prior && priorOf(key);
    if (pr) {
      const ed = Array.from({ length: nb + 1 }, (_, i) => pr.cdf(edge(o.x0, o.x1, nb, o.logx, i))), F = ed[nb] - ed[0];
      if (F > 0 && Number.isFinite(F)) { const n = fam[0].c.reduce((x, y) => x + y, 0); pc = norm(ed.slice(1).map((v, i) => (v - ed[i]) / F * n)); }
    }
    const top = Math.max(1, ...fam.flatMap((f) => norm(f.c)), ...(pc || []));
    const fr = frame({ W: o.W, H: o.H, x0: o.x0, x1: o.x1, y0: 0, y1: top * 1.14, logx: o.logx, xlab: o.noXlab ? '' : qSvg(key), noY: o.noYTicks, yt: 2, ylab: o.ylab, noX: o.noX, xt: o.xt, frac: o.frac, rotX: o.rotX, m: o.m, inner: o.inner, yFull: o.yFull });
    const { X, Y } = fr, ex = (i) => edge(o.x0, o.x1, nb, o.logx, i);
    const step = (c) => { let d = `M${r1(X(ex(0)))} ${r1(Y(0))}`; c.forEach((v, i) => { d += `L${r1(X(ex(i)))} ${r1(Y(v))}L${r1(X(ex(i + 1)))} ${r1(Y(v))}`; }); return d + `L${r1(X(ex(nb)))} ${r1(Y(0))}`; };
    let b = '';
    // every vertical line up to the top of the plot; the marks of the best fit and the start about halfway between it and
    // the highest bar (the 1 of the axis when normalized), on the middle of a dash of the dashed line of the start
    // (dashes of 6, gaps of 4, from the bottom), the circle filled with the background
    const yT = r1(Y(top * 1.14)), yM = r1(Y(0) - (Math.ceil((Y(0) - Y(top * 1.07) - 8) / 10) * 10 + 3));
    // the prior first, behind: drawn as a family, in gray
    if (pc) b += `<path d="${step(pc)}Z" fill="var(--muted)" fill-opacity=".22"/><path d="${step(pc)}" fill="none" stroke="var(--muted)" stroke-width="${o.corner ? 1 : 1.6}" stroke-linejoin="round"/>`;
    for (const { s, c } of fam) {
      const cc = norm(c);
      // with families, or with the prior behind: an area and its outline, as in a comparison
      if (P.ghost || P.compare || pc) b += `<path d="${step(cc)}Z" fill="${s.color}" fill-opacity="${P.compare ? .12 : .2}"/><path d="${step(cc)}" fill="none" stroke="${s.color}" stroke-width="1.8" stroke-linejoin="round"/>`;
      else { let d = ''; cc.forEach((v, i) => { if (v > 0) d += `M${r1(X(ex(i)))} ${r1(Y(0))}V${r1(Y(v))}H${r1(X(ex(i + 1)))}V${r1(Y(0))}Z`; }); b += `<path d="${d}" fill="${s.color}" opacity=".85"/>`; }
    }
    if (P.ghost) b += `<path d="${step(norm(all))}" fill="none" stroke="var(--ink)" stroke-width="1.2" stroke-linejoin="round"/>`;
    if (o.med) for (const { s } of fam) for (const t of [stats(arr, s.w, o.level)]) {
      if (!t.n) continue;
      const col = medColor(P, s), w = MED_W * (o.corner ? .6 : 1);
      for (const [v, dsh] of [[t.lo, '8 5'], [t.med, ''], [t.hi, '8 5']]) b += `<line x1="${r1(X(v))}" x2="${r1(X(v))}" y1="${r1(Y(0))}" y2="${yT}" stroke="${col}" stroke-width="${w}" ${dsh ? `stroke-dasharray="${dsh}"` : ''}/>`;
    }
    const refs = ['best', 'lm'].filter((kind) => o[kind]).map((kind) => [kind, Q[key].at(kind)]);
    for (const [kind, v] of refs) b += `<line x1="${r1(X(v))}" x2="${r1(X(v))}" y1="${r1(Y(0))}" y2="${yT}" stroke="${REF[kind].color}" stroke-width="${REF[kind].w * (o.corner ? .6 : 1)}" ${REF[kind].dash ? `stroke-dasharray="${REF[kind].dash}"` : ''}/>`;
    b += refMarks(refs.map(([kind, v]) => [kind, r1(X(v)), yM]), true) + refs.map(([kind, v]) => hit(X(v), yM, `${REF[kind].name}|${fmtG(v)}`)).join('');
    if (!o.corner) for (let i = 0; i < nb; i++) {
      const lines = fam.map(({ s, c }) => `${P.compare ? s.label + ' ' : s.w ? 'selected ' : ''}${fmtG(c[i])}`).join(', ') + (P.ghost || P.compare ? ` of ${fmtG(all[i])}` : '');
      b += `<rect x="${r1(X(ex(i)))}" y="${fr.m.t}" width="${Math.max(.5, r1(X(ex(i + 1)) - X(ex(i))))}" height="${fr.ph}" fill="transparent" data-tip="${esc(`${qTxt(key)} ${fmtG(ex(i))} – ${fmtG(ex(i + 1))}|${lines} orbits${P.list.some((x) => x.f >= 0 && famSoft(x.f)) ? ' (weighted)' : ''}`)}"/>`;
    }
    return { fr, body: b };
  }
  // the median and its interval written just above its line, the value centered on it and + and − one above the other
  // after it, kept inside [xmin, xmax]; one row per family when they are compared, as the lines of histPanel (widths
  // estimated from the number of characters)
  function medLabels(arr, P, level, X, yb0, rowH, fs, xmin, xmax) {
    let out = '';
    P.list.forEach((s, f) => {
      const list = [{ st: stats(arr, s.w, level) }];
      const yb = yb0 - rowH * (P.list.length - 1 - f), fill = `;fill:${medColor(P, s)}`
      for (const m of list) {
        const t = m.st; if (!t.n) continue;
        const d = dec(Math.min(t.hi - t.med, t.med - t.lo)), v = fx(t.med, d), hi = '+' + fx(t.hi - t.med, d), lo = '−' + fx(t.med - t.lo, d);
        const sh = '';
        // in the mono font, widths known from the characters; smaller when the whole would be wider than the panel under it
        const k = Math.min(1, (xmax - xmin) / ((v.length + .8 * (Math.max(hi.length, lo.length) + sh.length)) * fs * .62 + 3));
        const F = fs * k, sm = F * .8;
        const wv = v.length * F * .62, we = Math.max(hi.length, lo.length) * sm * .62 + sh.length * sm * .62;
        let xc = X(t.med); xc = Math.min(xc, xmax - wv / 2 - 3 - we); xc = Math.max(xc, xmin + wv / 2);
        out += `<text x="${r1(xc)}" y="${r1(yb)}" text-anchor="middle" class="ax" style="font-family:var(--mono);font-size:${r1(F)}px${fill}">${v}</text>`
          + `<text x="${r1(xc + wv / 2 + 3)}" y="${r1(yb - sm * .62)}" class="ax" style="font-family:var(--mono);font-size:${r1(sm)}px${fill}">${hi}</text>`
          + `<text x="${r1(xc + wv / 2 + 3)}" y="${r1(yb + sm * .62)}" class="ax" style="font-family:var(--mono);font-size:${r1(sm)}px${fill}">${lo}${sh ? `<tspan fill="var(--muted)">${sh}</tspan>` : ''}</text>`;
      }
    });
    return out;
  }
  function drawHist() {
    const P = sets(), o = st.hist, key = Q[o.q] ? o.q : qDef('e1');
    if (allEmpty(P)) return noneLeft;
    const arr = Q[key].arr, sAll = stats(arr, null), L = level(o.level);
    const logx = o.log && sAll.min > 0;
    const [d0, d1] = qrange(arr, null), x0 = o.x0 ?? d0, x1 = o.x1 ?? d1, nb = lim(o.bins, histAuto(), 500);
    const rowH = 24, mt = o.med ? 14 + rowH * P.list.length : 12;
    const hp = histPanel({ key, P, W: 760, H: 340, x0, x1, nb, logx, level: L, med: o.med, best: o.best, lm: o.lm, prior: o.prior, norm: o.norm, ylab: 'Normalized density', m: { t: mt } });
    const fr = hp.fr, body = hp.body, meds = o.med ? medLabels(arr, P, L, fr.X, mt - 10, rowH, 12, fr.m.l, fr.m.l + fr.pw) : '';   // above the plot area: out of its clip
    REG['c-hist'] = { defaultMode: 'pan', regions: [{ box: fr.box, ix: fr.ix, iy: fr.iy, xOnly: true,
      select: (a, b) => addRange(key, a, b),
      zoom: (xr) => { o.x0 = +xr[0].toPrecision(6); o.x1 = +xr[1].toPrecision(6); save(); renderCtl(); drawPlot(); },
      reset: () => { o.x0 = o.x1 = null; save(); renderCtl(); drawPlot(); } }] };
    const items = [...famLegend(P), !P.compare ? [P.ghost || (o.prior && priorOf(key)) ? lineSw(P.list[0].color, '', 1.8) : swatch('square', P.list[0].color), P.list[0].w ? 'Selected orbits' : 'All orbits'] : null, allLegend(P, true), o.med && [lineSw(P.compare ? 'var(--ink-soft)' : 'var(--med)', '', MED_W), `Median and ${L}%`], ...refLegend(o), o.prior && priorOf(key) && [lineSw('var(--muted)', '', 1.8), `Prior (${priorOf(key).text})`]];
    return `<div class="plot-box">${plotHead(`${qHtml(key)} <span class="muted">${esc(Q[key].name)}</span>`, { select: true, zoomed: o.x0 !== null, file: 'hist-' + key })}${legend(items)}
      ${svgChart('c-hist', 760, 340, fr, body, meds)}
      </div>`;
  }
  function ctlHist() {
    const o = st.hist, key = Q[o.q] ? o.q : qDef('e1'), s = stats(Q[key].arr, null);
    return `<legend>Settings</legend>
      ${field('Quantity', '', qSelect('hist.q', key), qInfo(key))}
      ${field('Bins', '', numE('hist.bins', histAuto(), 500))}
      ${field('Credible level', '%', num('hist.level', 68))}
      <div class="ctl-sub">Show</div><div class="checks">${check('hist.med', 'Median and interval')}${check('hist.best', 'Best fit')}${check('hist.lm', 'Starting solution')}${priorOf(key) ? check('hist.prior', 'Prior') : ''}${check('hist.log', 'Logarithmic axis', !(s.min > 0))}${check('hist.norm', 'Each set normalized', !anySelection() && !(o.prior && priorOf(key)))}</div>`;
  }

  // ---- Histogram 2D ----
  // Without a selection: the density in the lapis ramp with its 1σ and 2σ contours. With one, as in the notebook:
  // every orbit as a gray density, the orbits kept as filled contours (0.5, 1, 1.5, 2σ) in their color.
  function panel2(o) {
    const { kx, ky, P } = o, ax = Q[kx].arr, ay = Q[ky].arr, nb = o.nb;
    const fr = frame({ W: o.W, H: o.H, x0: o.x0, x1: o.x1, y0: o.y0, y1: o.y1, equal: o.equal, xlab: o.noXlab ? '' : qSvg(kx), ylab: o.noYlab ? '' : qSvg(ky), noX: o.noX, noY: o.noY, m: o.m, xt: o.xt, yt: o.yt, frac: o.frac, fracY: o.frac, rotX: o.rotX, inner: o.inner });
    const { X, Y } = fr, x0 = fr.x0, x1 = fr.x1, y0 = fr.y0, y1 = fr.y1;
    const box = `x="${r1(X(x0))}" y="${r1(Y(y1))}" width="${r1(X(x1) - X(x0))}" height="${r1(Y(y0) - Y(y1))}" preserveAspectRatio="none"`;
    let b = '';
    const selected = P.ghost || P.compare;
    if (o.style === 'points') {
      // one circle per orbit, so that the points pile up where the orbits do (one path would be drawn at a single opacity)
      const dots = (ks, fill, op, r) => `<g fill="${fill}" fill-opacity="${op}">${Array.from(ks, (k) => `<circle cx="${r1(X(ax[k]))}" cy="${r1(Y(ay[k]))}" r="${r}"/>`).join('')}</g>`;
      if (P.ghost) b += dots(PERM.slice(0, 3000), 'var(--muted)', .25, 1.1);
      for (const s of P.list) b += dots(pick(s.w, 3000), s.color, .35, 1.2);
    } else {
      if (P.ghost) b += cvTag(densityImg(grid2(ax, ay, null, x0, x1, y0, y1, nb, nb), nb, nb, '--muted', .6), box, true);
      let lines = '';                                                  // every filled level first, every line over them
      for (const s of P.list) {
        if (empty(s.w)) continue;
        const g = grid2(ax, ay, s.w, x0, x1, y0, y1, nb, nb), sm = smooth(g, nb, nb);
        if (!selected) {
          if (o.style === 'density') b += cvTag(densityImg(g, nb, nb, null, 1), box, true);
          if (o.contours || o.style === 'contours') { const th = thresholds(sm, [SIG[1], SIG[3]]); lines += contourLines(sm, nb, nb, X, Y, x0, x1, y0, y1, th, o.style === 'density' ? 'var(--ink)' : 'var(--c1)', [1.4, 1.1], ['', '4 3']); }
        } else {
          const th = thresholds(sm, SIG);
          if (o.style !== 'contours') b += cvTag(bandsImg(sm, nb, nb, s.color.slice(4, -1), th, P.compare ? .75 : 1), box, false);
          if (o.contours || o.style === 'contours') lines += contourLines(sm, nb, nb, X, Y, x0, x1, y0, y1, [th[1], th[3]], s.color, [1.6, 1.2], ['', '4 3']);
        }
      }
      b += lines;
    }
    // the outlines drawn on this pair of quantities, so that a family is seen where it was drawn
    st.families.forEach((f, fi) => f.conds.forEach((c) => { if (c.type === 'lasso' && c.on !== false && c.qx === kx && c.qy === ky) b += `<path d="${poly(c.poly, X, Y)}Z" fill="none" stroke="${P.compare ? famColor(fi) : 'var(--ink-soft)'}" stroke-width="1.2" stroke-dasharray="5 4"/>`; }));
    const rk = ['best', 'lm'].filter((kind) => o[kind]).map((kind) => [kind, Q[kx].at(kind), Q[ky].at(kind)]);
    b += refMarks(rk.map(([kind, x, y]) => [kind, r1(X(x)), r1(Y(y))])) + rk.map(([kind, x, y]) => hit(X(x), Y(y), `${REF[kind].name}|${fmtG(x)}, ${fmtG(y)}`)).join('');
    return { fr, body: b };
  }
  const corr = (ax, ay, w) => { let n = 0, sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0; for (let k = 0; k < N; k++) { const wk = w ? w[k] : 1; if (!(wk > 0)) continue; n += wk; sx += wk * ax[k]; sy += wk * ay[k]; sxx += wk * ax[k] * ax[k]; syy += wk * ay[k] * ay[k]; sxy += wk * ax[k] * ay[k]; } const vx = sxx / n - (sx / n) ** 2, vy = syy / n - (sy / n) ** 2; return (sxy / n - sx * sy / n / n) / Math.sqrt(vx * vy); };
  function h2Keys() { return [Q[st.h2.x] ? st.h2.x : qDef('a' + Math.min(2, NB), 'a1'), Q[st.h2.y] ? st.h2.y : qDef('e' + Math.min(2, NB), 'e1')]; }
  function drawH2() {
    const P = sets(), o = st.h2, [kx, ky] = h2Keys();
    if (allEmpty(P)) return noneLeft;
    const [sx0, sx1] = qrange(Q[kx].arr, null), [sy0, sy1] = qrange(Q[ky].arr, null), nb = Math.max(4, lim(o.bins, h2Auto(), 300));
    const { fr, body } = panel2({ kx, ky, P, W: 760, H: 540, x0: o.x0 ?? sx0, x1: o.x1 ?? sx1, y0: o.y0 ?? sy0, y1: o.y1 ?? sy1, nb, style: o.style, contours: o.contours, best: o.best, lm: o.lm, equal: o.equal });
    const zoomTo = (xr, yr) => { o.x0 = +xr[0].toPrecision(6); o.x1 = +xr[1].toPrecision(6); if (yr) { o.y0 = +yr[0].toPrecision(6); o.y1 = +yr[1].toPrecision(6); } save(); renderCtl(); drawPlot(); };
    REG['c-h2'] = { defaultMode: 'pan', regions: [{ box: fr.box, ix: fr.ix, iy: fr.iy, lasso: (pts) => addLasso(kx, ky, pts), zoom: zoomTo,
      reset: () => { o.x0 = o.x1 = o.y0 = o.y1 = null; save(); renderCtl(); drawPlot(); } }] };
    const reads = P.list.map((s) => `<span>${P.compare ? famTag(s) : ''}</span><span>Correlation coefficient</span><span class="v">${fx(corr(Q[kx].arr, Q[ky].arr, s.w), 2)}</span>`).join('');
    const sel_ = P.ghost || P.compare, cont = o.contours || o.style === 'contours';
    const items = [...famLegend(P), !sel_ && o.style === 'density' ? [ramp('lg-q'), 'Density of the orbits'] : null,
      !sel_ && cont ? [lineSw('var(--ink)', '', 1.4), '1σ'] : null, !sel_ && cont ? [lineSw('var(--ink)', '4 3', 1.1), '2σ'] : null,
      sel_ && !P.compare && o.style !== 'points' ? [bandSw(P.list[0].color), 'Selected orbits: 0.5, 1, 1.5, 2σ'] : null,
      P.ghost && o.style !== 'points' ? [grayRamp, 'All orbits'] : null, ...refLegend(o)];
    return `<div class="plot-box">${plotHead(`${qHtml(ky)} against ${qHtml(kx)}`, { select: true, zoomed: o.x0 !== null || o.y0 !== null, file: `hist2d-${kx}-${ky}` })}${legend(items)}
      ${svgChart('c-h2', 760, 540, fr, body)}<div class="an-read corr">${reads}</div></div>`;
  }
  function ctlH2() {
    const o = st.h2, [kx, ky] = h2Keys();
    return `<legend>Settings</legend>
      <div class="swap-pair"><div>${field('Horizontal', '', qSelect('h2.x', kx), qInfo(kx))}${field('Vertical', '', qSelect('h2.y', ky), qInfo(ky))}</div>
        <button type="button" class="btn fam-btn" id="swap" title="Swap the axes" aria-label="Swap the axes"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M8 4v16M4.5 16.5 8 20l3.5-3.5M16 20V4M12.5 7.5 16 4l3.5 3.5"/></svg></button></div>
      ${field('Style', '', sel('h2.style', [['density', 'Density'], ['contours', 'Contours only'], ['points', 'Points']]))}
      ${field('Bins', '', numE('h2.bins', h2Auto(), 300))}
      <div class="ctl-sub">Show</div><div class="checks">${check('h2.contours', 'Contour lines at 1σ and 2σ', o.style === 'contours')}${check('h2.best', 'Best fit')}${check('h2.lm', 'Starting solution')}${check('h2.equal', 'Same scale on both axes')}</div>`;
  }

  // ---- Corner ----
  const cornerDefault = (g) => (g === 'System' ? SYSVARS.filter((k) => k !== 'chi2').slice(0, 6) : g.startsWith('Orbit') ? ['P', 'a', 'e', 'i', 'W', 'w', 'tp', 'm'].map((k) => k + g.slice(6)) : keysOf(g).slice(0, 6));
  function drawCorner() {
    const P = sets(), o = st.corner, vars = (o.vars || cornerDefault(o.group)).filter((k) => Q[k]);
    if (vars.length < 2) return '<div class="empty-plot">Choose at least two quantities.</div>';
    if (allEmpty(P)) return noneLeft;
    const n = vars.length, W = 760, lm = 64, bm = 66, tm = o.titles ? 10 + 20 * P.list.length : 8, gap = 5, cs = (W - lm - 10 - gap * (n - 1)) / n, H = tm + n * cs + gap * (n - 1) + bm;
    const tk = cs < 90 ? 2 : 3;
    const FR = cs < 90 ? 3 : 4;                                       // round ticks, at most 3 or 4 per axis
    // ranges from all the orbits, or from those kept (as the filters of the notebook), with a margin of 5%; a range
    // zoomed on a quantity: every panel of it follows
    const rng = cornerRanges(P, o, vars), nb = Math.max(4, lim(o.bins, cornerAuto(vars), 150));
    const zoomQ = (pairs) => { o.zoom = { ...(o.zoom || {}) }; for (const [k, r] of pairs) if (r) o.zoom[k] = [+r[0].toPrecision(6), +r[1].toPrecision(6)]; save(); drawPlot(); };
    const unzoom = () => { o.zoom = {}; save(); drawPlot(); };
    let out = ''; const regs = [];
    for (let r = 0; r < n; r++) for (let c = 0; c <= r; c++) {
      const x = lm + c * (cs + gap), y = tm + r * (cs + gap), m = { l: x, r: W - x - cs, t: y, b: H - y - cs };
      const lastRow = r === n - 1, firstCol = c === 0;
      if (r === c) {
        const { fr, body } = histPanel({ key: vars[c], P, W, H, x0: rng[c][0], x1: rng[c][1], nb, level: 68, med: o.titles, best: o.best, lm: o.lm, prior: o.prior, norm: true, corner: true, m, noX: !lastRow, noXlab: true, xt: tk, frac: FR, rotX: true, noYTicks: c !== 0, inner: true, yFull: true });
        const clip = 'cc' + (++clipN);
        out += `<clipPath id="${clip}"><rect x="${x}" y="${y - 2}" width="${cs}" height="${cs + 2}"/></clipPath>${fr.grid}<g clip-path="url(#${clip})">${body}</g>`;
        regs.push({ box: fr.box, ix: fr.ix, iy: fr.iy, xOnly: true, select: (a, b) => addRange(vars[c], a, b), zoom: (xr) => zoomQ([[vars[c], xr]]), reset: unzoom });
        // the median and its 68% interval just above its line, one row per family when they are compared
        if (o.titles) out += medLabels(Q[vars[c]].arr, P, 68, fr.X, y - 9, 20, 10, x, x + cs);
      } else {
        const { fr, body } = panel2({ kx: vars[c], ky: vars[r], P, W, H, x0: rng[c][0], x1: rng[c][1], y0: rng[r][0], y1: rng[r][1], nb, style: o.density ? 'density' : 'contours', contours: o.contours, best: o.best, lm: o.lm, m, noX: !lastRow, noY: !firstCol, noXlab: true, noYlab: true, xt: tk, yt: tk, frac: FR, rotX: true, inner: true });
        const clip = 'cc' + (++clipN);
        out += `<clipPath id="${clip}"><rect x="${x}" y="${y}" width="${cs}" height="${cs}"/></clipPath>${fr.grid}<g clip-path="url(#${clip})">${body}</g>`;
        regs.push({ box: fr.box, ix: fr.ix, iy: fr.iy, lasso: (pts) => addLasso(vars[c], vars[r], pts), zoom: (xr, yr) => zoomQ([[vars[c], xr], [vars[r], yr]]), reset: unzoom });
      }
      if (lastRow) out += `<text x="${x + cs / 2}" y="${H - 6}" text-anchor="middle" class="ax">${qSvg(vars[c])}</text>`;
      if (firstCol && r > 0) out += `<text transform="translate(13 ${y + cs / 2}) rotate(-90)" text-anchor="middle" class="ax">${qSvg(vars[r])}</text>`;
      if (firstCol && r === 0) out += `<text transform="translate(13 ${y + cs / 2}) rotate(-90)" text-anchor="middle" class="ax" style="font-size:10px">Normalized</text>`;
      out += `<rect x="${x}" y="${y}" width="${cs}" height="${cs}" fill="none" stroke="var(--border)"/>`;
    }
    REG['c-corner'] = { defaultMode: 'pan', regions: regs };
    const sel_ = P.ghost || P.compare;
    const items = [...famLegend(P), !sel_ && o.density ? [ramp('lg-qc'), 'Density'] : null, !sel_ && o.contours ? [lineSw('var(--ink)', '', 1.4), '1σ'] : null, !sel_ && o.contours ? [lineSw('var(--ink)', '4 3', 1.1), '2σ'] : null,
      sel_ && !P.compare ? [bandSw(P.list[0].color), 'Selected orbits: 0.5 to 2σ'] : null, P.ghost ? [grayRamp, 'All orbits'] : null, o.titles ? [lineSw(P.compare ? 'var(--ink-soft)' : 'var(--med)', '', MED_W), 'Median and 68%'] : null, ...refLegend(o)];
    return `<div class="plot-box">${plotHead('', { select: true, zoomed: Object.keys(o.zoom || {}).length > 0, file: 'corner' })}${legend(items)}${svgChart('c-corner', W, Math.round(H), null, out)}
      </div>`;
  }
  function ctlCorner() {
    const o = st.corner, vars = (o.vars || cornerDefault(o.group)).filter((k) => Q[k]), groupKeys = keysOf(o.group);
    const others = Object.keys(Q).filter((k) => !groupKeys.includes(k));
    return `<legend>Settings</legend>
      ${field('Quantities of', '', sel('corner.group', GROUPS().map((g) => [g, g])))}
      <div class="pills" style="margin-bottom:6px">${GRAY.filter((x) => x.g === o.group).map((x) => `<button type="button" class="pill" disabled title="${esc(x.name)}"><span>${lab.html(x.parts)}</span></button>`).join('')}${groupKeys.concat(vars.filter((k) => !groupKeys.includes(k))).map((k) => `<button type="button" class="pill${vars.includes(k) ? ' on' : ''}" data-cvar="${k}" title="${esc(Q[k].name)}"><span>${qHtml(k)}</span></button>`).join('')}</div>
      ${field('Add', '', `<select id="cadd"><option value="">Another quantity…</option>${others.map((k) => `<option value="${k}">${esc(qTxt(k))}  ${esc(Q[k].name)}</option>`).join('')}${grayOpts()}${ADD_OPTS()}</select>`)}
      ${field('Bins', '', numE('corner.bins', cornerAuto(vars.filter((k) => Q[k])), 150))}
      ${field('Ranges of', '', sel('corner.ranges', [['all', 'All orbits'], ['kept', 'Selected orbits']]))}
      <div class="ctl-sub">Show</div><div class="checks">${check('corner.density', 'Density')}${check('corner.contours', 'Contour lines at 1σ and 2σ')}${check('corner.titles', 'Median and 68%')}${check('corner.best', 'Best fit')}${check('corner.lm', 'Starting solution')}${check('corner.prior', 'Priors')}</div>`;
  }

  // ---- Prediction (the position at a date) ----
  const todayMJD = () => Math.floor(Date.now() / 864e5 + 40587);
  function drawDate() {
    const P = sets(), o = st.date, j = orbitSel(), t = o.mjd ?? todayMJD(), unit = unitLen(o.unit), nb = Math.max(4, lim(o.bins, 60, 300));
    if (allEmpty(P)) return noneLeft;
    const U = unit, f0 = (k) => (unit === 'mas' ? plx(k) : 1);
    const ra = new Float64Array(N), de = new Float64Array(N);
    for (let k = 0; k < N; k++) { const r = rel(k, j, t), f = f0(k); ra[k] = r[1] * f; de[k] = r[0] * f; }
    // the coordinates: on the sky (δRA, δDec, east to the left) or as an observer asks (PA, separation)
    const polar = o.coords === 'seppa';
    const sep = new Float64Array(N), pa = new Float64Array(N); for (let k = 0; k < N; k++) { sep[k] = Math.hypot(ra[k], de[k]); pa[k] = (Math.atan2(ra[k], de[k]) / D2R + 360) % 360; }
    const wrapPA = wrapTo(circ(pa, 360), 360), paW = pa.map(wrapPA);
    const toXY = polar ? (r, d) => [wrapPA((Math.atan2(r, d) / D2R + 360) % 360), Math.hypot(r, d)] : (r, d) => [r, d];
    const xa = polar ? paW : ra, ya = polar ? sep : de;
    const base = P.compare ? null : P.list[0].w;
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let k = 0; k < N; k++) { if (base && !(base[k] > 0)) continue; x0 = Math.min(x0, xa[k]); x1 = Math.max(x1, xa[k]); y0 = Math.min(y0, ya[k]); y1 = Math.max(y1, ya[k]); }
    [x0, x1] = pad(x0, x1, .25); [y0, y1] = pad(y0, y1, .25);
    // a zoom per body: another body has its own scale
    const vk = `date-${unit}-${polar ? 'seppa' : 'radec'}-${j}`; const z = st.views[vk]; if (z) [x0, x1, y0, y1] = z;
    const W = 760, H = 540, dl = '<tspan font-family="var(--serif)" font-style="italic" font-size="13">δ</tspan>';
    const fr = polar ? frame({ W, H, x0, x1, y0, y1, xlab: 'Position angle (°)', ylab: `Separation (${U})` })
      : frame({ W, H, x0, x1, y0, y1, equal: true, xrev: true, xlab: `${dl}RA (${U})`, ylab: `${dl}Dec (${U})` });
    const { X, Y } = fr;
    // binned on the visible window, i from the left of the plot, q from the bottom
    const xl = polar ? fr.x0 : fr.x1, xr = polar ? fr.x1 : fr.x0, by0 = fr.y0, by1 = fr.y1, ny = Math.max(4, Math.round(nb * fr.ph / fr.pw)) || nb;
    const gridOf = (w) => { const g = new Float64Array(nb * ny); for (let k = 0; k < N; k++) { const wk = w ? w[k] : 1; if (!(wk > 0)) continue; const i = Math.floor((xa[k] - xl) / (xr - xl) * nb), q = Math.floor((ya[k] - by0) / (by1 - by0) * ny); if (i >= 0 && i < nb && q >= 0 && q < ny) g[q * nb + i] += wk; } return g; };
    const Xi = (v) => X(xl + (xr - xl) * v / nb);
    const box = `x="${r1(fr.m.l)}" y="${r1(fr.m.t)}" width="${r1(fr.pw)}" height="${r1(fr.ph)}" preserveAspectRatio="none"`;
    let b = '';
    if (o.orbitLine && o.best) {                                     // in PA, cut where the angle wraps
      const f = f0('best'), pts = (skyPath('best', j, 1440, 20000) || ellipse('best', j, 1440)).map((p) => toXY(p[1] * f, p[0] * f));
      let d = '', prev = null; for (const q of pts) { d += (prev && Math.abs(q[0] - prev[0]) < 180 ? 'L' : 'M') + r1(X(q[0])) + ' ' + r1(Y(q[1])); prev = q; }
      b += `<path d="${d}" fill="none" stroke="${bodyColor(j)}" stroke-opacity=".6" stroke-width="1"/>`;
    }
    for (const s of P.list) {
      if (empty(s.w)) continue;
      const g = gridOf(s.w), sm = smooth(g, nb, ny);
      if (!P.compare) { b += cvTag(densityImg(g, nb, ny, null, 1), box, true); const th = thresholds(sm, [SIG[1], SIG[3]]); b += contourLines(sm, nb, ny, Xi, Y, 0, nb, by0, by1, th, 'var(--ink)', [1.4, 1.1], ['', '4 3']); }
      else { const th = thresholds(sm, SIG); b += cvTag(bandsImg(sm, nb, ny, s.color.slice(4, -1), th), box, false) + contourLines(sm, nb, ny, Xi, Y, 0, nb, by0, by1, [th[1], th[3]], s.color, [1.5, 1.1], ['', '4 3']); }
    }
    if (o.data) for (const d of DATA.rel.filter((r) => r.j === j)) {
      const f = unit === 'mas' ? 1 : 1 / S.info.plxMas, r = d.ra * f, de_ = d.dec * f, [x, y] = toXY(r, de_);
      // the errors in PA and separation, from those in δRA and δDec
      // (the correlation rho of the two errors included: PA = atan2(δRA, δDec), Sep = hypot(δRA, δDec))
      const p = Oracle.polar.of(de_, r, d.sdec * f, d.sra * f, d.rho), ex = polar ? p.spa / D2R : d.sra * f, ey = polar ? p.ssep : d.sdec * f;
      b += errBars(x, y, ex, ey, X, Y) + marker(bodyShape(j), bodyColor(j), r1(X(x)), r1(Y(y)), 3.6) + hit(X(x), Y(y), `${mjdDate(d.t)}`);
    }
    const rk = ['best', 'lm'].filter((kind) => o[kind]).map((kind) => { const r = rel(kind, j, t), f = f0(kind); return [kind, ...toXY(r[1] * f, r[0] * f)]; });
    b += refMarks(rk.map(([kind, x, y]) => [kind, r1(X(x)), r1(Y(y))]));
    for (const [kind, x, y] of rk) { b += hit(X(x), Y(y), `${REF[kind].name}|${polar ? `PA ${fx((x % 360 + 360) % 360, 2)}°, separation ${fx(y, 2)} ${U}` : `δRA ${fx(x, 2)}, δDec ${fx(y, 2)} ${U}`}`); }
    if (!polar) b += `<path d="${starPath(r1(X(0)), r1(Y(0)))}" fill="var(--star)" stroke="var(--bg)" stroke-width="1"/>`;
    const setView = (v) => { st.views[vk] = v; save(); drawPlot(); };
    REG['c-date'] = { defaultMode: 'pan', regions: [{ box: fr.box, ix: fr.ix, iy: fr.iy, zoom: (xr2, yr) => setView([xr2[0], xr2[1], ...(yr || [fr.y0, fr.y1])]), reset: () => { delete st.views[vk]; save(); drawPlot(); } }] };
    // the predicted values of the two axes, in a table under the plot, as the table of the medians
    const qs = polar ? [['PA', 'Position angle', paW, '°', true], ['Sep', 'Separation', sep, U]] : [['δRA', 'Offset in right ascension', ra, U], ['δDec', 'Offset in declination', de, U]];
    // the best fit and the starting solution at that date, in the coordinates of the table, when shown on the plot
    const refAt = {}; for (const kind of ['best', 'lm']) if (o[kind]) { const r = rel(kind, j, t), f = f0(kind), dx = r[1] * f, dy = r[0] * f; refAt[kind] = polar ? [(Math.atan2(dx, dy) / D2R + 360) % 360, Math.hypot(dx, dy)] : [dx, dy]; }
    const trs = qs.map(([sym, name, arr, u, angle], row) => {
      const per = P.list.map((s) => ({ s, t: stats(arr, s.w, 68) }));
      const d = dec(Math.min(...per.filter((x) => x.t.n).map((x) => Math.min(x.t.hi - x.t.med, x.t.med - x.t.lo))));
      const val = ({ s, t }) => `<span class="fl">${row || !P.compare ? '' : `<span class="lab">${famTag(s)}</span>`}${t.n ? fx(angle ? (t.med % 360 + 360) % 360 : t.med, d) : '–'}</span>`;
      const err = ({ t }) => `<span class="fl">${t.n ? pmOnly(t, d) : ''}</span>`;
      return `<tr><td class="p"><span class="sym">${sym}</span> <span class="u">(${esc(u)})</span><span class="nm">${name}</span></td><td class="v">${per.map(val).join('')}</td><td class="e">${per.map(err).join('')}</td>${Object.values(refAt).map((v) => `<td class="c">${fx(v[row], d)}</td>`).join('')}</tr>`;
    }).join('');
    const table = `<div class="sum-wrap flush"><table class="sumtab small-tab"><tr><th>Parameter</th><th colspan="2">Median and 68%</th>${Object.keys(refAt).map((k) => `<th><span class="ref-key">${refSw(k)}</span>${k === 'best' ? 'Best fit' : 'Start'}</th>`).join('')}</tr>${trs}</table></div>`;
    const items = [...famLegend(P), !P.compare ? [ramp('lg-qd'), `Orbit ${j} at that date`] : null, !P.compare ? [lineSw('var(--ink)', '', 1.4), '1σ'] : null, !P.compare ? [lineSw('var(--ink)', '4 3', 1.1), '2σ'] : null, ...refLegend(o)];
    const compass = polar ? '' : `<text x="${fr.m.l + fr.pw - 4}" y="${fr.m.t + fr.ph - 6}" text-anchor="end" class="ax">N ↑  E ←</text>`;
    return `<div class="plot-box">${plotHead('', { zoomed: !!z, file: `position-${mjdDate(t)}` })}${legend(items)}${svgChart('c-date', W, H, fr, b, compass)}${table}</div>`;
  }
  function ctlDate() {
    const o = st.date, t = o.mjd ?? todayMJD();
    return `<legend>Settings</legend>
      ${field('Orbit', '', orbitPills('orbit', false))}
      ${field('Coordinates', '', sel('date.coords', [['radec', 'δRA, δDec'], ['seppa', 'PA, Sep']]))}
      ${field('Date', '', `<input type="date" id="d-date" value="${mjdDate(t)}" class="${o.mjd === null ? 'auto' : ''}">`)}
      ${field('MJD', '', num('date.mjd', todayMJD()))}
      ${field('Bins', '', numE('date.bins', 60, 300))}
      ${field('Unit', '', unitSel('date.unit'))}
      <div class="ctl-sub">Show</div><div class="checks">${check('date.best', 'Best fit')}${check('date.lm', 'Starting solution')}${check('date.orbitLine', 'Orbit of the best fit', !o.best)}${check('date.data', 'Data', !DATA.rel.length)}</div>`;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // 6. Page
  // ---------------------------------------------------------------------------------------------------------------
  // ---- Traces ----
  // Where each chain went, from the start of the MCMC (traces.dat.gz, M074): the first 100 checks in full, then the
  // whole run in at most 1000 points per chain. One line per chain against the sweeps, the start of the collection
  // marked. The quantities of the other tabs, computed on the positions of the chains (traceQuantities).
  const chainColor = (c, n) => `hsl(${Math.round(210 + 360 * c / n) % 360} 50% 50%)`;
  function traceX(T) {                                                  // sweeps of each point of a chain
    const x = new Float64Array(T.nt);
    for (let k = 0; k < T.nt; k++) x[k] = (k < T.n0 ? k + 1 : T.n0 + (k - T.n0 + 1) * T.step) * T.sweeps;
    return x;
  }
  function drawTrace() {
    const o = st.trace, T = TR.info.trace, QT = TR.Q, key = QT[o.q] ? o.q : 'chi2', arr = QT[key].arr, xs = traceX(T);
    const logx = !!o.log, x0 = o.x0 ?? (logx ? xs[0] : 0), x1 = o.x1 ?? xs[T.nt - 1];
    let lo = Infinity, hi = -Infinity;
    for (let c = 0; c < T.nch; c++) for (let k = 0; k < T.nt; k++) { const v = arr[c * T.nt + k]; if (xs[k] >= x0 && xs[k] <= x1 && Number.isFinite(v)) { if (v < lo) lo = v; if (v > hi) hi = v; } }
    const refs = ['best', 'lm'].filter((kind) => o[kind] && Number.isFinite(QT[key].at(kind))).map((kind) => [kind, QT[key].at(kind)]);
    for (const [, v] of refs) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
    const [y0, y1] = Number.isFinite(lo) ? pad(lo, hi, .05) : [0, 1];
    const fr = frame({ W: 760, H: 380, x0, x1, y0, y1, logx, xlab: 'Sweeps', ylab: qSvg(key) });
    const { X, Y } = fr;
    let b = '';
    if (T.charv > 0) { const xc = r1(X(T.charv * T.sweeps)); b += `<line x1="${xc}" x2="${xc}" y1="${fr.m.t}" y2="${fr.m.t + fr.ph}" stroke="var(--muted)" stroke-width="1.2" stroke-dasharray="4 3"/>`; }
    for (let c = 0; c < T.nch; c++) {
      let d = '', pen = 'M';
      for (let k = 0; k < T.nt; k++) { const v = arr[c * T.nt + k]; if (!Number.isFinite(v) || (logx && !(xs[k] > 0))) { pen = 'M'; continue; } d += `${pen}${r1(X(xs[k]))} ${r1(Y(v))}`; pen = 'L'; }
      b += `<path d="${d}" fill="none" stroke="${chainColor(c, T.nch)}" stroke-width="1.1" stroke-linejoin="round" opacity=".85" data-tip="Chain ${c + 1}"/>`;
    }
    b += refLines(refs.map(([kind, v]) => [kind, `M${r1(X(x0))} ${r1(Y(v))}H${r1(X(x1))}`, REF[kind].color]));
    REG['c-trace'] = { defaultMode: 'pan', regions: [{ box: fr.box, ix: fr.ix, iy: fr.iy, xOnly: true,
      zoom: (xr) => { o.x0 = +xr[0].toPrecision(6); o.x1 = +xr[1].toPrecision(6); save(); drawPlot(); },
      reset: () => { o.x0 = o.x1 = null; save(); drawPlot(); } }] };
    const chainsSw = `<svg class="swatch" viewBox="0 0 18 12" style="width:18px">${Array.from({ length: Math.min(T.nch, 8) }, (_, c) => `<path d="M${1 + c * 2.2} 2V10" stroke="${chainColor(c, T.nch)}" stroke-width="1.6"/>`).join('')}</svg>`;
    const items = [[chainsSw, `${T.nch} chains`], T.charv > 0 ? [lineSw('var(--muted)', '4 3', 1.2), 'Start of the collection'] : null, ...refLegend(o, 'var(--best)')];
    const note = T.charv > 0 ? '' : `<p class="msg warn">${ICON('attention')}<span>No orbit kept yet, the chains are still converging.</span></p>`;
    return `<div class="plot-box">${plotHead(`${qHtml(key)} <span class="muted">${esc(QT[key].name)}</span>`, { zoomed: o.x0 !== null, file: 'trace-' + key })}${legend(items)}
      ${svgChart('c-trace', 760, 380, fr, b)}${note}
      </div>`;
  }
  function ctlTrace() {
    const o = st.trace, key = TR.Q[o.q] ? o.q : 'chi2';
    return `<legend>Settings</legend>
      ${field('Quantity', '', qSelect('trace.q', key, '', false), qInfo(key))}
      <div class="ctl-sub">Show</div><div class="checks">${check('trace.best', 'Best fit')}${check('trace.lm', 'Starting solution')}${check('trace.log', 'Logarithmic axis')}</div>`;
  }

  const DRAW = { summary: drawSummary, sky: drawSky, time: drawTime, hist: drawHist, h2: drawH2, corner: drawCorner, date: drawDate, trace: drawTrace };
  const CTL = { summary: ctlSummary, sky: ctlSky, time: ctlTime, hist: ctlHist, h2: ctlH2, corner: ctlCorner, date: ctlDate, trace: ctlTrace };
  function drawPlot() {
    if (!S) return;
    for (const k in REG) delete REG[k];
    if (st.tab === 'summary') { drawSummary(); return; }
    let html; try { html = DRAW[st.tab](); } catch (e) { console.error(e); html = `<p class="msg err">${ICON('invalide')}<span>${esc(e.message)}</span></p>`; }
    $('plots').innerHTML = html;
    mountCv($('plots'));
    Object.keys(REG).forEach(bindChart);
    $('plots').querySelectorAll('[data-mode]').forEach((b) => b.addEventListener('click', () => { st.mode[st.tab] = b.dataset.mode; save(); drawPlot(); }));
    $('plots').querySelectorAll('[data-act="export"]').forEach((b) => b.addEventListener('click', () => exportPlot(b)));
    $('plots').querySelectorAll('[data-act="back"]').forEach((b) => b.addEventListener('click', back));
    $('plots').querySelectorAll('[data-act="fwd"]').forEach((b) => b.addEventListener('click', forward));
    $('plots').querySelectorAll('[data-act="unzoom"]').forEach((b) => b.addEventListener('click', () => { const r = Object.values(REG)[0]; if (r && r.regions[0].reset) r.regions[0].reset(); }));
  }
  function renderCtl() { $('ctl').innerHTML = `<fieldset style="margin:0">${CTL[st.tab]()}</fieldset>`; bindCtl(); }
  function renderTabs() {
    $('tabs').innerHTML = TABS.map(([k, t], i) => `<button type="button" class="tab${k === st.tab ? ' on' : ''}" role="tab" aria-selected="${k === st.tab}" data-tab="${k}" title="Key ${i + 1}">${t}</button>`).join('');
    $('tabs').querySelectorAll('.tab').forEach((b) => b.addEventListener('click', () => go(b.dataset.tab)));
  }
  function go(tab) { st.tab = tab; save(); renderTabs(); renderCtl(); drawPlot(); }
  function all() { if (!TABS.some(([k]) => k === st.tab)) st.tab = 'summary'; renderSel(); renderTabs(); renderCtl(); drawPlot(); }
  const refresh = () => { renderSel(); renderCtl(); drawPlot(); };

  function bindCtl() {
    const F = $('ctl');
    F.onsubmit = (e) => e.preventDefault();                           // Enter in a lone field must not reload the page
    F.querySelectorAll('[data-s]').forEach((x) => {
      const path = x.dataset.s;
      const pick = (val) => {
        set(path, val);
        if (path === 'hist.q') { st.hist.bins = st.hist.x0 = st.hist.x1 = null; }
        if (path === 'h2.x') { st.h2.x0 = st.h2.x1 = null; } if (path === 'h2.y') { st.h2.y0 = st.h2.y1 = null; }
        if (path === 'corner.group') st.corner.vars = null;
        if (path === 'time.what') { st.time.t0 = st.time.t1 = null; }
        save(); renderCtl(); drawPlot();
      };
      if (x.type === 'checkbox') x.addEventListener('change', () => { set(path, x.checked); renderCtl(); drawPlot(); });
      else if (x.tagName === 'SELECT') x.addEventListener('change', () => {
        if (x.value === '__manage') { x.value = get(path) || ''; openDerived(null, (k) => pick(k)); return; }
        pick(x.value);
      });
      else {
        const def = x.dataset.def; let timer;
        if (x.dataset.enter) {                                          // costly: wait for Enter
          const shown = () => { const v = get(path); x.value = v ?? def; x.classList.toggle('auto', v === null || v === undefined || String(v) === def || !(st.typed || {})[path]); };
          x.addEventListener('input', () => x.classList.toggle('auto', x.value.trim() === def));
          x.addEventListener('change', () => {                          // on Enter and on leaving the field
            const v = x.value.trim(), n = Math.round(parseFloat(v)), max = +x.dataset.enter;
            set(path, v === '' || v === def || !(n >= 1) ? null : Math.min(n, max));
            (st.typed ||= {})[path] = get(path) !== null;
            shown(); drawPlot();
          });
          return;
        }
        x.addEventListener('input', () => {
          x.classList.toggle('auto', x.value.trim() === def);
          const v = x.value.trim(), n = parseFloat(v);
          set(path, v === '' || v === def || !Number.isFinite(n) ? null : n);
          (st.typed ||= {})[path] = get(path) !== null;
          if (path === 'date.mjd') { const d = $('d-date'); if (d) { d.value = mjdDate(st.date.mjd ?? todayMJD()); d.classList.toggle('auto', st.date.mjd === null); } }
          clearTimeout(timer); timer = setTimeout(drawPlot, 200);
        });
        x.addEventListener('blur', () => { if (x.value.trim() === '') { x.value = def; x.classList.add('auto'); } });
      }
    });
    F.querySelectorAll('[data-skyo]').forEach((b) => b.addEventListener('click', () => { const j = +b.dataset.skyo, l = skyOrbits();
      const nl = l.includes(j) ? l.filter((x) => x !== j) : l.concat(j); if (!nl.length) return;
      // an orbit taken away keeps the zoom (nothing that was seen is lost); an orbit added goes back to the whole
      // view, so that it is seen even when it lies outside the zoom
      const was = l.join('.'), now = nl.slice().sort((a, b) => a - b).join('.');
      for (const k of Object.keys(st.views)) {
        if (!k.startsWith('sky-')) continue;
        if (l.includes(j) && k.endsWith('-' + was)) st.views[k.slice(0, -was.length) + now] = st.views[k];
        if (!l.includes(j) && k.endsWith('-' + now)) delete st.views[k];
      }
      st.skyOrbit = nl; save(); renderCtl(); drawPlot(); }));
    F.querySelectorAll('[data-pill]').forEach((b) => b.addEventListener('click', () => { const v = b.dataset.v; set(b.dataset.pill, /^\d+$/.test(v) ? +v : v); renderCtl(); drawPlot(); }));
    F.querySelectorAll('[data-cvar]').forEach((b) => b.addEventListener('click', () => { const v = (st.corner.vars || cornerDefault(st.corner.group)).slice(), k = b.dataset.cvar; st.corner.vars = v.includes(k) ? v.filter((x) => x !== k) : v.concat(k); save(); renderCtl(); drawPlot(); }));
    const cadd = $('cadd'); if (cadd) cadd.addEventListener('change', () => { const v = cadd.value; if (!v) return; cadd.value = '';
      const addVar = (k) => { st.corner.vars = (st.corner.vars || cornerDefault(st.corner.group)).concat(k); save(); renderCtl(); drawPlot(); };
      if (v === '__manage') openDerived(null, addVar); else addVar(v); });
    const fb = $('fml-open'); if (fb) fb.addEventListener('click', () => openDerived(null, (k) => { st.summary.group = 'Added'; save(); all(); }));
    // the swap button halfway between the two menus, whatever is written under each
    const sp = F.querySelector('.swap-pair'); if (sp) { const [a, b] = sp.querySelectorAll('select'), btn = sp.querySelector('#swap');
      if (a && b && btn) { const r0 = sp.getBoundingClientRect(), ra = a.getBoundingClientRect(), rb = b.getBoundingClientRect();
        btn.style.top = `${(ra.top + ra.bottom + rb.top + rb.bottom) / 4 - r0.top - btn.offsetHeight / 2}px`; } }
    const sw = $('swap'); if (sw) sw.addEventListener('click', () => { const o = st.h2, [kx, ky] = h2Keys(); [o.x, o.y, o.x0, o.y0, o.x1, o.y1] = [ky, kx, o.y0, o.x0, o.y1, o.x1]; const T = (st.typed ||= {}); [T['h2.x0'], T['h2.y0'], T['h2.x1'], T['h2.y1']] = [T['h2.y0'], T['h2.x0'], T['h2.y1'], T['h2.x1']]; save(); renderCtl(); drawPlot(); });
    const dd = $('d-date'); if (dd) dd.addEventListener('input', () => { const m = toMJD(dd.value.trim()); dd.classList.remove('auto'); if (Number.isFinite(m)) { st.date.mjd = m; save(); const mi = F.querySelector('[data-s="date.mjd"]'); mi.value = m; mi.classList.remove('auto'); drawPlot(); } });
    const tex = $('copy-tex'); if (tex) tex.addEventListener('click', () => { const said = (ok) => { const c = $('copied'); if (!c) return; c.hidden = !ok; $('copy-tex').textContent = ok ? 'Copy as LaTeX' : 'Could not copy'; setTimeout(() => { const d = $('copied'); if (d) { d.hidden = true; $('copy-tex').textContent = 'Copy as LaTeX'; } }, 2500); };
      (navigator.clipboard ? navigator.clipboard.writeText(texLines()) : Promise.reject(new Error('no clipboard'))).then(() => said(true), () => said(false)); });
    const csv = $('dl-csv'); if (csv) csv.addEventListener('click', () => {
      const L = level(st.summary.level), P = sets(), head = ['name', 'symbol', 'unit'];
      P.list.forEach((s) => head.push(...['median', 'lo' + L, 'hi' + L].map((x) => P.compare ? `${x}_${s.tag}` : x)));
      const lines = [head.concat('best', 'lm').join(',')];
      for (const g of GROUPS()) for (const k of keysOf(g).filter((x) => !hiddenRow(x))) { const cell = (x) => (/[",\n]/.test(x) ? `"${x.replace(/"/g, '""')}"` : x), row = [cell(k), `"${qTxt(k).replace(/"/g, '""')}"`, cell(Q[k].unit || '')]; P.list.forEach((s) => { const t = stats(Q[k].arr, s.w, L); row.push(t.med, t.lo, t.hi); }); row.push(Q[k].at('best'), Q[k].at('lm')); lines.push(row.join(',')); }
      const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([lines.join('\n')], { type: 'text/csv' })); a.download = 'summary.csv'; a.click(); setTimeout(() => URL.revokeObjectURL(a.href), 2000);
    });
  }

  // ---- the file read ----
  const SIZES = [10000, 50000, 200000];
  // as a data file in Prepare: its name on top, apart; what it holds in aligned rows, as the details of the quick fit;
  // the orbits used in one line, which opens on the choice
  const DOC = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M3.5 1.5 H9.5 L12.5 4.5 V14.5 H3.5 Z M9.5 1.5 V4.5 H12.5"/></svg>';
  const CHEV = '<svg class="chev" viewBox="0 0 16 16" aria-hidden="true"><path d="M6 3.5 L10.5 8 L6 12.5"/></svg>';
  let keepOpen = false;
  // the step of a run under way, from its status.json (Follow names them so); without it, from the traces in the file
  let runStatus = null;                                                // { phase, steps } of status.json
  const collecting = () => (runStatus ? 'collection' in (runStatus.steps || {}) || ['collection', 'writing results'].includes(runStatus.phase) : !(S.info.trace && !(S.info.trace.charv > 0)));
  const ended = () => runStatus && ['stopped', 'failed'].includes(runStatus.phase);
  const STEP = { 'burn-in': 'during the burn-in', convergence: 'while they converge', collection: 'during the collection', 'writing results': 'while the results are written' };
  const stepOf = () => (runStatus && STEP[runStatus.phase] ? `, ${STEP[runStatus.phase]}` : ended() ? ` of a ${runStatus.phase} run` : '');
  // the run the results come from, its status.json: beside them (oracle serve), handed with them (Follow, the links of
  // the documentation) or dropped with them; without it, the fold holds only what the results say. Kept for the session with a copy of the file.
  // Its note is in note.txt beside it (in status.json for the runs made before), changed here as in Follow when the
  // field is left, with oracle serve (oracle/serve.py, note_run).
  let runInfo = null, statusText = '', runOpen = false, noteText = null, notePending = false;
  const RUN_KEY = 'oracle-analyse-status', NOTE_KEY = 'oracle-analyse-note';
  // not while the note is being written: once it is left
  const rerender = () => { if (!S) return; if (document.activeElement && document.activeElement.id === 'run-note') notePending = true; else renderFile(); };
  const keepText = (key, t) => { try { if (t != null) sessionStorage.setItem(key, t); else sessionStorage.removeItem(key); } catch (e) { /* private mode */ } };
  function setRun(t, keep) {
    statusText = t || '';
    try { runInfo = t ? OracleRun.cleanStatus(JSON.parse(t)) : null; } catch (e) { runInfo = null; }
    if (keep) keepText(RUN_KEY, runInfo ? t : null);
    rerender();
  }
  function setNote(t, keep) { noteText = t; if (keep) keepText(NOTE_KEY, t); rerender(); }
  const runNote = () => (noteText != null ? noteText.trim() : runInfo && runInfo.note ? runInfo.note : '');
  const noteEditable = () => !!(Oracle.served && S && S.filePath && runInfo);
  function noteField() {
    const n = runNote();
    if (noteEditable()) return `<div class="note-row"><h4>Note</h4><textarea id="run-note" rows="2" aria-label="Note">${esc(n)}</textarea></div>`;
    return n ? `<div class="note-row"><h4>Note</h4><p class="run-note-ro">${esc(n)}</p></div>` : '';
  }
  const runFold = (fit) => `<details class="keep run-facts" id="run-facts"${runOpen ? ' open' : ''}><summary><span>${runInfo ? 'The parameters of the run' : 'The fit'}</span>${CHEV}</summary>
        <div class="keep-body">${runInfo ? noteField() : ''}
          <div>${runInfo && runInfo.setup.method ? `<h4>The model</h4>${OracleRun.modelKv(runInfo, runInfo.ptyp)}` : `<dl class="kv">${fit}</dl>`}</div>
          ${runInfo ? `<div><h4>The fit</h4><dl class="kv">${fit}</dl><h4>The run</h4>${OracleRun.runKv(runInfo)}</div>` : ''}</div></details>`;
  function renderFile() {
    const I = S.info, types = [['astrometrie', 'Relative astrometry', DATA.rel.length], ['vitesses', 'Radial velocities', DATA.rv.length + DATA.rvp.length], ['gaia', 'Gaia', DATA.gaia.length]].filter((t) => t[2]);
    const c = S.cols.chi2; let mn = Infinity; for (const v of c) if (v < mn) mn = v;
    const opts = SIZES.filter((x) => x < I.NbOrbits).concat([I.NbOrbits]);
    // what the results say; the companions, the measurements and the variables are in the model when the run is there
    const row = (k, v, u) => `<dt>${k}</dt><dd>${v}${u ? ` <span class="muted">${u}</span>` : ''}</dd>`;
    const rows = [runInfo ? '' : row(NB > 1 ? 'Companions' : 'Companion', NB),
      runInfo ? '' : HAS_HEAD ? row('Measurements', NDATA) : row('Measurements', '–', 'no header, lengths in au'),
      row('χ² best', fx(Math.min(mn, val('best', 'chi2')), 1)), row('χ² median', fx(stats(c, null).med, 1)),
      HAS_DIST ? row('Distance', fx(has('plx') ? 1000 / stats(S.cols.plx, null).med : I.distPc, 2), 'pc') : '',
      runInfo ? '' : row('Variables', I.universal ? 'universal' : 'classical')];
    const pill = (on, attr, label) => `<button type="button" class="pill${on ? ' on' : ''}" ${attr}>${label}</button>`;
    const n0 = S.n0, both = I.foldAngles && st.branch === 'both';
    const sum = (n0 >= I.NbOrbits ? `Uses all <b>${thousands(I.NbOrbits)}</b> orbits` : `Uses <b>${thousands(n0)}</b> of ${thousands(I.NbOrbits)} orbits, drawn at random`)
      + (I.foldAngles ? `, ${both ? 'each on both branches of (Ω, ω)' : st.branch === 'other' ? 'with (Ω + 180°, ω + 180°)' : 'with (Ω, ω)'}` : '');
    $('file').innerHTML = `<div class="file-name"><span class="nm">${DOC}<span${S.filePath ? ` title="${esc(S.filePath)}"` : ''}>${esc(S.dir ? `${S.dir}/${S.fileName}` : S.fileName)}</span></span>
        <span class="types" title="${types.map((t) => `${t[1]}: ${t[2]}`).join(', ')}">${types.map((t) => ICON(t[0])).join('')}</span></div>
      ${(() => { const msg = // the provisional results of a run under way (results_partial.dat.gz, M017), opened from Follow with Analyze so far
        // and the traces opened themselves, with the step of the run (status.json, with oracle serve), else what the file says
        /_partial\.dat(\.gz)?$/.test(S.fileName) ? `<p class="msg warn">${ICON('attention')}<span>Provisional results${ended() ? stepOf() : ''}, ${collecting() ? 'the orbits kept so far' : 'the last positions of the chains'}${ended() ? '' : stepOf()}.${Oracle.served && !ended() ? ' Read again as the run goes on.' : ''}</span></p>`
        : I.trace ? `<p class="msg warn">${ICON('attention')}<span>Traces of the ${I.trace.nch} chains${stepOf()}. Their positions, not a sample of the posterior.</span></p>` : ''; return msg ? `<div class="file-body">${msg}</div>` : ''; })()}
      ${runFold(rows.join(''))}
      <details class="keep" id="keep"${keepOpen ? ' open' : ''}><summary><span>${sum}</span>${CHEV}</summary>
        <div class="keep-body">
          <div class="keep-row"><span>Orbits</span><div class="pills">${opts.map((x) => pill(x === n0, `data-n="${x}"`, x === I.NbOrbits ? `all ${thousands(x)}` : thousands(x))).join('')}</div></div>
          ${I.foldAngles ? `<div class="keep-row"><span>Branch</span><div class="pills">${[['one', '(Ω, ω)'], ['other', '(Ω + 180°, ω + 180°)'], ['both', 'Both']].map(([v, t]) => pill(st.branch === v, `data-branch="${v}"`, t)).join('')}</div></div>` : ''}
        </div></details>`;
    $('keep').addEventListener('toggle', () => { keepOpen = $('keep').open; });
    $('run-facts').addEventListener('toggle', () => { runOpen = $('run-facts').open; });
    const nf = $('run-note');
    if (nf) {
      nf.addEventListener('change', async () => {
        const v = nf.value.trim(), path = S.filePath.replace(/\/[^/]*$/, '');
        try { await Oracle.api('api/note', { method: 'POST', body: JSON.stringify({ path, note: v }) }); noteText = v ? `${v}\n` : ''; }
        catch (e) { showError(e.message); }
      });
      nf.addEventListener('blur', () => { if (notePending) { notePending = false; setTimeout(renderFile); } });
    }
    $('file').querySelectorAll('[data-n]').forEach((b) => b.addEventListener('click', () => { if (+b.dataset.n === S.n0) return; st.n = +b.dataset.n; save(); requestSample(st.n); }));
    $('file').querySelectorAll('[data-branch]').forEach((b) => b.addEventListener('click', () => { if (st.branch === b.dataset.branch) return; st.branch = b.dataset.branch; save(); build(S.info, S.flat, S.n0); }));
  }

  // ---- the orbits, to work on elsewhere ----
  // A CSV (gzip when the browser can): one row per orbit, then the best fit and the starting solution (column kind: best, lm); every
  // quantity of the page (parameters on the branch shown, derived ones, the user's) with its unit in its name. From All
  // orbits: every orbit analyzed, and one column per family with conditions, its weight (0 or 1, or the weight of a
  // measurement). From a family: its orbits only, and their weight.
  const colName = (k) => { const u = (Q[k].unit || '').replace('°', 'deg').replace(/[^A-Za-z0-9]+/g, ''); return u ? `${k}_${u}` : k; };
  async function downloadOrbits(b, which) {
    b.disabled = true;
    try {
      const keys = GROUPS().flatMap(keysOf), one = which === 'all' ? null : famWeights(which);
      const fams = which === 'all' ? st.families.map((f, i) => [i, famWeights(i)]).filter(([, w]) => w) : one ? [[which, one]] : [];
      const tag = (i) => (which === 'all' ? `family_${'ABC'[i]}` : 'weight');
      const num = (v) => (Number.isFinite(v) ? String(+v.toPrecision(10)) : '');
      const head = ['kind', ...keys.map(colName), ...fams.map(([i]) => tag(i))].join(',') + '\n';
      const gz = typeof CompressionStream === 'function', enc = new TextEncoder();
      const parts = [head];
      const flush = async (w) => { if (w) { await w.write(enc.encode(parts.join(''))); parts.length = 0; } };
      let cs = null, writer = null, out = null;
      if (gz) { cs = new CompressionStream('gzip'); writer = cs.writable.getWriter(); out = new Response(cs.readable).blob(); }
      const cols = keys.map((k) => Q[k].arr);
      for (let n = 0; n < N; n++) {
        if (one && !(one[n] > 0)) continue;                             // a family: its orbits only
        let line = 'orbit';
        for (const a of cols) line += ',' + num(a[n]);
        for (const [, w] of fams) line += ',' + num(w[n]);
        parts.push(line + '\n');
        if (gz && parts.length >= 5000) await flush(writer);
      }
      for (const kind of ['best', 'lm']) parts.push([kind, ...keys.map((k) => num(Q[k].at(kind))), ...fams.map(() => '')].join(',') + '\n');
      let blob;
      if (gz) { await flush(writer); await writer.close(); blob = await out; } else blob = new Blob(parts, { type: 'text/csv' });
      const a = document.createElement('a'), base = S.fileName.replace(/\.dat(\.gz)?$/, '');
      a.href = URL.createObjectURL(blob); a.download = `${base}_${which === 'all' ? 'orbits' : `family_${'ABC'[which]}`}.csv${gz ? '.gz' : ''}`;
      document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000);
      b.title = `Downloaded, ${Oracle.formatBytes(blob.size)}`;
    } catch (e) { b.title = e.message || String(e); }
    b.disabled = false;
  }

  // ---- the selection ----
  const condHtml = (c) => (c.type === 'range' ? (c.lo == null ? `${qHtml(c.q)} &lt; ${fmtG(c.hi)}` : c.hi == null ? `${qHtml(c.q)} ≥ ${fmtG(c.lo)}` : `${qHtml(c.q)} ${fmtG(c.lo)} – ${fmtG(c.hi)}`) : c.type === 'lasso' ? `drawn on ${qHtml(c.qx)}, ${qHtml(c.qy)}`
    : c.type === 'measure' ? `${qHtml(c.q)} measured ${fmtG(c.mu)} ± ${fmtG(c.sigma)}` : c.type === 'chi2' ? `weight by <code>${esc(c.expr)}</code>` : `<code>${esc(c.expr)}</code>`);
  // bound and unbound orbits apart: the first orbit whose e lies on both sides of 1 (each with 1% of the orbits at
  // least) is offered as two families, e < 1 and e ≥ 1, the same orbits for every quantity
  function e1Orbit() {
    for (let j = 1; j <= NB; j++) {
      const e = S.cols['e' + j]; if (!e || !Q['e' + j]) continue;
      let u = 0; for (let k = 0; k < N; k++) if (e[k] >= 1) u++;
      if (u >= .01 * N && u <= .99 * N) return j;
    }
    return 0;
  }
  const isE1 = (c) => c.type === 'range' && /^e\d$/.test(c.q) && (c.lo === 1 || c.hi === 1) && c.on !== false;
  const e1Split = () => chosen().some((f) => st.families[f].conds.some(isE1));
  function splitE1(j) {
    const q = 'e' + j;
    st.families = st.families.concat({ conds: [{ type: 'range', q, lo: null, hi: 1, on: true }] }, { conds: [{ type: 'range', q, lo: 1, hi: null, on: true }] });
    st.on = [st.families.length - 2, st.families.length - 1]; st.active = st.families.length - 1; st.allOn = false;
    save(); refresh();
  }
  function renderSel() {
    if (condCache.size > 300) condCache.clear();
    const F = st.families, any = F.length > 0, multi = any;            // the families made
    const on = chosen();
    let h = `<div class="sel-top"><h2 class="box-title">Selection</h2></div>`;
    h += `<div class="fam fam-all${st.allOn || !on.length ? ' on' : ''}" style="--fc:${ALL_FAM.color}" data-pick="all" role="button" tabindex="0" aria-pressed="${!!st.allOn}">
        <div class="fam-head"><span class="fam-name">All orbits</span><span class="fam-acts"><button class="btn fam-btn" type="button" data-dl="all" title="Download every orbit, with the weight of each family, with all the quantities of this page, to work on elsewhere" aria-label="Download all orbits"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M12 4v11M7 10l5 5 5-5M5 19.5h14"/></svg></button></span></div>
        <div class="fam-count"><b>${thousands(N)}</b> orbits</div></div>`;
    const PLUS = '<button class="btn add" type="button" id="addf" title="Add a family of conditions" aria-label="Add a family"><svg viewBox="0 0 16 16" aria-hidden="true"><path d="M8 3.5 V12.5 M3.5 8 H12.5"/></svg></button>';
    // bound and unbound orbits found: said as the quick fit of Prepare says its news, with the offer of two families
    let SPLIT = '';
    const j1 = e1Orbit();
    if (j1 && F.length <= 1 && !F.some((f) => f.conds.some(isE1))) {
      const e = S.cols['e' + j1]; let u = 0; for (let k = 0; k < N; k++) if (e[k] >= 1) u++;
      SPLIT = `<p class="msg sel-split">${ICON('info')}<span>Bound (${pcts([N - u, u], true)[0]}%) and unbound (${pcts([N - u, u], true)[1]}%) orbits found for ${NB > 1 ? `orbit ${j1}` : 'the orbit'}. <button type="button" class="linkish" id="split-e1">Select them</button></span></p>`;
    }
    // the families that share every orbit between them (none soft, none twice): percentages that add up to 100
    const famN = F.map((f, i) => counts(famWeights(i)).n);
    const split = any && F.length > 1 && F.every((f, i) => !famSoft(i)) && famN.reduce((a, b) => a + b, 0) === N
      && (() => { const ws = F.map((f, i) => famWeights(i)); for (let k = 0; k < N; k++) if (ws.filter((w) => !w || w[k] > 0).length !== 1) return false; return true; })();
    const famPct = split ? pcts(famN, true) : famN.map(pct);
    if (!any) h += `<div class="sel-empty">${PLUS}<span>Select on a plot, or add a family.</span></div>`;
    else h += F.map((f, i) => {
      const w = famWeights(i), c = counts(w), soft = famSoft(i);
      return `<div class="fam${on.includes(i) ? ' on' : ''}" style="--fc:${famColor(i)}"${multi ? ` data-pick="${i}" role="button" tabindex="0" aria-pressed="${on.includes(i)}"` : ''}>
        <div class="fam-head"><span class="fam-name">Family ${'ABC'[i]}</span><span class="fam-acts">${c.n ? `<button class="btn fam-btn" type="button" data-dl="${i}" title="Download the orbits of this family, with all the quantities of this page, to work on elsewhere" aria-label="Download this family"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M12 4v11M7 10l5 5 5-5M5 19.5h14"/></svg></button>` : ''}<button class="btn fam-btn fam-del" type="button" data-rmf="${i}" title="Remove this family" aria-label="Remove this family">✕</button></span></div>
        <div class="chips">${f.conds.map((cd, ci) => `${ci ? `<button type="button" class="join-word" data-op="${i}.${ci}" title="And or or: click to switch (and goes before or)">${cd.op === 'or' ? 'or' : 'and'}</button>` : ''}<span class="chip${cd.on === false ? ' off' : ''}${SOFT(cd) ? ' soft' : ''}" data-chip="${i}.${ci}" role="button" tabindex="0" title="Click to change or turn off"><span>${condHtml(cd)}${cd.on === false ? ' <i>off</i>' : ''}</span><span class="x" data-rm="${i}.${ci}" title="Remove"><svg viewBox="0 0 10 10" aria-hidden="true"><path d="M2.5 2.5 L7.5 7.5 M7.5 2.5 L2.5 7.5"/></svg></span></span>`).join('')}</div>
        <div class="chips-add"><button type="button" class="chip add" data-addc="${i}">+ Condition</button></div>
        <div class="fam-count"><b>${thousands(c.n)}</b> orbits (${famPct[i]}%)${soft ? `<span class="eff">${thousands(Math.round(c.eff))} effective</span>` : ''}</div></div>`;
    }).join('');
    if (any) h += `<div class="sel-foot">${F.length < 3 ? PLUS : ''}<button type="button" class="linkish push" id="clear">Clear</button></div>`;
    h += SPLIT;
    $('sel').innerHTML = h;
    const E = $('sel');
    E.querySelectorAll('[data-dl]').forEach((b) => b.addEventListener('click', () => downloadOrbits(b, b.dataset.dl === 'all' ? 'all' : +b.dataset.dl)));
    // a click on a family, outside its conditions and buttons, chooses it or not; new conditions go to the last chosen
    const pick = (i) => { if (i === 'all') { st.allOn = !st.allOn; save(); refresh(); return; } if (st.on.includes(i)) st.on = st.on.filter((x) => x !== i); else { st.on = st.on.concat(i); st.active = i; } save(); refresh(); };
    E.querySelectorAll('[data-pick]').forEach((d) => {
      const which = () => (d.dataset.pick === 'all' ? 'all' : +d.dataset.pick);
      d.addEventListener('click', (e) => { if (e.target.closest('.chip, button')) return; pick(which()); });
      d.addEventListener('keydown', (e) => { if ((e.key === 'Enter' || e.key === ' ') && e.target === d) { e.preventDefault(); pick(which()); } });
    });
    E.querySelectorAll('[data-op]').forEach((b) => b.addEventListener('click', () => { const [f, c] = b.dataset.op.split('.').map(Number), cd = st.families[f].conds[c]; cd.op = cd.op === 'or' ? 'and' : 'or'; save(); refresh(); }));
    E.querySelectorAll('[data-addc]').forEach((b) => b.addEventListener('click', () => { const i = +b.dataset.addc; st.active = i; if (!st.on.includes(i)) st.on = st.on.concat(i); openCond(i, null); }));
    E.querySelectorAll('[data-chip]').forEach((b) => { const open = (e) => { if (e.target.closest('[data-rm]')) return; const [f, c] = b.dataset.chip.split('.').map(Number); openCond(f, c); }; b.addEventListener('click', open); b.addEventListener('keydown', (e) => { if (e.key === 'Enter') open(e); }); });
    E.querySelectorAll('[data-rm]').forEach((b) => b.addEventListener('click', () => { const [f, c] = b.dataset.rm.split('.').map(Number); st.families[f].conds.splice(c, 1); save(); refresh(); }));
    E.querySelectorAll('[data-rmf]').forEach((b) => b.addEventListener('click', () => {
      const i = +b.dataset.rmf;
      if (st.families.length === 1) { st.families = []; st.on = []; st.active = 0; save(); refresh(); return; }   // the last one: no family left
      st.families.splice(i, 1);
      st.on = st.on.filter((x) => x !== i).map((x) => (x > i ? x - 1 : x));
      st.active = Math.max(0, Math.min(st.active > i ? st.active - 1 : st.active, st.families.length - 1));
      save(); refresh();
    }));
    const sp = $('split-e1'); if (sp) sp.addEventListener('click', () => splitE1(j1));
    const af = $('addf'); if (af) af.addEventListener('click', () => { st.families.push({ conds: [] }); st.active = st.families.length - 1; st.on = st.on.concat(st.active); save(); refresh(); });
    const cl = $('clear'); if (cl) cl.addEventListener('click', () => $('dlg-clear').showModal());   // asked first: every family and condition goes
  }
  // a condition drawn on a plot goes to the family where the last one went, which is then chosen
  // a first selection makes a family
  const target = () => { if (!st.families.length) { st.families.push({ conds: [] }); st.active = 0; } if (!st.families[st.active]) st.active = 0; if (!st.on.includes(st.active)) st.on = st.on.concat(st.active); return st.families[st.active]; };
  $('dc-go').addEventListener('click', () => { st.families = []; st.active = 0; st.on = []; st.allOn = true; save(); $('dlg-clear').close(); refresh(); });
  $('dlg-clear').addEventListener('click', (e) => { if (e.target === $('dlg-clear')) $('dlg-clear').close(); });
  function addRange(q, lo, hi) {
    const f = target(), r = (v) => +v.toPrecision(4);
    f.conds.push({ type: 'range', q, lo: r(lo), hi: r(hi), on: true });   // a new one each time: several may bear on one quantity
    save(); refresh();
  }
  function addLasso(qx, qy, pts) {
    const f = target();
    f.conds.push({ type: 'lasso', qx, qy, poly: pts.filter((_, n) => n % 2 === 0).map(([x, y]) => [+x.toPrecision(6), +y.toPrecision(6)]), on: true });
    save(); refresh();
  }

  // the names a formula can use, as buttons that write them at the cursor
  const FML_HELP = 'Angles in degrees. Each line but the last names a step with <code>=</code>, and <code>#</code> starts a comment.';
  const insList = (extra = [], skip = null) => {
    const tip = (k) => (Q[k] ? `${Q[k].name}${Q[k].unit ? ` (${Q[k].unit})` : ''}` : '');
    const grp = (label, items) => (items.length ? `<div class="ins-g"><span class="ins-l">${label}</span><div>${items.map(([t, title, shown]) => `<button type="button" data-ins="${esc(t)}"${title ? ` title="${esc(title)}"` : ''}>${shown || esc(t)}</button>`).join('')}</div></div>` : '');
    return `<div class="ins"><div class="ins-head">Click a name to write it in the formula.</div>${grp(NB > 1 ? 'Orbits' : 'Orbit', ORBVARS.map((v) => [`${v}[]`, tip(v + 1).replace(/, (bound orbits only \(\d+%\)|none bound)/, ''), v]))}
      ${NB > 1 ? grp('Orbit number', Array.from({ length: NB }, (_, j) => [String(j + 1), `Orbit ${j + 1}`])) : ''}
      ${grp('System', [...SYSVARS.map((k) => [k, tip(k)]), ...(HAS_DIST && !SYSVARS.includes('plx') ? [['plx', 'Parallax of the header (mas)']] : []), ...(HAS_DIST && !Q.dist ? [['dist', 'Distance (pc)']] : [])])}
      ${grp('Derived', [...new Map(Object.keys(Q).filter((k) => Q[k].formula && Q[k].group !== 'Added').map((k) => { const m = /^([A-Za-z]+)(\d)$/.exec(k); return m ? [m[1], [`${m[1]}[]`, tip(k), m[1]]] : [k, [k, tip(k)]]; })).values()])}
      ${grp('Added', st.user.filter((u) => u.key !== skip && Q[u.key]).map((u) => [u.name, tip(u.key), lab.html(nameParts(u.name))]))}
      ${grp('Functions', ['if(', 'cos(', 'tan(', 'asin(', 'acos(', 'atan2(', 'sqrt(', 'exp(', 'log(', 'log10(', 'abs(', 'min(', 'max('].map((t) => [t + ')', t === 'if(' ? 'if(condition, value if true, value if false)' : '', t.slice(0, -1)]))}
      ${grp('Constants<span class="unit">SI</span>', Object.keys(CONST).map((k) => [k, k === 'nan' ? 'Not a number: the orbit is left out of this quantity' : '']))}
      ${extra.length ? grp('Operators', extra.map((t) => [t, ''])) : ''}</div>`;
  };
  const insWire = (form, inp, live) => form.querySelectorAll('[data-ins]').forEach((b) => b.addEventListener('click', () => { const s = inp.selectionStart ?? inp.value.length, t = ['and', 'or', 'not', '? :', '=='].includes(b.dataset.ins) ? ` ${b.dataset.ins} ` : b.dataset.ins; inp.value = inp.value.slice(0, s) + t + inp.value.slice(inp.selectionEnd ?? s); inp.focus();
    const at = /(\[\]|\(\))$/.test(t) ? s + t.length - 1 : s + t.length; inp.setSelectionRange(at, at); live(); }));   // P[] and sin(): the cursor between the brackets

  // ---- pop-up: a condition (interval, measurement, formula) ----
  function openCond(fi, ci) {
    const D = $('dlg-cond'), form = $('dc-form'), old = ci === null ? null : st.families[fi].conds[ci];
    let kind = old ? (old.type === 'chi2' ? 'formula' : old.type) : 'range';
    let fmode = old && old.type === 'chi2' ? 'chi2' : 'bool';
    let q = old && old.q ? old.q : (st.tab === 'hist' && Q[st.hist.q] ? st.hist.q : qDef('e1'));
    const draw = () => {
      if (!Q[q]) q = qDef('e1');
      const s = stats(Q[q].arr, null);
      const same = old && old.q === q;
      form.innerHTML = `<h2 class="box-title" id="dc-title">${old ? 'Condition' : 'New condition'}, family ${'ABC'[fi]}</h2>
        ${old && kind === 'lasso' ? `<p>Orbits inside the outline drawn on ${qHtml(old.qx)} and ${qHtml(old.qy)} (${old.poly.length} points). Draw it again on the plot to change it.</p>`
        : `${old ? '' : `<div class="tabs sub cond-kinds">${[['range', 'Interval'], ['measure', 'Measurement'], ['formula', 'Formula']].map(([v, t]) => `<button type="button" class="tab${v === kind ? ' on' : ''}" data-kind="${v}">${t}</button>`).join('')}</div>`}
        <p class="cond-desc">${kind === 'range' ? `Keeps the orbits whose value lies between the two ends. An end left empty is open${Q[q].period ? ', and on an angle a first end above the second goes round through 0°' : ''}.`
          : kind === 'measure' ? 'Weighs each orbit by its agreement with a value measured elsewhere, with a Gaussian weight of this value and its error.'
            : 'Selects the orbits with a formula written on the parameters of the run.'}</p>
        ${kind === 'range' ? `${field('Quantity', '', qSelect('', q, 'id="dc-q"'), qInfo(q))}
          ${field('Interval', esc(Q[q].unit), `<div class="range"><input type="text" inputmode="decimal" id="dc-lo" value="${same && old.type === 'range' ? (old.lo ?? '') : +s.min.toPrecision(6)}" class="${same ? '' : 'auto'}"><span>–</span><input type="text" inputmode="decimal" id="dc-hi" value="${same && old.type === 'range' ? (old.hi ?? '') : +s.max.toPrecision(6)}" class="${same ? '' : 'auto'}"></div>`)}`
        : kind === 'measure' ? `${field('Quantity', '', qSelect('', q, 'id="dc-q"'), qInfo(q))}
          ${field('Measured', esc(Q[q].unit), `<div class="range"><input type="text" inputmode="decimal" id="dc-mu" value="${same && old.type === 'measure' ? old.mu : ''}" aria-label="Value"><span>±</span><input type="text" inputmode="decimal" id="dc-sig" value="${same && old.type === 'measure' ? old.sigma : ''}" aria-label="Error"></div>`)}`
        : `${field('Type', '', `<select id="dc-fm">${[['bool', 'True or false'], ['chi2', 'χ²']].map(([v, t]) => `<option value="${v}"${v === fmode ? ' selected' : ''}>${t}</option>`).join('')}</select>`)}
          <p class="cond-desc">${fmode === 'bool' ? 'Keeps the orbits where the formula is true.' : 'Weighs each orbit by exp(−χ²/2), with the χ² given by the formula.'}</p>
          ${field(fmode === 'bool' ? 'Keep where' : 'χ² =', '', `<textarea id="dc-expr" class="fml" rows="2" spellcheck="false">${esc(old && old.expr ? old.expr : '')}</textarea>`, FML_HELP)}
          ${insList(fmode === 'bool' ? ['<', '≤', '>', '≥', '==', 'and', 'or', 'not'] : ['^'])}`}`}
        <p class="count" id="dc-count"></p>
        ${old ? `<div class="checks" style="margin:0 0 14px"><label><input type="checkbox" id="dc-on"${old.on !== false ? ' checked' : ''}> Use this condition</label></div>` : ''}
        <div class="dialog-actions"><button class="btn" value="cancel" autofocus>Cancel</button><button type="button" class="btn primary" id="dc-ok">${old ? 'Save' : 'Add'}</button></div>`;
      form.querySelectorAll('[data-kind]').forEach((b) => b.addEventListener('click', () => { kind = b.dataset.kind; draw(); }));
      const fms = form.querySelector('#dc-fm'); if (fms) fms.addEventListener('change', () => { fmode = fms.value; const ex = form.querySelector('#dc-expr').value; draw(); form.querySelector('#dc-expr').value = ex; live(); });
      const ex_ = form.querySelector('#dc-expr'); if (ex_) insWire(form, ex_, live);
      const qsel = form.querySelector('#dc-q'); if (qsel) qsel.addEventListener('change', () => { const v = qsel.value; qsel.value = q;
        if (v === '__manage') openDerived(draw, (k) => { q = k; draw(); }); else { q = v; draw(); } });
      ['#dc-lo', '#dc-hi', '#dc-expr', '#dc-mu', '#dc-sig'].forEach((id) => { const x = form.querySelector(id); if (x) x.addEventListener('input', () => { x.classList.remove('auto'); live(); }); });
      form.querySelector('#dc-ok').addEventListener('click', ok);
      live();
    };
    const build = () => {
      if (old && kind === 'lasso') return Object.assign({}, old);
      const v = (id) => parseFloat((form.querySelector(id) || {}).value);
      if (kind === 'range') { const lo = v('#dc-lo'), hi = v('#dc-hi'), q = form.querySelector('#dc-q').value;
        if (!Number.isFinite(lo) && !Number.isFinite(hi)) throw new Error('Give at least one end of the interval.');   // one end only: open on the other side
        if (hi < lo && !Q[q].period) throw new Error('The second end is below the first.');
        return { type: 'range', q, lo: Number.isFinite(lo) ? lo : null, hi: Number.isFinite(hi) ? hi : null, on: true }; }
      if (kind === 'measure') { const mu = v('#dc-mu'), sigma = v('#dc-sig');
        if (!Number.isFinite(mu)) throw new Error('Give the measured value.'); if (!(sigma > 0)) throw new Error('Give an error above 0.');
        return { type: 'measure', q: form.querySelector('#dc-q').value, mu, sigma, on: true }; }
      const ex = form.querySelector('#dc-expr').value.trim(); compile(ex); return { type: fmode === 'chi2' ? 'chi2' : 'formula', expr: ex, on: true };
    };
    const live = () => { const el = form.querySelector('#dc-count'); try { const c = build(), w = condWeights(c), k = counts(w);
      el.className = 'count ok'; el.innerHTML = `${ICON('valide')}<span>${SOFT(c) ? `Effective number of orbits ${thousands(Math.round(k.eff))} of ${thousands(N)} (${pct(k.eff)}%) with these weights.` : `${thousands(k.n)} orbits of ${thousands(N)} (${pct(k.n)}%) pass this condition.`}</span>`; }
      catch (e) { el.className = 'count err'; el.innerHTML = `${ICON('invalide')}<span>${esc(e.message)}</span>`; } };
    const ok = () => { let c; try { c = build(); } catch (e) { live(); return; } const on = form.querySelector('#dc-on'); if (on) c.on = on.checked; if (old) st.families[fi].conds[ci] = c; else st.families[fi].conds.push(c); save(); D.close(); refresh(); };
    draw(); D.showModal();
    D.onclick = (e) => { if (e.target === D) D.close(); };
  }

  // ---- pop-up: an added formula (new, or edited when editKey is given) ----
  const tokRe = (nm) => new RegExp(`(^|[^A-Za-z0-9_])${nm}(?![A-Za-z0-9_]|\\s*\\[)`, 'g');
  const mentions = (expr, nm) => tokRe(idOf(nm)).test(String(expr || '').split(nm).join(idOf(nm)));
  function openQuantity(editKey, onDone) {
    const D = $('dlg-q'), form = $('dq-form'), old = editKey ? st.user.find((u) => u.key === editKey) : null;
    const defName = old ? old.name : '';
    form.innerHTML = `<h2 class="box-title" id="dq-title">${old ? 'Formula' : 'New formula'}</h2>
      <p class="cond-desc">A quantity computed for each orbit from the parameters of the run, to plot or select on like the others.</p>
      ${field('Name', '', `<input type="text" id="dq-name" value="${esc(defName)}" spellcheck="false">`, 'What follows the underscore is a subscript.')}
      ${field('Description', '<span class="opt">optional</span>', `<input type="text" id="dq-d" spellcheck="false" value="${esc(old ? old.desc || '' : '')}">`)}
      ${field('Formula', '', `<textarea id="dq-f" class="fml" rows="3" spellcheck="false">${esc(old ? old.formula : '')}</textarea>`, FML_HELP)}
      ${insList(['^', '<', '≤', '>', '≥', '==', 'and', 'or'], editKey)}
      ${field('Unit', '<span class="opt">optional</span>', `<input type="text" id="dq-u" spellcheck="false" value="${esc(old ? old.unit : '')}">`)}
      <p class="count" id="dq-count"></p>
      <div class="dialog-actions"><button class="btn" value="cancel" autofocus>Cancel</button><button type="button" class="btn primary" id="dq-ok">${old ? 'Save' : 'Add'}</button></div>`;
    const fx2 = form.querySelector('#dq-f'), nm = form.querySelector('#dq-name');
    const check = () => {
      const name = nm.value.trim();
      if (!name) throw new Error('Give a name.');
      if (!NAME_RE.test(name)) throw new Error('A name starts with a letter and holds letters and digits, with one underscore at most, and commas after it.');
      if (ORBVARS.includes(name) || SYSVARS.includes(name) || FN[name] || CONST[name] !== undefined || ['and', 'or', 'not', 'plx', 'dist'].includes(name) || derivedKey(idOf(name))) throw new Error(`“${name}” is already a name of Oracle.`);
      if (st.user.some((u) => idOf(u.name) === idOf(name) && u.key !== editKey)) throw new Error(`“${name}” is already the name of a formula.`);
      if (old && mentions(fx2.value, old.name)) throw new Error('The formula calls the quantity itself.');
      return name;
    };
    const live = () => { const el = form.querySelector('#dq-count'); try { check(); const a = compile(fx2.value).evalAll(), bad = Array.from(a).filter((v) => !Number.isFinite(v)).length;
      el.className = 'count ok'; el.innerHTML = `${ICON('valide')}<span>The formula is valid${bad ? `, but not defined for ${thousands(bad)} orbits` : ''}.</span>`; return true; }
      catch (e) { el.className = 'count err'; el.innerHTML = fx2.value.trim() ? `${ICON('invalide')}<span>${esc(e.message)}</span>` : ''; return false; } };
    fx2.addEventListener('input', live); nm.addEventListener('input', live);
    insWire(form, fx2, live);
    form.querySelector('#dq-ok').addEventListener('click', () => {
      if (!live()) return;
      const name = check(), unit = form.querySelector('#dq-u').value.trim(), formula = fx2.value.trim(), desc = form.querySelector('#dq-d').value.trim();
      let key;
      if (old) {
        key = old.key;
        if (name !== old.name) {                                         // the formulas that call the old name follow it
          const swap = (ex) => ex.split(old.name).join(idOf(old.name)).replace(tokRe(idOf(old.name)), (m, pre) => pre + name);
          st.user.forEach((u) => { if (u !== old) u.formula = swap(u.formula); });
          st.families.forEach((f) => f.conds.forEach((c) => { if (c.expr) c.expr = swap(c.expr); }));
        }
        Object.assign(old, { name, unit, formula, desc });
      } else {
        key = 'u' + Date.now().toString(36);
        st.user.push({ key, name, unit, formula, desc });
      }
      buildQuantities(); persistFormulas(true); D.close();
      if (onDone) onDone(key); else all();
    });
    D.showModal(); D.onclick = (e) => { if (e.target === D) D.close(); };
  }
  // what goes with an added formula: the added ones that call it, step by step, and the formula conditions that call one of them
  function dependents(key) {
    const out = new Set([key]); let grew = true;
    const nameOf = (k) => st.user.find((u) => u.key === k).name;
    while (grew) { grew = false; for (const u of st.user) if (!out.has(u.key) && [...out].some((o) => mentions(u.formula, nameOf(o)))) { out.add(u.key); grew = true; } }
    return { keys: out, uses: (ex) => [...out].some((o) => mentions(ex, nameOf(o))) };
  }
  function removeQ(key) {
    const dep = dependents(key);
    st.user = st.user.filter((u) => !dep.keys.has(u.key)); dep.keys.forEach((k) => delete Q[k]); persistFormulas(true);
    st.families.forEach((f) => { f.conds = f.conds.filter((c) => !dep.keys.has(c.q) && !dep.keys.has(c.qx) && !dep.keys.has(c.qy) && !(c.expr && dep.uses(c.expr))); });
    if (st.corner.vars) st.corner.vars = st.corner.vars.filter((k) => !dep.keys.has(k));
    ['hist.q', 'h2.x', 'h2.y', 'time.what'].forEach((p) => { if (dep.keys.has(get(p))) set(p, null); });
    save(); all();
  }
  // ---- pop-up: the formulas, Oracle's (fixed) and the added ones (to edit or remove) ----
  function openDerived(onClose, onNew) {
    const D = $('dlg-uq'), form = $('du-form');
    const draw = () => {
      const PLUS = '<button class="btn add" type="button" id="du-new" title="New formula" aria-label="New formula"><svg viewBox="0 0 16 16" aria-hidden="true"><path d="M8 3.5 V12.5 M3.5 8 H12.5"/></svg></button>';
      const line = (sym, unit, desc, formula) => `<span class="uq-name">${sym}${unit ? `<span class="unit">${esc(unit)}</span>` : ''}</span><span class="uq-txt"><span class="uq-d">${esc(desc || '')}</span><code class="uq-f">${esc(fmlLines(formula).join(' ; '))}</code></span>`;
      const added = st.user.map((u) => {
        const here = !!Q[u.key], dep = dependents(u.key), more = [...dep.keys].filter((x) => x !== u.key).map((x) => st.user.find((y) => y.key === x).name);
        const nc = st.families.reduce((a, f) => a + f.conds.filter((c) => c.expr && dep.uses(c.expr)).length, 0), also = [...more, ...(nc ? [`${nc} condition${nc > 1 ? 's' : ''}`] : [])];
        return `<div class="uq${here ? '' : ' off'}" data-edit="${u.key}" tabindex="0" role="button"${here ? '' : ' title="Not defined for this run"'}>${line(lab.html(nameParts(u.name)), u.unit, u.desc, u.formula)}
          <button class="btn fam-btn fam-del" type="button" data-rmq="${u.key}" title="Remove it${also.length ? `, with ${esc(also.join(', '))} calling it` : ''}" aria-label="Remove it">✕</button></div>`;
      }).join('');
      form.innerHTML = `<h2 class="box-title" id="du-title">Formulas</h2>
        <div class="uq-list">
          ${added}
          <div class="uq-foot">${PLUS}</div>
        </div>
        <div class="dialog-actions"><button class="btn" value="cancel" autofocus>Close</button></div>`;
      form.querySelectorAll('[data-rmq]').forEach((b) => b.addEventListener('click', (e) => { e.stopPropagation(); removeQ(b.dataset.rmq); draw(); }));
      form.querySelectorAll('[data-edit]').forEach((r) => { const go_ = () => openQuantity(r.dataset.edit, () => { all(); draw(); }); r.addEventListener('click', go_); r.addEventListener('keydown', (e) => { if (e.key === 'Enter') go_(); }); });
      form.querySelector('#du-new').addEventListener('click', () => openQuantity(null, (k) => { if (onNew) { D.close(); onNew(k); } else { all(); draw(); } }));
    };
    draw(); D.showModal();
    D.onclick = (e) => { if (e.target === D) D.close(); };
    D.onclose = () => { D.onclose = null; if (onClose) onClose(); };
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Loading
  // ---------------------------------------------------------------------------------------------------------------
  let worker = null, pendingInfo = null, fileName = '', filePath = '', fileDir = '';
  // the traces of the chains (traces.dat.gz, M074): read apart, in the order of the file, with the results of the same
  // run (beside them with oracle serve, or handed by Follow) or opened themselves
  let TR = null, trWorker = null, trToken = 0, trWanted = false;
  const isTraces = (name) => /(^|\/)traces\.dat(\.gz)?$/.test(String(name || ''));
  function loadTraces(file, token) {
    if (trWorker) trWorker.terminate();
    let info = null;
    trWorker = new Worker('assets/js/analyse-worker.js');
    trWorker.onmessage = (e) => {
      const m = e.data;
      if (token !== trToken) return;
      if (m.type === 'result') info = m.info;
      else if (m.type === 'sample' && info && info.trace && m.n === info.trace.nch * info.trace.nt) {
        TR = { info, flat: m.cols, n: m.n }; trWorker.terminate(); trWorker = null;
        if (!S) return;                                                 // built with the results, when they come
        traceQuantities(); TABS = TABS_ALL.concat(TR.Q ? [['trace', 'Traces']] : []);
        if (trWanted && TR.Q) { trWanted = false; go('trace'); } else { renderTabs(); if (st.tab === 'trace' && TR.Q) drawPlot(); }
      } else if (m.type === 'error' || m.type === 'sample') { trWorker.terminate(); trWorker = null; }   // not traces: no tab
    };
    trWorker.postMessage({ file, ordered: true });
  }
  // the quantities of the other tabs on the positions of the chains: the same construction on their columns
  function traceQuantities() {
    if (!TR || !TR.flat) return;
    const n = TR.n, cols = {};
    TR.info.names.forEach((nm, i) => { cols[nm] = TR.flat.slice(i * n, (i + 1) * n); });
    let lm = Object.assign({}, TR.info.lm);
    if (TOTAL_ONLY) [lm] = totalOnly(TR.info, cols, [lm]);
    if (TR.info.foldAngles) for (let j = 1; j <= NB; j++) {
      toBranch(cols, j, [lm]);
      if (st.branch === 'other' && cols['W' + j]) { flip(cols['W' + j], cols['w' + j], 0, n); lm['W' + j] = turn(lm['W' + j]); lm['w' + j] = turn(lm['w' + j]); }
    }
    const keep = { S, Q, N, BUILTIN };
    try { S = Object.assign({}, S, { cols, lm }); N = n; buildQuantities(); TR.Q = Q; } catch (e) { TR.Q = null; } finally { ({ S, Q, N, BUILTIN } = keep); }
  }
  function setStep(id, state, v) { const el = $(id); el.className = 'step-row ' + state; if (v !== undefined) el.querySelector('.val').textContent = v; }
  const showError = (m) => { $('progress').hidden = false; $('err').hidden = false; $('err').innerHTML = `${ICON('invalide')}<span>${esc(m)}</span>`; document.querySelectorAll('#progress .step-row.active').forEach((el) => { el.className = 'step-row failed'; }); };
  function requestSample(n) { if (worker) { setStep('st-analyse', 'active', `${thousands(Math.min(n, pendingInfo.NbOrbits))} orbits`); $('progress').hidden = false; worker.postMessage({ sample: n }); } }
  // The file open is kept for the session (as the form of Prepare): its path when oracle serve read it, else a copy in
  // IndexedDB, and opened again when the page is reloaded. A new session starts without it.
  // the system and the run the file belongs to, its two folders: from its path (oracle serve), else as Follow gave
  // them; a browser does not tell them for a file dropped or chosen alone
  const dirOf = (file) => file.dir || String(file.path || '').split('/').slice(0, -1).filter(Boolean).slice(-2).join('/');
  const OPEN_KEY = 'oracle-analyse-open';
  const idb = (mode, f) => new Promise((ok, ko) => {
    const rq = indexedDB.open('oracle-analyse', 1);
    rq.onupgradeneeded = () => rq.result.createObjectStore('files');
    rq.onerror = () => ko(rq.error);
    rq.onsuccess = () => { const tx = rq.result.transaction('files', mode), r = f(tx.objectStore('files')); tx.oncomplete = () => ok(r && r.result); tx.onerror = () => ko(tx.error); };
  });
  function remember(file) {
    const id = `${Date.now()}-${Math.random()}`;
    try {
      if (file.path) { sessionStorage.setItem(OPEN_KEY, JSON.stringify({ path: file.path })); return; }
      sessionStorage.setItem(OPEN_KEY, JSON.stringify({ idb: true, id, name: file.name, dir: dirOf(file) }));
      // the bytes, not the File: WebKit does not store a File in IndexedDB
      file.arrayBuffer().then((buf) => idb('readwrite', (os) => os.put({ id, buf }, 'last'))).catch(() => { try { sessionStorage.removeItem(OPEN_KEY); } catch (e) { /* */ } });
    } catch (e) { /* private mode: not kept */ }
  }
  async function reopen() {
    let m = null; try { m = JSON.parse(sessionStorage.getItem(OPEN_KEY)); } catch (e) { return false; }
    if (!m) return false;
    try {
      if (m.path) { await Oracle.ready; if (!Oracle.served) return false; openResults(await Oracle.readPath(m.path), true, false); return true; }
      const kept = await idb('readonly', (os) => os.get('last'));
      if (!kept || kept.id !== m.id) return false;                    // another tab kept another file since
      const buf = kept.buf;
      let t = null, n = null; try { t = sessionStorage.getItem(RUN_KEY); n = sessionStorage.getItem(NOTE_KEY); } catch (e) { /* */ }
      openResults(Object.assign(new File([buf], m.name), { dir: m.dir }), false, false, [t && new File([t], 'status.json'), n != null && new File([n], 'note.txt')].filter(Boolean)); return true;
    } catch (e) { return false; }
  }
  // another file starts from fresh settings, without families nor zooms; the added formulas are kept, they are the
  // user's. The same run read again (a reload of the page, or Follow giving its newer results) keeps them.
  const runOf = (path) => String(path || '').replace(/[^/]*$/, '');
  function freshFor(file) {
    let m = null; try { m = JSON.parse(sessionStorage.getItem(OPEN_KEY)); } catch (e) { /* none */ }
    if (m && m.path && file.path && runOf(m.path) === runOf(file.path)) return;
    st = Object.assign(FRESH(), { user: st.user, on: [] }); save();
  }
  // With oracle serve, the folder of the run is looked at every 15 s while the page is seen: a file that changed is read
  // again with the same settings (the provisional results and the traces of a run under way), the final results
  // taken once written (the provisional ones are then removed), the traces alone redrawn; traces opened give way to
  // the provisional results once written
  let watchTimer = null, reading = false, watchRun = null;                             // reading: a file being read, not looked at again meanwhile
  const stamp = (f) => (f ? `${f.size} ${f.mtime || ''}` : '');
  function watch(path) {
    clearInterval(watchTimer); watchTimer = null;
    if (!path || runOf(path) !== watchRun) { runStatus = null; statusText = ''; noteText = null; }   // another run: its step not known yet
    watchRun = path ? runOf(path) : null;
    if (!path || !Oracle.served) return;
    const dir = path.replace(/\/[^/]*$/, ''), name = path.split('/').pop();
    let seen = null, busy = false;
    const look = async () => {
      if (busy || (seen && (document.hidden || !S || reading))) return;   // the first look at once: what is being read
      busy = true;
      try {
        const b = await Oracle.api(`api/browse?files=1&path=${encodeURIComponent(dir)}`), at = (n) => b.files.find((f) => f.name === n);
        const now = { main: stamp(at(name)), traces: stamp(at('traces.dat.gz')), final: !!at('results.dat.gz'), partial: !!at('results_partial.dat.gz') };
        // the run, in the fold of the file, and its step, in the note of a provisional file
        const nt = at('note.txt') ? await (await Oracle.readPath(`${dir}/note.txt`)).text() : null;
        if (nt !== noteText) setNote(nt, false);
        if (at('status.json')) {
          const t = await (await Oracle.readPath(`${dir}/status.json`)).text();
          if (t !== statusText) {
            const j = JSON.parse(t);
            runStatus = name !== 'results.dat.gz' ? { phase: j.phase || null, steps: j.steps || {} } : null;
            setRun(t, false);
          }
        }
        // the traces opened: the provisional results instead as soon as they are there, or the final ones, which hold
        // the same traces with the orbits kept (at once on the first look)
        if (isTraces(name) && (now.final || now.partial)) { openResults(await Oracle.readPath(`${dir}/${now.final ? 'results' : 'results_partial'}.dat.gz`), true, false, [], !!seen); seen = null; return; }
        if (seen) {
          if (name !== 'results.dat.gz' && now.final) openResults(await Oracle.readPath(`${dir}/results.dat.gz`), true, false, [], true);
          else if (now.main && now.main !== seen.main) openResults(await Oracle.readPath(path), true, false, [], true);
          else if (now.traces && now.traces !== seen.traces && !isTraces(name)) loadTraces(await Oracle.readPath(`${dir}/traces.dat.gz`), trToken);
        }
        seen = now;
      } catch (e) { /* the folder or a file being rewritten: next time */ } finally { busy = false; }
    };
    look(); watchTimer = setInterval(look, 15000);
  }
  // quiet: the same run read again, the page kept as it is until the new orbits are there
  function openResults(file, keep = true, fresh = true, others = [], quiet = false) {
    if (worker) worker.terminate();
    const sf = others.find((f) => f && f.name === 'status.json');
    if (sf) sf.text().then((t) => setRun(t, !file.path)).catch(() => setRun('', true));
    else if (!quiet) setRun('', true);                                   // with oracle serve, watch() reads it
    const nf = others.find((f) => f && f.name === 'note.txt');
    if (nf) nf.text().then((t) => setNote(t, !file.path)).catch(() => setNote(null, true));
    else if (!quiet) setNote(null, true);
    reading = true; watch(file.path);
    if (trWorker) { trWorker.terminate(); trWorker = null; }
    TR = null; const token = ++trToken;
    const tf = isTraces(file.name) ? file : others.find((f) => f && isTraces(f.name));
    if (tf) loadTraces(tf, token);
    else if (file.path) Oracle.readPath(file.path.replace(/[^/]*$/, 'traces.dat.gz')).then((f) => { if (token === trToken) loadTraces(f, token); }).catch(() => { /* a run without traces */ });
    if (fresh) freshFor(file);
    if (keep) remember(file);
    if (!quiet) S = null;
    fileName = file.name; filePath = file.path || ''; fileDir = dirOf(file);
    if (!quiet) { $('out').hidden = true; $('progress').hidden = false; }
    $('err').hidden = true; $('start').hidden = true; $('open-other').hidden = false;
    $('bar').style.width = '0%';
    setStep('st-read', 'active', `0% of ${Oracle.formatBytes(file.size)}`); setStep('st-analyse', 'wait', '');
    worker = new Worker('assets/js/analyse-worker.js');
    worker.onmessage = (e) => {
      const m = e.data;
      if (m.type === 'progress') { $('bar').style.width = m.pct + '%'; setStep('st-read', 'active', `${m.pct}% of ${Oracle.formatBytes(m.size)}`); }
      else if (m.type === 'stage') {
        if (m.stage === 'read-done') { $('bar').style.width = '100%'; setStep('st-read', 'done', m.text); }
        if (m.stage === 'analyse') setStep('st-analyse', 'active', '');
      } else if (m.type === 'result') pendingInfo = m.info;
      else if (m.type === 'sample') { setStep('st-analyse', 'done', `${thousands(m.n)} orbits`); build(pendingInfo, m.cols, m.n); }
      else if (m.type === 'error') { reading = false; if (!quiet) showError(m.message); }   // read again: the page as it was, the next look tries again
    };
    worker.onerror = (e) => { reading = false; if (!quiet) showError(e.message || 'worker error'); };
    worker.postMessage({ file, n: st.n || 50000 });
  }
  // Without radial velocities, (Ω, ω) and (Ω + 180°, ω + 180°) give the same sky: a pair, for every orbit at once. The two
  // angles of an orbit are moved together onto one branch, the one where Ω is within 90° of its mean modulo 180°, so
  // that a pair stays a pair. st.branch: 'one' that branch, 'other' both angles + 180°, 'both' every orbit twice, once
  // on each (all the plots then show the two). Applied to the columns themselves, so that every plot shows the same.
  const turn = (x) => (x + 180) % 360;
  function toBranch(cols, j, refs) {                                   // fold onto the first branch (the same when done again)
    const W = cols['W' + j], w = cols['w' + j]; if (!W || !w) return;
    const mu = circ(W, 180), off = (x) => Math.abs(((x - mu) % 360 + 540) % 360 - 180) > 90;
    for (let k = 0; k < W.length; k++) if (off(W[k])) { W[k] = turn(W[k]); w[k] = turn(w[k]); }
    for (const r of refs) if (off(r['W' + j])) { r['W' + j] = turn(r['W' + j]); r['w' + j] = turn(r['w' + j]); }
  }
  function flip(W, w, from, to) { for (let k = from; k < to; k++) { W[k] = turn(W[k]); w[k] = turn(w[k]); } }
  // the total mass in Msun in the column m1, m0 at 0 (so that m0 + m1 is the total mass wherever it is summed), and the
  // same in the reference solutions
  function totalOnly(info, cols, refs) {
    const f = info.massUnit === 'Msun' ? 1 : 1 / 1047.348644;
    if (cols.m1) cols.m1 = Float64Array.from(cols.m1, (x) => x * f);
    if (cols.m0) cols.m0 = new Float64Array(cols.m0.length);
    return refs.map((r) => (r ? Object.assign({}, r, { m1: r.m1 * f, m0: 0 }) : r));
  }
  function build(info, flat, n) {
    let cols = {}; info.names.forEach((nm, i) => { cols[nm] = flat.subarray(i * n, (i + 1) * n); });
    NB = info.NbBodies;
    TOTAL_ONLY = !!info.header && NB === 1 && info.multipla === 0;
    const [best0, lm0] = TOTAL_ONLY ? totalOnly(info, cols, [info.best, info.lm]) : [info.best, info.lm];
    const refs = [best0, lm0].filter(Boolean);
    let nn = n;
    if (info.foldAngles) {
      for (let j = 1; j <= NB; j++) toBranch(cols, j, refs);
      if (st.branch === 'other') for (let j = 1; j <= NB; j++) { if (cols['W' + j]) flip(cols['W' + j], cols['w' + j], 0, n); refs.forEach((r) => { r['W' + j] = turn(r['W' + j]); r['w' + j] = turn(r['w' + j]); }); }
      // every model 2^NB times, once per choice of branch of each orbit: the branches of two orbits are independent, and
      // what joins them (mutual inclination) differs between (Ω1, Ω2) and (Ω1, Ω2 + 180°). Turning every orbit at
      // once, as before, gave the same mutual inclination twice and lost the other family (GG Tau: 26° only, not 64°)
      if (st.branch === 'both') {
        const G = 2 ** Math.min(NB, 4), all = {};
        for (const nm in cols) { const a = new Float64Array(G * n); for (let g = 0; g < G; g++) a.set(cols[nm], g * n); all[nm] = a; }
        for (let g = 1; g < G; g++) for (let j = 1; j <= NB; j++) if (((g >> (j - 1)) & 1 || j > 4) && all['W' + j]) flip(all['W' + j], all['w' + j], g * n, (g + 1) * n);
        cols = all; nn = G * n;
      }
    }
    S = { info, cols, best: best0, lm: lm0, fileName, filePath, dir: fileDir, flat, n0: n }; reading = false;
    N = nn; NB = info.NbBodies; MSUN = info.massUnit === 'Msun' || TOTAL_ONLY ? 1 : 1 / 1047.348644;
    HAS_HEAD = !!info.header;
    if (TOTAL_ONLY) { st.sky.origin = 'star'; st.time.origin = 'star'; }   // no barycenter without the masses apart
    DATA = info.data || { rel: [], rv: [], rvp: [], gaia: [] };
    // the distance means something only when the data use it (relative astrometry, Gaia, or a fitted parallax): with
    // radial velocities alone the run writes a neutral 1000 pc, so no distance, no mas, everything in au
    HAS_DIST = HAS_HEAD && (DATA.rel.length > 0 || DATA.gaia.length > 0 || !!info.plxFree);
    if (HAS_HEAD && !HAS_DIST) ['sky', 'time', 'date'].forEach((t) => { st[t].unit = 'au'; });
    DATA_R = []; DATA.rel.forEach((d) => { DATA_R[d.j] = Math.max(DATA_R[d.j] || 0, Math.hypot(d.dec, d.ra) / (info.plxMas || 1)); });   // in au
    NDATA = info.ndata || 0;
    // as the Fortran counts them (io.f, NPAR): 7 per orbit, then the central mass when the masses are fitted apart (several
    // orbits, or data of the central body)
    NPAR = 7 * NB + (NB > 1 || (info.isData || []).some((x, k) => (k === 1 || k === 3) && x) ? 1 : 0) + (has('V0') ? 1 : 0) + (has('Jitter') ? 1 : 0) + (info.gaiaNames || []).length + (info.plxFree ? 1 : 0);
    condCache.clear(); shuffle();
    buildQuantities();
    traceQuantities();
    TABS = TABS_ALL.concat(TR && TR.Q ? [['trace', 'Traces']] : []);
    if (DATA.gaia.length) T0G = gaiaEpoch();
    // a state saved for another run (other quantities) keeps its settings but loses what does not exist here
    st.families.forEach((f) => { f.conds = f.conds.filter((c) => [c.q, c.qx, c.qy].every((k) => k === undefined || Q[k])); });
    if (st.orbit > NB) st.orbit = 1;
    if (!GROUPS().includes(st.corner.group)) { st.corner.group = 'Orbit 1'; st.corner.vars = null; }
    if (st.corner.vars) st.corner.vars = st.corner.vars.filter((k) => Q[k]);
    save();
    $('progress').hidden = true; $('out').hidden = false;
    if (st.tab === 'trace' && !(TR && TR.Q)) trWanted = true;      // the traces still being read: their tab when they come
    renderFile(); all(); histReset();                                 // a new file: no step back into the former one
    if (location.hash.includes('check')) writeCheck();
  }
  // for the comparison with TransferData.py of the former interface: the columns read, summarized
  function writeCheck() {
    const med = {}; for (const k of S.info.names) { const v = Float64Array.from(S.cols[k]).sort(); med[k] = v[Math.floor(v.length / 2)]; }
    $('check').textContent = JSON.stringify({ names: S.info.names, n: N, NbOrbits: S.info.NbOrbits, bestIndex: S.info.bestIndex, best: S.best, lm: S.lm, ndata: NDATA,
      data: { rel: DATA.rel.slice(0, 3), rv: DATA.rv.slice(0, 3), rvp: DATA.rvp.slice(0, 3), gaia: DATA.gaia.slice(0, 3), counts: [DATA.rel.length, DATA.rv.length, DATA.rvp.length, DATA.gaia.length] }, median: med, T0G });
  }

  $('ctl').addEventListener('submit', (e) => e.preventDefault());
  // several files dropped together: the results, with their traces and the status.json of the run
  function openDropped(list) {
    const main = list.find((f) => /^results(_partial)?\.dat(\.gz)?$/.test(f.name)) || list.find((f) => !['status.json', 'note.txt'].includes(f.name) && !isTraces(f.name)) || list.find((f) => isTraces(f.name));
    if (main) openResults(main, true, true, list.filter((f) => f !== main));
  }
  Oracle.dropZone($('drop'), (f, all) => openDropped(all || [f]));
  // once a file is open the zone is gone: another one is dropped anywhere on the page
  document.addEventListener('dragover', (e) => { if (!document.querySelector('dialog[open]')) e.dataTransfer.dropEffect = 'copy'; });
  document.addEventListener('drop', (e) => { const all = [...e.dataTransfer.files]; if (all.length && !$('drop').contains(e.target) && !document.querySelector('dialog[open]')) openDropped(all); });
  // with oracle serve, the chooser of Oracle: a results file, or a run folder (its results are taken)
  const input = $('drop').querySelector('input[type=file]');
  const pickFile = (e) => {
    if (!Oracle.served || (e && e.target === input)) return;
    if (e) { e.preventDefault(); e.stopImmediatePropagation(); }
    Oracle.choose({ title: 'Open results', note: 'The results.dat.gz of a run, or the folder of a run.', ext: ['.dat.gz', '.dat'],
      inFolder: (b, escf) => {
        if (!b.run) return null;
        const nme = ['results.dat.gz', 'results.dat'].find((x) => b.files.some((f) => f.name === x));
        return nme ? { name: nme } : { why: `The run <b>${escf(b.path.split('/').pop())}</b> has no results yet.` };
      }, go: 'Open', key: 'analyze', fallback: () => input.click() })
      .then((r) => r && Oracle.readPath(r.paths[0]).then(openResults)).catch((err) => showError(err.message));
  };
  $('drop').addEventListener('click', pickFile, true);
  $('drop').addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') pickFile(e); }, true);
  $('open-other').addEventListener('click', () => { if (Oracle.served) pickFile(); else input.click(); });
  // a file given in the address, for links and tests: analyse.html#open=/path/to/results.dat.gz (read by oracle serve),
  // or a path relative to the site without it
  const hm = /open=([^&]+)/.exec(location.hash);
  // a file handed by Follow first, else the one open before a reload
  Oracle.take().then((files) => { if (files && files[0]) openResults(files[0], true, true, files.slice(1)); else if (!hm) reopen(); }).catch((e) => showError(e.message));
  if (hm) {
    const p = decodeURIComponent(hm[1]);
    Oracle.ready.then(() => (Oracle.served && p.startsWith('/') ? Oracle.readPath(p)
      : fetch(p).then((r) => { if (!r.ok) throw new Error(`${p} could not be read.`); return r.blob(); }).then((b) => Object.assign(new File([b], p.split('/').pop()), { dir: p.split('/').slice(0, -1).filter((x) => x && x !== '..').slice(-2).join('/') }))))
      .then((f) => openResults(f, true, false)).catch((e) => { $('start').hidden = true; $('progress').hidden = false; showError(e.message); });
  }
  const ht = /tab=(\w+)/.exec(location.hash); if (ht) st.tab = ht[1];

  // keys 1 to 7 for the tabs, when no field has the focus
  document.addEventListener('keydown', (e) => {
    if (!S || e.metaKey || e.ctrlKey || e.altKey || /INPUT|SELECT|TEXTAREA/.test((document.activeElement || {}).tagName || '') || document.querySelector('dialog[open]')) return;
    const i = +e.key - 1; if (i >= 0 && i < TABS.length) go(TABS[i][0]);
  });
  // the colors of the densities are read from the theme: redraw when it changes
  new MutationObserver(() => drawPlot()).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => drawPlot());
})();
