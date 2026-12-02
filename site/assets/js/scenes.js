// Oracle site: the home page scenes, drawn in SVG.
// Dark theme = night, observation and reality: an observatory tower, on the left, whose telescope watches a
// real (stable, Kepler III) planetary system. Light theme = day, theory and simulation: the same tower in a
// mirror, on the right: a fluted column carrying a clock, whose dial holds a geared orrery driven by a blue gem.
// Art direction: Antoine Lacquement. The drawings are reserved (site/assets/LICENSE-ARTWORK.txt).
(function () {
const NS = 'http://www.w3.org/2000/svg';
const plain = (tag, attrs = {}, parent) => { const e = document.createElementNS(NS, tag); for (const k in attrs) e.setAttribute(k, attrs[k]); if (parent) parent.append(e); return e; };
// Each scene gets its own prefix for ids (gradients, filters, clips), so the two never clash.
const scoped = (p) => (tag, attrs = {}, parent) => {
  const a = {};
  for (const k in attrs) { let v = attrs[k]; if (k === 'id') v = p + v; else if (typeof v === 'string') v = v.replace(/url\(#/g, 'url(#' + p); a[k] = v; }
  return plain(tag, a, parent);
};
// a transparent SVG stacked over the first one, same viewBox: the moving parts live there, so the
// static picture underneath is never repainted
// the animations pause while the scene is scrolled out of view
let onScreen = true;
const calm = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;   // no pulsing lights then
const layer = (host, svg) => plain('svg', { viewBox: svg.getAttribute('viewBox'), preserveAspectRatio: svg.getAttribute('preserveAspectRatio'), class: 'art layer' }, host);
const txt = (parent, x, y, s, attrs = {}) => { const t = plain('text', Object.assign({ x, y }, attrs), parent); t.textContent = s; return t; };
// Kepler: position on an ellipse (focus at origin) at mean anomaly M
function keplerXY(a, e, M) {
  let E = M; for (let k = 0; k < 8; k++) E -= (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
  return [a * (Math.cos(E) - e), a * Math.sqrt(1 - e * e) * Math.sin(E)];
}
function ellipsePath(fx, fy, a, e) {
  const b = a * Math.sqrt(1 - e * e), cx = fx - a * e;
  return `M ${cx - a} ${fy} A ${a} ${b} 0 1 0 ${cx + a} ${fy} A ${a} ${b} 0 1 0 ${cx - a} ${fy}`;
}

// ------------------------------------------------------------------ shared: the same city by day and by night
// weathering: stains on the marble, verdigris on the brass, kept inside the shapes
function ageFilter(el, defs, id, freq, rgb, a) {
  const f = el('filter', { id, x: '0%', y: '0%', width: '100%', height: '100%' }, defs);
  el('feTurbulence', { type: 'fractalNoise', baseFrequency: freq, numOctaves: 3, seed: 7, result: 'n' }, f);
  el('feColorMatrix', { in: 'n', type: 'matrix', values: `0 0 0 0 ${rgb[0]}  0 0 0 0 ${rgb[1]}  0 0 0 0 ${rgb[2]}  0 0 0 ${a[0]} ${a[1]}`, result: 'c' }, f);
  el('feComposite', { in: 'c', in2: 'SourceGraphic', operator: 'in', result: 's' }, f);
  const m = el('feMerge', {}, f); el('feMergeNode', { in: 'SourceGraphic' }, m); el('feMergeNode', { in: 's' }, m);
}
// patina: several layers of noise (tarnish, verdigris...), each with its grain, colour and strength, kept inside the shape
function patinaFilter(el, defs, id, layers) {
  const f = el('filter', { id, x: '0%', y: '0%', width: '100%', height: '100%', 'color-interpolation-filters': 'sRGB' }, defs);
  layers.forEach(([freq, seed, rgb, a], k) => {
    el('feTurbulence', { type: 'fractalNoise', baseFrequency: freq, numOctaves: 3, seed, result: 'n' + k }, f);
    el('feColorMatrix', { in: 'n' + k, type: 'matrix', values: `0 0 0 0 ${rgb[0]}  0 0 0 0 ${rgb[1]}  0 0 0 0 ${rgb[2]}  0 0 0 ${a[0]} ${a[1]}`, result: 'c' + k }, f);
    el('feComposite', { in: 'c' + k, in2: 'SourceGraphic', operator: 'in', result: 's' + k }, f);
  });
  const m = el('feMerge', {}, f); el('feMergeNode', { in: 'SourceGraphic' }, m); layers.forEach((_, k) => el('feMergeNode', { in: 's' + k }, m));
}
// a drip on a sphere (centre cx cy, radius R): from the point x0 y0, down the meridian through it, over dphi radians
function meridianDrip(cx, cy, R, x0, y0, dphi, n = 6) {
  const p0 = Math.asin(Math.max(-1, Math.min(1, (cy - y0) / R))), sl = Math.max(-1, Math.min(1, (x0 - cx) / (R * Math.max(.05, Math.cos(p0)))));
  return 'M ' + Array.from({ length: n + 1 }, (_, i) => { const ph = p0 - dphi * i / n; return `${(cx + R * sl * Math.cos(ph)).toFixed(2)} ${(cy - R * Math.sin(ph)).toFixed(2)}`; }).join(' L ');
}
// clouds in layers: each one drifts slowly to the right and comes back from the left; the puffs inside it
// swell and shrink at their own pace, so its shape keeps changing. Far clouds are smaller and slower.
function cloudLayer(el, svg, parent, W, rnd, specs) {
  const clouds = [];
  const cloud = (cx, cy, s, fill, v) => {
    const outer = el('g', {}, parent), g = el('g', {}, outer);
    // A small cloud shows each puff as a ball if its puffs stand apart: they are drawn closer together there, the two at
    // its ends larger, and they sway less (the caller also gives it a flatter fill, without a bright core).
    const small = s < 100, k = small ? .8 : 1;
    const puffs = [[0, 0, 1.3], [-.9, .25, 1], [.9, .3, 1.05], [-.4, -.35, .9], [.45, -.3, .85], [0, .45, 1.1], [1.5, .4, small ? .9 : .7], [-1.5, .45, small ? .85 : .65]].map(([dx, dy, r]) =>
      ({ c: el('circle', { cx: cx + dx * k * s, cy: cy + dy * k * s, r: r * s, fill }, g), r: r * s, ph: rnd() * 6.3, w: .15 + rnd() * .2, dx: dx * k * s, dy: dy * k * s, sway: Math.min(6, s * .04) }));
    clouds.push({ outer, puffs, x0: cx, cy, s, v, span: W + 4 * s });
  };
  specs.forEach((c) => cloud(...c));
  let lastDrift = 0, tick = 0;
  (function drift(now) {
    if (!svg.isConnected) return;
    if (!onScreen || now - lastDrift < 32) { requestAnimationFrame(drift); return; }
    lastDrift = now; tick++;
    const t = now / 1000;
    clouds.forEach((c) => {
      const x = ((c.x0 + c.v * t + 2 * c.s) % c.span) - 2 * c.s - c.x0;   // wraps around
      c.outer.setAttribute('transform', `translate(${x.toFixed(1)} ${(3 * Math.sin(t * .1 + c.x0)).toFixed(1)})`);
      if (tick & 1) c.puffs.forEach((p) => {                       // the puffs swell slowly: every other frame is enough
        p.c.setAttribute('r', (p.r * (1 + .12 * Math.sin(t * p.w + p.ph))).toFixed(1));
        p.c.setAttribute('cx', (c.x0 + p.dx + p.sway * Math.sin(t * p.w * .7 + p.ph)).toFixed(1));
      });
    });
    requestAnimationFrame(drift);
  })(performance.now());
}
// Round things are seen a little from above: on them, every horizontal edge bends down in the middle, with a
// quadratic control point QF × the half width below its ends. Flat faces keep straight edges.
const QF = .15;
const bend = (cx, hw, y) => `M ${cx - hw} ${y} Q ${cx} ${y + QF * hw} ${cx + hw} ${y}`;             // one edge, left to right
const band = (cx, hw, y, h) => `${bend(cx, hw, y)} L ${cx + hw} ${y + h} Q ${cx} ${y + h + QF * hw} ${cx - hw} ${y + h} Z`;   // a ring of height h
const sagAt = (cx, hw, x) => QF * hw / 2 * (1 - ((x - cx) / hw) ** 2);   // how far the edge has bent down at x
const ryOf = (hw) => QF * hw / 2;                                   // a horizontal circle of half width hw is an ellipse this flat
const ringSide = (cx, hw, y, h) => `M ${cx - hw} ${y} A ${hw} ${ryOf(hw)} 0 0 0 ${cx + hw} ${y} L ${cx + hw} ${y + h} A ${hw} ${ryOf(hw)} 0 0 1 ${cx - hw} ${y + h} Z`;   // the near side of a ring
const ringTopEdges = (cx, hwO, hwI, y) => `M ${cx - hwO} ${y} A ${hwO} ${ryOf(hwO)} 0 0 0 ${cx + hwO} ${y} M ${cx + hwI} ${y} A ${hwI} ${ryOf(hwI)} 0 0 1 ${cx - hwI} ${y}`;   // its two bent edges only, not the straight ends
const ringTop = (cx, hwO, hwI, y) => `M ${cx - hwO} ${y} A ${hwO} ${ryOf(hwO)} 0 0 0 ${cx + hwO} ${y} L ${cx + hwI} ${y} A ${hwI} ${ryOf(hwI)} 0 0 1 ${cx - hwI} ${y} Z`;   // the near part of its top face, up to what it surrounds

// the night's distant skyline: [x, width, height, top]
const CITY = [[28, 36, 130, 'spire'], [72, 50, 92, 'dome'], [122, 30, 168, 'step'], [162, 34, 78, 'dome'],
              [490, 30, 96, 'spire'], [532, 48, 70, 'dome'], [580, 34, 138, 'step'], [626, 28, 84, 'spire'], [668, 44, 58, 'dome'],
              [790, 44, 56, 'dome'], [850, 26, 92, 'spire'], [915, 40, 64, 'step'], [985, 46, 50, 'dome'], [1050, 28, 84, 'spire'],   // low, under the title
              [1132, 30, 96, 'spire'], [1178, 44, 66, 'dome']];
function skyline(el, parent, H, B) {
  // each building and its roof in one outline: two shapes edge to edge would let a hair of sky through
  const spire = (x, w, h, kind) => {
    const y = H - h, l = x - w / 2, r = x + w / 2;
    let top = `L ${l} ${y} `;
    if (kind === 'spire') top += `L ${x} ${y - w * 2.2} `;
    if (kind === 'dome') top += `A ${w / 2} ${w / 2} 0 0 1 ${r} ${y} `;
    if (kind === 'step') { const s = y - h * .18; top += `L ${x - w * .3} ${y} L ${x - w * .3} ${s} L ${x - w * .15} ${s} L ${x} ${y - h * .32} L ${x + w * .15} ${s} L ${x + w * .3} ${s} L ${x + w * .3} ${y} `; }
    el('path', { d: `M ${l} ${H} ${top}L ${r} ${y} L ${r} ${H} Z` }, parent);
  };
  B.forEach((b) => spire(...b));
}
// the night's tower, round like the rest: seen a little from above, its courses, plinth, bands and cornice bend down
// in the middle (ryOf), and its joints, pilasters and arches crowd towards the edges (x = r sin θ). The scene's
// 'marble' gradient gives the side of the light. o.glass: tint of the windows; o.arcade: colour of the small round
// arcade under the top.
function towerShaft(el, defs, parent, tx, top, bw, H, o) {
  const yT = top + 70, hwAt = (y) => bw / 2 - 12 * (H - y) / (H - yT);
  const onRing = (y, th, hw = hwAt(y)) => [tx + hw * Math.sin(th), y + ryOf(hw) * Math.cos(th)];   // the point at angle th (0 = facing us) on the circle at height y
  const arcAt = (y, hw = hwAt(y)) => `M ${tx - hw} ${y} A ${hw} ${ryOf(hw)} 0 0 0 ${tx + hw} ${y}`;
  const T = el('g', { filter: 'url(#stone)' }, parent);
  const shaft = `M ${tx - hwAt(H + 30)} ${H + 30} L ${tx - hwAt(yT)} ${yT} L ${tx + hwAt(yT)} ${yT} L ${tx + hwAt(H + 30)} ${H + 30} Z`;
  el('path', { d: shaft, fill: 'url(#marble)' }, T);
  const sc = el('clipPath', { id: 'shaftClip' }, defs); el('path', { d: shaft }, sc);
  const ST = el('g', { 'clip-path': 'url(#shaftClip)' }, T);
  // A stone is about 32 wide where it faces us: as wide as a window with its surround. The bond is laid out from the tower's
  // axis: on even courses a joint falls on the axis, on odd ones a stone is centred on it, so that a window takes the
  // place of exactly one stone on one course and of two half stones on the other.
  const courseY = (i) => { const yy = top + 104 + 26 * i; return yy + ryOf(hwAt(yy)); };   // where the joint above course i meets the axis
  const dth = 2 * Math.asin(16 / hwAt(top + 104 + 26 * 7)), NJ = Math.ceil(Math.PI / 2 / dth);   // half a stone = half a window with its surround (16), at the lowest window; a hair less above, where the tower narrows
  for (let y = top + 104, r = 0; y < H; y += 26, r++) {               // stone courses and staggered joints
    el('path', { d: arcAt(y), fill: 'none', stroke: '#8f8676', 'stroke-width': .8, opacity: .55 }, ST);
    for (let n = -NJ; n <= NJ; n++) {
      const th = (n + (r % 2 ? .5 : 0)) * dth; if (Math.abs(th) >= Math.PI / 2) continue;
      const [x0, y0] = onRing(y, th), [x1, y1] = onRing(y + 26, th);
      el('line', { x1: x0, y1: y0, x2: x1, y2: y1, stroke: '#8f8676', 'stroke-width': .7, opacity: .4 }, ST);
    }
  }
  {   // age: a few stones darker, lighter or warmer than their neighbours, and rain streaks running down from the band
    let sd = 5; const rn = () => (sd = (sd * 16807) % 2147483647) / 2147483647;
    for (let k = 0; k < 30; k++) {
      const r = Math.floor(rn() * 15), y = top + 104 + r * 26, th0 = (Math.floor(rn() * (2 * NJ - 2)) - NJ + 1 + (r % 2 ? .5 : 0)) * dth, th1 = th0 + dth;
      const q = [onRing(y, th0), onRing(y, th1), onRing(y + 26, th1), onRing(y + 26, th0)].map(([x, yy]) => `${x.toFixed(1)} ${yy.toFixed(1)}`);
      el('path', { d: `M ${q.join(' L ')} Z`, fill: ['#4f4a40', '#fffaf0', '#8a7350'][k % 3], opacity: .05 + rn() * .07 }, ST);
    }
    for (let k = 0; k < 11; k++) {
      const th = (rn() - .5) * 2.5, y0 = yT + 12, len = 50 + rn() * 150, dw = (1.2 + rn() * 2.2) / (bw / 2);
      const [xa, ya] = onRing(y0, th - dw), [xb, yb] = onRing(y0, th + dw), [xc, yc] = onRing(y0 + len, th);
      el('path', { d: `M ${xa.toFixed(1)} ${ya.toFixed(1)} L ${xb.toFixed(1)} ${yb.toFixed(1)} L ${xc.toFixed(1)} ${yc.toFixed(1)} Z`, fill: 'url(#streak)' }, ST);
    }
  }
  el('path', { d: `${arcAt(H - 46)} L ${tx + bw} ${H + 30} L ${tx - bw} ${H + 30} Z`, fill: '#cfc6b4' }, ST);   // stone plinth
  el('path', { d: arcAt(H - 46), fill: 'none', stroke: '#c9a24f', 'stroke-width': 3 }, ST);
  // the foot of the tower darkens towards the city
  el('rect', { x: tx - bw, y: yT, width: 2 * bw, height: H - yT + 30, fill: 'url(#towerShade)', 'clip-path': 'url(#shaftClip)' }, T);
  for (let k = 0; k < 3; k++) {                                       // three arched windows, facing us
    const y = courseY(3 * k) + 6, wx = tx;                              // the top of the keystone on a joint, and with it the top of the sill, two courses below
    const hw = 11, yb = y + 44, ya = y + 11;                                   // half width, bottom, spring of the arch
    const arch = (w, dy = 0) => `M ${wx - w} ${yb + dy} L ${wx - w} ${ya} A ${w} ${w} 0 0 1 ${wx + w} ${ya} L ${wx + w} ${yb + dy} Z`;
    el('path', { d: arch(hw + 5, 2), fill: '#8f8676' }, T);                         // stone reveal
    el('path', { d: arch(hw + 2), fill: '#3a2a14' }, T);                            // brass frame (dark side)
    el('path', { d: arch(hw), fill: 'url(#pane)' }, T);                             // the glass
    el('path', { d: arch(hw), fill: o.glass, opacity: o.glassOp }, T);
    el('path', { d: `M ${wx} ${ya - hw} L ${wx} ${yb} M ${wx - hw} ${ya + 6} L ${wx + hw} ${ya + 6} M ${wx - hw} ${ya + 20} L ${wx + hw} ${ya + 20}`, stroke: '#c9a24f', 'stroke-width': 1.3, fill: 'none' }, T);   // mullion and transoms
    el('path', { d: arch(hw).replace(/ Z$/, ''), fill: 'none', stroke: '#c9a24f', 'stroke-width': 1.6 }, T);
    el('path', { d: `M ${wx - 4} ${ya - hw - 6} L ${wx + 4} ${ya - hw - 6} L ${wx + 3} ${ya - hw + 1} L ${wx - 3} ${ya - hw + 1} Z`, fill: '#e6dfd0', stroke: '#8f8676', 'stroke-width': .6 }, T);   // keystone
    el('rect', { x: wx - hw - 6, y: yb + 6, width: 2 * hw + 12, height: 6, fill: 'url(#ao)' }, T);                                  // the sill's shade on the wall,
    [-1, 1].forEach((sg) => { const x = wx + sg * (hw + 5); el('path', { d: `M ${x - 1.6} ${yb + 6} L ${x + 1.6} ${yb + 6} L ${x + sg * .5} ${yb + 20 + k * 2} Z`, fill: 'url(#streak)' }, T); });   // and the streaks the rain leaves at its ends
    el('rect', { x: wx - hw - 7, y: yb + 2, width: 2 * hw + 14, height: 4, fill: '#e6dfd0', stroke: '#8f8676', 'stroke-width': .6 }, T);   // sill
  }
  el('path', { d: ringSide(tx, hwAt(yT + 14), yT + 14, 11), fill: 'url(#ao)', 'clip-path': 'url(#shaftClip)' }, T);   // the band's shade on the stone below it
  el('path', { d: ringSide(tx, hwAt(yT) + 3, yT, 14), fill: 'url(#brass)', stroke: '#5e3f17', 'stroke-width': .5, filter: 'url(#patina)' }, T);   // a brass band round the top of the shaft, tarnished
  el('path', { d: ringSide(tx, hwAt(yT) + 3, yT, 9), fill: 'url(#ao)' }, T);   // the cornice's shade on the band
  if (o.arcade) {
    const hc = bw / 2 + 10, ha = bw / 2 + 2;
    el('path', { d: ringSide(tx, hc, top + 56, 14), fill: 'url(#marble)', stroke: '#c9a24f', 'stroke-width': 1.5 }, T);   // the cornice, a round slab:
    el('path', { d: ringTop(tx, hc, ha, top + 56), fill: '#eee7d8' }, T); el('path', { d: ringTopEdges(tx, hc, ha, top + 56), fill: 'none', stroke: '#c9a24f', 'stroke-width': .6 }, T);          // its top, up to the arcade
    el('ellipse', { cx: tx, cy: top + 56, rx: hc, ry: ryOf(hc), fill: '#eee7d8', stroke: '#c9a24f', 'stroke-width': .6 }, T);   // its top goes round behind the arcade
    el('path', { d: ringSide(tx, ha, top + 28, 28), fill: 'url(#marble)' }, T);                                             // the arcade's wall, round too,
    for (let k = -4; k <= 4; k++) {                                   // and its arches, narrower towards the edges
      const th = k * .34, w = 7 * Math.cos(th), [ax, ab] = onRing(top + 56, th, ha), at = ab - 26 + 7;
      el('path', { d: `M ${ax - w} ${ab} L ${ax - w} ${at} A ${w} 7 0 0 1 ${ax + w} ${at} L ${ax + w} ${ab}`, fill: o.arcade, stroke: '#c9a24f', 'stroke-width': 1.3 }, T);
    }
  }
  return T;
}

// ------------------------------------------------------------------ DAY: the clock column
// The night in a mirror: the tower stands on the right, lit from the left, the sun where the star stands at night,
// the text on the left. The tower is a slender fluted column with a plain capital, carrying a brass sphere, as the
// globe at night, with a clock sunk into its face: runes instead of hours, a stained-glass window over the orrery. In the dial, the orrery: the gem turns the sun gear (12 teeth); for each orbit, a pinion
// on a fixed axis turns an internal ring gear, and the stone is fixed to its ring by a rigid arm
// (sun -> pinion -> ring -> arm), same module for all gears (ring = sun + 2 pinion). Rings 28 : 44 : 62 = periods
// 1 : 1.57 : 2.21, Kepler III for a = 78.6, 106.3, 133.6. The stones turn clockwise, like hands. Levels from the back:
// steel (outer ring), copper, gold (inner ring, in front). Seen nearly face on (K close to 1).
function dayScene(host) {
  const el = scoped('d-');
  const W = 1200, H = 680, DY = 26;                                  // 26 units of sky added above the drawing, so the finial has air above it
  const svg = el('svg', { viewBox: `0 ${-DY} ${W} ${H + DY}`, class: 'art', preserveAspectRatio: 'xMidYMin slice' }, host);
  const mid = layer(host, svg), fg = layer(host, svg), mech = layer(host, svg), front = layer(host, svg);   // the sun's rays and the clouds; the city and the tower; the orrery; the window in front of it
  const defs = el('defs', {}, svg);
  const lg = (id, x1, y1, x2, y2, stops) => { const g = el('linearGradient', { id, x1, y1, x2, y2 }, defs); stops.forEach(([o, c, a]) => el('stop', { offset: o, 'stop-color': c, 'stop-opacity': a ?? 1 }, g)); };
  const rg = (id, stops, extra = {}) => { const g = el('radialGradient', Object.assign({ id }, extra), defs); stops.forEach(([o, c, a]) => el('stop', { offset: o, 'stop-color': c, 'stop-opacity': a ?? 1 }, g)); };
  const filt = (id, build, box = '-50%', size = '200%') => { const f = el('filter', { id, x: box, y: box, width: size, height: size }, defs); build(f); };
  let seed = 11; const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647;

  // ---- the materials of the night, lit from the left
  lg('sky', 0, 0, 0, 1, [[0, '#6fa3d2'], [.45, '#a8cde3'], [.78, '#e6e4d2'], [1, '#f2d9a6']]);
  lg('marble', 0, 0, 1, 0, [[0, '#b3ab9b'], [.38, '#f2ece0'], [.7, '#e2dbcc'], [1, '#a59e90']]);
  lg('brass', 0, 0, 0, 1, [[0, '#f1d48a'], [.45, '#b8873a'], [1, '#5e3f17']]);
  lg('brassH', 0, 0, 1, 0, [[0, '#f1d48a'], [.45, '#b8873a'], [1, '#5e3f17']]);
  lg('bezel', 0, 0, 1, 1, [[0, '#f8e2a0'], [.45, '#b8873a'], [1, '#4a3214']]);
  lg('pane', 0, 0, 0, 1, [[0, '#eef8fc'], [.4, '#9cc6de'], [1, '#3d6680']]);
  lg('towerShade', 0, 0, 0, 1, [[0, '#5a5246', 0], [.5, '#5a5246', .06], [1, '#5a5246', .3]]);
  lg('fade', 0, 0, 0, 1, [[0, '#f2ebdd', 0], [1, '#f2ebdd', 1]]);   // the page background (--bg), so the scene melts into the page
  rg('cloudWhite', [[0, '#ffffff', .9], [.4, '#fbf6ec', .6], [.75, '#f1e6d0', .2], [1, '#e8dcc4', 0]]);
  rg('cloudWarm', [[0, '#fff1d2', .8], [.45, '#f6ddb0', .45], [.8, '#e9c98e', .12], [1, '#e9c98e', 0]]);
  rg('cloudWhiteS', [[0, '#fdfaf2', .4], [.45, '#fbf6ec', .33], [.78, '#f1e6d0', .13], [1, '#e8dcc4', 0]]);   // the same, without a bright core: for the small clouds
  rg('cloudWarmS', [[0, '#fbe8c4', .38], [.45, '#f6ddb0', .3], [.8, '#e9c98e', .1], [1, '#e9c98e', 0]]);
  rg('sunHalo', [[0, '#fffbe8', .95], [.12, '#fff2c8', .7], [.45, '#ffe2a0', .22], [1, '#ffd98a', 0]]);
  rg('enamel', [[0, '#fbf6ea'], [.8, '#f1e7cf'], [1, '#dccca8']]);
  rg('lapis', [[0, '#2f5a96'], [.7, '#1a3768'], [1, '#0c1b3a']], { cx: .42, cy: .38 });
  ageFilter(el, defs, 'stone', '.02 .06', [.5, .46, .4], [-.9, .38]);
  ageFilter(el, defs, 'verdigris', '.035', [.36, .46, .36], [-.9, .38]);
  patinaFilter(el, defs, 'patina', [['.02 .028', 5, [.13, .08, .03], [-1.5, .62]], ['.055', 23, [.2, .4, .34], [-1.4, .5]]]);   // brass: brown tarnish in broad patches, verdigris in small ones
  lg('ao', 0, 0, 0, 1, [[0, '#3a2a14', .4], [.45, '#3a2a14', .15], [1, '#3a2a14', 0]]);   // the shade right under what overhangs
  lg('streak', 0, 0, 0, 1, [[0, '#5f6a4c', .15], [.6, '#5f6a4c', .06], [1, '#5f6a4c', 0]]);   // what the rain washes down from the brass onto the marble
  lg('rimShade', 0, 0, 1, 0, [[0, '#2a1a0a', 0], [.5, '#2a1a0a', 0], [1, '#2a1a0a', .38]]);   // the sphere's shade on the right of its rim
  filt('gN', (f) => { el('feGaussianBlur', { stdDeviation: 3.5, result: 'b' }, f); const m = el('feMerge', {}, f); el('feMergeNode', { in: 'b' }, m); el('feMergeNode', { in: 'SourceGraphic' }, m); }, '-100%', '300%');

  // ---- the sky, and the sun where the observed star stands at night; its rays turn slowly and breathe
  el('rect', { y: -DY, width: W, height: H + DY, fill: 'url(#sky)' }, svg);   // the sky reaches the top of the shifted view
  const SX = W - 900, SY = 92;
  el('circle', { cx: SX, cy: SY, r: 230, fill: 'url(#sunHalo)' }, svg);
  const rays = [[12, 165, .05, 0], [12, 105, .035, Math.PI / 12]].map(([n, L, w, off]) => {
    const g = el('g', { fill: '#fff6d8' }, mid), p = (r, b) => `${(SX + r * Math.cos(b)).toFixed(1)} ${(SY + r * Math.sin(b)).toFixed(1)}`;
    for (let k = 0; k < n; k++) { const a = off + k * 2 * Math.PI / n, l = L * (.8 + .4 * rnd()); el('path', { d: `M ${p(28, a - w)} L ${p(l, a)} L ${p(28, a + w)} Z` }, g); }
    return g;
  });
  const sunPulse = el('circle', { cx: SX, cy: SY, r: 46, fill: 'url(#sunHalo)' }, mid);
  el('circle', { cx: SX, cy: SY, r: 24, fill: '#fffbf0' }, mid);
  let lastRay = 0;
  (function shine(now) {
    if (!svg.isConnected) return;
    if (!onScreen || now - lastRay < 32) { requestAnimationFrame(shine); return; }
    lastRay = now;
    const t = now / 1000;
    rays[0].setAttribute('transform', `rotate(${(t * 2.5 % 360).toFixed(2)} ${SX} ${SY})`);
    rays[1].setAttribute('transform', `rotate(${(-t * 4 % 360).toFixed(2)} ${SX} ${SY})`);
    rays[0].setAttribute('opacity', (.28 + .1 * Math.sin(t * .9)).toFixed(3));
    rays[1].setAttribute('opacity', (.22 + .12 * Math.sin(t * 1.3 + 1)).toFixed(3));
    if (!calm) sunPulse.setAttribute('opacity', (.775 + .225 * Math.cos(t * 1.96)).toFixed(3));
    requestAnimationFrame(shine);
  })(performance.now());

  // ---- the clouds of the night, mirrored, white and gold in the sun
  cloudLayer(el, svg, mid, W, rnd, [[220, 360, 70, 'url(#cloudWhiteS)', 7], [1000, 300, 55, 'url(#cloudWarmS)', 5],
    [1080, 470, 150, 'url(#cloudWhite)', 11], [120, 520, 170, 'url(#cloudWarm)', 13],
    [500, 640, 220, 'url(#cloudWhite)', 16], [900, 650, 200, 'url(#cloudWarm)', 15]]);

  // ---- the city of the day: temples, domes, a rotunda, an aqueduct and stepped towers, pale in the haze,
  // in two depths
  const UP = 64;                                                      // the city raised, so it shows above the trimmed bottom of the scene
  const far = el('g', { fill: '#c5ced6', transform: `translate(0 ${-UP})` }, fg), near = el('g', { fill: '#a9b7c4', transform: `translate(0 ${-UP})` }, fg);
  [far, near].forEach((g) => el('rect', { x: 0, y: H, width: W, height: UP }, g));   // the ground under it
  const temple = (g, x, w, h, n) => {                                 // a colonnade with its pediment
    const y0 = H - 16, cw = w / (2 * n - 1);
    el('rect', { x: x - w / 2 - 8, y: y0, width: w + 16, height: 16 }, g);
    for (let k = 0; k < n; k++) el('rect', { x: x - w / 2 + k * 2 * cw, y: y0 - h, width: cw, height: h }, g);
    el('rect', { x: x - w / 2 - 6, y: y0 - h - 12, width: w + 12, height: 12 }, g);
    el('path', { d: `M ${x - w / 2 - 8} ${y0 - h - 12} L ${x} ${y0 - h - 12 - w * .22} L ${x + w / 2 + 8} ${y0 - h - 12} Z` }, g);
  };
  const dome = (g, x, w, h) => {                                      // a drum, a dome and its lantern
    el('rect', { x: x - w / 2, y: H - h, width: w, height: h }, g);
    el('path', { d: `M ${x - w / 2 + 4} ${H - h} A ${w / 2 - 4} ${w / 2 - 4} 0 0 1 ${x + w / 2 - 4} ${H - h} Z` }, g);
    el('rect', { x: x - 5, y: H - h - w / 2 - 12, width: 10, height: 14 }, g);
    el('path', { d: `M ${x - 5} ${H - h - w / 2 - 12} L ${x} ${H - h - w / 2 - 26} L ${x + 5} ${H - h - w / 2 - 12} Z` }, g);
  };
  const obelisk = (g, x, w, h) => {                                   // a tapered shaft and its pyramidion
    el('rect', { x: x - w / 2 - 6, y: H - 12, width: w + 12, height: 12 }, g);
    el('path', { d: `M ${x - w / 2} ${H - 12} L ${x - w * .32} ${H - h} L ${x} ${H - h - w * .7} L ${x + w * .32} ${H - h} L ${x + w / 2} ${H - 12} Z` }, g);
  };
  const campanile = (g, x, w, h) => {                                 // a square tower, an open belfry, a small dome
    el('rect', { x: x - w / 2, y: H - h, width: w, height: h }, g);
    el('rect', { x: x - w / 2 - 3, y: H - h - 4, width: w + 6, height: 4 }, g);
    [-1, 0, 1].forEach((k) => el('rect', { x: x + k * (w / 2 - 3) - 3, y: H - h - 28, width: 6, height: 24 }, g));
    el('rect', { x: x - w / 2 - 3, y: H - h - 34, width: w + 6, height: 6 }, g);
    el('path', { d: `M ${x - w / 2} ${H - h - 34} A ${w / 2} ${w / 2} 0 0 1 ${x + w / 2} ${H - h - 34} Z` }, g);
    el('path', { d: `M ${x - 1.5} ${H - h - 34 - w / 2} L ${x} ${H - h - 54 - w / 2} L ${x + 1.5} ${H - h - 34 - w / 2} Z` }, g);
  };
  const rotunda = (g, x, w, h) => {                                   // a ring of columns under a shallow dome
    el('rect', { x: x - w / 2 - 6, y: H - 14, width: w + 12, height: 14 }, g);
    for (let k = 0; k < 6; k++) el('rect', { x: x - w / 2 + k * (w - 6) / 5, y: H - 14 - h, width: 6, height: h }, g);
    el('rect', { x: x - w / 2 - 4, y: H - 24 - h, width: w + 8, height: 10 }, g);
    el('path', { d: `M ${x - w / 2} ${H - 24 - h} Q ${x} ${H - 24 - h - w * .55} ${x + w / 2} ${H - 24 - h} Z` }, g);
  };
  const aqueduct = (g, x0, x1, y, n) => {                             // a row of arches
    const span = (x1 - x0) / n;
    let d = `M ${x0} ${H} L ${x0} ${y} L ${x1} ${y} L ${x1} ${H} Z`;
    for (let k = 0; k < n; k++) { const a = x0 + k * span + span * .18, b = x0 + (k + 1) * span - span * .18, r = (b - a) / 2; d += ` M ${a} ${H} L ${a} ${y + 14 + r} A ${r} ${r} 0 0 1 ${b} ${y + 14 + r} L ${b} ${H} Z`; }
    el('path', { d, 'fill-rule': 'evenodd' }, g);
  };
  obelisk(far, 330, 24, 170); dome(far, 600, 70, 70); campanile(far, 1010, 34, 110); temple(far, 470, 80, 50, 5);
  aqueduct(far, 380, 560, H - 70, 6);
  temple(near, 95, 150, 58, 7); dome(near, 250, 86, 84); campanile(near, 690, 40, 150);
  rotunda(near, 545, 70, 48); rotunda(near, 1110, 64, 60); dome(near, 1190, 60, 110);
  el('rect', { x: 0, y: H - 70, width: W, height: 70, fill: 'url(#fade)' }, fg);

  // ---- the tower: a slender fluted column on its steps, with brass rings and three slit windows
  const LIFT = 20;                                                    // the tower raised above the cut of the scene (its foot stays): its third window shows whole
  const tx = W - 320, cb = 622, ct = 392 - LIFT, wb = 148, wt = 124;   // column: bottom and top, widths there
  const half = (y) => (wb + (wt - wb) * (cb - y) / (cb - ct)) / 2;
  const T = el('g', { filter: 'url(#stone)' }, fg);
  const drum = (hw, y, h, sit) => {                                  // a short cylinder seen a little from above: its side, then its top
    const ry = QF * hw / 2;
    if (sit) el('path', { d: `M ${tx - hw} ${sit} A ${hw} ${ry} 0 0 0 ${tx + hw} ${sit}`, fill: 'none', stroke: '#6e6556', 'stroke-width': 3.5, opacity: .3 }, T);   // its shade on what carries it
    el('path', { d: `M ${tx - hw} ${y} L ${tx - hw} ${y + h} A ${hw} ${ry} 0 0 0 ${tx + hw} ${y + h} L ${tx + hw} ${y} Z`, fill: 'url(#marble)', stroke: '#8f8676', 'stroke-width': .8 }, T);
    el('ellipse', { cx: tx, cy: y, rx: hw, ry, fill: '#eee7d8', stroke: '#8f8676', 'stroke-width': .8 }, T);
  };
  [[H - 14, 116], [H - 28, 105], [H - 40, 94]].forEach(([y, hw], i, a) => drum(hw, y, H - y + 20, i && a[i - 1][0]));   // the round steps
  drum(86, cb + 8, H - 40 - cb - 8, H - 40); drum(80, cb, 8, cb + 8);   // the two tori of the round base
  const shaft = `M ${tx - half(cb)} ${cb} L ${tx - half(ct)} ${ct} L ${tx + half(ct)} ${ct} L ${tx + half(cb)} ${cb} A ${half(cb)} ${QF * half(cb) / 2} 0 0 1 ${tx - half(cb)} ${cb} Z`;   // its foot follows the round base
  el('path', { d: `M ${tx - half(cb)} ${cb} A ${half(cb)} ${ryOf(half(cb))} 0 0 0 ${tx + half(cb)} ${cb}`, fill: 'none', stroke: '#6e6556', 'stroke-width': 3.5, opacity: .35 }, T);   // its shade on the torus, along its bent foot
  el('path', { d: shaft, fill: 'url(#marble)' }, T);
  const sc = el('clipPath', { id: 'shaftClip' }, defs); el('path', { d: shaft }, sc);
  const SH = el('g', { 'clip-path': 'url(#shaftClip)' }, T);
  const NF = 10;
  for (let k = 1; k < NF; k++) {                                      // flutes: a shaded groove and its lit edge
    const f = k / NF, xb = tx - half(cb) + 2 * half(cb) * f, xt = tx - half(ct) + 2 * half(ct) * f;
    const foot = (x) => cb + ryOf(half(cb)) * Math.sqrt(Math.max(0, 1 - ((x - tx) / half(cb)) ** 2));   // down to the bent foot
    el('line', { x1: xb, y1: foot(xb), x2: xt, y2: ct, stroke: '#8f8676', 'stroke-width': 1.6, opacity: .45 }, SH);
    el('line', { x1: xb + 2.5, y1: foot(xb + 2.5), x2: xt + 2, y2: ct, stroke: '#fbf7ee', 'stroke-width': 1.2, opacity: .7 }, SH);
  }
  el('rect', { x: tx - wb, y: ct, width: 2 * wb, height: cb - ct + 10, fill: 'url(#towerShade)' }, SH);
  {   // age and shade on the shaft, under its brass: the rain washes verdigris down the marble
    let sd = 41; const rn = () => (sd = (sd * 16807) % 2147483647) / 2147483647;
    [ct, 471 - LIFT, 549 - LIFT].forEach((y) => {
      el('path', { d: ringSide(tx, half(y) + 1, y, 10), fill: 'url(#ao)' }, SH);
      for (let k = 0; k < 4; k++) {
        const th = (rn() - .5) * 2.6, hw = half(y), x = tx + hw * Math.sin(th), y0 = y + ryOf(hw) * Math.cos(th), w = (.8 + rn() * 1.1) * Math.cos(th), len = 24 + rn() * 60;
        el('path', { d: `M ${(x - w).toFixed(1)} ${y0.toFixed(1)} L ${(x + w).toFixed(1)} ${y0.toFixed(1)} L ${(x - (x - tx) * len * .0009).toFixed(1)} ${(y0 + len).toFixed(1)} Z`, fill: 'url(#streak)' }, SH);
      }
    });
  }
  [466 - LIFT, 544 - LIFT].forEach((y) => {                                         // brass rings around the shaft, half way between the windows
    const hO = half(y) + 2.5;                                       // a brass ring standing a little proud of the shaft: its side and its top
    el('path', { d: ringSide(tx, hO, y, 5), fill: 'url(#brass)', stroke: '#5e3f17', 'stroke-width': .5 }, T);
    el('path', { d: ringTop(tx, hO, half(y), y), fill: '#f6dc96' }, T);
  });
  [[410, 458], [488, 536], [566, 614]].map(([a, b]) => [a - LIFT, b - LIFT]).forEach(([y0, yb]) => {         // three arched windows of one size, evenly spaced, as on the night's tower
    const wx = tx, hw = 8, ya = y0 + hw;
    const arch = (w, dy = 0) => `M ${wx - w} ${yb + dy} L ${wx - w} ${ya} A ${w} ${w} 0 0 1 ${wx + w} ${ya} L ${wx + w} ${yb + dy} Z`;
    el('path', { d: arch(hw + 4, 2), fill: '#8f8676' }, T);                         // stone reveal
    el('path', { d: arch(hw + 1.5), fill: '#3a2a14' }, T);                          // brass frame (dark side)
    el('path', { d: arch(hw), fill: 'url(#pane)' }, T);
    el('path', { d: arch(hw), fill: '#ffffff', opacity: .15 }, T);
    el('path', { d: `M ${wx} ${ya - hw} L ${wx} ${yb} M ${wx - hw} ${ya + 8} L ${wx + hw} ${ya + 8}`, stroke: '#c9a24f', 'stroke-width': 1.1, fill: 'none' }, T);   // mullion and transom
    el('path', { d: arch(hw).replace(/ Z$/, ''), fill: 'none', stroke: '#c9a24f', 'stroke-width': 1.4 }, T);
    el('path', { d: `M ${wx - 3.5} ${ya - hw - 5} L ${wx + 3.5} ${ya - hw - 5} L ${wx + 2.5} ${ya - hw + 1} L ${wx - 2.5} ${ya - hw + 1} Z`, fill: '#e6dfd0', stroke: '#8f8676', 'stroke-width': .6 }, T);   // keystone
    el('rect', { x: wx - hw - 4, y: yb + 5.5, width: 2 * hw + 8, height: 5, fill: 'url(#ao)' }, T);   // the sill's shade on the shaft,
    [-1, 1].forEach((sg) => { const x = wx + sg * (hw + 3.5); el('path', { d: `M ${x - 1.3} ${yb + 5.5} L ${x + 1.3} ${yb + 5.5} L ${x} ${yb + 22} Z`, fill: 'url(#streak)' }, T); });   // and the streaks at its ends
    el('rect', { x: wx - hw - 5, y: yb + 2, width: 2 * hw + 10, height: 3.5, fill: '#e6dfd0', stroke: '#8f8676', 'stroke-width': .6 }, T);   // sill
  });
  // the capital: a brass necking, a flared echinus, the abacus
  {   // the necking and the echinus are round: their edges bend; the abacus above is a square slab
    const hn = wt / 2 + 3, he = wt / 2 + 20;
    el('path', { d: `M ${tx - hn} ${ct - 8} Q ${tx - hn - 3} ${ct - 16} ${tx - he} ${ct - 20} Q ${tx} ${ct - 20 + QF * he} ${tx + he} ${ct - 20} Q ${tx + hn + 3} ${ct - 16} ${tx + hn} ${ct - 8} Q ${tx} ${ct - 8 + QF * hn} ${tx - hn} ${ct - 8} Z`, fill: 'url(#marble)', stroke: '#8f8676', 'stroke-width': .8 }, T);
    const ec = el('clipPath', { id: 'echClip' }, defs); el('path', { d: `M ${tx - hn} ${ct - 8} Q ${tx - hn - 3} ${ct - 16} ${tx - he} ${ct - 20} L ${tx + he} ${ct - 20} Q ${tx + hn + 3} ${ct - 16} ${tx + hn} ${ct - 8} Q ${tx} ${ct - 8 + QF * hn} ${tx - hn} ${ct - 8} Z` }, ec);
    el('path', { d: ringSide(tx, he, ct - 20, 9), fill: 'url(#ao)', 'clip-path': 'url(#echClip)' }, T);   // the abacus' shade on the echinus
    el('path', { d: ringSide(tx, hn, ct - 8, 8), fill: 'url(#brass)', filter: 'url(#patina)' }, T);
  }
  const ab = ct - 30, hA = wt / 2 + 20;                               // top of the abacus; it is round, as wide as the echinus' top,
  el('path', { d: ringSide(tx, hA, ab, 10), fill: 'url(#marble)', stroke: '#c9a24f', 'stroke-width': 1.3 }, T);   // so its bent bottom edge sits on it
  el('ellipse', { cx: tx, cy: ab, rx: hA, ry: ryOf(hA), fill: '#eee7d8', stroke: '#c9a24f', 'stroke-width': 1.3 }, T);
  lg('footMist', 0, 0, 0, 1, [[0, '#efe2c4', 0], [1, '#efe2c4', .9]]);
  el('rect', { x: tx - 140, y: H - 90, width: 280, height: 90, fill: 'url(#footMist)' }, fg);   // its foot lost in the haze, like the city

  // ---- the clock: a brass sphere set into a collar on the capital, as the globe is at night; the dial is sunk
  // into its face. A finial carries the blue rune stone of the night's hoop.
  const gx = tx, gy = 226 - LIFT, RS = 138, RD = 104, RI = 88, K = 1, cosE = 0;   // the dial and its mechanism seen straight on, centred behind the window
  rg('globe', [[0, '#fff0c4'], [.35, '#d6a24c'], [.75, '#8a5a24'], [1, '#3a2410']], { cx: .34, cy: .3, r: .8 });
  lg('recess', 0, 0, 1, 1, [[0, '#3a2410'], [.5, '#8a5a24'], [1, '#f1d48a']]);   // the inner wall of the hole: in shade at the top left
  const CK = el('g', {}, fg);
  // the finial, on top of the sphere: a small ring, a tapering stem, a little brass sphere, then a needle with two
  // collars, broken by an almond-shaped frame that holds the blue rune stone of the night's hoop
  const fy = gy - RS, ky = fy - 54, L = 13;                           // short enough to stay in the picture
  el('path', { d: `M ${gx - 1.5} ${fy - 33} L ${gx - 1.2} ${ky + L} L ${gx + 1.2} ${ky + L} L ${gx + 1.5} ${fy - 33} Z M ${gx - 1} ${ky - L} L ${gx} ${fy - 82} L ${gx + 1} ${ky - L} Z`, fill: 'url(#brassH)' }, CK);
  el('ellipse', { cx: gx, cy: fy - 37, rx: 3.4, ry: 1.5, fill: 'url(#brass)', stroke: '#3b2410', 'stroke-width': .5 }, CK);
  el('circle', { cx: gx, cy: fy - 82, r: 2, fill: 'url(#brass)', stroke: '#3b2410', 'stroke-width': .5 }, CK);
  const lens = `M ${gx} ${ky - L} C ${gx + 7} ${ky - L / 2} ${gx + 7} ${ky + L / 2} ${gx} ${ky + L} C ${gx - 7} ${ky + L / 2} ${gx - 7} ${ky - L / 2} ${gx} ${ky - L} Z`;
  el('path', { d: lens, fill: 'none', stroke: '#5e3f17', 'stroke-width': 3.4 }, CK);
  el('path', { d: lens, fill: 'none', stroke: 'url(#brassH)', 'stroke-width': 2 }, CK);
  el('path', { d: `M ${gx} ${ky - 6.5} L ${gx + 3.4} ${ky} L ${gx} ${ky + 6.5} L ${gx - 3.4} ${ky} Z`, fill: '#7fe3ff', filter: 'url(#gN)' }, fg);
  el('circle', { cx: gx, cy: fy - 27, r: 6.5, fill: 'url(#globe)', stroke: '#3b2410', 'stroke-width': .6 }, CK);
  el('path', { d: `M ${gx - 7} ${fy - 3} C ${gx - 7} ${fy - 10} ${gx - 2.5} ${fy - 15} ${gx - 2.2} ${fy - 21} L ${gx + 2.2} ${fy - 21} C ${gx + 2.5} ${fy - 15} ${gx + 7} ${fy - 10} ${gx + 7} ${fy - 3} Z`, fill: 'url(#brassH)', stroke: '#3b2410', 'stroke-width': .6 }, CK);
  el('path', { d: ringSide(gx, 11, fy - 3, 4), fill: 'url(#brass)', stroke: '#3b2410', 'stroke-width': .6 }, CK);
  el('path', { d: ringTop(gx, 11, 7, fy - 3), fill: '#f6dc96' }, CK); el('path', { d: ringTopEdges(gx, 11, 7, fy - 3), fill: 'none', stroke: '#8a5e24', 'stroke-width': .4 }, CK);
  // the sphere, engraved with meridians and parallels; only its rim shows around the dial
  const ac = el('clipPath', { id: 'aboveCollar' }, defs); el('rect', { x: 0, y: 0, width: W, height: ab }, ac);
  const cy0 = gy + RS * .74, sec = Math.sqrt(RS * RS - (cy0 - 3 - gy) ** 2), cw = sec + 9;   // the collar's top, where the sphere sinks into it: its rim's inner edge is the sphere's section there
  { const f = el('filter', { id: 'soft2d', x: '-20%', y: '-50%', width: '140%', height: '200%' }, defs); el('feGaussianBlur', { stdDeviation: 1 }, f); }
  const annulus = (hwO, hwI, y) => `M ${gx - hwO} ${y} A ${hwO} ${ryOf(hwO)} 0 1 0 ${gx + hwO} ${y} A ${hwO} ${ryOf(hwO)} 0 1 0 ${gx - hwO} ${y} Z M ${gx - hwI} ${y} A ${hwI} ${ryOf(hwI)} 0 1 0 ${gx + hwI} ${y} A ${hwI} ${ryOf(hwI)} 0 1 0 ${gx - hwI} ${y} Z`;
  el('path', { d: annulus(cw + 2, cw - 8, cy0 - 3), fill: '#e8cc84', 'fill-rule': 'evenodd', stroke: '#8a5e24', 'stroke-width': .4 }, CK);   // the rim goes round behind the sphere
  const SP = el('g', { 'clip-path': 'url(#aboveCollar)' }, CK);
  el('circle', { cx: gx, cy: gy, r: RS, fill: 'url(#globe)', filter: 'url(#patina)' }, SP);   // its brass, tarnished
  const gc0 = el('clipPath', { id: 'sphereClip' }, defs); el('circle', { cx: gx, cy: gy, r: RS }, gc0);
  const EN = el('g', { 'clip-path': 'url(#sphereClip)', fill: 'none', stroke: '#3b2410', 'stroke-width': 1, opacity: .4 }, SP);
  [.88, .96].forEach((f) => [-1, 1].forEach((sg) => el('ellipse', { cx: gx, cy: gy, rx: f * RS, ry: RS }, EN)));
  [-.9, -.83, .83, .9].forEach((f) => { const r = RS * Math.sqrt(1 - f * f), y = gy + f * RS; el('path', { d: `M ${gx - r} ${y} A ${r} ${ryOf(r)} 0 0 0 ${gx + r} ${y}` }, EN); });   // parallels: the sphere is opaque, only their near half shows
  // its shading: a darker rim away from the light, a glint, the shade where it sinks into the collar
  rg('sphereShade', [[0, '#000', 0], [.55, '#000', 0], [.82, '#1a0e04', .28], [1, '#1a0e04', .62]], { cx: .38, cy: .34, r: .72 });
  rg('glint', [[0, '#fffbe8', .9], [1, '#fffbe8', 0]]);
  rg('contact', [[0, '#1a0e04', .55], [1, '#1a0e04', 0]]);
  el('circle', { cx: gx, cy: gy, r: RS, fill: 'url(#sphereShade)' }, SP);
  const TAR = el('g', { 'clip-path': 'url(#sphereClip)' }, SP);       // age: the rain runs down the sphere along its meridians, from its top and from the finial's foot
  for (let k = 0; k < 300; k++) rnd();                                // (the draws the old tarnish spots used: the rest of the picture keeps its own)
  {
    let sd = 53; const rn = () => (sd = (sd * 16807) % 2147483647) / 2147483647;
    const drip = (x, y, dphi, w, col, op) => el('path', { d: meridianDrip(gx, gy, RS, x, y, dphi), fill: 'none', stroke: col, 'stroke-width': w, 'stroke-linecap': 'round', opacity: op }, TAR);
    for (let k = 0; k < 9; k++) { const lo = (rn() - .5) * 2.8, la = 1.25 + rn() * .2; drip(gx + RS * Math.sin(lo) * Math.cos(la), gy - RS * Math.sin(la), .3 + rn() * .5, 1.5 + rn() * 2.2, '#2a2010', .06 + rn() * .06); }
    [-9, -4, 3, 8].forEach((dx) => { drip(gx + dx, gy - RS + .6, .12 + rn() * .14, 1.2, '#241a0c', .2); if (rn() < .7) drip(gx + dx + 1.1, gy - RS + .6, .08 + rn() * .06, .8, '#4f7a62', .32); });
  }
  rg('skyBounce', [[0, '#cfe4f6', .22], [.6, '#cfe4f6', .07], [1, '#cfe4f6', 0]]);
  el('ellipse', { cx: gx + RS * .74, cy: gy + RS * .22, rx: 44, ry: 70, fill: 'url(#skyBounce)', transform: `rotate(-24 ${gx + RS * .74} ${gy + RS * .22})` }, TAR);   // the sky, on its shaded side
  el('ellipse', { cx: gx + 2, cy: gy - RS + 3.2, rx: 16, ry: 3, fill: '#1a0e04', opacity: .32 }, TAR);   // the shade of the finial's foot
  el('ellipse', { cx: gx - RS * .6, cy: gy - RS * .69, rx: 20, ry: 9, fill: 'url(#glint)', transform: `rotate(-42 ${gx - RS * .6} ${gy - RS * .69})` }, SP);
  el('ellipse', { cx: gx + 6, cy: gy + RS * .78, rx: RS * .8, ry: 24, fill: 'url(#contact)', 'clip-path': 'url(#sphereClip)' }, SP);
  el('circle', { cx: gx, cy: gy, r: RS, fill: 'none', stroke: '#3b2410', 'stroke-width': 1.6 }, SP);
  // ---- the dial, sunk into the sphere: the shade of the hole, its lit inner wall, the bezel, the runes
  const DL = el('g', { transform: `translate(${gx} ${gy}) scale(1 ${K})` }, fg);
  el('circle', { r: RD + 13, fill: 'none', stroke: '#2a1a0a', 'stroke-width': 5, opacity: .35 }, DL);
  el('circle', { r: RD + 9, fill: 'url(#recess)', stroke: '#2a1a0a', 'stroke-width': 1 }, DL);
  el('circle', { r: RD + 4, fill: 'url(#bezel)', stroke: '#3b2410', 'stroke-width': .8 }, DL);
  for (let k = 0; k < 24; k++) { const a = k * Math.PI / 12; el('circle', { cx: (RD + 2) * Math.cos(a), cy: (RD + 2) * Math.sin(a), r: .9, fill: '#3b2410' }, DL); }
  el('circle', { r: RD, fill: 'url(#enamel)', stroke: '#5e3f17', 'stroke-width': .8 }, DL);
  rg('lipShade', [[0, '#000', 0], [.84, '#000', 0], [1, '#2a1a0a', .5]], { cx: .56, cy: .58, r: .56 });
  el('circle', { r: RD, fill: 'url(#lipShade)' }, DL);                // the lip of the hole shades the top left of the enamel
  for (let k = 0; k < 60; k++) {
    const a = k * Math.PI / 30, r0 = k % 5 ? RD - 3.5 : RD - 6;
    el('line', { x1: r0 * Math.cos(a), y1: r0 * Math.sin(a), x2: (RD - 1.2) * Math.cos(a), y2: (RD - 1.2) * Math.sin(a), stroke: '#5e3f17', 'stroke-width': k % 5 ? .5 : 1.1 }, DL);
  }
  // runes, one per hour, drawn in a box of ±1: stems, branches, arcs, and a dot or a lozenge as ornament;
  // engraved: a dark stroke with a light edge below it
  const RUNES = [
    'M0 -1V1M-.55 -.3H.55M-.42 -1L0 -.62L.42 -1',
    'M0 -1V1M0 -.55Q.45 -.7 .6 -1.05M0 -.05Q.45 -.2 .6 -.55',
    'M-.35 1V-1Q.6 -.8 .1 -.3Q.65 0 -.35 .45',
    'M0 1V-1M-.55 -.6L0 -.05L.55 -.6',
    'M-.5 -1L.5 1M.5 -1L-.5 1M-.6 0H.6',
    'M0 -1V1M0 -1A.5 .5 0 0 1 0 0M0 0L.5 .6',
    'M0 -1V1M-.5 -.55Q0 -.15 .5 -.55M-.5 .35Q0 .75 .5 .35',
    'M0 -1L.55 0L0 1L-.55 0ZM0 -.45V.45',
    'M0 1V-1M-.55 -1L0 -.45L.55 -1M-.4 .55Q0 .25 .4 .55',
    'M-.5 -.85Q0 -1.15 .5 -.85M0 -1V1M-.5 .85Q0 1.15 .5 .85',
    'M0 -1V1M0 .05L.55 -.45M0 .05L-.55 -.45M0 .55L.45 1',
    'M-.5 1L0 -1L.5 1M-.3 .2H.3',
  ];
  const DOTS = [[0, 1.35], [0, 1.35], [.6, .75], [0, 1.35], [0, -1.35], [-.5, .9], [0, 1.35], [0, 1.35], [0, -1.35], [0, 0], [-.5, 1], [0, -1.35]];
  const rr = (RI + RD - 6) / 2, s7 = 5.2;
  RUNES.forEach((d, j) => {
    const a = -Math.PI / 2 + j * Math.PI / 6;
    const g = el('g', { transform: `translate(${(rr * Math.cos(a)).toFixed(1)} ${(rr * Math.sin(a)).toFixed(1)}) rotate(${(a * 180 / Math.PI + 90).toFixed(1)}) scale(${s7})` }, DL);
    el('path', { d, transform: 'translate(.09 .1)', fill: 'none', stroke: '#fffaf0', 'stroke-width': .18, 'stroke-linecap': 'round', 'stroke-linejoin': 'round' }, g);
    el('path', { d, fill: 'none', stroke: '#4a3418', 'stroke-width': .2, 'stroke-linecap': 'round', 'stroke-linejoin': 'round' }, g);
    const [dx, dy] = DOTS[j];
    if (dx || dy) el('path', { d: `M ${dx} ${dy - .22} L ${dx + .16} ${dy} L ${dx} ${dy + .22} L ${dx - .16} ${dy} Z`, fill: '#b8873a' }, g);   // a small gilded lozenge
  });
  el('circle', { r: RI, fill: 'url(#lapis)' }, DL);
  for (let k = 0; k < 40; k++) { const r = RI * .96 * Math.sqrt(rnd()), a = rnd() * 2 * Math.PI; el('circle', { cx: r * Math.cos(a), cy: r * Math.sin(a), r: .35 + rnd() * .9, fill: '#e8c66a', opacity: .3 + rnd() * .5 }, DL); }
  rg('underGears', [[0, '#01040e', 1], [.4, '#030a1c', .95], [.65, '#06122c', .65], [.85, '#0a1a3a', .25], [1, '#0a1a3a', 0]]);
  el('circle', { r: 68, fill: 'url(#underGears)' }, DL);             // a deeper blue right behind the gears
  // age: the enamel yellowed in patches, a few hairline cracks
  for (let k = 0; k < 9; k++) { const a = rnd() * 2 * Math.PI, r = RI + (RD - RI) * rnd(); el('circle', { cx: r * Math.cos(a), cy: r * Math.sin(a), r: 4 + rnd() * 8, fill: '#c9a560', opacity: .08 + rnd() * .08 }, DL); }
  for (let k = 0; k < 5; k++) {
    const a = rnd() * 2 * Math.PI, r = RI + 2 + (RD - RI - 4) * rnd(); let d = `M ${(r * Math.cos(a)).toFixed(1)} ${(r * Math.sin(a)).toFixed(1)}`;
    for (let j = 1; j < 4; j++) { const b = a + j * .03 * (rnd() - .3), q = r + (rnd() - .5) * 4; d += ` L ${(q * Math.cos(b)).toFixed(1)} ${(q * Math.sin(b)).toFixed(1)}`; }
    el('path', { d, fill: 'none', stroke: '#6e5a3a', 'stroke-width': .35, opacity: .5 }, DL);
  }
  // the collar on the abacus, in front of the sphere and of the bottom of the dial
  const collar = `M ${gx - cw} ${cy0} A ${cw} ${ryOf(cw)} 0 0 0 ${gx + cw} ${cy0} L ${gx + hA + 2} ${ab} A ${hA + 2} ${ryOf(hA + 2)} 0 0 1 ${gx - hA - 2} ${ab} Z`;   // its base sits on the abacus
  el('path', { d: collar, fill: 'url(#marble)', stroke: '#c9a24f', 'stroke-width': 1.4, filter: 'url(#stone)' }, fg);
  lg('collarShade', 0, 0, 0, 1, [[0, '#2a1a0a', .4], [.6, '#2a1a0a', 0]]);
  el('path', { d: collar, fill: 'url(#collarShade)' }, fg);   // under the sphere
  el('path', { d: ringSide(gx, cw + 2, cy0 - 3, 6), fill: 'url(#brass)', filter: 'url(#patina)' }, fg);   // the brass rim of the collar: its side (its ends are round, no edge there),
  el('path', { d: `M ${gx - cw - 2} ${cy0 + 3} A ${cw + 2} ${ryOf(cw + 2)} 0 0 0 ${gx + cw + 2} ${cy0 + 3}`, fill: 'none', stroke: '#5e3f17', 'stroke-width': .6 }, fg);
  el('path', { d: ringTop(gx, cw + 2, cw - 8, cy0 - 3), fill: '#f6dc96' }, fg); el('path', { d: ringTop(gx, cw + 2, cw - 8, cy0 - 3), fill: 'url(#rimShade)' }, fg); el('path', { d: ringTopEdges(gx, cw + 2, cw - 8, cy0 - 3), fill: 'none', stroke: '#8a5e24', 'stroke-width': .4 }, fg);   // and its top, up to the sphere
  el('path', { d: `M ${gx + cw - 8} ${cy0 - 3} A ${cw - 8} ${ryOf(cw - 8)} 0 0 1 ${gx - cw + 8} ${cy0 - 3}`, fill: 'none', stroke: '#3b2410', 'stroke-width': 2.4, opacity: .35, filter: 'url(#soft2d)' }, fg);   // the shade where the sphere goes in


  // ---- the orrery, in its own units (scale S), centred on the dial
  const S = .56, m = 1.8, Ns = 12, rings = [28, 44, 62], dirs = [62, 182, 302];   // pinions of 8, 16 and 25 teeth
  const A = [78.6, 106.3, 133.6];                                           // radius of each stone: a ∝ ring^(2/3), Kepler III
  const Z = [44, 28, 12], GT = 6;                                     // front of each level, gear thickness
  const lift = (z) => z * cosE;                                       // screen shift of a part z in front of the dial (cosE < 0, so the shift is downwards)
  const C = { x: 0, y: 0 };
  const proj = (x, y) => [x, y * K];
  const persp = (parent) => el('g', { transform: `scale(1 ${K})` }, parent);
  const ROOT = el('g', { transform: `translate(${gx} ${gy}) scale(${S})` }, mech);
  const TINT = [['#d9c58e', '#a8853e', '#4f3a1a'], ['#d1a387', '#8f5a3e', '#432414'], ['#d3d7d8', '#8b9296', '#3a3f43']];   // gold, copper, steel, aged
  {   // oxidation spots, as a pattern that turns with each gear (a filter would be recomputed at every frame)
    const pat = el('pattern', { id: 'rust', width: 70, height: 70, patternUnits: 'userSpaceOnUse' }, defs);
    for (let k = 0; k < 16; k++) el('circle', { cx: rnd() * 70, cy: rnd() * 70, r: .8 + rnd() * 3.2, fill: rnd() < .5 ? '#2a1a0a' : '#3d5a4a', opacity: .18 + rnd() * .2 }, pat);
  }
  TINT.forEach((t, k) => lg('ch' + k, 0, 0, 1, 1, [[0, t[0]], [.55, t[1]], [1, t[2]]]));
  lg('sunG', 0, 0, 1, 1, [[0, '#dcc890'], [.5, '#a8853e'], [1, '#4f3a1a']]);
  filt('glow', (f) => { el('feGaussianBlur', { stdDeviation: 2.5, result: 'b' }, f); const mg = el('feMerge', {}, f); el('feMergeNode', { in: 'b' }, mg); el('feMergeNode', { in: 'SourceGraphic' }, mg); }, '-100%', '300%');

  // ---- gears
  // the teeth must interlock where the gears touch (direction d of the pinion): a gap of the sun faces a tooth of the
  // pinion, and a tooth of the pinion faces a gap of the ring. The three directions are 120° = 4 sun teeth apart.
  const deg = Math.PI / 180, phiS = dirs[0] * deg - Math.PI / Ns;
  function extGear(parent, cx, cy, N, fill, hole = true, bore = 0) {
    const rp = m * N / 2, ra = rp + m, rf = rp - 1.25 * m, g = el('g', {}, parent);
    let d = bore ? `M ${cx + bore} ${cy} A ${bore} ${bore} 0 1 0 ${cx - bore} ${cy} A ${bore} ${bore} 0 1 0 ${cx + bore} ${cy} Z ` : '';
    for (let k = 0; k < N; k++) {
      const a0 = (k / N) * 2 * Math.PI, w = Math.PI / N;
      [[rf, a0 - w * .55], [ra, a0 - w * .25], [ra, a0 + w * .25], [rf, a0 + w * .55]].forEach(([r, a], j) => { d += (k + j === 0 ? 'M' : 'L') + (cx + r * Math.cos(a)).toFixed(2) + ' ' + (cy + r * Math.sin(a)).toFixed(2) + ' '; });
    }
    el('path', { d: d + 'Z', fill, 'fill-rule': 'evenodd', stroke: '#2a1a0a', 'stroke-width': 1, 'stroke-linejoin': 'round' }, g);
    if (N > 14 && !bore) for (let k = 0; k < 4; k++) { const a = k * Math.PI / 2 + .4; el('circle', { cx: cx + rf * .55 * Math.cos(a), cy: cy + rf * .55 * Math.sin(a), r: rf * .17, fill: '#1a0e06', opacity: .5 }, g); }
    if (hole) el('circle', { cx, cy, r: Math.max(3, rf * .22), fill: '#1a0e06' }, g);
    return g;
  }
  function ringGear(parent, cx, cy, N, fill, band) {
    const rp = m * N / 2, ri = rp - m, rr2 = rp + 1.25 * m, ro = rr2 + band, g = el('g', {}, parent);
    let d = `M ${cx + ro} ${cy} A ${ro} ${ro} 0 1 0 ${cx - ro} ${cy} A ${ro} ${ro} 0 1 0 ${cx + ro} ${cy} Z `;
    for (let k = 0; k < N; k++) {
      const a0 = (k / N) * 2 * Math.PI, w = Math.PI / N;
      [[rr2, a0 - w * .55], [ri, a0 - w * .25], [ri, a0 + w * .25], [rr2, a0 + w * .55]].forEach(([r, a], j) => { d += (k + j === 0 ? 'M' : 'L') + (cx + r * Math.cos(a)).toFixed(2) + ' ' + (cy + r * Math.sin(a)).toFixed(2) + ' '; });
    }
    el('path', { d: d + 'Z', fill, 'fill-rule': 'evenodd', stroke: '#2a1a0a', 'stroke-width': 1 }, g);
    return g;
  }
  // a gear with its thickness: copies of its outline, darker, stacked behind its front face. z = height of the front face.
  function solid(parent, z, thick, build, fill, side) {
    const lv = el('g', { transform: `translate(0 ${(-lift(z) / K).toFixed(2)})` }, parent), parts = [];
    const steps = lift(thick) ? Math.max(2, Math.ceil(Math.abs(lift(thick)) / 3)) : 0;   // seen straight on, a gear hides its own thickness: no copies behind it
    for (let j = steps; j >= 1; j--) parts.push(build(el('g', { transform: `translate(0 ${(lift(thick) * j / steps / K).toFixed(2)})` }, lv), side));
    parts.push(build(lv, fill), build(lv, 'url(#rust)'));
    return { lv, setAttribute: (a, v) => parts.forEach((q) => q.setAttribute(a, v)) };
  }
  const mix = (a, b, f) => '#' + [0, 2, 4].map((o) => Math.round(parseInt(a.substr(o + 1, 2), 16) * (1 - f) + parseInt(b.substr(o + 1, 2), 16) * f).toString(16).padStart(2, '0')).join('');
  // a near-sphere with polished facets, seen nearly face on; draw(t) turns it slowly
  const Vw = [0, cosE, K];
  const LATS = [-90, -38, 8, 50, 90].map((d) => d * Math.PI / 180), NL = 7;
  function orb(parent, cx, cy, rad, dark, light, Lv, edge) {
    const fs = [];
    for (let b = 0; b < LATS.length - 1; b++) for (let k = 0; k < NL; k++) fs.push({ b, k, p: el('path', { stroke: edge, 'stroke-width': .3, 'stroke-opacity': .35 }, parent) });
    const ln = Math.hypot(...Lv), L = Lv.map((v) => v / ln);
    return function (t) {
      const spin = t * .35;
      const P3 = (la, lo) => [Math.cos(la) * Math.cos(lo + spin), Math.cos(la) * Math.sin(lo + spin), Math.sin(la)];
      fs.forEach((f) => {
        const off = (f.b % 2) * Math.PI / NL, l0 = 2 * Math.PI * f.k / NL + off, l1 = l0 + 2 * Math.PI / NL;
        const pts = [P3(LATS[f.b], l0), P3(LATS[f.b], l1), P3(LATS[f.b + 1], l1), P3(LATS[f.b + 1], l0)];
        const n = [0, 1, 2].map((i) => pts.reduce((a, q) => a + q[i], 0)); const nn = Math.hypot(...n); n.forEach((v, i) => n[i] = v / nn);
        if (n[0] * Vw[0] + n[1] * Vw[1] + n[2] * Vw[2] < 0) { f.p.setAttribute('d', ''); return; }
        const lit = Math.max(0, n[0] * L[0] + n[1] * L[1] + n[2] * L[2]);
        f.p.setAttribute('d', 'M ' + pts.map(([x, y, z]) => `${(cx + rad * x).toFixed(2)} ${(cy + rad * (y * K - z * cosE)).toFixed(2)}`).join(' L ') + ' Z');
        f.p.setAttribute('fill', mix(dark, light, .08 + .87 * lit * lit));
      });
    };
  }
  // precious stones instead of planets: small polished spheres, lit from the upper left like the rest of the
  // picture, held by claws at the end of the arm (topaz, ruby, emerald)
  const STC = [['#5a3206', '#ffd98a'], ['#4a0610', '#ff8a9a'], ['#063a22', '#7fe8b8']];      // shade, light
  function stone(parent, k) {
    const g = el('g', {}, parent), rs = 7.5;
    g.draw = orb(el('g', {}, g), 0, 0, rs, STC[k][0], STC[k][1], [-.5, -.35, .8], '#ffffff');
    el('ellipse', { cx: -rs * .35, cy: -rs * .45, rx: rs * .2, ry: rs * .12, fill: '#fff', opacity: .8, transform: `rotate(-35 ${-rs * .35} ${-rs * .45})` }, g);   // polished highlight
    const sp = el('g', {}, g);
    [-75, -35, 35, 75].forEach((d) => { const a = d * Math.PI / 180; el('path', { d: `M ${rs + 3} 0 Q ${rs + 1} ${(rs * .9 * Math.sin(a)).toFixed(1)} ${(rs * Math.cos(a) * .55).toFixed(1)} ${(rs * Math.sin(a) * 1.02).toFixed(1)}`, fill: 'none', stroke: '#a8853e', 'stroke-width': 1.3, 'stroke-linecap': 'round' }, sp); });
    el('circle', { cx: rs + 3, cy: 0, r: 2.6, fill: '#d9c58e', stroke: '#3b2410', 'stroke-width': .5 }, sp);
    g.spider = sp;
    return g;
  }
  // the mechanism, aged; levels from the back: steel (outer ring), copper, gold (inner ring, in front)
  const MECH = persp(ROOT);
  const chains = [], goldPin = el('g', {}, MECH);
  [2, 1, 0].forEach((k) => {
    const Nr = rings[k], Np = (Nr - Ns) / 2, dist = m * (Ns + Np) / 2, z = Z[k];
    const a = dirs[k] * Math.PI / 180, px = C.x + dist * Math.cos(a), py = C.y + dist * Math.sin(a);
    const ring = solid(MECH, z, GT, (g, f) => ringGear(g, C.x, C.y, Nr, f, 7), `url(#ch${k})`, TINT[k][2]);
    const pin = solid(k === 0 ? goldPin : MECH, z, GT, (g, f) => extGear(g, px, py, Np, f), k === 0 ? 'url(#sunG)' : `url(#ch${k})`, TINT[k][2]);
    const top = el('g', { transform: `translate(0 ${(-lift(z) / K).toFixed(2)})` }, MECH);
    el('circle', { cx: px, cy: py, r: 4, fill: '#bfa565', stroke: '#2a1a0a', 'stroke-width': 1 }, top);
    const root = m * Nr / 2 + 1.25 * m + 7;
    const foot = el('g', {}, top);                                   // the arm's foot: a riveted clasp whose claws grip the ring, as at the stone's end
    [-62, -28, 28, 62].forEach((d) => { const a = d * Math.PI / 180; el('path', { d: `M 4 0 Q 2.5 ${(6 * Math.sin(a)).toFixed(1)} ${(-5 * Math.cos(a) * .6 - 1).toFixed(1)} ${(6.5 * Math.sin(a)).toFixed(1)}`, fill: 'none', stroke: '#a8853e', 'stroke-width': 1.5, 'stroke-linecap': 'round' }, foot); });
    el('circle', { r: 3.4, fill: `url(#ch${k})`, stroke: '#3b2410', 'stroke-width': .7 }, foot);
    el('circle', { r: 1.1, fill: '#3b2410' }, foot);
    chains[k] = { Nr, Np, ring, pin, px, py, root, foot, z, phiP: dirs[k] * deg + Math.PI, phiR: dirs[k] * deg - (Np % 2 ? 0 : Math.PI / Nr), arm0: k * 2.1 };   // tooth of the pinion towards the sun; facing it on the ring side, a tooth (even pinion) or a gap (odd)
  });
  // the sun gear: one thick gear, from the steel level to the front of the gold one, meshing with the three pinions:
  // its teeth run along its whole thickness, so the copper and steel pinions behind mesh with them too
  const SZ = Z[0], SB = Z[2] - GT;
  const sunGear = solid(MECH, SZ, SZ - SB, (g, f) => extGear(g, C.x, C.y, Ns, f, false), 'url(#sunG)', '#5e4822');
  const TOPS = persp(ROOT); TOPS.append(sunGear.lv); TOPS.append(goldPin);   // in front of the copper and steel levels

  // ---- the gem, at the heart of the mechanism, set on the front of the sun gear
  const gx0 = C.x, gyc = C.y - lift(SZ), gy0 = gyc + lift(10);
  rg('gemCore', [[0, '#ffffff'], [1, '#bff6ff', 0]]);
  rg('gemGlow', [[0, '#e8fbff', .75], [.25, '#7fe3ff', .45], [.6, '#4fd2ff', .12], [1, '#4fd2ff', 0]]);
  const gemGlow = el('circle', { cx: gx0, cy: gyc, r: 34, fill: 'url(#gemGlow)' }, ROOT);         // its light over the gears
  const arcs = el('g', { filter: 'url(#glow)' }, ROOT);
  const gr = 7, gy0b = gyc;
  el('circle', { cx: gx0, cy: gy0b, r: gr + 1.2, fill: 'url(#sunG)', stroke: '#4f3a1a', 'stroke-width': .6 }, ROOT);   // its setting, in the gold of the gears, inside the roots of the sun gear
  const GEM = el('g', {}, ROOT);
  const drawGem = orb(el('g', {}, GEM), gx0, gy0b, gr, '#0a3a70', '#c8f6ff', [-.45, -.35, .82], '#ffffff');
  drawGem(0);
  const core = el('circle', { cx: gx0, cy: gy0b, r: gr * .75, fill: 'url(#gemCore)', opacity: .3 }, GEM);
  el('ellipse', { cx: gx0 - gr * .38, cy: gy0b - gr * .42, rx: gr * .22, ry: gr * .12, fill: '#fff', opacity: .85, transform: `rotate(-30 ${gx0 - gr * .38} ${gy0b - gr * .42})` }, GEM);
  const sparkles = [[-5, -8], [5, -2], [-3, 4], [6, 3]].map(([dx, dy], k) => ({ s4: el('path', { d: 'M 0 -5 C .6 -.6 .6 -.6 5 0 C .6 .6 .6 .6 0 5 C -.6 .6 -.6 .6 -5 0 C -.6 -.6 -.6 -.6 0 -5 Z', fill: '#fff' }, ROOT), dx, dy, ph: k * 1.5 }));

  // each stone is fixed to its ring by a rigid arm, in the plane of the ring: the hands of the clock
  const STONES = el('g', {}, ROOT);
  [2, 1, 0].forEach((k) => { const c = chains[k]; c.arm = el('line', { stroke: TINT[k][2], 'stroke-width': 4, 'stroke-linecap': 'round' }, STONES); c.st = stone(STONES, k); });   // by level: steel at the back, gold in front

  // ---- the case and its window: the rim of the case darkens the inside; in front, a stained-glass window of thin
  // leads in a swirl of curved petals with a leaf in each, faintly tinted and clear in the middle, through which the
  // mechanism and the stones are seen
  const GW = el('g', { transform: `translate(${gx} ${gy}) scale(1 ${K})` }, front);
  rg('caseShade', [[0, '#000', 0], [.7, '#000', 0], [.9, '#0a1020', .3], [1, '#0a1020', .55]]);
  lg('sheen', 0, 0, 1, 1, [[0, '#fff', 0], [.36, '#fff', 0], [.44, '#fff', .2], [.5, '#fff', .04], [.56, '#fff', .12], [.64, '#fff', 0], [1, '#fff', 0]]);
  el('circle', { r: RI, fill: 'url(#caseShade)' }, GW);
  const r1 = 20, NP = 10, TW = 1.25, PT = ['#ffd98a', '#7fe3ff', '#ff9aa8', '#9ff0c8', '#c9b6ff'];
  const spiral = (k, r) => -Math.PI / 2 + 2 * Math.PI * k / NP + TW * Math.pow((r - r1) / (RI - r1), 1.3);   // the angle of lead k at radius r
  const pt = (r, a) => `${(r * Math.cos(a)).toFixed(2)} ${(r * Math.sin(a)).toFixed(2)}`;
  const along = (k, back) => { const rs = Array.from({ length: 13 }, (_, i) => r1 + (RI - r1) * i / 12); if (back) rs.reverse(); return rs.map((r) => pt(r, spiral(k, r))); };
  const LEAD = el('g', { fill: 'none', stroke: '#3a3326', 'stroke-width': 1.2, opacity: .6, 'stroke-linejoin': 'round' }, GW);
  for (let k = 0; k < NP; k++) {
    const out = along(k, false), back = along(k + 1, true);
    el('path', { d: `M ${out.join(' L ')} A ${RI} ${RI} 0 0 1 ${back[0]} L ${back.join(' L ')} A ${r1} ${r1} 0 0 0 ${out[0]} Z`, fill: PT[k % PT.length], opacity: k % 2 ? .06 : .1 }, GW);   // a petal
    el('path', { d: `M ${out.join(' L ')}` }, LEAD);
    // a leaf in the middle of the petal, along its curve, with its central vein
    const ra = r1 + (RI - r1) * .3, rb = r1 + (RI - r1) * .82, mid = (r) => (spiral(k, r) + spiral(k + 1, r)) / 2;
    const A0 = [ra * Math.cos(mid(ra)), ra * Math.sin(mid(ra))], A1 = [rb * Math.cos(mid(rb)), rb * Math.sin(mid(rb))];
    const rm = (ra + rb) / 2, am = mid(rm), w = 2 * Math.PI / NP * rm * .32;
    const nx = -Math.sin(am), ny = Math.cos(am), cx = rm * Math.cos(am), cy = rm * Math.sin(am);
    const leaf = `M ${A0[0].toFixed(2)} ${A0[1].toFixed(2)} Q ${(cx + nx * w).toFixed(2)} ${(cy + ny * w).toFixed(2)} ${A1[0].toFixed(2)} ${A1[1].toFixed(2)} Q ${(cx - nx * w * .7).toFixed(2)} ${(cy - ny * w * .7).toFixed(2)} ${A0[0].toFixed(2)} ${A0[1].toFixed(2)} Z`;
    el('path', { d: leaf, fill: PT[(k + 2) % PT.length], opacity: .13 }, GW);
    el('path', { d: leaf }, LEAD);
    el('path', { d: `M ${A0[0].toFixed(2)} ${A0[1].toFixed(2)} Q ${(cx + nx * w * .15).toFixed(2)} ${(cy + ny * w * .15).toFixed(2)} ${A1[0].toFixed(2)} ${A1[1].toFixed(2)}`, 'stroke-width': .7 }, LEAD);
  }
  el('circle', { r: r1 }, LEAD);
  el('circle', { r: RI, fill: 'url(#sheen)' }, GW);                    // a reflection on the glass
  for (let k = 0; k < 30; k++) { const r = RI * Math.sqrt(rnd()), a = rnd() * 2 * Math.PI; el('circle', { cx: r * Math.cos(a), cy: r * Math.sin(a), r: .3 + rnd() * .6, fill: '#e8dcc0', opacity: .25 + rnd() * .25 }, GW); }   // dust on the glass
  // age over the whole picture: a faint warm veil, darker towards the edges
  rg('ageVeil', [[0, '#7a5a30', 0], [.55, '#7a5a30', .02], [1, '#5a3e1c', .2]], { r: .75 });
  el('rect', { x: -gx, y: -(gy + DY) / K, width: W, height: (H + DY) / K, fill: 'url(#ageVeil)' }, GW);
  el('rect', { x: -gx, y: -(gy + DY) / K, width: W, height: (H + DY) / K, fill: '#c9a060', opacity: .05 }, GW);
  el('circle', { r: RI, fill: 'none', stroke: '#3b2410', 'stroke-width': 5 }, GW);   // the frame holding the window
  el('circle', { r: RI, fill: 'none', stroke: 'url(#brass)', 'stroke-width': 3.5 }, GW);

  // ---- motion
  const wS = -2 * Math.PI / 6;                                        // one turn of the sun gear in 6 s, anticlockwise: the rings turn clockwise
  const t0 = performance.now();
  let lastArc = 0, lastDraw = 0, frameNo = 0;
  (function frame(now) {
    if (!svg.isConnected) return;
    if (!onScreen || now - lastDraw < 32) { requestAnimationFrame(frame); return; }   // 30 frames per second are enough here
    lastDraw = now; frameNo++;
    const t = (now - t0) / 1000, thS = wS * t, facets = frameNo & 1;   // the stones turn slowly: their facets are redrawn every other frame
    sunGear.setAttribute('transform', `rotate(${((thS + phiS) / deg).toFixed(2)} ${C.x} ${C.y})`);
    chains.forEach((c, k) => {
      const thP = -thS * Ns / c.Np, thR = -thS * Ns / c.Nr;
      c.pin.setAttribute('transform', `rotate(${((thP + c.phiP) / deg).toFixed(2)} ${c.px} ${c.py})`);
      c.ring.setAttribute('transform', `rotate(${((thR + c.phiR) / deg).toFixed(2)} ${C.x} ${C.y})`);
      const th = thR + c.arm0, cs = Math.cos(th), sn = Math.sin(th);                     // the arm turns with its ring
      c.foot.setAttribute('transform', `translate(${(c.root * cs).toFixed(2)} ${(c.root * sn).toFixed(2)}) rotate(${(th / deg).toFixed(1)})`);
      const [ax, ay0] = proj(c.root * cs, c.root * sn), ay = ay0 - lift(c.z);             // root of the arm, on the ring
      const [sx, sy0] = proj(A[k] * cs, A[k] * sn), sy = sy0 - lift(c.z);                // the stone, at the end of the arm
      c.arm.setAttribute('x1', ax); c.arm.setAttribute('y1', ay); c.arm.setAttribute('x2', sx); c.arm.setAttribute('y2', sy);
      c.st.setAttribute('transform', `translate(${sx.toFixed(1)} ${sy.toFixed(1)})`);
      if (facets) c.st.draw(t + k);
      c.st.spider.setAttribute('transform', `rotate(${(Math.atan2(ay - sy, ax - sx) * 180 / Math.PI).toFixed(1)})`);
    });
    if (facets) drawGem(t);
    if (!calm) gemGlow.setAttribute('opacity', (.775 + .225 * Math.cos(t * 1.96)).toFixed(3));
    core.setAttribute('opacity', (.18 + .14 * Math.sin(t * 5)).toFixed(2));
    sparkles.forEach((s) => { const k = Math.max(0, Math.sin(t * 2.4 + s.ph)); s.s4.setAttribute('transform', `translate(${gx0 + s.dx} ${gy0b + s.dy}) scale(${(k * 1.05).toFixed(3)})`); });
    if (now - lastArc > 260) {
      lastArc = now; arcs.replaceChildren();
      if (Math.random() < .4) {
        // a little lightning from the gem, in any direction, a zigzag across its path
        const a = Math.random() * 2 * Math.PI, ca = Math.cos(a), sa = Math.sin(a), L = 28 + Math.random() * 26, r0 = gr + 1;
        let d = `M ${(gx0 + r0 * ca).toFixed(1)} ${(gy0b + r0 * sa).toFixed(1)}`;
        for (let j = 1; j <= 5; j++) { const r = r0 + L * j / 5, off = j < 5 ? (Math.random() - .5) * 10 : 0; d += ` L ${(gx0 + r * ca - off * sa).toFixed(1)} ${(gy0b + r * sa + off * ca).toFixed(1)}`; }
        el('path', { d, fill: 'none', stroke: '#e3faff', 'stroke-width': 1, opacity: .7 }, arcs);
      }
    }
    requestAnimationFrame(frame);
  })(t0);
}

// ------------------------------------------------------------------ NIGHT: the observatory
function nightScene(host) {
  const el = scoped('n-');
  const W = 1200, H = 680, DY = 26;                                  // the same sky above as the day: both scenes the same size
  const svg = el('svg', { viewBox: `0 ${-DY} ${W} ${H + DY}`, class: 'art', preserveAspectRatio: 'xMidYMin slice' }, host);
  const mid = layer(host, svg), fg = layer(host, svg);              // planets and clouds; then the city and the tower
  const defs = el('defs', {}, svg);
  const lg = (id, x1, y1, x2, y2, stops) => { const g = el('linearGradient', { id, x1, y1, x2, y2 }, defs); stops.forEach(([o, c, a]) => el('stop', { offset: o, 'stop-color': c, 'stop-opacity': a ?? 1 }, g)); };
  const rg = (id, stops) => { const g = el('radialGradient', { id }, defs); stops.forEach(([o, c, a]) => el('stop', { offset: o, 'stop-color': c, 'stop-opacity': a ?? 1 }, g)); };
  lg('sky', 0, 0, 0, 1, [[0, '#071330'], [.45, '#123a63'], [.75, '#3d6a7e'], [1, '#d7b073']]);
  lg('marble', 0, 0, 1, 0, [[0, '#a59e90'], [.3, '#e2dbcc'], [.62, '#f2ece0'], [1, '#b3ab9b']]);   // lit from the right, the same on every part
  lg('brass', 0, 0, 0, 1, [[0, '#f1d48a'], [.45, '#b8873a'], [1, '#5e3f17']]);
  lg('copper', 0, 0, 1, 1, [[0, '#d9a36a'], [.5, '#8f5a2e'], [1, '#3b2414']]);
  lg('beam', 0, 0, 1, 0, [[0, '#bff3ff', .8], [1, '#4fd2ff', 0]]);
  lg('pane', 0, 0, 0, 1, [[0, '#bff3ff'], [.35, '#4fb8e8'], [1, '#123a5c']]);
  lg('towerShade', 0, 0, 0, 1, [[0, '#1b2440', 0], [.25, '#1b2440', .15], [.7, '#14203d', .5], [1, '#0f1a33', .78]]);
  lg('fade', 0, 0, 0, 1, [[0, '#0e1326', 0], [1, '#0e1326', 1]]);   // the night page background (--bg)
  lg('towerFoot', 0, 0, 0, 1, [[0, '#2a3048', 0], [1, '#2a3048', .45]]);
  rg('cloudGold', [[0, '#ffe7b0', .7], [.35, '#efcf8e', .45], [.7, '#d9a965', .14], [1, '#c99a5a', 0]]);
  rg('cloudDim', [[0, '#8a7a66', .6], [.5, '#6a6060', .25], [1, '#3c3b46', 0]]);
  rg('cloudGoldS', [[0, '#f3d79c', .34], [.42, '#efcf8e', .28], [.75, '#d9a965', .11], [1, '#c99a5a', 0]]);   // the same, without a bright core: for the small clouds
  rg('cloudDimS', [[0, '#8a7a66', .32], [.5, '#6a6060', .2], [1, '#3c3b46', 0]]);
  rg('starGlow', [[0, '#ffffff'], [.25, '#bff3ff'], [1, '#4fd2ff', 0]]);
  const blur = el('filter', { id: 'b14', x: '-50%', y: '-50%', width: '200%', height: '200%' }, defs); el('feGaussianBlur', { stdDeviation: 14 }, blur);
  ageFilter(el, defs, 'stone', '.02 .06', [.5, .46, .4], [-.9, .38]);
  ageFilter(el, defs, 'verdigris', '.035', [.36, .46, .36], [-.9, .38]);
  patinaFilter(el, defs, 'patina', [['.02 .028', 3, [.13, .08, .03], [-1.5, .64]], ['.055', 19, [.2, .4, .34], [-1.4, .5]]]);   // brass: brown tarnish in broad patches, verdigris in small ones
  lg('ao', 0, 0, 0, 1, [[0, '#0a0d18', .5], [.45, '#0a0d18', .2], [1, '#0a0d18', 0]]);   // the shade right under what overhangs
  lg('streak', 0, 0, 0, 1, [[0, '#3f3c30', .17], [.6, '#3f3c30', .06], [1, '#3f3c30', 0]]);   // a rain streak, fading downwards
  lg('rimTop', 0, 0, 1, 0, [[0, '#9c7a38'], [.5, '#d8bc76'], [1, '#f4d990']]);   // the rim's top face, lit from the right
  const glow = el('filter', { id: 'gN', x: '-100%', y: '-100%', width: '300%', height: '300%' }, defs);
  el('feGaussianBlur', { stdDeviation: 3.5, result: 'b' }, glow); const mg = el('feMerge', {}, glow); el('feMergeNode', { in: 'b' }, mg); el('feMergeNode', { in: 'SourceGraphic' }, mg);

  el('rect', { y: -DY, width: W, height: H + DY, fill: 'url(#sky)' }, svg);   // the sky reaches the top of the shifted view
  let seed = 11; const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
  for (let k = 0; k < 220; k++) el('circle', { cx: rnd() * W, cy: rnd() * (H * .55 + DY) - DY, r: rnd() * 1.2 + .2, fill: '#fff', opacity: .2 + rnd() * .7 }, svg);

  // The observed system: stable (well separated, nearly circular, same orientation), Kepler III periods
  const sx = 900, sy = 92, tilt = .34;
  const sys = el('g', { transform: `rotate(-14 ${sx} ${sy})` }, svg), sysM = el('g', { transform: `rotate(-14 ${sx} ${sy})` }, mid);
  const planets = [[48, .05, 4], [86, .08, 5], [140, .1, 6]].map(([a, e, r], k) => {
    const b = a * Math.sqrt(1 - e * e) * tilt, cx = sx - a * e;
    el('ellipse', { cx, cy: sy, rx: a, ry: b, fill: 'none', stroke: '#7fe3ff', 'stroke-width': 1.3, opacity: .7, filter: 'url(#gN)' }, sys);
    return { a, e, P: 5 * Math.pow(a / 48, 1.5), el: el('circle', { r, fill: '#e9fbff', filter: 'url(#gN)' }, sysM), m0: k * 2.3 };
  });
  const starPulse = el('circle', { cx: sx, cy: sy, r: 36, fill: 'url(#starGlow)' }, mid);
  el('circle', { cx: sx, cy: sy, r: 5.5, fill: '#fff' }, mid);
  const t0 = performance.now();
  let lastSys = 0;
  (function frame(now) {
    if (!svg.isConnected) return;
    if (!onScreen || now - lastSys < 32) { requestAnimationFrame(frame); return; }   // 30 frames per second, like the rest
    lastSys = now;
    const t = (now - t0) / 1000;
    if (!calm) starPulse.setAttribute('opacity', (.775 + .225 * Math.cos(t * 1.96)).toFixed(3));
    planets.forEach((p) => { const [x, y] = keplerXY(p.a, p.e, p.m0 + 2 * Math.PI * t / p.P); p.el.setAttribute('cx', sx - p.a * 0 + x); p.el.setAttribute('cy', sy + y * tilt); });
    requestAnimationFrame(frame);
  })(t0);

  cloudLayer(el, svg, mid, W, rnd, [[980, 360, 70, 'url(#cloudGoldS)', 7], [200, 300, 55, 'url(#cloudDimS)', 5],
    [120, 470, 150, 'url(#cloudGold)', 11], [1080, 520, 170, 'url(#cloudGold)', 13],
    [700, 640, 220, 'url(#cloudDim)', 16], [300, 650, 200, 'url(#cloudDim)', 15]]);

  // ---- distant skyline
  const city = el('g', { fill: '#0a1428' }, fg);
  const B = CITY, UP = 64, HC = H - UP;                               // the city raised, its foot at the same height as by day (where the scene is cut)
  skyline(el, city, HC, B);
  el('rect', { x: 0, y: HC, width: W, height: UP }, city);           // the ground under it
  el('rect', { x: 532, y: HC - 112, width: 48, height: 7, fill: '#0a1428' }, city);                   // a bridge between two towers
  el('path', { d: `M 532 ${HC - 105} Q 556 ${HC - 92} 580 ${HC - 105}`, fill: 'none', stroke: '#0a1428', 'stroke-width': 4 }, city);
  B.forEach(([x, w, h]) => { for (let y = HC - h + 14; y < HC - 8; y += 16) for (let xx = x - w / 2 + 6; xx < x + w / 2 - 6; xx += 9) if (rnd() < .22) el('rect', { x: xx, y, width: 3, height: 5, fill: '#ffd98a', opacity: .5 + rnd() * .5 }, fg); });
  // the mist at the foot of the city, behind the tower
  el('rect', { x: 0, y: H - 70, width: W, height: 70, fill: 'url(#fade)' }, fg);

  // ---- Tower: solid masonry, lit from the right, shadowed on the left
  const tx = 320, top = 280, bw = 250;                               // raised by 20 above the cut of the scene, as by day
  towerShaft(el, defs, fg, tx, top, bw, H, { glass: '#bff3ff', glassOp: .2, arcade: '#1b3a5c' });
  lg('footMist', 0, 0, 0, 1, [[0, '#0b1a33', 0], [1, '#0b1a33', .9]]);
  el('rect', { x: tx - bw, y: H - 90, width: 2 * bw, height: 90, fill: 'url(#footMist)' }, fg);   // its foot lost in the mist, like the city

  // ---- Top of the tower: a great brass celestial globe, banded, engraved with constellations;
  // the telescope is built into the globe and points at the observed star.
  const GR = 108, gx = tx, gy = top - 46;
  // the same brass as the day's sphere, lit from the right like the rest of the night
  const rgAt = (id, stops, cx, cy, r) => { rg(id, stops); const g = defs.lastChild; g.setAttribute('cx', cx); g.setAttribute('cy', cy); g.setAttribute('r', r); };
  // the day's brass, seen at night: darker, its shade tinted by the night sky, a warm glow from the city on its lower left
  rgAt('globe', [[0, '#eed59a'], [.32, '#ad8039'], [.7, '#66431b'], [1, '#26170a']], .66, .3, .8);
  rgAt('sphereShade', [[0, '#000', 0], [.5, '#000', 0], [.8, '#12131f', .34], [1, '#0b0e1c', .7]], .62, .34, .72);
  rg('bounce', [[0, '#ffb060', .26], [.6, '#ffb060', .08], [1, '#ffb060', 0]]);
  rg('glint', [[0, '#fffbe8', .9], [1, '#fffbe8', 0]]);
  lg('band', 0, 0, 0, 1, [[0, '#f8df97'], [.5, '#b8873a'], [1, '#5e3f17']]);
  lg('hood', 0, 0, 0, 1, [[0, '#93683a'], [.22, '#6e4a22'], [.6, '#4c3115'], [1, '#24150a']]);   // the telescope's dark hood, lit from above
  const gclip = el('clipPath', { id: 'globeClip' }, defs); el('circle', { cx: gx, cy: gy, r: GR }, gclip);
  // the globe is set into the tower: nothing of it shows below the collar
  const ac = el('clipPath', { id: 'aboveCollar' }, defs); el('rect', { x: 0, y: 0, width: W, height: top + 40 }, ac);
  {   // behind the globe: the collar's top face and the back of its rim, which goes round
    const c0 = gy + GR * .42 - 4, w0 = bw / 2 + 22, E = (hw) => `M ${gx - hw} ${c0} A ${hw} ${ryOf(hw)} 0 1 0 ${gx + hw} ${c0} A ${hw} ${ryOf(hw)} 0 1 0 ${gx - hw} ${c0} Z`;
    el('path', { d: E(w0 + 2) + ' ' + E(w0 - 8), fill: 'url(#rimTop)', 'fill-rule': 'evenodd', stroke: '#8a5e24', 'stroke-width': .4 }, fg);
    el('path', { d: E(w0 - 8), fill: '#cfc6b4', stroke: '#8f8676', 'stroke-width': .5 }, fg);
    rgAt('bowlShade', [[0, '#1a1208', .7], [.6, '#1a1208', .45], [1, '#1a1208', 0]], .45, .5, .55);   // the globe's shade in the bowl, cast to the left
    el('path', { d: E(w0 - 8), fill: 'url(#bowlShade)' }, fg);
  }
  const GL = el('g', { 'clip-path': 'url(#aboveCollar)' }, fg);
  // back half of the equatorial band
  // the band is raised above the equator, on a parallel of the globe, and stands off it on brackets
  const tiltB = 16, bh = 20, by = gy - bh, bandRx = Math.sqrt(GR * GR - bh * bh) + 20, bandRy = 24;
  el('path', { d: `M ${gx - bandRx} ${by} A ${bandRx} ${bandRy} 0 0 1 ${gx + bandRx} ${by}`, fill: 'none', stroke: '#6e4a1c', 'stroke-width': 13, transform: `rotate(${tiltB} ${gx} ${gy})` }, GL);
  // the globe
  el('circle', { cx: gx, cy: gy, r: GR, fill: 'url(#globe)', filter: 'url(#patina)' }, GL);   // its brass, tarnished
  el('circle', { cx: gx, cy: gy, r: GR, fill: 'url(#sphereShade)' }, GL);   // darker away from the light, as by day
  el('ellipse', { cx: gx - GR * .66, cy: gy + GR * .3, rx: 46, ry: 60, fill: 'url(#bounce)', transform: `rotate(28 ${gx - GR * .66} ${gy + GR * .3})`, 'clip-path': 'url(#globeClip)' }, GL);   // the city's glow, bounced onto its dark side
  el('path', { d: `M ${gx + GR * Math.cos(-1.35)} ${gy + GR * Math.sin(-1.35)} A ${GR} ${GR} 0 0 1 ${gx + GR * Math.cos(-.2)} ${gy + GR * Math.sin(-.2)}`, fill: 'none', stroke: '#c8ecff', 'stroke-width': 2.2, opacity: .3, filter: 'url(#soft2)', 'clip-path': 'url(#globeClip)' }, GL);   // the star's cold light along its edge
  rg('contact', [[0, '#1a0e04', .55], [1, '#1a0e04', 0]]);
  el('ellipse', { cx: gx - 6, cy: gy + GR * .42, rx: GR * .85, ry: 20, fill: 'url(#contact)', 'clip-path': 'url(#globeClip)' }, GL);   // where it sinks into the collar
  el('ellipse', { cx: gx + GR * .45, cy: gy - GR * .6, rx: 16, ry: 7, opacity: .8, fill: 'url(#glint)', transform: `rotate(42 ${gx + GR * .45} ${gy - GR * .6})` }, GL);
  for (let k = 0; k < 250; k++) rnd();                                // (the draws the old tarnish spots used: the mosaic keeps its tesserae)
  const GG = el('g', { 'clip-path': 'url(#globeClip)' }, GL);
  // engraved meridians and parallels, fine like the day's: the parallels are flattened circles seen a little from above
  [.5, .87].forEach((f) => el('ellipse', { cx: gx, cy: gy, rx: f * GR, ry: GR, fill: 'none', stroke: '#3b2410', 'stroke-width': 1, opacity: .4 }, GG));
  [-.55, .55].forEach((f) => { const r = GR * Math.sqrt(1 - f * f), y = gy + f * GR; el('path', { d: `M ${gx - r} ${y} A ${r} ${ryOf(r)} 0 0 0 ${gx + r} ${y}`, fill: 'none', stroke: '#3b2410', 'stroke-width': 1, opacity: .4 }, GG); });   // the globe is opaque: only the near half of each parallel shows
  {   // Engraved constellations, faintly lit. They are set out on the globe itself (longitude and latitude in degrees, 0 0
    // facing us), then seen a little from above like the rest. Their lines are arcs of great circles: they bend with the
    // globe and shorten towards its edge, where the stars flatten and dim too.
    const sT = QF / 2, cT = Math.sqrt(1 - sT * sT), rad = Math.PI / 180;
    const v3 = ([lo, la]) => [Math.cos(la * rad) * Math.sin(lo * rad), Math.sin(la * rad), Math.cos(la * rad) * Math.cos(lo * rad)];
    const scr = ([X, Y, Z]) => [gx + GR * X, gy - GR * (Y * cT - Z * sT), Y * sT + Z * cT];   // on the screen: x, y, and how much it faces us (1 to 0)
    const arc = (a, b, n = 12) => {
      const A = v3(a), B = v3(b), w = Math.acos(Math.max(-1, Math.min(1, A[0] * B[0] + A[1] * B[1] + A[2] * B[2]))), sw = Math.sin(w) || 1;
      return Array.from({ length: n + 1 }, (_, i) => { const t = i / n, ka = Math.sin((1 - t) * w) / sw, kb = Math.sin(t * w) / sw; return scr([0, 1, 2].map((q) => ka * A[q] + kb * B[q])); });
    };
    // Each figure runs along the globe's top or towards its edge, where an arc bends and shortens most: that is what
    // shows the roundness. A large one over the top left; on the right a kite that goes on under the hoop and along the
    // globe's lower edge; a small one below the hoop on the left.
    const CST = [
      { s: { G: [-78, 30], A: [-55, 48], C: [-22, 60], D: [15, 54], E: [10, 30], F: [-14, 22], B: [-38, 34] }, l: ['GA', 'AC', 'CD', 'DE', 'EF', 'FB', 'BA'] },
      { s: { H: [22, 20], I: [33, 7], J: [30, 38], K: [42, 24], R: [12, -17], P: [32, -21], Q: [54, -20], S: [68, -12] }, l: ['HI', 'HJ', 'JK', 'KI', 'IP', 'RP', 'PQ', 'QS'] },   // this one goes on under the hoop
      { s: { O: [-76, -12], L: [-54, -6], M: [-36, -19], N: [-14, -9] }, l: ['OL', 'LM', 'MN', 'NL'] },
    ];
    const LN = el('g', { fill: 'none', stroke: '#7fe3ff', 'stroke-linecap': 'round', filter: 'url(#gN)' }, GG);
    CST.forEach(({ s, l }) => {
      l.forEach((p) => {
        const pts = arc(s[p[0]], s[p[1]]), f = pts.reduce((a, q) => a + q[2], 0) / pts.length;
        el('path', { d: 'M ' + pts.map((q) => `${q[0].toFixed(1)} ${q[1].toFixed(1)}`).join(' L '), 'stroke-width': (.6 + .6 * f).toFixed(2), opacity: (.3 + .45 * f).toFixed(2) }, LN);
      });
      Object.values(s).forEach((p, i) => {
        const [x, y, f] = scr(v3(p)), r = i % 3 ? 1.9 : 2.5;
        el('ellipse', { cx: x.toFixed(1), cy: y.toFixed(1), rx: (r * Math.max(.25, f)).toFixed(2), ry: r, transform: `rotate(${(Math.atan2(y - gy, x - gx) * 180 / Math.PI).toFixed(1)} ${x.toFixed(1)} ${y.toFixed(1)})`, fill: '#dff9ff', opacity: (.45 + .55 * f).toFixed(2) }, GG);
      });
    });
  }
  el('circle', { cx: gx, cy: gy, r: GR, fill: 'none', stroke: '#3b2410', 'stroke-width': 1.6 }, GL);
  // front half of the equatorial band (over the globe), with rivets
  const rotP = (x, y) => { const a = tiltB * Math.PI / 180, dx = x - gx, dy = y - gy; return [gx + dx * Math.cos(a) - dy * Math.sin(a), gy + dx * Math.sin(a) + dy * Math.cos(a)]; };
  {   // age: the rain runs down the globe along its meridians, from its top and from under the hoop's rivets,
    // leaving dark streaks and a little verdigris
    let sd = 29; const rn = () => (sd = (sd * 16807) % 2147483647) / 2147483647;
    const drip = (x, y, dphi, w, col, op) => el('path', { d: meridianDrip(gx, gy, GR, x, y, dphi), fill: 'none', stroke: col, 'stroke-width': w, 'stroke-linecap': 'round', opacity: op }, GG);
    for (let k = 0; k < 6; k++) { const lo = (rn() - .5) * 2.6, la = 1.2 + rn() * .2; drip(gx + GR * Math.sin(lo) * Math.cos(la), gy - GR * Math.sin(la), .4 + rn() * .5, 1.6 + rn() * 2.2, '#2a2010', .05 + rn() * .05); }
    for (let k = 3; k < 22; k += 2) {
      if (rn() < .25) continue;
      const a = Math.PI * k / 24, [x, y] = rotP(gx - bandRx * Math.cos(a), by + bandRy * Math.sin(a) + 8.5), len = .1 + rn() * .3;
      drip(x, y, len, 1.4 + rn() * 1.2, '#241a0c', .2 + rn() * .14);
      if (rn() < .6) drip(x + 1.2, y, len * .6, .9, '#4f7a62', .3);
    }
  }
  // the hoop rests at both ends on a ball joint carried by a slender post. The post stands on the collar's rim, in front
  // of the collar. From the back to the front: the hoop's back half, the ball, the hoop's front half, whose ends sink
  // into the balls.
  lg('brassH', 0, 0, 1, 0, [[0, '#5e3f17'], [.55, '#b8873a'], [1, '#f8df97']]);   // brass across, lit from the right: the hoop's brass
  rgAt('ball', [[0, '#f8df97'], [.45, '#b8873a'], [1, '#5e3f17']], .64, .32, .75);   // the hoop's brass, as a ball
  const INS = 'centre';                                                  // how the hoop goes into the ball: cut, deep, ferrule, socket, centre
  const POST = el('g', {}, fg), PV = el('g', {}, fg), PF = el('g', {}), BALLS = [];
  const hm = el('mask', { id: 'hoopEnds', maskUnits: 'userSpaceOnUse', x: 0, y: 0, width: W, height: H }, defs);   // the front half's ends sink into the balls
  el('rect', { width: W, height: H, fill: '#fff' }, hm);
  const cyR = gy + GR * .42 - 4, hwR = bw / 2 + 24;                   // the top of the collar's rim
  [[gx - bandRx, -1], [gx + bandRx, 1]].forEach(([ex, sg]) => {
    const [x1, yE] = rotP(ex, by), y1 = INS === 'centre' ? yE : yE + 4, xf = x1 + sg * 4,   // the ball sits a little below the hoop's end, or on it
     u = (xf - gx) / (hwR - 4), yf = cyR + ryOf(hwR - 4) * Math.sqrt(Math.max(0, 1 - u * u));   // the post stands on the rim's top, 4 in from its edge
    const wb = 5, wt = 2.8, RB = 10, yt = y1 + RB - 1;
    const tilt = Math.atan2(x1 - xf, yf - yt) * 180 / Math.PI;        // how much the post leans: what is round on it is turned by as much
    let FL;
    const fg_ = el('linearGradient', { id: 'footG' + sg, gradientUnits: 'userSpaceOnUse', x1: xf - wb - 3, y1: 0, x2: xf + wb + 3, y2: 0 }, defs);   // one brass for the post, its flare and the stirrup
    [[0, '#5e3f17'], [.55, '#b8873a'], [1, '#f8df97']].forEach(([o, c]) => el('stop', { offset: o, 'stop-color': c }, fg_));
    {   // how the foot holds the rim: a brass piece over the rim's edge and down its side, following its curve
      // a point on the building's surface, dx along it from the foot (an arc, so foreshortened as it turns away) and off below
      // the rim's top edge: down the rim's side (7 high) and the roll under it, then on the collar, which narrows downwards
      const phF = Math.acos(Math.max(-1, Math.min(1, (xf - gx) / (hwR - 4)))), cone = 10 / (top + 40 - cyR - 4);
      const P = (dx, off) => { const R = off <= 10 ? hwR : hwR - 2 - (off - 7) * cone, ph = phF - dx / (hwR * Math.sin(phF));   // the roll under the rim stands as proud as the rim
        return `${(gx + R * Math.cos(ph)).toFixed(2)} ${(cyR + ryOf(R) * Math.sin(ph) + off).toFixed(2)}`; };
      const along = (a, b, off, n = 8) => Array.from({ length: n + 1 }, (_, i) => P(a + (b - a) * i / n, off));
      const rivet = (dx, off) => { const [x, y] = P(dx, off).split(' ').map(Number); el('circle', { cx: x, cy: y, r: 1.1, fill: '#3b2414' }, POST); el('circle', { cx: x + .35, cy: y - .35, r: .35, fill: '#fff0c0', opacity: .6 }, POST); };
      const prof = (a, b, f, n = 14) => Array.from({ length: n + 1 }, (_, i) => { const dx = a + (b - a) * i / n; return P(dx, f(dx)); });   // a line on the surface, at a depth that varies along it
      const T = (dx, dr) => { const R = hwR - dr, ph = phF - dx / (hwR * Math.sin(phF)); return `${(gx + R * Math.cos(ph)).toFixed(2)} ${(cyR + ryOf(R) * Math.sin(ph)).toFixed(2)}`; };
      const ring = (a, b, dr) => Array.from({ length: 9 }, (_, i) => T(a + (b - a) * i / 8, dr));
      // The foot is one cast piece, a stirrup that grips the rim: a shield down the rim's side, wide at the rim's edge
      // and drawn in towards its lower edge, ending in a roll hooked under the rim. All of it follows the building.
      const hwP = (off) => 7.6 - 2.5 * Math.pow(Math.max(0, Math.min(1, off / 7)), 1.7);   // the shield's half width at a depth
      const side = (sgn, a, b, k = 1, n = 6) => Array.from({ length: n + 1 }, (_, i) => { const off = a + (b - a) * i / n; return P(sgn * hwP(off) * k, off); });
      const roll = (dx) => 7 + 2.8 * Math.sqrt(Math.max(0, 1 - (dx / 6.3) ** 2));
      // its shadows, the light coming from the upper right: the post's on the rim's top, the shield's on the rim's side,
      // the roll's on the mosaic below, all thrown to the left and following the building
      const soft = (d, w, o) => el('path', { d, fill: 'none', stroke: '#0a0d18', 'stroke-width': w, opacity: o, 'stroke-linecap': 'round', filter: 'url(#soft2)' }, POST);
      soft(`M ${ring(-5, -17, 4).join(' L ')}`, 4, .4);
      soft(`M ${P(-9.6, 1)} L ${P(-7.2, 6.6)}`, 2.8, .4);
      soft(`M ${prof(-8.5, 4, (dx) => roll(Math.max(-6.3, Math.min(6.3, dx + 1.5))) + 1.8).join(' L ')}`, 3, .45);
      el('path', { d: `M ${along(-7.6, 7.6, -.2).join(' L ')} L ${side(1, 0, 7).join(' L ')} L ${P(6.3, 7)} L ${prof(6.3, -6.3, roll).join(' L ')} L ${P(-6.3, 7)} L ${side(-1, 7, 0).join(' L ')} Z`, fill: `url(#footG${sg})`, stroke: '#2a1a0a', 'stroke-width': .6, 'stroke-linejoin': 'round' }, POST);
      el('path', { d: `M ${prof(-6.3, 6.3, () => 7).join(' L ')}`, fill: 'none', stroke: '#2a1a0a', 'stroke-width': .5, opacity: .85 }, POST);   // the groove between the shield and the roll
      el('path', { d: `M ${prof(-6.3, 6.3, (dx) => roll(dx) - .5).join(' L ')}`, fill: 'none', stroke: '#1a0e04', 'stroke-width': 1.1, opacity: .3 }, POST);   // the roll turns under: darker below,
      el('path', { d: `M ${prof(-3.5, 5.2, () => 8).join(' L ')}`, fill: 'none', stroke: '#fff0c0', 'stroke-width': .6, opacity: .5, 'stroke-linecap': 'round' }, POST);   // lit along its top
      el('path', { d: `M ${side(1, .6, 6.4, .9).join(' L ')}`, fill: 'none', stroke: '#fff0c0', 'stroke-width': .55, opacity: .5 }, POST);   // its lit edge, on the right
      rivet(0, 3.5);
      FL = { top: along(-7.6, 7.6, .5), L: P(-7.6, .5), R: P(7.6, .5) };   // where the post's flare meets the shield
    }
    el('path', { d: `M ${xf - wb} ${yf} L ${x1 - wt} ${yt} L ${x1 + wt} ${yt} L ${xf + wb} ${yf} A ${wb} ${ryOf(wb)} 0 0 1 ${xf - wb} ${yf} Z`, fill: `url(#footG${sg})` }, POST);   // the post, its foot bent round,
    {   // the post flares at its foot into the stirrup's plate, one piece with it: a fillet on each side, no edge between
      const h = 9, f = h / (yf - yt), A = [xf - wb + (x1 - wt - xf + wb) * f, yf - h], B = [xf + wb + (x1 + wt - xf - wb) * f, yf - h];
      const d = `M ${A[0]} ${A[1]} Q ${xf - wb} ${yf - 1} ${FL.L} L ${FL.top.join(' L ')} Q ${xf + wb} ${yf - 1} ${B[0]} ${B[1]} Z`;
      el('path', { d, fill: `url(#footG${sg})` }, POST);
      el('path', { d: `M ${A[0]} ${A[1]} Q ${xf - wb} ${yf - 1} ${FL.L} M ${B[0]} ${B[1]} Q ${xf + wb} ${yf - 1} ${FL.R}`, fill: 'none', stroke: '#2a1a0a', 'stroke-width': .8 }, POST);
      el('path', { d: `M ${x1 - wt} ${yt} L ${A[0]} ${A[1]} M ${x1 + wt} ${yt} L ${B[0]} ${B[1]}`, fill: 'none', stroke: '#2a1a0a', 'stroke-width': .8 }, POST);   // the post's sides above
    }
    [11.5 / (yf - yt), .35, .7].forEach((f) => {                       // rings round the post, seen a little from above: a moulding above its foot, then two higher up
      const xx = xf + (x1 - xf) * f, yy = yf + (yt - yf) * f, w = wb + (wt - wb) * f + 1.8;
      const RG = el('g', { transform: `rotate(${tilt.toFixed(2)} ${xx} ${yy})` }, POST);   // square to the post
      // as the telescope's ring: one brass across, lit from the right, a slight shade on the post below it
      el('path', { d: ringSide(xx, w - 1.6, yy + 1.5, 2.2), fill: '#2a1a0a', opacity: .18 }, RG);
      el('path', { d: ringSide(xx, w, yy - 1.5, 3) + ` M ${xx - w} ${yy - 1.5} A ${w} ${ryOf(w)} 0 0 1 ${xx + w} ${yy - 1.5}`, fill: 'url(#brassH)', stroke: '#2a1a0a', 'stroke-width': .6 }, RG);
      el('path', { d: `M ${xx + w - 1.2} ${yy - .6} L ${xx + w - 1.2} ${yy + .9}`, stroke: '#fff0c0', 'stroke-width': .8, opacity: .55 }, RG);   // its lit edge
    });
    el('path', { d: `M ${x1 - wt - 1} ${yt + 2} L ${x1 + wt + 1} ${yt + 2}`, stroke: '#0a0d18', 'stroke-width': 4, opacity: .35, filter: 'url(#soft2)' }, POST);   // the ball's shade on the top of its post
    // the direction in which the hoop's front half leaves its end (d), and across it (n)
    const t0 = sg < 0 ? .18 : Math.PI - .18, [qx, qy] = rotP(gx - bandRx * Math.cos(t0), by + bandRy * Math.sin(t0));
    const dl = Math.hypot(qx - x1, qy - yE), dx = (qx - x1) / dl, dy = (qy - yE) / dl, ang = Math.atan2(dy, dx) * 180 / Math.PI;
    const at = (k) => [x1 + dx * k, yE + dy * k];
    el('circle', { cx: x1, cy: y1, r: RB, fill: 'url(#ball)', stroke: '#2a1a0a', 'stroke-width': .8 }, PV);   // the ball joint
    el('ellipse', { cx: x1 + 4, cy: y1 - 5, rx: 3.2, ry: 1.7, fill: '#fffbe8', opacity: .75, transform: `rotate(35 ${x1 + 4} ${y1 - 5})` }, PV);
    if (INS === 'cut' || INS === 'ferrule') {                          // its end cut along a circle round itself
      el('circle', { cx: x1, cy: yE, r: 7.6, fill: '#000' }, hm); BALLS.push([x1, yE]);
    } else if (INS === 'deep' || INS === 'centre') {                   // its end cut along a flat curve across it, well onto the ball
      el('ellipse', { cx: x1, cy: yE, rx: 3.6, ry: 10.5, fill: '#000', transform: `rotate(${ang} ${x1} ${yE})` }, hm); BALLS.push([x1, yE, ang, y1]);
    } else if (INS === 'socket') {                                     // a dark socket in the ball, the hoop going into it
      const [cx, cy] = at(5);
      el('ellipse', { cx, cy, rx: 3, ry: 8.6, fill: '#1a0e04', transform: `rotate(${ang} ${cx} ${cy})` }, PV);
      el('ellipse', { cx: x1, cy: yE, rx: 5, ry: 8.2, fill: '#000', transform: `rotate(${ang} ${x1} ${yE})` }, hm);
    }
    if (INS === 'ferrule') {                                           // a short brass sleeve where it goes in
      const [cx, cy] = at(8.6);
      el('ellipse', { cx, cy, rx: 3.2, ry: 9, fill: 'url(#brassH)', stroke: '#2a1a0a', 'stroke-width': .7, transform: `rotate(${ang} ${cx} ${cy})` }, PF);
      el('circle', { cx, cy, r: 1.2, fill: '#3b2414' }, PF);
    }
  });
  const BF = el('g', { transform: `rotate(${tiltB} ${gx} ${gy})` }, fg);
  const bandAt = (a, dr = 0) => [gx - (bandRx + dr) * Math.cos(a), by + (bandRy + dr * bandRy / bandRx) * Math.sin(a)];
  // its shadow on the globe, just below it
  el('path', { d: `M ${gx - bandRx + 18} ${by + 10} A ${bandRx - 18} ${bandRy} 0 0 0 ${gx + bandRx - 18} ${by + 10}`, fill: 'none', stroke: '#2e1a0c', 'stroke-width': 10, opacity: .45, filter: 'url(#gN)', 'clip-path': 'url(#globeClip)' }, BF);
  // the band itself: a riveted brass hoop with a lit edge, a groove and engraved marks
  el('path', { d: `M ${gx - bandRx} ${by} A ${bandRx} ${bandRy} 0 0 0 ${gx + bandRx} ${by}`, fill: 'none', stroke: 'url(#band)', 'stroke-width': 15 }, BF);
  el('path', { d: `M ${gx - bandRx} ${by - 6} A ${bandRx} ${bandRy} 0 0 0 ${gx + bandRx} ${by - 6}`, fill: 'none', stroke: '#fff0c0', 'stroke-width': 1.2, opacity: .55 }, BF);
  el('path', { d: `M ${gx - bandRx} ${by + 2} A ${bandRx} ${bandRy} 0 0 0 ${gx + bandRx} ${by + 2}`, fill: 'none', stroke: '#4a2f12', 'stroke-width': 1, opacity: .8 }, BF);
  for (let k = 1; k < 24; k++) { const a = Math.PI * k / 24, [x, y] = bandAt(a); if (k % 2) el('circle', { cx: x, cy: y - 3, r: 1.8, fill: '#3b2414' }, BF); else el('line', { x1: x, y1: y + 1, x2: x, y2: y + 5, stroke: '#3b2414', 'stroke-width': 1 }, BF); }
  // the hoop darkens as it bends into each ball: a shade laid on the band itself, near its two ends
  [-1, 1].forEach((sg) => {
    const id = sg < 0 ? 'endShadeL' : 'endShadeR', g = el('radialGradient', { id, gradientUnits: 'userSpaceOnUse', cx: gx + sg * bandRx, cy: by, r: 15 }, defs);
    [[0, .5], [.5, .26], [1, 0]].forEach(([o, a]) => el('stop', { offset: o, 'stop-color': '#1a0e04', 'stop-opacity': a }, g));
    el('path', { d: `M ${gx - bandRx} ${by} A ${bandRx} ${bandRy} 0 0 0 ${gx + bandRx} ${by}`, fill: 'none', stroke: `url(#${id})`, 'stroke-width': 15 }, BF);
  });
  // a glowing rune stone set in the band's front, like a keystone
  const [kx, ky] = bandAt(Math.PI * .5);
  el('path', { d: `M ${kx - 9} ${ky - 9} L ${kx + 9} ${ky - 9} L ${kx + 6} ${ky + 9} L ${kx - 6} ${ky + 9} Z`, fill: 'url(#band)', stroke: '#2a1a0a', 'stroke-width': 1 }, BF);
  el('path', { d: `M ${kx} ${ky - 6} L ${kx + 4} ${ky} L ${kx} ${ky + 6} L ${kx - 4} ${ky} Z`, fill: '#7fe3ff', filter: 'url(#gN)' }, BF);
  // the tower's collar wraps the lower part of the globe: the globe is set into the tower
  const cy0 = gy + GR * .42, cw = bw / 2 + 22;
  const collarD = `M ${gx - cw} ${cy0} Q ${gx} ${cy0 + 22} ${gx + cw} ${cy0} L ${gx + cw - 10} ${top + 40} Q ${gx} ${top + 40 + QF * (cw - 10)} ${gx - cw + 10} ${top + 40} Z`;
  el('path', { d: ringSide(gx, bw / 2 + 2, top + 40, 11), fill: 'url(#ao)' }, fg);   // the collar's shade on the arcade under it
  el('path', { d: collarD, fill: 'url(#marble)', stroke: '#c9a24f', 'stroke-width': 1.5 }, fg);
  {   // the collar is a mosaic: small tesserae in the blues of the night with cyan stars and a gold border, laid in
    // rows that follow its curve, the marble showing in the joints; everything on it is cut to its outline
    const mc = el('clipPath', { id: 'collarClip' }, defs); el('path', { d: collarD }, mc);
    const MZ = el('g', { 'clip-path': 'url(#collarClip)' }, fg);
    const ts = 6, y0m = cy0 + 8, BLUES = ['#1b3a5c', '#17324f', '#21456b', '#1e3d60', '#15304a'], GOLD = ['#c9a24f', '#b8873a', '#d8b464'];
    for (let r = 0; r < 6; r++) for (let x = gx - cw, c = -Math.round(cw / ts); x < gx + cw; x += ts, c++) {
      const y = y0m + r * ts + sagAt(gx, cw, x + ts / 2), m6 = ((c % 6) + 6) % 6;
      let fill = BLUES[Math.floor(rnd() * BLUES.length)];
      if (r === 0 || r === 5) fill = GOLD[(((c + r) % 3) + 3) % 3];
      else if (m6 === 0 && (r === 2 || r === 3)) fill = '#7fe3ff';
      else if ((m6 === 0 && (r === 1 || r === 4)) || ((m6 === 1 || m6 === 5) && (r === 2 || r === 3))) fill = '#3f9cc8';
      const j = () => (rnd() - .5) * .8;
      el('path', { d: `M ${x + .7 + j()} ${y + .7 + j()} L ${x + ts - .7 + j()} ${y + .7 + j()} L ${x + ts - .7 + j()} ${y + ts - .7 + j()} L ${x + .7 + j()} ${y + ts - .7 + j()} Z`, fill, opacity: .85 + rnd() * .15 }, MZ);
    }
  }
  el('path', { d: ringSide(gx, cw + 2, cy0 + 3, 9), fill: 'url(#ao)', 'clip-path': 'url(#collarClip)' }, fg);   // the rim's shade on the mosaic
  el('path', { d: ringSide(gx, cw + 2, cy0 - 4, 7), fill: 'url(#band)', filter: 'url(#patina)' }, fg);   // the brass rim, tarnished: its side (its ends are round, no edge there),
  el('path', { d: `M ${gx - cw - 2} ${cy0 + 3} A ${cw + 2} ${ryOf(cw + 2)} 0 0 0 ${gx + cw + 2} ${cy0 + 3}`, fill: 'none', stroke: '#5e3f17', 'stroke-width': .6 }, fg);
  el('path', { d: ringTop(gx, cw + 2, cw - 8, cy0 - 4), fill: 'url(#rimTop)' }, fg); el('path', { d: ringTopEdges(gx, cw + 2, cw - 8, cy0 - 4), fill: 'none', stroke: '#8a5e24', 'stroke-width': .4 }, fg);   // and its top, up to the globe
  // the telescope, built into the globe, aimed at the star
  const ALT = Math.atan2(gy - sy, sx - gx) * 180 / Math.PI;
  const ux = Math.cos(ALT * Math.PI / 180), uy = -Math.sin(ALT * Math.PI / 180);
  const TB = el('g', { transform: `rotate(${-ALT} ${gx} ${gy})` }, fg);
  const TILT = .14;                                                  // sin of the angle by which it points towards us: every ring is an ellipse this narrow
  const x0 = gx + GR * .9;                                          // where the barrel leaves the globe
  // the mount: a bell-shaped collar; its mouth is a circle on the globe, seen at an angle (an ellipse that follows
  // the curve of the sphere), and it narrows onto the cylinder of the barrel
  const hb = 30, xe = x0 + 14, mry = 56, mx = gx + Math.sqrt(GR * GR - mry * mry) * Math.sqrt(1 - TILT * TILT), mrx = mry * TILT;   // the mouth: a circle on the globe's surface
  const bell = `M ${xe} ${gy - hb} C ${xe - 12} ${gy - hb - 2} ${mx + 10} ${gy - mry} ${mx} ${gy - mry} A ${mrx} ${mry} 0 0 0 ${mx} ${gy + mry} C ${mx + 10} ${gy + mry} ${xe - 12} ${gy + hb + 2} ${xe} ${gy + hb} Z`;
  el('path', { d: `M ${mx - 2} ${gy - mry} A ${mrx + 4} ${mry + 4} 0 0 0 ${mx - 2} ${gy + mry}`, fill: 'none', stroke: '#2e1a0c', 'stroke-width': 7, opacity: .35, 'clip-path': 'url(#globeClip)' }, TB);   // its shadow on the globe
  el('path', { d: bell, fill: 'url(#band)', stroke: '#3b2410', 'stroke-width': 1.2, filter: 'url(#patina)' }, TB);
  el('path', { d: `M ${mx} ${gy - mry} A ${mrx} ${mry} 0 0 0 ${mx} ${gy + mry}`, fill: 'none', stroke: '#fff0c0', 'stroke-width': 1, opacity: .45 }, TB);   // lit lip on the globe
  el('path', { d: `M ${xe} ${gy - hb} C ${xe - 12} ${gy - hb - 2} ${mx + 10} ${gy - mry} ${mx} ${gy - mry}`, fill: 'none', stroke: '#fff0c0', 'stroke-width': 1.2, opacity: .5 }, TB);
  el('path', { d: `M ${xe} ${gy + hb} C ${xe - 12} ${gy + hb + 2} ${mx + 10} ${gy + mry} ${mx} ${gy + mry}`, fill: 'none', stroke: '#2a1a0a', 'stroke-width': 1.4, opacity: .5 }, TB);   // shade under the bell
  el('path', { d: `M ${mx} ${gy - mry} A ${mrx} ${mry} 0 0 0 ${mx} ${gy + mry}`, fill: 'none', stroke: '#8a5e24', 'stroke-width': 4 }, TB);   // a thick lip bolted on the globe
  for (let k = 1; k < 12; k++) { const a = Math.PI / 2 + Math.PI * k / 12; el('circle', { cx: mx + mrx * Math.cos(a), cy: gy - mry * Math.sin(a), r: 1.3, fill: '#3b2414' }, TB); }   // rivets on the lip itself
  // tapered barrel
  el('path', { d: `M ${x0 + 12.5} ${gy - 30} A ${30 * TILT} 30 0 0 0 ${x0 + 12.5} ${gy + 30}`, fill: 'none', stroke: '#1a0e04', 'stroke-width': 3, opacity: .28 }, TB);   // its shade on the bell, where it goes in
  el('path', { d: `M ${x0 + 14} ${gy - 30} L ${x0 + 70} ${gy - 26} L ${x0 + 70} ${gy + 26} L ${x0 + 14} ${gy + 30} A ${30 * TILT} 30 0 0 1 ${x0 + 14} ${gy - 30} Z`, fill: 'url(#brass)', stroke: '#5e3f17', 'stroke-width': 1.4, filter: 'url(#patina)' }, TB);   // its end on the bell bends like every other section
  // one riveted ring round the middle of the barrel. Its near half shows, turned towards the globe like the mouth's
  // lip; it stands a little proud of the barrel, is lit on its right edge and casts a thin shade on the barrel to its left
  {
    const x = x0 + 35, w = 10, Rb = 30 - 4 * (x + w / 2 - x0 - 14) / 56, R = Rb + 3, rx = R * TILT;
    const ringD = (xa, xb, r) => `M ${xa} ${gy - r} A ${r * TILT} ${r} 0 0 0 ${xa} ${gy + r} L ${xb} ${gy + r} A ${r * TILT} ${r} 0 0 1 ${xb} ${gy - r} Z`;
    const bc = el('clipPath', { id: 'barrelClip' }, defs); el('path', { d: `M ${x0 + 14} ${gy - 30} L ${x0 + 70} ${gy - 26} L ${x0 + 70} ${gy + 26} L ${x0 + 14} ${gy + 30} Z` }, bc);
    el('path', { d: ringD(x - 2.5, x, Rb), fill: '#2a1a0a', opacity: .18, 'clip-path': 'url(#barrelClip)' }, TB);   // its slight shade on the barrel
    el('path', { d: ringD(x, x + w, R), fill: 'url(#brassH)', stroke: '#2a1a0a', 'stroke-width': .8 }, TB);
    el('path', { d: `M ${x + w - 1} ${gy - R + 1.5} A ${rx} ${R - 1.5} 0 0 0 ${x + w - 1} ${gy + R - 1.5}`, fill: 'none', stroke: '#fff0c0', 'stroke-width': 1, opacity: .55 }, TB);   // its lit edge, on the right, curving like the ring
    [-.82, -.42, 0, .42, .82].forEach((f) => el('circle', { cx: x + w / 2 - rx * Math.sqrt(1 - f * f), cy: gy + f * R, r: 1.4, fill: '#3b2414' }, TB));
  }
  // flared hood
  el('path', { d: `M ${x0 + 63} ${gy - 27} A ${27 * TILT} 27 0 0 0 ${x0 + 63} ${gy + 27} L ${x0 + 70} ${gy + 27} A ${27 * TILT} 27 0 0 1 ${x0 + 70} ${gy - 27} Z`, fill: '#1a0e04', opacity: .24, 'clip-path': 'url(#barrelClip)' }, TB);   // the hood's shade on the barrel
  el('path', { d: `M ${x0 + 70} ${gy - 30} L ${x0 + 104} ${gy - 40} L ${x0 + 104} ${gy + 40} L ${x0 + 70} ${gy + 30} A ${30 * TILT} 30 0 0 1 ${x0 + 70} ${gy - 30} Z`, fill: 'url(#hood)', stroke: '#2a1a0a', 'stroke-width': 1.4 }, TB);   // its back edge round the barrel; dark bronze, lit from above like the barrel
  el('path', { d: `M ${x0 + 102.3} ${gy - 39.4} A ${40 * TILT} 40 0 0 0 ${x0 + 102.3} ${gy + 39.4}`, fill: 'none', stroke: '#140a03', 'stroke-width': 3, opacity: .35 }, TB);   // the shade of its brass rim on it
  el('path', { d: `M ${x0 + 104} ${gy - 40} L ${x0 + 110} ${gy - 44} L ${x0 + 110} ${gy + 44} L ${x0 + 104} ${gy + 40} A ${40 * TILT} 40 0 0 1 ${x0 + 104} ${gy - 40} Z`, fill: 'url(#band)' }, TB);
  // objective: dark glass with concentric rings and a cold glint
  el('ellipse', { cx: x0 + 110, cy: gy, rx: 6, ry: 42, fill: '#0b1a33', stroke: '#e2b765', 'stroke-width': 3 }, TB);
  el('ellipse', { cx: x0 + 110, cy: gy, rx: 3.8, ry: 28, fill: 'none', stroke: '#2f6c8f', 'stroke-width': 1.2 }, TB);
  el('ellipse', { cx: x0 + 110, cy: gy, rx: 1.9, ry: 14, fill: '#123a5c' }, TB);
  el('ellipse', { cx: x0 + 110.6, cy: gy, rx: 1.3, ry: 7, fill: '#bff3ff', opacity: .8 }, TB);
  // small finder scope on top: a tube with a cap at the back and a lens at the front, held by two little posts
  // standing on the barrel, each ending in a collar round the tube (seen like the other rings: its near half)
  const fT = gy - 46, fB = gy - 37, fM = (fT + fB) / 2, fR = (fB - fT) / 2;
  el('path', { d: `M ${x0 + 19} ${gy - 30 + 4 * 5 / 56 + 4.5} L ${x0 + 66} ${gy - 30 + 4 * 52 / 56 + 4.5}`, stroke: '#140a03', 'stroke-width': 6, opacity: .3, 'stroke-linecap': 'round', filter: 'url(#soft2)', 'clip-path': 'url(#barrelClip)' }, TB);   // the finder's shade on the barrel, right under it
  [x0 + 28, x0 + 52].forEach((px) => {
    const yb = gy - (30 - 4 * (px - x0 - 14) / 56) + 1.5;             // the top of the barrel there
    el('ellipse', { cx: px - 1, cy: yb + 1, rx: 5, ry: 1.9, fill: '#140a03', opacity: .35 }, TB);   // the shade under its foot
    el('path', { d: `M ${px - 2.6} ${yb} L ${px - 1.6} ${fB} L ${px + 1.6} ${fB} L ${px + 2.6} ${yb} Z`, fill: 'url(#brassH)', stroke: '#2a1a0a', 'stroke-width': .6 }, TB);
    el('ellipse', { cx: px, cy: yb, rx: 3.6, ry: 1.2, fill: '#8a5e24', stroke: '#2a1a0a', 'stroke-width': .5 }, TB);   // its foot on the barrel
  });
  el('path', { d: `M ${x0 + 18} ${fT} L ${x0 + 62} ${fT} L ${x0 + 62} ${fB} L ${x0 + 18} ${fB} A ${fR * TILT + .4} ${fR} 0 0 1 ${x0 + 18} ${fT} Z`, fill: 'url(#brass)', stroke: '#5e3f17', 'stroke-width': .8 }, TB);   // the tube: we see its front, so its back end is a bent edge
  el('path', { d: `M ${x0 + 19} ${fB - 1.3} L ${x0 + 61} ${fB - 1.3}`, stroke: '#2a1a0a', 'stroke-width': 1.6, opacity: .3 }, TB);   // in shade underneath (no streak of light on the telescope or the posts: Antoine finds them puzzling)
  [x0 + 28, x0 + 52].forEach((px) => {
    const R = fR + 1.4;
    el('path', { d: `M ${px - 1.6} ${fM - R} A ${R * TILT} ${R} 0 0 0 ${px - 1.6} ${fM + R} L ${px + 1.6} ${fM + R} A ${R * TILT} ${R} 0 0 1 ${px + 1.6} ${fM - R} Z`, fill: 'url(#brassH)', stroke: '#2a1a0a', 'stroke-width': .6 }, TB);   // the collar
  });
  el('ellipse', { cx: x0 + 62, cy: fM, rx: fR * TILT + .5, ry: fR, fill: '#2b6f93', stroke: '#e2b765', 'stroke-width': .7 }, TB);   // its lens, at the front
  el('ellipse', { cx: x0 + 62.2, cy: fM - .6, rx: .5, ry: 2.2, fill: '#bff3ff', opacity: .8 }, TB);
  const lens = [gx + ux * (GR * .9 + 114), gy + uy * (GR * .9 + 114)];
  el('line', { x1: lens[0], y1: lens[1], x2: sx, y2: sy, stroke: 'url(#beam)', 'stroke-width': 1.2, opacity: .55 }, fg);
  fg.append(POST);                                                    // the posts in front of the collar, the balls (the hoop's back half is behind them),
  fg.append(PV);
  // the shades where the hoop goes into a ball, following both curves (light from the right): on the ball, the hoop's
  // shadow, a little to its left and blurred, cut to the ball; on the hoop, a darker rim along its curved end
  const dBand = `M ${gx - bandRx} ${by} A ${bandRx} ${bandRy} 0 0 0 ${gx + bandRx} ${by}`, rotB = `rotate(${tiltB} ${gx} ${gy})`;
  const soft = el('filter', { id: 'soft2', x: '-50%', y: '-50%', width: '200%', height: '200%' }, defs); el('feGaussianBlur', { stdDeviation: 1.4 }, soft);
  BALLS.forEach(([bx, bye, a, bcy], k) => {
    const cp = el('clipPath', { id: 'ballClip' + k }, defs); el('circle', { cx: bx, cy: bcy, r: 9.6 }, cp);
    const BS = el('g', { 'clip-path': `url(#ballClip${k})` }, PV);
    el('ellipse', { cx: bx + .6, cy: bye, rx: 4.8, ry: 10, transform: `rotate(${a} ${bx} ${bye})`, fill: '#1a0e04', opacity: .55, filter: 'url(#soft2)' }, BS);   // the dark round the cut, the same curve as the hoop's rim
  });
  const HW = el('g', { mask: 'url(#hoopEnds)' }, fg); HW.append(BF);   // then the hoop's front half, sinking into the balls,
  const bm = el('mask', { id: 'bandOnly', maskUnits: 'userSpaceOnUse', x: 0, y: 0, width: W, height: H }, defs);
  el('path', { d: dBand, transform: rotB, fill: 'none', stroke: '#fff', 'stroke-width': 15 }, bm);
  const EG = el('g', { mask: 'url(#bandOnly)' }, HW);
  BALLS.forEach(([bx, bye, a]) => el('ellipse', { cx: bx, cy: bye, rx: 5.4, ry: 10.2, transform: `rotate(${a} ${bx} ${bye})`, fill: 'none', stroke: '#1a0e04', 'stroke-width': 3.6, opacity: .45, filter: 'url(#soft2)' }, EG));
  fg.append(PF);                                                      // what holds it from the front,
  BALLS.forEach(([bx, bye, a], k) => {                                // where the hoop goes into the ball: seen along its curved end (an arc of
    // the ellipse it was cut with), a dark crease, and just beyond it, on the ball, the lit lip of the socket it sinks into
    const G = el('g', { transform: `translate(${bx} ${bye}) rotate(${a})` }, el('g', { 'clip-path': `url(#ballClip${k})` }, fg));
    const up = Math.cos(a * Math.PI / 180) > 0 ? -1 : 1;              // the side of the end that faces the light
    el('path', { d: 'M 2.52 -7.5 A 3.6 10.5 0 0 1 2.52 7.5', fill: 'none', stroke: '#1a0e04', 'stroke-width': 1, opacity: .75, 'stroke-linecap': 'round' }, G);
    el('path', { d: `M 2.52 ${up * 7.5} A 3.6 10.5 0 0 ${up < 0 ? 1 : 0} 3.6 0`, transform: 'translate(-1.5 0)', fill: 'none', stroke: '#fff0c0', 'stroke-width': .8, opacity: .55, 'stroke-linecap': 'round' }, G);
  });

}

// Draw the scene of the current theme, and redraw it when the theme changes.
const host = document.getElementById('hero-art');
if (!host) return;
const isDark = () => {
  const t = document.documentElement.dataset.theme;
  if (t) return t === 'dark';
  return window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches;
};
let shown = null;
function mount() {
  const dark = isDark();
  if (dark === shown) return;
  shown = dark; host.replaceChildren();
  (dark ? nightScene : dayScene)(host);
}
mount();
if ('IntersectionObserver' in window) new IntersectionObserver((es) => { onScreen = es[0].isIntersecting; }).observe(host);
new MutationObserver(mount).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
if (window.matchMedia) window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', mount);
})();
