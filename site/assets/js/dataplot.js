// Oracle site, Prepare: the plots of the data files, in a pop-up. Drawn in SVG by hand, with the series colours
// of the charter (one colour and one marker per companion), grey error bars, the central body as a four-pointed
// star. With a quick fit (quickfit.js), its curves are drawn with the data, with the residuals under them.
// With a fit, a strip of residuals (data minus fit) under each plot, on the same time axis.
// Use: OracleDataPlot.open(file, quickFitResult or null), with a file read by prepare.js ({ name, type, rows }).
(function () {
  const $ = (id) => document.getElementById(id);
  const esc = Oracle.esc;
  const DOC = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M3.5 1.5 H9.5 L12.5 4.5 V14.5 H3.5 Z M9.5 1.5 V4.5 H12.5"/></svg>';
  const PLOT_ICON = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M2 2 V14 H14"/><circle cx="6" cy="9" r="1.2"/><circle cx="9" cy="6" r="1.2"/><circle cx="12" cy="8" r="1.2"/></svg>';
  const SHAPES = ['circle', 'square', 'triangle', 'diamond', 'cross'];          // the charter: one marker per series, in this order
  // one identity per body, the same in every plot: k = -1 is the central body (a star in gold), k = 0, 1, … companion 1, 2, …
  const colour = (k) => (k < 0 ? 'var(--star)' : `var(--c${k % 5 + 1})`);
  const kOf = (index) => +index - 1;
  function marker(k, x, y, r = 4.5) {
    const c = colour(k), ring = 'stroke="var(--surface)" stroke-width="1.5"';
    if (k < 0) return `<path d="${starPath(x, y, r * 1.45, r * .4)}" fill="${c}" stroke="var(--surface)" stroke-width="1"/>`;
    switch (SHAPES[k % 5]) {
      case 'circle': return `<circle cx="${x}" cy="${y}" r="${r}" fill="${c}" ${ring}/>`;
      case 'square': return `<rect x="${x - r * .9}" y="${y - r * .9}" width="${r * 1.8}" height="${r * 1.8}" fill="${c}" ${ring}/>`;
      case 'triangle': return `<path d="M${x} ${y - r * 1.15} L${x + r} ${y + r * .75} L${x - r} ${y + r * .75} Z" fill="${c}" ${ring}/>`;
      case 'diamond': return `<path d="M${x} ${y - r * 1.2} L${x + r} ${y} L${x} ${y + r * 1.2} L${x - r} ${y} Z" fill="${c}" ${ring}/>`;
      default: return `<path d="M${x - r} ${y - r} L${x + r} ${y + r} M${x - r} ${y + r} L${x + r} ${y - r}" stroke="${c}" stroke-width="2.2" stroke-linecap="round"/>`;
    }
  }
  // the central body: a four-pointed star in gold, the same in the plots and in the text that explains them
  const starPath = (x, y, r = 7, w = 1.8) => `M${x} ${y - r} L${x + w} ${y - w} L${x + r} ${y} L${x + w} ${y + w} L${x} ${y + r} L${x - w} ${y + w} L${x - r} ${y} L${x - w} ${y - w} Z`;
  const STAR = `<svg viewBox="-8 -8 16 16" style="width:.95em;height:.95em;vertical-align:-.12em" aria-label="star"><path d="${starPath(0, 0)}" fill="var(--star)"/></svg>`;
  const swatch = (k) => `<svg class="swatch" viewBox="-6 -6 12 12">${marker(k, 0, 0, 4)}</svg>`;
  // the photocenter Gaia sees when a companion shines: a hexagon in the colour of the light, as in Analyze (layout.js)
  const hexMark = (x, y, fill, r = 5.2) => `<path d="${Oracle.hexPath(x, y, r)}" fill="${fill}" stroke="var(--surface)" stroke-width="1.5"/>`;
  const hexSw = (fill) => `<svg class="swatch" viewBox="-7 -7 14 14">${hexMark(0, 0, fill, 5)}</svg>`;
  function ticks(lo, hi, n) {
    const raw = (hi - lo) / n, mag = 10 ** Math.floor(Math.log10(raw)), f = raw / mag;
    const step = (f >= 7.5 ? 10 : f >= 3.5 ? 5 : f >= 1.5 ? 2 : 1) * mag, dec = Math.max(0, -Math.floor(Math.log10(step)));
    const out = [];
    for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(+v.toFixed(dec));
    return out.map((v) => [v, v.toFixed(dec).replace('-', '−')]);
  }
  // zoom: a rectangle drawn on a chart sets its ranges, kept by key (o.zx, o.zy) so that a chart and its residual strips
  // share the time axis; a double-click or the Reset zoom button goes back to the whole data
  let views = {}, viewFile = null, last = null, clipId = 0;
  // a zoom follows its measurements: the measurements of Prepare (with an id) inside the rectangle are kept with it, and
  // when a new quick fit moves them (on the sky of Gaia, in the residuals), the window moves by their mean shift
  let anchors = {}, spots = {};
  const mean = (a) => a.reduce((x, y) => x + y, 0) / a.length;
  // one chart: series of points { x, y, ex, ey, tip }, gray error bars, optional central body at (0, 0) and equal scales
  function chart(o) {
    const W = o.w, H = o.h, m = { l: 52, r: 12, t: 10, b: o.noXlab ? 22 : 40 }, pw = W - m.l - m.r, ph = H - m.t - m.b;
    let all = o.series.flatMap((s) => s.pts.concat(o.lineInRange && s.line ? s.line.map(([x, y]) => ({ x, y })) : []));
    // the dashed curve widens the frame at most by the size of the rest on each side: a very eccentric orbit, whose
    // whole period goes far beyond the data, would crush them in a corner (the plot clips what goes beyond)
    if (o.dashInRange) {
      const core = all.concat(o.star || o.com ? [{ x: 0, y: 0 }] : []), xs = core.map((p) => p.x), ys = core.map((p) => p.y);
      const bx0 = Math.min(...xs), bx1 = Math.max(...xs), by0 = Math.min(...ys), by1 = Math.max(...ys), w = Math.max(bx1 - bx0, by1 - by0) || 1;
      const inside = ([x, y]) => x >= bx0 - w && x <= bx1 + w && y >= by0 - w && y <= by1 + w;
      all = all.concat(o.series.flatMap((s) => (s.dash ? arcs(s.dash).flat().filter(inside).map(([x, y]) => ({ x, y })) : [])));
    }
    let x0 = Math.min(...all.map((p) => p.x - (p.ex || 0))), x1 = Math.max(...all.map((p) => p.x + (p.ex || 0)));
    let y0 = Math.min(...all.map((p) => p.y - (p.ey || 0))), y1 = Math.max(...all.map((p) => p.y + (p.ey || 0)));
    if (o.star || o.com) { x0 = Math.min(x0, 0); x1 = Math.max(x1, 0); y0 = Math.min(y0, 0); y1 = Math.max(y1, 0); }
    if (o.sym) { const a = Math.max(Math.abs(y0), Math.abs(y1)) || 1; y0 = -a; y1 = a; }
    if (o.xr) { x0 = o.xr[0]; x1 = o.xr[1]; }
    const pad = (a, b) => { const d = (b - a || Math.abs(a) || 1) * .07; return [a - d, b + d]; };
    if (!o.xr) [x0, x1] = pad(x0, x1); [y0, y1] = pad(y0, y1);
    const key = o.zx + '|' + o.zy, here = [];
    o.series.forEach((s) => s.pts.forEach((p) => { if (p.row && p.row.id) here.push([p.row.id, p.x, p.y]); }));
    spots[key] = here;
    const an = anchors[key];
    if (an && (views[o.zx] || views[o.zy])) {
      const at = new Map(here.map(([id, x, y]) => [id, [x, y]])), ids = an.ids.filter((id) => at.has(id));
      if (ids.length) {
        const mx = mean(ids.map((id) => at.get(id)[0])), my = mean(ids.map((id) => at.get(id)[1]));
        if (views[o.zx] && mx !== an.mx) views[o.zx] = views[o.zx].map((v) => v + mx - an.mx);
        if (views[o.zy] && my !== an.my) views[o.zy] = views[o.zy].map((v) => v + my - an.my);
        an.mx = mx; an.my = my;
      }
    }
    const zoomed = !!(views[o.zx] || views[o.zy]);
    if (views[o.zx]) [x0, x1] = views[o.zx];
    if (views[o.zy]) [y0, y1] = views[o.zy];
    if (o.equal) {                                                    // the same mas per pixel on both axes
      const k = Math.max((x1 - x0) / pw, (y1 - y0) / ph), cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
      [x0, x1] = [cx - k * pw / 2, cx + k * pw / 2]; [y0, y1] = [cy - k * ph / 2, cy + k * ph / 2];
    }
    const X = (v) => m.l + (o.xrev ? (x1 - v) : (v - x0)) / (x1 - x0) * pw, Y = (v) => m.t + (y1 - v) / (y1 - y0) * ph;
    const r = (v) => Math.round(v * 10) / 10;
    let g = '';
    for (const [v, l] of ticks(x0, x1, o.xt || (o.equal ? 4 : 6))) g += `<line x1="${r(X(v))}" x2="${r(X(v))}" y1="${m.t}" y2="${m.t + ph}" stroke="var(--border)"/><text x="${r(X(v))}" y="${m.t + ph + 15}" text-anchor="middle">${l}</text>`;
    for (const [v, l] of ticks(y0, y1, o.yt || 4)) g += `<line x1="${m.l}" x2="${m.l + pw}" y1="${r(Y(v))}" y2="${r(Y(v))}" stroke="var(--border)"/><text x="${m.l - 6}" y="${r(Y(v)) + 3.5}" text-anchor="end">${l}</text>`;
    if (!o.noXlab) g += `<text x="${m.l + pw / 2}" y="${H - 6}" text-anchor="middle" class="ax">${o.xlab}</text>`;
    g += `<text transform="translate(13 ${m.t + ph / 2}) rotate(-90)" text-anchor="middle" class="ax">${o.ylab}</text>`;
    if (o.tag) g += `<text x="${m.l + 6}" y="${m.t + 12}" class="ax">${o.tag}</text>`;
    if (o.compass) g += `<text x="${m.l + pw - 4}" y="${m.t + ph - 6}" text-anchor="end" class="ax">N ↑  E ←</text>`;   // bottom right, as on every sky plot of the site
    let d = '', hit = '', hidden = 0, total = 0;
    if (o.zero) d += `<line x1="${m.l}" x2="${m.l + pw}" y1="${r(Y(0))}" y2="${r(Y(0))}" stroke="var(--ink-soft)" stroke-dasharray="4 4" opacity=".7"/>`;
    if (o.star) d += `<path d="${starPath(r(X(0)), r(Y(0)))}" fill="var(--star)"/>`;
    if (o.com) d += `<path d="M${r(X(0)) - 6} ${r(Y(0))} H${r(X(0)) + 6} M${r(X(0))} ${r(Y(0)) - 6} V${r(Y(0)) + 6}" stroke="var(--ink)" stroke-width="1.3"/>`;   // the center of mass
    o.series.forEach((s) => {
      for (const dash of s.dash ? arcs(s.dash) : []) d += `<path d="${dash.map(([x, y], i) => (i ? 'L' : 'M') + r(X(x)) + ' ' + r(Y(y))).join(' ')}" fill="none" stroke="${s.color || colour(s.k)}" stroke-width="1.5" stroke-dasharray="5 4" stroke-linejoin="round" opacity=".35"/>`;
      if (s.line) d += `<path d="${s.line.map(([x, y], i) => (i ? 'L' : 'M') + r(X(x)) + ' ' + r(Y(y))).join(' ')}" fill="none" stroke="${s.color || colour(s.k)}" stroke-width="1.5" stroke-linejoin="round" opacity=".55"/>`;
      s.pts.forEach((p) => {                                          // gray error bars, with caps, under the markers
        const cap = 3;
        if (p.ex) { const a = r(X(p.x - p.ex)), b = r(X(p.x + p.ex)), y = r(Y(p.y));
          if (Math.abs(b - a) > 9) d += `<path d="M${a} ${y} H${b} M${a} ${y - cap} V${y + cap} M${b} ${y - cap} V${y + cap}" stroke="var(--muted)" opacity=".8" fill="none"/>`; else hidden++; }
        if (p.ey) { const a = r(Y(p.y - p.ey)), b = r(Y(p.y + p.ey)), x = r(X(p.x));
          if (Math.abs(b - a) > 9) d += `<path d="M${x} ${a} V${b} M${x - cap} ${a} H${x + cap} M${x - cap} ${b} H${x + cap}" stroke="var(--muted)" opacity=".8" fill="none"/>`; else hidden++; }
        if (p.seg) { const [[ax, ay], [bx, by]] = p.seg, a1 = r(X(ax)), b1 = r(Y(ay)), a2 = r(X(bx)), b2 = r(Y(by));   // an error bar along one direction
          const L = Math.hypot(a2 - a1, b2 - b1), px = r(-(b2 - b1) / L * cap), py = r((a2 - a1) / L * cap);   // its caps, across it
          if (L > 9) d += `<path d="M${a1} ${b1} L${a2} ${b2} M${a1 - px} ${b1 - py} L${a1 + px} ${b1 + py} M${a2 - px} ${b2 - py} L${a2 + px} ${b2 + py}" stroke="var(--muted)" opacity=".8" fill="none"/>`; else hidden++; }
        total += (p.ex ? 1 : 0) + (p.ey ? 1 : 0) + (p.seg ? 1 : 0);
      });
    });
    o.series.forEach((s) => s.pts.forEach((p) => {
      // a measurement left out of the fit: a gray ring; one of Prepare (p.row) is clicked to leave it out or take it back,
      // and its tip says from which file and instrument it comes, how far it is from the fit, and what the click does
      const out = p.row && p.row.out;
      d += out ? `<circle cx="${r(X(p.x))}" cy="${r(Y(p.y))}" r="4.2" fill="none" stroke="var(--muted)" stroke-width="1.4"/>` : s.hex ? hexMark(r(X(p.x)), r(Y(p.y)), s.color) : marker(s.k, r(X(p.x)), r(Y(p.y)));
      const act = !p.row ? '' : p.row.fixed ? 'Left out by the choice under its file.' : out ? 'Left out of the fit. Click to take it back.' : 'Click to leave it out of the fit.';
      const more = p.row ? [p.row.src, p.z, act].filter(Boolean) : [];
      hit += `<circle cx="${r(X(p.x))}" cy="${r(Y(p.y))}" r="9" fill="transparent" data-tip="${esc([p.tip, ...more].join('|'))}" data-k="${s.k}"${p.row && p.row.id ? ` data-id="${esc(p.row.id)}"` : ''}/>`;
    }));
    if (o.stats) { o.stats.hidden += hidden; o.stats.total += total; }   // read by openPlot for the note
    const clip = 'pc' + (++clipId), at = (k, v) => (v === undefined ? '' : ` data-${k}="${v}"`);
    return `<div class="plot-wrap"><svg class="chart" viewBox="0 0 ${W} ${H}" font-size="11" fill="var(--muted)" role="img" aria-label="${esc(o.label)}"
      data-box="${m.l} ${m.t} ${pw} ${ph}" data-range="${x0} ${x1} ${y0} ${y1}"${at('zx', o.zx)}${at('zy', o.zy)}${o.xrev ? ' data-xrev="1"' : ''}${o.equal ? ' data-equal="1"' : ''}>
      <style>.ax{fill:var(--ink-soft);font-size:12px}</style><clipPath id="${clip}"><rect x="${m.l}" y="${m.t}" width="${pw}" height="${ph}"/></clipPath>
      ${g}<g clip-path="url(#${clip})">${d}${hit}</g><rect class="zoom-rect" hidden/></svg><div class="tip" hidden></div>${zoomed ? '<button type="button" class="zoom-reset">Reset zoom</button>' : ''}</div>`;
  }
  const n2 = (v, d) => v.toFixed(d).replace('-', '−');
  const sig = (res, err) => `${n2(Math.abs(res / err), 1)}σ`;                 // how far from the fit, in error bars
  const byComp = (rows) => { const m = {}; rows.forEach((r) => (m[r.index] = m[r.index] || []).push(r)); return Object.entries(m).sort((a, b) => a[0] - b[0]); };
  // the residual strip: data minus model against time, symmetric around 0, at the scale of the error bars
  const strip = (o) => chart(Object.assign({ h: 118, zero: true, sym: true, yt: 3, xlab: 'MJD' }, o));
  const arcs = (dash) => (Array.isArray(dash[0][0]) ? dash : [dash]);   // a dashed curve: one arc, or several
  const tspan = (ts) => { const a = Math.min(...ts), b = Math.max(...ts), d = (b - a || 100) * 0.07; return [a - d, b + d]; };
  // the caption of a plot: only what the plot does not say itself, what is drawn and how, the curve of the quick fit
  const caption = (what, fit, curve, before) => [what, fit ? curve : `${before || 'The curve'} appears once the data are fitted.`].filter(Boolean).join(' ');
  // onPick(id): a click on a measurement of Prepare (rows with id, out, src), to leave it out of the fit or take it back
  function openPlot(f, QF, onPick) {
    if (viewFile !== f.name) { views = {}; anchors = {}; spots = {}; viewFile = f.name; }
    last = [f, QF, onPick];
    const scroll = [$('plot-body').scrollTop, $('plot-dialog').scrollTop];   // a zoom redraws the plot where it was
    const t = f.type, rows = f.rows.slice().sort((a, b) => a.mjd - b.mjd);
    const stats = { hidden: 0, total: 0 };
    let body = '', note = '';
    const fit = QF && QF.best, M = self.OracleQuickFit.model, sys = fit ? M.system(fit.m0, fit.orbits) : null;
    // each chart, with its residual strips, in a box titled with whose measurements they are
    const plotBox = (title, count, inner) => `<div class="plot-box"><p class="panel-title"><span class="key">${title}</span>${count ? `<span class="muted">· ${count}</span>` : ''}</p>${inner}</div>`;
    // the residuals of one companion, in the coordinates of the file: (δRA, δDec) or (Sep, PA)
    const skyRes = (c, rs, W = 340) => {
      const xr = tspan(rs.map((r) => r.mjd)), k = c - 1;
      const mod = (r) => { const [x, y] = M.relPos(sys, k, r.mjd); return [fit.plx * x, fit.plx * y]; };      // (δDec, δRA) in mas
      const wrap = (a) => ((a + 540) % 360) - 180;
      const comp = t.fmt === 'radec'
        ? [['δRA', 'mas', (r) => r.ra - mod(r)[1], (r) => r.era, 2], ['δDec', 'mas', (r) => r.dec - mod(r)[0], (r) => r.edec, 2]]
        : [['Sep', 'mas', (r) => r.sep_mas - Math.hypot(...mod(r)), (r) => r.dsep_mas, 2],
           ['PA', '°', (r) => wrap(r.pa_deg - Math.atan2(mod(r)[1], mod(r)[0]) * 180 / Math.PI), (r) => r.dpa_deg, 3]];
      return comp.map(([nm, u, res, err, d], j) => strip({ w: W, xt: W > 400 ? 6 : 3, xr, noXlab: j === 0, zx: `sky${c}-t`, zy: `sky${c}-r${j}`, label: `Residuals in ${nm} of companion ${c}`, ylab: `Residual (${u})`, tag: nm,
        series: [{ k, pts: rs.map((r) => ({ x: r.mjd, y: res(r), ey: err(r), row: r.src ? r : null, z: skyZ(c, r), tip: `Companion ${c}|MJD\u00a0${n2(r.mjd, 1)}|${nm} residual ${n2(res(r), d)} ± ${n2(err(r), d)}\u00a0${u}` })) }] })).join('');
    };
    // how far a position is from the orbit of the fit, in error bars, along each axis of the file
    function skyZ(c, r) {
      if (!fit || !fit.orbits[c - 1]) return '';
      const [x, y] = M.relPos(sys, c - 1, r.mjd), dec = fit.plx * x, ra = fit.plx * y;
      if (t.fmt === 'radec') return `${sig(r.ra - ra, r.era)} from the fit in δRA, ${sig(r.dec - dec, r.edec)} in δDec`;
      const pa = ((r.pa_deg - Math.atan2(ra, dec) * 180 / Math.PI + 540) % 360) - 180;
      return `${sig(r.sep_mas - Math.hypot(ra, dec), r.dsep_mas)} from the fit in separation, ${sig(pa, r.dpa_deg)} in position angle`;
    }
    if (t.key === 'relative_astrometry') {
      const sky = rows.map((r) => {
        if (t.fmt === 'radec') return { ...r, dec: r.dec_mas, ra: r.ra_mas, edec: r.ddec_mas, era: r.dra_mas };
        const p = Oracle.polar.to(r.sep_mas, r.pa_deg * Math.PI / 180, r.dsep_mas, r.dpa_deg * Math.PI / 180, r.corr || 0);
        return { ...r, dec: p.n, ra: p.e, edec: p.sn, era: p.se };
      });
      // one companion: the whole width of the window, as Gaia; several: side by side, each at half
      const groups = byComp(sky), W = groups.length === 1 ? 700 : 340, H = groups.length === 1 ? 440 : 330;
      body = `<div class="panels">${groups.map(([c, rs]) => plotBox(`${swatch(c - 1)}Companion ${c}`, `${rs.length} dates`, chart({
        w: W, h: H, equal: true, xrev: true, star: true, lineInRange: true, dashInRange: true, compass: true, stats, label: `Sky positions of companion ${c}`, zx: `sky${c}-x`, zy: `sky${c}-y`,
        xlab: 'δRA (mas)', ylab: 'δDec (mas)',
        // the orbit over one period: solid between the first and the last measurement, dashed over the rest (all solid
        // once the measurements cover a whole turn); enough points to follow the reflex motion due to the inner orbits
        series: [{ k: c - 1, ...(fit && fit.orbits[c - 1] ? (() => { const P = fit.orbits[c - 1].P, Pin = Math.min(Infinity, ...[P, ...fit.orbits.slice(0, c - 1).map((o) => o.P)].filter((x) => x > 0));   // NaN when unbound
          const arc = (t0, t1) => { const N = Math.min(6000, Math.max(120, Math.ceil(30 * (t1 - t0) / Pin)));
            return Array.from({ length: N + 1 }, (_, j) => { const [x, y] = M.relPos(sys, c - 1, t0 + (t1 - t0) * j / N); return [fit.plx * y, fit.plx * x]; }); };
          const ts = rs.map((r) => r.mjd), a = Math.min(...ts), b = Math.max(...ts);
          if (!(P > 0)) { const m = 0.25 * (b - a); return { line: arc(a, b), dash: [arc(a - m, a), arc(b, b + m)] }; }   // unbound: a quarter of the time of the data on each side
          return b - a >= P ? { line: arc(a, a + P), dash: null } : { line: arc(a, b), dash: arc(b, a + P) }; })() : { line: null, dash: null }),
          pts: rs.map((r) => ({ t: r.mjd, x: r.ra, y: r.dec, ex: r.era, ey: r.edec, row: r.src ? r : null, z: skyZ(c, r),
          tip: `Companion ${c}|MJD\u00a0${n2(r.mjd, 1)}|δRA ${n2(r.ra, 2)} ± ${n2(r.era, 2)}\u00a0mas, δDec ${n2(r.dec, 2)} ± ${n2(r.edec, 2)}\u00a0mas` })) }] }) + (fit && fit.orbits[c - 1] ? skyRes(c, rs, W) : ''))).join('')}</div>`;
      note = caption(`Each companion around the central body (${STAR}), at its own scale, north up and east to the left.`, fit,
        'The curve, the quick fit, dashed beyond the measurements.' + (fit && fit.orbits.length > 1 ? ' An outer orbit wobbles, the central body moving around the inner companions.' : ''), 'The orbit');
    } else if (t.key === 'gaia') {
      // w changes direction with each transit, so a curve of w itself means nothing. With a fit, the central body on the
      // sky around the center of mass, the parallax and the proper motion taken out: each transit where the fit puts it
      // on that date, moved by its residual along the scan direction (sin psi, cos psi) in (RA, Dec), its error bar along
      // that direction too; the orbit solid while Gaia observed, dashed over the rest of one period. Then the residuals.
      const res = (r) => r.w_mas - M.gaiaW(sys, fit.g, QF.t0, { t: r.mjd, psi: r.psi_deg, fplx: r.fplx });
      // what Gaia sees: the central body, or the photocenter when a companion of the fit shines (beta above 0)
      const mix = fit ? [['--star', 1 - fit.orbits.reduce((a, o) => a + (o.beta > 0 ? o.beta : 0), 0), 0], ...fit.orbits.map((o, k) => [`--c${k % 5 + 1}`, o.beta > 0 ? o.beta : 0, k + 1])].filter((m) => m[1] > 0) : [];
      const phot = mix.length > 1, lc = phot ? Oracle.lightColor(mix, fit.orbits.length) : null;
      const who = phot ? `Photocenter of the ${mix.map(([, , j]) => (j ? `companion ${j}` : 'central body')).join(' and ')}` : 'Central body';
      const look = phot ? { color: lc, hex: true } : {}, sw = phot ? hexSw(lc) : swatch(-1), HEX = phot ? hexSw(lc) : STAR;
      const tip = (r) => `${phot ? 'Photocenter' : 'Central body'}|MJD\u00a0${n2(r.mjd, 1)}|w ${n2(r.w_mas, 3)} ± ${n2(r.dw_mas, 3)}\u00a0mas, ψ ${n2(r.psi_deg, 1)}°` + (fit ? `, residual ${n2(res(r), 3)}\u00a0mas` : '');
      if (fit) {
        const at = (t) => { const [x, y] = M.starPos(sys, t); return [fit.plx * y, fit.plx * x]; };   // (δRA, δDec) in mas
        const ts = rows.map((r) => r.mjd), a = Math.min(...ts), b = Math.max(...ts), P = fit.orbits[0].P;
        const Pin = Math.min(Infinity, ...fit.orbits.map((o) => o.P).filter((x) => x > 0)), N = (span) => Math.min(6000, Math.max(200, Math.ceil(30 * span / Pin)));
        const arcOf = (f, t0, t1) => { const n = N(t1 - t0); return Array.from({ length: n + 1 }, (_, j) => f(t0 + (t1 - t0) * j / n)); };
        const arc = (t0, t1) => arcOf(at, t0, t1);
        // with a photocenter, the bodies whose light it mixes are drawn too, around the same center of mass: the central
        // body is the photocenter moved back by the light of each companion, a companion is the central body plus its
        // position from it (the barycenter view of Analyze)
        const rel = (k, t) => { const [x, y] = M.relPos(sys, k, t); return [fit.plx * y, fit.plx * x]; };
        const bodyAt = (j) => (t) => { const p = at(t); fit.orbits.forEach((o, k) => { if (o.beta > 0) { const q = rel(k, t); p[0] -= o.beta * q[0]; p[1] -= o.beta * q[1]; } });
          if (j) { const q = rel(j - 1, t); p[0] += q[0]; p[1] += q[1]; } return p; };
        // solid while Gaia observed. One companion: the orbit closed, dashed over the rest of one period (all solid when
        // Gaia covered a whole one). Several: the loops drift and close only over the outer period, so 15 % of the time
        // of the data dashed on each side, and whether the curve closes shows whether Gaia covered a whole inner turn.
        const one = fit.orbits.length === 1 && P > 0, d = 0.15 * (b - a), seen = one && b - a >= P ? arc(a, a + P) : arc(a, b);
        const rest = one ? (b - a >= P ? null : arc(b, a + P)) : [arc(a - d, a), arc(b, b + d)];
        const bodies = phot ? mix.map(([, , j]) => { const f = bodyAt(j);
          return { k: j - 1, line: one && b - a >= P ? arcOf(f, a, a + P) : arcOf(f, a, b), dash: one ? (b - a >= P ? null : arcOf(f, b, a + P)) : [arcOf(f, a - d, a), arcOf(f, b, b + d)], pts: [] }; }) : [];
        const bodyName = (j) => (j ? `Companion ${j}` : 'Central body');
        const legend = phot ? `<div class="legend"><span>${sw}Photocenter</span>${mix.map(([, , j]) => `<span>${swatch(j - 1)}${bodyName(j)}</span>`).join('')}</div>` : '';
        const xr = tspan(ts);
        body = plotBox(`${sw}${who}`, `${rows.length} transits`, legend + chart({
          w: 700, h: 440, equal: true, xrev: true, com: true, lineInRange: true, dashInRange: true, compass: true, stats, label: `Orbit of the ${phot ? 'photocenter' : 'central body'} on the sky, with the Gaia transits`, zx: 'g-x', zy: 'g-y',
          xlab: 'δRA (mas)', ylab: 'δDec (mas)',
          series: [...bodies, { k: -1, ...look, line: seen, dash: rest, pts: rows.map((r) => {
            const [x0, y0] = at(r.mjd), q = res(r), sn = Math.sin(r.psi_deg * Math.PI / 180), cs = Math.cos(r.psi_deg * Math.PI / 180), x = x0 + q * sn, y = y0 + q * cs;
            return { x, y, seg: [[x - r.dw_mas * sn, y - r.dw_mas * cs], [x + r.dw_mas * sn, y + r.dw_mas * cs]], tip: tip(r), row: r.src ? r : null, z: `${sig(q, r.dw_mas)} from the fit` };
          }) }] })
          + strip({ w: 700, h: 130, xr, zx: 'g-t', zy: 'g-r', label: 'Residuals of the Gaia transits', ylab: 'Residual (mas)',
            series: [{ k: -1, ...look, pts: rows.map((r) => ({ x: r.mjd, y: res(r), ey: r.dw_mas, tip: tip(r), row: r.src ? r : null, z: `${sig(res(r), r.dw_mas)} from the fit` })) }] }));
        note = caption(`The ${phot ? 'photocenter' : 'central body'} (${HEX}) around the center of mass of the system (+), north up and east to the left, without the parallax and the proper motion of the quick fit.${phot ? ` With the orbits of ${mix.map(([, , j]) => `${j ? `companion ${j}` : 'the central body'} (${j ? swatch(j - 1) : STAR})`).join(' and ')}.` : ''}`, fit,
          'The curve, the quick fit, dashed beyond the observations of Gaia.' + (fit.orbits.length > 1 ? ' Its loops do not close, the central body moving around the outer companions too.' : '')
          + ` Each transit is placed where the fit puts the ${phot ? 'photocenter' : 'central body'}, moved by its residual along its scan.`);
      } else {
        body = plotBox(`${swatch(-1)}Central body`, `${rows.length} transits`, chart({ w: 700, h: 300, zx: 'g-t', zy: 'g-y', label: 'Gaia epoch astrometry of the central body', xlab: 'MJD', ylab: 'w (mas)', stats,
          series: [{ k: -1, pts: rows.map((r) => ({ x: r.mjd, y: r.w_mas, ey: r.dw_mas, tip: tip(r), row: r.src ? r : null })) }] }));
        note = caption(`w, the position of the central body (${STAR}) along the scan of each transit, which mixes parallax, proper motion and orbit.`, null, '',
          'The orbit on the sky, around the center of mass,');
      }
    } else {
      const rel = t.key === 'relative_rv', v = rel ? 'rv_rel_kms' : 'rv_kms', e = rel ? 'drv_rel_kms' : 'drv_kms';
      const groups = byComp(rows);
      const who = (c) => (+c === 0 ? 'Central body' : `Companion ${c}`);
      const title = groups.length === 1 ? `${swatch(kOf(groups[0][0]))}${who(groups[0][0])}` : 'All companions';
      let inner = groups.length > 1 ? `<div class="legend">${groups.map(([c]) => `<span>${swatch(kOf(c))}${who(c)}</span>`).join('')}</div>` : '';
      // with a fit, the time axis goes 15 % beyond the data on each side, as for Gaia, and the curve of each body is solid
      // between its first and its last measurement, dashed over the rest
      const all = rows.map((r) => r.mjd), A = Math.min(...all), B = Math.max(...all), mg = 0.15 * ((B - A) || 100);
      const xr = fit ? [A - mg, B + mg] : tspan(all);
      const model = (c, x) => (rel ? M.relRV(sys, c - 1, x) : M.starRV(sys, fit.V0, x));
      const piece = (c, a, b) => { const n = Math.max(2, Math.ceil(500 * (b - a) / (xr[1] - xr[0]))); return Array.from({ length: n + 1 }, (_, j) => { const x = a + (b - a) * j / n; return [x, model(c, x)]; }); };
      const curve = (c, rs) => { if (!fit || (rel && !fit.orbits[c - 1])) return { line: null, dash: null };
        const ts = rs.map((r) => r.mjd), a = Math.min(...ts), b = Math.max(...ts);
        return { line: piece(c, a, b), dash: [[xr[0], a], [b, xr[1]]].filter(([u, w]) => w > u).map(([u, w]) => piece(c, u, w)) }; };
      inner += chart({ w: 700, h: 300, zx: 'rv-t', zy: 'rv-y', label: t.name, xlab: 'MJD', ylab: rel ? 'Relative radial velocity (km/s)' : 'Absolute radial velocity (km/s)', stats, xr, noXlab: !!fit,
        series: groups.map(([c, rs]) => ({ k: kOf(c), ...curve(+c, rs), pts: rs.map((r) => ({ t: r.mjd, x: r.mjd, y: r[v], ey: r[e], row: r.src ? r : null,
          z: fit && (!rel || fit.orbits[c - 1]) ? `${sig(r[v] - model(+c, r.mjd), r[e])} from the fit` : '',
          tip: `${who(c)}|MJD\u00a0${n2(r.mjd, 1)}|${n2(r[v], 3)} ± ${n2(r[e], 3)}\u00a0km/s` })) })) });
      if (fit) inner += strip({ w: 700, h: 130, xr, zx: 'rv-t', zy: 'rv-r', label: `Residuals of ${t.name}`, ylab: 'Residual (km/s)',
        series: groups.filter(([c]) => !rel || fit.orbits[c - 1]).map(([c, rs]) => ({ k: kOf(c), pts: rs.map((r) => ({ x: r.mjd, y: r[v] - model(+c, r.mjd), ey: r[e], row: r.src ? r : null, z: `${sig(r[v] - model(+c, r.mjd), r[e])} from the fit`,
          tip: `${who(c)}|MJD\u00a0${n2(r.mjd, 1)}|residual ${n2(r[v] - model(+c, r.mjd), 3)} ± ${n2(r[e], 3)}\u00a0km/s` })) })) });
      body = plotBox(title, `${rows.length} measurements`, inner);
      note = caption('', fit, 'The curve, the quick fit, dashed beyond the measurements.');
    }
    $('plot-title').textContent = t.name + (t.sub ? ' ' + t.sub : '');
    $('plot-file').innerHTML = DOC + esc(f.name);
    const below = fit ? ', seen in the residuals' : '';
    if (stats.hidden) note += stats.hidden === stats.total ? ` Error bars all hidden behind their markers${below}.`
      : ` ${stats.hidden} of the ${stats.total} error bars hidden behind their markers${below}.`;
    $('plot-body').innerHTML = body + (note ? `<p class="plot-note">${note}</p>` : '');
    $('plot-body').querySelectorAll('.plot-wrap').forEach((w) => {
      const tip = w.querySelector('.tip');
      w.querySelectorAll('[data-tip]').forEach((c) => {
        c.addEventListener('pointerenter', () => {
          const [a, b, cc, ...more] = c.dataset.tip.split('|').map(Oracle.tipHtml);
          tip.innerHTML = `<div><span style="display:inline-flex;vertical-align:-1px">${swatch(+c.dataset.k)}</span> ${a} <span class="muted">· ${b}</span></div><div>${cc}</div>`
            + more.map((m, j) => `<div class="${j === more.length - 1 && /Click|choice/.test(m) ? 'act' : 'muted'}">${m}</div>`).join('');
          const box = w.getBoundingClientRect(), p = c.getBoundingClientRect();
          tip.style.left = (p.left + p.width / 2 - box.left) + 'px'; tip.style.top = (p.top - box.top) + 'px'; tip.hidden = false;
        });
        c.addEventListener('pointerleave', () => { tip.hidden = true; });
      });
    });
    $('plot-body').querySelectorAll('svg.chart[data-zx]').forEach(zoomable);
    if (onPick) $('plot-body').querySelectorAll('[data-id]').forEach((c) => c.addEventListener('click', () => onPick(c.dataset.id)));
    [$('plot-body').scrollTop, $('plot-dialog').scrollTop] = scroll;
    if (!$('plot-dialog').open) $('plot-dialog').showModal();
  }
  // drag a rectangle to zoom on it (a thin one zooms on time only); double-click or Reset zoom to see everything again
  function zoomable(svg) {
    const [l, t, pw, ph] = svg.dataset.box.split(' ').map(Number), [x0, x1, y0, y1] = svg.dataset.range.split(' ').map(Number);
    const rev = !!svg.dataset.xrev, rect = svg.querySelector('.zoom-rect');
    const toData = (px, py) => [rev ? x1 - (px - l) / pw * (x1 - x0) : x0 + (px - l) / pw * (x1 - x0), y1 - (py - t) / ph * (y1 - y0)];
    const local = (e) => { const p = new DOMPoint(e.clientX, e.clientY).matrixTransform(svg.getScreenCTM().inverse()); return [Math.min(l + pw, Math.max(l, p.x)), Math.min(t + ph, Math.max(t, p.y))]; };
    const redraw = () => openPlot(...last);
    const key = svg.dataset.zx + '|' + svg.dataset.zy;
    const reset = () => { delete views[svg.dataset.zx]; delete views[svg.dataset.zy]; delete anchors[key]; redraw(); };
    let start = null;
    svg.addEventListener('mousedown', (e) => { if (e.button !== 0) return; e.preventDefault(); });   // no selection of text (Safari)
    svg.addEventListener('pointerdown', (e) => {
      if (e.pointerType === 'touch' || e.button !== 0) return;       // on a phone, a finger scrolls the page
      if (e.target.closest && e.target.closest('[data-id]')) return;  // a click on a measurement leaves it out: no zoom (and no capture, which would take the click)
      const p = local(e);
      if (p[0] <= l || p[0] >= l + pw || p[1] <= t || p[1] >= t + ph) return;
      start = p; try { svg.setPointerCapture(e.pointerId); } catch (err) { /* synthetic event */ } e.preventDefault();
    });
    svg.addEventListener('pointermove', (e) => {
      if (!start) return;
      const [a, b] = local(e);
      Object.entries({ x: Math.min(a, start[0]), y: Math.min(b, start[1]), width: Math.abs(a - start[0]), height: Math.abs(b - start[1]) }).forEach(([k, v]) => rect.setAttribute(k, v));
      rect.removeAttribute('hidden');                                   // an SVG element has no hidden property
    });
    svg.addEventListener('pointerup', (e) => {
      if (!start) return;
      const p = local(e), w = Math.abs(p[0] - start[0]), h = Math.abs(p[1] - start[1]);
      const [ax, ay] = toData(...start), [bx, by] = toData(...p);
      start = null; rect.setAttribute('hidden', '');
      if (w < 6) return;                                              // a click, not a rectangle
      let xr = [Math.min(ax, bx), Math.max(ax, bx)], yr = h < 6 ? null : [Math.min(ay, by), Math.max(ay, by)];
      if (svg.dataset.equal && yr) {                                  // the sky keeps the same mas per pixel on both axes
        const k = Math.max((xr[1] - xr[0]) / pw, (yr[1] - yr[0]) / ph), cx = (xr[0] + xr[1]) / 2, cy = (yr[0] + yr[1]) / 2;
        xr = [cx - k * pw / 2, cx + k * pw / 2]; yr = [cy - k * ph / 2, cy + k * ph / 2];
      }
      views[svg.dataset.zx] = xr;
      if (yr) views[svg.dataset.zy] = yr;
      const inside = (spots[key] || []).filter(([, x, y]) => x >= xr[0] && x <= xr[1] && (!yr || (y >= yr[0] && y <= yr[1])));
      if (inside.length) anchors[key] = { ids: inside.map((q) => q[0]), mx: mean(inside.map((q) => q[1])), my: mean(inside.map((q) => q[2])) };
      else delete anchors[key];
      redraw();
    });
    svg.addEventListener('dblclick', reset);
    const btn = svg.parentNode.querySelector('.zoom-reset');
    if (btn) btn.addEventListener('click', reset);
  }
  const dlg = $('plot-dialog');
  if (dlg) dlg.addEventListener('click', (e) => { if (e.target === dlg) dlg.close(); });   // a click outside closes it
  self.OracleDataPlot = { open: openPlot, swatch, PLOT_ICON, marker, starPath, colour, STAR };   // the conventions, for the small curves of Prepare
})();
