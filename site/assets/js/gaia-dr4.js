// Oracle site: Gaia DR4 epoch astrometry -> the Gaia data file of Oracle (astrometry_gaia.csv), in the browser.
// A translation of dr4_vers_oracle.py (a script of the authors, checked against it on Gaia BH3).
// The raw file has one line per transit, the values of its CCDs written "(a, b, ...)". The same table saved by pandas
// (to_pandas then to_csv, as after the ESA notebook) is read too, its values written "[a b ...]" over several lines,
// True and False, and -- when masked. Two selections:
//  - 'esa': the CCDs used by the astrometric solution of Gaia (used_by_agis_al), as the ESA notebook for Gaia BH3;
//  - 'binarys': the cleaning of Binarys (getGaiaFullEpochAstroBinarysInput, team of C. Babusiaux): detection CCD
//    out, CCDs at more than 5 MAD from the median of their transit out, transits before DR4 and blended ones out,
//    uncertainties times the TUWE above 1.1, transits with an odd TUWE (5 MAD) out.
// Then one line per transit (weighted means) or per CCD, the perspective acceleration (optional) and the parallax
// zero point (optional).
(function () {
  const JD_J2010 = 2455197.5;                      // origin of the TCB times of Gaia (ns)
  const JD_J2017_5 = 2451545.0 + 17.5 * 365.25;    // reference epoch of DR4
  const A_KMS = 4.740470446;                       // km/s per au/yr
  const MAS = Math.PI / (180 * 3600 * 1000);
  const DR4_START = ((2015 - 2010) + (1389.112794 - 1717.6256) / 1461) * 365.25;   // OBMT 1389.112794, days since J2010
  const NEED = ['source_id', 'transit_id', 'obs_time_tcb', 'obs_time_bary_corr', 'scan_pos_angle', 'parallax_factor_al',
    'colour_factor_al', 'centroid_pos_al', 'centroid_pos_error_al', 'used_by_agis_al'];

  // the lines of a CSV text: fields between quotes may hold commas and line breaks (the values of the CCDs)
  function records(text) {
    const out = [];
    let row = [], cur = '', q = false;
    for (let i = 0; i < text.length; i++) {
      const c = text[i];
      if (q) {
        if (c === '"') { if (text[i + 1] === '"') { cur += '"'; i++; } else q = false; }
        else cur += c;
      } else if (c === '"') q = true;
      else if (c === ',') { row.push(cur); cur = ''; }
      else if (c === '\n' || c === '\r') {
        if (c === '\r' && text[i + 1] === '\n') i++;
        row.push(cur); cur = '';
        if (row.some((x) => x.trim())) out.push(row);
        row = [];
      } else cur += c;
    }
    row.push(cur);
    if (row.some((x) => x.trim())) out.push(row);
    return out;
  }
  // one line of CSV (the header)
  function cells(line) {
    const out = [];
    let cur = '', q = false;
    for (let i = 0; i < line.length; i++) {
      const c = line[i];
      if (c === '"') { if (q && line[i + 1] === '"') { cur += '"'; i++; } else q = !q; }
      else if (c === ',' && !q) { out.push(cur); cur = ''; }
      else cur += c;
    }
    out.push(cur);
    return out;
  }
  const MISSING = new Set(['', 'nan', 'NaN', 'None', 'NA', '--']);
  const num = (x) => (MISSING.has(String(x).trim()) ? NaN : Number(x));
  // the values of the CCDs, "(a, b, ...)" or "[a b ...]"
  const split = (v) => { const s = String(v).trim().replace(/^[([]|[)\]]$/g, '').trim(); return s ? s.split(/\s*,\s*|\s+/) : ['']; };
  const yes = (x) => String(x).trim().toLowerCase() === 'true';
  const median = (a) => { const s = [...a].sort((x, y) => x - y), n = s.length; return n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2; };
  const mad = (a) => { const m = median(a); return 1.4826 * median(a.map((x) => Math.abs(x - m))); };   // as mad() of R

  // is this text a raw file of epoch astrometry? (its first line)
  function detect(text) {
    const head = cells(String(text).replace(/^﻿/, '').split(/\r?\n/, 1)[0]).map((c) => c.trim());
    return NEED.every((c) => head.includes(c));
  }
  // the transits of the file, by source
  function parse(text) {
    const lines = records(String(text).replace(/^﻿/, ''));
    const head = lines[0].map((c) => c.trim());
    const rows = lines.slice(1).map((c) => { const r = {}; head.forEach((h, j) => { if (h) r[h] = c[j] === undefined ? '' : c[j]; }); return r; });
    const sources = [];
    rows.forEach((r) => { let s = sources.find((x) => x.id === r.source_id); if (!s) sources.push(s = { id: r.source_id, transits: 0 }); s.transits++; });
    return { rows, sources };
  }

  function esa(rows) {                             // read_source
    const out = [];
    let kept = 0;
    rows.forEach((tr) => {
      const before = out.length;
      const t = split(tr.obs_time_tcb), w = split(tr.centroid_pos_al), s = split(tr.centroid_pos_error_al),
        psi = split(tr.scan_pos_angle), col = split(tr.colour_factor_al), used = split(tr.used_by_agis_al);
      for (let k = 0; k < Math.min(t.length, w.length, s.length, psi.length, col.length, used.length); k++) {
        if (!yes(used[k]) || MISSING.has(w[k])) continue;
        const days = (Number(t[k]) + num(tr.obs_time_bary_corr)) / 1e9 / 86400;
        out.push([JD_J2010 + days, Number(w[k]), Number(s[k]), Number(psi[k]), num(tr.parallax_factor_al), Number(col[k]), kept]);
      }
      if (out.length > before) kept++;
    });
    out.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    return { data: out, kept };
  }

  function binarys(rows) {                         // read_source_binarys (cleanTUWEsigma = 5, applyTUWE)
    let transits = [];
    rows.filter((tr) => !yes(tr.blended) && !Number.isNaN(num(tr.parallax_factor_al))).forEach((tr) => {
      const days = split(tr.obs_time_tcb).map((x) => (num(x) + num(tr.obs_time_bary_corr)) / 1e9 / 86400);
      const w = split(tr.centroid_pos_al).map(num), psi = split(tr.scan_pos_angle).map(num), col = split(tr.colour_factor_al).map(num);
      let sig = split(tr.centroid_pos_error_al).map(num);
      let keep = w.map((x) => !Number.isNaN(x));
      if (w.length > 1) {
        keep[0] = false;                           // the detection CCD (SM)
        const ref = w.filter((_, k) => keep[k]), m = median(ref), d = 5 * mad(ref);
        keep = keep.map((ok, k) => ok && Math.abs(w[k] - m) < d);
      }
      keep = keep.map((ok, k) => ok && days[k] > DR4_START);
      const idx = keep.map((ok, k) => (ok ? k : -1)).filter((k) => k >= 0);
      if (!idx.length) return;
      const p = idx.map((k) => 1 / sig[k] ** 2), sp = p.reduce((a, b) => a + b, 0);
      const mean = idx.reduce((a, k, j) => a + w[k] * p[j], 0) / sp;
      const tuwe = mad(idx.map((k) => (w[k] - mean) / sig[k]));
      if (tuwe > 1.1) sig = sig.map((x) => x * tuwe);
      transits.push({ tuwe, ccds: idx.map((k) => [JD_J2010 + days[k], w[k], sig[k], psi[k], num(tr.parallax_factor_al), col[k]]) });
    });
    const tu = transits.map((t) => t.tuwe), m = median(tu), d = 5 * mad(tu);
    transits = transits.filter((t) => !(Math.abs(t.tuwe - m) > d));
    transits.sort((a, b) => a.ccds[0][0] - b.ccds[0][0]);
    const out = [];
    transits.forEach((t, n) => t.ccds.forEach((c) => out.push(c.concat(n))));
    return { data: out, kept: transits.length };
  }

  function binTransits(data) {                     // bin_transits: weighted means, error 1/sqrt(sum of weights)
    const by = new Map();
    data.forEach((r) => { if (!by.has(r[6])) by.set(r[6], []); by.get(r[6]).push(r); });
    const out = [...by.entries()].sort((a, b) => a[0] - b[0]).map(([k, d]) => {
      const wt = d.map((r) => 1 / r[2] ** 2), sw = wt.reduce((a, b) => a + b, 0);
      const avg = (j) => d.reduce((a, r, i) => a + r[j] * wt[i], 0) / sw;
      const sn = d.reduce((a, r, i) => a + wt[i] * Math.sin(r[3] * Math.PI / 180), 0), cs = d.reduce((a, r, i) => a + wt[i] * Math.cos(r[3] * Math.PI / 180), 0);
      return [avg(0), avg(1), 1 / Math.sqrt(sw), Math.atan2(sn, cs) * 180 / Math.PI, d[0][4], avg(5), k];
    });
    return out.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  }

  // o: { source, selection: 'esa' | 'binarys', per: 'transit' | 'ccd', vr, plx (perspective), zp (parallax bias, mas) }
  function convert(parsed, o) {
    const rows = parsed.rows.filter((r) => r.source_id === o.source);
    if (!rows.length) throw new Error(`No source ${o.source} in this file.`);
    const r = o.selection === 'binarys' ? binarys(rows) : esa(rows);
    let data = r.data;
    // a value missing (the color factor, the parallax factor) would stop the reading of the file made: its CCD is left out,
    // and without any color factor the column is not written
    const color = data.some((x) => Number.isFinite(x[5]));
    data = data.filter((x) => x.slice(0, color ? 6 : 5).every(Number.isFinite) && x[2] > 0);
    const ccds = data.length;
    if (!ccds) throw new Error('No measurement kept for this source.');
    if (o.per === 'transit') data = binTransits(data);
    if (o.vr !== undefined && o.vr !== null) {     // perspective: w, sigma and c times D = 1 + mu_r t
      const muR = o.vr * o.plx * MAS / A_KMS;
      data = data.map((x) => { const D = 1 + muR * (x[0] - JD_J2017_5) / 365.25; return [x[0], x[1] * D, x[2] * D, x[3], x[4], x[5] * D, x[6]]; });
    }
    if (o.zp !== undefined && o.zp !== null) data = data.map((x) => [x[0], x[1] - x[4] * o.zp, x[2], x[3], x[4], x[5], x[6]]);
    const f = (x, n) => (Number.isFinite(x) ? x.toFixed(n) : 'nan');
    const csv = 'index, mjd, w_mas, dw_mas, psi_deg, fplx' + (color ? ', color' : '') + '\n'
      + data.map((x) => `0, ${f(x[0] - 2400000.5, 8)}, ${f(x[1], 9)}, ${f(x[2], 9)}, ${f(x[3], 9)}, ${f(x[4], 9)}${color ? `, ${f(x[5], 9)}` : ''}`).join('\n') + '\n';
    return { csv, lines: data.length, ccds, transitsKept: r.kept, transits: rows.length };
  }

  window.OracleGaiaDR4 = { detect, parse, convert };
})();
