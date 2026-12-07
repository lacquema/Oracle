// Oracle site, Prepare page: form -> config.toml, with checks before running.
// The parameter file (TOML) is read by oracle run (oracle/translate.py), which writes the answers the Fortran reads.

(function () {
  const $ = (id) => document.getElementById(id);
  const form = $('form');
  const ORBIT_COLS = [
    ['mass', 'm'], ['a', 'a'], ['e', 'e'], ['i', 'i'], ['Omega', 'Ω'], ['omega', 'ω'], ['tp', 'tp'],
  ];
  const PRIOR_LAWS = [['normal', 'Normal'], ['lognormal', 'Log-normal'], ['uniform', 'Uniform'], ['fixed', 'Fixed']];
  const STORE_KEY = 'oracle-prepare-v1';

  // ---------- Data files ----------
  // CSV files dropped in the page and read here (nothing is uploaded). The type comes from the columns. One box per type,
  // in the order the data were added, with its files inside as objects (what was read in each, its errors, what is kept
  // of it), then the settings of the type (jitters, offsets). Several files of one type go together. Under each file,
  // what is kept: by companion, by instrument (an `instrument` column), by dates, and the measurements left out with a
  // click in the plot. Only what is kept is fitted, and copied into the folder of the run. The texts are kept in the
  // browser.
  const FILES_KEY = 'oracle-prepare-files-v1';
  const DOC = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M3.5 1.5 H9.5 L12.5 4.5 V14.5 H3.5 Z M9.5 1.5 V4.5 H12.5"/></svg>';
  const ICON = (n) => `<svg class="ic" viewBox="0 0 24 24" aria-hidden="true"><circle class="ring" cx="12" cy="12" r="10.6"/><use href="#i-${n}"/></svg>`;
  const TYPES = [                                                     // the TOML table, a name, the columns needed, the optional ones
    { key: 'relative_astrometry', flag: 't_relastro', fmt: 'radec', name: 'Relative astrometry', sub: '(Dec, RA)', need: ['index', 'mjd', 'dec_mas', 'ra_mas', 'ddec_mas', 'dra_mas'], opt: ['corr'] },
    { key: 'relative_astrometry', flag: 't_relastro', fmt: 'seppa', name: 'Relative astrometry', sub: '(Sep, PA)', need: ['index', 'mjd', 'sep_mas', 'pa_deg', 'dsep_mas', 'dpa_deg'], opt: ['corr'] },
    // absolute radial velocities: index 0 (the central body) for now; companions (index k) will come with F1
    { key: 'absolute_rv', flag: 't_starrv', name: 'Absolute radial velocities', need: ['index', 'mjd', 'rv_kms', 'drv_kms'], opt: [], min: 0, max: 0 },
    { key: 'relative_rv', flag: 't_relrv', name: 'Relative radial velocities', need: ['index', 'mjd', 'rv_rel_kms', 'drv_rel_kms'], opt: [], min: 1 },
    // Gaia epoch astrometry: index 0 (the photocenter of the central body) for now; resolved companions (index k) will come with F5
    { key: 'gaia', flag: 't_gaia', name: 'Gaia epoch astrometry', need: ['index', 'mjd', 'w_mas', 'dw_mas', 'psi_deg', 'fplx'], opt: ['color'], min: 0, max: 0 },
  ];
  const UNCERT = { ddec_mas: 1, dra_mas: 1, dsep_mas: 1, dpa_deg: 1, drv_kms: 1, drv_rel_kms: 1, dw_mas: 1 };   // uncertainties: above 0
  const OPT_DEFAULTS = { rvjit: true, rvv0: '', rvjit0: '', gaiajit: true, gaiajit0: '', typed: [] };   // empty until the quick fit fills them (no arbitrary 0 to forget); typed: given by hand
  let expected = [];                                                  // { key, name }: data files named in an opened parameter file
  let files = [];
  // the types of data the opened parameter file expects, and not given yet (any file name will do)
  const typeName = (key) => (TYPES.find((t) => t.key === key) || { name: key }).name;
  const missingTypes = () => expected.filter((x) => !goodFiles().some((f) => f.type.key === x.key));                                                     // { name, text, type, n, perComp, span, corr, color, errors, dup }
  let opts = { ...OPT_DEFAULTS };

  // a second file of the same name is kept as astrometry_rel (2).csv, on disk and in the parameter file; on the page it
  // reads astrometry_rel.csv (2)
  function readFile(name, text) {
    // What a spreadsheet writes is accepted: a byte-order mark, quotes around the values, a semicolon or a tab between
    // them (with a decimal comma after a semicolon, as in French Excel). Rows with an error are not counted.
    text = String(text).replace(/^\uFEFF/, '');
    const lines = text.split(/\r?\n/).map((l, k) => [k + 1, l.trim()]).filter(([, l]) => l && !l.startsWith('#'));
    const f = { name, text, errors: [], n: 0, perComp: {}, span: null, rows: [], sel: SEL0() };
    if (!lines.length) { f.errors.push('The file is empty.'); return f; }
    const sep = lines[0][1].includes('\t') ? '\t' : lines[0][1].includes(';') && !lines[0][1].includes(',') ? ';' : ',';
    const cells = (l) => l.split(sep).map((x) => x.trim().replace(/^"(.*)"$/, '$1').trim());
    const value = (x) => (sep === ';' ? x.replace(',', '.') : x);
    const head = cells(lines[0][1]).map((c) => c.toLowerCase());
    // index may be left out: then every line is of the central body (index 0) or of companion 1, as the type allows
    f.type = TYPES.find((t) => t.need.every((c) => c === 'index' || head.includes(c)));   // the most specific type first in the list
    if (!f.type) {
      const best = TYPES.map((t) => [t, t.need.filter((c) => c !== 'index' && !head.includes(c))]).sort((a, b) => a[1].length - b[1].length)[0];
      f.errors.push(`Type not recognized. The closest is ${best[0].name}${best[0].sub ? ' ' + best[0].sub : ''}, which also needs ${best[1].map((c) => '<code>' + c + '</code>').join(', ')}.`);
      return f;
    }
    const twice = head.filter((c, j) => c && head.indexOf(c) !== j);
    if (twice.length) { f.errors.push(`Column ${[...new Set(twice)].map((c) => '<code>' + c + '</code>').join(', ')} appears twice.`); return f; }
    f.corr = head.includes('corr'); f.color = head.includes('color');
    const col = Object.fromEntries(head.map((c, j) => [c, j]));
    f.hasIns = col.instrument !== undefined;                          // an instrument column: a choice by instrument
    const used = f.type.need.filter((c) => c !== 'index' || 'index' in col).concat(f.type.opt.filter((c) => head.includes(c)));
    let lo = Infinity, hi = -Infinity, extra = 0;
    const bad = (k, m) => { if (f.errors.length < 3) f.errors.push(`Line ${k}: ${m}`); else extra++; };
    for (const [k, l] of lines.slice(1)) {
      const raw = cells(l), v = {};
      const nan = used.filter((c) => { const x = raw[col[c]]; v[c] = x === undefined || x === '' ? NaN : +value(x); return !Number.isFinite(v[c]); });
      if (nan.length) {
        bad(k, nan.includes('mjd') && /[/-]/.test(raw[col.mjd] || '') ? 'the date is not in MJD (see the converter in the documentation).'
          : `${nan.map((c) => '<code>' + c + '</code>').join(', ')} not a number.`);
        continue;
      }
      if (used.some((c) => UNCERT[c] && v[c] <= 0)) { bad(k, 'an uncertainty is not above 0.'); continue; }
      if (f.corr && !(Math.abs(v.corr) < 1)) { bad(k, '<code>corr</code> must be between −1 and 1.'); continue; }
      if ('sep_mas' in v && v.sep_mas <= 0) { bad(k, 'the separation is not above 0.'); continue; }
      if ('index' in col) {
        const x = v.index, min = f.type.min ?? 1;
        if (!(Number.isInteger(x) && x >= min)) { bad(k, `<code>index</code> must be ${min === 0 ? '0, 1, 2, …' : '1, 2, …'}`); continue; }
        if (f.type.max !== undefined && x > f.type.max) { bad(k, `index ${x}. ${f.type.key === 'gaia' ? 'Gaia measurements of a resolved companion' : 'Absolute velocities of companions'} are not handled yet, only those of the central body (index 0).`); continue; }
      }
      if (!('index' in col)) v.index = f.type.min ?? 1;
      v.no = k;                                                       // its line in the file: what a copy keeps or leaves out
      v.ins = f.hasIns ? (raw[col.instrument] || '') : '';
      f.n++;
      f.rows.push(v);
      lo = Math.min(lo, v.mjd); hi = Math.max(hi, v.mjd);
      f.perComp[v.index] = (f.perComp[v.index] || 0) + 1;
    }
    if (extra) f.errors.push(`And ${extra} more line${extra > 1 ? 's' : ''} with errors.`);
    if (f.n) {
      f.span = [lo, hi];
      // dates written in another unit than MJD
      if (lo > 2.3e6) f.errors.unshift('The dates look like Julian days. Give MJD, the Julian day minus 2400000.5.');
      else if (lo > 1000 && hi < 3000) f.errors.unshift('The dates look like years. Give MJD (see the converter in the documentation).');
    }
    if (!f.n && !f.errors.length) f.errors.push('No measurement under the header.');
    return f;
  }
  const goodFiles = () => files.filter((f) => f.type && !f.dup);
  // what is kept of a file: its choice by companion, instrument and dates, and the measurements left out in the plot
  function SEL0() { return { offK: [], offIns: [], from: '', to: '', offPts: [] }; }
  const byChoice = (f, r) => f.sel.offK.includes(r.index) || f.sel.offIns.includes(r.ins)
    || (f.sel.from !== '' && r.mjd < +f.sel.from) || (f.sel.to !== '' && r.mjd > +f.sel.to);
  const isOut = (f, r) => byChoice(f, r) || f.sel.offPts.includes(r.no);
  const kept = (f) => f.rows.filter((r) => !isOut(f, r));
  const partial = (f) => kept(f).length < f.rows.length;
  // the instruments of the absolute velocities kept: each needs its offset, and the run fits one only (for now)
  const rvInstruments = () => [...new Set(goodFiles().filter((f) => f.type.key === 'absolute_rv').flatMap((f) => kept(f).map((r) => r.ins || f.name)))];
  const hasFlag = (flag) => goodFiles().some((f) => f.type.flag === flag);
  // what the data make of the distance (docs, The distance): measured by Gaia ('gaia'), by relative astrometry with
  // relative velocities ('relrvp'), or by relative astrometry with a prior on a mass that fixes its scale ('relmass',
  // the dynamical parallax, G022), fitted then from the parallax of First guess, a prior on it optional; needed
  // without being measured by relative astrometry otherwise ('rel'), its prior required; in no model ('none')
  const distCase = () => (hasFlag('t_gaia') ? 'gaia' : hasFlag('t_relastro') ? (hasFlag('t_relrv') ? 'relrvp' : scalePrior() ? 'relmass' : 'rel') : 'none');
  const measured = (c) => c === 'gaia' || c === 'relrvp' || c === 'relmass';
  // a prior on the masses that fixes the scale of relative astrometry, as oracle run reads it (translate.py,
  // scale_prior): any with the radial velocities of the central body, else one that does not split m0 from m1
  function scalePrior() {
    const rv = hasFlag('t_starrv');
    return readPriors().some((p) => { const c = String(p.coefs).trim().split(/[\s,]+/).map(Number);
      return c.length >= 2 && c.every(Number.isFinite) && c.some((x) => x) && (rv || c[0] === c[1]); });
  }
  // what the data cannot give by themselves: a prior that the run needs, asked by a check above the parameter file
  // with the ones that would do (the quick fit points there): on the distance or a mass that fixes the scale with
  // relative astrometry alone; on a mass with the data of the central body alone (docs, What fixes the masses)
  const NEED = {
    dist: ['Relative astrometry without relative radial velocities nor Gaia does not measure the distance.', 'the distance'],
    mass: ['The data of the central body alone do not fix the masses.', 'a prior on a mass'],
    flux: ['Gaia measures the photocenter, which depends on the light of the companion.', 'the flux fraction of companion 1'],
  };
  const needText = (k) => {
    if (k === 'dist') return `A needed prior is missing. ${NEED.dist[0]} Add one in Priors, on the distance or on ${hasFlag('t_starrv') ? 'any mass' : 'the total mass'}.`;
    if (k === 'flux') return `A needed prior is missing. ${NEED.flux[0]} Add one in Priors, on the flux fraction of companion 1 (0 if it is dark).`;
    return `A needed prior is missing. ${NEED.mass[0]} Add one in Priors, ${hasFlag('t_gaia')
      ? 'on any mass, the central mass, a companion or the total mass.'
      : 'on the central mass. One on a companion or on the total mass would also do, but leaves the central mass free with the inclination, which radial velocities do not see.'}`;
  };
  const qfNeed = (k) => `${needText(k)} The quick fit waits for it.`;   // the same words as the check: it blocks, for a while
  const SPLIT_LOOSE = 0.5;                                            // a mass known to worse than ±50 %: loosely weighed
  const starOnly = () => goodFiles().length > 0 && !hasFlag('t_relastro') && !hasFlag('t_relrv');
  const distOn = () => $('dprior').checked;                            // the prior row in use: added (at any time), asked by a check when needed
  // the value of the prior on the distance, in pc (null if none)
  const distPc = () => { const d = num($('dist').value); return d && d > 0 ? ($('distunit').value === 'mas' ? 1000 / d : d) : null; };
  // the prior as a law on the parallax, in mas: { mean, sigma } (a fixed one, sigma 1e-6 of the mean)
  const plxLaw = () => {
    const d = num($('dist').value), sd = num($('dsig').value), mas = $('distunit').value === 'mas';
    if (!(d > 0)) return null;
    const mean = mas ? d : 1000 / d;
    if ($('dlaw').value === 'fixed') return { mean, sigma: 1e-6 * mean };
    return sd > 0 ? { mean, sigma: mas ? sd : 1000 * sd / (d * d) } : null;
  };
  const fmt1 = (x) => String(Math.round(x * 10) / 10);
  function middle() {                                                 // the middle of all the dates
    const ts = goodFiles().flatMap((f) => kept(f).map((r) => r.mjd));
    return ts.length ? (Math.min(...ts) + Math.max(...ts)) / 2 : null;
  }
  const optField = (k, label, show) => `<div class="field"${show ? ` data-show="${show}"` : ''}><label>${label}</label><input type="text"${k === 'rvv0' ? '' : ' inputmode="decimal"'} data-opt="${k}" aria-label="${label.replace(/<.*>/, '').trim()}" value="${Oracle.esc(opts[k] ?? '')}"></div>`;
  const optCheck = (k, label) => `<div class="checks"><label><input type="checkbox" data-opt="${k}"${opts[k] ? ' checked' : ''}> ${label}</label></div>`;
  function typeOptions(t) {                                           // the settings that belong to one type of data
    if (t.key === 'absolute_rv') return optCheck('rvjit', 'Fit a jitter') + optField('rvv0', 'First guess of the offset <span class="unit">km/s</span>') + optField('rvjit0', 'First guess of the jitter <span class="unit">km/s</span>', 'rvjit');
    if (t.key === 'gaia') return optCheck('gaiajit', 'Fit a jitter') + optField('gaiajit0', 'First guess of the jitter <span class="unit">mas</span>', 'gaiajit');
    // a jitter on the relative velocities waits for the Fortran (F6): shown, not yet usable
    if (t.key === 'relative_rv') return '<div class="checks"><label class="off"><input type="checkbox" disabled> Fit a jitter<span class="soon">not available yet</span></label></div>';
    return '';
  }
  const order = () => [...new Set(files.filter((f) => f.type).map((f) => f.type.key))];   // the boxes in the order the data were added
  function facts(f) {
    // "6 measurements, 4 for companion 1 and 2 for companion 2", or "4 measurements of companion 1" (no ratio-like "1: 4")
    const pc = Object.entries(f.perComp).sort((x, y) => x[0] - y[0]);
    const and = (xs) => (xs.length > 1 ? xs.slice(0, -1).join(', ') + ' and ' + xs.at(-1) : xs[0]);
    const plural = (n) => `${n} measurement${n > 1 ? 's' : ''}`;
    const body = (p) => (+p === 0 ? 'the central body' : `companion ${p}`);
    const count = pc.length === 1 ? `${plural(f.n)} of ${body(pc[0][0])}`
      : pc.length > 1 ? `${plural(f.n)}, ${and(pc.map(([p, n]) => `${n} for ${body(p)}`))}` : plural(f.n);
    const extra = [f.corr && 'with correlations', f.color && 'with the color term'].filter(Boolean);
    return `${count}, from MJD\u00a0${fmt1(f.span[0])} to ${fmt1(f.span[1])}${extra.length ? ', ' + extra.join(', ') : ''}`;
  }
  const CHEV = '<svg class="chev" viewBox="0 0 16 16" aria-hidden="true"><path d="M6 3.5 L10.5 8 L6 12.5"/></svg>';
  const andList = (xs) => (xs.length > 1 ? xs.slice(0, -1).join(', ') + ' and ' + xs.at(-1) : String(xs[0]));
  const datesOf = (rs) => `from MJD\u00a0${fmt1(Math.min(...rs.map((r) => r.mjd)))} to ${fmt1(Math.max(...rs.map((r) => r.mjd)))}`;
  function fileBox(f) {
    const errs = f.errors.concat(f.dup ? [f.dup] : []), i = files.indexOf(f);
    return `<div class="file${errs.length ? ' bad' : ''}">
      <div class="file-name"><span class="nm">${DOC}${esc(f.name)}${f.type && f.type.sub ? `<span class="fmt">${f.type.sub}</span>` : ''}</span><button type="button" data-del="${i}" title="Remove this file" aria-label="Remove this file">✕</button></div>
      <div class="file-body">${f.n ? `<span>${facts(f)}</span>` : ''}${f.from ? `<p class="made">${esc(f.from)} <button type="button" class="linkish" data-dl="${i}">Download it</button></p>` : ''}${errs.map((e) => `<p class="msg err">${ICON('invalide')}<span>${e}</span></p>`).join('')}</div>
      ${f.type && f.n && !errs.length ? keepBox(f, i) : ''}
    </div>`;
  }
  // what is kept of a file: one line, which opens on the choice by companion, instrument and dates, and the dates of the
  // measurements left out in the plot (taken back there), by companion when there are several
  function outDates(off, byComp) {
    const dates = (rs) => rs.map((r) => fmt1(r.mjd)).join(', ');
    if (!byComp) return dates(off);
    return [...new Set(off.map((r) => r.index))].sort((a, b) => a - b)
      .map((c) => `<span class="muted">${c ? `Companion ${c}` : 'Central body'}</span> ${dates(off.filter((r) => r.index === c))}`).join('<br>');
  }
  // a date of the choice: its default (the first or last measurement) written in gray as the other fields of the form,
  // the value typed in ink; typed back to the default, or emptied, it is the default again
  const dateIn = (k, v, def) => `<input type="text" inputmode="decimal" data-d="${k}" data-def="${def}" value="${esc(v || def)}"${v ? '' : ' class="auto"'} aria-label="${k === 'from' ? 'From' : 'To'} MJD">`;
  function keepBox(f, i) {
    const k = kept(f), sel = f.sel, comps = Object.entries(f.perComp).map(([c, n]) => [+c, n]).sort((a, b) => a[0] - b[0]);
    const ins = [...new Set(f.rows.map((r) => r.ins))].map((x) => [x, f.rows.filter((r) => r.ins === x).length]);
    const pill = (on, attr, label, n) => `<button type="button" class="pill${on ? ' on' : ''}" ${attr}>${esc(label)}<span class="n">${n}</span></button>`;
    // all kept: the line of the file above already gives their number and dates
    const sum = k.length === f.rows.length ? 'Keeps all' : `Keeps <b>${k.length}</b> of ${f.rows.length} measurements${k.length ? `, ${datesOf(k)}` : ''}`;
    const off = f.rows.filter((r) => sel.offPts.includes(r.no)).sort((a, b) => a.mjd - b.mjd);
    return `<details class="keep" data-i="${i}"${f.open ? ' open' : ''}>
      <summary><span>${sum}</span>${CHEV}</summary>
      <div class="keep-body">
        ${comps.length > 1 ? `<div class="keep-row"><span>Companions</span><div class="pills">${comps.map(([c, n]) => pill(!sel.offK.includes(c), `data-k="${c}"`, c ? `Companion ${c}` : 'Central body', n)).join('')}</div></div>` : ''}
        ${f.hasIns && ins.length > 1 ? `<div class="keep-row"><span>Instruments</span><div class="pills">${ins.map(([x, n]) => pill(!sel.offIns.includes(x), `data-ins="${esc(x)}"`, x || 'none given', n)).join('')}</div></div>` : ''}
        <div class="keep-row"><span>Dates<span class="unit">MJD</span></span><div class="range dates">${dateIn('from', sel.from, fmt1(f.span[0]))}<span>–</span>${dateIn('to', sel.to, fmt1(f.span[1]))}</div></div>
        ${off.length ? `<div class="keep-row"><span>Left out<span class="unit">MJD</span></span><div class="outlist">${outDates(off, comps.length > 1)}</div></div>` : ''}
        ${k.length < f.rows.length ? '<div class="keep-foot"><button type="button" class="linkish" data-all>Keep all</button></div>' : ''}
      </div>
    </details>`;
  }
  function renderFiles() {
    // several files of one type go together, in one format for the relative astrometry (one format per [data] table)
    const first = {};
    files.forEach((f) => {
      f.dup = '';
      if (!f.type) return;
      const g = first[f.type.key];
      if (!g) first[f.type.key] = f;                                 // (Sep, PA) and (Dec, RA) together: each file in its own
    });
    const box = (ok, name, sub, inner, plot) => `<div class="dtype${ok ? '' : ' bad'}">
      <div class="dtype-head">${ICON(ok ? 'valide' : 'invalide')}<span>${name}</span>${sub ? `<span class="sub">${sub}</span>` : ''}${plot !== undefined ? `<button type="button" class="plot-btn" data-plot="${plot}" title="Plot these data">${OracleDataPlot.PLOT_ICON}Plot</button>` : ''}</div>${inner}</div>`;
    let html = order().map((key) => {
      const fs = files.filter((f) => f.type && f.type.key === key);
      if (!fs.length) return '';
      const good = fs.every((f) => !f.errors.length && !f.dup), t = fs[0].type;
      const ins = key === 'absolute_rv' ? rvInstruments() : [];
      const typeErr = ins.length > 1 ? `<p class="msg err">${ICON('invalide')}<span>Radial velocities from ${ins.length} instruments (${esc(andList(ins))}) need an offset each, and the run fits only one for now. Keep the measurements of one instrument only.</span></p>` : '';
      const nk = fs.reduce((n, f) => n + (f.errors.length || f.dup ? 0 : kept(f).length), 0);
      const sub = fs.length > 1 && good ? `${nk} measurements kept in ${fs.length} files` : '';   // the format of each file is on its own line
      const ok = good && !typeErr, set = good ? typeOptions(t) : '';
      return box(ok, t.name, sub, fs.map(fileBox).join('') + typeErr + (set ? `<div class="settings">${set}</div>` : ''), good ? key : undefined);
    }).join('');
    html += missingTypes().map((x) => `<p class="msg warn">${ICON('attention')}<span>${typeName(x.key)} expected (<code>${esc(x.name)}</code> in the parameter file you opened). Drop a file of this type here, whatever its name.</span></p>`).join('');
    const unknown = files.filter((f) => !f.type);
    if (unknown.length) html += box(false, 'Not recognized', '', unknown.map(fileBox).join(''));
    $('files').innerHTML = html;
    $('files').querySelectorAll('button[data-del]').forEach((b) => b.addEventListener('click', () => {
      // a file taken away on purpose: the opened parameter file no longer waits for its type, once none of it is left
      const [gone] = files.splice(+b.dataset.del, 1);
      if (gone && gone.type && !files.some((f) => f.type && f.type.key === gone.type.key)) expected = expected.filter((x) => x.key !== gone.type.key);
      filesChanged();
    }));
    // a file made here (Gaia DR4): to put next to the parameter file when the fit is run from a terminal
    $('files').querySelectorAll('button[data-dl]').forEach((b) => b.addEventListener('click', () => {
      const f = files[+b.dataset.dl], a = document.createElement('a');
      a.href = URL.createObjectURL(new Blob([f.text], { type: 'text/csv' })); a.download = f.name;
      document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 1000);
    }));
    $('files').querySelectorAll('button[data-plot]').forEach((b) => b.addEventListener('click', () => { plotted = b.dataset.plot; showPlot(true); }));
    // what is kept of each file
    $('files').querySelectorAll('details.keep').forEach((d) => {
      const f = files[+d.dataset.i], sel = f.sel, flip = (list, x) => (list.includes(x) ? list.filter((y) => y !== x) : list.concat(x));
      d.addEventListener('toggle', () => { f.open = d.open; });
      d.querySelectorAll('[data-k]').forEach((b) => b.addEventListener('click', () => { sel.offK = flip(sel.offK, +b.dataset.k); keepChanged(); }));
      d.querySelectorAll('[data-ins]').forEach((b) => b.addEventListener('click', () => { sel.offIns = flip(sel.offIns, b.dataset.ins); keepChanged(); }));
      d.querySelectorAll('[data-d]').forEach((x) => {
        x.addEventListener('input', () => x.classList.toggle('auto', x.value.trim() === x.dataset.def));
        x.addEventListener('change', () => { const v = x.value.trim(); sel[x.dataset.d] = v !== '' && v !== x.dataset.def && Number.isFinite(+v) ? v : ''; keepChanged(); });
      });
      const all = d.querySelector('[data-all]'); if (all) all.addEventListener('click', () => { f.sel = SEL0(); keepChanged(); });
    });
  }
  function keepChanged() { filesChanged(); if ($('plot-dialog').open && plotted) showPlot(); }
  // the plot of one type: the measurements of all its files, those left out as gray rings; a click on one leaves it out
  // of the fit or takes it back (not those left out by the choice under their file: that choice takes them back)
  // the plot keeps the quick fit it was opened with: on the sky and in the residuals, the measurements are placed by the
  // fit, so a new fit (a measurement just left out) would move them all under a zoom. The new one is shown on demand.
  let plotQF = null, plotStale = false;
  function showPlot(fresh) {
    const fs = goodFiles().filter((f) => f.type.key === plotted);
    if (!fs.length) { $('plot-dialog').close(); return; }
    if (fresh || !plotQF) { plotQF = QF || lastQF; plotStale = false; }
    const rows = fs.flatMap((f) => f.rows.map((r) => ({ ...r, id: byChoice(f, r) ? '' : `${f.name}\t${r.no}`, fixed: byChoice(f, r), out: isOut(f, r),
      src: fs.length > 1 || f.hasIns ? `${f.name}${r.ins ? ' · ' + r.ins : ''}` : f.name })));
    // while the quick fit runs again (a measurement just left out), the plot keeps the curves of the last one
    // (Sep, PA) and (Dec, RA) together: all shown in (Dec, RA), as the fit sees them
    const mixed = fs.some((f) => f.type.fmt !== fs[0].type.fmt);
    if (mixed) rows.forEach((r) => { if (!('sep_mas' in r)) return; const q = Oracle.polar.to(r.sep_mas, r.pa_deg * Math.PI / 180, r.dsep_mas, r.dpa_deg * Math.PI / 180, r.corr || 0); Object.assign(r, { dec_mas: q.n, ra_mas: q.e, ddec_mas: q.sn, dra_mas: q.se, corr: q.rho }); });
    OracleDataPlot.open({ name: fs.map((f) => f.name).join(', '), type: mixed ? TYPES[0] : fs[0].type, rows }, plotQF, (id) => {
      const [name, no] = id.split('\t'), f = files.find((x) => x.name === name);
      if (!f) return;
      f.sel.offPts = f.sel.offPts.includes(+no) ? f.sel.offPts.filter((n) => n !== +no) : f.sel.offPts.concat(+no);
      f.open = true;
      keepChanged();
    });
    if (plotStale) {
      $('plot-body').insertAdjacentHTML('afterbegin', `<p class="msg fitted plot-new">${ICON('info')}<span>The quick fit changed with the measurements kept. <button type="button" class="linkish" id="plot-new">Show the new fit</button></span></p>`);
      $('plot-new').addEventListener('click', () => showPlot(true));
    }
  }
  const esc = Oracle.esc;
  function saveFiles() {
    try { sessionStorage.setItem(FILES_KEY, JSON.stringify(files.map((f) => ({ name: f.name, text: f.text, from: f.from, sel: f.sel })))); }
    catch (e) { /* private mode, or files too big to keep: they are read again next time */ }
  }
  function filesChanged() { renderFiles(); renderOrbits(); saveFiles(); update(); clearTimeout(fitTimer); runFit(); }   // a file added or removed: no burst to wait for, its message at once
  // the folder of the system, known when the files come with their path (oracle serve): Run writes the fit there
  const DIR_KEY = 'oracle-prepare-dir';
  let sysDir = '';
  try { sysDir = sessionStorage.getItem(DIR_KEY) || ''; } catch (e) { /* private mode */ }
  const setDir = (d) => { sysDir = d || ''; try { sessionStorage.setItem(DIR_KEY, sysDir); } catch (e) { /* private mode */ } };
  const dirOf = (p) => p.slice(0, p.lastIndexOf('/'));
  // the folder of the system, from a file of it: above data/ for a data file; above the folder of a run for its parameter
  // file (fit/parameters.toml, fit/fit.toml before 2026-12-07) and the copies next to it; else the folder of the file
  const inRun = (t) => t && t.path && (t.name === 'parameters.toml' || dirOf(t.path).split('/').pop() === t.name.replace(/\.toml$/i, ''));
  function sysOf(f, t) {
    if (f.sysDir) return f.sysDir;
    const d = dirOf(f.path);
    if (d.split('/').pop() === 'data') return dirOf(d);
    if (t && t.path && d === dirOf(t.path)) return t.sysDir || (inRun(t) ? dirOf(d) : d);
    return inRun(f) ? dirOf(d) : d;
  }
  // a copy made for a run holds its whole file, the measurements left out written as comments: it is read back
  // as the file it came from, with the same choice of what is kept, so that a measurement left out can be taken back.
  // The copies of earlier versions held only what was kept, the whole file read again from data/ with oracle serve.
  const OURS = /^# (first named |oracle-keep |\d+ of \d+ measurements kept|from data\/)/;
  async function fromCopy(name, text, path) {
    const m = String(text).match(/^# oracle-keep (\{.*\})\s*$/m);
    if (!m) return readFile(name, /^# first named /.test(text) ? String(text).replace(/^# first named (.*)\r?\n/, '') : text);
    let j;
    try { j = JSON.parse(m[1]); } catch (e) { return readFile(name, text); }
    const orig = j.name ? { orig: j.name } : {};
    if (j.from) {                                                     // a copy of an earlier version
      if (Oracle.served && path) {
        try {
          const g = await Oracle.readPath(dirOf(path) + '/' + j.from), f = readFile(g.name, await g.text());
          if (f.type && !f.errors.length) return Object.assign(f, orig, { sel: { ...SEL0(), ...j.sel } });
        } catch (e) { /* the original is gone: the copy is used as it is */ }
      }
      return readFile(name, text);
    }
    return readWhole(name, text, Object.assign(orig, { sel: { ...SEL0(), ...j.sel } }));
  }
  // the file back from its copy: the choice by companion, instrument and dates from oracle-keep, and the measurements
  // left out one by one from the lines of comment under the header that read as a measurement (a note stays a comment),
  // so that a # taken away by hand in the copy takes the measurement back, and one added leaves it out
  function readWhole(name, text, more) {
    const lines = String(text).replace(/^\uFEFF/, '').split(/\r?\n/).filter((l) => !OURS.test(l)), marked = [];
    const h = lines.findIndex((l) => l.trim() && !l.trim().startsWith('#'));
    const isRow = (l) => { const g = readFile(name, lines[h] + '\n' + l); return g.type && !g.errors.length && g.n === 1; };
    const whole = lines.map((l, k) => {
      const c = l.trim().replace(/^#\s*/, '');
      return k > h && h >= 0 && l.trim().startsWith('#') && c && isRow(c) ? (marked.push(k + 1), c) : l;
    }).join('\n');
    const f = readFile(name, whole);
    if (!f.type || f.errors.length) return readFile(name, text);
    Object.assign(f, more);
    f.sel.offPts = marked.filter((no) => f.rows.some((r) => r.no === no && !byChoice(f, r)));
    return f;
  }
  // a file that cannot be read (a folder dropped, a file gone) is said, the others are taken
  async function addFiles(list) {
    const bad = [], ok = [];
    for (const f of [...list]) { try { await f.slice(0, 1).arrayBuffer(); ok.push(f); } catch (e) { bad.push(f.name); } }
    try { if (ok.length) await takeFiles(ok); } catch (e) { bad.push(e.message); }
    if (bad.length) $('open-note').innerHTML = `<p class="msg err">${ICON('invalide')}<span>${esc(andList(bad))} cannot be read. Choose files, not a folder.</span></p>`;
  }
  async function takeFiles(list) {
    list = [...list];                                                 // a copy: the picker empties its list right after the call
    const tomls = list.filter((f) => /\.toml$/i.test(f.name));
    if (tomls.length) { list = list.filter((f) => !tomls.includes(f)); await openToml(tomls[tomls.length - 1], list.map((f) => f.name)); }
    // a file of the same name and the same contents replaces it; with other contents, from another folder say, both are
    // kept and the new one is numbered, astrometry_rel_2.csv
    const put = (f) => {
      // a name that oracle serve would refuse is made one it takes, accents dropped and other signs as _, the original
      // kept in the first line of the copies: données été.csv becomes donnees ete.csv
      let safe = f.name.normalize('NFD').replace(/[\u0300-\u036f]/g, '').replace(/[^A-Za-z0-9 ._+()-]/g, '_');
      if (!/^[A-Za-z0-9]/.test(safe)) safe = 'data ' + safe;
      if (safe !== f.name) { f.orig = f.name; f.name = safe; }
      const same = (name) => files.findIndex((g) => g.name === name);
      let k = same(f.name);
      if (k >= 0 && files[k].text !== f.text) {
        const [, stem, ext] = f.name.match(/^(.*?)((?:\.[A-Za-z0-9]+)?)$/);
        let n = 2, name;
        do { name = `${stem}_${n++}${ext}`; k = same(name); } while (k >= 0 && files[k].text !== f.text);
        f.name = name;
      }
      if (k >= 0) files[k] = f; else files.push(f);
    };
    for (const file of list) {
      const text = /\.gz$/i.test(file.name) ? await Oracle.readText(file) : await file.text();
      if (window.OracleGaiaDR4 && OracleGaiaDR4.detect(text)) {        // Gaia DR4 epoch astrometry: made into astrometry_gaia.csv
        file.dr4 = true;
        const made = await gaiaDialog(file.name, text);
        if (made) put(Object.assign(readFile('astrometry_gaia.csv', made.csv), { from: made.from }));
        continue;
      }
      put(await fromCopy(file.name, text, file.path));
    }
    // the data files tell the folder of the system (not a file of Gaia DR4, often in Downloads), else the parameter file
    const withPath = tomls.concat(list).filter((f) => f.path && !f.dr4);
    if (withPath.length) setDir(sysOf(withPath.find((f) => !tomls.includes(f)) || withPath[0], tomls[tomls.length - 1]));
    // with oracle serve, the data files a parameter file names are taken from its folder by themselves
    const toml = tomls.length && tomls[tomls.length - 1];
    if (Oracle.served && toml && toml.path) {
      // the copies next to the parameter file; for a run made before the copies, the data of its system
      const sys = sysOf(toml, toml), where = [...new Set([dirOf(toml.path), sys + '/data', sys])];
      for (const x of missingTypes()) {
        for (const d of where) {
          try { const g = await Oracle.readPath(d + '/' + x.name); files.push(await fromCopy(g.name, await g.text(), g.path)); break; } catch (e) { /* not there */ }
        }
      }
      if (!missingTypes().length) $('open-note').querySelectorAll('span').forEach((x) => { x.textContent = x.textContent.replace(/ Drop its data files? below\./, ' Its data files were taken from its folder.'); });
      // a run name that is free in that folder (no parameter file, no run folder of that name)
      try {
        const b = await Oracle.api(`api/browse?files=1&path=${encodeURIComponent(sys)}`);
        const taken = new Set(b.dirs.map((x) => x.name).concat(b.files.map((x) => x.name.replace(/\.toml$/i, ''))));
        let name = $('output').value.trim(), was = name;
        while (name && taken.has(name)) name = nextName(name);
        if (name !== was) {
          $('output').value = name;
          $('open-note').querySelectorAll('span').forEach((x) => { x.textContent = x.textContent.replace(`became ${was},`, `became ${name},`); });
          update();
        }
      } catch (e) { /* the name stays */ }
    }
    filesChanged();
  }
  // ---------- Gaia DR4 epoch astrometry ----------
  // The file of a star (or of several: a list then) is read here and made into astrometry_gaia.csv (gaia-dr4.js), after
  // a window asks which measurements to keep. Resolves to { csv, from } or null.
  const gd = $('gaia-dialog');
  let gaiaCur = null;
  const gval = (n) => gd.querySelector(`input[name="${n}"]:checked`).value;
  function gaiaOpts() {
    const n = (id) => { const v = $(id).value.trim(); return v === '' ? null : Number(v); };
    // the parallax left empty: the one of the measurements themselves (gray in the field), enough for the perspective
    const typed = !$('g-plx').classList.contains('auto');
    const vr = n('g-vr'), plx = typed ? n('g-plx') : vr !== null ? gaiaPlx : null, zp = n('g-zp');
    if ((vr === null) !== (plx === null)) throw new Error('The perspective acceleration needs both the radial velocity and the parallax.');
    if ([vr, plx, zp].some((x) => x !== null && !Number.isFinite(x))) throw new Error('The corrections take numbers.');
    if (plx !== null && plx <= 0) throw new Error('The reference parallax is above 0.');
    return { source: $('g-src').value, selection: gval('g-sel'), per: gval('g-per'), vr, plx, zp };
  }
  // the parallax of the star from its measurements, without orbit or correction: shown in gray in the field of the
  // perspective acceleration, and taken when the field is left empty (a rounded value is enough there)
  let gaiaPlx = null;
  function gaiaPlxGuess() {
    try {
      const r = OracleGaiaDR4.convert(gaiaCur.parsed, { source: $('g-src').value, selection: gval('g-sel'), per: gval('g-per'), vr: null, plx: null, zp: null });
      const rows = r.csv.trim().split('\n').slice(1).map((l) => l.split(',').map(Number)).map((x) => ({ t: x[1], w: x[2], s: x[3], psi: x[4], fplx: x[5] }))
        .filter((x) => [x.t, x.w, x.s, x.psi, x.fplx].every(Number.isFinite) && x.s > 0);
      const t0 = rows.reduce((a, x) => a + x.t, 0) / rows.length, p = OracleQuickFit.gaiaLinear(rows, t0)[4];
      return p > 0 ? +p.toPrecision(3) : null;
    } catch (e) { return null; }
  }
  function gaiaSum() {
    gaiaPlx = gaiaPlxGuess();
    const el = $('g-plx');                                           // the value of the data in gray, until typed over
    if ((el.value.trim() === '' || el.classList.contains('auto')) && document.activeElement !== el) {   // not while it is typed
      el.value = gaiaPlx ? String(gaiaPlx) : ''; el.classList.toggle('auto', !!gaiaPlx);
    }
    try {
      const o = gaiaOpts(), r = OracleGaiaDR4.convert(gaiaCur.parsed, o);
      gaiaCur.result = r; gaiaCur.o = o;
      $('g-sum').className = 'g-sum';
      $('g-sum').innerHTML = `<b>${r.lines}</b> lines, from <b>${r.transitsKept}</b> transits of ${r.transits} (${r.ccds} CCDs kept).`;
      $('g-make').disabled = false;
    } catch (e) {
      gaiaCur.result = null;
      $('g-sum').className = 'g-sum bad'; $('g-sum').textContent = e.message;
      $('g-make').disabled = true;
    }
  }
  gd.addEventListener('input', (e) => {
    if (e.target.id === 'g-plx') e.target.classList.toggle('auto', e.target.value.trim() === '' || (gaiaPlx !== null && same(e.target.value, gaiaPlx)));
    if (gaiaCur) gaiaSum();
  });
  gd.addEventListener('change', () => gaiaCur && gaiaSum());
  gd.addEventListener('close', () => {
    const c = gaiaCur;
    gaiaCur = null;
    if (!c) return;
    if (gd.returnValue !== 'make' || !c.result) return c.resolve(null);
    const o = c.o, fix = [o.vr !== null ? `perspective for ${o.vr} km/s and ${o.plx} mas` : '', o.zp !== null ? `parallax bias of ${o.zp} mas removed` : ''].filter(Boolean);
    c.resolve({ csv: c.result.csv, from: `Made from ${c.name}, source ${o.source}, ${o.selection === 'esa' ? 'as Gaia’s own solution' : 'cleaned as in Binarys'}, one line per ${o.per}${fix.length ? ', ' + fix.join(', ') : ''}.` });
  });
  function gaiaDialog(name, text) {
    let parsed;
    try { parsed = OracleGaiaDR4.parse(text); }
    catch (e) { $('open-note').innerHTML = `<p class="msg err">${ICON('invalide')}<span>${esc(name)} cannot be read (${esc(e.message)}).</span></p>`; return Promise.resolve(null); }
    const one = parsed.sources.length === 1;
    $('g-file').textContent = `${name} · ${parsed.sources.length} source${one ? '' : 's'}`;
    $('g-src').innerHTML = parsed.sources.map((x) => `<option value="${esc(x.id)}">${esc(x.id)} · ${x.transits} transits</option>`).join('');
    $('g-src').hidden = one; $('g-one').hidden = !one;
    if (one) $('g-one').innerHTML = `${esc(parsed.sources[0].id)}<span> · ${parsed.sources[0].transits} transits</span>`;
    return new Promise((resolve) => {
      gaiaCur = { name, parsed, resolve };
      gaiaSum();
      gd.returnValue = '';
      gd.showModal();
    });
  }
  gd.addEventListener('click', (e) => { if (e.target === gd) gd.close(); });

  // the chooser of Oracle with oracle serve (the paths kept), else the one of the system
  async function chooseFiles(o, fallback) {
    if (!Oracle.served) return fallback();
    const r = await Oracle.choose({ key: 'prepare', fallback, ...o });
    if (!r) return;
    try {
      const got = await Promise.all(r.paths.map(Oracle.readPath));
      if (r.run) got.forEach((f) => { f.sysDir = dirOf(r.dir); });    // the parameter file of a run: its system is above
      await addFiles(got);
    }
    catch (e) { $('open-note').innerHTML = `<p class="msg err">${ICON('invalide')}<span>${esc(e.message)}</span></p>`; }
  }
  // a folder may be taken for its parameter file: a system with one, or a run (its copy)
  const tomlIn = (b) => {
    const t = b.files.filter((f) => /\.toml$/i.test(f.name));
    return t.length === 1 ? { name: t[0].name } : t.length > 1 ? { why: `${t.length} parameter files here. Click the one to open.` } : null;
  };
  const pickData = () => chooseFiles({ title: 'Load files', note: 'Data files (.csv), and a parameter file (.toml) if you have one. Several at once.',
    ext: ['.csv', '.txt', '.dat', '.toml', '.gz'], many: true, go: 'Load', inFolder: tomlIn }, () => $('pick').click());
  const pickToml = () => chooseFiles({ title: 'Open a parameter file', note: 'A parameter file (.toml), or the folder of a system or of a run that holds one. Its data files are taken from its folder.',
    ext: ['.toml'], go: 'Open', inFolder: tomlIn }, () => $('pick-toml').click());

  // ---------- Orbits table ----------
  // universal variables: the Fortran takes the periastron q in the place of a (in the table and the ranges)
  // every parametrisation is in universal variables; elliptic elements come only from a parameter file that asks for them
  const univ = () => $('model').value !== 'elliptic';
  const emaxDef = () => '0.99';                                       // bound by default; e may exceed 1 only with universal variables
  // the number of orbits: one per companion of the data (the highest index of the relative data kept, 1 with data on
  // the star alone), more when added by hand for companions seen only through the motion of another body (#norb)
  const dataOrbits = () => {
    const ks = goodFiles().flatMap((f) => kept(f).map((r) => r.index)).filter((p) => p > 0);
    return ks.length ? Math.max(...ks) : goodFiles().some((f) => kept(f).length) ? 1 : 0;
  };
  // the companions that nothing measures: none of their own data (relative astrometry, relative velocities) and no
  // data of the central body that could show them; the quick fit cannot find their orbit
  const unseen = () => {
    const d = gather(), n = nOrb();
    if (d.rvStar.length || d.gaia.length) return [];
    return Array.from({ length: n }, (_, j) => j + 1).filter((k) => !d.astro.some((x) => x.k === k) && !d.rvRel.some((x) => x.k === k));
  };
  const unseenText = (ks) => `${ks.length > 1 ? `Companions ${andList(ks)} have` : `Companion ${ks[0]} has`} no measurements (no file gives the index ${andList(ks)}), so the quick fit cannot find ${ks.length > 1 ? 'their orbits' : 'its orbit'}. Give ${ks.length > 1 ? 'them' : 'it'} in First guess, or number the companions of the data from 1.`;
  const nOrb = () => Math.min(5, Math.max(/^[1-5]$/.test($('norb').value.trim()) ? +$('norb').value.trim() : 0, dataOrbits(), 1));   // always one orbit at least
  let orbitCache = [], drawnN = 0, priorsN = '';   // the values of the rows hidden for now (to come back), the number of orbits drawn in the table and in the menus of the priors
  function renderOrbits(values) {
    const n = nOrb();
    // the values of the table, and those of hidden rows
    const cur = readOrbits().map((o, j) => ({ ...(orbitCache[j] || {}), ...o }));
    const old = values || cur.concat(orbitCache.slice(cur.length));
    orbitCache = old;
    const nd = Math.max(1, dataOrbits());                               // the orbits that cannot be removed
    drawnN = n;
    $('orbit-add').hidden = !n || n >= 5;
    const cols = ORBIT_COLS;
    const LABELS = { a: univ() ? 'q' : 'a' };
    const unit = { a: 'au', i: '°', Omega: '°', omega: '°', tp: 'MJD' };   // under each symbol (HTML); the masses have theirs beside
    // the title m over the box of the mass only, its unit beside it in a menu of its own
    let html = '<tr><th></th>' + cols.map(([k, l]) => (k === 'mass' ? '<th class="m-col"><div class="mcell"><span>m<span class="u">&nbsp;</span></span><span></span></div></th>'
      : `<th>${k === 'a' && univ() ? 'q' : l}<span class="u">${unit[k] || '&nbsp;'}</span></th>`)).join('') + (n > nd ? '<th class="o-del"></th>' : '') + '</tr>';
    for (let j = 0; j < n; j++) {
      html += `<tr><td><span class="onum">${j + 1}</span></td>` + cols.map(([k]) => {
        const v = old[j] && old[j][k] !== undefined ? old[j][k] : '';
        if (k === 'mass') {
          const u = (old[j] && old[j].unit) || 'Mjup';
          return `<td><div class="mcell"><input type="text" inputmode="decimal" data-orbit="${j}" data-key="mass" aria-label="Mass of orbit ${j + 1}" value="${esc(v)}"><select data-orbit="${j}" data-key="unit" aria-label="Unit of the mass of orbit ${j + 1}"><option${u === 'Mjup' ? ' selected' : ''}>Mjup</option><option${u === 'Msun' ? ' selected' : ''}>Msun</option></select></div></td>`;
        }
        return `<td><input type="text" inputmode="decimal" data-orbit="${j}" data-key="${k}" aria-label="${LABELS[k] || k} of orbit ${j + 1}" value="${esc(v)}"></td>`;
      }).join('') + (n > nd ? `<td class="o-del">${j === n - 1 ? `<button class="btn" type="button" data-del-orbit title="Remove this orbit" aria-label="Remove orbit ${j + 1}"><svg viewBox="0 0 16 16" aria-hidden="true"><path d="M4.5 4.5 L11.5 11.5 M11.5 4.5 L4.5 11.5"/></svg></button>` : ''}</td>` : '') + '</tr>';
    }
    $('orbits').innerHTML = html;
  }
  function readOrbits() {
    const out = [];
    document.querySelectorAll('#orbits [data-key]').forEach((el) => {
      const j = +el.dataset.orbit;
      (out[j] = out[j] || {})[el.dataset.key] = el.value;
    });
    return out;
  }

  // ---------- Mass priors ----------
  // A prior bears on one mass, on the total mass, or on a combination Σ c_k m_k (m0: the central mass). The menu
  // gives the usual cases; "Custom" opens one coefficient box per mass. The TOML keeps the coefficients.
  const nMasses = () => nOrb() + 1;
  const SUB = '₀₁₂₃₄₅';
  function targetOf(coefs, n) {                                       // the menu choice that gives these coefficients
    const c = (coefs || '').split(/[\s,]+/).filter(Boolean).map(Number);
    if (!c.length || c.some(isNaN)) return 'm0';
    if (c.length !== n) return 'custom';                               // not the number of masses: kept as written, completed by 0
    if (c.every((x) => x === 1)) return 'total';
    const k = c.findIndex((x) => x === 1);
    if (k >= 0 && c.every((x, j) => x === (j === k ? 1 : 0))) return 'm' + k;
    return 'custom';
  }
  function coefsOf(target, n, custom) {
    if (target === 'total') return Array(n).fill(1).join(' ');
    if (target === 'custom') return custom;
    const k = +target.slice(1); return Array.from({ length: n }, (_, j) => (j === k ? 1 : 0)).join(' ');
  }
  // the flux fraction β of a companion in the light that Gaia sees (its photocenter), with Gaia data: 'b1', 'b2'...
  const isFlux = (t) => /^b\d$/.test(t || '');
  // one orbit without data of the central body: only the total mass is fitted, a prior on one mass would bear on
  // nothing the fit knows (oracle run refuses it, M012); its choices are grayed, not hidden
  // the quick fit could weigh only the total mass: the mass of the companion is no first guess to give (grayed)
  const sumOnly = () => !!(QF && QF.best && !QF.freeM0 && !QF.starOnly);
  // the central mass written: the field less the companion when the field holds the total mass
  const companionMsun = (o) => { const m = num(o && o.mass); return m === null ? null : o.unit === 'Msun' ? m : m / OracleQuickFit.MJUP_PER_MSUN; };
  const centralOf = (s) => { const t = num(s.m0), m = companionMsun((s.orbits || [])[0]); return t === null || !sumOnly() || m === null ? t : t - m; };
  // the field becomes the total mass when the quick fit weighs only it, and a central mass and a companion given (an
  // opened file) are summed into it once; back to the central mass, a total typed there is dropped for the quick fit's
  let sumShown = false;
  function syncSum() {
    const on = sumOnly(), el = $('m0');
    if (on !== sumShown) {
      const o = readOrbits()[0], m = companionMsun(o), typed = opts.typed.includes('m0');
      if (on && typed && typedCells.has('0:mass') && m !== null && num(el.value) > 0) el.value = String(+(num(el.value) + m).toPrecision(4));
      if (!on && typed) opts.typed = opts.typed.filter((x) => x !== 'm0');
      sumShown = on;
      if (on) { ['0:mass', '0:unit'].forEach((c) => typedCells.delete(c)); saveTyped(); fillGuess(); }   // 1 Mjup in the cell
    }
    const lab = document.querySelector('label[for="m0"]');
    lab.firstChild.textContent = on ? 'Total mass ' : 'Central mass ';
    el.setAttribute('aria-label', on ? 'Total mass' : 'Central mass');
  }
  const totalOnly = () => goodFiles().length > 0 && nOrb() === 1 && !hasFlag('t_starrv') && !hasFlag('t_gaia');
  const useless = (v) => totalOnly() && (/^m\d$/.test(v) || v === 'custom');   // only the total is fitted: any other combination too
  // the prior on the distance, given as a parallax or as a distance
  const distLabel = () => 'Distance (ϖ, d)';
  // what a prior bears on, in the menu of every prior: the masses, the distance (one prior on it at most), and the fluxes
  const targetOpts = (n, sel) => [['m0', 'Central mass (m₀)']].concat(Array.from({ length: n - 1 }, (_, j) => ['m' + (j + 1), `Companion ${j + 1} (m${SUB[j + 1]})`]),
    [['total', 'Total mass (Σ mₖ)'], ['custom', 'Custom combination (Σ cₖ mₖ)'], ['dist', distLabel()]],
    hasFlag('t_gaia') || isFlux(sel) ? Array.from({ length: n - 1 }, (_, j) => ['b' + (j + 1), `Flux fraction of companion ${j + 1} (β${SUB[j + 1]})`]) : [])
    .map(([v, l]) => `<option value="${v}"${v === sel ? ' selected' : ''}${(v === 'dist' && distOn() || useless(v)) && v !== sel ? ' disabled' : ''}>${l}</option>`).join('');
  // one prior per quantity: in every menu, what another prior bears on is disabled (a custom combination stays free,
  // checked below when it gives the same quantity as another prior)
  function refreshTargets() {
    const rows = [...document.querySelectorAll('#priors .prior .p-target')], on = distOn();
    rows.concat($('dist-target')).forEach((sel) => {
      const others = new Set(rows.filter((x) => x !== sel).map((x) => x.value));
      if (sel !== $('dist-target') && on) others.add('dist');
      [...sel.options].forEach((o) => { if (o.value === 'dist') o.textContent = distLabel(); o.disabled = o.value !== sel.value && (o.value !== 'custom' && others.has(o.value) || useless(o.value)); });
    });
  }
  // the first quantity free of a prior: the central mass, a companion, the total mass, else a custom combination
  const freeTarget = () => {
    const used = new Set([...document.querySelectorAll('#priors .prior .p-target')].map((x) => x.value));
    if (hasFlag('t_gaia') && !used.has('b1')) return 'b1';              // needed
    // nothing left on the masses: the distance, if it has no prior yet
    return ['m0', ...Array.from({ length: nMasses() - 1 }, (_, j) => 'm' + (j + 1)), 'total'].find((v) => !used.has(v) && !useless(v)) || (!distOn() && totalOnly() ? 'dist' : 'custom');
  };
  // a prior turned to the distance takes the row of the distance, and the distance turned to a mass a row of the masses
  // where the prior on the distance stands among the others: in the place of the row it was made from (CSS order: the
  // rows of the masses 2, 4, 6..., the distance odd between them), first when it comes from a parameter file
  let distAt = 0;
  const orderPriors = () => { [...$('priors').children].forEach((r, i) => { r.style.order = String(2 * i + 2); }); $('dist-prior').style.order = String(2 * distAt + 1); };
  function toDistance() { $('dprior').checked = true; $('dlaw').value = 'normal'; update(); scheduleFit(); $('dist').focus(); }
  function addPrior(p) {
    p = p || { target: freeTarget() === 'dist' ? 'custom' : freeTarget(), law: 'normal', p1: '', p2: '', unit: 'Msun' };
    if (isFlux(p.target) && p.law !== 'normal') p = { ...p, law: 'fixed' };
    const n = nMasses(), target = p.target || targetOf(p.coefs, n);
    const row = document.createElement('div');
    row.className = 'prior';
    const c = (p.coefs || '').split(/[\s,]+/).filter(Boolean);
    row.innerHTML = `
      <div class="prior-on"><label>Prior on</label>
        <div class="p-on"><select class="p-target" aria-label="What the prior bears on">${targetOpts(n, target)}</select>
        <button class="btn p-del" type="button" title="Remove this prior" aria-label="Remove this prior">✕</button></div></div>
      <div class="prior-coefs">${Array.from({ length: n }, (_, j) => `<label><span>c${SUB[j]}</span><input type="text" class="p-c" value="${esc(c[j] !== undefined ? c[j] : (j === 0 ? 1 : 0))}"></label>`).join('')}</div>
      <div class="prior-law">
        <label><span>Law</span><select class="p-law">${PRIOR_LAWS.map(([v, l]) => `<option value="${v}"${v === p.law ? ' selected' : ''}>${l}</option>`).join('')}</select></label>
        <label><span class="p-1-name">Mean</span><input type="text" inputmode="decimal" class="p-1" value="${esc(p.p1)}"></label>
        <label><span class="p-2-name">σ</span><input type="text" inputmode="decimal" class="p-2" value="${esc(p.p2)}"></label>
        <label><span>Unit</span><select class="p-unit"><option value="Msun"${p.unit === 'Msun' ? ' selected' : ''}>Msun</option><option value="Mjup"${p.unit === 'Mjup' ? ' selected' : ''}>Mjup</option></select></label>
      </div>`;
    let was = target;
    const showCoefs = () => {
      const t = row.querySelector('.p-target').value;
      row.querySelector('.prior-coefs').hidden = t !== 'custom';
      if (isFlux(t) !== isFlux(was)) { row.querySelector('.p-1').value = ''; row.querySelector('.p-2').value = ''; row.querySelector('.p-law').value = isFlux(t) ? 'fixed' : 'normal'; }   // another kind of quantity
      was = t;
      labelPrior(row);
    };
    row.querySelector('.p-del').addEventListener('click', () => { row.remove(); update(); scheduleFit(); });
    row.querySelector('.p-law').addEventListener('change', () => labelPrior(row));
    row.querySelector('.p-target').addEventListener('change', (e) => {
      if (e.target.value === 'dist') { distAt = [...$('priors').children].indexOf(row); row.remove(); toDistance(); return; }   // in the place of that row
      showCoefs(); update();
    });
    showCoefs();
    $('priors').append(row);
  }
  function labelPrior(row) {
    const t = row.querySelector('.p-target').value, flux = isFlux(t);
    [...row.querySelectorAll('.p-law option')].forEach((o) => { o.disabled = flux && !['fixed', 'normal'].includes(o.value); });   // a flux fraction is fixed, or fitted with a normal law (G024)
    row.querySelector('.p-unit').closest('label').style.visibility = flux ? 'hidden' : '';   // it has no unit
    row.hidden = flux && !hasFlag('t_gaia');                         // kept, for when the Gaia data come back
    const law = row.querySelector('.p-law').value;
    const [a, b] = { normal: ['Mean', 'σ'], lognormal: ['Mean', 'σ'], uniform: ['Min', 'Max'], fixed: ['Value', ''] }[law];
    row.querySelector('.p-1-name').textContent = a;                  // the names above the boxes follow the law
    row.querySelector('.p-2-name').innerHTML = b || '&nbsp;';
    row.querySelector('.p-2').disabled = law === 'fixed';
  }
  const readPriors = () => readAllPriors().filter((p) => !isFlux(p.target));   // on the masses
  const readFlux = () => readAllPriors().filter((p) => isFlux(p.target)).map((p) => ({ target: p.target, law: p.law === 'normal' ? 'normal' : 'fixed', p1: p.p1, p2: p.law === 'normal' ? p.p2 : '' }));
  // the flux fractions, companion 1 first: 0 where none is given; null while that of companion 1, needed, is missing; 'bad' when they cannot be
  function fluxes() {
    const out = Array(nOrb()).fill(0);
    let one = false;
    for (const p of readFlux()) {
      const k = +p.target.slice(1), v = num(p.p1);
      if (k > out.length) continue;
      if (v === null) continue;                                       // a row still empty
      if (v < 0 || v >= 1) return 'bad';
      out[k - 1] = v; if (k === 1) one = true;
    }
    return !one ? null : out.reduce((a, b) => a + b, 0) < 1 ? out : 'bad';
  }
  function readAllPriors() {
    const n = nMasses();
    return [...document.querySelectorAll('#priors .prior')].map((r) => {
      const target = r.querySelector('.p-target').value;
      const custom = [...r.querySelectorAll('.p-c')].map((x) => x.value.trim() || '0').join(' ');
      return {
        target, coefs: coefsOf(target, n, custom),
        law: r.querySelector('.p-law').value,
        p1: r.querySelector('.p-1').value,
        p2: r.querySelector('.p-2').value,
        unit: r.querySelector('.p-unit').value,
      };
    });
  }
  const priorsKey = () => `${nOrb()} ${hasFlag('t_gaia')} ${totalOnly()}`;            // what the menus of the priors depend on
  function renderPriors() {                                           // when the number of orbits changes, or Gaia data come or go
    priorsN = priorsKey();
    const ps = readAllPriors().filter((p) => !isFlux(p.target) || +p.target.slice(1) <= nOrb()).map((p) => (p.target === 'custom' ? p : { ...p, coefs: undefined }));
    $('priors').innerHTML = '';
    ps.forEach((p) => addPrior(p.target === 'custom' ? { ...p, target: undefined, coefs: p.coefs.split(' ').concat(Array(6).fill('0')).slice(0, nMasses()).join(' ') } : p));
  }

  // ---------- Show / hide dependent fields ----------
  // a name in data-show is a type of data (t_gaia…), an option of a data file (rvjit…), or a checkbox of the form
  const flagOn = (id) => (id.startsWith('t_') ? hasFlag(id) : id in opts ? !!opts[id] : !!($(id) && $(id).checked));
  function refreshVisibility() {
    document.querySelectorAll('[data-show]').forEach((el) => {
      const ok = el.dataset.show.split(' ').every(flagOn);
      el.style.display = ok ? '' : 'none';
    });
  }

  // ---------- TOML ----------
  const num = (v) => (v === '' || v === undefined || isNaN(+v) ? null : +v);
  const tomlNum = (v) => {
    const x = num(v);
    if (x === null) return null;
    return Number.isInteger(x) && Math.abs(x) < 1e15 ? String(x) : String(x);
  };
  const tomlStr = (s) => '"' + String(s).replace(/\\/g, '\\\\').replace(/"/g, '\\"').replace(/\r/g, '').replace(/\n/g, '\\n').replace(/\t/g, '\\t') + '"';

  // config.toml: comments give units only, nothing else
  function buildToml(s) {
    const L = [];
    const kv = (k, v, comment) => { if (v !== null && v !== undefined) L.push(`${k} = ${v}` + (comment ? `  # ${comment}` : '')); };
    L.push('[fit]');
    kv('method', tomlStr(s.method));
    kv('variables', tomlStr(s.variables));
    if (s.variables === 'universal') {
      // each orbit: chosen by hand, else the choice from the quick fit (P009), else "automatic" (left to the run)
      const p = ptypList(s);
      kv('parametrisation', !p ? tomlStr('automatic') : p.every((x) => x === 'former') ? tomlStr('former') : `[${p.map(tomlStr).join(', ')}]`);
    }
    if (num(s.refepoch) !== null) kv('reference_epoch', tomlNum(s.refepoch), 'MJD');
    else if (s.middle !== null) kv('reference_epoch', fmt1(s.middle), 'MJD, middle of the data');   // no data, no epoch
    kv('precision', tomlNum(s.precision));
    kv('threads', tomlNum(s.threads));
    kv('models', tomlNum(s.models));
    kv('dump_every', tomlNum(s.dumpfreq), 'iterations');
    kv('seed', tomlNum(s.seed));
    if (s.note) kv('note', tomlStr(s.note));
    s.files.forEach((f) => {
      L.push('', `[data.${f.key}]`);
      kv('file', (f.names || [f.name]).length > 1 ? `[${f.names.map(tomlStr).join(', ')}]` : tomlStr((f.names || [f.name])[0]));
      if (f.fmt) kv('format', tomlStr(f.fmt));
      if (f.key === 'absolute_rv') {
        kv('offset_guess', tomlNum(s.opts.rvv0), 'km/s');
        kv('jitter', String(s.opts.rvjit));
        if (s.opts.rvjit) kv('jitter_guess', tomlNum(s.opts.rvjit0), 'km/s');
      }
      if (f.key === 'gaia') {
        kv('jitter', String(s.opts.gaiajit));
        if (s.opts.gaiajit) kv('jitter_guess', tomlNum(s.opts.gaiajit0), 'mas');
      }
    });
    L.push('', '[system]');
    // the parallax and the central mass of the quick fit, written whole as the orbits
    const qfBest = QF && QF.best, plxW = qfBest && QF.fitPlx && !opts.typed.includes('plx') && same(s.plx, AUTO_FIELDS.plx()) ? +qfBest.plx.toPrecision(8) : s.plx;
    const m0W = qfBest && !opts.typed.includes('m0') && same(s.m0, AUTO_FIELDS.m0()) ? +(sumOnly() ? qfBest.m0 + qfBest.orbits[0].m : qfBest.m0).toPrecision(8) : s.m0;
    if (measured(s.distcase)) kv('parallax', tomlNum(plxW), 'mas, first guess');   // the data measure it: fitted from here
    const cen = centralOf({ ...s, m0: m0W });
    if (cen !== null) L.push(`central_mass = { value = ${tomlNum(+cen.toPrecision(8))}, unit = "Msun" }`);
    L.push('', '[ranges]');
    const u = s.variables === 'universal';
    if (!u) L.push(`period = [${tomlNum(s.pmin) ?? 0}, ${tomlNum(s.pmax) ?? 0}]  # days`);
    L.push(`${u ? 'q' : 'a'} = [${tomlNum(s.amin) ?? 0}, ${tomlNum(s.amax) ?? 0}]  # au`);
    L.push(`e = [${tomlNum(s.emin) ?? 0}, ${tomlNum(s.emax) ?? 0}]`);
    // a cell still at the value of the quick fit is written whole (exactCell), one typed as written
    const whole = (j, k, v) => { const c = `${j}:${k}`; return !typedCells.has(c) && exactCell[c] !== undefined && autoCell[c] !== undefined && same(v, autoCell[c]) ? exactCell[c] : v; };
    s.orbits.forEach((o0, j) => {
      const o = Object.fromEntries(Object.entries(o0).map(([k, v]) => [k, whole(j, k, v)]));
      L.push('', `[orbits.${j + 1}]`);   // numbered as the index of the data, the innermost first
      if (num(o.mass) !== null) L.push(`mass = { value = ${tomlNum(o.mass)}, unit = ${tomlStr(o.unit || 'Mjup')} }`);
      kv(u ? 'q' : 'a', tomlNum(o.a), 'au');
      kv('e', tomlNum(o.e));
      kv('i', tomlNum(o.i), 'deg');
      kv('Omega', tomlNum(o.Omega), 'deg');
      kv('omega', tomlNum(o.omega), 'deg');
      kv('tp', tomlNum(o.tp), 'MJD');
    });
    if (s.dprior) {                                                  // the prior on the distance (docs, The distance)
      L.push('', '[priors.distance]');
      kv('law', tomlStr(s.dlaw));
      if (s.dlaw === 'fixed') kv('value', tomlNum(s.dist)); else { kv('mean', tomlNum(s.dist)); kv('sigma', tomlNum(s.dsig)); }
      kv('unit', tomlStr(s.distunit));
    }
    if (u && !(num(s.emax) < 1)) {                                   // the prior of the unbound orbits (docs, Bound or unbound)
      L.push('', '[priors.unbound]');
      kv('rate', tomlNum(s.flyeps));
      kv('dispersion', tomlNum(s.flysig), 'km/s');
    }
    s.priors.forEach((p) => {
      L.push('', '[[priors.mass]]');
      L.push(`coefficients = [${p.coefs.split(/[\s,]+/).filter(Boolean).join(', ')}]`);
      kv('law', tomlStr(p.law));
      if (p.law === 'uniform') { kv('min', tomlNum(p.p1)); kv('max', tomlNum(p.p2)); }
      else if (p.law === 'fixed') kv('value', tomlNum(p.p1));
      else { kv('mean', tomlNum(p.p1)); kv('sigma', tomlNum(p.p2)); }
      kv('unit', tomlStr(p.unit));
    });
    // the flux fractions: source, the index of the Gaia measurements; body, the companion whose light it holds
    if (s.t_gaia) s.flux.filter((p) => num(p.p1) !== null).forEach((p) => {
      L.push('', '[[priors.flux]]', 'source = 0', `body = ${p.target.slice(1)}`);
      kv('law', tomlStr(p.law));
      if (p.law === 'normal') { kv('mean', tomlNum(p.p1)); kv('sigma', tomlNum(p.p2)); } else kv('value', tomlNum(p.p1));
    });
    return L.join('\n') + '\n';
  }

  // ---------- Checks ----------
  function check(s) {
    const out = [];
    const err = (m) => out.push(['err', m]);
    const warn = (m) => out.push(['warn', m]);
    const missing = missingTypes().map((x) => 'the ' + typeName(x.key).replace(/^(?!Gaia)./, (c) => c.toLowerCase()));   // Gaia keeps its capital
    if (missing.length) err(`Give ${missing.length > 1 ? missing.slice(0, -1).join(', ') + ' and ' + missing.at(-1) : missing[0]}, expected by the parameter file you opened.`);
    else if (!files.length) err('Give at least one data file.');
    const bad = files.filter((f) => f.errors.length || f.dup).length;
    if (bad) err(`${bad} data file${bad > 1 ? 's have' : ' has'} errors.`);
    const odd = goodFiles().filter((f) => !/^[A-Za-z0-9][A-Za-z0-9 ._+()-]*$/.test(f.name));   // as oracle serve takes them (serve.py, SAFE)
    if (odd.length) warn(`Rename ${andList(odd.map((f) => `<code>${esc(f.name)}</code>`))} to run from this page. A file name starts with a letter or a digit, then takes letters without accent, digits, spaces, and . _ + ( ) -.`);
    const none = goodFiles().filter((f) => !f.errors.length && f.n && !kept(f).length);
    if (none.length) err(`Nothing is kept of ${andList(none.map((f) => `<code>${esc(f.name)}</code>`))}. Keep some of its measurements, or remove it.`);
    const ins = rvInstruments();
    if (ins.length > 1) err(`The absolute radial velocities come from ${ins.length} instruments, and the run fits one offset only for now. Keep the measurements of one instrument.`);
    const comps = [...new Set(goodFiles().flatMap((f) => kept(f).map((r) => r.index)))].filter((p) => p > 5).sort((x, y) => x - y);
    if (comps.length) err(`Companion${comps.length > 1 ? 's' : ''} ${comps.join(' and ')} ${comps.length > 1 ? 'have' : 'has'} data, but Oracle fits 5 orbits at most. Leave ${comps.length > 1 ? 'them' : 'it'} out in the data box.`);
    const int = (v) => Number.isInteger(num(v));
    const norbOk = nOrb() >= 1;
    // what the data cannot give, asked first, and the values that the quick fit gives once it is there
    const massMissing = starOnly() && !s.priors.some((p) => num(p.p1) !== null);   // the prior on a mass, needed, not given yet
    const b1 = s.flux.find((p) => p.target === 'b1'), fluxMissing = s.t_gaia && (!b1 || num(b1.p1) === null);
    const wants = [distCase() === 'rel' && !s.dprior && NEED.dist[1], massMissing && NEED.mass[1], fluxMissing && NEED.flux[1]].filter(Boolean);
    const blind = unseen().length > 0;                                 // a companion that nothing measures: the quick fit waits (its message says why)
    const FILLS = ` The quick fit fills it${wants.length ? ` once the needed prior${wants.length > 1 ? 's are' : ' is'} given` : ''}.`;
    // a prior that the run cannot do without is asked here, above the parameter file, with the ones that would do
    if (s.distcase === 'rel' && !s.dprior) err(needText('dist'));
    if (s.dprior) {                                                  // the prior on the distance
      if (num(s.dist) === null) err('Give the value of the prior on the distance, or remove it.');
      else if (num(s.dist) <= 0) err('The distance must be above 0.');
      if (s.dlaw === 'normal' && !(num(s.dsig) > 0)) err('Give σ of the prior on the distance, above 0, or make it fixed.');
    }
    // without relative data the mass scale is free: a run without a prior on the masses is refused (documentation)
    if (massMissing) {
      err(needText('mass'));
    }
    if (fluxMissing) err(needText('flux'));
    if (s.t_gaia) {
      s.flux.forEach((p) => {
        const v = num(p.p1), name = `Prior on the flux fraction of companion ${p.target.slice(1)}`;
        if (v === null) { if (p !== b1) err(`${name}: give the value, or remove it.`); }
        else if (v < 0 || v >= 1) err(`${name}: β must be between 0 and 1.`);
        if (p.law === 'normal' && !(num(p.p2) > 0)) err(`${name}: give σ, above 0, or make it fixed.`);
      });
      if (s.flux.reduce((a, p) => a + (num(p.p1) || 0), 0) >= 1) err('The flux fractions β add up to 1 or more, which leaves no light to the central body.');
    }
    if (measured(s.distcase)) {                                       // fitted, from its first guess
      if (num(s.plx) === null) err(wants.length ? 'Give the parallax in First guess.' + FILLS : 'The parallax comes from the quick fit. Wait for it, or give it in First guess.');
      else if (num(s.plx) <= 0) err('The parallax must be above 0.');
    }
    if (num(s.m0) === null) { if (!massMissing) err('Give the central mass in First guess, or a prior on it.' + (wants.length ? FILLS : '')); }   // else asked above, with the prior
    else if (num(s.m0) <= 0) err(`The ${sumOnly() ? 'total' : 'central'} mass must be above 0.`);
    else if (centralOf(s) <= 0) err('The total mass must be above that of the companion, 1 Mjup.');
    if (!(int(s.precision) && +s.precision >= 1 && +s.precision <= 15)) err('The precision is a whole number from 1 to 15.');
    if (!(int(s.threads) && +s.threads >= 1 && +s.threads <= 4096)) err('The number of threads is a whole number from 1 to 4096.');
    if (!(int(s.models) && +s.models >= 800 && +s.models <= 1e7)) err('The sample size is a whole number from 800 to 10000000.');
    if (s.variables === 'universal' && !(num(s.emax) < 1)) {          // unbound orbits allowed: their prior
      if (!(num(s.flyeps) > 0 && num(s.flyeps) <= 1)) err('The encounter rate of the unbound orbits is a number above 0, at most 1.');
      if (!(num(s.flysig) >= 0)) err('The velocity dispersion is a number, 0 or more.');
    }
    if (!(int(s.dumpfreq) && +s.dumpfreq >= 0)) err('Save every takes a whole number of iterations, 0 or more.');
    if (s.seed !== '' && !(int(s.seed) && +s.seed >= 1 && +s.seed <= 2e9)) err('The random seed is a whole number from 1 to 2000000000.');
    if (s.output && nameProblem(s.output)) err(nameProblem(s.output));
    const jd = (v) => num(v) !== null && num(v) > 2.3e6;                // a date given in JD instead of MJD
    if (jd(s.refepoch)) err('The reference epoch looks like a Julian day. Give MJD, the Julian day minus 2400000.5.');
    // allowed ranges: min below max, and in the domain of each element
    const u = s.variables === 'universal', aname = u ? '<em>q</em>' : '<em>a</em>';
    [...(u ? [] : [['pmin', 'pmax', '<em>P</em>', 0]]), ['amin', 'amax', aname, 0], ['emin', 'emax', '<em>e</em>', null]].forEach(([a, b, name, floor]) => {
      const lo = num(s[a]), hi = num(s[b]);
      if (lo === null || hi === null) err(`Give both bounds of the allowed range of ${name}.`);
      else if (lo >= hi) err(`The lower bound of ${name} must be below the upper one.`);
      else if (floor !== null && lo <= floor) err(`The lower bound of ${name} must be above 0.`);
      else if (floor === null && lo < 0) err('The lower bound of <em>e</em> cannot be negative.');
    });
    if (norbOk) s.orbits.forEach((o, j) => {                         // the orbits are read only once their number is right
      if (num(o.mass) !== null && num(o.mass) <= 0) err(`Orbit ${j + 1}: the mass must be above 0.`);
      if (num(o.a) !== null && num(o.a) <= 0) err(`Orbit ${j + 1}: <em>${u ? 'q' : 'a'}</em> must be above 0.`);
      if (jd(o.tp)) err(`Orbit ${j + 1}: t<sub>p</sub> looks like a Julian day. Give MJD, the Julian day minus 2400000.5.`);
      const inRange = (v, a, b) => num(v) === null || num(s[a]) === null || num(s[b]) === null || (num(v) >= num(s[a]) && num(v) <= num(s[b]));
      if (!inRange(o.a, 'amin', 'amax')) warn(`Orbit ${j + 1}: <em>${u ? 'q' : 'a'}</em> is outside the allowed range.`);
      if (!inRange(o.e, 'emin', 'emax')) warn(`Orbit ${j + 1}: <em>e</em> is outside the allowed range.`);
      const e = num(o.e);
      if (e !== null && e < 0) err(`Orbit ${j + 1}: negative <em>e</em>.`);
      if (e !== null && e >= 1 && s.variables === 'elliptic') err(`Orbit ${j + 1}: an <em>e</em> of 1 or more needs universal variables.`);
      // oracle run needs the seven values of each orbit to start from, whatever the method
      const missingKeys = ['mass', 'a', 'e', 'i', 'Omega', 'omega', 'tp'].filter((k) => num(o[k]) === null);
      if (missingKeys.length) err(`Orbit ${j + 1}: incomplete first guess.${wants.length ? FILLS : QF || blind ? '' : ' The quick fit fills it.'}`);
    });
    if (s.t_starrv && s.opts.rvv0 === '') err('Give the first guess of the offset of the radial velocities.' + FILLS);
    else if (s.t_starrv && num(s.opts.rvv0) === null) err('The first guess of the offset of the radial velocities is not a number.');
    if (s.t_starrv && s.opts.rvjit && s.opts.rvjit0 === '') err('Give the first guess of the jitter of the radial velocities.' + FILLS);
    else if (s.t_starrv && s.opts.rvjit && !(num(s.opts.rvjit0) > 0)) err('The first guess of the jitter of the radial velocities must be above 0 (its logarithm is fitted).');
    if (s.t_gaia && s.opts.gaiajit && s.opts.gaiajit0 === '') err('Give the first guess of the Gaia jitter.' + FILLS);
    else if (s.t_gaia && s.opts.gaiajit && !(num(s.opts.gaiajit0) > 0)) err('The first guess of the Gaia jitter must be above 0 (its logarithm is fitted).');
    if (num(s.emax) !== null && num(s.emax) >= 1 && s.variables === 'elliptic') err('The range of <em>e</em> must stay below 1 with elliptic elements.');
    // the quick fit as a safeguard: an orbit found near a bound means the bound may cut the solution
    const covered = new Set();                                         // plain messages that the quick fit says better
    if (QF && QF.best) {
      const near = (v, lo, hi) => (lo > 0 && v < lo * 1.5 ? 'lower' : hi > 0 && v > hi / 1.5 ? 'upper' : null);
      let inside = centralOf(s) || QF.best.m0;
      const hits = new Map();                                          // one message per bound, all its orbits in it
      const hit = (key, info, j, v) => { if (!hits.has(key)) hits.set(key, Object.assign(info, { js: [], vs: [] })); hits.get(key).js.push(j + 1); hits.get(key).vs.push(v); };
      QF.best.orbits.forEach((o, j) => {
        inside += o.m;
        const size = u ? o.q : o.a, P = 365.25 * Math.sqrt(o.a ** 3 / inside);
        const tests = [[u ? '<em>q</em>' : '<em>a</em>', size, num(s.amin), num(s.amax), 'au'], ...(u ? [] : [['<em>P</em>', P, num(s.pmin), num(s.pmax), 'days']])];
        tests.forEach(([name, v, lo, hi, unit]) => {
          const side = near(v, lo, hi);
          if (side) hit(side + name, { side, name, unit, lo, hi, past: [] }, j, +v.toPrecision(3)), hits.get(side + name).past.push(v < lo || v > hi);
          if (side && name !== '<em>P</em>') covered.add(`Orbit ${j + 1}: ${name} is outside the allowed range.`);
        });
        if (num(s.emax) !== null && o.e > num(s.emax) - 0.02) {
          hit('e', { name: '<em>e</em>', past: [] }, j, o.e.toFixed(2)); hits.get('e').past.push(o.e > num(s.emax));
          covered.add(`Orbit ${j + 1}: <em>e</em> is outside the allowed range.`);
        }
        if (num(s.emin) > 0 && o.e < num(s.emin) + 0.02) {             // held by the lower bound of e
          hit('elow', { name: '<em>e</em>', past: [], low: true }, j, o.e.toFixed(2)); hits.get('elow').past.push(o.e < num(s.emin));
          covered.add(`Orbit ${j + 1}: <em>e</em> is outside the allowed range.`);
        }
      });
      hits.forEach((h) => {
        const who = `orbit${h.js.length > 1 ? 's' : ''} ${andList(h.js)}`, vals = andList(h.vs);
        const where = h.past.every(Boolean) ? 'beyond' : h.past.some(Boolean) ? 'near or beyond' : h.side ? 'near' : 'at';
        warn(h.side ? `The quick fit puts ${who} ${where} the ${h.side} bound of ${h.name} (${vals}\u00a0${h.unit}, allowed ${h.side === 'lower' ? 'from ' + h.lo : 'up to ' + h.hi}). Widen the allowed range.`
          : h.low ? `The quick fit puts ${who} ${where} the lower bound of ${h.name} (${vals}, allowed from ${num(s.emin)}). Widen the allowed range.`
            : `The quick fit puts ${who} ${where} the upper bound of ${h.name} (${vals}, allowed up to ${num(s.emax)}). Widen the allowed range.`);
      });
    }
    // several orbits seen in relative data only: they weigh the mass inside each orbit, the companions only as
    // differences of these and m0 apart from m1 only through the pull of the companions on the central body; the quick
    // fit measures how well (QF.split, ln m), a warning for the loose ones, as the run may then converge slowly
    // (impose only what is needed, warn otherwise)
    if (QF && QF.weigh && QF.weigh.loose) {
      const loose = QF.weigh.m.map((x, k) => [k, x]).filter(([, x]) => !(x <= SPLIT_LOOSE));
      const some = loose.filter(([, x]) => x < 0.7).map(([k, x]) => `m${SUB[k]} to ±${Math.round(100 * x)}%`);
      const none = loose.filter(([, x]) => !(x < 0.7)).map(([k]) => `m${SUB[k]}`);
      const said = [some.length && `gives ${andList(some)}`, none.length && `hardly weighs ${andList(none)}`].filter(Boolean).join(', and ');
      if (loose.length) warn(`The relative data weigh the mass inside each orbit, and each body only through the difference of two of these or through the pull of the companions on the central body. The quick fit ${said}, so the run may converge slowly. A prior on ${loose.length > 1 ? 'these masses' : 'this mass'}, or data of the central body (its radial velocities, Gaia), would fix ${loose.length > 1 ? 'them' : 'it'}.`);
    }
    // the parametrisation (P009): what the choice from the quick fit warns of
    if (s.variables === 'universal') {
      if (QF && QF.ptyp) QF.ptyp.warnings.forEach(warn);
    }
    // a prior is named by what it bears on (they are not numbered on the page)
    const pname = (p) => 'Prior on ' + (p.target === 'm0' ? 'the central mass' : p.target === 'total' ? 'the total mass'
      : p.target === 'custom' ? 'a combination of the masses' : `companion ${p.target.slice(1)}`);
    // two priors on the same quantity: the same coefficients, up to a factor
    const qty = (p) => { const c = p.coefs.split(/[\s,]+/).filter(Boolean).map(Number), f = c.find((x) => x !== 0);
      return f === undefined || c.some(isNaN) ? null : c.map((x) => +(x / f).toPrecision(9)).join(' '); };
    const QNAME = { m0: 'the central mass', total: 'the total mass', custom: 'the same combination of the masses' };
    const seen = new Map();
    s.priors.forEach((p) => {
      const q = qty(p); if (q === null) return;
      const o = seen.get(q);
      if (!o) { seen.set(q, p); return; }
      const t = o.target !== 'custom' ? o.target : p.target;
      err(`Two priors bear on ${QNAME[t] || `companion ${t.slice(1)}`}. Keep one of them.`);
    });
    s.priors.forEach((p, k) => {
      const c = p.coefs.split(/[\s,]+/).filter(Boolean).map(Number);
      if (c.every((x) => x === 0)) err(`${pname(p)}: give at least one non-zero coefficient.`);
      const a = num(p.p1), b = num(p.p2);
      if (a === null && massMissing) return;                           // asked once above, as for the distance
      // one orbit without data of the central body: only the total mass is fitted (oracle run refuses the others, M012)
      if (goodFiles().length && nOrb() === 1 && !s.t_starrv && !s.t_gaia && c.length === 2 && c[0] !== c[1]) {
        err(`${pname(p)}: with one orbit and no data of the central body, only the total mass is fitted. Put this prior on the total mass.`); return;
      }
      if (a === null) err(`${pname(p)}: give ${p.law === 'uniform' ? 'the lower bound' : p.law === 'fixed' ? 'the value' : 'the mean'}.`);
      else if (p.law === 'uniform' && (b === null || b <= a)) err(`${pname(p)}: the upper bound must be above the lower one.`);
      else if ((p.law === 'normal' || p.law === 'lognormal') && !(b > 0)) err(`${pname(p)}: σ must be above 0.`);
      else if ((p.law === 'lognormal' || p.law === 'fixed') && a <= 0) err(`${pname(p)}: the ${p.law === 'fixed' ? 'value' : 'mean'} must be above 0.`);
    });
    // the same message for several orbits, or several priors, said once: "Orbits 1 and 2: ..."
    const said = new Map(), merged = [];
    out.filter(([, m]) => !covered.has(m)).forEach(([lv, m]) => {
      const g = /^(Orbit|Prior) (\d+): ([\s\S]*)$/.exec(m), key = g && [lv, g[1], g[3]].join('|');
      if (key && said.has(key)) { said.get(key).ns.push(g[2]); return; }
      const item = { lv, m, g, ns: g ? [g[2]] : [] };
      if (key) said.set(key, item);
      merged.push(item);
    });
    out.splice(0, out.length, ...merged.map((x) => [x.lv, x.ns.length > 1 ? `${x.g[1]}s ${andList(x.ns)}: ${x.g[3]}` : x.m]));
    if (!out.length) out.push(['ok', 'Ready.']);
    return out;
  }

  // ---------- Quick fit of all the data (quickfit.js, in a worker) ----------
  // Run by itself each time the data, the system or the ranges change. Its curves go to the plots, its orbits to the
  // cells of the first guess, except the cells typed by hand ("orbit:key"); a cell emptied gets the fit back.
  const TYPED_KEY = 'oracle-prepare-fg-typed';
  let QF = null, lastQF = null, plotted = null, worker = null, runId = 0, fitTimer = null;
  let typedCells = new Set();
  try { typedCells = new Set(JSON.parse(sessionStorage.getItem(TYPED_KEY)) || []); } catch (e) { /* private mode */ }
  const saveTyped = () => { try { sessionStorage.setItem(TYPED_KEY, JSON.stringify([...typedCells])); } catch (e) { /* private mode */ } };
  const n2 = (v, d) => v.toFixed(d).replace('-', '−');
  const sig = (v) => String(+v.toPrecision(3)).replace('-', '−');   // three significant digits
  function gather() {                                                  // the rows of the files, in the units of quickfit.js
    const data = { astro: [], rvStar: [], rvRel: [], gaia: [] };
    goodFiles().filter((f) => !f.errors.length).forEach((f) => kept(f).forEach((r) => {
      if (f.type.key === 'relative_astrometry') {
        if (f.type.fmt === 'radec') data.astro.push({ k: r.index, t: r.mjd, x: r.dec_mas, y: r.ra_mas, sx: r.ddec_mas, sy: r.dra_mas, rho: r.corr || 0 });
        else {
          const p = Oracle.polar.to(r.sep_mas, r.pa_deg * Math.PI / 180, r.dsep_mas, r.dpa_deg * Math.PI / 180, r.corr || 0);
          data.astro.push({ k: r.index, t: r.mjd, x: p.n, y: p.e, sx: p.sn, sy: p.se, rho: p.rho });
        }
      } else if (f.type.key === 'absolute_rv') data.rvStar.push({ t: r.mjd, v: r.rv_kms, s: r.drv_kms });
      else if (f.type.key === 'relative_rv') data.rvRel.push({ k: r.index, t: r.mjd, v: r.rv_rel_kms, s: r.drv_rel_kms });
      else if (f.type.key === 'gaia') data.gaia.push({ t: r.mjd, w: r.w_mas, s: r.dw_mas, psi: r.psi_deg, fplx: r.fplx });
    }));
    return data;
  }
  const scheduleFit = () => { clearTimeout(fitTimer); fitTimer = setTimeout(runFit, 300); launchState(); };   // a burst of changes, one fit
  // Run waits for the quick fit under way, or about to start, and for a parameter file without errors
  function launchState() {
    const errs = (lastChecks || []).filter(([c]) => c === 'err').length, busy = !!worker || !!fitTimer;
    $('launch').disabled = busy || errs > 0;
    $('launch').title = busy ? 'Run, once the quick fit is done' : errs ? `Run, once the ${errs} error${errs > 1 ? 's are' : ' is'} fixed` : 'Run';
  }
  function progress(f, label) {
    $('qf-state').hidden = false;
    $('qf-label').textContent = label + '…';
    $('qf-pct').textContent = Math.round(100 * f) + '%';
    $('qf-bar').style.width = (100 * f).toFixed(1) + '%';
  }
  // the priors on the masses, as the run reads them (in Msun), for the quick fit to use the same knowledge (complete ones only)
  function usablePriors() {
    return readPriors().map((q) => {
      const f = q.unit === 'Mjup' ? 1 / OracleQuickFit.MJUP_PER_MSUN : 1, a = num(q.p1), b = num(q.p2), c = String(q.coefs).trim().split(/\s+/).map(Number);
      return { c, law: q.law, a: a === null ? NaN : a * f, b: b === null ? NaN : b * f };
    }).filter((q) => q.c.every(Number.isFinite) && q.c.some((x) => x) && Number.isFinite(q.a) && (q.law === 'uniform' ? q.a >= 0 : q.a > 0)
      && (q.law === 'fixed' || (Number.isFinite(q.b) && q.b > 0 && (q.law !== 'uniform' || q.b > q.a))));
  }
  // what the quick fit is given, as one key: a change elsewhere (a distance that no model uses, a prior still empty,
  // a setting of the run) does not fit the data again
  let lastFitKey = null;
  // the case of the distance for the quick fit: a prior on a mass fixes the scale only once its values are given,
  // a row still empty leaves the distance missing
  const fitCase = (pri) => { const dc = distCase(), rv = hasFlag('t_starrv');
    return dc === 'relmass' && !pri.some((q) => q.c.length >= 2 && (rv || q.c[0] === q.c[1])) ? 'rel' : dc; };
  function fitKey() {
    const dc = fitCase(usablePriors()), law = distOn() ? plxLaw() : null;
    const typedPlx = opts.typed.includes('plx') && num($('plx').value) > 0 ? num($('plx').value) : null;
    const d = dc === 'rel' ? (law ? [distPc(), law] : null) : measured(dc) ? [typedPlx, law] : null;   // as runFit reads the distance
    const m0 = opts.typed.includes('m0') && num($('m0').value) > 0 ? num($('m0').value) : null;
    return JSON.stringify([gather(), nOrb(), dc, d, m0, univ(), $('pmin').value, $('pmax').value, $('emin').value, $('emax').value, $('flysig').value, $('flyeps').value, usablePriors(), hasFlag('t_gaia') ? fluxes() : null, hasFlag('t_gaia') && opts.gaiajit, hasFlag('t_starrv') && opts.rvjit]);
  }
  function runFit() {
    fitTimer = null;
    const key = fitKey();
    try { return fit(key); } finally { launchState(); }
  }
  function fit(key) {
    if (key === lastFitKey) return;                                    // the same fit as the last one (or the one under way)
    lastFitKey = key;
    if (worker) { worker.terminate(); worker = null; }               // the data changed during a fit: start again
    // the last fit stays until this one ends, so that all its values stay in place together (the first guess in the
    // table, the central mass, the parallax, the parametrisation), and change at once; forgetFit drops it
    $('qf-done').innerHTML = '';
    const data = gather();
    if (!data.astro.length && !data.rvStar.length && !data.rvRel.length && !data.gaia.length) { $('qf-state').hidden = true; lastQF = null; forgetFit(); return; }
    const norb = nOrb();
    const ncomp = norb, over = Math.max(0, ...data.astro.map((d) => d.k), ...data.rvRel.map((d) => d.k)) > norb;
    // the distance: needed only with relative astrometry that does not measure it; measured, the fit starts from the
    // parallax typed in First guess, or from the prior, else finds its own start
    const massPriors = usablePriors();
    const dc = fitCase(massPriors), needDist = dc === 'rel', law = distOn() ? plxLaw() : null;
    const typedPlx = opts.typed.includes('plx') && num($('plx').value) > 0 ? num($('plx').value) : null;
    // a prior on the distance counts once complete (a value, and its sigma for a normal law), as a prior on a mass
    const dist = needDist ? (law ? distPc() : null) : measured(dc) ? (typedPlx ? 1000 / typedPlx : law ? 1000 / law.mean : null) : null;
    const m0 = opts.typed.includes('m0') && num($('m0').value) > 0 ? num($('m0').value) : null;   // only a central mass you typed
    const needs = [needDist && !dist && 'dist', starOnly() && !massPriors.length && m0 === null && 'mass', data.gaia.length && !fluxes() && 'flux'].filter(Boolean), badFlux = data.gaia.length && fluxes() === 'bad';
    const blind = unseen();
    if (badFlux && !needs.length && !over) {
      $('qf-state').hidden = true; lastQF = null;
      $('qf-done').innerHTML = `<p class="msg warn">${ICON('attention')}<span>The flux fractions β are between 0 and 1, and add up to less than 1. The quick fit waits for it.</span></p>`;
      forgetFit(); return;
    }
    if (blind.length && !needs.length && !over) {
      $('qf-state').hidden = true; lastQF = null;
      $('qf-done').innerHTML = `<p class="msg warn">${ICON('attention')}<span>${unseenText(blind)}</span></p>`;
      forgetFit(); return;
    }
    if (!norb || needs.length || over) {
      $('qf-state').hidden = true; lastQF = null;
      $('qf-done').innerHTML = `<p class="msg warn">${ICON('attention')}<span>${over ? 'Oracle fits 5 orbits at most. Leave the other companions out to fit the data.' : needs.map(qfNeed).join(' ')}</span></p>`;
      forgetFit(); return;
    }
    const ts = [].concat(data.astro, data.rvStar, data.rvRel, data.gaia).map((x) => x.t);
    const opt = { ncomp, dist, m0, t0: (Math.min(...ts) + Math.max(...ts)) / 2, plxPrior: measured(dc) || needDist ? law : null, scale: dc === 'relmass', beta: data.gaia.length ? fluxes() : null, jitter: { rvStar: !!opts.rvjit, gaia: !!opts.gaiajit },
      // the range of P is shown, and used by the run, with elliptic elements only: else the time span bounds the search
      // in universal variables no range of P: the dates of the data alone bound the search (the hidden fields may hold
      // the range of a file in elliptic elements opened before)
      pmin: univ() ? 1 : num($('pmin').value) > 0 ? num($('pmin').value) : 100, pmax: univ() ? 1e7 : num($('pmax').value) > 0 ? num($('pmax').value) : 1e5,
      // in universal variables the range of e as given, so that the quick fit crosses e = 1 when it goes beyond
      emax: univ() ? num($('emax').value) ?? 0.99 : Math.min(0.95, num($('emax').value) ?? 0.95),
      emin: Math.max(0, num($('emin').value) ?? 0), priors: massPriors,
      // the velocity dispersion of the prior of the unbound orbits, as the run uses it (0: no such factor)
      unboundSigma: univ() && !(num($('emax').value) < 1) && num($('flysig').value) >= 0 ? num($('flysig').value) : 2,
      unboundRate: univ() && num($('flyeps').value) > 0 && num($('flyeps').value) <= 1 ? num($('flyeps').value) : 1, eFactor: univ() };
    const id = ++runId, t = performance.now();
    progress(0, 'Reading the data');
    worker = new Worker('assets/js/quickfit-worker.js');
    worker.onmessage = (e) => {
      const m = e.data;
      if (m.id !== runId) return;
      if (m.type === 'progress') { progress(m.f, m.label); return; }
      worker.terminate(); worker = null; launchState();
      $('qf-state').hidden = true; lastQF = null;
      if (m.type === 'error' || m.r.error) {
        $('qf-done').innerHTML = `<p class="msg warn">${ICON('attention')}<span>The data could not be fitted (${esc(m.message || m.r.error)}).</span></p>`;
        forgetFit(); return;
      }
      if (m.r.need === 'dist') {                                       // relative astrometry without its scale (the page asks it before)
        $('qf-done').innerHTML = `<p class="msg warn">${ICON('attention')}<span>${qfNeed('dist')}</span></p>`;
        forgetFit(); return;
      }
      if (m.r.need === 'm0') {                                         // the data of the star alone weigh nothing by themselves
        $('qf-done').innerHTML = `<p class="msg warn">${ICON('attention')}<span>${qfNeed('mass')}</span></p>`;
        forgetFit(); return;
      }
      QF = lastQF = Object.assign(m.r, { time: (performance.now() - t) / 1000, qfData: data, qfOpt: opt });
      pickSolution();
      fillGuess();
      fillOpts(); update();
      if ($('plot-dialog').open && plotted) { if (plotQF) plotStale = true; showPlot(); }   // an open plot gets its curves, or the offer of the new ones
    };
    worker.postMessage({ id, data, opt });
  }
  // Stop: the fit under way is dropped, the first guess stays as it is, and Run no longer waits; the same data are
  // not fitted again until something changes
  $('qf-stop').addEventListener('click', () => {
    if (!worker) return;
    worker.terminate(); worker = null; runId++;
    $('qf-state').hidden = true;
    $('qf-done').innerHTML = `<p class="msg warn">${ICON('attention')}<span>Quick fit stopped.</span></p>`;
    launchState();
  });
  // ---------- The solutions of the quick fit ----------
  // Several orbits may fit the data about as well (aliases of the sampling, other minima), and without radial
  // velocities each has its mirror (Omega + 180, omega + 180). The first guess is the first of the list (those that
  // agree with the priors, then the lightest of those that fit as well), or the one chosen in the window, kept while
  // it still fits.
  // an orbit known by its time scale tau and its e, bound or not (tau = sqrt(q^3 / G M), P = 2 pi tau / (1 - e)^1.5)
  let chosenSol = null, solLost = false;                              // { tau: [...], e: [...], mirror } of the orbit chosen
  const solKey = (x, mirror) => ({ tau: x.s.orbits.map((o) => o.tau), e: x.s.orbits.map((o) => o.e), mirror });
  const solMatch = (x, key) => x.s.orbits.every((o, j) => Math.abs(Math.log(o.tau / key.tau[j])) < 0.03 && Math.abs(o.e - key.e[j]) < 0.05);
  function pickSolution() {
    const list = QF.solutions;
    let k = 0, mirror = false;
    solLost = false;
    if (chosenSol) {
      const j = list.findIndex((x) => solMatch(x, chosenSol));
      if (j >= 0) { k = j; mirror = chosenSol.mirror && !!list[j].mirror; } else { chosenSol = null; solLost = true; }
    }
    else {
      // the angles already in the table (typed, or from a parameter file opened): the solution, or the mirror, that has them
      const tab = readOrbits(), ang = (x, y) => Math.abs(((x - y) % 360 + 540) % 360 - 180);
      const has = (sol) => sol.orbits.every((o, j) => { const t = tab[j] || {}, W = num(t.Omega), w = num(t.omega);
        return W !== null && w !== null && typedCells.has(`${j}:Omega`) && ang(o.W, W) < 2 && ang(o.w, w) < 2; });
      list.some((x, j) => { if (has(x.s)) { k = j; return true; } if (x.mirror && has(x.mirror)) { k = j; mirror = true; return true; } return false; });
      if (k || mirror) chosenSol = Object.assign(solKey(list[k], mirror), { fromTable: true });
    }
    QF.pick = { k, mirror };
    QF.best = mirror ? list[k].mirror : list[k].s;
    // the parametrisation of each orbit for this solution (its i decides the mirror), from the data and the curvature
    try { QF.ptyp = OracleParametrisation.choose(QF.qfData, { solutions: [{ s: QF.best }], weigh: list[k].weigh }, QF.qfOpt); } catch (e) { QF.ptyp = null; }
    noteSolutions();
  }
  // the best orbit of the quick fit, every element with the uncertainty that the data and the priors give it, from the
  // curvature of the chi2 at that orbit (weigh.sd of the solution shown, the Laplace approximation, as the errors of
  // the L-M of the run, which it matches: docs, What the data and the priors weigh). Beyond some ±70 % (0.5 for e) only
  // "hardly constrained", the approximation no longer saying how loosely
  function weighHtml() {
    const b = QF && QF.best, sol = QF && QF.pick && QF.solutions[QF.pick.k], w = sol && sol.weigh;
    if (!w || !w.sd || !b) return '';
    const sd = w.sd, J = OracleQuickFit.MJUP_PER_MSUN, minus = (t) => t.replace(/^-/, '−');
    // rows: [heading], [name, value, deviation, unit, relative deviation, words?] or [name, words]. The deviation in the
    // unit of the element, and relative in parentheses; the value rounded to the second digit of its deviation
    const rows = [], pct = (r) => `±${r < 0.01 ? n2(100 * r, 2) : r < 0.1 ? n2(100 * r, 1) : Math.round(100 * r)}\u00a0%`;
    const row = (k, v, e, unit, { loose = false } = {}) => {
      if (e === null || e === 0) { rows.push([k, minus(String(+v.toPrecision(4))), '', unit, e === null ? 'as given' : 'fixed', true]); return; }
      if (loose || !Number.isFinite(e)) { rows.push([k, 'hardly constrained']); return; }
      const d = Math.min(6, Math.max(0, 1 - Math.floor(Math.log10(e))));
      rows.push([k, minus(v.toFixed(d)), `± ${(+e.toPrecision(2)).toFixed(d)}`, unit, `(${pct(e / Math.abs(v)).slice(1)})`]);
    };
    const massRow = (k, m, e) => { const f = m >= 0.08 ? 1 : J; row(k, m * f, e === null ? null : e * f, m >= 0.08 ? 'Msun' : 'Mjup', { loose: e !== null && !(e / m <= 0.7) }); };
    // the fit itself: its chi2 against the measurements, the parameters, the time it took
    rows.push(['Fit']);
    rows.push(['χ²', n2(b.chi2data, 1), '', '', `for ${QF.nobs} measurements and ${QF.npar} parameters`, true]);   // words: in the type of the text
    rows.push(['Time', n2(QF.time, 1), '', 's', QF.coarse ? `periods below ${Math.round(QF.coarse)} d not searched, the data being so dense` : '', true]);
    // per orbit what tells whether the data cover it (P, its size, e) and its mass; the angles and tp, which decide
    // nothing, are in First guess. An orbit whose P or e the data hardly constrain: one line, the local deviations
    // of its other elements meaning little there (another minimum may fit as well)
    b.orbits.forEach((o, j) => {
      const x = sd.orbits[j], yr = o.P >= 1000, q = o.q, bound = o.e < 1;   // an unbound orbit has no P, its size is q
      rows.push([`Orbit ${j + 1}`]);
      // its mass may still be weighed (by the motion of the central body, or a prior on it): then said apart, else
      // one sentence for both
      if (!(bound ? x.P / o.P <= 0.7 : x.q / q <= 0.7) || !(x.e <= 0.5)) {
        const massLoose = !w.total && !(x.m / o.m <= 0.7);
        rows.push(['', `Covered in part, its elements${massLoose ? ' and its mass' : ''} hardly constrained.`]);
        if (w.total) rows.push([`m${SUB[1]}`, 'not weighed, only the total']); else if (!massLoose) massRow(`m${SUB[j + 1]}`, o.m, x.m);
        return;
      }
      if (bound) row('P', yr ? o.P / 365.25 : o.P, yr ? x.P / 365.25 : x.P, yr ? 'yr' : 'd');
      if (univ()) row('q', q, x.q, 'au', { loose: !(x.q / q <= 0.7) }); else row('a', o.a, x.a, 'au', { loose: !(x.a / o.a <= 0.7) });
      row('e', o.e, x.e, '');
      if (w.total) rows.push([`m${SUB[1]}`, 'not weighed, only the total']);
      else massRow(`m${SUB[j + 1]}`, o.m, x.m);
    });
    rows.push(['System']);
    if (w.total) massRow(`m${SUB[0]} + m${SUB[1]}`, b.m0 + b.orbits[0].m, sd.mtot);
    else massRow(`m${SUB[0]}`, b.m0, sd.m0);
    if (sd.plx !== null && b.plx > 0) row('ϖ', b.plx, sd.plx < 1e-5 * b.plx ? 0 : sd.plx, 'mas', { loose: !(sd.plx / b.plx <= 0.7) });   // a fixed distance: held by a law of 1e-6
    const cell = (r) => (r.length === 1 ? `<span class="wh">${r[0]}</span>`
      : r.length === 2 ? (r[0] ? `<span class="wk">${r[0]}</span><span class="wl">${r[1]}</span>` : `<span class="wl wall">${r[1]}</span>`)
        : r[5] ? `<span class="wk">${r[0]}</span><span class="wv">${r[1]}</span><span class="wt">${[r[3], r[4]].filter(Boolean).join(' ')}</span>`   // a unit and words, right after the value
          : `<span class="wk">${r[0]}</span><span class="wv">${r[1]}</span><span class="we">${r[2]}</span><span class="wn">${r[3]}</span><span class="wr">${r[4]}</span>`);
    return `<div class="weigh-body"><p class="weigh-desc">The best orbit, with the uncertainty that the data and the priors give each element (<a href="docs/preparing.html#weigh">what the data and the priors weigh</a>).</p>`
      + `<div class="weigh-grid">${rows.map(cell).join('')}</div></div>`;
  }
  let weighOpen = false;                                               // the details of the quick fit, open or closed, kept from one fit to the next
  // the message of the quick fit, and of its solutions
  function noteSolutions() {
    const list = QF.solutions, b = QF.best, few = QF.nobs < QF.npar, good = !few && b.chi2data / Math.max(1, QF.nobs - QF.npar) < 3;
    // fewer measurements than parameters: any number of orbits go through them, and the first guess is one of them
    const said = few ? `Quick fit done, with ${QF.nobs} measurement${QF.nobs > 1 ? 's' : ''} for ${QF.npar} parameters. Many orbits fit them as well as this one.`
      : good ? 'Quick fit done.' : 'Quick fit done, with a χ² larger than the noise allows. Check the data or the number of orbits.';   // its numbers in the details
    let html = '';
    const n = list.length, mir = list.some((x) => x.mirror);
    if (n > 1 || mir) {
      const mine = !!chosenSol;
      let msg = n > 1 ? `${n} orbits fit the data about as well${mir ? ', each with its mirror' : ''}. `
        : 'This orbit and its mirror, with 180° added to Ω and to ω, fit the data exactly as well. Radial velocities would tell them apart. ';
      // a warning only when nothing tells the orbits apart, neither the data nor the priors: the first guess is then
      // one of them taken by convention, and the run may stay near it
      let alert = false;
      if (mine) msg += chosenSol.fromTable ? 'The first guess is the one whose angles are already in the table.' : 'The first guess is the one you chose.';
      else if (n > 1) {
        if (list[0].broken.length === 0 && list.some((x) => x.broken.length)) msg += 'The first guess is the one that agrees with the priors on the masses.';
        else if (list[0].s.orbits.every((o) => o.e < 1) && list.some((x) => x.s.orbits.some((o) => o.e >= 1))) msg += 'The first guess is the best bound one.';
        else if (list.every((x) => x.mass >= list[0].mass)) { msg += 'The data cannot tell them apart. The first guess is the one with the smallest total mass.'; alert = true; }
        else msg += 'The first guess is the one that fits best.';
      }
      if (solLost) msg += ' The orbit you chose no longer fits as well, so the first guess went back to the first.';
      html += `<div class="msg sols-msg${alert ? ' warn' : ''}">${ICON(alert ? 'attention' : 'info')}<span>${msg} <button type="button" class="linkish" id="open-sols">Choose another orbit</button></span></div>`;
    }
    html += escapeNote();
    // the state of the fit and its solutions, then what the data and the priors weigh in a box that opens
    const w = weighHtml(), cls = good ? 'fitted' : 'warn', inner = `${ICON(good ? 'preparer' : 'attention')}<span>${said}</span>`;
    $('qf-done').innerHTML = `<p class="msg ${cls}">${inner}</p>` + html + (w ? `<details class="weigh"${weighOpen ? ' open' : ''}><summary><span>What the data and the priors weigh</span>${CHEV}</summary>${w}</details>` : '');
    const det = $('qf-done').querySelector('details.weigh'); if (det) det.addEventListener('toggle', () => { weighOpen = det.open; });
    const btn = $('open-sols'); if (btn) btn.addEventListener('click', openSols);
  }
  // Bound or not, from what the data see (Pearce et al. 2015, criterion of their section 3): at the middle of the dates
  // of a companion, its separation R and speed V on the sky, from the best orbit, and its speed along the line of sight
  // when relative radial velocities give it. B = v² R / 2GM. Above 1 it escapes wherever it lies along the line of
  // sight; below, it is bound only within R √(1/B² − 1) of the sky plane, and, at z = 0, below V √(1/B − 1) along the
  // line of sight. M (inside its orbit) and the distance from their priors, B taken at their 1σ bounds, else from the
  // quick fit. For an orbit that may be unbound, a solution beyond e = 0.9. With bound and unbound solutions, what
  // differs between the best of each, and which of their values leave the priors (beyond 3σ, or out of the interval).
  const VESC = 42.1219, AUD_KMS = 1731.4568;                          // escape speed at 1 au from 1 Msun; 1 au/day in km/s
  function escapeNote() {
    const s = QF.best, d = QF.qfData, o = QF.qfOpt, MD = OracleQuickFit.model, nc = s.orbits.length;
    const inside = (x, j) => x.m0 + x.orbits.slice(0, j + 1).reduce((a, b) => a + b.m, 0);
    const losOf = (x, j, t) => {                                       // z (au) and its speed (km/s) of orbit j alone
      const sys = MD.system(x.m0, x.orbits), ob = x.orbits[j], sg = sys[j].sigma, tau = Math.sqrt(ob.q ** 3 / sg), b = MD.basis(tau, ob.e, ob.tp, t);
      const si = Math.sin(ob.i * Math.PI / 180), sw = Math.sin(ob.w * Math.PI / 180), cw = Math.cos(ob.w * Math.PI / 180);
      return { z: ob.q * si * (sw * b.X + cw * b.Y), vz: ob.q / tau * si * (sw * b.b1 + cw * b.b2) * AUD_KMS };
    };
    const n1 = (v) => (v >= 10 ? Math.round(v) : Math.round(v * 10) / 10);
    let html = '';
    for (let j = 0; j < nc; j++) {
      const mine = d.astro.filter((x) => x.k === j + 1).map((x) => x.t).sort((a, b) => a - b);
      if (mine.length < 2 || !QF.solutions.some((x) => x.s.orbits[j].e > 0.9)) continue;
      const t = mine[mine.length >> 1], h = 5, sys = MD.system(s.m0, s.orbits);
      const p = MD.relPos(sys, j, t), pa = MD.relPos(sys, j, t - h), pb = MD.relPos(sys, j, t + h);
      const Rm = Math.hypot(p[0], p[1]) * s.plx, Vm = Math.hypot(pb[0] - pa[0], pb[1] - pa[1]) / (2 * h) * 365.25 * s.plx;   // mas, mas/yr
      const withRV = d.rvRel.some((x) => x.k === j + 1), vz = withRV ? MD.relRV(sys, j, t) : 0;
      const pr = (o.priors || []).find((q) => q.c.every((c, i) => (i <= j + 1 ? c === 1 : c === 0)));
      const mR = pr ? (pr.law === 'fixed' ? [pr.a, pr.a] : pr.law === 'uniform' ? [pr.a, pr.b] : [Math.max(1e-6, pr.a - pr.b), pr.a + pr.b]) : null;
      const m = pr ? (pr.law === 'uniform' ? (pr.a + pr.b) / 2 : pr.a) : inside(s, j);
      const wR = o.plxPrior ? [Math.max(1e-6, o.plxPrior.mean - o.plxPrior.sigma), o.plxPrior.mean + o.plxPrior.sigma] : null, w = o.plxPrior ? o.plxPrior.mean : s.plx;
      const speed = (w_) => Math.hypot(Vm / w_ * 4.740470, vz), esc = (m_, w_) => VESC * Math.sqrt(m_ * w_ / Rm);
      const B = (m_, w_) => (speed(w_) / esc(m_, w_)) ** 2;
      const Bs = [].concat(...(mR || [m]).map((m_) => (wR || [w]).map((w_) => B(m_, w_)))), lo = Math.min(...Bs), hi = Math.max(...Bs);
      // the verdict: the speed against the escape speed at the projected separation (Pearce et al. 2015)
      // one sentence: the verdict, the speed and the escape speed, and where the mass and the distance of it come from
      const who = nc > 1 ? `Companion ${j + 1} ` : '', sky = withRV ? '' : ' on the sky';
      const from = !pr && !o.plxPrior ? ', with the mass and distance of the quick fit' : !pr ? ', with the mass of the quick fit' : !o.plxPrior ? ', with the distance of the quick fit' : '';
      const escS = `the escape speed at its projected separation, ${n1(esc(m, w))} km/s${from}`;
      // below the escape speed it is bound only near the sky plane: 'probably' only when no unbound orbit fits too
      const verdict = lo > 1 ? 'unbound' : hi < 0.8 ? (QF.solutions.some((x) => x.s.orbits[j].e >= 1) ? 'may be bound' : 'probably bound') : 'at the limit of escape';
      const head = who ? `${who}${verdict === 'may be bound' ? '' : 'is '}${verdict}` : verdict[0].toUpperCase() + verdict.slice(1);
      const text = lo > 1 || hi < 0.8 ? `${head}, moving at ${n1(speed(w))} km/s${sky}, ${lo > 1 ? 'above' : 'below'} ${escS}.`
        : `${head}, moving${sky} at about ${escS}.`;
      // bound and unbound solutions of the quick fit: what the bound one needs (a parallax, a mass, out of their priors
      // or not), and the radial velocity that would tell them apart when none is measured
      const sols = QF.solutions.map((x) => x.s), b = sols.find((x) => x.orbits[j].e < 1), u = sols.find((x) => x.orbits[j].e >= 1);
      let diff = '';
      if (b && u) {
        const rel = (x, y) => Math.abs(Math.log(x / y)), mb = inside(b, j), mu = inside(u, j), have = [], val = [[], []];
        const outW = (v) => o.plxPrior && Math.abs(v - o.plxPrior.mean) > 3 * o.plxPrior.sigma;
        const outM = (v) => pr && (pr.law === 'uniform' ? v < pr.a || v > pr.b : pr.law === 'fixed' ? Math.abs(v / pr.a - 1) > 1e-3 : Math.abs(v - pr.a) > 3 * pr.b);
        let outB = false, outU = false;
        if (rel(b.plx, u.plx) > 0.05) { have.push('a parallax of'); val[0].push(`${n1(b.plx)} mas`); val[1].push(`${n1(u.plx)} mas`); outB = outB || outW(b.plx); outU = outU || outW(u.plx); }
        if (rel(mb, mu) > 0.1) { have.push(nc > 1 ? 'a mass inside its orbit of' : 'a total mass of'); val[0].push(`${n1(mb)} Msun`); val[1].push(`${n1(mu)} Msun`); outB = outB || outM(mb); outU = outU || outM(mu); }
        const and = (x) => x.join(' and ');
        if (have.length) diff += ` The best bound orbit needs ${and(have.map((h, i) => `${h} ${val[0][i]}`))}${outB ? ', out of the priors,' : ''} against ${and(val[1])}${outU ? ', out of the priors,' : ''} for the best unbound one.`;
        const vb = Math.abs(losOf(b, j, t).vz), vu = Math.abs(losOf(u, j, t).vz);
        if (!withRV && Math.abs(vb - vu) > 1) diff += ` A relative radial velocity would tell them apart, about ${n1(vb)} km/s if bound against ${n1(vu)} km/s if unbound.`;
      }
      html += `<p class="msg">${ICON('info')}<span>${text}${diff}</span></p>`;
    }
    return html;
  }
  // the window: one table for all the solutions, with only the elements that tell them apart (mirrors included), the
  // χ² always, why each comes after the first, and a small curve of each
  const SUBS = '₀₁₂₃₄₅';
  function openSols() {
    const list = QF.solutions, J = OracleQuickFit.MJUP_PER_MSUN, nc = QF.best.orbits.length;
    const ang = (x, y) => Math.abs(((x - y) % 360 + 540) % 360 - 180), rel = (x, y, t) => Math.abs(Math.log(x / y)) < t;
    const units = readOrbits().map((o) => o.unit || 'Mjup');
    const sub = (j) => (nc > 1 ? SUBS[j + 1] : '');
    const cols = [];
    for (let j = 0; j < nc; j++) {
      const o = (x) => x.orbits[j];
      // an orbit unbound in one of the solutions: its periastron distance, P having no meaning there
      const unb = list.some((x) => x.s.orbits[j].e >= 1);
      cols.push(unb ? { k: `q${sub(j)}`, u: 'au', v: (x) => o(x).q, same: (a, b) => rel(a, b, 0.01), f: sig } : { k: `P${sub(j)}`, u: 'days', v: (x) => o(x).P, same: (a, b) => rel(a, b, 0.01), f: sig },
        { k: `e${sub(j)}`, u: '', v: (x) => o(x).e, same: (a, b) => Math.abs(a - b) < 0.02, f: (v) => n2(v, 2) },
        { k: `i${sub(j)}`, u: '°', v: (x) => o(x).i, same: (a, b) => ang(a, b) < 2, f: (v) => Math.round(v) },
        { k: `Ω${sub(j)}`, u: '°', v: (x) => o(x).W, same: (a, b) => ang(a, b) < 2, f: (v) => Math.round(v), mir: true },
        { k: `ω${sub(j)}`, u: '°', v: (x) => o(x).w, same: (a, b) => ang(a, b) < 2, f: (v) => Math.round(v), mir: true });
    }
    // relative data of one orbit alone: m0 holds the total mass
    cols.push({ k: QF.freeM0 || QF.starOnly ? 'm₀' : 'm₀ + m₁', u: 'Msun', v: (x) => (QF.freeM0 || QF.starOnly ? x.m0 : x.m0 + x.orbits[0].m), same: (a, b) => rel(a, b, 0.03), f: sig });
    if (QF.freeM0 || QF.starOnly) {
      for (let j = 0; j < nc; j++) cols.push({ k: `m${sub(j)}`, u: units[j], v: (x) => x.orbits[j].m * (units[j] === 'Mjup' ? J : 1), same: (a, b) => rel(a, b, 0.03), f: sig });
    }
    const rows = [].concat(...list.map((x) => (x.mirror ? [x.s, x.mirror] : [x.s])));
    const shown = cols.filter((q) => rows.some((x) => !q.same(q.v(x), q.v(rows[0]))));
    const head = [['', '']].concat(shown.map((q) => [q.k, q.u]), [['χ²', '']]);
    const priors = readPriors(), PNAME = { m0: 'the central mass', total: 'the total mass', custom: 'a sum of masses' };
    const pname = (q) => PNAME[q.target] || `the mass of companion ${q.target.slice(1)}`;
    const pdesc = (q) => `${pname(q)} (${q.law === 'uniform' ? `${q.p1} to ${q.p2}` : q.law === 'fixed' ? q.p1 : `${q.p1} ± ${q.p2}`} ${q.unit})`;
    const first = list[0].s;
    // why a solution comes after the first, in the order of the quick fit: the priors on the masses, then the χ² with
    // the prior in e (the rate of the unbound orbits included), then among those within 9 of the best, the bound
    // before the unbound, the companions no brighter than they weigh, the lightest
    const unb = (s) => s.orbits.some((o) => o.e >= 1);
    const remark = (x, k) => {
      const s = x.s, out = [];
      if (x.broken.length) out.push(`Out of the prior on ${x.broken.filter((j) => priors[j]).map((j) => pdesc(priors[j])).join(' and on ')}.`);
      else if (k > 0) {
        const away = unb(s) && !unb(first);
        if (s.chi2e - first.chi2e >= 9) out.push(s.chi2data - first.chi2data >= 9 ? 'Fits less well.'
          : away ? 'Unbound, weighed down by the prior of the unbound orbits.' : 'Weighed down by the prior in <em>e</em>.');
        else if (away) out.push('Unbound, after the bound orbits that fit about as well.');
        else if (s.bright > first.bright) out.push('A companion brighter than it weighs.');
        else if (s.mass > first.mass * 1.001) out.push(`Heavier, ${sig(s.mass)} Msun in all against ${sig(first.mass)} Msun, which the data cannot tell apart.`);
      }
      const turns = s.orbits.map((o, j) => first.orbits[j].P / o.P), j = turns.findIndex((r) => r > 1.5);   // NaN when unbound: no turns
      if (j >= 0) out.push(`It makes about ${Math.round(turns[j])} turns while the first one makes one${nc > 1 ? ` (companion ${j + 1})` : ''}, which the dates of the data cannot rule out.`);
      return out.join(' ');
    };
    const mirK = list.findIndex((x) => x.mirror);                     // the mirror said once, on its first row
    // the small curves show the companion whose orbit differs most between the solutions
    const differ = (j) => Math.max(...list.map((x) => Math.abs(Math.log(x.s.orbits[j].tau / first.orbits[j].tau)) + Math.abs(x.s.orbits[j].e - first.orbits[j].e) + ang(x.s.orbits[j].i, first.orbits[j].i) / 90));
    const kSpark = Array.from({ length: nc }, (_, j) => j).reduce((a, j) => (differ(j) > differ(a) ? j : a), 0);
    const now = QF.pick.k + (QF.pick.mirror ? "'" : '');
    const pick = (v) => `<input type="radio" name="sol" value="${v}"${now === v ? ' checked' : ''}>`;
    // the small curves, only when they tell the solutions apart: an orbit and its mirror give the same positions on
    // the sky, and curves closer than 10 % of their extent would look the same. All on the same scale. On the sky, the
    // shapes are compared (how far each goes from the nearest point of the first); against time, the dates.
    const curves = list.length > 1 ? list.map((x) => curve(x.s, kSpark)) : null;
    let box = null;
    if (curves) {
      const sky = curves[0].sky, gap = (p, q) => (sky ? Math.hypot(p[0] - q[0], p[1] - q[1]) : Math.abs(p[1] - q[1]));
      const every = curves.flatMap((c) => c.line.concat(c.pts, c.dash || [], sky ? [[0, 0]] : []));
      const xs = every.map((q) => q[0]), ys = every.map((q) => q[1]);
      box = [Math.min(...xs), Math.max(...xs), Math.min(...ys), Math.max(...ys)];
      const extent = sky ? Math.hypot(box[1] - box[0], box[3] - box[2]) : box[3] - box[2];
      const whole = (c) => c.line.concat(c.dash || []), ref = whole(curves[0]);
      const apart = Math.max(...curves.map((c) => (sky ? Math.max(...whole(c).map((q) => Math.min(...ref.map((r) => gap(q, r)))))
        : Math.max(...c.line.map((q, j) => gap(q, curves[0].line[j]))))));
      if (!(apart > 0.1 * extent)) box = null;
    }
    $('sols').innerHTML = `<table class="stab"><thead><tr>${head.map(([k, u]) => `<th>${k}<span class="u">${u || '&nbsp;'}</span></th>`).join('')}${box ? '<th class="cv"></th>' : ''}</tr></thead>`
      + list.map((x, k) => {
        const why = remark(x, k);
        return `<tbody>
          <tr class="main" data-v="${k}"><td class="r">${pick(String(k))}</td>${shown.map((q) => `<td>${q.f(q.v(x.s))}</td>`).join('')}<td>${n2(x.s.chi2data, 1)}</td>${box ? `<td class="cv"${x.mirror ? ' rowspan="2"' : ''}>${draw(curves[k], box)}</td>` : ''}</tr>
          ${x.mirror ? `<tr class="mir" data-v="${k}'"><td class="r">${pick(k + "'")}</td>${shown.map((q) => `<td>${q.mir ? q.f(q.v(x.mirror)) : ''}</td>`).join('')}<td class="rest">${k === mirK ? 'Mirror, the rest the same' : ''}</td></tr>` : ''}
          ${why ? `<tr class="why"><td></td><td colspan="${head.length - (box ? 0 : 1)}">${why}</td></tr>` : ''}
        </tbody>`;
      }).join('') + '</table>';
    $('sols').querySelectorAll('tr[data-v]').forEach((tr) => tr.addEventListener('click', () => { tr.querySelector('input').checked = true; }));
    $('sol-lead').textContent = (QF.mirrored ? `${list.length > 1 ? 'Each comes' : 'The orbit comes'} with its mirror, Ω and ω turned by 180°, the same on the sky with opposite radial velocities. ` : '')
      + 'The run starts from the one you choose' + (QF.mirrored ? ' and writes both mirrors in its results.' : '.');
    $('sol-note').innerHTML = box ? curves[0].note : '';
    $('sol-dialog').showModal();
  }
  // the small curve of a solution, for companion k: its own data when it has some (relative astrometry: its orbit on
  // the sky over one period; relative velocities), else the motion of the central body (its velocities; for Gaia, the
  // central body on the sky around the center of mass, with the transits placed along their scan, as in the plot)
  function curve(sol, k) {
    const d = gather(), M = OracleQuickFit.model, sys = M.system(sol.m0, sol.orbits);
    const who = sol.orbits.length > 1 ? `companion ${k + 1}` : 'the companion';
    let line, pts = [], sky = false, dash = null, note, body = -1, origin = null;   // [x, y] pairs; the body drawn (-1 central)
    const S = OracleDataPlot.STAR;
    const astro = d.astro.filter((x) => x.k === k + 1), rel = d.rvRel.filter((x) => x.k === k + 1);
    // one period on the sky, solid over the dates of the data and dashed over the rest
    // an unbound orbit (P NaN): a quarter of the time of the data on each side, dashed
    const turn = (at, a, b, P) => { line = Array.from({ length: 241 }, (_, j) => at(a + (b - a) * j / 240));
      if (!(P > 0)) { const m = 0.25 * (b - a); dash = [a - m, b].map((u) => Array.from({ length: 81 }, (_, j) => at(u + m * j / 80))); }
      else if (b - a < P) dash = Array.from({ length: 241 }, (_, j) => at(b + (a + P - b) * j / 240)); };
    const swatch = () => OracleDataPlot.swatch(body);
    // against time, as in the plot: solid between the first and the last measurement, dashed 15 % beyond on each side
    const vs = (f, rs) => { const a = Math.min(...rs.map((x) => x.t)), b = Math.max(...rs.map((x) => x.t)), m = 0.15 * ((b - a) || 100);
      const piece = (u, w, n) => Array.from({ length: n + 1 }, (_, j) => { const t = u + (w - u) * j / n; return [t, f(t)]; });
      line = piece(a, b, 200); dash = [piece(a - m, a, 40), piece(b, b + m, 40)]; };
    if (astro.length) {
      sky = true; body = k; origin = 'star';
      const g = astro.map((x) => x.t);
      turn((t) => { const [x, y] = M.relPos(sys, k, t); return [-sol.plx * y, sol.plx * x]; }, Math.min(...g), Math.max(...g), sol.orbits[k].P);
      pts = astro.map((x) => [-x.y, x.x]);
      note = `The curves, the ${sol.orbits[k].e < 1 ? 'orbit' : 'path'} of ${who} (${swatch()}) around the central body (${S}), as in the plot.`;
    } else if (rel.length) {
      body = k; vs((t) => M.relRV(sys, k, t), rel); pts = rel.map((x) => [x.t, x.v]);
      note = `The curves, the radial velocity of ${who} (${swatch()}) relative to the central body, as in the plot.`;
    } else if (d.rvStar.length) {
      vs((t) => M.starRV(sys, sol.V0, t), d.rvStar); pts = d.rvStar.map((x) => [x.t, x.v]);
      note = `The curves, the radial velocity of the central body (${S}), as in the plot.`;
    } else {
      sky = true; origin = 'com';
      const at = (t) => { const [x, y] = M.starPos(sys, t); return [-sol.plx * y, sol.plx * x]; };   // east to the left
      const g = d.gaia.map((x) => x.t), a = Math.min(...g), b = Math.max(...g);
      if (sol.orbits.length === 1) turn(at, a, b, sol.orbits[0].P);
      else { const m = 0.15 * (b - a); line = Array.from({ length: 241 }, (_, j) => at(a + (b - a) * j / 240)); dash = [a - m, b].map((u) => Array.from({ length: 41 }, (_, j) => at(u + m * j / 40))); }
      pts = d.gaia.map((x) => { const [px, py] = at(x.t), q = x.w - M.gaiaW(sys, sol.g, QF.t0, x), sn = Math.sin(x.psi * Math.PI / 180), cs = Math.cos(x.psi * Math.PI / 180);
        return [px - q * sn, py + q * cs]; });
      note = `The curves, the central body (${S}) around the center of mass (+), as in the plot.`;
    }
    return { line, pts, sky, dash, note, body, origin };
  }
  // drawn with the conventions of the plots: the colour and the marker of the body, the curve solid then dashed, the
  // central body as a star, the center of mass as a +
  function draw({ line, pts, sky, dash, body, origin }, [x0, x1, y0, y1]) {
    const P = OracleDataPlot, c = P.colour(body), many = pts.length > 30;
    const r1 = (v) => Math.round(v * 10) / 10;
    // the sky keeps the same scale on both axes, in a box nearly square
    const [W, H] = sky ? [88, 72] : [112, 36];
    if (sky) { const kk = Math.max((x1 - x0) / W, (y1 - y0) / H) || 1, cx = (x0 + x1) / 2, cy = (y0 + y1) / 2; [x0, x1, y0, y1] = [cx - W / 2 * kk, cx + W / 2 * kk, cy - H / 2 * kk, cy + H / 2 * kk]; }
    const X = (v) => 4 + (v - x0) / ((x1 - x0) || 1) * W, Y = (v) => 4 + H - (v - y0) / ((y1 - y0) || 1) * H;
    const path = (l) => l.map(([x, y], j) => `${j ? 'L' : 'M'}${r1(X(x))} ${r1(Y(y))}`).join(' ');
    const o = origin === 'star' ? `<path d="${P.starPath(r1(X(0)), r1(Y(0)), 4.5, 1.2)}" fill="var(--star)"/>`
      : origin === 'com' ? `<path d="M${r1(X(0)) - 4} ${r1(Y(0))} h8 M${r1(X(0))} ${r1(Y(0)) - 4} v8" stroke="var(--ink)" stroke-width="1"/>` : '';
    const arcs = dash ? (Array.isArray(dash[0][0]) ? dash : [dash]) : [];
    return `<svg class="spark${sky ? ' sky' : ''}" viewBox="0 0 ${W + 8} ${H + 8}" aria-hidden="true">${o}`
      + arcs.map((a) => `<path d="${path(a)}" fill="none" stroke="${c}" stroke-width="1.5" stroke-dasharray="4 3" opacity=".35"/>`).join('')
      + `<path d="${path(line)}" fill="none" stroke="${c}" stroke-width="1.5" stroke-linejoin="round" opacity=".55"/>`
      + pts.map(([x, y]) => P.marker(body, r1(X(x)), r1(Y(y)), many ? 1.6 : 2.6)).join('') + '</svg>';
  }
  $('sol-dialog').addEventListener('close', () => {
    if ($('sol-dialog').returnValue !== 'use' || !QF) return;
    const v = document.querySelector('#sols input:checked'); if (!v) return;
    const k = parseInt(v.value, 10), mirror = v.value.endsWith("'");
    chosenSol = k || mirror ? solKey(QF.solutions[k], mirror) : null;
    pickSolution(); fillGuess(); fillOpts(); update();
    if ($('plot-dialog').open && plotted) showPlot(true);
  });
  $('sol-dialog').addEventListener('click', (e) => { if (e.target === $('sol-dialog')) $('sol-dialog').close('cancel'); });

  // the orbits of the fit in the table of the first guess (rounded: only a first guess)
  function fillGuess() {
    if (QF) {
      const J = OracleQuickFit.MJUP_PER_MSUN, done = new Set();
      // a value as the form shows it: the mass to 3 digits, q or a and e to 2 decimals, the angles and tp to the unit
      const shown = (k, x) => k === 'mass' ? +x.toPrecision(3) : k === 'a' || k === 'e' ? +x.toFixed(2) : k === 'tp' || k === 'i' ? Math.round(x) : k === 'Omega' || k === 'omega' ? Math.round(((x % 360) + 360) % 360) : x;
      QF.best.orbits.forEach((o, j) => {
        const set = (k, v, x = v) => {
          const cell = `${j}:${k}`, el = document.querySelector(`#orbits [data-orbit="${j}"][data-key="${k}"]`);
          autoCell[cell] = String(v); exactCell[cell] = x; done.add(cell);
          // a value given (or opened) that the fit finds too, as shown: the fit's. A parameter file of Prepare, opened
          // again, writes the values of its quick fit whole, which this one finds within the digits shown
          if (el && typedCells.has(cell) && (same(el.value, v) || same(el.value, x) || (num(el.value) !== null && same(shown(k, num(el.value)), v)))) { typedCells.delete(cell); saveTyped(); }
          if (el && !typedCells.has(cell)) el.value = v;
        };
        // the unit: Msun above 0.08 Msun (84 Mjup, above the brown dwarfs), else Mjup, unless chosen
        set('unit', (QF.freeM0 || QF.starOnly) && o.m >= 0.08 ? 'Msun' : 'Mjup');   // a companion the data do not weigh: light, Mjup
        const sel = document.querySelector(`#orbits select[data-orbit="${j}"]`), msun = sel && sel.value === 'Msun';
        // a mass the data do not weigh too, which the run needs: 1 Mjup, the central mass taking the rest of the total
        // shown rounded, written whole in the parameter file: the run starts from the orbit the quick fit found, not from
        // one a degree or a day away, which can be far from it in χ² (PZ Tel B, B43)
        const ang = (x) => +(((x % 360) + 360) % 360).toFixed(5);
        set('mass', sumOnly() ? 1 : msun ? +o.m.toPrecision(3) : +(o.m * J).toPrecision(3), sumOnly() ? 1 : msun ? +o.m.toPrecision(7) : +(o.m * J).toPrecision(7));
        const qa = univ() ? o.q : o.a;
        set('a', +qa.toFixed(2), +qa.toPrecision(8)); set('e', +o.e.toFixed(2), +o.e.toFixed(7)); set('i', Math.round(o.i), +o.i.toFixed(5));
        set('Omega', Math.round(o.W), ang(o.W)); set('omega', Math.round(o.w), ang(o.w)); set('tp', Math.round(o.tp), +o.tp.toFixed(4));
      });
      clearCells(done);                                                // what this fit no longer gives (a mass it cannot weigh)
      update();
    }
  }
  // the first guess of the offset and jitters from the quick fit, unless typed by hand: V0 is fitted; a jitter is the one that makes
  // the residuals agree with their error bars (maximum likelihood), or a tenth of the typical error bar when they already do
  const AUTO_OPTS = ['rvv0', 'rvjit0', 'gaiajit0'];
  const autoCell = {}, autoOpt = {}, exactCell = {};                   // exactCell: the same values, not rounded                                    // the last values of the quick fit, cell by cell
  function jitterOf(res, err) {
    return Math.max(OracleQuickFit.mlJitter(res, err), err.slice().sort((a, b) => a - b)[err.length >> 1] / 10);
  }
  function fillOpts() {
    const b = QF.best, M = OracleQuickFit.model, sys = M.system(b.m0, b.orbits), d = gather(), done = new Set();
    const set = (k, v) => {
      if (!Number.isFinite(v)) return;
      autoOpt[k] = String(v); done.add(k);
      if (opts.typed.includes(k) && same(opts[k], v)) opts.typed = opts.typed.filter((x) => x !== k);
      if (opts.typed.includes(k)) return;
      opts[k] = String(v);
      const el = form.querySelector(`input[data-opt="${k}"]`); if (el) el.value = opts[k];
    };
    const sig = (x) => +x.toPrecision(2);
    if (d.rvStar.length) {
      set('rvv0', +b.V0.toFixed(3));
      set('rvjit0', sig(jitterOf(d.rvStar.map((x) => x.v - M.starRV(sys, b.V0, x.t)), d.rvStar.map((x) => x.s))));
    }
    if (d.gaia.length) set('gaiajit0', sig(jitterOf(d.gaia.map((x) => x.w - M.gaiaW(sys, b.g, QF.t0, x)), d.gaia.map((x) => x.s))));
    clearOpts(done);
  }
  // the values of an earlier quick fit that the present one does not give (data removed, a fit that cannot run) are
  // emptied, those typed by hand stay; the rows hidden for now (orbitCache) forget them too
  function clearCells(keep = new Set()) {
    Object.keys(autoCell).forEach((cell) => {
      if (keep.has(cell)) return;
      const [j, k] = cell.split(':');
      delete autoCell[cell];
      if (k === 'unit' || typedCells.has(cell)) return;                 // the unit is a menu, it keeps its choice
      const el = document.querySelector(`#orbits [data-orbit="${j}"][data-key="${k}"]`);
      if (el) el.value = '';
      if (orbitCache[+j]) orbitCache[+j][k] = '';
    });
  }
  function clearOpts(keep = new Set()) {
    Object.keys(autoOpt).forEach((k) => {
      if (keep.has(k)) return;
      delete autoOpt[k];
      if (opts.typed.includes(k)) return;
      opts[k] = '';
      const el = form.querySelector(`input[data-opt="${k}"]`); if (el) el.value = '';
    });
  }
  // the box of the parameter file: a fixed width, for 52 characters of its font (its longest usual line,
  // reference_epoch = 57936.4  # MJD, middle of the data), its paddings, scroll bar and borders; measured once the
  // font is there, never at an update, so that the page does not move as the file changes (the note wraps)
  const PREVIEW_COLS = 52;
  function fitPreview() {
    const code = $('preview'), pre = code.parentElement, card = pre.closest('.card'), grid = code.closest('.two-col');
    if (!grid) return;
    const cs = getComputedStyle(code), cv = document.createElement('canvas').getContext('2d');
    cv.font = `${cs.fontStyle} ${cs.fontWeight} ${cs.fontSize} ${cs.fontFamily}`;
    const px = (el, ...k) => k.reduce((t, x) => t + (parseFloat(getComputedStyle(el)[x]) || 0), 0);
    const side = px(pre, 'paddingLeft', 'paddingRight') + (pre.offsetWidth - pre.clientWidth)
      + px(pre.parentElement, 'borderLeftWidth', 'borderRightWidth') + px(card, 'paddingLeft', 'paddingRight', 'borderLeftWidth', 'borderRightWidth');
    grid.style.setProperty('--pv-w', `${Math.ceil(cv.measureText('0'.repeat(PREVIEW_COLS)).width + side + 1)}px`);
  }
  fitPreview();
  if (document.fonts) document.fonts.ready.then(fitPreview);
  function forgetFit() { QF = null; clearCells(); clearOpts(); update(); }
  // the values not chosen by the user are gray: those put by the quick fit, and the defaults of the page, until typed over
  function markAuto() {
    document.querySelectorAll('#orbits [data-orbit="0"][data-key="mass"], #orbits [data-orbit="0"][data-key="unit"]').forEach((el) => {
      el.disabled = sumOnly(); el.title = sumOnly() ? 'The data weigh only the total mass.' : '';
    });
    document.querySelectorAll('#orbits [data-orbit]').forEach((el) => {
      const k = el.dataset.key, cell = `${el.dataset.orbit}:${k}`;
      const on = el.value !== '' && !typedCells.has(cell) && (cell in autoCell || k === 'unit');
      el.classList.toggle(k === 'unit' ? 'auto' : 'fit', on);          // a unit chosen by the page is a default: gray
    });
    form.querySelectorAll('input[type="text"][data-opt]').forEach((el) => el.classList.toggle('fit', el.value !== '' && !opts.typed.includes(el.dataset.opt)));
    // lapis: what comes from the data (the quick fit, the middle of the data); gray: the other defaults of the page
    const FROM_DATA = ['m0', 'plx', 'refepoch'];
    Object.keys(AUTO_FIELDS).forEach((id) => $(id).classList.toggle(FROM_DATA.includes(id) ? 'fit' : 'auto', $(id).value !== '' && !opts.typed.includes(id)));
    form.querySelectorAll('input[type="text"][value]:not([data-orbit]):not([data-opt]):not([data-d])').forEach((el) => {
      const def = el.id === 'emax' ? emaxDef() : el.defaultValue;       // with universal variables, e may exceed 1
      el.classList.toggle('auto', def !== '' && el.value.trim() === def);   // an empty default (a prior) is no default
    });
  }
  // fields filled by the page, unless typed: the reference epoch (middle of the data), the seed (drawn once), the run name
  const AUTO_FIELDS = {
    // the central mass: that of the quick fit, with which it found the orbits of the first guess (the center of a prior
    // could be far from it, the L-M then starting from an orbit that fits nothing, PZ Tel B), else the center of a prior
    // on it; when only the total mass is weighed, the field holds it
    m0: () => {
      if (QF && QF.best) return String(+(sumOnly() ? QF.best.m0 + QF.best.orbits[0].m : QF.best.m0).toPrecision(4));
      const q = readPriors().find((x) => x.target === (sumOnly() ? 'total' : 'm0')), f = q && q.unit === 'Mjup' ? 1 / OracleQuickFit.MJUP_PER_MSUN : 1, a = q && num(q.p1), b = q && num(q.p2);
      return q && a > 0 ? String(+((q.law === 'uniform' && b > a ? (a + b) / 2 : a) * f).toPrecision(4)) : '';
    },
    // the parallax with Gaia: the one of the quick fit
    plx: () => (QF && QF.fitPlx && QF.best && QF.best.plx > 0 ? String(+QF.best.plx.toPrecision(4)) : ''),
    refepoch: () => { const m = middle(); return m === null ? '' : fmt1(m); },
    seed: () => { if (!opts.seedDrawn) opts.seedDrawn = String(1 + Math.floor(Math.random() * 2e9)); return opts.seedDrawn; },
    output: () => 'fit_' + today(),
  };
  // a value is typed when it differs from what the page would put there (typed back to it, it is gray again)
  const computed = (el) => {
    if (el.dataset.orbit !== undefined) return autoCell[`${el.dataset.orbit}:${el.dataset.key}`];
    if (el.dataset.opt) return autoOpt[el.dataset.opt] ?? OPT_DEFAULTS[el.dataset.opt];
    return AUTO_FIELDS[el.id] ? AUTO_FIELDS[el.id]() : undefined;
  };
  // the same value: as written, or as a number (a parameter file may write 34.70 where the fit puts 34.7)
  const same = (a, b) => String(a).trim() === String(b).trim() || (num(String(a).trim()) !== null && num(String(a).trim()) === num(String(b).trim()));
  const isTyped = (el) => el.value.trim() !== '' && el.value.trim() !== computed(el);

  // the prior on the distance where the data need it (or where it is added), and what the run makes of it
  function distShow() {
    const c = distCase(), on = distOn(), m = measured(c);
    $('dist-prior').hidden = !on;
    orderPriors();
    // its menu, the same as that of the other priors
    const t = $('dist-target'), key = priorsKey();
    if (t.dataset.n !== key) { t.innerHTML = targetOpts(nMasses(), 'dist'); t.dataset.n = key; }
    if (!on) t.value = 'dist';                                          // shown again on the distance
    refreshTargets();
    $('plx-field').hidden = !m;
    $('plx-hint').textContent = `${c === 'gaia' ? 'Gaia measures it.' : c === 'relrvp' ? 'The positions and the relative velocities measure it.' : 'The positions and the prior on a mass fix it.'} The run fits it, from this first guess.`;
    const fixed = $('dlaw').value === 'fixed';
    $('dist-1-name').textContent = fixed ? 'Value' : 'Mean';
    $('dist-2-name').innerHTML = fixed ? '&nbsp;' : 'σ';
    $('dsig').disabled = fixed;
    if (!on) return;
    const what = c === 'rel'
      // why it is needed is said by the check above the parameter file (NEED.dist), not again here: only what each law does
      ? (fixed ? 'The distance only turns the positions into au, and the masses carry none of its uncertainty.'
        : 'The distance follows this law in the run, since the data add nothing to it, and its uncertainty reaches the masses.')
      : c === 'relmass' ? 'With the positions, the prior on a mass fixes the distance (the dynamical parallax). This prior adds an outer measurement of it.'
      : m ? `The data measure the distance. This prior adds an outer measurement of it${c === 'gaia' ? ', which must not come from Gaia itself, whose measurements are already in the fit' : ''}.`
      : 'The radial velocities do not depend on the distance, so this prior does not change the fit. It gives the distance of the results.';
    $('dist-hint').innerHTML = `${what.replace(/\.$/, '')} (<a href="docs/method.html#distance">the distance</a>).`;   // a link to the docs, as a reference
  }
  $('dist-target').addEventListener('change', (e) => {
    const v = e.target.value, n = nMasses();
    if (v === 'dist') return;
    // the row made from it takes its place among the others
    const inPlace = () => { const l = $('priors'), r = l.lastElementChild; l.insertBefore(r, l.children[distAt] || null); };
    if (isFlux(v)) { $('dprior').checked = false; e.target.value = 'dist'; addPrior({ target: v, law: 'fixed', p1: '', p2: '', unit: 'Msun' }); inPlace(); update(); scheduleFit(); return; }
    $('dprior').checked = false; e.target.value = 'dist';
    addPrior({ target: v, coefs: v === 'custom' ? Array.from({ length: n }, (_, j) => (j ? 0 : 1)).join(' ') : coefsOf(v, n), law: 'normal', p1: '', p2: '', unit: 'Msun' });
    inPlace(); update(); scheduleFit();
  });
  $('dist-del').addEventListener('click', () => { $('dprior').checked = false; update(); scheduleFit(); });

  let wasUniv = true;                                                  // the model before a change of the menu
  // the orbit model: elliptic elements are offered only while a parameter file asks for them
  function modelShow() {
    const ell = $('model').value === 'elliptic';
    $('model-hint').innerHTML = ell ? 'Elliptic elements, the former program, as the parameter file you opened asks, with <em>e</em> below 1 (<a href="docs/method.html#model">model</a>).'
      : 'The parameters in which the MCMC samples each orbit (<a href="docs/method.html#parametrisation">parametrization</a>).';
    renderPtyp(ell);
  }
  // the parametrisation of each orbit (P009): three menus per orbit, the angles, the scale and the direction (prograde,
  // or retrograde: the mirror, a prime on the name). A menu shows its default, the choice of the quick fit in lapis
  // (gray without one), until a choice by hand (black); the same as the default is the default again, and the empty
  // entry at the top goes back to it. Automatic (angles) leaves the orbit to the run, which chooses it at the start of
  // the MCMC: the default without a quick fit. The scale and the direction are for the polar angles only, and the
  // direction not for SEP (radial velocities alone do not tell a prograde orbit from a retrograde one): off otherwise.
  // ptypSel[j]: the parts chosen by hand ({ ang, scale, mir }, a part left out is the default)
  let ptypSel = [], ptypDrawn = '';
  const PTYP_ANG = [['auto', 'Automatic'], ['SD', 'SD'], ['SN', 'SN'], ['SEP', 'SEP'], ['Cart-σ', 'Cart-σ'], ['Cart-g', 'Cart-g'], ['former', 'Former']];
  const PTYP_SCALE = [['ln', 'ln a'], ['-EA', 'ln(a⋆ sin i)'], ['-ER', 'ln(a sin i)']];   // as in the docs: no suffix, -EA, -ER
  const PTYP_DIR = [['pro', 'Prograde'], ['retro', 'Retrograde']];
  const PTYP_POLAR = ['SD', 'SN', 'SEP'];
  const ptypSplit = (x) => { const m = /^(SD|SN|SEP)(′?)(-EA|-ER)?$/.exec(x || ''); return m ? { ang: m[1], mir: m[2] ? 'retro' : 'pro', scale: m[3] || 'ln' } : { ang: x || 'auto', mir: 'pro', scale: 'ln' }; };
  const ptypJoin = (ang, mir, scale) => (PTYP_POLAR.includes(ang) ? ang + (mir === 'retro' && ang !== 'SEP' ? '′' : '') + (scale === 'ln' ? '' : scale) : ang === 'auto' ? 'automatic' : ang);
  // a name from a parameter file, in the spelling of the menus (prime, sigma); null if unknown
  const ptypNorm = (x) => {
    const n = String(x).trim().replace(/'/g, '′').replace(/sigma/i, 'σ'), low = n.toLowerCase();
    if (low === 'former' || low === 'automatic') return low === 'automatic' ? 'auto' : 'former';
    const c = ['Cart-σ', 'Cart-g'].find((y) => y.toLowerCase() === low);
    if (c) return c;
    const m = /^(sd|sn|sep)(′?)(-ea|-er)?$/.exec(low);
    return m ? m[1].toUpperCase() + m[2] + (m[3] || '').toUpperCase() : null;
  };
  const ptypParts = (name) => { const p = ptypSplit(name); return PTYP_POLAR.includes(p.ang) ? p : { ang: p.ang }; };   // a name as parts by hand
  function ptypAuto() {                                                // the choice from the quick fit, for its solution shown
    return QF && QF.ptyp ? QF.ptyp.orbits.map((o) => o.name) : [];
  }
  // the parts of an orbit as shown: by hand, else the default (the quick fit, else Automatic)
  const ptypDefault = (auto) => ptypSplit(auto || '');
  function ptypNow(sel, auto) {
    const d = ptypDefault(auto), m = sel || {};
    return { ang: m.ang || d.ang, scale: m.scale || d.scale, mir: m.mir || d.mir };
  }
  // the names written, one per orbit ("automatic" for an orbit left to the run); null when the run chooses them all
  function ptypList(s) {
    const n = (s.orbits || []).length || nOrb(), auto = s.ptypAuto || [];
    const p = Array.from({ length: n }, (_, j) => { const x = ptypNow((s.ptyp || [])[j], auto[j]); return ptypJoin(x.ang, x.mir, x.scale); });
    return p.every((x) => x === 'automatic') ? null : p;
  }
  function renderPtyp(ell) {
    const n = nOrb(), auto = ptypAuto();
    $('ptyps-wrap').hidden = ell;
    const key = JSON.stringify([ell, n, auto, ptypSel.slice(0, n)]);
    if (key === ptypDrawn) return;
    ptypDrawn = key;
    // a menu: the empty entry (back to the default), then the values; the one shown selected, black if by hand
    const menu = (j, part, list, aria, on) => {
      if (!on) return `<select data-ptyp="${j}" data-part="${part}" class="auto" disabled aria-label="${aria} of orbit ${j + 1}"><option>—</option></select>`;
      const m = (ptypSel[j] || {})[part], v = ptypNow(ptypSel[j], auto[j])[part];
      const cls = m ? '' : auto[j] ? 'fit' : 'auto';
      return `<select data-ptyp="${j}" data-part="${part}" class="${cls}" aria-label="${aria} of orbit ${j + 1}"><option value=""></option>`
        + list.map(([x, l]) => `<option value="${x}"${x === v ? ' selected' : ''}>${l}</option>`).join('') + '</select>';
    };
    let html = '<tr><th></th><th>Angles</th><th>Scale</th><th>Direction</th></tr>';
    for (let j = 0; j < n; j++) {
      const now = ptypNow(ptypSel[j], auto[j]), polar = PTYP_POLAR.includes(now.ang);
      html += `<tr><td><span class="onum">${j + 1}</span></td><td>${menu(j, 'ang', PTYP_ANG, 'Angles', true)}</td>`
        + `<td>${menu(j, 'scale', PTYP_SCALE, 'Scale', polar)}</td><td>${menu(j, 'mir', PTYP_DIR, 'Direction', polar && now.ang !== 'SEP')}</td></tr>`;
    }
    $('ptyps').innerHTML = html;
  }
  $('ptyps').addEventListener('change', (e) => {
    const el = e.target.closest('[data-ptyp]');
    if (!el) return;
    const j = +el.dataset.ptyp, part = el.dataset.part, m = { ...(ptypSel[j] || {}) };
    // the empty entry, or the default chosen again: the default (lapis or gray)
    if (!el.value || el.value === ptypDefault(ptypAuto()[j])[part]) delete m[part]; else m[part] = el.value;
    ptypSel[j] = m;
    ptypDrawn = '';                                                    // drawn again, the empty entry not left selected
    update();
  });
  // an orbit added for a companion that the data do not show, and the last one removed (the data keep theirs)
  $('addorbit').addEventListener('click', () => { $('norb').value = String(Math.min(5, nOrb() + 1)); renderOrbits(); renderPriors(); update(); scheduleFit(); });
  $('orbits').addEventListener('click', (e) => {
    if (!e.target.closest('[data-del-orbit]')) return;
    $('norb').value = String(nOrb() - 1); renderOrbits(); renderPriors(); update(); scheduleFit();
  });

  // ---------- State ----------
  function readState() {
    const s = {};
    form.querySelectorAll('input[id], select[id], textarea[id]').forEach((el) => {
      if (el.closest('#orbits') || el.closest('#priors') || el.closest('#ptyps') || el.id === 'pick' || el.id === 'dist-target') return;
      s[el.id] = el.type === 'checkbox' ? el.checked : el.value.trim();
    });
    ['t_relastro', 't_starrv', 't_relrv', 't_gaia'].forEach((t) => { s[t] = hasFlag(t); });
    // format only when all the files of the type share it; each is read in its own otherwise
    s.files = order().map((key) => { const fs = goodFiles().filter((f) => f.type.key === key); return fs.length ? { key, fmt: fs.every((f) => f.type.fmt === fs[0].type.fmt) ? fs[0].type.fmt : undefined, names: fs.map((f) => f.name) } : null; }).filter(Boolean);   // the TOML in the order of the boxes
    s.opts = { ...opts };
    s.middle = middle();
    s.distcase = distCase();
    s.variables = univ() ? 'universal' : 'elliptic';
    s.orbits = readOrbits();
    s.priors = readPriors(); s.flux = readFlux();
    s.ptyp = ptypSel.slice(0, nOrb());
    s.ptypAuto = ptypAuto();
    s.expected = expected;
    return s;
  }
  function writeState(s) {
    Object.entries(s).forEach(([k, v]) => {
      const el = $(k);
      if (!el || el.closest('#orbits')) return;
      if (el.type === 'checkbox') el.checked = !!v; else if (typeof v === 'string') el.value = v;
    });
    opts = { ...OPT_DEFAULTS, ...(s.opts || {}) };
    expected = s.expected || [];
    ptypSel = (s.ptyp || []).map((x) => (typeof x === 'string' ? (x ? ptypParts(x) : {}) : x || {}));
    $('priors').innerHTML = '';
    (s.priors || []).forEach(addPrior);
    // the flux fractions, or their former place (beta, in the orbits): 0 is written for companion 1 only
    (s.flux || (s.orbits || []).map((o, j) => ({ target: 'b' + (j + 1), p1: String((o && o.beta) ?? '') })).filter((p) => p.p1 !== '' && (p.target === 'b1' || num(p.p1) !== 0)))
      .forEach((p) => addPrior({ p2: '', unit: 'Msun', ...p, law: p.law === 'normal' ? 'normal' : 'fixed' }));
    priorsN = priorsKey();
    wasUniv = univ();
    renderOrbits(s.orbits || []);
  }

  // the run name: the parameter file is <name>.toml and oracle run writes the results in the folder <name>
  const today = () => { const d = new Date(), z = (n) => String(n).padStart(2, '0'); return `${d.getFullYear()}-${z(d.getMonth() + 1)}-${z(d.getDate())}`; };
  const runName = () => $('output').value.trim() || AUTO_FIELDS.output();
  // what a run name may hold, as oracle serve takes it (serve.py, RUN): null when it is good
  function nameProblem(v) {
    if (!/^[A-Za-z0-9._-]+$/.test(v)) {
      const bad = [...new Set(v.replace(/[A-Za-z0-9._-]/g, ''))].map((ch) => (ch === ' ' ? 'spaces' : `“${ch}”`));
      return `The run name takes letters, digits, dots, dashes and underscores only, not ${andList(bad)}.`;
    }
    return /^\.+$/.test(v) ? 'The run name needs more than dots.' : null;
  }
  let toml = '', lastChecks = [];
  function update() {
    modelShow();
    if (nOrb() !== drawnN) renderOrbits();                              // the data give more or fewer companions
    if (priorsKey() !== priorsN) renderPriors();
    $('prange').hidden = univ();
    $('alabel').innerHTML = (univ() ? '<em>q</em>' : '<em>a</em>') + ' <span class="unit">au</span>';
    // the elements are defined once, in the model section of the docs (their units are in the table)
    $('orb-legend').innerHTML = 'Where the run starts from, in the elements of each orbit (<a href="docs/method.html#model">model</a>).';
    $('ehint').hidden = !univ();
    $('unbound').hidden = !(univ() && !(num($('emax').value) < 1));      // only when unbound orbits are allowed (e max ≥ 1)
    // e: never negative, and below 1 with elliptic elements, refused as it is typed (layout.js)
    [$('emin'), $('emax'), ...document.querySelectorAll('#orbits input[data-key="e"]')].forEach((el) => {
      el.setAttribute('data-nonneg', ''); if (univ()) el.removeAttribute('data-below'); else el.dataset.below = '1';
    });
    syncSum();
    Object.entries(AUTO_FIELDS).forEach(([id, f]) => {
      const el = $(id), v = f();
      // the same as the page would put, or for the central mass and the parallax the value of the quick fit within
      // the 4 digits shown (a parameter file of Prepare opened again, which writes them whole)
      const fitted = QF && QF.best && (id === 'm0' || (id === 'plx' && QF.fitPlx)), x = num(el.value);
      if (opts.typed.includes(id) && v !== '' && (same(el.value, v) || (fitted && x !== null && (same(+x.toPrecision(4), v) || (id === 'm0' && same(+x.toPrecision(4), +QF.best.m0.toPrecision(4))))))) opts.typed = opts.typed.filter((y) => y !== id);
      if (!opts.typed.includes(id) && document.activeElement !== el) el.value = v;
    });
    markAuto();
    refreshVisibility();
    distShow();
    const s = readState();
    toml = buildToml(s);
    $('preview').textContent = toml;
    lastChecks = check(s);
    $('checks').innerHTML = lastChecks.map(([c, m]) => `<p class="msg ${c}"><svg class="ic" viewBox="0 0 24 24" aria-hidden="true"><circle class="ring" cx="12" cy="12" r="10.6"/><use href="#i-${c === 'ok' ? 'valide' : c === 'warn' ? 'attention' : 'invalide'}"/></svg><span>${m}</span></p>`).join('');
    try { sessionStorage.setItem(STORE_KEY, JSON.stringify(s)); } catch (e) { /* private mode */ }
    launchState();
  }

  // ---------- Init ----------
  // The form lasts for the session only: it stays while moving between pages, and starts afresh once the browser
  // or the app is quit. The keys of the earlier versions, kept for good, are cleared.
  try { ['oracle-prepare-v1', 'oracle-prepare-files-v1', 'oracle-mode', 'oracle-seen'].forEach((k) => localStorage.removeItem(k)); } catch (e) { /* private mode */ }
  let saved = null;
  try { saved = JSON.parse(sessionStorage.getItem(STORE_KEY)); } catch (e) { saved = null; }
  renderOrbits([]);
  const defaults = readState();                                       // the form as written in the page, for Reset
  try { files = (JSON.parse(sessionStorage.getItem(FILES_KEY)) || []).map((f) => Object.assign(readFile(f.name, f.text), f.from ? { from: f.from } : {}, f.sel ? { sel: { ...SEL0(), ...f.sel } } : {})); } catch (e) { files = []; }
  if (saved) writeState(saved);
  renderFiles(); renderOrbits();
  if (files.length) scheduleFit();

  form.addEventListener('input', (e) => {
    const k = e.target.dataset.opt;                                   // an option inside the box of a data file
    if (k) opts[k] = e.target.type === 'checkbox' ? e.target.checked : e.target.value.trim();
    if (k === 'gaiajit' || k === 'rvjit') scheduleFit();
    const id = AUTO_OPTS.includes(k) ? k : AUTO_FIELDS[e.target.id] ? e.target.id : null;   // emptied or typed back: the page fills it again
    if (id) opts.typed = opts.typed.filter((x) => x !== id).concat(isTyped(e.target) ? [id] : []);
    const cell = e.target.closest('#orbits') ? `${e.target.dataset.orbit}:${e.target.dataset.key}` : null;
    if (cell) { if (isTyped(e.target)) typedCells.add(cell); else typedCells.delete(cell); saveTyped(); }
    if (['dist', 'dsig', 'plx', 'm0', 'pmin', 'pmax', 'emin', 'emax', 'flysig', 'flyeps'].includes(e.target.id) || e.target.closest('#priors')) scheduleFit();
    update();
  });
  // Enter in a field validates it, as leaving it does (the note, a text area, keeps Enter for a new line)
  form.addEventListener('keydown', (e) => {
    if (e.key === 'Enter' && e.target.tagName === 'INPUT' && e.target.type === 'text' && !e.isComposing) { e.preventDefault(); e.target.blur(); }
  });
  // a cell or a first guess left empty gets the quick fit back, when leaving it (not while typing a new number)
  form.addEventListener('focusout', (e) => {
    if (e.target.tagName !== 'INPUT' || e.target.value.trim() !== '') return;
    if (AUTO_FIELDS[e.target.id]) { update(); return; }
    const el = e.target;
    if (el.hasAttribute('value') && !el.closest('#orbits') && !el.dataset.opt && el.defaultValue !== '') {   // a field with a default: back to it
      el.value = el.id === 'emax' ? emaxDef() : el.defaultValue;
      el.dispatchEvent(new Event('input', { bubbles: true }));
      return;
    }
    if (!QF) return;
    if (e.target.closest('#orbits')) fillGuess();
    else if (AUTO_OPTS.includes(e.target.dataset.opt)) { fillOpts(); update(); }
    else if (AUTO_FIELDS[e.target.id]) update();
  });
  // switching the orbit model keeps the same orbits: a becomes q = a(1 − e), and back when e < 1
  $('model').addEventListener('change', () => {
    const toQ = univ();
    if (toQ === wasUniv) return;                                       // universal variables both: the same table
    wasUniv = toQ;
    // the default upper bound of e follows the model, unless it was changed
    if (toQ && $('emax').value.trim() === '0.99') $('emax').value = '0.9';
    if (!toQ && $('emax').value.trim() === '0.9') $('emax').value = '0.99';
    const rows = readOrbits().map((o) => {
      const a = num(o.a), e = num(o.e);
      if (a !== null && e !== null && (toQ || e < 1)) o.a = String(+(toQ ? a * (1 - e) : a / (1 - e)).toFixed(4));
      return o;
    });
    renderOrbits(rows);
  });
  form.addEventListener('change', (e) => {
    if (e.target.id === 'distunit' || e.target.id === 'dlaw' || e.target.closest('#priors')) scheduleFit();
    if (e.target.dataset.key === 'unit') {                            // the unit of a mass chosen by hand, or back to the one of the page
      const j = e.target.dataset.orbit, cell = `${j}:unit`, box = document.querySelector(`#orbits input[data-orbit="${j}"][data-key="mass"]`);
      if (typedCells.has(`${j}:mass`) && num(box.value) !== null) {   // a mass you typed keeps its value in the new unit
        const J = OracleQuickFit.MJUP_PER_MSUN; box.value = String(+(e.target.value === 'Msun' ? num(box.value) / J : num(box.value) * J).toPrecision(4));
      }
      if (autoCell[cell] === e.target.value) typedCells.delete(cell); else typedCells.add(cell);
      saveTyped(); fillGuess();
    }
    update();
  });
  $('form').addEventListener('submit', (e) => e.preventDefault());
  $('addprior').addEventListener('click', () => { if (freeTarget() === 'dist') { distAt = $('priors').children.length; toDistance(); return; } addPrior(); update(); });
  const drop = $('drop');
  $('pick').addEventListener('change', (e) => { addFiles(e.target.files); e.target.value = ''; });
  ['dragenter', 'dragover'].forEach((t) => drop.addEventListener(t, (e) => { e.preventDefault(); drop.classList.add('over'); }));
  ['dragleave', 'drop'].forEach((t) => drop.addEventListener(t, () => drop.classList.remove('over')));
  drop.addEventListener('drop', (e) => { e.preventDefault(); addFiles(e.dataTransfer.files); });
  drop.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); pickData(); } });
  drop.addEventListener('click', (e) => { if (Oracle.served && e.target !== $('pick')) { e.preventDefault(); e.stopImmediatePropagation(); pickData(); } }, true);
  window.__addTexts = (pairs) => { pairs.forEach(([n, t]) => files.push(readFile(n, t))); filesChanged(); };   // for tests
  window.__QF = () => QF && { weigh: QF.weigh, m0: QF.best.m0, m: QF.best.orbits.map((o) => o.m), plx: QF.best.plx, chi2: QF.best.chi2data,
    orbits: QF.best.orbits.map((o) => ({ q: o.q, e: o.e, P: o.P, i: o.i, W: o.W, w: o.w, tp: o.tp })), n: QF.solutions.length };                  // for tests
  window.__openPaths = async (paths) => addFiles(await Promise.all(paths.map((p) => Oracle.readPath(p))));   // for tests, with oracle serve

  // ---------- Open a parameter file ----------
  // The form is filled from it, as typed by hand (black). The data files it names cannot be read by the page by
  // itself: they are listed as expected until dropped (or dropped with it). The run name gets _2 (or the next number),
  // the seed stays the same, so that running it again repeats the run.
  $('load').addEventListener('click', pickToml);
  $('pick-toml').addEventListener('change', (e) => { const f = e.target.files[0]; e.target.value = ''; if (f) addFiles([f]); });
  $('reseed').addEventListener('click', () => { opts.seedDrawn = ''; opts.typed = opts.typed.filter((x) => x !== 'seed'); update(); });
  const nextName = (stem) => { const m = stem.match(/^(.*)_(\d+)$/); return m ? `${m[1]}_${+m[2] + 1}` : `${stem}_2`; };
  async function openToml(file, given = []) {                       // given: the names of the files that come with it
    const say = (cls, icon, m) => { $('open-note').innerHTML = `<p class="msg ${cls}">${ICON(icon)}<span>${m}</span></p>`; };
    let c;
    try { c = OracleToml.parse(await file.text()); }
    catch (e) { say('err', 'invalide', `${esc(file.name)} cannot be read, ${esc(e.message)}.`); return; }
    const str = (v) => (v === undefined || v === null ? '' : String(v));
    // fit or simulation: told by the file itself, and its tab is shown
    if (!c.fit && c.simulation) { say('warn', 'attention', `${esc(file.name)} is a simulation. Opening simulations comes with the simulation sheet.`); return; }
    if (!c.fit && !c.orbits && !c.data) { say('err', 'invalide', `${esc(file.name)} is not a parameter file of Oracle (no [fit] section).`); return; }
    // a parameter file read: the form starts again from it, with the data files given with it (data files alone are added)
    QF = null; resetAll();
    const tab = document.querySelector('#mode .tab[data-mode="fit"]');
    if (tab && !tab.classList.contains('on')) tab.click();
    const notes = [];
    const fit = c.fit || {}, sys = c.system || {}, rg = c.ranges || {}, data = c.data || {};
    const universal = fit.variables === 'universal';
    // elliptic elements when the file asks for them (or says nothing, as oracle run reads it), else universal variables
    const s = { ...defaults, opts: { ...OPT_DEFAULTS }, orbits: [], priors: [] };
    if (fit.method !== undefined) s.method = str(fit.method);
    s.model = universal ? 'auto' : 'elliptic';
    // the parametrisation of each orbit: a list of names, or "former" for all; "automatic" leaves the choice to the page
    const pz = fit.parametrisation, nf = Array.isArray(c.orbits) ? c.orbits.length : c.orbits && typeof c.orbits === 'object' ? Object.keys(c.orbits).length : 0;
    s.ptyp = (Array.isArray(pz) ? pz.slice(0, 5).map((x) => ptypNorm(x) || '') : pz === 'former' ? Array(Math.max(1, Math.min(5, nf))).fill('former') : []).map((x) => (x ? ptypParts(x) : {}));
    if (Array.isArray(pz) && pz.some((x) => !ptypNorm(x))) notes.push('an unknown parametrization was left to the quick fit');
    s.refepoch = str(fit.reference_epoch); s.precision = str(fit.precision ?? defaults.precision);
    s.threads = str(fit.threads ?? defaults.threads); s.dumpfreq = str(fit.dump_every ?? defaults.dumpfreq);
    s.models = str(fit.models ?? defaults.models);
    const pu = (c.priors || {}).unbound || {};                         // the prior of the unbound orbits
    s.flyeps = str(pu.rate ?? defaults.flyeps); s.flysig = str(pu.dispersion ?? defaults.flysig);
    s.seed = str(fit.seed); s.note = str(fit.note);
    // the run name: that of the file, X.toml; for the parameters.toml of a run, that of its folder, when known (an example: its name)
    const fpath = file.path || file.webkitRelativePath || (file.dir ? file.dir + '/' + file.name : ''), fdir = fpath.includes('/') ? dirOf(fpath).split('/').pop() : '';
    const stem = file.name === 'parameters.toml' ? fdir : file.name.replace(/\.toml$/i, '');
    s.output = stem ? nextName(stem) : '';
    const pd = (c.priors || {}).distance;
    if (pd) {                                                        // the prior on the distance
      s.dprior = true; distAt = 0; s.dlaw = pd.law === 'fixed' ? 'fixed' : 'normal'; s.distunit = pd.unit === 'mas' ? 'mas' : 'pc';
      s.dist = str(pd.law === 'fixed' ? pd.value : pd.mean); s.dsig = pd.law === 'fixed' ? '' : str(pd.sigma);
    } else if (sys.distance) {                                       // its former place: a prior, or with Gaia a first guess
      const v = +sys.distance.value, mas = sys.distance.unit === 'mas';
      s.dist = str(sys.distance.value); s.distunit = mas ? 'mas' : 'pc'; s.dsig = str(sys.distance.uncertainty);
      s.dlaw = sys.distance.uncertainty !== undefined ? 'normal' : 'fixed'; s.dprior = sys.distance.uncertainty !== undefined;
      if (v > 0) s.plx = str(mas ? v : +(1000 / v).toPrecision(6));
    }
    if (sys.parallax !== undefined) s.plx = str(sys.parallax);       // the first guess of a measured parallax
    if (sys.central_mass) s.m0 = str(sys.central_mass.unit === 'Mjup' ? +(sys.central_mass.value / OracleQuickFit.MJUP_PER_MSUN).toPrecision(6) : sys.central_mass.value);
    const range = (r, lo, hi) => { if (Array.isArray(r) && r.length === 2) { s[lo] = str(r[0]); s[hi] = str(r[1]); } };
    range(rg.period, 'pmin', 'pmax'); range(universal ? rg.q || rg.a : rg.a, 'amin', 'amax'); range(rg.e, 'emin', 'emax');
    // [orbits.1], [orbits.2]... in their order, or the former list [[orbits]]
    const orbits = Array.isArray(c.orbits) ? c.orbits : c.orbits && typeof c.orbits === 'object'
      ? Object.keys(c.orbits).filter((k) => /^\d+$/.test(k)).sort((a, b) => a - b).map((k) => c.orbits[k]) : [];
    if (orbits.length > 5) notes.push('only the first 5 orbits are kept');
    s.norb = orbits.length ? String(Math.min(5, orbits.length)) : '';   // at least as many orbits as the file gives
    s.orbits = orbits.slice(0, 5).map((o) => {
      o = o && typeof o === 'object' ? o : {};
      const m = o.mass || {}, mass = m.value === undefined ? '' : m.value, unit = m.unit === 'Msun' ? 'Msun' : 'Mjup';
      const size = universal ? (o.q ?? (o.a !== undefined && o.e !== undefined ? +(o.a * (1 - o.e)).toFixed(6) : o.a)) : o.a;   // the table holds q in universal variables
      return { mass: str(mass), unit, a: str(size), e: str(o.e), i: str(o.i), Omega: str(o.Omega), omega: str(o.omega), tp: str(o.tp) };
    });
    const pri = c.priors && Array.isArray(c.priors.mass) ? c.priors.mass : [];
    s.priors = pri.map((p) => ({ coefs: [].concat(p.coefficients || []).map(Number).join(' '), law: PRIOR_LAWS.some(([v]) => v === p.law) ? p.law : 'normal', unit: p.unit === 'Mjup' ? 'Mjup' : 'Msun',
      p1: str(p.law === 'uniform' ? p.min : p.law === 'fixed' ? p.value : p.mean), p2: str(p.law === 'uniform' ? p.max : p.law === 'fixed' ? '' : p.sigma) }));
    // the coefficients of a prior give the number of masses too: a file without orbits still says how many companions
    const nCoef = Math.max(0, ...s.priors.map((p) => p.coefs.split(' ').filter(Boolean).length - 1));
    if (nCoef > (+s.norb || 0)) s.norb = String(Math.min(5, nCoef));
    // the flux fractions (Gaia), or their former place, beta in the orbits: 0 there for companion 1 only
    const pf = c.priors && Array.isArray(c.priors.flux) ? c.priors.flux : [];
    const fluxOk = pf.filter((p) => p && (p.source === undefined || p.source === 0) && Number.isInteger(p.body) && p.body >= 1 && p.body <= 5 && ['fixed', 'normal'].includes(p.law));
    if (fluxOk.length < pf.length) notes.push('a prior on a flux that Oracle does not read was left out');
    s.flux = pf.length ? fluxOk.map((p) => (p.law === 'normal' ? { target: 'b' + p.body, law: 'normal', p1: str(p.mean), p2: str(p.sigma) } : { target: 'b' + p.body, law: 'fixed', p1: str(p.value) }))
      : orbits.slice(0, 5).map((o, j) => ({ target: 'b' + (j + 1), law: 'fixed', p1: str(o && o.beta) })).filter((p) => p.p1 !== '' && (p.target === 'b1' || num(p.p1) !== 0));
    const rv = data.absolute_rv, ga = data.gaia;
    if (rv) { s.opts.rvv0 = str(rv.offset_guess); s.opts.rvjit = rv.jitter !== false; s.opts.rvjit0 = str(rv.jitter_guess); }
    if (ga) { s.opts.gaiajit = ga.jitter !== false; s.opts.gaiajit0 = str(ga.jitter_guess); }
    // what comes from the file is a choice: typed (black), not refilled by the quick fit
    s.opts.typed = ['rvv0', 'rvjit0', 'gaiajit0'].filter((k) => s.opts[k] !== '').concat(['refepoch', 'seed', 'output', 'm0', 'plx'].filter((k) => s[k] !== '' && s[k] !== undefined));
    s.opts.seedDrawn = '';
    typedCells.clear();
    s.orbits.forEach((o, j) => Object.entries(o).forEach(([k, v]) => { if (k !== 'unit' && v !== '') typedCells.add(`${j}:${k}`); if (k === 'mass' && v !== '') typedCells.add(`${j}:unit`); }));
    saveTyped();
    s.expected = Object.entries(data).filter(([, d]) => d && d.file).flatMap(([key, d]) => [].concat(d.file).map((n) => ({ key, name: String(n) })));
    const known = ['relative_astrometry', 'absolute_rv', 'relative_rv', 'gaia'], odd = Object.keys(data).filter((k) => !known.includes(k));
    if (odd.length) notes.push(`unknown data ${odd.map((k) => '[data.' + esc(k) + ']').join(', ')} left out`);
    files = files.filter((f) => f.type && s.expected.some((x) => x.key === f.type.key));   // the data of the types it expects stay, the others go
    saveFiles();
    writeState(s);
    const n = s.expected.filter((x) => !files.some((f) => f.type && f.type.key === x.key) && !given.includes(x.name.split('/').pop())).length;
    // the file shown from the folder of its system, as in Analyze: system/run/parameters.toml, system/my_fit.toml
    const shown = (() => {
      if (file.path) { const up = dirOf(sysOf(file)); return up && file.path.startsWith(up + '/') ? file.path.slice(up.length + 1) : file.path; }
      if (file.webkitRelativePath) return file.webkitRelativePath;
      return file.dir ? `${file.dir.split('/').pop()}/${file.name}` : file.name;
    })();
    say(notes.length ? 'warn' : 'ok', notes.length ? 'attention' : 'valide', `Opened ${esc(shown)}.${n ? ` Drop its data file${n > 1 ? 's' : ''} below.` : ''}${notes.length ? ' Note that ' + notes.join(', ') + '.' : ''}`);
  }

  // ---------- The folder of the run: its parameter file and a copy of the measurements it uses ----------
  // A file kept whole is copied as it is. Otherwise the copy holds it whole too, the lines of the measurements left out
  // written as comments (oracle run skips them), after two comments: what was left out, in words, then the same for
  // Prepare, which takes the file back from the copy alone when the run is opened again (fromCopy).
  function copyText(f) {
    const was = f.orig ? `# first named ${f.orig}\n` : '';         // a name made acceptable: the one it had
    if (!partial(f)) return was + f.text;
    const sel = f.sel, out = [], who = (k) => (k ? `companion ${k}` : 'the central body');
    if (sel.offK.length) out.push(andList(sel.offK.map(who)));
    if (sel.offIns.length) out.push(andList(sel.offIns.map((x) => x || 'the measurements without instrument')));
    if (sel.from !== '' || sel.to !== '') out.push(`the dates out of MJD ${sel.from || fmt1(f.span[0])} to ${sel.to || fmt1(f.span[1])}`);
    const pts = f.rows.filter((r) => sel.offPts.includes(r.no) && !byChoice(f, r));
    if (pts.length) out.push(`the measurement${pts.length > 1 ? 's' : ''} of MJD ${andList(pts.map((r) => fmt1(r.mjd)))} (left out in the plot)`);
    const gone = new Set(f.rows.filter((r) => isOut(f, r)).map((r) => r.no));
    const day = new Date().toISOString().slice(0, 10);
    return was + `# ${kept(f).length} of ${f.rows.length} measurements kept, without ${andList(out)}, their lines commented out (Prepare, ${day})\n`
      + `# oracle-keep ${JSON.stringify({ ...(f.orig ? { name: f.orig } : {}), sel })}\n`
      + String(f.text).replace(/^\uFEFF/, '').split(/\r?\n/).map((l, k) => (gone.has(k + 1) ? '# ' + l : l)).join('\n');
  }
  const runFiles = () => goodFiles().map((f) => ({ name: f.name, text: copyText(f) }));
  // a zip of the folder of the run, its files stored as they are (no compression: small texts)
  function zip(entries) {
    const enc = new TextEncoder(), crcT = Array.from({ length: 256 }, (_, n) => { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1; return c >>> 0; });
    const crc = (b) => { let c = 0xFFFFFFFF; for (const x of b) c = crcT[(c ^ x) & 255] ^ (c >>> 8); return (c ^ 0xFFFFFFFF) >>> 0; };
    const d = new Date(), time = (d.getHours() << 11) | (d.getMinutes() << 5) | (d.getSeconds() >> 1), date = ((d.getFullYear() - 1980) << 9) | ((d.getMonth() + 1) << 5) | d.getDate();
    const parts = [], dir = []; let off = 0;
    const head = (n) => { const b = new DataView(new ArrayBuffer(n)); return b; };
    for (const e of entries) {
      const name = enc.encode(e.name), data = enc.encode(e.text), c = crc(data);
      const h = head(30); [[0, 0x04034b50, 4], [4, 20, 2], [6, 0x0800, 2], [8, 0, 2], [10, time, 2], [12, date, 2], [14, c, 4], [18, data.length, 4], [22, data.length, 4], [26, name.length, 2], [28, 0, 2]]
        .forEach(([o, v, n]) => (n === 4 ? h.setUint32(o, v, true) : h.setUint16(o, v, true)));
      const g = head(46); [[0, 0x02014b50, 4], [4, 20, 2], [6, 20, 2], [8, 0x0800, 2], [10, 0, 2], [12, time, 2], [14, date, 2], [16, c, 4], [20, data.length, 4], [24, data.length, 4], [28, name.length, 2], [30, 0, 2], [32, 0, 2], [34, 0, 2], [36, 0, 2], [38, 0, 4], [42, off, 4]]
        .forEach(([o, v, n]) => (n === 4 ? g.setUint32(o, v, true) : g.setUint16(o, v, true)));
      parts.push(h, name, data); dir.push(g, name);
      off += 30 + name.length + data.length;
    }
    const size = dir.reduce((n, x) => n + x.byteLength, 0), end = head(22);
    [[0, 0x06054b50, 4], [8, entries.length, 2], [10, entries.length, 2], [12, size, 4], [16, off, 4]].forEach(([o, v, n]) => (n === 4 ? end.setUint32(o, v, true) : end.setUint16(o, v, true)));
    return new Blob([...parts, ...dir, end], { type: 'application/zip' });
  }
  function save(blob, name) {
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob); a.download = name;
    document.body.append(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }
  function download() {
    const blob = new Blob([toml], { type: 'application/toml' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob); a.download = runName() + '.toml';
    document.body.append(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }
  $('download').addEventListener('click', download);
  $('copy').addEventListener('click', async () => {
    const say = (k) => $('copy').querySelectorAll('span').forEach((x) => x.classList.toggle('on', x.dataset.k === k));   // all labels stacked: the width never changes
    try { await navigator.clipboard.writeText(toml); say('copied'); }
    catch (e) { say('failed'); }
    setTimeout(() => say('copy'), 1500);
  });

  // Reset: a pop-up asks first; the form goes back as at first only on "Reset"
  const dlg = $('reset-dialog');
  $('reset').addEventListener('click', () => dlg.showModal());
  // the action hangs on the click of its button (the form of the pop-up then closes it), not on the close event
  const resetAll = () => { chosenSol = null; files = []; saveFiles(); setDir(''); typedCells.clear(); saveTyped(); opts.typed = []; opts.seedDrawn = ''; writeState({ ...defaults, expected: [] }); $('open-note').innerHTML = ''; renderFiles(); renderOrbits([]); update(); };
  dlg.querySelector('button[value="reset"]').addEventListener('click', () => { resetAll(); scheduleFit(); });
  dlg.addEventListener('click', (e) => { if (e.target === dlg) dlg.close('cancel'); });   // a click outside the box cancels

  // Run: with oracle serve, the folder of the run is made in the folder of the system (chosen here, or made in the
  // chooser) and the fit started from here; else the folder of the run comes as a zip, to unzip in the folder of the
  // system and run from a terminal. A tree shows what is written where.
  const run = $('run-dialog');
  let runErrs = 0, taken = new Set(), home = '';
  const tilde = (p) => (home && (p === home || p.startsWith(home + '/')) ? '~' + p.slice(home.length) : p);
  const say = (m) => { $('run-err').innerHTML = m ? `<p class="msg err">${ICON('invalide')}<span>${m}</span></p>` : ''; };
  // the name the run gets: the run name, with _2 (or the next number) while a folder of that name is in the folder of the system
  const freeName = () => { let v = runName(); if (!nameProblem(v)) while (taken.has(v)) v = nextName(v); return v; };
  function runTree() {
    const name = freeName(), pad = (x, n) => x + ' '.repeat(Math.max(2, n - x.length)), w = Math.max(18, ...goodFiles().map((f) => f.name.length + 4), name.length + 10);
    const sys = sysDir && Oracle.served ? sysDir.split('/').pop() + '/' : 'the folder of the system/';
    $('run-tree').innerHTML = [esc(sys), '  data/',
      ...goodFiles().map((f) => `    ${esc(pad(f.name, w))}<span class="c">whole, as you keep it</span>`),
      `  <span class="new">${esc(name)}/</span>`, `    <span class="new">${esc(pad('parameters.toml', w))}</span><span class="c">the parameter file</span>`,
      ...goodFiles().map((f) => `    <span class="new">${esc(pad(f.name, w))}</span><span class="c">${partial(f) ? `${kept(f).length} of ${f.rows.length} measurements` : 'all its measurements'}</span>`)].join('\n');
    document.querySelectorAll('[data-zip]').forEach((el) => { el.textContent = name + '.zip'; });
    document.querySelectorAll('[data-run-cmd]').forEach((el) => { el.textContent = `${name}/parameters.toml`; });
  }
  function runWhere() {
    $('run-dir').textContent = sysDir ? tilde(sysDir) : 'not chosen yet';
    $('run-dir').classList.toggle('muted', !sysDir);
    if (document.activeElement !== $('run-name')) $('run-name').value = freeName();
    // the name of the page in gray, as the other defaults, and the free name that the page gives too
    $('run-name').classList.toggle('auto', !opts.typed.includes('output') || freeName() !== runName());
    // the errors of the parameter file, counted again as the name is typed here; that of the name said under it
    const bad = nameProblem(runName());
    runErrs = lastChecks.filter(([c, m]) => c === 'err' && m !== bad).length;
    $('run-warn').innerHTML = runErrs ? `<p class="msg err">${ICON('invalide')}<span>The parameter file still has ${runErrs} error${runErrs > 1 ? 's' : ''}, listed above the parameter file.</span></p>` : '';
    say(bad ? esc(bad) : '');
    $('run-go').disabled = !sysDir || runErrs > 0 || !!bad;
    $('run-zip').disabled = !!bad;
    runTree();
  }
  async function readTaken() {                                       // the names of the folders there: a run never goes over one
    taken = new Set();
    if (!sysDir || !Oracle.served) return;
    try {
      const look = () => Oracle.api(`api/browse?path=${encodeURIComponent(sysDir)}`);
      let b = await look();
      // a run folder, or data/, is not the folder of a system: the one above is (a folder kept from before, or chosen)
      if ((b.run || sysDir.split('/').pop() === 'data') && b.parent) { setDir(b.parent); b = await look(); }
      taken = new Set(b.dirs.map((x) => x.name)); home = b.home || '';
    } catch (e) { /* said when it runs */ }
  }
  $('launch').addEventListener('click', async () => {
    const here = Oracle.served;
    $('run-serve').hidden = !here; $('run-sys').hidden = !here; $('run-terminal').hidden = here; $('run-go').hidden = !here; $('run-later').hidden = here;
    $('run-zip').classList.toggle('primary', !here);
    runWhere();
    run.showModal();
    if (here) { await readTaken(); runWhere(); }
  });
  // typed, the name is yours (in ink); emptied, it is the name of the page again (in gray)
  $('run-name').addEventListener('input', () => {
    const v = $('run-name').value.trim();
    $('output').value = v;
    opts.typed = v ? [...new Set(opts.typed.concat('output'))] : opts.typed.filter((x) => x !== 'output');
    update(); runWhere();
  });
  $('run-name').addEventListener('change', () => runWhere());
  $('run-choose').addEventListener('click', async () => {
    const r = await Oracle.choose({ title: 'Folder of the system', note: 'The folder of the run is made there, and your data files are kept whole in its data folder. Make a new folder here if you need one.',
      dirs: true, mkdir: true, go: 'Choose this folder', key: 'prepare', start: sysDir || undefined });
    if (r) { setDir(r.dir); await readTaken(); runWhere(); }
  });
  $('run-go').addEventListener('click', async () => {
    $('run-go').disabled = true;
    try {
      await Oracle.api('api/run', { method: 'POST', body: JSON.stringify({ folder: sysDir, run: freeName(), toml,
        data: goodFiles().map((f) => ({ name: f.name, text: f.text })), files: runFiles() }) });
      Oracle.go('follow.html');
    } catch (e) {
      say(esc(e instanceof TypeError ? 'oracle serve no longer answers.' : e.message));
      await readTaken(); runWhere();
    }
  });
  $('run-zip').addEventListener('click', () => {
    const name = freeName();
    save(zip([{ name: `${name}/parameters.toml`, text: toml }, ...runFiles().map((f) => ({ name: `${name}/${f.name}`, text: f.text }))]), name + '.zip');
  });
  run.addEventListener('click', (e) => { if (e.target === run) run.close('close'); });

  update();
  // a run opened from Follow: its parameter file, with the data files of its system when the page could read them
  Promise.all([Oracle.take(), Oracle.ready]).then(([list]) => { if (list && list.length) return addFiles(list); return null; })
    .catch((e) => { $('open-note').innerHTML = `<p class="msg err">${ICON('invalide')}<span>${esc(e.message)}</span></p>`; });
})();

// ----- Fit or simulate: one Prepare page, two kinds of run (the choice comes from ?mode= or is remembered) -----
(function () {
  const tabs = [...document.querySelectorAll('#mode .tab')];
  if (!tabs.length) return;
  const show = (mode) => {
    tabs.forEach((b) => { const on = b.dataset.mode === mode; b.classList.toggle('on', on); b.setAttribute('aria-selected', String(on)); });
    document.getElementById('mode-fit').hidden = mode !== 'fit';
    document.getElementById('mode-simulate').hidden = mode !== 'simulate';
  };
  let mode = new URLSearchParams(location.search).get('mode');
  if (mode !== 'fit' && mode !== 'simulate') { try { mode = sessionStorage.getItem('oracle-mode'); } catch (e) { mode = null; } }
  show(mode === 'simulate' ? 'simulate' : 'fit');
  tabs.forEach((b) => b.addEventListener('click', () => {
    show(b.dataset.mode);
    try { sessionStorage.setItem('oracle-mode', b.dataset.mode); } catch (e) { /* private mode */ }
    history.replaceState(null, '', '?mode=' + b.dataset.mode);
  }));
  document.documentElement.classList.remove('booting');           // the form is complete: show it (see prepare.html)
})();
