// Oracle site: what a run is, from its status.json, the same in Follow and in Analyze. The status is cleaned first (every
// text escaped, every number a number), then shown as lists: the run (computer, times, version) and the model (method,
// data, ranges, priors), with the names of the parametrizations linked to the documentation.
(function () {
  const esc = Oracle.esc;
  // what a status.json holds goes into the page: every text is escaped here, but those escaped where they are written
  // (or used as names of files), and what must be a number is one, or nothing
  const AS_IS = new Set(['note', 'name', 'host', 'message', 'file', 'phase', 'method', 'variables', 'started', 'updated', 'parametrisation', 'version', 'steps', 'unit']);
  const NUMBERS = new Set(['elapsed_s', 'elapsed_before_s', 'lm_chi2', 'iterations', 'models', 'models_max', 'continued', 'n', 'countok']);
  function clean(v, key) {
    if (typeof v === 'string') return NUMBERS.has(key) ? null : AS_IS.has(key) ? v : esc(v);
    if (v && typeof v === 'object' && key === 'chi2_chains') return Array.isArray(v) && v.length === 2 && v.every(Number.isFinite) ? v : null;
    if (key === 'version') return v;                                  // escaped in version()
    if (Array.isArray(v)) return NUMBERS.has(key) ? null : v.map((x) => clean(x, ''));
    if (v && typeof v === 'object') return NUMBERS.has(key) ? null : Object.fromEntries(Object.entries(v).map(([k, x]) => [/^[\w -]*$/.test(k) ? k : esc(k), clean(x, k)]));
    return v;
  }
  const isDate = (x) => typeof x === 'string' && /^\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d(\.\d+)?(Z|[+-]\d\d:\d\d)?$/.test(x);
  function cleanStatus(o) {
    if (!o || typeof o !== 'object' || Array.isArray(o)) throw new Error('not a status');
    const st = clean(o, '');
    if (!isDate(st.started)) throw new Error('not a status');
    if (st.updated != null && !isDate(st.updated)) throw new Error('not a status');
    st.steps = Object.fromEntries(Object.entries(st.steps || {}).filter(([, t]) => isDate(t)));
    const s = st.setup = st.setup && typeof st.setup === 'object' ? st.setup : {};
    for (const k of ['file', 'method', 'variables']) if (s[k] != null) s[k] = String(s[k]);
    s.priors = (Array.isArray(s.priors) ? s.priors : []).filter((p) => p && Array.isArray(p.coefficients));
    if (Array.isArray(st.ptyp)) st.ptyp = st.ptyp.map((x) => (Number.isInteger(x) ? x : null)); else delete st.ptyp;
    if (s.method && !METHOD[s.method]) delete s.method;
    return st;
  }
  const METHOD = { 'lm+mcmc': 'L-M then MCMC', mcmc: 'MCMC', lm: 'L-M only' };
  const big = (n) => String(n).replace(/\B(?=(\d{3})+(?!\d))/g, ' ');   // thousands: a narrow no-break space, never a comma
  const dur = (s) => (s < 60 ? `${s} s` : s < 3600 ? `${Math.round(s / 60)} min` : `${Math.floor(s / 3600)} h ${String(Math.round(s % 3600 / 60)).padStart(2, '0')}`);
  const day = (iso) => dayOf(Date.parse(iso));                       // every time in the time zone of the reader
  const dayOf = (ms) => { const t = new Date(ms); return t.toLocaleDateString('en-US', { day: 'numeric', month: 'short' }) + ', ' + String(t.getHours()).padStart(2, '0') + ':' + String(t.getMinutes()).padStart(2, '0'); };
  const nobs = (s) => Object.entries(s.data || {}).reduce((a, [k, d]) => a + d.n * (k === 'relative_astrometry' ? 2 : 1), 0);
  const m = (k) => `<em>m</em><sub>${k}</sub>`;   // in the text font: the mono zero has a dot that reads as ⊙
  function rangesText(s) {                         // the ranges as inequalities, the unit after the upper bound
    const r = s.ranges || {}, u = s.variables === 'universal', x = u ? 'q' : 'a';
    const le = (v, lim, unit) => (lim ? `<em>${v}</em> from ${lim[0]} to ${big(lim[1])}${unit ? ' ' + unit : ''}` : null);
    return [u ? null : le('P', r.period, 'days'), le(x, r[x], 'au'), le('e', r.e)].filter(Boolean).join('<br>');
  }
  function priorText(p) {                          // on which mass (the index says the body), its values, then its law
    const c = p.coefficients, n = c.filter((v) => v !== 0).length;
    const on = c.every((v) => v === 1) ? 'total mass'
      : n === 1 && c.includes(1) ? m(c.indexOf(1))
      : c.map((v, k) => (v ? `${v === 1 ? '' : v + ' '}${m(k)}` : '')).filter(Boolean).join(' + ');
    const u = p.unit === 'Msun' ? 'Msun' : 'Mjup';
    const law = p.law === 'normal' ? `${p.mean} ± ${p.sigma} ${u} (normal)` : p.law === 'lognormal' ? `${p.mean} ± ${p.sigma} ${u} (log-normal)`
      : p.law === 'uniform' ? `${p.min} to ${p.max} ${u} (uniform)` : `${p.value} ${u} (fixed)`;
    return `${on}: ${law}`;
  }
  // every prior of the run: on the masses, on the distance (when the data use it), and on the unbound orbits (universal
  // variables, when the range of e reaches 1)
  function priorsAll(s) {
    const out = (s.priors || []).map(priorText), d = s.distance, data = Object.keys(s.data || {});
    const usesDist = data.includes('relative_astrometry') || data.includes('gaia');
    if (d && usesDist && (d.law === 'normal' || d.law === 'fixed'))
      out.push(`distance: ${d.value}${d.law === 'normal' && d.uncertainty ? ` ± ${d.uncertainty}` : ''} ${esc(d.unit || '')} (${d.law})`);
    // the flux fractions: fixed, or fitted with a normal law (flux_sigma, G024)
    const fs = Array.isArray(s.flux_sigma) ? s.flux_sigma : [];
    if (Array.isArray(s.flux)) s.flux.forEach((b, k) => {
      const sg = typeof fs[k] === 'number' && fs[k] > 0 ? fs[k] : 0;
      if (typeof b === 'number' && (b > 0 || k === 0 || sg)) out.push(sg ? `flux fraction of companion ${k + 1}: β = ${b} ± ${sg} (normal)` : `flux fraction of companion ${k + 1}: β = ${b} (fixed)`);
    });
    const u = s.unbound, e = (s.ranges || {}).e;
    if (u && s.variables === 'universal' && !(e && e[1] < 1))
      out.push(u.dispersion > 0 ? `unbound orbits: rate ${u.rate}, dispersion ${u.dispersion} km/s` : 'unbound orbits: no weight');
    return out;
  }
  // the name of a parametrisation type, as PTYP_NOM in kepu.f (P003-P005): 100 M + 10 A + E, A the angles (SD, SN,
  // SEP), E the scale (ln a, EA, ER), M the mirror (a prime); 40 and 50 the Cartesian ones; 0 the former one
  function ptypName(t) {
    if (t === 0) return 'former';
    if (t === 40) return 'Cart-σ';
    if (t === 50) return 'Cart-g';
    const a = { 1: 'SD', 2: 'SN', 3: 'SEP' }[Math.floor(t % 100 / 10)];
    if (!a) return `type ${t}`;
    return a + (Math.floor(t / 100) === 1 ? '′' : '') + (['', '-EA', '-ER'][t % 10] || '');
  }
  function ptypText(types) {
    // each name links to its table in the documentation; a type forced by ORACLE_PTYP without a table, to the rule
    const DOC = [0, 10, 20, 11, 21, 31, 32, 110, 120, 111, 121, 40, 50];
    const one = (t) => `<a href="docs/method.html#${DOC.includes(t) ? `ptyp-${t}` : 'parametrisation'}">${esc(ptypName(t))}</a> <span class="muted">(type ${t})</span>`;
    if (types.length === 1) return one(types[0]);
    return types.map((t, k) => (t == null ? '' : `Orbit ${k + 1}, ${one(t)}`)).filter(Boolean).join('<br>');
  }
  function version(v) {
    if (!v) return '';
    if (typeof v === 'string') return esc(v);
    return [v.oracle, v.python && `Python ${v.python}`, v.fortran && `Fortran ${v.fortran}`].filter(Boolean).map(esc).join(', ');
  }
  // the model of a run: its method, data, ranges and priors, as the parameter file gave them
  function modelKv(st, ptyp, warns) {
    const s = st.setup || {};
    return `<dl class="kv">
            <dt>Method</dt><dd>${METHOD[s.method] || esc(s.method)}, ${esc(s.variables)}</dd>
            ${ptyp && ptyp.length ? `<dt>Parametrization</dt><dd class="prose">${ptypText(ptyp)}</dd>` : ''}
            ${warns && warns.length ? `<dt>Warnings</dt><dd class="prose warn-list">${warns.map((w) => esc(w.charAt(0).toUpperCase() + w.slice(1))).join('<br>')}</dd>` : ''}
            <dt>Data</dt><dd>${Object.values(s.data || {}).map((d) => `${esc(d.file)} (${d.n})`).join('<br>')}</dd>
            <dt>Measurements</dt><dd>${nobs(s)}</dd>
            <dt>Orbits</dt><dd>${s.orbits}</dd>
            <dt>Ranges</dt><dd class="prose">${rangesText(s)}</dd>
            <dt>Priors</dt><dd class="prose">${priorsAll(s).length ? priorsAll(s).join('<br>') : 'none'}</dd>
            <dt>Epoch</dt><dd>MJD ${s.reference_epoch}</dd>
            <dt>Seed</dt><dd>${st.seed ?? s.seed}</dd>
          </dl>`;
  }
  // the run itself: where and when it ran, how long, with which version (Analyze; Follow adds what it follows live)
  function runKv(st) {
    const s = st.setup || {};
    return `<dl class="kv">
            ${st.host ? `<dt>Computer</dt><dd>${esc(st.host)}</dd>` : ''}
            ${s.threads ? `<dt>Threads</dt><dd>${s.threads}</dd>` : ''}
            ${st.started ? `<dt>Started</dt><dd>${day(st.started)}</dd>` : ''}
            <dt>Total time</dt><dd>${dur((st.elapsed_s || 0) + (st.elapsed_before_s || 0))}${st.continued ? `, in ${st.continued + 1} sessions` : ''}</dd>
            ${st.version ? `<dt>Oracle</dt><dd>${version(st.version)}</dd>` : ''}
          </dl>`;
  }
  window.OracleRun = { cleanStatus, METHOD, big, dur, day, dayOf, nobs, ptypText, version, modelKv, runKv };
})();
