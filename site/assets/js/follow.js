// Oracle site: the Follow page. It reads the status.json that `oracle run` writes in each run folder (oracle/runner.py)
// and shows the runs of a system: what each run is (its note and setup), where it is, and what to do next.
//
// One zone per folder added, which opens and closes; closed, it still says what its runs do.
// - From oracle serve (oracle/serve.py, http://localhost:8765): the folders are read by it, kept by their path on its
//   computer, read again every 5 s in every browser, and a stopped run is continued from the page.
// - Chrome and Edge: the page keeps a handle on each folder, reads it again every 5 s, and keeps the folders (and
//   whether each zone is open) for the next visits. After a restart the browser may ask again for the right to read
//   a folder: its zone waits for one click (Allow reading).
// - Firefox, Safari: a copy of the folder as it was when chosen, read again with its Read again button; not kept.
// - A single status.json dropped or chosen: that run alone.
// A folder may be the folder of a system (its run folders inside), a folder of several systems, or one run folder.
(function () {
  const $ = (id) => document.getElementById(id);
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
  const ICON = (n) => `<svg class="ic" viewBox="0 0 24 24" aria-hidden="true"><circle class="ring" cx="12" cy="12" r="10.6"/><use href="#i-${n}"/></svg>`;
  const FOLDER = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M1.5 4.5 V12.5 H14.5 V5.5 H7.5 L6 3.5 H1.5 Z"/></svg>';
  const EVERY = 5000;            // ms between two readings of a live folder
  const SILENT = 120;            // s without news after which a run under way is said to have no news (it writes every 30 s)
  const PARTIAL = 'results_partial.dat.gz';
  const TRACES = 'traces.dat.gz';             // the traces of the chains (M074), from the start of the MCMC, kept at the end   // written by the MCMC during the run (M017), same format as the results

  // ---------- Sources ----------
  // A source lists its files as { path: 'sys/run/status.json', file() -> Promise<File> }.
  async function walkHandle(dir, prefix, depth, out) {          // a live folder (File System Access), 3 levels deep
    for await (const [name, h] of dir.entries()) {
      const path = prefix + name;
      if (h.kind === 'file') out.push({ path, file: () => h.getFile(), handle: h });
      else if (depth > 0 && !name.startsWith('.')) await walkHandle(h, path + '/', depth - 1, out);
    }
    return out;
  }
  async function walkEntry(entry, prefix, depth, out) {         // a dropped folder elsewhere (a copy)
    if (entry.isFile) { const f = await new Promise((ok, ko) => entry.file(ok, ko)); out.push({ path: prefix + entry.name, file: async () => f }); return out; }
    if (depth < 0 || entry.name.startsWith('.')) return out;
    const reader = entry.createReader();
    for (;;) {
      const batch = await new Promise((ok, ko) => reader.readEntries(ok, ko));
      if (!batch.length) break;
      for (const e of batch) await walkEntry(e, prefix + entry.name + '/', depth - 1, out);
    }
    return out;
  }
  const strip = (list, root) => list.map((x) => ({ ...x, path: x.path.slice(root.length + 1) }));
  const sources = {
    handle: (h) => ({ name: h.name, live: true, list: () => walkHandle(h, '', 3, []) }),
    entry: (e) => { let cache = null; return { name: e.name, live: false, reread: true, list: async () => (cache = cache || strip(await walkEntry(e, '', 3, []), e.name)) }; },
    files: (fileList) => {                                       // <input webkitdirectory>: paths start with the folder
      const all = [...fileList], root = (all[0] && all[0].webkitRelativePath.split('/')[0]) || 'folder';
      const list = all.filter((f) => f.webkitRelativePath.split('/').length <= 5).map((f) => ({ path: f.webkitRelativePath.slice(root.length + 1), file: async () => f }));
      return { name: root, live: false, reread: true, list: async () => list };
    },
    serve: (x) => ({ name: x.name, live: true, list: async () => (await api(`api/list?folder=${x.id}`)).files.map((y) => ({
      path: y.path, full: x.path + '/' + y.path, mtime: y.mtime, size: y.size, url: `api/file?folder=${x.id}&path=${encodeURIComponent(y.path)}`,
      file: async () => {
        const r = await fetch(`api/file?folder=${x.id}&path=${encodeURIComponent(y.path)}`, { cache: 'no-store' });
        if (!r.ok) throw new Error(`${y.path} cannot be read`);
        return new File([await r.blob()], y.path.split('/').pop());
      } })) }),
    one: (f) => ({ name: null, live: false, list: async () => [{ path: 'status.json', file: async () => f }] }),
  };

  // ---------- Reading ----------
  // runs grouped by system: the folder above each run folder ('' when the folder added is a system, or a run)
  // the text of a small file, read again only when it has changed (oracle serve gives its date and its size)
  const TEXTS = new Map();
  async function textOf(x) {
    const key = x.full, stamp = `${x.size}:${x.mtime}`, old = key && TEXTS.get(key);
    if (old && x.mtime && Date.now() / 1000 - x.mtime > 5 && old.stamp === stamp) return old.text;
    const text = await (await x.file()).text();
    if (key) TEXTS.set(key, { stamp, text });
    return text;
  }
  async function read(src) {
    const files = await src.list();
    const byPath = new Map(files.map((x) => [x.path, x]));
    const runs = [];
    for (const x of files) {
      if (!/(^|\/)status\.json$/.test(x.path)) continue;
      const dir = x.path.replace(/(^|\/)?status\.json$/, '');      // 'sys/run', 'run' or ''
      const parts = dir ? dir.split('/') : [];
      try {
        const st = cleanStatus(JSON.parse(await textOf(x)));
        const has = (n) => byPath.get(dir ? `${dir}/${n}` : n);
        const nt = has('note.txt');                                    // the note (status.json: the runs made before note.txt)
        if (nt) st.note = (await textOf(nt)).trim();
        const sysDir = parts.slice(0, -1).join('/');
        const inSys = (n) => byPath.get(sysDir ? `${sysDir}/${n}` : n);
        const d = has('work/dump.dat') || has('dump.dat');             // the last save of the chains: where Continue starts from (in the run itself before work/)
        const saved = d ? (d.mtime ? d.mtime * 1000 : (await d.file()).lastModified) : null;
        // the provisional results the MCMC rewrites every 5 min or more while it runs (M017), removed at the end
        const p = has(PARTIAL);
        const partial = p ? (p.mtime ? p.mtime * 1000 : (await p.file()).lastModified) : null;
        // the traces of the chains (M074), rewritten from the start of the MCMC and kept
        const t = has(TRACES);
        const traces = t ? (t.mtime ? t.mtime * 1000 : (await t.file()).lastModified) : null;
        const ptyp = st.ptyp || (st.setup && st.setup.variables === 'universal' ? await ptypFromLog(has('log.txt')) : null);
        const warns = await warnsFromLog(has('log.txt'));
        runs.push({ st, dir, system: parts.length > 1 ? sysDir : '', has, inSys, saved, partial, traces, ptyp, warns });
      } catch (e) { /* a status.json being renamed into place, or not one of Oracle: skipped */ }
    }
    return runs;
  }

  // the parametrisation of each orbit, for the runs made before oracle run wrote it in status.json (ptyp): the lines
  // of the Fortran in log.txt (P005), near its start. Read once per log, kept (it does not change during the run)
  const logPtyp = new Map();
  async function ptypFromLog(x) {
    if (!x) return null;
    const key = x.full || x.url || x.path;
    if (logPtyp.has(key)) return logPtyp.get(key);
    let types = null;
    try {
      const text = await (await x.file()).slice(0, 2000000).text();
      const forced = /Parametrisation types :((?:[ \t]+\d+)+)/.exec(text);
      if (forced) types = forced[1].trim().split(/\s+/).map(Number);
      else {
        for (const m of text.matchAll(/Orbit\s+(\d+)\s*:\s*parametrisation\b.*\(type\s+(\d+)\s*\)/g)) (types = types || [])[+m[1] - 1] = +m[2];
      }
    } catch (e) { return null; }                                     // read again at the next reading
    if (types || x.mtime) logPtyp.set(key, types);
    return types;
  }

  // the warnings of the Fortran ("Warning : …" lines of log.txt), each said once, in their order: read again when the
  // log changes (some come at the end of the run, the effective sample size); a long log is read at its two ends
  const logWarns = new Map();
  async function warnsFromLog(x) {
    if (!x) return [];
    const key = x.full || x.url || x.path, old = logWarns.get(key);
    const at = x.mtime ? `${x.size}:${x.mtime}` : null;              // with oracle serve: known before the file is read
    // a log that grows (a run under way) is read again every 30 s at most, its warnings can wait
    if (old && at && (old.stamp === at || Date.now() - old.read < 30000)) return old.list;
    try {
      const f = await x.file(), stamp = at || `${f.size}:${f.lastModified}`;
      if (old && old.stamp === stamp) return old.list;
      const CUT = 3000000;
      const text = f.size <= 2 * CUT ? await f.text() : (await f.slice(0, CUT).text()) + '\n' + (await f.slice(f.size - CUT).text());
      const list = [];
      for (const m of text.matchAll(/^\s*Warning\s*:\s*(.+)$/gm)) {
        const w = m[1].replace(/\s+/g, ' ').trim();
        if (w && !list.includes(w)) list.push(w);
      }
      logWarns.set(key, { stamp, list, read: Date.now() });
      return list;
    } catch (e) { return []; }
  }

  // ---------- oracle serve ----------
  let serve = null;                                                  // { oracle, host } when the page comes from oracle serve
  async function api(path, opt = {}) {
    const r = await fetch(path, { cache: 'no-store', ...opt, headers: { 'X-Oracle': '1', ...(opt.body ? { 'Content-Type': 'application/json' } : {}) } });
    const j = await r.json().catch(() => ({}));
    if (!r.ok) throw new Error(j.error || `oracle serve answered ${r.status}`);
    return j;
  }
  const post = (path, obj, method = 'POST') => api(path, { method, body: obj ? JSON.stringify(obj) : undefined });

  // ---------- Stopping or continuing a run from here ----------
  // a run asked to stop, or to continue, until its status.json says it did: its button is greyed out meanwhile. A run
  // saves its state then stops within about 30 s (25 s at most before oracle kills the Fortran); a continued run writes
  // its status as soon as oracle continue starts. Past the limit, it did not: the button is usable again, with a message
  const PENDING = { stop: { limit: 90000, done: (c) => c !== 'running' }, continue: { limit: 60000, done: (c) => c !== 'stopped' && c !== 'silent' } };
  const WATCH_EVERY = 2000;
  const pending = new Map(), missed = new Map();                    // 'zone id|run folder' -> { act, t } ; -> act
  const runKey = (z, r) => `${z}|${r.dir}`;
  let watchTimer = null;
  function ask(act, key) {
    pending.set(key, { act, t: Date.now() }); missed.delete(key);
    const f = folders.find((x) => x.id === +key.split('|')[0]);
    if (f) renderZone(f);
    watch();
  }
  function watch() {
    clearTimeout(watchTimer);
    if (!pending.size) return;
    watchTimer = setTimeout(async () => {
      await refreshLive();
      for (const [key, { act, t }] of pending) {
        const [z, dir] = [+key.split('|')[0], key.slice(key.indexOf('|') + 1)];
        const f = folders.find((x) => x.id === z), r = f && (f.runs || []).find((x) => x.dir === dir);
        if (!r || PENDING[act].done(state(r.st)[0])) pending.delete(key);            // done: the next button shows
        else if (Date.now() - t > PENDING[act].limit) { pending.delete(key); missed.set(key, act); }   // usable again
        else continue;
        if (f) renderZone(f);
      }
      watch();
    }, WATCH_EVERY);
  }
  const waiting = (z, r, act) => (pending.get(runKey(z, r)) || {}).act === act;

  // ---------- Folders ----------
  // a folder: { id, src, handle (Chrome, Edge), name, locked, error, runs, text, el, shown }
  const folders = [];
  let nextId = 1, timer = null;
  async function refreshOne(f) {
    if (f.locked) { renderZone(f); return; }
    let runs = f.runs || [];
    try { runs = await read(f.src); f.error = null; }
    catch (e) { f.error = e.message; }
    // what is shown changes: a new status, a results file, a run that falls silent
    const text = JSON.stringify([f.error, runs.map((r) => [r.dir, r.st, !!r.has('results.dat.gz'), silent(r.st), r.saved, r.partial, r.traces, r.ptyp, r.warns])]);
    if (text === f.text) { tick(f); return; }
    f.text = text; f.runs = runs;
    renderZone(f);
  }
  let refreshing = null;                                             // one reading at a time: a slow one is not overtaken by the next
  const refreshLive = () => (refreshing = refreshing || (async () => {
    try { for (const f of [...folders]) { if (f.src && f.src.live) await refreshOne(f); else tick(f); } } finally { refreshing = null; }
  })());
  function save() {                                                  // the folders kept for the next visits (handles only)
    if (serve) return;                                               // oracle serve keeps them itself
    Oracle.store.set('follow-folders', folders.filter((f) => f.handle).map((f) => ({ handle: f.handle, open: f.el ? f.el.open : true, closed: [...f.closed] })));
  }
  function add(f, open = true) {                                     // a new zone, at the top
    f.id = nextId++;
    f.el = document.createElement('details');
    f.el.className = 'fzone';
    f.el.open = open;
    f.closed = new Set(f.closed || []);                              // the systems folded in this zone, by their folder
    f.el.addEventListener('toggle', () => (serve && f.serveId ? post(`api/folders/${f.serveId}`, { open: f.el.open }).catch(() => {}) : save()));
    // a system folded or unfolded (toggle does not bubble: caught on the way down)
    f.el.addEventListener('toggle', (e) => {
      const d = e.target;
      if (!d.classList || !d.classList.contains('sys') || d.dataset.sys == null) return;
      const had = f.closed.has(d.dataset.sys);
      if (d.open === !had) return;                                   // a rebuild, not a click
      if (d.open) f.closed.delete(d.dataset.sys); else f.closed.add(d.dataset.sys);
      if (serve && f.serveId) post(`api/folders/${f.serveId}`, { closed: [...f.closed] }).catch(() => {}); else save();
    }, true);
    folders.unshift(f);
    $('zones').prepend(f.el);
    $('drop').hidden = true;
    clearInterval(timer); timer = setInterval(refreshLive, EVERY);
    return refreshOne(f);
  }
  async function addHandle(h) {
    for (const f of folders) {                                       // already here: open its zone
      if (f.handle && await same(f.handle, h)) { f.el.open = true; f.el.scrollIntoView({ block: 'nearest' }); if (f.locked) allow(f); return; }
    }
    await add({ src: sources.handle(h), handle: h, name: h.name });
    save();
  }
  async function same(a, b) { try { return await a.isSameEntry(b); } catch (e) { return false; } }
  async function allow(f) {
    if (await f.handle.requestPermission({ mode: 'read' }) !== 'granted') return;
    f.locked = false; f.src = sources.handle(f.handle); f.text = '';
    refreshOne(f);
  }
  function forget(f) {
    if (serve && f.serveId) post(`api/folders/${f.serveId}`, null, 'DELETE').catch(() => {});
    folders.splice(folders.indexOf(f), 1);
    f.el.remove();
    save();
    if (!folders.length) { $('drop').hidden = false; clearInterval(timer); }
  }

  // ---------- Showing ----------
  const DATA = { relative_astrometry: 'relative astrometry', absolute_rv: 'absolute RV', relative_rv: 'relative RV', gaia: 'Gaia' };
  const METHOD = { 'lm+mcmc': 'L-M then MCMC', mcmc: 'MCMC', lm: 'L-M only' };
  const STEP_NAMES = { 'levenberg-marquardt': 'Levenberg-Marquardt', 'burn-in': 'Burn-in', convergence: 'Convergence', collection: 'Collection', 'writing results': 'Writing the results' };
  const UNDER_WAY = ['starting', 'levenberg-marquardt', 'burn-in', 'convergence', 'collection', 'writing results'];
  const stepsOf = (m) => (m === 'lm' ? ['levenberg-marquardt'] : m === 'mcmc' ? ['burn-in', 'convergence', 'collection'] : ['levenberg-marquardt', 'burn-in', 'convergence', 'collection']);
  // orbits collected by the MCMC: the size of its reserve, as the run wrote it (M064), else asked in the parameter file,
  // else the former fixed size (NINFER x NCH = 50 000 x 8) of the runs made before it
  const nmax = (st) => st.models_max || (st.setup && st.setup.models) || 400000;
  const big = (n) => String(n).replace(/\B(?=(\d{3})+(?!\d))/g, ' ');   // thousands: a narrow no-break space, never a comma
  const dur = (s) => (s < 60 ? `${s} s` : s < 3600 ? `${Math.round(s / 60)} min` : `${Math.floor(s / 3600)} h ${String(Math.round(s % 3600 / 60)).padStart(2, '0')}`);
  const since = (iso) => Math.max(0, Math.round((Date.now() - Date.parse(iso)) / 1000)) || 0;   // with their time zone; local in the older runs
  const ago = (iso) => { const s = since(iso); return s < 90 ? 'just now' : s < 5400 ? `${Math.round(s / 60)} min ago` : s < 86400 * 1.5 ? `${Math.round(s / 3600)} h ago` : `${Math.round(s / 86400)} days ago`; };
  const day = (iso) => dayOf(Date.parse(iso));                       // every time in the time zone of the reader
  const dayOf = (ms) => { const t = new Date(ms); return t.toLocaleDateString('en-US', { day: 'numeric', month: 'short' }) + ', ' + String(t.getHours()).padStart(2, '0') + ':' + String(t.getMinutes()).padStart(2, '0'); };
  const hm = (iso) => (iso ? dayOf(Date.parse(iso)).slice(-5) : '');
  const silent = (st) => UNDER_WAY.includes(st.phase) && since(st.updated) > SILENT;
  // the step a stopped or failed run was in: the last step it began
  const lastStep = (st) => { const s = stepsOf(st.setup.method).filter((k) => (st.steps || {})[k]); return s.length ? s[s.length - 1] : (st.phase === 'stopped' ? stepsOf(st.setup.method)[0] : 'starting'); };

  // the state and when, one phrase: running FOR a duration, done or stopped some time AGO
  function state(st) {
    if (st.phase === 'done') return ['done', 'Done', ago(st.updated)];
    if (st.phase === 'failed') return ['failed', 'Failed', ago(st.updated)];
    if (st.phase === 'stopped') return ['stopped', 'Stopped', ago(st.updated)];
    if (silent(st)) return ['silent', 'No news', `for ${ago(st.updated).replace(' ago', '')}`];
    return ['running', 'Running', `for ${dur((st.elapsed_s || 0) + (st.elapsed_before_s || 0) + since(st.updated))}`];   // all its sessions, as Total time
  }
  function stepBar(st) {
    const steps = stepsOf(st.setup.method), now = st.phase === 'stopped' || st.phase === 'failed' ? lastStep(st) : st.phase;
    const cur = st.phase === 'done' ? steps.length : st.phase === 'writing results' ? steps.length - 1 : steps.indexOf(now);
    const p = now === 'collection' && st.models ? Math.min(95, Math.round(st.models / nmax(st) * 100)) : 50;
    const cls = st.phase === 'stopped' ? 'stop' : st.phase === 'failed' ? 'fail' : 'now';
    const bar = steps.map((s, k) => `<span class="${k < cur ? 'done' : k === cur ? cls : ''}"${k === cur ? ` style="--p:${p}%"` : ''}></span>`).join('');
    const label = st.phase === 'done' ? `<b>${METHOD[st.setup.method]}</b>, finished`
      : st.phase === 'failed' ? `<b>Failed</b>${now === 'starting' ? ' at the start' : ` in ${STEP_NAMES[now].toLowerCase()}`}`
      : st.phase === 'starting' ? '<b>Starting</b>'
      : `<b>${STEP_NAMES[now]}</b>${st.phase === 'stopped' ? ', stopped' : ''}${now === 'collection' && st.models ? `, ${big(st.models)} of ${big(nmax(st))} orbits` : ''}`;
    return `<div class="stepbar">${bar}</div><span class="step-name">${label}</span>`;
  }
  function timeline(st) {
    const steps = stepsOf(st.setup.method).concat(st.setup.method === 'lm' ? [] : ['writing results']);
    const now = st.phase === 'stopped' || st.phase === 'failed' ? lastStep(st) : st.phase;
    const cur = st.phase === 'done' ? steps.length : now === 'starting' ? -1 : steps.indexOf(now);
    const t = st.steps || {};
    return '<ol class="timeline">' + [['starting', 'Start']].concat(steps.map((s) => [s, STEP_NAMES[s]])).map(([s, label], k) => {
      const kk = k - 1;
      const cls = kk < cur ? 'done' : kk === cur ? (st.phase === 'stopped' ? 'stop' : st.phase === 'failed' ? 'fail' : 'now') : '';
      const time = s === 'starting' ? hm(st.started) : hm(t[s]);
      let sub = '';                                                   // a note only under the step under way
      if (kk === cur && (s === 'burn-in' || s === 'convergence') && st.iterations) sub = `${big(st.iterations)} iterations`;
      if (kk === cur && s === 'collection' && st.models) sub = `${big(st.models)} orbits collected`;
      return `<li class="${cls}"><span class="dot"></span><span class="t">${time}</span><span>${label}</span>${sub ? `<span class="sub">${sub}</span>` : ''}</li>`;
    }).join('') + '</ol>';
  }
  // the chi2 always with the number of measurements, as in Prepare (a date of relative astrometry is 2 measurements)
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
    if (Array.isArray(s.flux)) s.flux.forEach((b, k) => { if (typeof b === 'number' && (b > 0 || k === 0)) out.push(`flux fraction of companion ${k + 1}: β = ${b} (fixed)`); });
    const u = s.unbound, e = (s.ranges || {}).e;
    if (u && s.variables === 'universal' && !(e && e[1] < 1))
      out.push(u.dispersion > 0 ? `unbound orbits: rate ${u.rate}, dispersion ${u.dispersion} km/s` : 'unbound orbits: no weight');
    return out;
  }
  // what the provisional results hold: before the collection, the last positions of the chains (where they wander, not
  // yet a sample of the posterior); from it on, the orbits kept so far
  function partialText(st, ms) {
    const step = UNDER_WAY.includes(st.phase) ? st.phase : lastStep(st);
    const what = step === 'collection' || step === 'writing results' ? 'the orbits kept so far' : 'the last positions of the chains, not yet a sample of the posterior';
    return `Written at ${dayOf(ms)}, ${what}`;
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
    const one = (t) => `<a href="docs/index.html#${DOC.includes(t) ? `ptyp-${t}` : 'parametrisation'}">${esc(ptypName(t))}</a> <span class="muted">(type ${t})</span>`;
    if (types.length === 1) return one(types[0]);
    return types.map((t, k) => (t == null ? '' : `Orbit ${k + 1}, ${one(t)}`)).filter(Boolean).join('<br>');
  }
  function version(v) {
    if (!v) return '';
    if (typeof v === 'string') return esc(v);
    return [v.oracle, v.python && `Python ${v.python}`, v.fortran && `Fortran ${v.fortran}`].filter(Boolean).map(esc).join(', ');
  }
  function why(r, z) {
    const st = r.st, out = [];
    const c = state(st)[0], miss = missed.get(runKey(z, r));
    if (miss === 'stop' && c === 'running') out.push(['err', 'invalide', 'The run did not stop. Try again, or run <code>oracle stop</code> in a terminal on its computer.']);
    if (miss === 'continue' && (c === 'stopped' || c === 'silent')) out.push(['err', 'invalide', 'The run did not start again. Try again, or run <code>oracle continue</code> in a terminal on its computer.']);
    if (silent(st)) out.push(['warn', 'attention', `No news from ${esc(st.host || 'its computer')} since ${day(st.updated)}. The run writes every 30 s, so it was stopped, its computer sleeps, or its files no longer reach this one.${r.saved ? ' If it no longer runs, continue it from its last save.' : ' It saved nothing yet, so it can only be run again.'}`]);
    if (st.phase === 'failed') out.push(['err', 'invalide', esc(st.message || 'The run stopped, see the log.')]);
    if (st.version && st.version.stale) out.push(['warn', 'attention', 'The Fortran program was compiled before the last changes of its sources, so this run used an older code than its commit says. Run <code>make compile</code> in the clone.']);
    return out.map(([c, i, t]) => `<p class="msg ${c} why">${ICON(i)}<span>${t}</span></p>`).join('');
  }
  function actions(r, k, z) {
    const st = r.st, b = [];
    if (st.setup && st.setup.file && r.has(st.setup.file)) b.push(`<button class="btn" type="button" data-act="prepare" data-z="${z}" data-k="${k}">Open its parameter file in Prepare</button>`);
    if (r.has('log.txt')) b.push(`<button class="btn" type="button" data-act="log" data-z="${z}" data-k="${k}">Show the log${st.setup && st.setup.method === 'lm' && st.phase === 'done' ? ', with the L-M solution' : ''}</button>`);
    // with oracle serve on this computer, its folder in the file manager (Finder); not on a computing server (no screen)
    const zf = folders.find((x) => x.id === z);
    if (serve && serve.desktop !== false && zf && zf.serveId) b.push(`<button class="btn" type="button" data-act="open" data-z="${z}" data-k="${k}">Open its folder</button>`);
    // on the right, apart from the others: Continue the run, Analyze the results, and Stop the run in red
    const right = [];
    if ((st.phase === 'stopped' || silent(st)) && r.saved) right.push(waiting(z, r, 'continue')
      ? '<button class="btn primary" type="button" disabled>Continuing the run…</button>'
      : `<button class="btn primary" type="button" data-act="continue" data-z="${z}" data-k="${k}">Continue the run</button>`);
    if (r.has('results.dat.gz')) right.push(`<button class="btn${st.phase === 'done' ? ' primary' : ''}" type="button" data-act="analyze" data-z="${z}" data-k="${k}">Analyze the results</button>`);
    else if (r.partial || r.traces) right.push(`<button class="btn" type="button" data-act="analyze-partial" data-z="${z}" data-k="${k}" title="${r.partial ? `The provisional results, written at ${dayOf(r.partial)}` : `The traces of the chains, written at ${dayOf(r.traces)}`}">Analyze so far</button>`);
    // asked to stop from here: greyed out until the run says stopped (then Continue the run), or usable again if it did not
    if (state(st)[0] === 'running') right.push(waiting(z, r, 'stop')
      ? '<button class="btn danger" type="button" disabled>Stopping the run…</button>'
      : `<button class="btn danger" type="button" data-act="stop" data-z="${z}" data-k="${k}">Stop the run</button>`);
    // last, a trash icon: to the Trash of this computer, a run under way stopped first (on this computer only); not on a computing server (no Trash)
    if (serve && serve.desktop !== false && zf && zf.serveId && r.dir && (state(st)[0] !== 'running' || st.host === serve.host)) right.push(`<button class="btn icon-btn" type="button" data-act="trash" data-z="${z}" data-k="${k}" title="Delete the run" aria-label="Delete the run"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M4.5 6.5h15M9.5 6.5V5a1 1 0 0 1 1-1h3a1 1 0 0 1 1 1v1.5"/><path d="M6.5 6.5v12a2 2 0 0 0 2 2h7a2 2 0 0 0 2-2v-12"/><path d="M10 10v7M14 10v7"/></svg></button>`);
    if (right.length) right[0] = right[0].replace('class="btn', 'class="btn push');
    b.push(...right);
    return b.length ? `<div class="actions">${b.join('')}</div>` : '';
  }
  function runBox(r, k, isOpen, z) {
    const st = r.st, s = st.setup || {};
    const [cls, word, when] = state(st);
    const prov = (r.partial || r.traces) && !r.has('results.dat.gz');
    const fit = st.lm_chi2 || st.chi2_chains || st.models || prov;
    const zf = folders.find((x) => x.id === z), editable = !!(serve && zf && zf.serveId);   // the note, written by oracle serve
    return `<details class="runbox" data-id="${esc(r.dir)}"${isOpen ? ' open' : ''}>
      <summary>
        <div class="head">
          <div class="line1"><span class="nm">${esc((r.dir || '').split('/').pop() || st.name || 'run')}</span><span class="rstate ${cls}"><i></i>${word}<span class="when" data-when="${k}">${when}</span></span></div>
          ${st.note ? `<div class="rnote${editable ? ' ed' : ''}">${esc(st.note)}</div>` : ''}
          <div class="line3">${s.method ? stepBar(st) : ''}</div>
        </div>
        <svg class="chev" viewBox="0 0 16 16" aria-hidden="true"><path d="M6 3.5 L10.5 8 L6 12.5"/></svg>
      </summary>
      <div class="detail">
        ${why(r, z)}
        ${editable ? `<div class="note-row"><h4>Note</h4><textarea class="run-note" rows="2" aria-label="Note" data-z="${z}" data-k="${k}">${esc(st.note || '')}</textarea></div>` : ''}
        <div>
          ${s.method ? `<h4>Steps</h4>${timeline(st)}` : ''}
          <h4>The run</h4>
          <dl class="kv">
            ${st.host ? `<dt>Computer</dt><dd>${esc(st.host)}</dd>` : ''}
            ${s.threads ? `<dt>Threads</dt><dd>${s.threads}</dd>` : ''}
            <dt>Started</dt><dd>${day(st.started)}</dd>
            <dt>Total time</dt><dd>${dur((st.elapsed_s || 0) + (st.elapsed_before_s || 0) + (UNDER_WAY.includes(st.phase) && !silent(st) ? since(st.updated) : 0))}${st.continued ? `, in ${st.continued + 1} sessions` : ''}</dd>
            ${r.saved ? `<dt>Last save</dt><dd>${dayOf(r.saved)}</dd>` : ''}
            ${st.version ? `<dt>Oracle</dt><dd>${version(st.version)}</dd>` : ''}
          </dl>
        </div>
        <div>
          ${s.method ? `<h4>The model</h4>
          <dl class="kv">
            <dt>Method</dt><dd>${METHOD[s.method] || esc(s.method)}, ${esc(s.variables)}</dd>
            ${r.ptyp && r.ptyp.length ? `<dt>Parametrization</dt><dd class="prose">${ptypText(r.ptyp)}</dd>` : ''}
            ${r.warns && r.warns.length ? `<dt>Warnings</dt><dd class="prose warn-list">${r.warns.map((w) => esc(w.charAt(0).toUpperCase() + w.slice(1))).join('<br>')}</dd>` : ''}
            <dt>Data</dt><dd>${Object.values(s.data || {}).map((d) => `${esc(d.file)} (${d.n})`).join('<br>')}</dd>
            <dt>Measurements</dt><dd>${nobs(s)}</dd>
            <dt>Orbits</dt><dd>${s.orbits}</dd>
            <dt>Ranges</dt><dd class="prose">${rangesText(s)}</dd>
            <dt>Priors</dt><dd class="prose">${priorsAll(s).length ? priorsAll(s).join('<br>') : 'none'}</dd>
            <dt>Epoch</dt><dd>MJD ${s.reference_epoch}</dd>
            <dt>Seed</dt><dd>${st.seed ?? s.seed}</dd>
          </dl>` : ''}
          ${fit ? `<h4>The fit</h4>
          <dl class="kv">
            ${st.lm_chi2 ? `<dt>χ² of the L-M</dt><dd>${st.lm_chi2.toFixed(2)}</dd>` : ''}
            ${st.chi2_chains ? `<dt>χ² of the chains</dt><dd>${st.chi2_chains[0].toFixed(1)} to ${st.chi2_chains[1].toFixed(1)}</dd>` : ''}
            ${st.models ? `<dt>Orbits collected</dt><dd>${big(st.models)} of ${big(nmax(st))}</dd>` : ''}
            ${prov ? `<dt>So far</dt><dd class="prose">${r.partial ? partialText(st, r.partial) : `Written at ${dayOf(r.traces)}, the traces of the chains, no orbit kept yet`}</dd>` : ''}
          </dl>` : ''}
        </div>
        ${actions(r, k, z)}
      </div>
    </details>`;
  }

  // the runs that ask for attention first, in the summary of a zone
  const ORDER = ['running', 'silent', 'stopped', 'failed', 'done'];
  const WORD = { running: 'running', silent: 'no news', stopped: 'stopped', failed: 'failed', done: 'done' };
  function counts(runs) {                                            // how many runs, then how many in each state
    const n = {}; runs.forEach((r) => { const c = state(r.st)[0]; n[c] = (n[c] || 0) + 1; });
    return [`<span><b>${runs.length}</b> run${runs.length === 1 ? '' : 's'}</span>`]
      .concat(ORDER.filter((c) => n[c]).map((c) => `<span class="k ${c}"><b>${n[c]}</b> ${WORD[c]}</span>`)).join('');
  }
  // in a system, the runs under way first (a run asked to continue counts as one), then the most recent first
  const underWay = (r, z) => state(r.st)[0] === 'running' || waiting(z, r, 'continue');
  const byRun = (z) => (a, b) => (underWay(b, z) - underWay(a, z)) || (Date.parse(b.st.started) - Date.parse(a.st.started));
  function renderZone(f) {
    const el = f.el;
    const openIds = new Set([...el.querySelectorAll('.runbox[open]')].map((d) => d.dataset.id));
    const runs = f.runs || [];
    const systems = new Map();
    runs.forEach((r) => { if (!systems.has(r.system)) systems.set(r.system, []); systems.get(r.system).push(r); });
    const named = [...systems.keys()].filter(Boolean).length;
    const sum = f.locked ? '<span>The browser asks again for the right to read it.</span>'
      : f.error ? `<span>It can no longer be read (${esc(f.error)}). Add it again.</span>`
      : (named > 1 ? `<span><b>${named}</b> systems</span>` : '') + counts(runs);
    const side = f.locked ? '<button class="btn allow" type="button" data-zact="allow">Allow reading</button>'
      : f.src.live ? `<span class="live"><i></i>Read every ${EVERY / 1000} s</span>`
      : f.src.reread ? '<button class="btn allow" type="button" data-zact="reread">Read again</button>' : '';
    f.shown = [];
    const body = f.locked ? '' : !runs.length ? `<p class="msg warn">${ICON('attention')}<span>No run in ${esc(f.name || 'this folder')}. Runs are the folders that <code>oracle run</code> makes, each with its <code>status.json</code>.</span></p>`
      : [...systems.keys()].sort().map((sys) => {
        const list = systems.get(sys).sort(byRun(f.id));
        const boxes = list.map((r) => { f.shown.push(r); return runBox(r, f.shown.length - 1, openIds.has(r.dir), f.id); }).join('');
        if (!sys) return `<section class="sys"><div class="runlist">${boxes}</div></section>`;
        // a system: folds on its own, and says what its runs do
        return `<details class="sys" data-sys="${esc(sys)}"${f.closed.has(sys) ? '' : ' open'}>
          <summary class="system"><span class="folder">${FOLDER}${esc(sys.split('/').pop())}/</span><span class="fsum">${counts(list)}</span>
          <svg class="chev" viewBox="0 0 16 16" aria-hidden="true"><path d="M6 3.5 L10.5 8 L6 12.5"/></svg></summary>
          <div class="runlist">${boxes}</div></details>`;
      }).join('');
    patchZone(el, `<summary>
        <div class="fhead"><span class="fname"${f.path ? ` title="${esc(f.path)}"` : ''}>${FOLDER}${esc(f.name || 'status.json')}${f.name ? '/' : ''}</span><span class="fsum">${sum}</span></div>
        <span class="fside">${side}<button class="btn allow forget" type="button" data-zact="forget" title="Take this folder off the page (nothing is deleted)">Forget</button></span>
        <svg class="chev" viewBox="0 0 16 16" aria-hidden="true"><path d="M6 3.5 L10.5 8 L6 12.5"/></svg>
      </summary>${body ? `<div class="fbody">${body}</div>` : ''}`);
  }
  // A zone read again changes only what changed: the header, and the boxes of the runs whose state moved. Rebuilt
  // whole, it would make the page jump at each reading (every 5 s while a run goes on).
  function patchZone(el, html) {
    const t = document.createElement('details');
    t.innerHTML = html;
    const shape = (x) => [...x.querySelectorAll('.runbox')].map((b) => b.dataset.id).join('|') + '#'
      + [...x.querySelectorAll('.system .folder, .fbody > .msg')].map((y) => y.textContent).join('|');
    if (!el.firstElementChild || shape(el) !== shape(t)) {          // other runs: rebuilt, at the same place on the page
      const y = window.scrollY;
      el.innerHTML = html;
      if (window.scrollY !== y) window.scrollTo(0, y);
      return;
    }
    morphKids(el, t);                                                // the same runs: only the texts and marks that moved
  }
  // make the children of a like those of b, keeping the nodes in place (nothing removed and put back: nothing moves on
  // the page, in any browser); a box opened or closed by the user stays so
  function morph(a, b) {
    if (a.nodeType !== b.nodeType || a.nodeName !== b.nodeName) { a.replaceWith(b); return; }
    if (a.nodeType !== 1) { if (a.nodeValue !== b.nodeValue) a.nodeValue = b.nodeValue; return; }
    const keep = (n) => n === 'open' && a.tagName === 'DETAILS';
    [...a.attributes].forEach((x) => { if (!keep(x.name) && !b.hasAttribute(x.name)) a.removeAttribute(x.name); });
    [...b.attributes].forEach((x) => { if (!keep(x.name) && a.getAttribute(x.name) !== x.value) a.setAttribute(x.name, x.value); });
    morphKids(a, b);
  }
  function morphKids(a, b) {
    const ac = [...a.childNodes], bc = [...b.childNodes];
    bc.forEach((n, k) => { if (k < ac.length) morph(ac[k], n); else a.append(n); });
    for (let k = bc.length; k < ac.length; k++) ac[k].remove();
  }
  function tick(f) {                                                 // the times say "for 2 h 05" or "3 min ago": keep them true
    if (!f.el || !f.shown) return;
    f.el.querySelectorAll('[data-when]').forEach((el) => { const r = f.shown[+el.dataset.when]; if (r) el.textContent = state(r.st)[2]; });
  }

  // an error of a button of the page: under its introduction, until the next one
  function complain(m) {
    const p = $('page-err');
    p.innerHTML = `${ICON('invalide')}<span>${esc(m)}</span>`;
    p.hidden = false; p.scrollIntoView({ block: 'nearest' });
  }
  // ---------- Buttons ----------
  const cont = $('cont-dialog'), logd = $('log-dialog'), stopd = $('stop-dialog'), trashd = $('trash-dialog');
  // open a run in another page of the site, in this tab: references to its files (an address, a handle), or the files
  async function hand(page, list, dir) {
    try {
      const items = [];
      // a File itself is refused by Safari's storage: its content goes instead (an ArrayBuffer, which every browser keeps)
      for (const x of list) {
        if (x.url) items.push({ name: x.path.split('/').pop(), url: x.url, path: x.full, dir });
        else if (x.handle) items.push({ handle: x.handle, dir });
        else { const file = await x.file(); items.push({ name: file.name, data: await file.arrayBuffer(), dir }); }
      }
      await Oracle.send(page, items);
    } catch (e) {
      complain(`This browser could not open the run in ${page === 'analyse.html' ? 'Analyze' : 'Prepare'} (${e.message || e}). Drop the files there yourself, or use oracle serve.`);
    }
  }
  let rereading = null;                                              // the zone whose folder is chosen again (Firefox, Safari)
  $('zones').addEventListener('click', async (e) => {
    const zb = e.target.closest('[data-zact]');
    if (zb) {                                                        // the buttons of a zone header: not a click on the header
      e.preventDefault();
      const f = folders.find((x) => x.el === zb.closest('.fzone'));
      $('page-err').hidden = true;
      if (zb.dataset.zact === 'forget') forget(f);
      if (zb.dataset.zact === 'allow') allow(f);
      if (zb.dataset.zact === 'reread') { rereading = f; $('pick-dir').click(); }
      return;
    }
    const b = e.target.closest('[data-act]');
    if (!b) return;
    const f = folders.find((x) => x.id === +b.dataset.z), r = f && f.shown[+b.dataset.k], act = b.dataset.act;
    if (!r) return;
    if (act === 'continue') {
      $('cont-dir').textContent = (r.system ? r.system.split('/').pop() : f.name || 'the system') + '/';
      $('cont-cmd').textContent = `oracle continue ${r.dir.split('/').pop() || r.st.name}`;
      $('cont-copy').textContent = 'Copy the command';
      const here = !!(serve && f.serveId);
      $('cont-serve').hidden = !here; $('cont-terminal').hidden = here; $('cont-go').hidden = !here; $('cont-err').innerHTML = '';
      $('cont-host').textContent = serve ? serve.host : '';
      cont.dataset.folder = here ? f.serveId : ''; cont.dataset.run = r.dir; cont.dataset.key = runKey(f.id, r);
      $('cont-saved').textContent = r.saved ? dayOf(r.saved) : 'unknown';
      cont.showModal();
    } else if (act === 'stop') {
      // with oracle serve on the computer of the run: stopped from here, as oracle stop would; else, where it runs
      const here = !!(serve && f.serveId && r.st.host === serve.host);
      // the MCMC saves its state as it stops (stop.flag, M039); the Levenberg-Marquardt has nothing to save
      $('stop-saved').textContent = ['levenberg-marquardt', 'starting'].includes(r.st.phase) && !r.saved
        ? 'It is still in the Levenberg-Marquardt, with nothing to save yet. Once stopped, it can only be run again.'
        : 'It saves its state as it stops (dump.dat), and Continue the run takes it up again from there, whenever you want.';
      $('stop-terminal').hidden = here; $('stop-copy').hidden = here; $('stop-go').hidden = !here; $('stop-err').innerHTML = '';
      $('stop-dir').textContent = (r.system ? r.system.split('/').pop() : f.name || 'the system') + '/';
      $('stop-cmd').textContent = `oracle stop ${r.dir.split('/').pop() || r.st.name}`;
      $('stop-copy').textContent = 'Copy the command';
      stopd.dataset.folder = here ? f.serveId : ''; stopd.dataset.run = r.dir; stopd.dataset.key = runKey(f.id, r);
      stopd.showModal();
    } else if (act === 'open') {
      try { await post('api/open', { folder: f.serveId, run: r.dir }); }
      catch (err) { b.textContent = err.message; b.disabled = true; }
    } else if (act === 'trash') {
      $('trash-name').textContent = r.dir;
      $('trash-running').hidden = state(r.st)[0] !== 'running';
      $('trash-err').innerHTML = '';
      trashd.dataset.folder = f.serveId; trashd.dataset.run = r.dir;
      trashd.showModal();
    } else if (act === 'analyze') {
      hand('analyse.html', [r.has('results.dat.gz'), r.has(TRACES)].filter(Boolean), [f.name, r.dir].filter(Boolean).join('/').split('/').slice(-2).join('/'));
    } else if (act === 'analyze-partial') {
      hand('analyse.html', [r.has(PARTIAL) || r.has(TRACES), r.has(PARTIAL) && r.has(TRACES)].filter(Boolean), [f.name, r.dir].filter(Boolean).join('/').split('/').slice(-2).join('/'));
    } else if (act === 'prepare') {
      // the parameter file of the run, and the data files it names: in the folder of the run (a run since 2026-11-17
      // holds a copy of them), else in the folder of its system (the runs made before)
      const names = Object.values(r.st.setup.data || {}).flatMap((d) => String(d.file).split(', '));
      hand('prepare.html', [r.has(r.st.setup.file)].concat(names.map((n) => r.has(n) || r.inSys(n)).filter(Boolean)));
    } else if (act === 'log') {
      const file = await r.has('log.txt').file(), MAX = 200000;
      const text = file.size > MAX ? await file.slice(file.size - MAX).text() : await file.text();
      $('log-title').textContent = `${(r.dir || '').split('/').pop() || r.st.name}, log.txt`;
      $('log-note').textContent = file.size > MAX ? `The last ${big(Math.round(MAX / 1000))} kB of ${Oracle.formatBytes(file.size)}.` : '';
      // the counter of the MCMC (countok = n, one line each time): only the last of the lines that follow each other
      // (a count that goes up by one; where it starts again, the value it had reached stays)
      const out = [], CO = /^\s*countok =\s*(\d+)/;
      for (const l of text.split('\n')) {
        const m = CO.exec(l), p = m && out.length && CO.exec(out[out.length - 1]);
        if (p && +m[1] === +p[1] + 1) out[out.length - 1] = l; else out.push(l);
      }
      $('log-text').textContent = out.join('\n');
      logd.showModal();
      const pre = logd.querySelector('pre'); pre.scrollTop = pre.scrollHeight;   // the end, where the run is
    }
  });
  [['cont-copy', 'cont-cmd'], ['stop-copy', 'stop-cmd']].forEach(([b, c]) => $(b).addEventListener('click', async (e) => {
    try { await navigator.clipboard.writeText($(c).textContent); e.target.textContent = 'Copied'; }
    catch (err) { e.target.textContent = 'Select it above'; }
  }));
  $('cont-go').addEventListener('click', async () => {
    $('cont-go').disabled = true;
    try {
      await post('api/continue', { folder: cont.dataset.folder, run: cont.dataset.run });
      cont.close();
      ask('continue', cont.dataset.key);                             // the run writes its status again within seconds
    } catch (err) { $('cont-err').innerHTML = `<p class="msg err">${ICON('invalide')}<span>${esc(err.message)}</span></p>`; }
    $('cont-go').disabled = false;
  });
  [cont, logd].forEach((d) => d.addEventListener('click', (e) => { if (e.target === d) d.close(); }));

  $('stop-go').addEventListener('click', async () => {
    $('stop-go').disabled = true;
    try {
      await post('api/stop', { folder: stopd.dataset.folder, run: stopd.dataset.run });
      stopd.close();
      ask('stop', stopd.dataset.key);                                // the run writes stopped in its status.json
    } catch (err) { $('stop-err').innerHTML = `<p class="msg err">${ICON('invalide')}<span>${esc(err.message)}</span></p>`; }
    $('stop-go').disabled = false;
  });
  stopd.addEventListener('click', (e) => { if (e.target === stopd) stopd.close(); });
  $('trash-go').addEventListener('click', async () => {
    $('trash-go').disabled = true;
    try {
      await post('api/trash', { folder: trashd.dataset.folder, run: trashd.dataset.run });
      trashd.close();
      refreshLive();
    } catch (err) { $('trash-err').innerHTML = `<p class="msg err">${ICON('invalide')}<span>${esc(err.message)}</span></p>`; }
    $('trash-go').disabled = false;
  });
  trashd.addEventListener('click', (e) => { if (e.target === trashd) trashd.close(); });
  // the note of a run, changed in its box (oracle serve) when the field is left: in its note.txt (oracle/serve.py, note_run)
  $('zones').addEventListener('change', async (e) => {
    const t = e.target.closest('textarea.run-note');
    if (!t) return;
    const f = folders.find((x) => x.id === +t.dataset.z), r = f && f.shown[+t.dataset.k];
    if (!r) return;
    try { await post('api/note', { folder: f.serveId, run: r.dir, note: t.value }); refreshLive(); }
    catch (err) { complain(err.message); }
  });

  // ---------- Adding a folder ----------
  const canHandle = 'showDirectoryPicker' in window;
  // with oracle serve: the chooser of Oracle (layout.js), the path kept by oracle serve; else the chooser of the browser
  function choose(note, paths) {
    Oracle.choose({ title: 'Add a folder', note: note || 'The folder of a system, or a folder holding several systems.',
      dirs: true, needRuns: true, go: 'Add this folder', key: 'follow', paths, fallback: chooseLocal })
      .then((r) => r && addPath(r.dir)).catch((err) => complain(err.message));
  }
  function chooseLocal() {
    if (!canHandle) { rereading = null; $('pick-dir').click(); return; }
    window.showDirectoryPicker({ id: 'oracle-follow', mode: 'read' }).then(addHandle)
      .catch((e) => { if (e.name !== 'AbortError') { rereading = null; $('pick-dir').click(); } });
  }
  const pick = () => (serve && Oracle.served ? choose() : chooseLocal());
  $('open').addEventListener('click', pick);
  async function addPath(path) {
    const x = await post('api/folders', { path });
    const old = folders.find((f) => f.serveId === x.id);
    if (old) { old.el.open = true; old.el.scrollIntoView({ block: 'nearest' }); return; }
    add({ src: sources.serve(x), name: x.name, serveId: x.id, path: x.path });
  }
  $('pick-dir').addEventListener('change', (e) => {
    const l = e.target.files;
    if (l.length) {
      const src = sources.files(l);
      if (rereading && folders.includes(rereading)) { rereading.src = src; rereading.name = src.name; rereading.text = ''; refreshOne(rereading); }
      else add({ src, name: src.name });
    }
    rereading = null;
    e.target.value = '';
  });
  Oracle.dropZone($('drop'), (file) => add({ src: sources.one(file), name: null }));
  $('drop').addEventListener('click', (e) => { e.preventDefault(); e.stopImmediatePropagation(); pick(); }, true);
  $('drop').addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); e.stopImmediatePropagation(); pick(); } }, true);
  // a folder dropped anywhere on the page (the drop zone reads files only)
  document.addEventListener('dragover', (e) => e.preventDefault());
  document.addEventListener('drop', async (e) => {
    e.preventDefault();
    e.stopPropagation();
    $('drop').classList.remove('over');
    const item = [...(e.dataTransfer.items || [])].find((i) => i.kind === 'file');
    const file = e.dataTransfer.files[0];
    // read at once: the items are emptied after the event
    const handle = item && item.getAsFileSystemHandle ? item.getAsFileSystemHandle() : null;
    const entry = !handle && item && item.webkitGetAsEntry ? item.webkitGetAsEntry() : null;
    const h = handle && await handle;
    const dirName = h && h.kind === 'directory' ? h.name : entry && entry.isDirectory ? entry.name : null;
    if (serve && dirName) {                                          // its path, found by oracle serve from its name
      const { paths } = await api(`api/find?name=${encodeURIComponent(dirName)}`).catch(() => ({ paths: [] }));
      if (paths.length === 1) { addPath(paths[0]).catch((err) => complain(err.message)); return; }
      choose(paths.length ? `Several folders are named ${dirName}. Which one?` : `${dirName} was not found under your home folder. Choose it here.`, paths.length ? paths : null);
      return;
    }
    if (h && h.kind === 'directory') { addHandle(h); return; }
    if (entry && entry.isDirectory) { const src = sources.entry(entry); add({ src, name: src.name }); return; }
    if (file && /\.json$/i.test(file.name)) add({ src: sources.one(file), name: null });
  }, true);

  // the folders of the last visits (Chrome, Edge), as they were left; one the browser no longer allows waits for a click
  // oracle serve does not start at each login: a button does it (oracle serve start --login). The server stops, and
  // the system starts it again at once.
  async function atLogin() {
    const ask = () => api('api/login').catch(() => null), l = await ask();
    if (!l || l.login || !l.can) return;
    const note = $('serve-note').querySelector('span'), b = document.createElement('button');
    b.type = 'button'; b.className = 'linkish'; b.textContent = 'Start it at each login';
    note.append(' ', b);
    b.addEventListener('click', async () => {
      const end = (text) => { const s = document.createElement('span'); s.textContent = text; b.replaceWith(s); };
      b.disabled = true; b.textContent = 'Starting...';
      try { await api('api/login', { method: 'POST', body: '{}' }); } catch (e) { return end(`Error: ${e.message}`); }
      for (const t = Date.now(); Date.now() - t < 25000;) {
        await new Promise((r) => setTimeout(r, 700));
        const n = await ask();
        if (n && n.login && Date.now() - t > 4000) return end('It now starts at each login.');
      }
      end('Error: the system did not start it. Run oracle serve start --login in a terminal to see why.');
    });
  }
  (async () => {
    await Oracle.ready;
    serve = Oracle.hello;
    $('serve-note').innerHTML = serve
      ? `${ICON('valide')}<span>Read by <code>oracle serve</code> on ${esc(serve.host)}. The folders are kept by their path on that computer.</span>`
      : `${ICON('info')}<span>To follow the runs live and keep the folders, start <code>oracle serve</code> in a terminal and open the page it gives.</span>`;
    $('serve-note').hidden = false;
    if (serve) atLogin();
    // (asking needs a permission in some browsers: not asked for, only used when given)
    const net = !Oracle.local && navigator.permissions ? await navigator.permissions.query({ name: 'local-network-access' }).catch(() => null) : null;
    if (!serve && location.port !== '8765' && (!net || net.state === 'granted')) {
      // oracle serve may run on this computer while this page comes from elsewhere: then say where it is. A request
      // without CORS only says that something answers there, which is all that is needed.
      try {
        const c = new AbortController(); setTimeout(() => c.abort(), 1500);
        await fetch('http://localhost:8765/api/hello', { mode: 'no-cors', cache: 'no-store', signal: c.signal });
        $('serve-note').className = 'msg warn serve-note';
        $('serve-note').innerHTML = `${ICON('attention')}<span><code>oracle serve</code> runs on this computer. Open <a href="http://localhost:8765/follow.html">this page from it</a>, at <code>localhost:8765</code>, to keep your folders and read them in any browser.</span>`;
      } catch (e) { /* not running */ }
    }
    if (serve) {
      for (const x of (await api('api/folders')).reverse()) {
        await add({ src: sources.serve(x), name: x.name, serveId: x.id, path: x.path, closed: x.closed }, x.open);
      }
      return;
    }
    if (!canHandle) return;
    let kept = (await Oracle.store.get('follow-folders')) || [];
    const old = [await Oracle.store.get('follow-dir')].concat((await Oracle.store.get('follow-dirs')) || []).filter(Boolean);   // kept before
    if (!kept.length && old.length) kept = old.map((h) => ({ handle: h, open: true }));
    Oracle.store.del('follow-dir'); Oracle.store.del('follow-dirs');
    for (const k of kept.slice().reverse()) {                        // added from the last, so the first is on top
      const h = k.handle;
      if (!h || !h.queryPermission) continue;
      const ok = await h.queryPermission({ mode: 'read' }) === 'granted';
      await add({ src: ok ? sources.handle(h) : null, handle: h, name: h.name, locked: !ok, closed: k.closed }, k.open);
    }
    save();
  })();

  window.OracleFollow = { add, sources };                            // for the tests (a list of files in place of a folder)
})();
