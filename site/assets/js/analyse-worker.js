// Oracle site, Analyze page: background worker, so that the page stays fluid.
// 1. Reads the results file (gzip or not) as a stream, with progress, and parses the long line of the orbits into
//    a Float64Array (millions of numbers: GG Tau holds 42 million).
// 2. Reads the header written by io.f (data, distance, units, priors, ranges), as TransferData.py of the former
//    Python interface did, translated and checked against it, with the corrections noted where they are.
// 3. Hands the page the orbits as columns, for a random sample of them, with the best orbit (lowest chi2 of the
//    whole file) and the starting solution (the first orbit of the file: io.f stores PSTART first).
// Everything stays in the browser, without Python.
const thousands = (n) => String(n).replace(/\B(?=(\d{3})+(?!\d))/g, '\u202f');   // site convention: a narrow no-break space between thousands (SI)
const post = (type, data) => self.postMessage(Object.assign({ type }, data));

// ---------- File reading ----------
async function isGzip(file) {
  const b = new Uint8Array(await file.slice(0, 2).arrayBuffer());
  return b[0] === 0x1f && b[1] === 0x8b;
}

async function readResults(file) {
  let read = 0, lastPct = -1;
  const counter = new TransformStream({
    transform(chunk, ctrl) {
      read += chunk.byteLength;
      const pct = Math.floor(100 * read / file.size);
      if (pct !== lastPct) { lastPct = pct; post('progress', { pct, read, size: file.size }); }
      ctrl.enqueue(chunk);
    },
  });
  let stream = file.stream().pipeThrough(counter);
  if (await isGzip(file)) stream = stream.pipeThrough(new DecompressionStream('gzip'));
  const reader = stream.pipeThrough(new TextDecoderStream()).getReader();

  const lines = [];        // short lines (header, data of the system)
  let cur = '';            // current short line
  let data = null, n = 0;  // numbers of the long line of the orbits
  let ended = false;       // the line of the orbits is complete
  let tail = '';           // partial number at the end of a chunk
  const LONG = 1 << 16;    // a line longer than this is the line of the orbits

  function startData() {
    // The line before holds NbOrbits NbParams NbBodies
    const sizes = (lines[lines.length - 1] || '').trim().split(/\s+/).map(Number);
    const total = sizes.length === 3 && sizes.every(Number.isFinite) ? sizes[0] * sizes[1] * sizes[2] : 0;
    data = new Float64Array(total || 1 << 20);
  }
  function pushNumbers(text) {
    const parts = text.split(/\s+/);
    for (const t of parts) {
      if (!t) continue;
      let v = Number(t);
      if (Number.isNaN(v)) v = Number(t.replace(/[dD]/, 'E'));
      if (n === data.length) { const d2 = new Float64Array(data.length * 2); d2.set(data); data = d2; }
      data[n++] = v;
    }
  }

  while (true) {
    const { value, done } = await reader.read();
    if (done) break;
    let s = value;
    while (s.length) {
      if (data === null) {
        const k = s.indexOf('\n');
        if (k < 0) {
          cur += s; s = '';
          if (cur.length > LONG) { startData(); tail = cur; cur = ''; }
        } else {
          cur += s.slice(0, k); s = s.slice(k + 1);
          if (cur.length > LONG) { startData(); pushNumbers(cur); ended = true; }
          else lines.push(cur.replace(/\r$/, ''));
          cur = '';
        }
      } else if (!ended) {
        const k = s.indexOf('\n');
        const piece = tail + (k < 0 ? s : s.slice(0, k));
        if (k < 0) {
          const cut = piece.search(/\S*$/);       // keep the last (maybe partial) number
          pushNumbers(piece.slice(0, cut)); tail = piece.slice(cut); s = '';
        } else {
          pushNumbers(piece); tail = ''; ended = true; s = s.slice(k + 1);
        }
      } else {
        s = '';                                    // nothing expected after the line of the orbits
      }
    }
  }
  if (cur) lines.push(cur);
  if (data && !ended && tail) pushNumbers(tail);
  if (!data) {
    // Small file: the line of the orbits was short; it is the last line
    const last = lines.pop() || '';
    data = new Float64Array(last.trim().split(/\s+/).length || 1);
    pushNumbers(last);
  }
  return { lines, data: data.subarray(0, n) };
}

// ---------- Header ----------
const AU_KMS = 149597870.7 / 86400;          // au/day -> km/s
const MJUP_PER_MSUN = 1047.348644;           // as TransferData.py
const nums = (l) => l.trim().split(/\s+/).map((t) => { const v = Number(t); return Number.isNaN(v) ? Number(t.replace(/[dD]/, 'E')) : v; });

function parseHeader(lines) {
  // Without header (old files): only "NbOrbits NbParams NbBodies" before the orbits
  if (lines.length <= 1) {
    const [NbOrbits, NbParams, NbBodies] = nums(lines[0]).map(Math.round);
    return { header: false, NbOrbits, NbParams, NbBodies, shift: 0, gaiaNames: NbParams > 13 ? ['dRA', 'dDec', 'pmRA', 'pmDec', 'plx'].concat(Array.from({ length: NbParams - 18 }, (_, k) => 'gaia' + (k + 6))) : [] };
  }
  let c = 0;
  const l1 = nums(lines[c++]).map(Math.round), [Univ, , NbPlanets, , , JitterYN, NbPriors, NbRanges] = l1;
  // the traces of the chains (traces.dat.gz, M074): their layout after NLIM, chains, points per chain, first checks
  // kept in full, step between the next ones, sweeps per check, check at which the collection began (0 not yet)
  // MULTIPLA (io.f) : 0 when the masses are not fitted apart, one orbit without data of the central body, the column of
  // the mass then holding the total mass and m0 the value given
  const multipla = l1[3];
  const trace = l1.length >= 14 ? { nch: l1[8], nt: l1[9], n0: l1[10], step: l1[11], sweeps: l1[12], charv: l1[13] } : null;
  const l2 = nums(lines[c++]);
  const isData = l2.slice(0, 6).map(Math.round);
  const [gaiaJitter, gaiaColour] = isData.length >= 6 ? isData.slice(4, 6) : [0, 0];
  // flux fraction of each companion (G014), absent from older files; then, when one is fitted (G024), the sigma of the
  // normal law of each (0 fixed), the free ones being columns of the Gaia block
  const gaiaBeta = l2.slice(6, 6 + NbPlanets), gaiaBetaSig = l2.slice(6 + NbPlanets, 6 + 2 * NbPlanets);
  // a 4th number, SIGPLX, when the parallax is fitted without Gaia (G018, G020 ; -1 without a prior on it): each orbit
  // then ends with a column of the parallax (mas)
  const l3 = nums(lines[c++]), [jdOffset, distPc, plxMas] = l3, plxFree = l3.length >= 4, sigPlx = plxFree ? l3[3] : null;
  const [nGaia, nStarRV] = nums(lines[c++]).map(Math.round);
  const shift = jdOffset - 2400000.5;          // times of the file are JD - JDOffset: to MJD
  const gaia = [], rv = [], rel = [], rvp = [];
  for (let q = 0; q < nGaia; q++) { const [t, w, s, psi, f, col] = nums(lines[c++]); gaia.push({ t: t + shift, w, s, psi, f, col: col || 0 }); }
  // the star's velocities are in au/day in the file, like the companions' (io.f, 1126); TransferData.py did not convert them
  for (let q = 0; q < nStarRV; q++) { const [t, v, s] = nums(lines[c++]); rv.push({ t: t + shift, v: v * AU_KMS, s: s * AU_KMS }); }
  const nAstrom = nums(lines[c++]).map(Math.round), nRV = nums(lines[c++]).map(Math.round);
  for (let j = 0; j < NbPlanets; j++) {
    // relative positions in au (io.f divides by the parallax when it reads them): mas for the page
    for (let q = 0; q < (nAstrom[j] || 0); q++) { const [t, x, y, sx, sy, rho] = nums(lines[c++]); rel.push({ j: j + 1, t: t + shift, dec: x * plxMas, ra: y * plxMas, sdec: sx * plxMas, sra: sy * plxMas, rho: rho || 0 }); }
    for (let q = 0; q < (nRV[j] || 0); q++) { const [t, v, s] = nums(lines[c++]); rvp.push({ j: j + 1, t: t + shift, v: v * AU_KMS, s: s * AU_KMS }); }
  }
  // mass unit of each companion: the value of the unit in the code (G = 1, days, au)
  // (0 in runs continued with an old binary, see CLAUDE.md: taken as Mjup; TransferData.py stops there)
  const munit = nums(lines[c++]).map((u) => (Math.abs(u - 2.9591220828559115e-4) < 1e-9 ? 'Msun' : 'Mjup'));
  const priors = [];
  for (let q = 0; q < NbPriors - NbPlanets; q++) {
    const typ = nums(lines[c++]), coefM = nums(lines[c++]), coefCM = nums(lines[c++]), [unit, mean, sdev, min, max] = nums(lines[c++]);
    priors.push({ typ, coefM, coefCM, unit, mean, sdev, min, max });
  }
  const ranges = [];
  for (let q = 0; q < NbRanges; q++) ranges.push(nums(lines[c++]));
  const [NbOrbits, NbParams, NbBodies] = nums(lines[c++]).map(Math.round);
  const betaFree = gaiaBetaSig.map((x, j) => (x > 0 ? 'beta' + (j + 1) : null)).filter(Boolean);
  const gaiaNames = isData[3] ? ['dRA', 'dDec', 'pmRA', 'pmDec', 'plx'].concat(gaiaColour ? ['dnu'] : [], betaFree, gaiaJitter ? ['JitGaia'] : []) : [];
  return { header: true, universal: Univ === 2, jitter: !!JitterYN, isData, gaiaJitter, gaiaColour, gaiaBeta, gaiaBetaSig, jdOffset, shift, distPc, plxMas, plxFree, sigPlx,
    munit, priors, ranges, NbOrbits, NbParams, NbBodies, gaiaNames, trace, multipla,
    data: { rel, rv, rvp, gaia }, ndata: nGaia + nStarRV + 2 * nAstrom.reduce((a, b) => a + b, 0) + nRV.reduce((a, b) => a + b, 0) };
}

// ---------- Columns ----------
// The orbits: Data(body, parameter, orbit), in the order of io.f (STORE_SOLUTION): a, P, e, w, i, W, tp, m,
// [V0, Jitter,] m0, chi2, map (13 columns, or 11 without radial velocities), then the Gaia parameters.
let H = null, DATA = null, COLS = null;
function describe() {
  const nb = H.NbParams - H.gaiaNames.length - (H.plxFree ? 1 : 0);
  if (nb !== 11 && nb !== 13) throw new Error(`${H.NbParams} columns per orbit, where 11 or 13 were expected plus ${H.gaiaNames.length} for Gaia${H.plxFree ? ' and 1 for the parallax' : ''}.`);
  const N = H.NbOrbits, at = (j, p) => (j * H.NbParams + p) * N;     // start of a column in DATA
  const base = nb === 13 ? { a: 0, P: 1, e: 2, w: 3, i: 4, W: 5, tp: 6, m: 7, V0: 8, Jitter: 9, m0: 10, chi2: 11 } : { a: 0, P: 1, e: 2, w: 3, i: 4, W: 5, tp: 6, m: 7, m0: 8, chi2: 9 };
  // one mass unit for every companion: Mjup if they differ (as TransferData.py)
  const units = H.header ? H.munit.slice(0, H.NbBodies) : [];
  const massUnit = !units.length ? 'Mjup' : units.every((u) => u === units[0]) ? units[0] : 'Mjup';
  const nt = Math.min(N, 1000);
  let tpMean = 0; for (let k = 0; k < nt; k++) tpMean += DATA[at(0, base.tp) + k] / nt;
  const tpShift = tpMean > 2400000.5 ? -2400000.5 : (H.shift || 0);
  const deg = (x) => ((x * 180 / Math.PI) % 360 + 360) % 360;
  const cols = [];
  for (let j = 0; j < H.NbBodies; j++) {
    const k = String(j + 1), conv = units[j] === 'Msun' && massUnit === 'Mjup' ? MJUP_PER_MSUN : 1;
    const e0 = at(j, base.e);
    // universal variables: the file holds q and P_q (TransferData.py)
    const uni = (x, q) => (H.universal ? x / (1 - DATA[e0 + q]) : x);
    const uniP = (x, q) => (H.universal ? x / Math.pow(1 - DATA[e0 + q], 1.5) : x);
    cols.push(['P' + k, at(j, base.P), (x, q) => uniP(x, q) / 365.25], ['a' + k, at(j, base.a), uni], ['e' + k, e0, null],
      ['i' + k, at(j, base.i), (x) => x * 180 / Math.PI], ['W' + k, at(j, base.W), deg], ['w' + k, at(j, base.w), deg],
      ['tp' + k, at(j, base.tp), (x) => x + tpShift], ['m' + k, at(j, base.m), conv === 1 ? null : (x) => x * conv]);
  }
  cols.push(['m0', at(0, base.m0), null], ['chi2', at(0, base.chi2), null]);
  if (nb === 13 && H.header && H.isData[1]) { cols.push(['V0', at(0, base.V0), null]); if (H.jitter) cols.push(['Jitter', at(0, base.Jitter), null]); }
  H.gaiaNames.forEach((nm, q) => cols.push([nm, at(0, nb + q), null]));
  if (H.plxFree) cols.push(['plx', at(0, H.NbParams - 1), null]);      // the free parallax, last column (the same for every orbit)
  // 11 columns: no radial velocity, (Ω, ω) and (Ω + 180°, ω + 180°) both stored (io.f doubles the solutions): folded mod 180°
  // no radial velocity (of the central body, ISDATA(2), or of a companion, ISDATA(3)): (Ω, ω) known modulo 180°; the
  // former doubled files had 11 columns, the files of one copy (M067) keep 13
  const noRV = nb === 11 || (H.header && !H.isData[1] && !H.isData[2]);
  return { cols, massUnit, foldAngles: noRV };
}
const value = (c, q) => { const x = DATA[c[1] + q]; return c[2] ? c[2](x, q) : x; };

// Without radial velocities, (Ω, ω) and (Ω + 180°, ω + 180°) fit equally well, and the run writes every model
// 2^NbBodies times, once per choice of each orbit (io.f). The page folds the angles to 180°, so the copies add nothing:
// one model in STRIDE is kept, the first of each group (tested on the first groups: same χ² and same e everywhere).
let STRIDE = 1;
function copies() {
  if (!COLS.foldAngles || H.NbBodies > 6) return 1;
  const G = 2 ** H.NbBodies, N = H.NbOrbits, groups = Math.floor(N / G);
  if (groups < 2) return 1;
  const keys = COLS.cols.filter((c) => c[0] === 'chi2' || /^e\d+$/.test(c[0]));
  for (let g = 0; g < Math.min(groups, 300); g++) {
    for (const c of keys) for (let r = 1; r < G; r++) if (DATA[c[1] + g * G + r] !== DATA[c[1] + g * G]) return 1;
  }
  return G;
}
// a random sample of n orbits (all of them if n is larger), drawn with a fixed seed, so that it never moves
function sampleIndices(n) {
  const N = Math.floor(H.NbOrbits / STRIDE); let s = 20261118;
  const rnd = () => ((s = (s * 1664525 + 1013904223) >>> 0) / 4294967296);
  const p = new Uint32Array(N); for (let k = 0; k < N; k++) p[k] = k;
  const m = Math.min(n, N);
  for (let k = 0; k < m; k++) { const r = k + Math.floor(rnd() * (N - k)); const t = p[k]; p[k] = p[r]; p[r] = t; }
  const out = p.subarray(0, m); if (STRIDE > 1) for (let k = 0; k < m; k++) out[k] *= STRIDE;
  return out;
}
function sendSample(n, ordered) {
  // the traces: every orbit after the starting solution, in the order of the file (chain after chain)
  const idx = ordered ? Uint32Array.from({ length: H.NbOrbits - 1 }, (_, k) => k + 1) : sampleIndices(n), m = idx.length, out = new Float64Array(COLS.cols.length * m);
  COLS.cols.forEach((c, i) => { for (let q = 0; q < m; q++) out[i * m + q] = value(c, idx[q]); });
  self.postMessage({ type: 'sample', n: m, cols: out }, [out.buffer]);
}

// ---------- Messages ----------
self.onmessage = async (e) => {
  if (e.data.sample) {                                        // another size of sample, from the file already read
    try { sendSample(e.data.sample); } catch (err) { post('error', { message: String(err && err.message || err) }); }
    return;
  }
  const { file } = e.data;
  try {
    post('stage', { stage: 'read', text: `Reading ${file.name}…` });
    const t0 = performance.now();
    const { lines, data } = await readResults(file);
    // A results file ends with the line "NbOrbits NbParams NbBodies" and the line of the orbits, which holds their
    // product of numbers. Anything else (a data file, a text) is told plainly.
    const sizes = (lines[lines.length - 1] || '').trim().split(/\s+/).map(Number);
    if (!(sizes.length === 3 && sizes.every((x) => Number.isInteger(x) && x >= 1)) || !data.length || data.some(Number.isNaN)) {
      throw new Error(`${file.name} is not a results file of Oracle. Drop the results file written by oracle run (.dat or .dat.gz).`);
    }
    const expected = sizes[0] * sizes[1] * sizes[2];
    if (data.length < expected) throw new Error(`${file.name} is cut short, with ${thousands(data.length)} numbers out of ${thousands(expected)}.`);
    post('stage', { stage: 'read-done', text: `${thousands(data.length)} numbers read in ${((performance.now() - t0) / 1000).toFixed(1)} s` });

    post('stage', { stage: 'analyse', text: 'Analyzing…' });
    try { H = parseHeader(lines); } catch (err) { throw new Error(`The header of ${file.name} could not be read (${err.message}).`); }
    DATA = data;
    COLS = describe();
    STRIDE = e.data.ordered ? 1 : copies();
    const names = COLS.cols.map((c) => c[0]), ic = COLS.cols.find((c) => c[0] === 'chi2');
    let best = 0; for (let q = 1; q < H.NbOrbits; q++) if (DATA[ic[1] + q] < DATA[ic[1] + best]) best = q;
    const at = (q) => Object.fromEntries(COLS.cols.map((c) => [c[0], value(c, q)]));
    const { data: d, munit, ...rest } = H;
    post('result', { info: Object.assign(rest, { names, massUnit: COLS.massUnit, foldAngles: COLS.foldAngles, best: at(best), lm: at(0), bestIndex: best, NbOrbits: Math.floor(H.NbOrbits / STRIDE), copies: STRIDE, data: d || { rel: [], rv: [], rvp: [], gaia: [] } }) });
    sendSample(e.data.n || 50000, e.data.ordered);
  } catch (err) {
    post('error', { message: String(err && err.message || err) });
  }
};
