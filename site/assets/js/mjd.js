// Oracle site, documentation: date <-> MJD converter (Gregorian calendar; Meeus, Astronomical Algorithms, ch. 7),
// and the link to the epoch astrometry of a Gaia DR4 source in the archive.
(function () {
  const id = document.getElementById('gg-id'), go = document.getElementById('gg-go'), msg = document.getElementById('gg-msg');
  if (!id || !go) return;
  // the archive allows no request from another site: with oracle serve, Search asks it through oracle serve, says what
  // it found, and Download saves the file under its name; online, Search is off and Download is a link to the archive
  const look = document.getElementById('gg-look');
  const ARCHIVE = (s) => `https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_ASTROMETRY&ID=Gaia+DR4+${s}&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA&RELEASE=Gaia+DR4`;
  // the comment under the field, with the icon of Prepare: found (ok), none (err), not checked (warn)
  const ICON = (n) => `<svg class="ic" viewBox="0 0 24 24" aria-hidden="true"><circle class="ring" cx="12" cy="12" r="10.6"/><use href="#i-${n}"/></svg>`;
  const esc = (t) => String(t).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  const say = (t, kind) => {
    msg.className = 'msg small' + (kind ? ' ' + kind : ' muted');
    msg.innerHTML = t ? (kind ? ICON({ ok: 'valide', err: 'invalide', warn: 'attention' }[kind]) : '') + `<span>${esc(t)}</span>` : '';
  };
  const looking = () => { say(''); msg.innerHTML = '<span>Looking in the Gaia archive<span class="dots"><i>.</i><i>.</i><i>.</i></span></span>'; };
  const can = (ok) => go.setAttribute('aria-disabled', ok ? 'false' : 'true');
  let got = null, asked = 0, served = false;
  const sid = () => { const s = id.value.replace(/\s/g, ''); return /^\d{1,20}$/.test(s) ? s : ''; };
  // typed or changed: what was said of the former source_id goes
  function set() {
    const s = sid();
    asked++; got = null; say('');
    look.disabled = !served || !s;
    if (served || !s) { go.removeAttribute('href'); can(false); }
    else { go.href = ARCHIVE(s); can(true); }                         // online: the link, not checked
  }
  async function search() {
    const s = sid(), n = ++asked;
    if (!served || !s) return;
    got = null; go.removeAttribute('href'); can(false);
    look.disabled = true;                                            // one request at a time
    looking();
    let r;
    try { r = await Oracle.api('api/gaia?source_id=' + s); } catch (e) { r = { error: e.message }; }
    if (n !== asked) return;                                         // typed over meanwhile (Search is on again)
    look.disabled = false;
    if (r.error) { say(`Not checked, ${r.error}.`, 'warn'); go.href = ARCHIVE(s); can(true); return; }
    if (!r.transits) return say('No epoch astrometry under this source_id, which may differ from DR3.', 'err');
    got = r;
    say(`${r.transits} transits of epoch astrometry in Gaia DR4.`, 'ok');
    can(true);
  }
  go.addEventListener('click', (e) => {
    if (!got) return;                                                // the link to the archive
    e.preventDefault();
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([got.csv], { type: 'text/csv' }));
    a.download = `gaia_dr4_epoch_astrometry_${got.source_id}.csv`;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  });
  look.addEventListener('click', search);
  id.addEventListener('input', set);
  id.addEventListener('keydown', (e) => {
    if (e.key !== 'Enter') return;
    if (!look.disabled) search(); else if (go.getAttribute('aria-disabled') === 'false') go.click();
  });
  set();
  Oracle.ready.then((ok) => { served = !!ok; set(); });
})();
(function () {
  const $ = (id) => document.getElementById(id);
  if (!$('mjd-tool')) return;
  function toMJD(y, m, d) {                                           // d may carry a fraction of a day
    if (m <= 2) { y -= 1; m += 12; }
    const a = Math.floor(y / 100), b = 2 - a + Math.floor(a / 4);
    return Math.floor(365.25 * (y + 4716)) + Math.floor(30.6001 * (m + 1)) + d + b - 1524.5 - 2400000.5;
  }
  function fromMJD(mjd) {
    const jd = mjd + 2400000.5 + 0.5, z = Math.floor(jd), f = jd - z;
    const al = Math.floor((z - 1867216.25) / 36524.25), A = z + 1 + al - Math.floor(al / 4);
    const B = A + 1524, C = Math.floor((B - 122.1) / 365.25), D = Math.floor(365.25 * C), E = Math.floor((B - D) / 30.6001);
    const d = B - D - Math.floor(30.6001 * E) + f, m = E < 14 ? E - 1 : E - 13, y = m > 2 ? C - 4716 : C - 4715;
    return [y, m, d];
  }
  const clean = (x) => String(Math.round(x * 1e6) / 1e6);
  // a date that does not exist (31 February, month 13) gives no MJD and says why, instead of rolling over
  const daysIn = (y, m) => [31, (y % 4 === 0 && y % 100 !== 0) || y % 400 === 0 ? 29 : 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31][m - 1];
  const say = (t) => { const el = $('cv-msg'); if (el) { el.textContent = t; el.hidden = !t; } };
  const fromDate = () => {
    const d = parseFloat($('cv-d').value), m = parseInt($('cv-m').value, 10), y = parseInt($('cv-y').value, 10);
    if ([d, m, y].some(isNaN)) { $('cv-mjd').value = ''; say(''); return; }
    if (m < 1 || m > 12) { $('cv-mjd').value = ''; say('The month goes from 1 to 12.'); return; }
    if (d < 1 || d >= daysIn(y, m) + 1) { $('cv-mjd').value = ''; say(`This month has ${daysIn(y, m)} days.`); return; }
    say('');
    $('cv-mjd').value = clean(toMJD(y, m, d));
  };
  const fromMjd = () => {
    const x = parseFloat($('cv-mjd').value); if (isNaN(x)) return;
    say('');
    const [y, m, d] = fromMJD(x); $('cv-y').value = y; $('cv-m').value = m; $('cv-d').value = clean(d);
  };
  ['cv-d', 'cv-m', 'cv-y'].forEach((id) => $(id).addEventListener('input', fromDate));
  $('cv-mjd').addEventListener('input', fromMjd);
  fromDate();
})();
