// Oracle site, documentation: date <-> MJD converter (Gregorian calendar; Meeus, Astronomical Algorithms, ch. 7).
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
