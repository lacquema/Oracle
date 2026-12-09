// Oracle site: header, footer, theme and offline support, shared by every page.
// Each page sets <html data-root="..."> (path to the site root) and <body data-page="...">.

(function () {
  const root = document.documentElement.dataset.root || './';
  const page = document.body.dataset.page || '';
  const VERSION = '0.1.0b8';                          // of Oracle, written by publier.sh version

  // ----- Width of a classic scrollbar (0 with overlay scrollbars), so full-width pieces reach the edge exactly -----
  const setSbw = () => document.documentElement.style.setProperty('--sbw', (window.innerWidth - document.documentElement.clientWidth) + 'px');
  setSbw(); window.addEventListener('resize', setSbw);

  // ----- Theme (light / dark / system), remembered per browser -----
  function getStoredTheme() {
    try { return localStorage.getItem('oracle-theme'); } catch (e) { return null; }
  }
  function storeTheme(t) {
    try { t ? localStorage.setItem('oracle-theme', t) : localStorage.removeItem('oracle-theme'); } catch (e) { /* private mode */ }
  }
  function applyTheme(t) {
    const html = document.documentElement;
    html.classList.add('theme-switching');            // every colour changes at once, no fade (style.css)
    if (t) html.dataset.theme = t;
    else delete html.dataset.theme;
    void html.offsetWidth;                            // let the new colours apply before transitions come back
    requestAnimationFrame(() => requestAnimationFrame(() => html.classList.remove('theme-switching')));
  }
  const stored = getStoredTheme();
  if (stored) applyTheme(stored);

  function currentIsDark() {
    const t = document.documentElement.dataset.theme;
    if (t) return t === 'dark';
    return window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches;
  }

  // ----- Icons of the charter: SVG symbols in currentColor, used as
  // <svg class="ic" viewBox="0 0 24 24"><circle class="ring" cx="12" cy="12" r="10.6"/><use href="#i-NAME"/></svg>
  const ICONS = '<svg width="0" height="0" style="position:absolute" aria-hidden="true"><defs><path id="i-star4" d="M0 -2.4 L.6 -.6 L2.4 0 L.6 .6 L0 2.4 L-.6 .6 L-2.4 0 L-.6 -.6 Z"/></defs><symbol id="i-astrometrie" viewBox="0 0 24 24"><use href="#i-star4" transform="translate(10.2 13.8)" fill="currentColor" stroke="none"/><path d="M7.6 10.6 Q10.6 6.2 15.4 7.6" stroke-dasharray="0.1 2.3"/><circle cx="16.4" cy="10.6" r="1.5" fill="currentColor" stroke="none"/><path d="M15.4 7.6 Q16.6 8.4 16.5 9.2" /></symbol><symbol id="i-vitesses" viewBox="0 0 24 24"><path d="M6.2 12 C8 7.2 10 7.2 12 12 C14 16.8 16 16.8 17.8 12"/><circle cx="8.4" cy="9.2" r="1.05" fill="currentColor" stroke="none"/><circle cx="12" cy="12" r="1.05" fill="currentColor" stroke="none"/><circle cx="15.6" cy="14.8" r="1.05" fill="currentColor" stroke="none"/></symbol><symbol id="i-gaia" viewBox="0 0 24 24"><path d="M5.56 12.86 L5.52 12.88 L5.47 12.92 L5.44 12.96 L5.41 13.01 L5.38 13.07 L5.37 13.14 L5.36 13.21 L5.35 13.30 L5.36 13.38 L5.37 13.48 L5.39 13.57 L5.42 13.68 L5.46 13.78 L5.50 13.89 L5.56 14.00 L5.62 14.11 L5.69 14.21 L5.77 14.32 L5.86 14.43 L5.96 14.53 L6.06 14.64 L6.17 14.73 L6.29 14.83 L6.41 14.91 L6.54 14.99 L6.68 15.07 L6.82 15.14 L6.96 15.20 L7.11 15.25 L7.26 15.29 L7.42 15.32 L7.57 15.35 L7.73 15.36 L7.89 15.37 L8.04 15.36 L8.20 15.35 L8.35 15.32 L8.51 15.29 L8.66 15.24 L8.80 15.18 L8.95 15.12 L9.08 15.04 L9.22 14.96 L9.34 14.87 L9.46 14.77 L9.58 14.66 L9.69 14.54 L9.78 14.42 L9.88 14.29 L9.96 14.16 L10.04 14.02 L10.10 13.88 L10.16 13.73 L10.21 13.59 L10.25 13.44 L10.29 13.29 L10.31 13.14 L10.33 12.99 L10.34 12.84 L10.34 12.70 L10.33 12.56 L10.31 12.42 L10.29 12.29 L10.27 12.16 L10.23 12.04 L10.19 11.92 L10.15 11.81 L10.10 11.71 L10.05 11.62 L9.99 11.54 L9.94 11.46 L9.88 11.40 L9.82 11.34 L9.76 11.30 L9.69 11.26 L9.63 11.24 L9.58 11.22 L9.52 11.22 L9.47 11.22 L9.42 11.24 L9.37 11.27 L9.33 11.30 L9.29 11.34 L9.26 11.40 L9.24 11.46 L9.22 11.52 L9.21 11.60 L9.21 11.68 L9.21 11.77 L9.22 11.86 L9.24 11.96 L9.27 12.06 L9.31 12.16 L9.36 12.27 L9.41 12.38 L9.47 12.49 L9.55 12.60 L9.63 12.71 L9.71 12.81 L9.81 12.92 L9.91 13.02 L10.02 13.12 L10.14 13.21 L10.27 13.30 L10.40 13.38 L10.53 13.45 L10.67 13.52 L10.82 13.58 L10.96 13.63 L11.12 13.67 L11.27 13.71 L11.43 13.73 L11.58 13.75 L11.74 13.75 L11.90 13.75 L12.05 13.73 L12.21 13.71 L12.36 13.67 L12.51 13.62 L12.66 13.57 L12.80 13.50 L12.94 13.43 L13.07 13.34 L13.20 13.25 L13.32 13.15 L13.43 13.04 L13.54 12.93 L13.64 12.80 L13.73 12.68 L13.81 12.54 L13.89 12.40 L13.96 12.26 L14.02 12.12 L14.07 11.97 L14.11 11.82 L14.14 11.67 L14.17 11.52 L14.18 11.37 L14.19 11.23 L14.19 11.08 L14.18 10.94 L14.17 10.80 L14.15 10.67 L14.12 10.54 L14.09 10.42 L14.05 10.30 L14.00 10.20 L13.95 10.10 L13.90 10.00 L13.85 9.92 L13.79 9.85 L13.73 9.78 L13.67 9.73 L13.61 9.68 L13.55 9.65 L13.49 9.62 L13.43 9.61 L13.37 9.60 L13.32 9.61 L13.27 9.62 L13.22 9.65 L13.18 9.68 L13.15 9.73 L13.12 9.78 L13.09 9.84 L13.07 9.91 L13.06 9.98 L13.06 10.06 L13.06 10.15 L13.08 10.25 L13.10 10.34 L13.13 10.44 L13.16 10.55 L13.21 10.66 L13.26 10.76 L13.33 10.87 L13.40 10.98 L13.48 11.09 L13.57 11.20 L13.66 11.30 L13.77 11.40 L13.88 11.50 L14.00 11.59 L14.12 11.68 L14.25 11.76 L14.38 11.84 L14.52 11.90 L14.67 11.96 L14.82 12.02 L14.97 12.06 L15.12 12.09 L15.28 12.12 L15.44 12.13 L15.59 12.14 L15.75 12.13 L15.91 12.11 L16.06 12.09 L16.21 12.05 L16.36 12.01 L16.51 11.95 L16.65 11.89 L16.79 11.81 L16.92 11.73 L17.05 11.64 L17.17 11.53 L17.29 11.43 L17.39 11.31 L17.49 11.19 L17.58 11.06 L17.67 10.93 L17.74 10.79 L17.81 10.65 L17.87 10.50 L17.92 10.35 L17.96 10.21 L17.99 10.06 L18.02 9.91 L18.03 9.76 L18.04 9.61 L18.04 9.47 L18.04 9.32 L18.02 9.19 L18.00 9.05 L17.97 8.93 L17.94 8.80 L17.90 8.69 L17.86 8.58 L17.81 8.48 L17.76 8.39 L17.70 8.31 L17.64 8.23 L17.58 8.17 L17.52 8.11 L17.46 8.07 L17.40 8.03 L17.34 8.01 L17.28 7.99 L17.23 7.99 L17.17 7.99 L17.12 8.01" stroke-width="1.3"/></symbol><symbol id="i-orbites" viewBox="0 0 24 24"><circle cx="12" cy="12" r="6"/><circle cx="12" cy="12" r="3"/><circle cx="12" cy="12" r=".9" fill="currentColor" stroke="none"/><circle cx="16.24" cy="7.76" r="1.75" fill="currentColor" stroke="none"/><circle cx="9" cy="12" r="1.4" fill="currentColor" stroke="none"/></symbol><symbol id="i-disque" viewBox="0 0 24 24"><circle cx="12" cy="12" r="2.3"/><circle cx="12" cy="5.2" r="0.80" fill="currentColor" stroke="none"/><circle cx="16.6" cy="6.6" r="0.72" fill="currentColor" stroke="none"/><circle cx="18.9" cy="10.6" r="0.87" fill="currentColor" stroke="none"/><circle cx="18.4" cy="15.2" r="0.72" fill="currentColor" stroke="none"/><circle cx="15.2" cy="18.4" r="0.80" fill="currentColor" stroke="none"/><circle cx="10.4" cy="19" r="0.72" fill="currentColor" stroke="none"/><circle cx="6.4" cy="16.6" r="0.87" fill="currentColor" stroke="none"/><circle cx="5" cy="12.4" r="0.72" fill="currentColor" stroke="none"/><circle cx="5.9" cy="8.1" r="0.80" fill="currentColor" stroke="none"/><circle cx="9" cy="5.9" r="0.65" fill="currentColor" stroke="none"/><circle cx="16.2" cy="13.6" r="0.61" fill="currentColor" stroke="none"/><circle cx="8.2" cy="14.2" r="0.61" fill="currentColor" stroke="none"/><circle cx="14.6" cy="9.0" r="0.58" fill="currentColor" stroke="none"/><circle cx="9.4" cy="9.9" r="0.55" fill="currentColor" stroke="none"/></symbol><symbol id="i-preparer" viewBox="0 0 24 24"><path d="M7.5 9 H16.5 M7.5 12 H16.5 M7.5 15 H16.5"/><circle cx="10" cy="9" r="1.35" fill="currentColor" stroke="none"/><circle cx="14.2" cy="12" r="1.35" fill="currentColor" stroke="none"/><circle cx="11.2" cy="15" r="1.35" fill="currentColor" stroke="none"/></symbol><symbol id="i-lancer" viewBox="0 0 24 24"><path d="M10.2 8.4 L15.8 12 L10.2 15.6 Z" fill="currentColor"/></symbol><symbol id="i-suivre" viewBox="0 0 24 24"><circle cx="12" cy="12" r="5.4"/><path d="M12 9 V12 L14.1 13.3"/></symbol><symbol id="i-donnees" viewBox="0 0 24 24"><path d="M7.5 12.3 V17.1 M12 7.2 V12.8 M16.5 9.9 V14.7"/><circle cx="7.5" cy="14.7" r="1.5" fill="currentColor" stroke="none"/><circle cx="12" cy="10" r="1.5" fill="currentColor" stroke="none"/><circle cx="16.5" cy="12.3" r="1.5" fill="currentColor" stroke="none"/></symbol><symbol id="i-analyser" viewBox="0 0 24 24"><path d="M7.5 7.5 V16.5 H16.5"/><path d="M9.2 14.4 L11.4 11.6 L13.4 13 L16 9.6"/></symbol><symbol id="i-orbite" viewBox="0 0 24 24"><ellipse cx="12" cy="12" rx="6" ry="3.5"/><circle cx="12" cy="12" r=".95" fill="currentColor" stroke="none"/><circle cx="17.4" cy="10.5" r="1.25" fill="currentColor" stroke="none"/></symbol><symbol id="i-compagnon" viewBox="0 0 24 24"><circle cx="12" cy="12" r="3.4"/><path d="M8.7 12.9 C6 14 5.4 15.2 6.8 15.3 C8.6 15.5 12.6 14.2 15.6 12.4 C18.4 10.7 18.9 9.2 17 9.1 C16.4 9.1 15.8 9.2 15.2 9.4"/></symbol><symbol id="i-etoile" viewBox="0 0 24 24"><circle cx="12" cy="12" r="2.3"/><path d="M12 6.4 V7.9 M12 16.1 V17.6 M6.4 12 H7.9 M16.1 12 H17.6 M8 8 L9.1 9.1 M14.9 14.9 L16 16 M8 16 L9.1 14.9 M14.9 9.1 L16 8"/></symbol><symbol id="i-instrument" viewBox="0 0 24 24"><path d="M7.6 12.4 L15 8.2 L16.2 10.3 L8.8 14.5 Z"/><path d="M16.6 7.6 L17.8 9.7"/><path d="M12.2 12.6 L10.4 16.8 M12.2 12.6 L14 16.8"/></symbol><symbol id="i-fixe" viewBox="0 0 24 24"><rect x="8.4" y="11.2" width="7.2" height="5.6" rx="1.1"/><path d="M10 11.2 V9.6 A2 2 0 0 1 14 9.6 V11.2"/><circle cx="12" cy="14" r=".8" fill="currentColor" stroke="none"/></symbol><symbol id="i-borne" viewBox="0 0 24 24"><path d="M9 8.6 H7.6 V15.4 H9 M15 8.6 H16.4 V15.4 H15"/><path d="M9.8 12 H14.2" stroke-dasharray="0.1 2.2"/><circle cx="13.2" cy="12" r="1.5" fill="currentColor" stroke="none"/></symbol><symbol id="i-masse" viewBox="0 0 24 24"><path d="M12 7.6 V16.4 M9.4 16.4 H14.6 M7.4 9.4 H16.6"/><path d="M7.4 9.6 L6 12.6 H8.8 Z M16.6 9.6 L15.2 12.6 H18 Z"/></symbol><symbol id="i-distance" viewBox="0 0 24 24"><path d="M7 9.6 V14.4 M17 9.6 V14.4 M7.6 12 H16.4 M9.4 10.6 L7.8 12 L9.4 13.4 M14.6 10.6 L16.2 12 L14.6 13.4"/></symbol><symbol id="i-resultat" viewBox="0 0 24 24"><path d="M9 17 V7.2"/><path d="M9 7.6 H15.8 L14.2 10.2 L15.8 12.8 H9 Z" fill="currentColor"/></symbol><symbol id="i-reference" viewBox="0 0 24 24"><path d="M12 9 C10.6 8 8.6 7.8 7 8.3 V15.8 C8.6 15.3 10.6 15.5 12 16.4 C13.4 15.5 15.4 15.3 17 15.8 V8.3 C15.4 7.8 13.4 8 12 9 Z M12 9 V16.4"/></symbol><symbol id="i-detail" viewBox="0 0 24 24"><circle cx="11" cy="11" r="3.7"/><path d="M13.7 13.7 L16.6 16.6"/></symbol><symbol id="i-info" viewBox="0 0 24 24"><path d="M12 11 V16.2"/><circle cx="12" cy="8.2" r="1" fill="currentColor" stroke="none"/></symbol><symbol id="i-valide" viewBox="0 0 24 24"><path d="M8.4 12.3 L11 14.8 L15.7 9.5"/></symbol><symbol id="i-attention" viewBox="0 0 24 24"><path d="M12 7.4 L17.2 16.3 H6.8 Z"/><path d="M12 10.6 V13.1"/><circle cx="12" cy="14.7" r=".75" fill="currentColor" stroke="none"/></symbol><symbol id="i-arreter" viewBox="0 0 24 24"><rect x="8.2" y="8.2" width="7.6" height="7.6" rx=".8" fill="currentColor" stroke="none"/></symbol><symbol id="i-invalide" viewBox="0 0 24 24"><path d="M9.3 9.3 L14.7 14.7 M14.7 9.3 L9.3 14.7"/></symbol></svg>';
  document.body.insertAdjacentHTML('afterbegin', ICONS);

  // ----- Header -----
  const links = [
    ['docs', 'docs/index.html', 'Documentation'],
    ['prepare', 'prepare.html', 'Prepare'],
    ['follow', 'follow.html', 'Follow'],
    ['analyse', 'analyse.html', 'Analyze'],
  ];
  // The header is written in each page (so it is painted at once and never pops in); build it only if missing.
  let header = document.querySelector('.site-header');
  if (!header) {
    header = document.createElement('header');
    header.className = 'site-header';
    header.innerHTML = `
    <div class="bar">
      <a class="brand" href="${root}index.html" aria-label="Oracle home">
        <img class="logo-light" src="${root}assets/img/logo-light.svg" alt="Oracle" width="132" height="28">
        <img class="logo-dark" src="${root}assets/img/logo-dark.svg" alt="Oracle" width="132" height="28">
      </a>
      <button class="menu-toggle" aria-expanded="false" aria-controls="site-nav">Menu</button>
      <nav class="nav" id="site-nav">
        ${links.map(([id, href, label]) =>
          `<a href="${root}${href}"${id === page ? ' aria-current="page"' : ''}>${label}</a>`).join('')}
      </nav>
      <button class="theme-toggle" title="Switch light / dark theme" aria-label="Switch theme"></button>
    </div>`;
    document.body.prepend(header);
  }

  // ----- Documentation: back where it was left -----
  // Documentation in the header leads back to the page of the documentation last read, at the same place, the
  // other pages visited between. A link to a section (#id) goes to the section.
  const DOCS_AT = 'oracle-docs-at';
  const docsLink = [...header.querySelectorAll('.nav a')].find((x) => /docs\/index\.html$/.test(x.getAttribute('href') || ''));
  let docsAt = null;
  try { docsAt = JSON.parse(sessionStorage.getItem(DOCS_AT) || 'null'); } catch (e) { /* private mode */ }
  if (page === 'docs') {
    const here = location.pathname.split('/').pop() || 'index.html';
    let restoring = false;
    const keep = () => { if (restoring) return; try { sessionStorage.setItem(DOCS_AT, JSON.stringify({ page: here, y: Math.round(scrollY), back: false })); } catch (e) { /* private mode */ } };
    if (docsAt && docsAt.back && docsAt.page === here && !location.hash) {
      // placed at once, then again once the page is laid out (fonts, tables), before its place is kept again
      const y = docsAt.y; restoring = true;
      requestAnimationFrame(() => scrollTo(0, y));
      const done = () => requestAnimationFrame(() => { scrollTo(0, y); restoring = false; });
      if (document.readyState === 'complete') done(); else addEventListener('load', done, { once: true });
    }
    let t = 0;
    addEventListener('scroll', () => { clearTimeout(t); t = setTimeout(keep, 150); }, { passive: true });
    addEventListener('pagehide', keep);
    if (!docsAt || !docsAt.back || docsAt.page !== here) keep();
  } else if (docsLink && docsAt && docsAt.page) {
    docsLink.href = `${root}docs/${docsAt.page}`;
    docsLink.addEventListener('click', () => { try { sessionStorage.setItem(DOCS_AT, JSON.stringify({ ...docsAt, back: true })); } catch (e) { /* private mode */ } });
  }

  const toggle = header.querySelector('.theme-toggle');
  const SUN = '<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="12" cy="12" r="4"/><path d="M12 3v2M12 19v2M3 12h2M19 12h2M5.6 5.6l1.4 1.4M17 17l1.4 1.4M5.6 18.4 7 17M17 7l1.4-1.4"/></svg>';
  const MOON = '<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M19 14.5A7.5 7.5 0 0 1 9.5 5a7.5 7.5 0 1 0 9.5 9.5Z"/></svg>';
  const paintToggle = () => { toggle.innerHTML = currentIsDark() ? SUN : MOON; };
  paintToggle();
  toggle.addEventListener('click', () => {
    const next = currentIsDark() ? 'light' : 'dark';
    // Back to "follow the system" when the choice matches the system
    const systemDark = window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches;
    const t = (next === 'dark') === systemDark ? null : next;
    applyTheme(t); storeTheme(t); paintToggle();
  });
  if (window.matchMedia) {
    window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => {
      const html = document.documentElement;
      html.classList.add('theme-switching');
      paintToggle();
      void html.offsetWidth;
      requestAnimationFrame(() => requestAnimationFrame(() => html.classList.remove('theme-switching')));
    });
  }

  const menu = header.querySelector('.menu-toggle');
  const nav = header.querySelector('.nav');
  menu.addEventListener('click', () => {
    const open = nav.classList.toggle('open');
    menu.setAttribute('aria-expanded', String(open));
  });

  // ----- Documentation: the contents follow the page -----
  // Each section of the contents opens on its subsections (its h3, numbered by their id) while it is on screen, and
  // the section and the subsection on screen are marked in gold on the rail.
  const toc = document.querySelector('.docs nav');
  if (toc) {
    // the contents stay where the page opens them, under the header: held at their own place, they never move
    const place = toc.parentElement.getBoundingClientRect().top + scrollY;   // the top of the grid, wherever the page opens
    toc.style.top = place + 'px'; toc.style.maxHeight = `calc(100vh - ${place + 20}px)`;
    const top = [...toc.querySelectorAll(':scope > a[href^="#"]')];
    const slug = (t) => t.toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '');
    const parts = top.map((a) => {
      const sec = document.getElementById(a.getAttribute('href').slice(1));
      if (!sec) return null;
      const hs = [...sec.querySelectorAll(':scope > h3')];
      hs.forEach((h) => { if (!h.id) h.id = sec.id + '-' + slug(h.textContent); });
      let sub = null;
      if (hs.length) {
        sub = document.createElement('div');
        sub.className = 'toc-sub';
        sub.innerHTML = hs.map((h) => `<a href="#${h.id}">${h.innerHTML}</a>`).join('');   // the markup of the page itself: the name in its font
        a.after(sub);
      }
      return { a, sec, hs, sub };
    }).filter(Boolean);
    const line = () => Math.min(220, innerHeight * 0.3);    // a heading counts once it is in the upper part of the window
    // an entry clicked stays marked until the reader scrolls (a short section at the end never reaches the line)
    let pinned = null;
    const update = () => {
      const y = line();
      let cur = parts[0], h = null;
      if (pinned) {
        cur = parts.find((p) => p.sec.id === pinned || p.hs.some((x) => x.id === pinned)) || cur;
        h = cur.hs.find((x) => x.id === pinned) || null;
      } else {
        parts.forEach((p) => { if (p.sec.getBoundingClientRect().top <= y) cur = p; });
        if (innerHeight + scrollY >= document.documentElement.scrollHeight - 2) cur = parts[parts.length - 1];   // the end of the page
        if (cur) cur.hs.forEach((x) => { if (x.getBoundingClientRect().top <= y) h = x; });
      }
      // the gold mark stays beside the section; the subsection on screen is only written darker
      toc.querySelectorAll('a').forEach((a) => { a.removeAttribute('aria-current'); a.classList.remove('here'); });
      parts.forEach((p) => { if (p.sub) p.sub.classList.toggle('open', p === cur); });
      if (cur) cur.a.setAttribute('aria-current', 'location');
      if (h) cur.sub.querySelector(`a[href="#${h.id}"]`).classList.add('here');
      const on = h ? cur.sub.querySelector('a.here') : cur && cur.a;      // a contents taller than the window follows the section
      if (on && toc.scrollHeight > toc.clientHeight) {
        const a = on.getBoundingClientRect(), b = toc.getBoundingClientRect();
        if (a.top < b.top + 20 || a.bottom > b.bottom - 20) toc.scrollTop += a.top - b.top - b.height / 2;
      }
    };
    toc.addEventListener('click', (e) => { const a = e.target.closest('a[href^="#"]'); if (a) { pinned = a.getAttribute('href').slice(1); update(); } });
    ['wheel', 'touchmove', 'keydown'].forEach((t) => addEventListener(t, () => { if (pinned) { pinned = null; } }, { passive: true }));
    let raf = 0;
    addEventListener('scroll', () => { if (!raf) raf = requestAnimationFrame(() => { raf = 0; update(); }); }, { passive: true });
    addEventListener('resize', update);
    addEventListener('hashchange', () => requestAnimationFrame(update));
    update();
  }

  // ----- Footer -----
  const footer = document.createElement('footer');
  footer.className = 'site-footer';
  footer.innerHTML = `
    <div class="star-rule"><svg viewBox="0 0 16 16" aria-hidden="true"><path d="M8 0 L9.5 6.5 L16 8 L9.5 9.5 L8 16 L6.5 9.5 L0 8 L6.5 6.5 Z" fill="currentColor"/></svg></div>
    <div class="bar">
      <span><span class="oracle">Oracle</span> · Hervé Beust &amp; Antoine Lacquement · IPAG, Université Grenoble Alpes · version ${VERSION}${VERSION.includes('b') ? ' (bêta)' : ''}</span>
    </div>`;
  document.body.append(footer);

  // ----- Quitting starts afresh -----
  // Only a click on a link of the site, the back and forward buttons, or a reload keep the forms. Any other opening
  // (the app or the browser launched again, even at once) empties them, and the app opens on the home page.
  // The head of each page reads the marks left here. A window restored after Cmd+Q comes
  // back as a reload or a back move: it counts as one only if the page was left less than 3 s before.
  addEventListener('pagehide', () => { try { localStorage.setItem('oracle-left', String(Date.now())); } catch (e) { /* private mode */ } });
  document.addEventListener('click', (e) => {
    const a = e.target.closest && e.target.closest('a[href]');
    if (!a || a.hasAttribute('download') || (a.target && a.target !== '_self' && a.target !== '_blank') || a.origin !== location.origin) return;
    try { localStorage.setItem('oracle-nav', String(Date.now())); } catch (err) { /* private mode */ }
  }, true);

  // ----- Offline support and installation as an app (Dock, Start menu) -----
  // Service workers only run over https or on localhost.
  if ('serviceWorker' in navigator && (location.protocol === 'https:' || location.hostname === 'localhost' || location.hostname === '127.0.0.1')) {
    window.addEventListener('load', () => {
      navigator.serviceWorker.register(root + 'sw.js').catch(() => { /* offline support is optional */ });
    });
  }
})();

// Small helpers shared by the pages
window.Oracle = {
  // the colour of the photocenter Gaia sees, the same in Prepare and Analyze: the colours of the bodies that shine,
  // mix = [[colour variable, share of the light], ...], blended in proportion to their light, as the photocenter itself
  // is placed (so close to the brightest body when it dominates), hue by hue as paints (gold and blue make green: the
  // mean of their RGB would be a gray, the one of the secondary family). Moved toward the ink while it comes close to
  // the colour of another of the nb companions or of a reference. From the colours of the theme at the time of the call.
  lightColor(mix, nb) {
    if (mix.length === 1) return `var(${mix[0][0]})`;
    const css = (n) => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
    const rgb = (v) => { let h = (css(v) || '#888888').replace('#', ''); if (h.length === 3) h = h.split('').map((c) => c + c).join(''); return [0, 2, 4].map((i) => parseInt(h.slice(i, i + 2), 16)); };
    const hsl = ([r, g, b]) => { r /= 255; g /= 255; b /= 255; const M = Math.max(r, g, b), m = Math.min(r, g, b), d = M - m, l = (M + m) / 2; return [d ? 60 * (M === r ? ((g - b) / d + 6) % 6 : M === g ? (b - r) / d + 2 : (r - g) / d + 4) : 0, d ? d / (1 - Math.abs(2 * l - 1)) : 0, l]; };
    let h = null, sum = 0;
    for (const [v, f] of mix) { const x = hsl(rgb(v)); sum += f; h = h ? [h[0] + (((x[0] - h[0] + 540) % 360) - 180) * f / sum, h[1] + (x[1] - h[1]) * f / sum, h[2] + (x[2] - h[2]) * f / sum] : x; }
    const C = (1 - Math.abs(2 * h[2] - 1)) * h[1], H6 = ((h[0] % 360) + 360) % 360 / 60, X6 = C * (1 - Math.abs(H6 % 2 - 1)), m0 = h[2] - C / 2;
    let c = [[C, X6, 0], [X6, C, 0], [0, C, X6], [0, X6, C], [X6, 0, C], [C, 0, X6]][Math.floor(H6) % 6].map((v) => (v + m0) * 255);
    const ink = rgb('--ink'), mine = new Set(mix.map((m) => m[0]));
    const others = [...Array.from({ length: nb }, (_, j) => `--c${j % 5 + 1}`).filter((v) => !mine.has(v)), '--best', '--muted'].map(rgb);
    const near = (x) => others.some((o) => Math.hypot(x[0] - o[0], x[1] - o[1], x[2] - o[2]) < 60);
    for (let t = .15; near(c) && t <= 1; t += .15) c = c.map((v, i) => v + (ink[i] - v) * .15);
    return '#' + c.map((v) => Math.round(v).toString(16).padStart(2, '0')).join('');
  },
  // a Gaia transit on the photocenter: a hexagon, which no body has
  hexPath(x, y, r) { return 'M' + Array.from({ length: 6 }, (_, i) => { const a = i * Math.PI / 3; return `${Math.round((x + r * Math.cos(a)) * 10) / 10} ${Math.round((y + r * Math.sin(a)) * 10) / 10}`; }).join('L') + 'Z'; },
  formatBytes(n) {
    if (n < 1024) return n + ' B';
    const u = ['kB', 'MB', 'GB']; let i = -1;
    do { n /= 1024; i++; } while (n >= 1024 && i < u.length - 1);
    return n.toFixed(n < 10 ? 1 : 0) + ' ' + u[i];
  },
  // Wire a drop zone: element with an <input type=file> inside; calls onFile(File, all the files given)
  dropZone(el, onFile) {
    const input = el.querySelector('input[type=file]');
    // One file dialog only: the zone is a <label>, which would open it a second time by itself
    el.addEventListener('click', (e) => { if (e.target === input) return; e.preventDefault(); input.click(); });
    el.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); input.click(); } });
    input.addEventListener('change', () => {
      const all = [...input.files];
      input.value = '';                    // choosing the same file again must work too
      if (all[0]) onFile(all[0], all);
    });
    el.addEventListener('dragover', (e) => { e.preventDefault(); el.classList.add('over'); });
    el.addEventListener('dragleave', () => el.classList.remove('over'));
    el.addEventListener('drop', (e) => {
      e.preventDefault(); el.classList.remove('over');
      if (e.dataTransfer.files[0]) onFile(e.dataTransfer.files[0], [...e.dataTransfer.files]);
    });
  },
  // Text put into the HTML of a page: whatever a file holds, it stays text
  esc: (x) => String(x).replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]),
  // The tooltips hold a few marks (muted, italic, sub and sup): they stay marks, anything else of a name or of a file is text
  tipHtml: (x) => String(x).replace(/[<>]/g, (c) => ({ '<': '&lt;', '>': '&gt;' })[c])
    .replace(/&lt;(\/?(?:em|b|sub|sup|br|span)(?: class="[\w -]*")?)&gt;/g, '<$1>'),
  min: (a, m = Infinity) => { for (const v of a) if (v < m) m = v; return m; },   // of any length: Math.min(...a) stops near 120 000
  max: (a, m = -Infinity) => { for (const v of a) if (v > m) m = v; return m; },
  // (north, east) and (separation, position angle) with their errors and correlation, as the Fortran (io.f). Angles in radians.
  polar: {
    of(n, e, sn, se, rho = 0) {
      const sep = Math.hypot(n, e), c = rho * sn * se;
      const ss = Math.sqrt(Math.max(0, n * n * sn * sn + e * e * se * se + 2 * n * e * c)) / sep;
      const sp = Math.sqrt(Math.max(0, e * e * sn * sn + n * n * se * se - 2 * n * e * c)) / (sep * sep);
      return { sep, pa: Math.atan2(e, n), ssep: ss, spa: sp, rho: (n * e * (se * se - sn * sn) + (n * n - e * e) * c) / (sep ** 3 * ss * sp) };
    },
    to(sep, pa, ssep, spa, rho = 0) {
      const c = Math.cos(pa), s = Math.sin(pa), v = ssep * ssep, w = sep * sep * spa * spa, cv = sep * rho * ssep * spa;
      const sn = Math.sqrt(Math.max(0, c * c * v + s * s * w - 2 * c * s * cv)), se = Math.sqrt(Math.max(0, s * s * v + c * c * w + 2 * c * s * cv));
      return { n: sep * c, e: sep * s, sn, se, rho: (c * s * (v - w) + (c * c - s * s) * cv) / (sn * se) };
    },
  },
  // A small store in the browser (IndexedDB), for what must outlive the page: the folder Follow reads, and files
  // handed from one page to another (Follow opens a run in Analyze or Prepare). Every call may fail (private
  // window, storage blocked): the pages work without it.
  store: {
    db() {
      return this._db || (this._db = new Promise((ok, ko) => {
        const r = indexedDB.open('oracle', 1);
        r.onupgradeneeded = () => r.result.createObjectStore('kv');
        r.onsuccess = () => ok(r.result); r.onerror = () => ko(r.error);
      }));
    },
    async op(mode, f) {
      const db = await this.db();
      return new Promise((ok, ko) => { const t = db.transaction('kv', mode), r = f(t.objectStore('kv')); t.oncomplete = () => ok(r && r.result); t.onerror = () => ko(t.error); });
    },
    get(k) { return this.op('readonly', (s) => s.get(k)).catch(() => undefined); },
    set(k, v) { return this.op('readwrite', (s) => s.put(v, k)).catch(() => undefined); },
    del(k) { return this.op('readwrite', (s) => s.delete(k)).catch(() => undefined); },
  },
  // Files handed to another page, in the same tab (Follow opens a run in Analyze or Prepare). send(page, items) keeps
  // light references and opens the page, which calls take() once and reads the files itself. An item is
  // { name, url } (a file of oracle serve, fetched), { handle } (a file handle, Chrome and Edge: read again), or { name, data } (the
  // content, elsewhere: Safari does not keep a File itself).
  // Nothing big is copied into the browser. send throws if the browser cannot keep them.
  async send(page, items) {
    await this.store.op('readwrite', (s) => s.put({ page, items, at: Date.now() }, 'handoff'));
    this.go(page + (page.includes('?') ? '&' : '?') + 'from=follow');
  },
  // go to another page of the site from a script: marked as a click on a link, so that the app does not take it for a
  // new opening (which empties the forms and shows the home page, see "Quitting starts afresh")
  go(url) {
    try { localStorage.setItem('oracle-nav', String(Date.now())); } catch (e) { /* private mode */ }
    location.href = url;
  },
  async take() {
    const q = new URLSearchParams(location.search);
    // an example of the documentation, ?example=<name>: its files in examples/<name>/, listed in examples/index.json,
    // for Prepare its parameter file and data, for Analyze its results and traces
    const ex = q.get('example');
    if (ex !== null) {
      q.delete('example');
      history.replaceState(null, '', location.pathname + (q.toString() ? '?' + q : '') + location.hash);
      const r = await fetch('examples/index.json', { cache: 'no-store' }), list = r.ok ? await r.json() : {};
      const page = /analyse\.html$/.test(location.pathname) ? 'analyze' : 'prepare', names = (list[ex] || {})[page];
      if (!/^[a-z0-9-]+$/.test(ex) || !names) throw new Error(`There is no example named ${ex}.`);
      return Promise.all(names.map(async (n) => {
        const g = await fetch(`examples/${ex}/${n}`, { cache: 'no-store' });
        if (!g.ok) throw new Error(`${n} of the example ${ex} cannot be read`);
        return Object.assign(new File([await g.blob()], n), { dir: `examples/${ex}` });
      }));
    }
    if (q.get('from') !== 'follow') return null;
    q.delete('from');
    history.replaceState(null, '', location.pathname + (q.toString() ? '?' + q : '') + location.hash);
    const h = await this.store.get('handoff');
    await this.store.del('handoff');
    if (!h || Date.now() - h.at > 60000) return null;
    const out = [];
    for (const it of h.items || []) {
      if (it && it.url) {
        const r = await fetch(it.url, { cache: 'no-store' });
        if (!r.ok) throw new Error(`${it.name} cannot be read`);
        const f = new File([await r.blob()], it.name);
        if (it.path) f.path = it.path;                               // with oracle serve: where it is on the disk
        out.push(f);
      } else if (it && it.data) out.push(new File([it.data], it.name));
      else if (it && it.handle) out.push(await it.handle.getFile());
      else if (it) out.push(it);
      if (it && it.dir) out[out.length - 1].dir = it.dir;            // the name of its folder
    }
    return out;
  },
  // Read the beginning of a file as text, gunzipping .gz files in the browser
  async readText(file, maxBytes) {
    let stream = file.stream();
    if (/\.gz$/i.test(file.name) && 'DecompressionStream' in window) {
      stream = stream.pipeThrough(new DecompressionStream('gzip'));
    }
    const reader = stream.pipeThrough(new TextDecoderStream()).getReader();
    let text = '';
    while (true) {
      const { value, done } = await reader.read();
      if (done) break;
      text += value;
      if (maxBytes && text.length >= maxBytes) { reader.cancel(); break; }
    }
    return text;
  },
};

// ---------- oracle serve, and the chooser of Oracle ----------
// When the page comes from oracle serve (http://localhost:8765), the pages choose files and folders in a chooser of
// their own, drawn from what oracle serve reads on the disk: the same in every browser, with the paths kept (Prepare
// then knows the folder of the system, and Run can start the fit there). Elsewhere, the chooser of the system.
// Oracle.served is known a moment after the page opens; a click decides on it at once (Safari opens the chooser of the
// system only during the click itself). If oracle serve stops meanwhile, the chooser says so and offers the other one.
Oracle.served = false;
// the API is at the root of the site (the documentation is one folder down); oracle serve answers on this computer only,
// so a page online does not ask
const API_ROOT = document.documentElement.dataset.root || './';
Oracle.local = /^(localhost|127\.0\.0\.1|\[::1\])$/.test(location.hostname);
Oracle.hello = null;                                                 // { oracle, host, desktop, user }
Oracle.ready = (Oracle.local ? fetch(API_ROOT + 'api/hello', { cache: 'no-store' }).then((r) => (r.ok ? r.json() : null)) : Promise.resolve(null))
  .then((j) => { if (j && j.oracle) Oracle.hello = j; return (Oracle.served = !!Oracle.hello); }).catch(() => false);
Oracle.api = async function (path, opt = {}) {
  const r = await fetch(API_ROOT + path, { cache: 'no-store', ...opt, headers: { 'X-Oracle': '1', ...(opt.body ? { 'Content-Type': 'application/json' } : {}) } });
  const j = await r.json().catch(() => ({}));
  if (!r.ok) throw new Error(j.error || `oracle serve answered ${r.status}`);
  return j;
};
// ----- A newer Oracle (oracle serve only): a button in the header, its panel under it, installed on a click -----
Oracle.ready.then(async (served) => {
  if (!served) return;
  const u = await Oracle.api('api/update').catch(() => null);
  if (!u || (!u.available && u.state !== 'running')) return;
  const box = document.createElement('div');
  box.className = 'update';
  box.innerHTML = `<button class="update-btn" type="button" aria-expanded="false" aria-controls="update-panel">Update</button>
    <div class="update-panel" id="update-panel" role="status" hidden><h2></h2><p></p><div class="progress-bar" hidden><div class="fill"></div></div>
    <div class="update-acts"><button class="btn primary" type="button">Update</button><button class="btn cancel" type="button">Later</button></div></div>`;
  document.querySelector('.site-header .bar').append(box);
  const open = box.querySelector('.update-btn'), panel = box.querySelector('.update-panel'), bar = box.querySelector('.progress-bar');
  const fill = bar.querySelector('.fill');
  const [title, text] = panel.querySelectorAll('h2, p'), [go, later] = box.querySelectorAll('.update-acts button');
  const show = (on) => { panel.hidden = !on; open.setAttribute('aria-expanded', String(on)); };
  const say = (state, h, p, act, can) => {
    box.dataset.state = state; title.textContent = h; text.textContent = p;
    bar.hidden = state !== 'running'; go.hidden = !act; go.textContent = act; later.hidden = !can;
  };
  say('new', `Oracle ${u.latest} is available`, `You have ${u.current}.`, 'Update', true);
  if (u.clone) {                                                     // git installs it, not this page
    say('new', `Oracle ${u.latest} is available`, '', '', true);
    text.innerHTML = 'You have <span></span>, from a clone. Update it with <code>git pull</code>, then <code>make compile</code>.';
    text.querySelector('span').textContent = u.current;
  }
  open.addEventListener('click', () => show(panel.hidden));
  later.addEventListener('click', () => show(false));
  document.addEventListener('pointerdown', (e) => { if (!box.contains(e.target)) show(false); });
  document.addEventListener('keydown', (e) => { if (e.key === 'Escape' && !panel.hidden) { show(false); open.focus(); } });
  const failed = (m) => { say('failed', `Oracle ${u.latest} is not installed`, `Error: ${m}`, 'Try again', true); show(true); };
  // oracle serve stops answering while it starts again: only its new version, a failure, or 15 min end the wait
  async function wait() {
    say('running', `Installing Oracle ${u.latest}`, '', '', false);
    for (const t = Date.now(); Date.now() - t < 9e5;) {
      await new Promise((r) => setTimeout(r, 400));
      const n = await Oracle.api('api/update').catch(() => null);
      if (!n) continue;
      // the download fills the bar; before it and after it, pip does not say how far it is: the bar runs
      const part = n.state === 'running' && n.download > 0 ? n.download : null;
      bar.classList.toggle('part', part !== null); fill.style.width = part === null ? '' : `${100 * part}%`;
      if (n.state === 'failed') return failed(n.message);
      if (n.current !== u.current) {
        say('done', `Oracle ${n.current} is installed`, 'Reload the page once your work here is done.', 'Reload', true);
        go.onclick = () => location.reload();
        return show(true);
      }
    }
    failed('The update takes too long.');
  }
  go.onclick = async () => {
    try { await Oracle.api('api/update', { method: 'POST', body: '{}' }); } catch (e) { return failed(e.message); }
    wait();
  };
  if (u.state === 'running') wait();
});
// a file chosen in the chooser, as a File (its path kept in file.path)
Oracle.readPath = async function (path) {
  const r = await fetch(API_ROOT + 'api/read?path=' + encodeURIComponent(path), { cache: 'no-store', headers: { 'X-Oracle': '1' } });
  if (!r.ok) { const j = await r.json().catch(() => ({})); throw new Error(j.error || `${path} cannot be read`); }
  const f = new File([await r.blob()], path.split('/').pop());
  f.path = path;
  return f;
};
(function () {
  const esc = (x) => String(x).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);
  const FOLDER = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M1.5 4.5 V12.5 H14.5 V5.5 H7.5 L6 3.5 H1.5 Z"/></svg>';
  const FILE = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M3.5 1.5 H9.5 L12.5 4.5 V14.5 H3.5 Z M9.5 1.5 V4.5 H12.5"/></svg>';
  const HOME = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M2 7.5 L8 2.5 L14 7.5 M3.5 6.5 V13.5 H12.5 V6.5"/></svg>';
  const RUN = '<svg viewBox="0 0 16 16" aria-hidden="true"><circle cx="8" cy="8" r="5.4"/><path d="M8 5 V8 L10.1 9.3"/></svg>';
  const ERR = '<svg class="ic" viewBox="0 0 24 24" aria-hidden="true"><circle class="ring" cx="12" cy="12" r="10.6"/><use href="#i-invalide"/></svg>';
  const phase = (p) => (['done', 'stopped', 'failed'].includes(p) ? p : 'under way');
  const base = (p) => p.replace(/\/+$/, '').split('/').pop() || p;
  let dlg, st = null;
  const $ = (id) => document.getElementById(id);
  const tilde = (p) => (st && st.home && (p === st.home || p.startsWith(st.home + '/')) ? '~' + p.slice(st.home.length) : p);

  function build() {
    dlg = document.createElement('dialog');
    dlg.className = 'dialog chooser';
    dlg.setAttribute('aria-labelledby', 'och-title');
    dlg.innerHTML = `<form method="dialog">
      <div class="ch-head"><h2 class="box-title" id="och-title"></h2><p id="och-note"></p></div>
      <div class="ch-path">
        <button class="btn" type="button" id="och-up" title="The folder above" aria-label="The folder above"><svg viewBox="0 0 16 16" width="14" height="14" fill="none" stroke="currentColor" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M8 12.5 V3.5 M4 7.5 L8 3.5 L12 7.5"/></svg></button>
        <input type="text" id="och-path" autocomplete="off" spellcheck="false" aria-label="Path">
        <button class="btn" type="button" id="och-new" hidden>New folder</button>
      </div>
      <div class="ch-main"><nav class="places" id="och-places" aria-label="Places"></nav><ul class="list" id="och-list"></ul></div>
      <div id="och-err"></div>
      <div class="ch-foot"><span class="what" id="och-what"></span><button class="btn cancel" value="close">Cancel</button><button class="btn primary" type="button" id="och-go"></button></div>
    </form>`;
    document.body.append(dlg);
    $('och-list').addEventListener('click', (e) => {
      const d = e.target.closest('[data-dir]'), f = e.target.closest('[data-file]');
      if (d) go(d.dataset.dir);
      if (f && !f.disabled) {
        const p = f.dataset.file;
        if (st.o.many) { st.picked = st.picked.includes(p) ? st.picked.filter((x) => x !== p) : st.picked.concat(p); f.classList.toggle('chosen'); }
        else { $('och-list').querySelectorAll('.chosen').forEach((x) => x.classList.remove('chosen')); st.picked = [p]; f.classList.add('chosen'); }   // not .sel, the selection box of Analyze
        foot();
      }
    });
    $('och-list').addEventListener('dblclick', (e) => { const f = e.target.closest('[data-file]'); if (f && !f.disabled && !st.o.many) finish(); });
    $('och-places').addEventListener('click', (e) => { const b = e.target.closest('[data-dir]'); if (b) go(b.dataset.dir); });
    $('och-up').addEventListener('click', () => { if (st.data && st.data.parent) go(st.data.parent); });
    $('och-path').addEventListener('keydown', (e) => { if (e.key === 'Enter') { e.preventDefault(); go($('och-path').value.trim()); } });
    $('och-go').addEventListener('click', finish);
    // a new folder, in the folder shown: its name typed in a line on top of the list, Enter makes it and opens it
    $('och-new').addEventListener('click', () => {
      if ($('och-newname')) { $('och-newname').focus(); return; }
      $('och-list').insertAdjacentHTML('afterbegin', `<li class="newdir">${FOLDER}<input type="text" id="och-newname" placeholder="Name of the new folder" autocomplete="off" spellcheck="false"><button type="button" class="btn" id="och-make">Make</button></li>`);
      const make = async () => {
        const name = $('och-newname').value.trim();
        if (!name) return;
        try { const r = await Oracle.api('api/mkdir', { method: 'POST', body: JSON.stringify({ path: st.data.path, name }) }); go(r.path); }
        catch (e) { fail(e); }
      };
      $('och-make').addEventListener('click', make);
      $('och-newname').addEventListener('keydown', (e) => { if (e.key === 'Enter') { e.preventDefault(); make(); } if (e.key === 'Escape') { e.preventDefault(); e.stopPropagation(); list(); } });
      $('och-newname').focus();
    });
    $('och-err').addEventListener('click', (e) => {
      if (!e.target.closest('[data-fallback]')) return;
      const fb = st.o.fallback;
      done(null);
      fb();                                                          // during this click: Safari allows the chooser of the system
    });
    dlg.addEventListener('close', () => { if (st && st.resolve) done(null); });
    dlg.addEventListener('click', (e) => { if (e.target === dlg) dlg.close(); });
  }
  function fail(e) {
    const down = e instanceof TypeError;                             // no answer at all: oracle serve has stopped
    if (down) Oracle.served = false;
    $('och-err').innerHTML = `<p class="msg err">${ERR}<span>${down ? 'oracle serve no longer answers.' : esc(e.message)}</span></p>`
      + (down && st.o.fallback ? '<p class="small"><button type="button" class="btn" data-fallback>Use the chooser of the system</button></p>' : '');
  }
  async function go(path) {
    $('och-err').innerHTML = '';
    let b;
    try { b = await Oracle.api(`api/browse?files=${st.o.dirs ? 0 : 1}&runs=${st.o.needRuns ? 1 : 0}&path=${encodeURIComponent(path || '~')}`); }
    catch (e) { fail(e); return false; }
    Object.assign(st, { data: b, home: b.home, picked: [] });
    $('och-path').value = tilde(b.path);
    $('och-up').disabled = !b.parent;
    try { localStorage.setItem('oracle-choose-' + st.o.key, b.path); } catch (e) { /* private mode */ }
    places(); list(); foot();
    return true;
  }
  function places() {
    // the folders on Follow carry its clock on the right, as in the list
    const it = (p, icon, label, clock) => `<button type="button" data-dir="${esc(p)}" class="${st.data && p === st.data.path ? 'on' : ''}" title="${esc(tilde(p))}">${icon}<span>${esc(label)}</span>${clock ? `<i class="kept" title="On Follow">${RUN}</i>` : ''}</button>`;
    $('och-places').innerHTML = (st.home ? `<h3>Places</h3>${it(st.home, HOME, 'Home')}` : '')
      + (st.kept.length ? `<h3>On Follow</h3>${st.kept.map((k) => it(k.path, FOLDER, k.name, true)).join('')}` : '');
  }
  const okFile = (n) => st.o.ext.some((x) => n.toLowerCase().endsWith(x));
  function list() {
    const b = st.data, o = st.o;
    const dirs = b.dirs.map((d) => {
      // a folder icon everywhere; on the right, in gray, what it holds (the state of a run, its number of runs), and the
      // clock of Follow for a folder added there (not the folders inside it)
      const p = b.path + '/' + d.name, kept = st.kept.some((k) => k.path === p);
      const tag = d.run ? phase(d.run) : d.runs ? `${d.runs} run${d.runs > 1 ? 's' : ''}` : d.protected ? 'macOS asks first' : '';
      return `<li><button type="button" data-dir="${esc(p)}">${FOLDER}<span>${esc(d.name)}</span><span class="n">${tag}${kept ? `<i class="kept" title="On Follow">${RUN}</i>` : ''}</span></button></li>`;
    });
    const files = o.dirs ? [] : b.files.map((f) => `<li><button type="button" class="f" data-file="${esc(b.path + '/' + f.name)}"${okFile(f.name) ? '' : ' disabled'}>${FILE}<span>${esc(f.name)}</span><span class="n">${Oracle.formatBytes(f.size)}</span></button></li>`);
    $('och-list').innerHTML = dirs.concat(files).join('') || `<li class="empty">${o.dirs ? 'No folder inside.' : 'Nothing here.'}</li>`;
  }
  // a folder taken for a file in it (the results of a run, the parameter file of a system): o.inFolder(b) gives
  // { name } (the file taken), { why } (said instead), or null
  const inFolder = () => (st.o.inFolder && st.data ? st.o.inFolder(st.data, esc) : null);
  function foot() {
    const o = st.o, b = st.data;
    let what = '', ok = false, x;
    if (!b) what = '';
    else if (o.dirs && o.needRuns && b.has_runs === false) what = `No run in <b>${esc(base(b.path))}/</b>, nothing to follow there.`;
    else if (o.dirs) { what = `<b>${esc(base(b.path))}/</b>`; ok = true; }
    else if (st.picked.length) { what = st.picked.map((p) => `<b>${esc(base(p))}</b>`).join(', '); ok = true; }
    else if ((x = inFolder())) { ok = !!x.name; what = x.name ? `<b>${esc(base(b.path))}/${esc(x.name)}</b>` : x.why; }
    else what = o.many ? 'Click the files to take.' : 'Choose a file.';
    $('och-what').innerHTML = what;
    $('och-go').disabled = !ok;
  }
  function finish() {
    const b = st.data;
    if (!b || $('och-go').disabled) return;
    if (st.o.dirs) return done({ dir: b.path });
    if (st.picked.length) return done({ dir: b.path, paths: st.picked.slice() });
    const x = inFolder();
    if (x && x.name) done({ dir: b.path, paths: [b.path + '/' + x.name], run: !!b.run });
  }
  function done(r) {
    const res = st.resolve;
    st.resolve = null;
    if (dlg.open) dlg.close();
    if (res) res(r);
  }
  // o: title, note, go (the button), key (where to come back next time), dirs (folders only), mkdir (a New folder button), ext (the files taken,
  // others grayed), many, needRuns (a folder holding runs only), inFolder (a folder may be taken for a file in it, see above), paths (a first list
  // of folders to choose among), fallback (the chooser of the system, offered if oracle serve stops).
  // Resolves to { dir, paths } or null.
  Oracle.choose = function (o) {
    if (!dlg) build();
    o = { ext: [], key: 'any', go: 'Open', ...o };
    if (st && st.resolve) done(null);
    return new Promise((resolve) => {
      st = { o, resolve, kept: [], picked: [], data: null, home: st && st.home };
      $('och-title').textContent = o.title;
      $('och-note').textContent = o.note || '';
      $('och-go').textContent = o.go;
      $('och-new').hidden = !o.mkdir;
      $('och-err').innerHTML = ''; $('och-list').innerHTML = ''; $('och-places').innerHTML = ''; $('och-path').value = '';
      foot();
      dlg.showModal();
      Oracle.api('api/folders').then((k) => { st.kept = k.filter((x) => x.ok); places(); if (st.data && !o.paths) list(); }).catch(() => {});
      if (o.paths) {
        $('och-up').disabled = true;
        $('och-list').innerHTML = o.paths.map((p) => `<li><button type="button" data-dir="${esc(p)}">${FOLDER}<span>${esc(tilde(p))}</span><span class="n"></span></button></li>`).join('');
        return;
      }
      let start = o.start;
      try { start = start || localStorage.getItem('oracle-choose-' + o.key); } catch (e) { /* private mode */ }
      go(start || '~').then((ok) => { if (!ok && start && Oracle.served) go('~'); });
    });
  };
})();

// Number fields: text fields with inputmode (or .p-c and the offset, which may be negative), so the browser does not
// show them in the language of the system. Numbers take a decimal point everywhere, as in config.toml and the CSV.
// - Typing: a key that would not leave the start of a number is refused, the field stays as it was (a second point,
//   a letter, a sign in the middle). A comma becomes a point when a point fits there. Whole numbers take digits only.
// - Pasting or dropping: the text is cleaned. Spaces go (1 234,5); with both commas and points, or several commas,
//   the commas separate thousands (1,234.5 and 1,234,567); a single comma is the decimal one (0,25); the minus sign
//   of print (−) becomes -; whatever cannot make a number is dropped.
// - A field can refuse a value out of its domain (data-below, data-nonneg): e ≥ 1 with elliptic elements, e < 0.
// - Deleting is always allowed, even if what remains is not a number yet: the checks of the form say so.
(function () {
  const isNum = (el) => el instanceof HTMLInputElement && el.type === 'text'
    && (el.hasAttribute('inputmode') || el.matches('.p-c, [data-opt]'));
  const whole = (el) => el.getAttribute('inputmode') === 'numeric';
  const PART = /^[+-]?(\d+\.?\d*|\.\d*)?$|^[+-]?(\d+\.?\d*|\.\d+)[eE][+-]?\d*$/;   // the start of a number
  // a field may also refuse what goes out of its domain: data-below (strictly under, e < 1 with elliptic elements),
  // data-nonneg (no minus sign)
  const inDomain = (el, v) => {
    if (el.hasAttribute('data-nonneg') && v.startsWith('-')) return false;
    const lim = el.dataset.below, x = parseFloat(v);
    return !(lim && Number.isFinite(x) && x >= +lim);
  };
  const ok = (el, v) => (whole(el) ? /^\d*$/ : PART).test(v) && inDomain(el, v);
  const unify = (v) => v.replace(/[\u2212\u2012\u2013]/g, '-');
  function cleanPaste(el, t) {
    t = unify(t).replace(/[\s\u00a0\u202f']/g, '');
    if (t.includes(',') && (t.includes('.') || t.split(',').length > 2)) t = t.replace(/,/g, '');
    t = t.replace(/,/g, '.');
    let out = '';
    for (const c of t) if (ok(el, out + c)) out += c;                 // keep what still makes a number, in order
    return out;
  }
  function put(el, text) {                                           // replace the selection, as typing would
    el.setRangeText(text, el.selectionStart, el.selectionEnd, 'end');
    el.dispatchEvent(new Event('input', { bubbles: true }));
  }
  document.addEventListener('beforeinput', (e) => {
    const el = e.target;
    if (!isNum(el) || e.isComposing || el.selectionStart === null) return;
    const before = el.value.slice(0, el.selectionStart), after = el.value.slice(el.selectionEnd);
    if (e.inputType === 'insertText' && e.data) {
      const d = unify(e.data).replace(/,/g, '.');
      if (!ok(el, before + d + after)) e.preventDefault();          // refused: nothing changes
      else if (d !== e.data) { e.preventDefault(); put(el, d); }     // a comma (or −) written as it should be
    } else if (e.inputType === 'insertFromPaste' || e.inputType === 'insertFromDrop') {
      const t = (e.dataTransfer || e.clipboardData)?.getData('text/plain');
      if (t === undefined || t === null) return;
      e.preventDefault();
      let c = '';
      for (const ch of cleanPaste(el, t)) if (ok(el, before + c + ch + after)) c += ch;   // what fits beside the text there
      if (c) put(el, c);
    }
  }, true);
  // a last guard for the ways in that skip beforeinput (autofill, spelling fixes): clean the whole value
  document.addEventListener('input', (e) => {
    const el = e.target;
    if (!isNum(el) || e.isComposing || ok(el, el.value)) return;
    const at = cleanPaste(el, el.value.slice(0, el.selectionStart ?? el.value.length)).length;
    el.value = cleanPaste(el, el.value);
    try { el.setSelectionRange(at, at); } catch (err) { /* not focused */ }
  }, true);
})();

// A press on a plot while a setting is being typed: the setting is taken first (it redraws the plot), and the press is
// given to the plot just drawn. Otherwise the plot is replaced under the mouse and the gesture is lost.
window.addEventListener('pointerdown', (e) => {
  const svg = e.isTrusted && e.target.closest && e.target.closest('svg.chart'), a = document.activeElement;
  if (!svg || !a || a === document.body || svg.contains(a) || !a.matches('input, select, textarea')) return;
  a.blur();
  if (svg.isConnected) return;
  const t = document.elementFromPoint(e.clientX, e.clientY);
  if (!t || !t.closest('svg.chart')) return;
  e.preventDefault(); e.stopImmediatePropagation();
  t.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, cancelable: true, composed: true, pointerId: e.pointerId, pointerType: e.pointerType, isPrimary: e.isPrimary, button: e.button, buttons: e.buttons, clientX: e.clientX, clientY: e.clientY, ctrlKey: e.ctrlKey, shiftKey: e.shiftKey, metaKey: e.metaKey, altKey: e.altKey }));
}, true);

// ----- A file dropped beside a drop zone: nothing, where the browser would leave the page for the file -----
for (const t of ['dragover', 'drop']) document.addEventListener(t, (e) => {
  if (e.defaultPrevented || /^(INPUT|TEXTAREA)$/.test((e.target || {}).tagName || '') && !(e.dataTransfer && [...e.dataTransfer.types].includes('Files'))) return;
  e.preventDefault();
  if (e.dataTransfer) e.dataTransfer.dropEffect = 'none';
});
