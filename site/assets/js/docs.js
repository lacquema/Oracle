// Oracle site, documentation: the code blocks that are copied, and the cells of the tables that stay on one line.
// pre.sh, the lines of a terminal: each one is copied alone, without its comment (zsh, the shell of macOS, takes # in
// a line typed as an argument), and a selection by hand leaves the comments out. pre.file, the content of a file: copied
// whole, with its comments. pre.tree: not copied.
(function () {
  // the documentation was one page until version 0.1.0b5: a link to an id that is no longer on this page goes on to
  // the page that holds it now
  const MOVED = {'analyze': 'results.html', 'bound': 'method.html', 'cite': 'about.html', 'conventions': 'method.html', 'cv-d': 'preparing.html', 'cv-m': 'preparing.html', 'cv-mjd': 'preparing.html', 'cv-msg': 'preparing.html', 'cv-y': 'preparing.html', 'data': 'preparing.html', 'default-prior': 'method.html', 'derived': 'results.html', 'distance': 'method.html', 'example': 'examples.html', 'flux-priors': 'method.html', 'formulas': 'results.html', 'frames': 'results.html', 'gaia': 'preparing.html', 'gaia-dr4': 'preparing.html', 'imposes': 'method.html', 'mass-priors': 'method.html', 'masses': 'method.html', 'mjd-tool': 'preparing.html', 'model': 'method.html', 'outputs': 'results.html', 'outputs-csv': 'results.html', 'outputs-results': 'results.html', 'parameters': 'preparing.html', 'parametrisation': 'method.html', 'priors': 'method.html', 'privacy': 'about.html', 'ptyp-0': 'method.html', 'ptyp-10': 'method.html', 'ptyp-11': 'method.html', 'ptyp-110': 'method.html', 'ptyp-111': 'method.html', 'ptyp-120': 'method.html', 'ptyp-121': 'method.html', 'ptyp-20': 'method.html', 'ptyp-21': 'method.html', 'ptyp-31': 'method.html', 'ptyp-32': 'method.html', 'ptyp-40': 'method.html', 'ptyp-50': 'method.html', 'ptyp-cart': 'method.html', 'ptyp-list': 'method.html', 'ptyp-mirror': 'method.html', 'ptyp-rule': 'method.html', 'quick-fit': 'preparing.html', 'quick-fit-fills': 'preparing.html', 'quick-fit-masses': 'preparing.html', 'quick-fit-plots': 'preparing.html', 'quick-fit-solutions': 'preparing.html', 'quick-fit-what': 'preparing.html', 'ranges': 'method.html', 'reading': 'results.html', 'reproducibility': 'results.html', 'weigh': 'preparing.html'};
  const id = decodeURIComponent(location.hash.slice(1));
  if (id && !document.getElementById(id) && MOVED[id] && !location.pathname.endsWith('/' + MOVED[id])) { location.replace(MOVED[id] + location.hash); return; }
  // a link to a passage folded in a block of details opens the block (and those around it) and goes there
  function reveal(target) {
    const el = target && document.getElementById(target);
    if (!el) return;
    let closed = false;
    for (let d = el.closest('details'); d; d = d.parentElement.closest('details')) if (!d.open) { d.open = true; closed = true; }
    if (closed) requestAnimationFrame(() => el.scrollIntoView());
  }
  reveal(id);
  addEventListener('hashchange', () => reveal(decodeURIComponent(location.hash.slice(1))));
  const ICON = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M5.5 5.5 H13.5 V13.5 H5.5 Z M10.5 5.5 V2.5 H2.5 V10.5 H5.5"/></svg>';
  const DONE = '<svg viewBox="0 0 16 16" aria-hidden="true"><path d="M3 8.5 L6.5 12 L13 4.5"/></svg>';
  function button(text, name) {
    const b = document.createElement('button');
    b.type = 'button'; b.className = 'copy'; b.innerHTML = ICON; b.title = 'Copy'; b.setAttribute('aria-label', `Copy ${name}`);
    b.addEventListener('click', async () => {
      try { await navigator.clipboard.writeText(text); b.innerHTML = DONE; b.title = 'Copied'; } catch (e) { b.title = 'Could not copy'; }
      setTimeout(() => { b.innerHTML = ICON; b.title = 'Copy'; }, 1500);
    });
    return b;
  }
  const can = !!(navigator.clipboard && navigator.clipboard.writeText);
  document.querySelectorAll('.docs pre.sh').forEach((pre) => {
    const code = pre.querySelector('code'), lines = code.textContent.replace(/\n$/, '').split('\n');
    code.textContent = '';
    lines.forEach((line) => {
      const [, cmd, note] = /^(.*?)(?:\s+#\s(.*))?$/.exec(line);
      const row = document.createElement('span'), c = document.createElement('span'), n = document.createElement('span');
      row.className = 'ln'; c.className = 'cmd'; n.className = 'cm';
      c.textContent = cmd; n.textContent = note || '';
      row.append(c, n);
      if (can) row.append(button(cmd, cmd));
      code.append(row);
    });
  });
  if (can) document.querySelectorAll('.docs pre.file').forEach((pre) => pre.append(button(pre.querySelector('code').textContent, 'the block')));
  // inline code (a command, a file name) goes to the line only at its spaces, never after a hyphen, which would seem
  // part of the command: each word in a span that does not wrap, the text copied unchanged
  document.querySelectorAll('.docs article :not(pre) > code').forEach((c) => {
    if (c.children.length || !/-/.test(c.textContent)) return;
    c.replaceChildren(...c.textContent.split(/(\s+)/).map((w) => {
      if (!w || /^\s+$/.test(w)) return document.createTextNode(w);
      const s = document.createElement('span'); s.className = 'nw'; s.textContent = w; return s;
    }));
  });
  // a short cell or command (a name, a unit, oracle run) is not cut in two, as far as the table stays within the page
  document.querySelectorAll('.docs article table').forEach((t) => {
    for (const [cell, code] of [[32, 48], [26, 32], [20, 32], [14, 32], [0, 32], [14, 26], [0, 26], [0, 18], [0, 0]]) {   // the commands last
      t.querySelectorAll('td, th').forEach((c) => c.classList.toggle('nw', !t.classList.contains('fixed') && c.textContent.trim().length <= cell));
      t.querySelectorAll('td code').forEach((c) => c.classList.toggle('nw', c.textContent.length <= code));
      if (t.scrollWidth <= t.clientWidth) break;
    }
  });
})();
