// Oracle site, documentation: the code blocks that are copied, and the cells of the tables that stay on one line.
// pre.sh, the lines of a terminal: each one is copied alone, without its comment (zsh, the shell of macOS, takes # in
// a line typed as an argument), and a selection by hand leaves the comments out. pre.file, the content of a file: copied
// whole, with its comments. pre.tree: not copied.
(function () {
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
  // a short cell or command (a name, a unit, oracle run) is not cut in two, as far as the table stays within the page
  document.querySelectorAll('.docs article table').forEach((t) => {
    for (const [cell, code] of [[32, 48], [26, 32], [20, 32], [14, 32], [0, 32], [14, 26], [0, 26], [0, 18], [0, 0]]) {   // the commands last
      t.querySelectorAll('td, th').forEach((c) => c.classList.toggle('nw', !t.classList.contains('fixed') && c.textContent.trim().length <= cell));
      t.querySelectorAll('td code').forEach((c) => c.classList.toggle('nw', c.textContent.length <= code));
      if (t.scrollWidth <= t.clientWidth) break;
    }
  });
})();
