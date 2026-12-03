// Oracle site: a small TOML reader, for the parameter files that Prepare writes and the docs describe.
// Tables [a.b], arrays of tables [[a.b]], key = value with strings, numbers, booleans, arrays and inline tables,
// comments, dotted names. No dates, no multi-line strings. An error says the line: "line 12: ...".
// Use: OracleToml.parse(text) -> object.
(function () {
  function parse(text) {
    const make = () => Object.create(null);                          // no inherited name ("constructor" is a name as another)
    const root = make(), headers = new Set();
    let table = root, lineNo = 0;
    const lines = String(text).replace(/^﻿/, '').split(/\r?\n/);
    const fail = (m) => { throw new Error(`line ${lineNo}: ${m}`); };
    const path = (s) => {                                             // a.b, "a.b".c: the dots between quotes are part of the name
      const keys = s.match(/"[^"]*"|'[^']*'|[^.]+|\.(?=\.|$)|^\./g) || [];
      return keys.map((k) => k.trim()).map((k) => (k === '.' || !k ? fail('empty name') : k.replace(/^(["'])(.*)\1$/, '$2')));
    };
    const walk = (keys, last) => {                                    // the table at keys, created if needed
      let t = root;
      keys.forEach((k, j) => {
        if (!(k in t)) t[k] = (j === keys.length - 1 && last === 'array') ? [] : make();
        t = t[k];
        if (Array.isArray(t)) { if (j < keys.length - 1 || last !== 'array') t = t[t.length - 1] || fail(`${k} is not a table`); }
        else if (typeof t !== 'object') fail(`${k} is a value, not a table`);
      });
      return t;
    };
    for (let i = 0; i < lines.length; i++) {
      lineNo = i + 1;
      let src = lines[i];
      const head = src.trim();
      if (!head || head.startsWith('#')) continue;
      let m;
      if ((m = head.match(/^\[\[([^\]]+)\]\]\s*(#.*)?$/))) {
        const keys = path(m[1]), arr = walk(keys, 'array');
        if (!Array.isArray(arr)) fail(`${keys.join('.')} is already a table`);
        arr.push(table = make());
        for (const h of [...headers]) if (h.startsWith(keys.join('\u0000') + '\u0000')) headers.delete(h);   // the tables inside begin again
        continue;
      }
      if ((m = head.match(/^\[([^\]]+)\]\s*(#.*)?$/))) {
        const keys = path(m[1]), id = keys.join('\u0000');
        if (headers.has(id)) fail(`[${m[1].trim()}] is given twice`);
        headers.add(id); table = walk(keys, 'table'); continue;
      }
      // key = value; an array may go on over several lines
      const eq = src.indexOf('=');
      if (eq < 0) fail('expected key = value');
      const keys = path(src.slice(0, eq).trim()), key = keys.pop();
      if (!keys.concat(key).every((k) => /^[A-Za-z0-9_-]+$/.test(k))) fail(`the name "${src.slice(0, eq).trim()}" is not allowed`);
      let into = table;                                               // a.b = 1 writes b in the table a
      for (const k of keys) { if (!(k in into)) into[k] = make(); into = into[k]; if (typeof into !== 'object' || Array.isArray(into)) fail(`${k} is not a table`); }
      let rest = src.slice(eq + 1);
      for (;;) {
        try { const [v, end] = value(rest, 0); const after = rest.slice(end).trim(); if (after && !after.startsWith('#')) fail(`unexpected "${after}"`); if (key in into) fail(`${key} is given twice`); into[key] = v; break; }
        catch (e) {
          if (e.more && i + 1 < lines.length) { rest += '\n' + lines[++i]; continue; }
          if (e.message.startsWith('line ')) throw e;
          fail(e.message);
        }
      }
    }
    return root;
  }
  // one value at position p of s: returns [value, position after it]
  function value(s, p) {
    const skip = () => { for (;;) { while (p < s.length && /\s/.test(s[p])) p++; if (s[p] === '#') { while (p < s.length && s[p] !== '\n') p++; } else return; } };
    skip();
    if (p >= s.length) { const e = new Error('missing value'); e.more = true; throw e; }
    const c = s[p];
    if (c === '"') {
      let out = ''; p++;
      while (p < s.length && s[p] !== '"') {
        if (s[p] === '\n') throw new Error('a string ends at the end of its line');
        if (s[p] === '\\') { const n = s[++p]; out += { n: '\n', t: '\t', '"': '"', '\\': '\\', r: '\r' }[n] ?? (() => { throw new Error(`unknown escape \\${n}`); })(); p++; }
        else out += s[p++];
      }
      if (p >= s.length) throw new Error('a string is not closed');
      return [out, p + 1];
    }
    if (c === "'") { const end = s.indexOf("'", p + 1); if (end < 0) throw new Error('a string is not closed'); return [s.slice(p + 1, end), end + 1]; }
    if (c === '[' || c === '{') {
      const close = c === '[' ? ']' : '}', out = c === '[' ? [] : Object.create(null);
      p++;
      for (;;) {
        skip();
        if (p >= s.length) { const e = new Error(`${c} is not closed`); e.more = true; throw e; }
        if (s[p] === close) return [out, p + 1];
        if (c === '[') { const [v, q] = value(s, p); out.push(v); p = q; }
        else {
          const m = s.slice(p).match(/^([A-Za-z0-9_-]+|"[^"]*")\s*=/);
          if (!m) throw new Error('expected key = value in { }');
          const k = m[1].replace(/^"(.*)"$/, '$1'); p += m[0].length;
          const [v, q] = value(s, p); out[k] = v; p = q;
        }
        skip();
        if (s[p] === ',') p++;
        else if (s[p] !== close) { if (p >= s.length) { const e = new Error(`${c} is not closed`); e.more = true; throw e; } throw new Error(`expected , or ${close}`); }
      }
    }
    const m = s.slice(p).match(/^(true|false|[+-]?(inf|nan)|[+-]?[0-9][0-9_]*(\.[0-9_]+)?([eE][+-]?[0-9_]+)?|[+-]?\.[0-9_]+([eE][+-]?[0-9_]+)?)/);
    if (!m) throw new Error(`not a value: ${s.slice(p).split('\n')[0].trim()}`);
    const t = m[0];
    const v = t === 'true' ? true : t === 'false' ? false : /inf/.test(t) ? (t[0] === '-' ? -Infinity : Infinity) : /nan/.test(t) ? NaN : Number(t.replace(/_/g, ''));
    return [v, p + t.length];
  }
  self.OracleToml = { parse };
})();
