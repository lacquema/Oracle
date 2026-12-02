// Oracle site: the quick fit (quickfit.js) in a background worker, so that the page stays fluid while it runs.
// In: { id, data, opt }. Out: { id, type: 'progress', f, label } a few times a second, then { id, type: 'done', r }
// or { id, type: 'error', message }. The page starts a new worker when the data change, and drops the old one.
importScripts('quickfit.js');

self.onmessage = (e) => {
  const { id, data, opt } = e.data;
  let last = 0;
  const onProgress = (f, label) => {
    const now = Date.now();
    if (now - last > 80) { last = now; self.postMessage({ id, type: 'progress', f, label }); }
  };
  try {
    const r = self.OracleQuickFit.quickFit(data, Object.assign({}, opt, { onProgress }));
    self.postMessage({ id, type: 'done', r });
  } catch (err) {
    self.postMessage({ id, type: 'error', message: String((err && err.message) || err) });
  }
};
