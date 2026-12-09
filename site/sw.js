// Oracle site: offline support. Network first (always the latest version when online),
// cached copy when offline. Bump VERSION to drop old caches.
const VERSION = 'oracle-v912.3';
const BASE = new URL('./', self.location).pathname;       // the cache holds this site only: the origin may hold others
const SHELL = [
  './', './index.html', './prepare.html', './follow.html', './analyse.html', './docs/index.html', './docs/examples.html', './docs/preparing.html', './docs/method.html', './docs/results.html', './docs/about.html', 
  './assets/css/style.css', './assets/js/boot.js', './assets/js/boot-form.js', './assets/js/layout.js', './assets/js/scenes.js', './assets/js/prepare.js', './assets/js/quickfit.js', './assets/js/parametrisation.js', './assets/js/quickfit-worker.js', './assets/js/dataplot.js', './assets/js/toml.js', './assets/js/gaia-dr4.js', './assets/js/runfacts.js', './assets/js/follow.js', './assets/js/mjd.js', './assets/js/docs.js', './assets/js/analyse.js', './assets/js/analyse-worker.js',
  './assets/img/logo-light.svg', './assets/img/logo-dark.svg', './assets/img/icon.svg',
  './assets/img/icon-192.png', './assets/fonts/Cinzel.woff2', './assets/fonts/Caveat.woff2', './manifest.webmanifest',
];

self.addEventListener('install', (e) => {
  e.waitUntil(caches.open(VERSION).then((c) => c.addAll(SHELL)).then(() => self.skipWaiting()));
});

self.addEventListener('activate', (e) => {
  e.waitUntil(caches.keys()
    .then((keys) => Promise.all(keys.filter((k) => k.startsWith('oracle-v') && k !== VERSION).map((k) => caches.delete(k))))
    .then(() => self.clients.claim()));
});

self.addEventListener('fetch', (e) => {
  const url = new URL(e.request.url);
  if (e.request.method !== 'GET' || url.origin !== location.origin || url.pathname.startsWith(BASE + 'api/')) return;   // oracle serve: live data, never cached
  e.respondWith(
    fetch(e.request, { cache: 'no-cache' })            // always ask the server, never a stale HTTP cache
      .then((res) => {
        if (res.ok) {                                  // an error page is never kept
          const copy = res.clone();
          e.waitUntil(caches.open(VERSION).then((c) => c.put(e.request, copy)).catch(() => {}));
        }
        return res;
      })
      // offline: prepare.html?mode=… is the cached prepare.html, and docs/ its index.html
      .catch(() => caches.open(VERSION).then((c) => c.match(e.request, { ignoreSearch: true })
        .then((r) => r || (url.pathname.endsWith('/') ? c.match(url.pathname + 'index.html') : undefined)))
        .then((r) => r || Response.error()))
  );
});
