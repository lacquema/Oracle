// The parametrisation of each orbit in the MCMC (universal variables), chosen from the data and the quick fit, the
// innermost orbit first. The same tree as CHOIX_PTYP in kepu.f (P005, P006), except for one question: an orbit is
// determined, not covered, when the quick fit weighs its period to better than 3 % (sigma(ln P) < 0.03, from the
// curvature of the chi2). That sets the whole banc of one resolved orbit apart without an error, whatever the arc.
// Written in [fit] parametrisation, one name per orbit (P009).
(function () {
  const DETERMINED = 0.03;                                          // sigma(ln P) below which the conic is known

  // the name of a type, as PTYP_NOM in kepu.f, with a prime for the mirror
  function name(code) {
    if (code === 0) return 'former';
    if (code === 40) return 'Cart-σ';
    if (code === 50) return 'Cart-g';
    const ang = ['', 'SD', 'SN', 'SEP'][Math.floor((code % 100) / 10)];
    return ang + (code >= 100 ? '′' : '') + ['', '-EA', '-ER'][code % 10];
  }

  // data: { astro: [{ k }], rvStar: [], rvRel: [{ k }], gaia: [] } (k from 1, the innermost companion);
  // fit: the result of OracleQuickFit.quickFit (its best solution and the deviations weigh.sd); opt: its options,
  // whose period window (pmin, pmax, days) also bounds a determined orbit (an L-M lost far away can look sharp);
  // returns, for each orbit, { code, name, slnP, determined } and the warnings of the run
  function choose(data, fit, opt) {
    const orbits = fit.solutions[0].s.orbits, sd = fit.weigh && fit.weigh.sd ? fit.weigh.sd.orbits : [], n = orbits.length;
    const has = (rows, k) => rows.some((r) => r.k === k);
    const resol = orbits.map((_, j) => has(data.astro, j + 1));
    const vrp = orbits.map((_, j) => has(data.rvRel, j + 1));
    const gaia = data.gaia.length > 0, rvStar = data.rvStar.length > 0;
    const multipla = n > 1 || rvStar || gaia;                       // the masses of the bodies fitted apart
    // how well the period is weighed: unknown (no curvature, the L-M lost) counts as not determined
    const slnP = orbits.map((o, j) => (sd[j] && sd[j].P !== null && isFinite(sd[j].P) ? sd[j].P / o.P : Infinity));
    const inWindow = (P) => !opt || ((!opt.pmin || P >= opt.pmin) && (!opt.pmax || P <= opt.pmax));
    // an unbound orbit has no period: never determined, so a resolved one is on a partial arc (COUV in kepu.f)
    const det = slnP.map((s, j) => orbits[j].e < 1 && s < DETERMINED && inWindow(orbits[j].P));
    const npart = resol.filter((r, j) => r && !det[j]).length;
    const warnings = [];
    const out = orbits.map((o, j) => {
      const vueVR = rvStar || vrp.slice(j).some(Boolean);
      const vueAst = gaia || resol.slice(j).some(Boolean);
      const retro = o.i > 90;
      let ie = 0;
      if (!(resol[j] || vrp[j]) && multipla) ie = 1;
      else if (!vueAst && vrp[j]) ie = 2;
      let code;
      if (resol[j] && !det[j]) {
        code = npart === 1 ? 50 : 40;
        if (Math.min(o.i, 180 - o.i) < 5) warnings.push(`Orbit ${j + 1}: seen face-on on a poorly determined arc, so the run may converge slowly or not at all.`);
      } else {
        let ia = 1, im = 0;
        if (resol[j] || gaia) { if (vueVR) ia = 2; if (retro) im = 1; }
        else { if (vueVR) ia = 3; if (retro && !vueVR) im = 1; }
        code = 100 * im + 10 * ia + ie;
        // not resolved and unbound: no polar parametrization applies, the former one is kept, as in kepu.f
        if (o.e >= 1) { warnings.push(`Orbit ${j + 1}: unbound in the quick fit and not resolved, so it keeps the former parametrization.`); code = 0; }
      }
      return { code, name: name(code), slnP: slnP[j], determined: det[j] };
    });
    if (npart >= 2) warnings.push(`${npart} resolved orbits are poorly determined, so the run may be long.`);
    return { orbits: out, warnings };
  }

  self.OracleParametrisation = { choose, name, DETERMINED };
})();
