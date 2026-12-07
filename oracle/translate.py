"""From a parameter file (TOML) and its CSV data files to what the Fortran reads.

The Fortran asks its questions on the standard input, in a fixed order (code/mcmc/sub/io.f, INIT_SIMU and
ENTER_PRIOR, then kepellip.f or kepu.f, INIT_DATA), and reads one data file in its own format (io.f,
READ_DATAFILE). This module checks the parameter file, then writes both. Nothing else is done to the Fortran.
"""

import math
import os
import tomllib

from . import csvdata

NEUTRAL_DISTANCE = 1000   # pc, written when the distance enters no model (radial velocities only)

JD_OFFSET = 2400000.5          # MJD = JD - 2400000.5: the dates of the CSV files are given as they are
METHODS = {"lm+mcmc": 2, "mcmc": 3, "lm": 4}
PRIOR_LAWS = {"normal": 1, "lognormal": 2, "uniform": 3, "fixed": 4}
MASS_UNITS = {"msun": "ms", "mjup": "mj"}
DATA_ORDER = ["relative_astrometry", "absolute_rv", "relative_rv", "gaia"]   # types 1 to 4 of the Fortran


class ConfigError(Exception):
    """A parameter file that cannot be run, with the list of its problems."""

    def __init__(self, problems):
        super().__init__("\n".join(problems))
        self.problems = problems


def _num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def _g(x):
    """A number written in full precision, in a form the Fortran reads (list-directed input)."""
    return repr(float(x)) if not float(x).is_integer() or abs(x) >= 1e15 else str(int(x))


# the parametrisations of an orbit in universal variables (P001-P006)
# and their type in the Fortran (PTYP = 100*mirror + 10*angles + scale; 40, 50 cartesian; 0 the former one; -1 an
# orbit left to the run, chosen with the others at the start of the MCMC)
PTYP_NAMES = ["SD", "SN", "SEP", "SD'", "SN'", "SEP'", "SD-EA", "SN-EA", "SEP-EA", "SD'-EA", "SN'-EA", "SEP'-EA",
              "SD-ER", "SN-ER", "SEP-ER", "SD'-ER", "SN'-ER", "SEP'-ER", "Cart-sigma", "Cart-g", "former", "automatic"]


def ptyp_code(name):
    """The Fortran type of a parametrisation name (prime as ' or ′, sigma as σ), None if unknown."""
    if not isinstance(name, str):
        return None
    n = name.strip().replace("\u2032", "'").replace("\u03c3", "sigma").replace("\u03a3", "sigma").lower()
    fixed = {"former": 0, "cart-sigma": 40, "cart-g": 50, "automatic": -1}
    if n in fixed:
        return fixed[n]
    ang, _, scale = n.partition("-")
    mirror = ang.endswith("'")
    ang = ang.rstrip("'")
    if ang not in ("sd", "sn", "sep") or scale not in ("", "ea", "er"):
        return None
    return 100 * mirror + 10 * ("sd", "sn", "sep").index(ang) + 10 + ("", "ea", "er").index(scale)


def ptyp_name(code):
    """The name of a Fortran type (as PTYP_NOM)."""
    for n in PTYP_NAMES:
        if ptyp_code(n) == code:
            return n
    return str(code)


PARAMS = "parameters.toml"   # the parameter file in the folder of a run (before 2026-12-07: <run>/<run>.toml, still read)


class Run:
    """A checked parameter file, with its data read."""

    def __init__(self, path):
        self.path = os.path.abspath(path)
        self.folder = os.path.dirname(self.path)
        try:
            with open(self.path, "rb") as f:
                cfg = tomllib.load(f)
        except tomllib.TOMLDecodeError as e:
            raise ConfigError([f"{os.path.basename(path)} is not valid TOML: {e}"]) from None
        problems = []
        self.problems = problems
        fit = cfg.get("fit", {})
        if "simulation" in cfg and "fit" not in cfg:
            problems.append("The section [simulation] is now called [fit].")
        self.method = fit.get("method", "lm+mcmc")
        if self.method not in METHODS:
            problems.append(f"method must be one of {', '.join(METHODS)}, not {self.method!r}.")
        self.universal = fit.get("variables", "elliptic") == "universal"
        if fit.get("variables", "elliptic") not in ("elliptic", "universal"):
            problems.append("variables must be \"elliptic\" or \"universal\".")
        # the parametrisation of the MCMC in universal variables: chosen orbit by orbit from the data (P005), the former
        # one, type 0, for every orbit, or given by name for each orbit, the innermost first, "automatic" for an orbit
        # left to the run (P009); passed to the Fortran
        # by ORACLE_PTYP; elliptic elements have no choice
        self.parametrisation = fit.get("parametrisation", "automatic")
        self.ptyp = None
        if isinstance(self.parametrisation, list):
            self.ptyp = [ptyp_code(x) for x in self.parametrisation]
            bad = [x for x, c in zip(self.parametrisation, self.ptyp) if c is None]
            if bad:
                problems.append(f"parametrisation: unknown name {bad[0]!r}; the names are {', '.join(PTYP_NAMES)}.")
        elif self.parametrisation not in ("automatic", "former"):
            problems.append("parametrisation must be \"automatic\", \"former\" or a list of names, one per orbit.")
        if self.ptyp is not None and all(c == -1 for c in self.ptyp):          # every orbit left to the run
            self.ptyp, self.parametrisation = None, "automatic"
        self.precision = self._int(fit, "precision", 7, 1, 15)
        self.threads = self._int(fit, "threads", 8, 1, 4096)
        self.dump_every = self._int(fit, "dump_every", 10_000_000, 0, None)
        # the models kept after convergence (M064): almost independent, 50 000 are enough; passed by ORACLE_NMODELS
        self.models = self._int(fit, "models", 50_000, 800, 10_000_000)
        self.seed = fit.get("seed")
        if self.seed is not None and not (isinstance(self.seed, int) and 1 <= self.seed <= 2_000_000_000):
            problems.append("seed is a whole number from 1 to 2000000000.")
        # the name of the run: output, else that of the parameter file, X.toml -> X; the copy kept in the folder of a run
        # is parameters.toml (PARAMS), named after its folder
        stem = os.path.splitext(os.path.basename(self.path))[0]
        name = fit.get("output", os.path.basename(self.folder) if os.path.basename(self.path) == PARAMS else stem)
        if not (isinstance(name, str) and csvdata.safe_name(name)):
            problems.append("output takes letters, digits, dots, dashes and underscores only.")
        self.name = name
        self.note = fit.get("note", "")
        if not isinstance(self.note, str):
            problems.append("note is a text in quotes.")
            self.note = ""

        self._read_data(cfg.get("data", {}))
        self._read_system(cfg.get("system", {}), cfg.get("priors", {}).get("distance"), cfg.get("priors", {}).get("mass", []))
        self._read_orbits(cfg.get("orbits", []), cfg.get("ranges", {}))
        if self.ptyp is not None and self.orbits and len(self.ptyp) != len(self.orbits):
            problems.append(f"parametrisation lists {len(self.ptyp)} names for {len(self.orbits)} orbits.")
        self._read_priors(cfg.get("priors", {}).get("mass", []))
        self._read_flux(cfg.get("priors", {}).get("flux", []))
        self._read_unbound(cfg.get("priors", {}).get("unbound"))
        # the data of the central body alone (its radial velocities, Gaia) give only a mass function: without a prior
        # on a mass, the likelihood stays flat along a curve of (m0, m) to infinity (docs, What fixes the masses)
        if self.rows and not ({"relative_astrometry", "relative_rv"} & set(self.rows)) and not self.priors:
            self.problems.append("Without relative astrometry or relative radial velocities, the data do not fix the "
                                 "masses. Add a prior on one mass, for example that of the central body.")

        epoch = fit.get("reference_epoch")
        if epoch is None:
            dates = [r["mjd"] for rows in self.rows.values() for r in rows]
            epoch = (min(dates) + max(dates)) / 2 if dates else None
        elif not _num(epoch):
            problems.append("reference_epoch is a date in MJD.")
            epoch = None
        elif epoch > 2.3e6:
            problems.append("reference_epoch looks like a Julian day: give MJD (JD - 2400000.5).")
        self.epoch = epoch
        if problems:
            raise ConfigError(problems)

    # ----- reading and checking each part -----

    def _int(self, table, key, default, lo, hi):
        v = table.get(key, default)
        if not (isinstance(v, int) and not isinstance(v, bool) and v >= lo and (hi is None or v <= hi)):
            self.problems.append(f"{key} is a whole number" + (f" from {lo} to {hi}." if hi else f", {lo} or more."))
            return default
        return v

    def _read_data(self, data):
        self.data, self.rows, self.columns = {}, {}, {}
        unknown = [k for k in data if k not in DATA_ORDER]
        if unknown:
            self.problems.append(f"Unknown data section{'s' if len(unknown) > 1 else ''}: "
                                 + ", ".join(f"[data.{k}]" for k in unknown) + ".")
        for key in DATA_ORDER:
            if key not in data:
                continue
            table = data[key]
            file = table.get("file")                                   # one file, or several of the same type
            names = [file] if isinstance(file, str) else file
            if not (isinstance(names, list) and names and all(isinstance(x, str) and x for x in names)):
                self.problems.append(f"[data.{key}] needs file = \"name.csv\", or file = [\"a.csv\", \"b.csv\"].")
                continue
            kind = key
            if key == "relative_astrometry":
                fmt = table.get("format", "radec")
                if fmt not in ("radec", "seppa"):
                    self.problems.append("[data.relative_astrometry] format is \"radec\" or \"seppa\".")
                    continue
            rows, columns, ok = [], set(), True                        # the files of one type end to end, in their order
            fmts = []                                                  # relative astrometry: the format of each file
            for name in names:
                path = name if os.path.isabs(name) else os.path.join(self.folder, name)
                if not os.path.isfile(path):
                    self.problems.append(f"Data file not found: {name} (looked in {os.path.dirname(path)}).")
                    ok = False
                    continue
                if key == "relative_astrometry":                       # each file in its own format, read from its columns
                    kind = f"{key}/{csvdata.astrometry_format(path) or fmt}"
                    fmts.append(kind.split("/")[1])
                try:
                    r, c = csvdata.read(path, kind, name)
                except csvdata.DataError as e:
                    self.problems.append(str(e))
                    ok = False
                    continue
                rows += r
                columns |= c
            if not ok:
                continue
            table = dict(table)
            if fmts and len(set(fmts)) > 1:                            # (Sep, PA) and (Dec, RA) together: all in (Dec, RA)
                rows = [csvdata.seppa_to_radec(x) if "sep_mas" in x else x for x in rows]
                columns = (columns - {"sep_mas", "pa_deg", "dsep_mas", "dpa_deg"}) | {"dec_mas", "ra_mas", "ddec_mas", "dra_mas", "corr"}
                table["format"] = "radec"
            elif fmts:
                table["format"] = fmts[0]
            self.rows[key], self.columns[key] = rows, columns
            self.data[key] = dict(table, files=names)
        # the first guesses of the offset and of the jitters: given, as in Prepare (no default value to forget)
        rv = self.data.get("absolute_rv")
        if rv is not None:
            if not _num(rv.get("offset_guess")):
                self.problems.append("[data.absolute_rv] give offset_guess, the first guess of the offset in km/s.")
            if rv.get("jitter", True) and not (_num(rv.get("jitter_guess")) and rv["jitter_guess"] > 0):
                self.problems.append("[data.absolute_rv] give jitter_guess, the first guess of the jitter in km/s, above 0.")
        gaia = self.data.get("gaia")
        if gaia is not None and gaia.get("jitter", True) and not (_num(gaia.get("jitter_guess")) and gaia["jitter_guess"] > 0):
            self.problems.append("[data.gaia] give jitter_guess, the first guess of the jitter in mas, above 0.")
        if not self.data and not self.problems:
            self.problems.append("No data file: add at least one [data.…] section.")

    @staticmethod
    def scale_prior(mass_priors, star_rv):
        """Whether a prior on the masses fixes the scale of relative astrometry, and so the parallax (the dynamical
        parallax, G022): with the radial velocities of the central body every mass is measured up to the scale, so any
        prior does; with relative astrometry alone only the masses inside each orbit are, so a prior must not split m0
        from m1 (the same coefficient for both: the total mass, or an outer companion)."""
        for p in mass_priors if isinstance(mass_priors, list) else []:
            c = p.get("coefficients") if isinstance(p, dict) else None
            if not (isinstance(c, list) and len(c) >= 2 and all(_num(x) for x in c) and any(c)):
                continue
            if star_rv or c[0] == c[1]:
                return True
        return False

    def _read_system(self, system, prior, mass_priors=()):
        """The distance (docs, The distance). The data measure it (Gaia, or relative astrometry with relative radial
        velocities): fitted, from [system] parallax, with [priors.distance] as an outer measurement if given. They
        need it without measuring it (relative astrometry otherwise): [priors.distance], fixed or normal. They do not
        use it (radial velocities only): nothing, a neutral value for the Fortran. The form before 2026-11-24,
        [system] distance = { value, unit, uncertainty }, is still read as it was."""
        has = set(self.data)
        gaia, rel = "gaia" in has, "relative_astrometry" in has
        # measured by the data (Gaia, or relative astrometry with relative velocities), or by them with a prior on a
        # mass that fixes their scale (relative astrometry, G022): fitted, without a prior on the distance
        measured = gaia or (rel and "relative_rv" in has) or (rel and self.scale_prior(mass_priors, "absolute_rv" in has))
        self.distance, self.distance_sigma, self.distance_law = None, None, None   # sigma: a number or None
        units = ("pc", "mas")
        if prior is not None:
            if "distance" in system:
                self.problems.append("Give the distance once, in [priors.distance] (or [system] distance, its former place).")
            law, unit = prior.get("law", "normal"), str(prior.get("unit", "pc")).lower()
            if unit not in units:
                self.problems.append("[priors.distance] unit is \"pc\" or \"mas\".")
            if law == "fixed":
                v = prior.get("value")
                if not (_num(v) and v > 0):
                    self.problems.append("[priors.distance] law = \"fixed\" takes value, above 0.")
                self.distance = (v, unit)                            # with Gaia, the Fortran holds it by a narrow law (G020)
            elif law == "normal":
                v, sig = prior.get("mean"), prior.get("sigma")
                if not (_num(v) and v > 0 and _num(sig) and sig > 0):
                    self.problems.append("[priors.distance] law = \"normal\" takes mean and sigma, above 0.")
                self.distance, self.distance_sigma = (v, unit), sig
            else:
                self.problems.append("[priors.distance] law is \"fixed\" or \"normal\".")
            self.distance_law = law
        elif "distance" in system:                                    # the former place: as it was read before
            d = system.get("distance", {})
            self.distance = (d.get("value"), str(d.get("unit", "pc")).lower())
            self.distance_sigma = d.get("uncertainty")
            if self.distance_sigma is not None and not (_num(self.distance_sigma) and self.distance_sigma > 0):
                self.problems.append("[system] distance uncertainty: a number above 0, in the unit of the distance, or nothing.")
            self.distance_law = ("normal" if self.distance_sigma is not None
                                 else "free" if gaia else "fixed")          # Gaia fitted it, as before
        elif measured:                                                # fitted without prior, from its first guess
            v = system.get("parallax")
            if not (_num(v) and v > 0):
                self.problems.append("[system] parallax = …  # mas, the first guess of the parallax, which the data measure"
                                     + ("" if gaia or "relative_rv" in has else " with the prior on a mass") + ".")
            self.distance = (v, "mas")
            self.distance_law = "free"
        elif rel:
            self.problems.append("Relative astrometry alone does not measure the distance: give it in [priors.distance], "
                                 "law = \"fixed\" with value, or law = \"normal\" with mean and sigma, and unit = \"pc\" or \"mas\", "
                                 "or give a prior on a mass that fixes the scale: the total mass (the same coefficient for m0 and m1), "
                                 "or any mass with the radial velocities of the central body.")
        else:                                                          # in no model: a neutral value for the Fortran
            self.distance, self.distance_law = (NEUTRAL_DISTANCE, "pc"), "unused"
        if self.distance is not None and self.distance[0] is not None and not (_num(self.distance[0]) and self.distance[0] > 0
                                                                                and self.distance[1] in units):
            self.problems.append("The distance is a value above 0, in \"pc\" or \"mas\".")
        m = system.get("central_mass", {})
        self.m0 = m.get("value")
        if not (_num(self.m0) and self.m0 > 0 and str(m.get("unit", "Msun")).lower() == "msun"):
            self.problems.append("[system] central_mass = { value = …, unit = \"Msun\" }, above 0.")

    def _orbit_list(self, orbits):
        """The orbits in their order: [orbits.1], [orbits.2]... (numbered from 1, the innermost first, as the index of
        the data), or the former form, a list [[orbits]] in the order of the file."""
        if isinstance(orbits, list):
            return orbits
        if not isinstance(orbits, dict):
            self.problems.append("The orbits are tables [orbits.1], [orbits.2]..., one per companion.")
            return []
        keys = sorted(orbits, key=lambda k: int(k) if str(k).isdigit() else 0)
        if not all(str(k).isdigit() for k in keys) or [int(k) for k in keys] != list(range(1, len(keys) + 1)):
            self.problems.append(f"The orbits are numbered 1, 2, 3... without a gap ([orbits.1], [orbits.2]...), not {', '.join(map(str, orbits))}.")
            return []
        return [orbits[k] for k in keys]

    def _read_orbits(self, orbits, ranges):
        self.orbits = []
        given, orbits = orbits, self._orbit_list(orbits)
        if not given:
            self.problems.append("No orbit: add one table [orbits.1], [orbits.2]... per companion.")
        for j, o in enumerate(orbits, start=1):
            # universal variables take the periastron q (a converted if given); elliptic elements take a
            size = "q" if self.universal and "q" in o else "a"
            if not self.universal and "q" in o:
                self.problems.append(f"Orbit {j}: q is for universal variables; with elliptic elements give a.")
                continue
            miss = [k for k in ("mass", size, "e", "i", "Omega", "omega", "tp") if k not in o]
            if miss:
                self.problems.append(f"Orbit {j}: missing {', '.join(miss)} (the first guess is needed).")
                continue
            mass = o["mass"] if isinstance(o["mass"], dict) else {}
            unit = MASS_UNITS.get(str(mass.get("unit", "")).lower())
            vals = [mass.get("value"), o[size], o["e"], o["i"], o["Omega"], o["omega"], o["tp"]]
            if not all(_num(v) for v in vals) or unit is None:
                self.problems.append(f"Orbit {j}: numbers expected, and mass = {{ value = …, unit = \"Mjup\" or \"Msun\" }}.")
                continue
            if vals[0] <= 0 or vals[1] <= 0 or vals[2] < 0:
                self.problems.append(f"Orbit {j}: the mass and {size} must be above 0, e not negative.")
            if size == "a" and self.universal and vals[2] >= 1:
                self.problems.append(f"Orbit {j}: with e ≥ 1, give the periastron q instead of a.")
            if vals[2] >= 1 and not self.universal:
                self.problems.append(f"Orbit {j}: e ≥ 1 needs variables = \"universal\".")
            if vals[6] > 2.3e6:
                self.problems.append(f"Orbit {j}: tp looks like a Julian day: give MJD.")
            q = vals[1] if size == "q" else vals[1] * (1 - vals[2])
            self.orbits.append(dict(m=vals[0], unit=unit, a=vals[1] if size == "a" else None, q=q, e=vals[2], i=vals[3], W=vals[4], w=vals[5],
                                    tp=vals[6], beta=o.get("beta")))     # beta: the former place of [[priors.flux]]
        top = max([r["index"] for k in ("relative_astrometry", "relative_rv") for r in self.rows.get(k, [])], default=0)
        if top > len(orbits) and not (given and not orbits):          # orbits misnumbered: said once, above
            self.problems.append(f"The data have companion {top}, but there are only {len(orbits)} orbits.")

        def pair(key, default):
            v = ranges.get(key, default)
            if not (isinstance(v, list) and len(v) == 2 and all(_num(x) for x in v) and v[0] < v[1]):
                self.problems.append(f"[ranges] {key} = [lowest, highest].")
                return default
            return v
        # defaults as in Prepare (and the documentation): wide enough never to cut
        self.range_e = pair("e", [0.0, 0.99])
        if not self.universal and self.range_e[1] >= 1:              # as in Prepare: bound orbits only with elliptic elements
            self.problems.append("[ranges] e must stay below 1 with elliptic elements (variables = \"universal\" for e ≥ 1).")
        if self.universal:
            # universal variables: the Fortran bounds the periastron q, not a, and not the period
            if "q" not in ranges and ("a" in ranges or "period" in ranges):
                self.problems.append("With universal variables, [ranges] needs q = [lowest, highest], "
                                     "the periastron distance in au (a and period are not used).")
            self.range_q = pair("q", [0.01, 10000.0])
        else:
            self.range_p = pair("period", [1.0, 10000000.0])
            self.range_a = pair("a", [0.01, 10000.0])

    def _read_flux(self, flux):
        """The flux fractions beta of the companions in the light that Gaia sees, the photocenter (G012): [[priors.flux]],
        source (the index of the Gaia measurements, 0), body (the companion), law = "fixed" and value, or law = "normal"
        with mean and sigma (G024: fitted, with a gaussian prior, on beta >= 0 and a sum below 1); that of companion 1 is
        needed with Gaia data, the others are 0 when not given. The former form, beta in each orbit, is still read."""
        n, gaia = len(self.orbits), "gaia" in self.rows
        old = {j: o["beta"] for j, o in enumerate(self.orbits, start=1) if o["beta"] is not None}
        given, sigma = {}, {}
        if not isinstance(flux, list) or not all(isinstance(p, dict) for p in flux):
            self.problems.append("The priors on the fluxes are tables [[priors.flux]].")
            flux = []
        if flux and old:
            self.problems.append("Give the flux fractions once, in [[priors.flux]] (or as beta in the orbits, their former place).")
        for p in flux:
            body, value = p.get("body"), p.get("value")
            if type(p.get("source", 0)) is not int or p.get("source", 0) != 0:
                self.problems.append("[[priors.flux]] source is 0, the central body, the only Gaia source that Oracle reads.")
            elif type(body) is not int or not 1 <= body <= max(n, 1):
                self.problems.append(f"[[priors.flux]] body is the number of a companion, from 1 to {max(n, 1)}.")
            elif body in given:
                self.problems.append(f"Two priors [[priors.flux]] bear on companion {body}.")
            elif p.get("law") == "normal":
                mean, sig = p.get("mean"), p.get("sigma")
                if not (_num(sig) and sig > 0):
                    self.problems.append(f"[[priors.flux]] law = \"normal\" takes mean and sigma, above 0 (companion {body}).")
                given[body], sigma[body] = mean, sig
            elif p.get("law") != "fixed":
                self.problems.append("[[priors.flux]] law is \"fixed\" with value, or \"normal\" with mean and sigma.")
            else:
                given[body] = value
        bad = set()
        for j, v in {**old, **given}.items():
            if not (_num(v) and 0 <= v < 1):
                bad.add(j)
                self.problems.append(f"The flux fraction of companion {j} is between 0 and 1.")
        for j, o in enumerate(self.orbits, start=1):
            o["beta"] = {**old, **given}.get(j, 0.0)
            o["beta_sigma"] = sigma.get(j, 0.0) if _num(sigma.get(j)) else 0.0
        if not bad and sum(o["beta"] for o in self.orbits) >= 1:
            self.problems.append("The flux fractions add up to 1 or more, which leaves no light to the central body.")
        if gaia and n and not flux and 1 not in old or gaia and n and flux and 1 not in given:
            self.problems.append("With Gaia data, give the flux fraction of companion 1, the part of the light in the G band "
                                 "that comes from it (0 for a dark one), in [[priors.flux]].")

    def _read_unbound(self, u):
        """The prior of the unbound orbits (M068, docs Bound or unbound): an unbound orbit is a passing star, weighted by
        rate (e-1)^1.5 exp(-v_inf^2/(2 dispersion^2)). Passed to the Fortran by ORACLE_FLYBY_EPS and ORACLE_FLYBY_SIGMA;
        dispersion = 0 leaves the unbound orbits without it. Bound orbits only with elliptic elements: no effect then."""
        self.unbound = dict(rate=1.0, dispersion=2.0)
        if u is None:
            return
        if not isinstance(u, dict) or set(u) - {"rate", "dispersion"}:
            self.problems.append("[priors.unbound] takes rate and dispersion (km/s).")
            return
        r, d = u.get("rate", 1.0), u.get("dispersion", 2.0)
        if not (_num(r) and 0 < r <= 1):
            self.problems.append("[priors.unbound] rate is a number above 0, at most 1.")
        elif not (_num(d) and d >= 0):
            self.problems.append("[priors.unbound] dispersion is a velocity in km/s, 0 or more (0: no such prior).")
        else:
            self.unbound = dict(rate=float(r), dispersion=float(d))

    def _read_priors(self, priors):
        self.priors, self.prior_info = [], []                        # for the Fortran, and as written (for status.json)
        n = len(self.orbits) + 1
        for k, p in enumerate(priors, start=1):
            coefs = p.get("coefficients")
            law = p.get("law")
            unit = MASS_UNITS.get(str(p.get("unit", "")).lower())
            if not (isinstance(coefs, list) and len(coefs) == n and all(_num(c) for c in coefs)) or not any(coefs):
                self.problems.append(f"Prior {k}: coefficients is a list of {n} numbers (central body first), not all 0.")
                continue
            # one orbit without data of the central body: the Fortran fits the total mass only (no individual masses,
            # MULTIPLA false) and stops on a prior that splits m0 from m1 (M012)
            if n == 2 and coefs[0] != coefs[1] and not ({"absolute_rv", "gaia"} & set(self.data)):
                self.problems.append(f"Prior {k}: with one orbit and no data of the central body (its radial velocities, Gaia), "
                                     "only the total mass is fitted, so a prior bears on it (coefficients = [1, 1]).")
                continue
            if law not in PRIOR_LAWS or unit is None:
                self.problems.append(f"Prior {k}: law is one of {', '.join(PRIOR_LAWS)}, and unit \"Msun\" or \"Mjup\".")
                continue
            keys = {"normal": ("mean", "sigma"), "lognormal": ("mean", "sigma"), "uniform": ("min", "max"),
                    "fixed": ("value",)}[law]
            vals = [p.get(x) for x in keys]
            if not all(_num(v) for v in vals):
                self.problems.append(f"Prior {k}: {' and '.join(keys)} needed.")
                continue
            if law in ("normal", "lognormal") and vals[1] <= 0 or law == "uniform" and vals[1] <= vals[0] \
                    or law in ("lognormal", "fixed") and vals[0] <= 0:
                self.problems.append(f"Prior {k}: the values do not make a {law} law.")
                continue
            self.priors.append((coefs, PRIOR_LAWS[law], vals, unit))
            self.prior_info.append(dict(coefficients=coefs, law=law, **dict(zip(keys, vals)),
                                        unit="Msun" if str(p.get("unit")).lower() == "msun" else "Mjup"))

    def setup(self):
        """What this run is, in a few lines (kept in status.json, for the summary of the runs of a system)."""
        return dict(file=os.path.basename(self.path), method=self.method,
                    variables="universal" if self.universal else "elliptic", orbits=len(self.orbits),
                    parametrisation=self.parametrisation if self.universal else None,
                    data={k: dict(file=", ".join(self.data[k]["files"]), n=len(v)) for k, v in self.rows.items()},
                    flux=[o["beta"] for o in self.orbits] if "gaia" in self.rows else None,
                    flux_sigma=[o["beta_sigma"] for o in self.orbits] if "gaia" in self.rows and any(o["beta_sigma"] > 0 for o in self.orbits) else None,
                    priors=self.prior_info, reference_epoch=self.epoch, seed=self.seed, threads=self.threads,
                    models=self.models, unbound=self.unbound if self.universal else None,
                    distance=dict(value=self.distance[0], unit=self.distance[1], law=self.distance_law,
                                  uncertainty=self.distance_sigma if _num(self.distance_sigma) else None),
                    ranges=dict(q=self.range_q, e=self.range_e) if self.universal
                    else dict(period=self.range_p, a=self.range_a, e=self.range_e))

    def data_files(self):
        """The data files the parameter file names, as written in it (relative to its folder, or absolute)."""
        return [name for key in DATA_ORDER if key in self.data for name in self.data[key]["files"]]

    # ----- what the Fortran reads -----

    def data_file(self):
        """The data file of the Fortran: all the types in one file, blocks ended by a line of dashes."""
        dash = "-" * 40
        out = [f"{JD_OFFSET} JD offset (dates are MJD)", dash]
        corr = "corr" in self.columns.get("relative_astrometry", set())
        for t, key in enumerate(DATA_ORDER, start=1):
            rows = self.rows.get(key)
            if not rows:
                continue
            if key == "relative_astrometry":
                seppa = self.data[key].get("format", "radec") == "seppa"
                cols = ["sep_mas", "pa_deg", "dsep_mas", "dpa_deg"] if seppa else ["dec_mas", "ra_mas", "ddec_mas", "dra_mas"]
                head = "I MJD " + ("Sep PA dSep dPA" if seppa else "Dec RA dDec dRA") + (" Corr" if corr else "")
                lines = [" ".join([str(r["index"]), _g(r["mjd"])] + [_g(r[c]) for c in cols]
                                  + ([_g(r.get("corr", 0.0))] if corr else [])) for r in rows]
            elif key == "absolute_rv":
                head = "MJD RV dRV"
                lines = [f"{_g(r['mjd'])} {_g(r['rv_kms'])} {_g(r['drv_kms'])}" for r in rows]
            elif key == "relative_rv":
                head = "I MJD RV dRV"
                lines = [f"{r['index']} {_g(r['mjd'])} {_g(r['rv_rel_kms'])} {_g(r['drv_rel_kms'])}" for r in rows]
            else:
                head = "MJD w dw psi fplx colour"
                lines = [" ".join(_g(r[c]) for c in ("mjd", "w_mas", "dw_mas", "psi_deg", "fplx"))
                         + " " + _g(r.get("color", 0.0)) for r in rows]
            out += [str(t), head, dash] + lines + [dash]
        return "\n".join(out) + "\n"

    def answers(self, data_name="data.dat", results="results.dat", dump="dump.dat"):
        """The answers to the questions of the Fortran, one per line, in the order it asks them."""
        has = {k: k in self.rows for k in DATA_ORDER}
        rv, gaia = self.data.get("absolute_rv", {}), self.data.get("gaia", {})
        rel = self.data.get("relative_astrometry", {})
        a = [str(METHODS[self.method]),
             " ".join(str(int(has[k])) for k in DATA_ORDER),
             str(len(self.orbits)),
             data_name,
             f"1d-{self.precision}",
             f"2 {2 if rel.get('format') == 'seppa' else 1} {int('corr' in self.columns.get('relative_astrometry', set()))}"]
        if has["absolute_rv"]:
            a.append(str(int(bool(rv.get("jitter", True)))))
        if has["gaia"]:
            a.append(str(int(bool(gaia.get("jitter", True)))))
            a.append(str(int("color" in self.columns["gaia"])))
            # the flux fractions, then the sigmas of their gaussian priors when one is fitted (G024)
            free = any(o["beta_sigma"] > 0 for o in self.orbits)
            a.append(" ".join([_g(o["beta"]) for o in self.orbits] + ([_g(o["beta_sigma"]) for o in self.orbits] if free else [])))
        v, unit = _g(self.distance[0]), self.distance[1]                       # its type, then its values (G020)
        if self.distance_law == "free":
            distance = ["0", f"{v} {unit}"]                                     # free, without prior
        elif self.distance_law == "normal":
            distance = ["1", f"{v} {_g(self.distance_sigma)} {unit}"]          # gaussian prior
        else:
            distance = ["2", f"{v} {unit}"]                                     # fixed, or in no model ("unused")
        a += distance
        a += [_g(self.m0), results, dump, str(self.dump_every),
              str(len(self.priors))]
        for coefs, law, vals, unit in self.priors:
            a += [" ".join(_g(c) for c in coefs), str(law), " ".join(_g(v) for v in vals) + f" {unit}"]
        a.append(_g(self.epoch))
        if has["absolute_rv"]:
            a.append(f"{_g(rv['offset_guess'])} {_g(rv.get('jitter_guess', 0.01))}")   # without a fitted jitter, the Fortran still reads one
        if has["gaia"] and gaia.get("jitter", True):
            a.append(_g(gaia["jitter_guess"]))
        for o in self.orbits:
            scale = o["q"] if self.universal else o["a"]                     # universal variables take q
            a.append(" ".join([_g(o["m"]), o["unit"], _g(scale)] + [_g(o[k]) for k in ("e", "i", "W", "w", "tp")]))
        if self.universal:
            a.append(" ".join(_g(x) for x in self.range_q))
        else:
            a += [" ".join(_g(x) for x in self.range_p), " ".join(_g(x) for x in self.range_a)]
        a.append(" ".join(_g(x) for x in self.range_e))
        return "\n".join(a) + "\n"
