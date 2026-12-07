"""Data files of Oracle: one CSV file per type of data, recognised from its columns.

The same rules as the Prepare page of the site (site/assets/js/prepare.js, readFile), so that a file accepted
there is accepted here: a byte order mark is dropped; the separator is a comma, a semicolon (then a decimal
comma is allowed) or a tab; quotes around cells are dropped; columns other than the expected ones are ignored
(an instrument name, for instance). Dates are MJD.
"""

import math
import re

# key of the type in config.toml -> required columns, optional columns, smallest and largest index
TYPES = {
    "relative_astrometry/radec": (["index", "mjd", "dec_mas", "ra_mas", "ddec_mas", "dra_mas"], ["corr"], 1, None),
    "relative_astrometry/seppa": (["index", "mjd", "sep_mas", "pa_deg", "dsep_mas", "dpa_deg"], ["corr"], 1, None),
    "absolute_rv": (["index", "mjd", "rv_kms", "drv_kms"], [], 0, 0),
    "relative_rv": (["index", "mjd", "rv_rel_kms", "drv_rel_kms"], [], 1, None),
    "gaia": (["index", "mjd", "w_mas", "dw_mas", "psi_deg", "fplx"], ["color"], 0, 0),
}
UNCERTAINTIES = {"ddec_mas", "dra_mas", "dsep_mas", "dpa_deg", "drv_kms", "drv_rel_kms", "dw_mas"}


class DataError(Exception):
    """A data file that cannot be used, with a message for the user."""


def _split(line, sep):
    return [c.strip().strip('"').strip("'").strip() for c in line.split(sep)]


def read(path, key, shown=None):
    """Read the file `path` (named `shown` in the messages) as the type `key` of TYPES. Returns (rows, columns): one dict of floats per row,
    and the set of columns present (to know about `corr` and `color`)."""
    shown = shown or path
    with open(path, encoding="utf-8-sig") as f:
        # numbered as in the file; empty lines and comments ("#", where a copy comes from) left out
        lines = [(k, l) for k, l in enumerate(f.read().splitlines(), start=1) if l.strip() and not l.lstrip().startswith("#")]
    if not lines:
        raise DataError(f"{shown}: the file is empty.")
    head = lines[0][1]
    sep = "\t" if "\t" in head else ";" if ";" in head else ","
    decimal_comma = sep == ";"
    cols = [c.lower() for c in _split(head, sep)]
    need, opt, imin, imax = TYPES[key]
    # index may be left out: every line is then of the smallest index the type allows, the central body or companion 1
    missing = [c for c in need if c not in cols and c != "index"]
    if missing:
        raise DataError(f"{shown}: missing column{'s' if len(missing) > 1 else ''} {', '.join(missing)}.")
    twice = sorted({c for c in cols if c and cols.count(c) > 1})
    if twice:
        raise DataError(f"{shown}: column {', '.join(twice)} appears twice.")
    used = [c for c in need if c != "index" or c in cols] + [c for c in opt if c in cols]
    where = {c: cols.index(c) for c in used}
    rows, errors = [], []
    for k, line in lines[1:]:
        cells = _split(line, sep)
        row, bad = {}, None
        for c in used:
            text = cells[where[c]] if where[c] < len(cells) else ""
            if decimal_comma:
                text = text.replace(",", ".")
            try:
                row[c] = float(text)
            except ValueError:
                bad = f"{c} is not a number" if text else f"{c} is empty"
                break
            if not math.isfinite(row[c]):
                bad = f"{c} is not a finite number"
                break
        if bad is None:
            if any(row[c] <= 0 for c in used if c in UNCERTAINTIES):
                bad = "an uncertainty is not above 0"
            elif "corr" in row and not abs(row["corr"]) < 1:
                bad = "corr must be between -1 and 1"
            elif "sep_mas" in row and row["sep_mas"] <= 0:
                bad = "the separation is not above 0"
            elif "index" in row:
                i = row["index"]
                if i != int(i) or (imin is not None and i < imin) or (imax is not None and i > imax):
                    bad = f"index {row['index']:g} is not allowed here" + (
                        f" (only the central body, index 0, for {'Gaia data' if key == 'gaia' else 'absolute velocities'})" if imax == 0 else "")
                else:
                    row["index"] = int(i)
        if bad is None and "index" not in row:
            row["index"] = imin
        if bad is None and 2.3e6 < row["mjd"]:
            bad = "the date looks like a Julian day, give MJD (JD - 2400000.5)"
        if bad is None and 1000 <= row["mjd"] <= 3000:
            bad = "the date looks like a year, give MJD"
        if bad:
            errors.append(f"line {k}: {bad}")
        else:
            rows.append(row)
    if errors:
        more = f" (and {len(errors) - 3} more)" if len(errors) > 3 else ""
        raise DataError(f"{shown}: " + "; ".join(errors[:3]) + more + ".")
    if not rows:
        raise DataError(f"{shown}: no measurement under the header.")
    return rows, set(cols)


def astrometry_format(path):
    """The format of a file of relative astrometry from its columns, "seppa" or "radec", or None if neither."""
    try:
        with open(path, encoding="utf-8-sig") as f:
            head = next((l for l in f if l.strip() and not l.lstrip().startswith("#")), "")
    except OSError:
        return None
    sep = "\t" if "\t" in head else ";" if ";" in head else ","
    cols = {c.lower() for c in _split(head, sep)}
    return "seppa" if "sep_mas" in cols else "radec" if "dec_mas" in cols else None


def seppa_to_radec(row):
    """(Sep, PA) with their errors and correlation to (Dec, RA), to first order, as READ_INPUTLINE of io.f does it
    (with the covariance of M037), for files of both formats in one run."""
    pa, dpa = math.radians(row["pa_deg"]), math.radians(row["dpa_deg"])
    sep, dsep, rho = row["sep_mas"], row["dsep_mas"], row.get("corr", 0.0)
    c, s = math.cos(pa), math.sin(pa)
    vs, vp, cv = dsep * dsep, dpa * dpa, rho * dsep * dpa
    dx = math.sqrt(c * c * vs + sep * sep * s * s * vp - 2.0 * sep * c * s * cv)
    dy = math.sqrt(s * s * vs + sep * sep * c * c * vp + 2.0 * sep * c * s * cv)
    r = (c * s * vs - sep * sep * s * c * vp + (c * c - s * s) * sep * cv) / (dx * dy)
    return {"index": row["index"], "mjd": row["mjd"], "dec_mas": sep * c, "ra_mas": sep * s,
            "ddec_mas": dx, "dra_mas": dy, "corr": r}


def safe_name(name):
    """A run name usable as a folder name."""
    return bool(re.fullmatch(r"[A-Za-z0-9._-]+", name)) and not re.fullmatch(r"\.+", name)
