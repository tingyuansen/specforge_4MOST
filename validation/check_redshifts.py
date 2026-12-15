"""Test the wavelength scale of the LRS arms on galaxies with a public redshift.

Usage::

    python validation/check_redshifts.py targets REDUCED_DIR [REDUCED_DIR ...] --out targets.csv
    python validation/check_redshifts.py catalogs targets.csv CATALOG_DIR [--only 2dfgrs 6dfgs ...]
    python validation/check_redshifts.py match targets.csv CATALOG_DIR --out matches.csv [--radius 1.0]
    python validation/check_redshifts.py measure matches.csv REDUCED_DIR [REDUCED_DIR ...] --out lines.csv
    python validation/check_redshifts.py summarize lines.csv [lines.csv ...] --matches matches.csv --out summary.json

Each ``REDUCED_DIR`` holds the products of one night. ``CATALOG_DIR`` is a
directory outside the repository for the catalog files.

A redshift is not a product of this package. The test uses galaxies as a
reference that does not depend on sky lines, lamps or stars: an emission
line of a galaxy with a public redshift has a known wavelength, in each arm
that it falls in.

``targets`` lists the science targets of the LRS products (name, position,
field). A field is a set of exposures whose centers agree within 0.5
degrees. ``catalogs`` gets, for the area of each field, the public
spectroscopic redshifts of the catalogs of ``CATALOGS``: 2dFGRS, 6dFGS,
GAMA DR4, DESI DR1 and OzDES DR2 from VizieR (CDS; the mirror ``VIZIER``),
and SDSS DR17 from the SkyServer. It needs a network connection and no
account. ``match`` gives each target the nearest catalog object within
``--radius`` arcsec and prints the number of matches for each catalog and
field, also when it is zero.

``measure`` fits the emission lines of ``FEATURES`` (vacuum wavelengths) in
the sky-subtracted spectrum of each matched galaxy with a secure catalog
redshift, in each exposure and arm. The wavelengths get the barycentric
correction of the fiber. A feature is one line or one group of lines with
one velocity and one Gaussian width; the amplitudes and a straight
continuum are linear parameters and the amplitudes are not negative. The
velocity is the offset from the position that the catalog redshift gives:
``c dz / (1 + z)``, positive if the redshift of the spectrum is larger. Its
error comes from the curvature of chi^2 at the minimum. A feature counts
only as a detection (``DETECTION``: the decrease of chi^2 against the
continuum alone) with a width inside the search range. Pixels in the
atmospheric absorption bands are not used.

``summarize`` gives, for each catalog, the number of galaxies with a
detection and the median of "spectrum minus catalog" with its error and
its robust scatter, also for each arm, spectrograph and field. It gives the
redshift differences between two catalogs for the galaxies that they
share: these do not depend on the spectra of this package. And it gives
the differences in which the catalog redshift cancels, with the robust
sigma of the differences divided by their errors: a group of lines against
the other groups of the same spectrum, the same group in two arms (the
overlap of the arms), all groups of two arms, and two exposures of one
galaxy.

Limits. The catalog redshifts have errors of 10 to 90 km/s (0.5 to 5
pixels of an LRS arm), many come from absorption lines, and a catalog can
have an offset of its own: read ``between_catalogs`` before you take an
offset for an error of the spectra. The differences between the arms of
one galaxy do not depend on the catalog, but gas with several velocity
components can give different velocities to different lines. The stellar
absorption lines below and near the emission lines are not in the model:
weak emission lines have offsets of several km/s between the groups. A
galaxy without emission lines gives no value. The error of a velocity is
that of the noise. Two exposures of a galaxy can differ by more: the fiber
does not see the same part of a rotating galaxy in both.
"""

import argparse
import csv
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
from scipy.optimize import minimize, nnls

C_KMS = 299792.458
VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"  # a mirror of VizieR (CDS); cone search, tab-separated
SKYSERVER = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"

FIELD_MERGE_DEG = 0.5  # exposures whose centers agree within this distance are one field
FIELD_MARGIN_DEG = 0.02  # margin of the catalog query around the targets of a field
SEARCH_KMS = 600.0  # largest velocity offset from the catalog redshift in the search
WINDOW_KMS = 1500.0  # half width of the fitted window around a line
WIDTHS_KMS = (30.0, 45.0, 65.0, 95.0, 140.0, 200.0, 280.0)  # Gaussian sigma of a line, with the line spread function
STEP_KMS = 20.0  # step of the velocity grid
DETECTION = 25.0  # smallest decrease of chi^2 against the continuum alone
MIN_PIXELS = 30  # smallest number of valid pixels in the window of a feature
MAX_ERROR_KMS = 30.0  # a feature with a larger velocity error does not enter the summary
BLUNDER_KMS = 300.0  # a larger offset from the catalog is counted, and does not enter the medians
# Vacuum wavelengths (Angstrom) of the lines of a feature, and the fixed amplitude ratios (None: free amplitudes).
FEATURES = {
    "OII": ((3727.092, 3729.875), None),
    "HB": ((4862.683,), None),
    "OIII": ((4960.295, 5008.240), (1.0, 2.98)),
    "HA": ((6564.614,), None),
    "NII": ((6549.86, 6585.27), (1.0, 3.05)),
    "SII": ((6718.29, 6732.67), None),
}
# H-alpha and [N II] are closer than the window: they are one fit with one velocity and one width.
GROUPS = (("OII",), ("HB",), ("OIII",), ("HA", "NII"), ("SII",))
# Observed vacuum ranges without a fit (atmospheric absorption).
TELLURIC = ((6865.0, 6935.0), (7590.0, 7700.0))

# Public redshift catalogs. ``table`` is a VizieR table, or the SkyServer view of SDSS. ``columns`` gives the
# catalog columns of the identifier, the redshift, its error (None: no column), the quality and the class (None:
# all objects are galaxies). ``secure`` is the test of a row for a reliable redshift. ``error_kms`` is the
# redshift error of one object from the catalog paper: the error of a row is not below it (None: the paper gives
# no value for galaxies, and the rows have no error). ``constraints`` are conditions of the query. All redshifts
# are heliocentric or barycentric.
CATALOGS = {
    "2dfgrs": dict(table="VII/250/2dfgrs", columns=("Name", "z", None, "q_z", None), error_kms=85.0,
                   secure=lambda r: _num(r["quality"]) >= 3, note="Colless et al. 2001; quality 3 to 5"),
    "6dfgs": dict(table="VII/259/6dfgs", columns=("6dFGS", "cz", "e_cz", "q_cz", None), cz=True, error_kms=46.0,
                  secure=lambda r: _num(r["quality"]) in (3.0, 4.0), note="Jones et al. 2009; quality 3 and 4"),
    "gama": dict(table="J/MNRAS/513/439/gamadr4", columns=("spectID", "z", None, "q_z", None), error_kms=33.0,
                 constraints=(("IsBest", "1"), ("SCode", "5")), secure=lambda r: _num(r["quality"]) >= 3,
                 note="Driver et al. 2022, best spectrum of an object if GAMA took it (survey code 5); quality 3, 4"),
    "desi": dict(table="V/161/zcatdr1", columns=("TargetID", "z", "e_z", "ZWARN", "OType"), error_kms=10.0,
                 constraints=(("ZCAT_PRIM", "1"),), extra=("delChi2",),
                 secure=lambda r: _num(r["quality"]) == 0 and _num(r["delchi2"]) >= 40,
                 note="DESI Collaboration 2025, primary spectrum; ZWARN 0 and DELTACHI2 of 40 or more"),
    "ozdes": dict(table="J/MNRAS/496/19/ozdesdr2", columns=("ID", "z", None, "q_z", "Type"), error_kms=None,
                  secure=lambda r: _num(r["quality"]) in (3.0, 4.0), note="Lidman et al. 2020; quality 3 and 4"),
    "sdss": dict(table="SpecObj", columns=("specObjID", "z", "zErr", "zWarning", "class"), error_kms=10.0,
                 secure=lambda r: _num(r["quality"]) == 0, note="SDSS DR17, primary spectrum; zWarning 0"),
}
NOT_A_GALAXY = ("STAR", "QSO", "AGN")  # in the class of a catalog row: no narrow-line redshift test


def _num(text):
    """A number from a catalog cell; NaN for an empty or invalid cell."""
    try:
        return float(text)
    except (TypeError, ValueError):
        return float("nan")


def separation(ra1, dec1, ra2, dec2):
    """Angular separation (degrees) of positions in degrees (arrays broadcast)."""
    r1, d1, r2, d2 = (np.radians(np.asarray(x, float)) for x in (ra1, dec1, ra2, dec2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1))))


def center(ra, dec):
    """The mean direction (degrees) of positions in degrees; correct across RA 0."""
    r, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    x, y, z = (np.cos(d) * np.cos(r)).mean(), (np.cos(d) * np.sin(r)).mean(), np.sin(d).mean()
    return float(np.degrees(np.arctan2(y, x)) % 360.0), float(np.degrees(np.arctan2(z, np.hypot(x, y))))


def field_name(ra, dec):
    """The name of a field from its center: ``"011.2-24.7"``."""
    return f"{ra:05.1f}{dec:+05.1f}"


# ------------------------------------------------------------------------------------
# targets
# ------------------------------------------------------------------------------------
def lrs_products(dirs, arms=("BLUE", "GREEN", "RED")):
    """Paths of the LRS products of single exposures in ``dirs``, sorted."""
    out = []
    for d in dirs:
        for p in sorted(Path(d).glob("LR[AB]_*_fibers.fits")):
            if not p.name.endswith("_stack_fibers.fits") and p.name.split("_")[1] in arms:
                out.append(p)
    return out


def assign_fields(centers):
    """Give each exposure center ``(ra, dec)`` the index of its field; returns ``(index, field centers)``.

    A center within ``FIELD_MERGE_DEG`` of the first center of a field
    belongs to that field.
    """
    fields, index = [], []
    for ra, dec in centers:
        for k, (fr, fd) in enumerate(fields):
            if separation(ra, dec, fr, fd) < FIELD_MERGE_DEG:
                index.append(k)
                break
        else:
            fields.append((ra, dec))
            index.append(len(fields) - 1)
    return np.array(index, int), fields


def collect_targets(dirs):
    """Return the unique science targets of the LRS products of ``dirs`` and the fields.

    A target is a fiber of type ``OBJECT`` with a position. The result has
    one dict per target (``name``, ``ra``, ``dec``, ``field``, ``n_exposures``)
    and one dict per field (``field``, ``ra``, ``dec``, ``radius``,
    ``n_exposures``, ``n_targets``). The exposures of the three arms of a
    spectrograph count once.
    """
    from specforge.core.spectrum import EchelleSpectrum

    exposures = {}
    for path in lrs_products(dirs):
        key = (path.name.split("_")[0], path.name.split("_")[2])  # spectrograph, frame
        if key in exposures:
            continue
        t = EchelleSpectrum.read(path).order_table
        kind = np.char.strip(np.asarray(t["type"]).astype(str))
        ok = (kind == "OBJECT") & np.isfinite(t["ra"]) & np.isfinite(t["dec"])
        if ok.sum() == 0:
            continue
        exposures[key] = (np.char.strip(np.asarray(t["name"]).astype(str))[ok], np.asarray(t["ra"], float)[ok],
                          np.asarray(t["dec"], float)[ok])
    keys = sorted(exposures)
    index, _ = assign_fields([center(exposures[k][1], exposures[k][2]) for k in keys])
    targets, fields = {}, []
    for f in range(index.max() + 1 if len(keys) else 0):
        members = [k for k, i in zip(keys, index) if i == f]
        ra = np.concatenate([exposures[k][1] for k in members])
        dec = np.concatenate([exposures[k][2] for k in members])
        cra, cdec = center(ra, dec)
        label = field_name(cra, cdec)
        seen = set()
        for k in members:
            for name, r, d in zip(*exposures[k]):
                tid = (name, round(float(r), 5), round(float(d), 5))
                seen.add(tid)
                row = targets.setdefault(tid, dict(name=name, ra=float(r), dec=float(d), field=label, n_exposures=0))
                row["n_exposures"] += 1
        fields.append(dict(field=label, ra=cra, dec=cdec, radius=float(separation(ra, dec, cra, cdec).max()),
                           n_exposures=len(members), n_targets=len(seen)))
    return list(targets.values()), fields


# ------------------------------------------------------------------------------------
# catalogs
# ------------------------------------------------------------------------------------
def http_get(url, timeout=300, tries=3):
    """Return the text of ``url``; raises RuntimeError after ``tries`` failed attempts."""
    for attempt in range(tries):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "catalog-client"})
            with urllib.request.urlopen(request, timeout=timeout) as answer:
                return answer.read().decode("utf-8", "replace")
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            if attempt == tries - 1:
                raise RuntimeError(f"{url.split('?')[0]}: {e}") from e
            time.sleep(10 * (attempt + 1))


def parse_table(text, separator):
    """Rows (dicts) of a text table with comment lines (``#``), a header line and, for VizieR, two more lines."""
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if not lines:
        return []
    names = [n.strip() for n in lines[0].split(separator)]
    body = lines[1:]
    if len(body) >= 2 and set(body[1].replace(separator, "").strip()) <= {"-"}:
        body = body[2:]  # the lines of the units and of the dashes
    return [dict(zip(names, (c.strip() for c in ln.split(separator)))) for ln in body]


def boxes(ra, dec, radius):
    """RA and Dec ranges that cover a circle; two RA ranges if the circle crosses RA 0."""
    half = min(radius / max(np.cos(np.radians(abs(dec) + radius)), 1e-3), 180.0)
    lo, hi = ra - half, ra + half
    d = (max(dec - radius, -90.0), min(dec + radius, 90.0))
    if half >= 180.0:
        return [((0.0, 360.0), d)]
    if lo < 0:
        return [((0.0, hi), d), ((lo + 360.0, 360.0), d)]
    if hi > 360:
        return [((lo, 360.0), d), ((0.0, hi - 360.0), d)]
    return [((lo, hi), d)]


def catalog_urls(name, ra, dec, radius):
    """The query URLs of catalog ``name`` for the circle of ``radius`` degrees around (``ra``, ``dec``)."""
    c = CATALOGS[name]
    columns = [x for x in c["columns"] if x] + list(c.get("extra", ()))
    if name == "sdss":
        return [SKYSERVER + "?" + urllib.parse.urlencode(dict(
            cmd=f"SELECT {', '.join(columns)}, ra, dec FROM {c['table']} WHERE ra BETWEEN {r[0]:.5f} AND {r[1]:.5f} "
                f"AND dec BETWEEN {d[0]:.5f} AND {d[1]:.5f}", format="csv")) for r, d in boxes(ra, dec, radius)]
    query = [("-source", c["table"]), ("-c", f"{ra:.5f} {dec:+.5f}"), ("-c.rd", f"{radius:.4f}"), ("-c.eq", "J2000"),
             ("-out.max", "unlimited"), ("-out.add", "_RAJ,_DEJ"), ("-oc.form", "dec")]
    return [VIZIER + "?" + urllib.parse.urlencode(query + [("-out", x) for x in columns]
                                                  + list(c.get("constraints", ())))]


def normalize(name, rows):
    """Catalog rows as dicts with ``catalog, id, ra, dec, z, z_err_kms, quality, kind, secure``.

    ``z_err_kms`` is ``c dz / (1 + z)``, not below the error of the catalog
    paper (NaN: not known). A row without a redshift or a position is left
    out.
    """
    c = CATALOGS[name]
    key_id, key_z, key_err, key_quality, key_kind = (x.lower() if x else None for x in c["columns"])
    out = []
    for r in ({k.lower(): v for k, v in row.items()} for row in rows):
        z = _num(r.get(key_z))
        if c.get("cz"):
            z = z / C_KMS
        ra, dec = _num(r.get("_raj2000", r.get("ra"))), _num(r.get("_dej2000", r.get("dec")))
        if not (np.isfinite(z) and np.isfinite(ra) and np.isfinite(dec)):
            continue
        err = _num(r.get(key_err)) if key_err else float("nan")
        err = err if c.get("cz") else err * C_KMS / (1 + z)
        floor = c["error_kms"] or float("nan")
        err = np.nanmax([err, floor]) if np.isfinite(err) and err > 0 else floor
        row = dict(r, catalog=name, id=r.get(key_id, ""), ra=ra, dec=dec, z=z, z_err_kms=round(err, 2),
                   quality=r.get(key_quality, ""), kind=(r.get(key_kind, "") if key_kind else "").upper())
        row["secure"] = int(bool(c["secure"](row)))
        out.append(row)
    return out


def write_csv(path, rows, columns):
    """Write the dicts ``rows`` as a CSV file with the given columns."""
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def read_csv(path):
    """Read a CSV file as a list of dicts."""
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


CATALOG_COLUMNS = ("catalog", "id", "ra", "dec", "z", "z_err_kms", "quality", "kind", "secure", "field")


def get_catalogs(fields, out_dir, names):
    """Write ``catalog_<name>.csv`` in ``out_dir`` with the rows of each catalog in the area of the fields.

    ``catalog_<name>.json`` records the table, the date and the fields
    without an answer of the service.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for name in names:
        rows, failed = [], []
        for f in fields:
            ra, dec, radius = float(f["ra"]), float(f["dec"]), float(f["radius"]) + FIELD_MARGIN_DEG
            try:
                found = [r for url in catalog_urls(name, ra, dec, radius)
                         for r in normalize(name, parse_table(http_get(url), "," if name == "sdss" else "\t"))]
            except RuntimeError as e:
                failed.append(f["field"])
                print(f"{name} {f['field']}: no answer ({str(e)[:150]})", flush=True)
                continue
            found = [dict(r, field=f["field"]) for r in found if separation(r["ra"], r["dec"], ra, dec) <= radius]
            print(f"{name} {f['field']}: {len(found)} objects with a redshift", flush=True)
            rows += found
        write_csv(out_dir / f"catalog_{name}.csv", rows, CATALOG_COLUMNS)
        (out_dir / f"catalog_{name}.json").write_text(json.dumps(dict(
            catalog=name, table=CATALOGS[name]["table"], service=SKYSERVER if name == "sdss" else VIZIER,
            note=CATALOGS[name]["note"], fields=[f["field"] for f in fields], failed=failed, rows=len(rows),
            date=time.strftime("%Y-%m-%d", time.gmtime())), indent=1))


# ------------------------------------------------------------------------------------
# match
# ------------------------------------------------------------------------------------
def match_positions(ra, dec, cat_ra, cat_dec, radius_arcsec):
    """For each position, the index of the nearest catalog position within ``radius_arcsec``, or -1."""
    ra, dec, cat_ra, cat_dec = (np.asarray(x, float) for x in (ra, dec, cat_ra, cat_dec))
    out = np.full(len(ra), -1)
    if len(cat_ra) == 0:
        return out
    order = np.argsort(cat_dec)
    sorted_dec = cat_dec[order]
    r = radius_arcsec / 3600.0
    lo, hi = np.searchsorted(sorted_dec, dec - r), np.searchsorted(sorted_dec, dec + r)
    for i in range(len(ra)):
        cand = order[lo[i]:hi[i]]
        if len(cand) == 0:
            continue
        s = separation(ra[i], dec[i], cat_ra[cand], cat_dec[cand])
        j = int(np.argmin(s))
        if s[j] <= r:
            out[i] = cand[j]
    return out


def match_catalogs(targets, catalog_dir, radius):
    """Match the targets to each catalog of ``catalog_dir``; returns ``(matches, counts)``.

    ``counts[(catalog, field)]`` is ``dict(catalog_objects, matched, secure,
    galaxies)``: the catalog objects in the field, the targets with a catalog
    object within ``radius`` arcsec, of these the secure redshifts, and of
    these the galaxies (the catalog class has none of ``NOT_A_GALAXY``, and
    the redshift is above 0.003).
    """
    fields = sorted({t["field"] for t in targets})
    matches, counts = [], {}
    for path in sorted(Path(catalog_dir).glob("catalog_*.csv")):
        name = path.stem[len("catalog_"):]
        rows = read_csv(path)
        failed = set(json.loads(path.with_suffix(".json").read_text()).get("failed", ())) \
            if path.with_suffix(".json").exists() else set()
        for field in fields:
            cat = [r for r in rows if r["field"] == field]
            tg = [t for t in targets if t["field"] == field]
            idx = match_positions([float(t["ra"]) for t in tg], [float(t["dec"]) for t in tg],
                                  [float(r["ra"]) for r in cat], [float(r["dec"]) for r in cat], radius)
            n = dict(catalog_objects=len(cat), matched=0, secure=0, galaxies=0, no_answer=int(field in failed))
            for t, j in zip(tg, idx):
                if j < 0:
                    continue
                r = cat[j]
                galaxy = (int(r["secure"]) and float(r["z"]) > 0.003
                          and not any(k in r["kind"] for k in NOT_A_GALAXY))
                n["matched"] += 1
                n["secure"] += int(r["secure"])
                n["galaxies"] += int(galaxy)
                matches.append(dict(name=t["name"], ra=t["ra"], dec=t["dec"], field=field, catalog=name, id=r["id"],
                                    z=r["z"], z_err_kms=r["z_err_kms"], quality=r["quality"], kind=r["kind"],
                                    secure=r["secure"], galaxy=int(galaxy),
                                    sep_arcsec=round(3600 * float(separation(float(t["ra"]), float(t["dec"]),
                                                                             float(r["ra"]), float(r["dec"]))), 3)))
            counts[(name, field)] = n
    return matches, counts


def count_table(counts):
    """The matches as a Markdown table: one row per field, one column per catalog, and the totals.

    A cell has the matched galaxies with a secure redshift and, in
    brackets, the matched targets and the catalog objects in the field. "-"
    is a field without an object of the catalog.
    """
    catalogs = sorted({c for c, _ in counts})
    fields = sorted({f for _, f in counts})
    lines = ["| Field | " + " | ".join(catalogs) + " |", "|---" * (len(catalogs) + 1) + "|"]
    total = {c: np.zeros(3, int) for c in catalogs}
    for f in fields:
        cells = []
        for c in catalogs:
            n = counts[(c, f)]
            total[c] += (n["galaxies"], n["matched"], n["catalog_objects"])
            cells.append("no answer" if n["no_answer"] else "-" if n["catalog_objects"] == 0 else
                         f"{n['galaxies']} ({n['matched']}, {n['catalog_objects']})")
        lines.append(f"| {f} | " + " | ".join(cells) + " |")
    lines.append("| all | " + " | ".join(f"{t[0]} ({t[1]}, {t[2]})" for t in total.values()) + " |")
    return "\n".join(lines)


MATCH_COLUMNS = ("name", "ra", "dec", "field", "catalog", "id", "z", "z_err_kms", "quality", "kind", "secure",
                 "galaxy", "sep_arcsec")


# ------------------------------------------------------------------------------------
# line fit
# ------------------------------------------------------------------------------------
def group_lines(group):
    """Rest wavelengths of the lines of a group, and the column of each line in the amplitude matrix."""
    rest, column, n = [], [], 0
    for key in group:
        waves, ratios = FEATURES[key]
        for k, w in enumerate(waves):
            rest.append((w, 1.0 if ratios is None else ratios[k] / max(ratios)))
            column.append(n + (k if ratios is None else 0))
        n += len(waves) if ratios is None else 1
    return rest, column, n


def fit_group(wave, flux, err, z, group, search=SEARCH_KMS):
    """Fit the lines of ``group`` in a spectrum at the catalog redshift ``z``; returns a dict or None.

    ``wave`` is the barycentric vacuum wavelength, ``flux`` and ``err`` the
    counts and their errors. The model is a straight continuum and a
    Gaussian for each line, with one velocity offset and one width for the
    group. Tied lines share an amplitude with a fixed ratio; amplitudes are
    not negative. The result has ``v`` (km/s, the offset from ``z``),
    ``v_err``, ``sigma`` (km/s), ``detection`` (the decrease of chi^2 against
    the continuum alone), ``chi2`` (reduced), ``snr`` (the amplitude of the
    strongest line over its error) and ``edge`` (True if the velocity or the
    width is at the limit of the search). None: the lines are outside the
    spectrum or the window has fewer than ``MIN_PIXELS`` valid pixels.
    """
    rest, column, n_amp = group_lines(group)
    centers = np.array([w * (1 + z) for w, _ in rest])
    ok = np.isfinite(wave) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
    for lo, hi in TELLURIC:
        ok &= ~((wave > lo) & (wave < hi))
    if ok.sum() < MIN_PIXELS:
        return None
    reach = (WINDOW_KMS + search) / C_KMS
    if centers.min() * (1 - reach) < np.nanmin(wave[ok]) or centers.max() * (1 + reach) > np.nanmax(wave[ok]):
        return None
    window = np.zeros(len(wave), bool)
    for c in centers:
        window |= np.abs(wave / c - 1) < WINDOW_KMS / C_KMS
    use = ok & window
    core = use & (np.abs(wave[:, None] / centers[None, :] - 1) < search / C_KMS).any(axis=1)
    if use.sum() < MIN_PIXELS or core.sum() < 5:
        return None
    w, f, e = wave[use], flux[use], err[use]
    x = (w - w.mean()) / (np.ptp(w) or 1.0)
    cont = np.stack([np.ones(len(w)), x], axis=1) / e[:, None]
    y = f / e
    coef, *_ = np.linalg.lstsq(cont, y, rcond=None)
    chi2_cont = float(np.sum((y - cont @ coef) ** 2))
    # Non-negative least squares for the amplitudes; the continuum has both signs through two columns each.
    design = np.zeros((len(w), n_amp + 4))
    design[:, n_amp:n_amp + 2], design[:, n_amp + 2:] = cont, -cont

    def chi2(v, sigma, full=False):
        design[:, :n_amp] = 0.0
        for (rw, ratio), col in zip(rest, column):
            c = rw * (1 + z) * (1 + v / C_KMS)
            design[:, col] += ratio * np.exp(-0.5 * ((w / c - 1) * C_KMS / sigma) ** 2) / e
        amp, resid = nnls(design, y)
        return (resid**2, amp) if full else resid**2

    vs = np.arange(-search, search + 0.5 * STEP_KMS, STEP_KMS)
    grid = np.array([[chi2(v, s) for v in vs] for s in WIDTHS_KMS])
    i, j = np.unravel_index(np.argmin(grid), grid.shape)
    best = minimize(lambda p: chi2(p[0], abs(p[1])), [vs[j], WIDTHS_KMS[i]], method="Nelder-Mead",
                    options=dict(xatol=0.05, fatol=1e-4, initial_simplex=[[vs[j], WIDTHS_KMS[i]],
                                                                         [vs[j] + 0.5 * STEP_KMS, WIDTHS_KMS[i]],
                                                                         [vs[j], WIDTHS_KMS[i] * 1.15]]))
    v, sigma = float(best.x[0]), float(abs(best.x[1]))
    c2, amp = chi2(v, sigma, full=True)
    # Error of the velocity: the curvature of chi^2 along the velocity, with the width at its best value.
    h = max(0.2 * sigma, 2.0)
    curve = (chi2(v + h, sigma) + chi2(v - h, sigma) - 2 * c2) / h**2
    v_err = float(np.sqrt(2.0 / curve)) if curve > 0 else float("nan")
    # Amplitude error of the strongest line from the linear fit at the best velocity and width.
    lines = design[:, :n_amp]
    strongest = int(np.argmax(amp[:n_amp]))
    a = np.column_stack([lines, cont])
    try:
        variance = np.linalg.inv(a.T @ a)[strongest, strongest]
    except np.linalg.LinAlgError:
        variance = 0.0
    snr = float(amp[strongest] / np.sqrt(variance)) if variance > 0 else float("nan")
    edge = abs(v) > search - STEP_KMS or sigma <= WIDTHS_KMS[0] * 0.7 or sigma >= WIDTHS_KMS[-1] * 1.2
    dof = max(len(w) - n_amp - 4, 1)
    return dict(v=v, v_err=v_err, sigma=sigma, detection=float(chi2_cont - c2), chi2=float(c2 / dof), snr=snr,
                edge=bool(edge), n_pix=int(use.sum()))


LINE_COLUMNS = ("name", "field", "catalog", "id", "z", "z_err_kms", "spectrograph", "arm", "frame", "group", "v",
                "v_err", "sigma", "detection", "chi2", "snr", "edge", "n_pix", "median_snr")


def measure(matches, dirs, catalogs=None, verbose=True):
    """Fit the emission lines of the matched galaxies in the LRS products of ``dirs``; returns the fit rows.

    Only matches with a secure redshift of a galaxy enter (``galaxy`` 1). A
    target with matches in several catalogs is fitted once for each catalog
    redshift.
    """
    from specforge.core.spectrum import EchelleSpectrum

    wanted = {}
    for m in matches:
        if int(m["galaxy"]) and (catalogs is None or m["catalog"] in catalogs):
            wanted.setdefault(m["name"], []).append(m)
    rows = []
    for path in lrs_products(dirs):
        sp = EchelleSpectrum.read(path)
        t = sp.order_table
        names = np.char.strip(np.asarray(t["name"]).astype(str))
        spectrograph, arm, frame = path.name.split("_")[:3]
        n0 = len(rows)
        for i in np.nonzero(np.isin(names, list(wanted)))[0]:
            if not np.isfinite(t["ra"][i]):
                continue
            bary = float(t["barycorr"][i]) if "barycorr" in t and np.isfinite(t["barycorr"][i]) else 0.0
            wave = sp.wave[i] * (1 + bary / C_KMS)
            flux, err = sp.flux[i], sp.err[i]
            with np.errstate(invalid="ignore", divide="ignore"):
                median_snr = float(np.nanmedian(flux / err))
            for m in wanted[names[i]]:
                if separation(float(m["ra"]), float(m["dec"]), t["ra"][i], t["dec"][i]) * 3600 > 1.0:
                    continue
                for group in GROUPS:
                    r = fit_group(wave, flux, err, float(m["z"]), group)
                    if r is None:
                        continue
                    rows.append(dict(name=m["name"], field=m["field"], catalog=m["catalog"], id=m["id"], z=m["z"],
                                     z_err_kms=m["z_err_kms"], spectrograph=spectrograph, arm=arm, frame=frame,
                                     group="+".join(group), median_snr=round(median_snr, 2),
                                     **{k: (round(v, 3) if isinstance(v, float) else int(v)) for k, v in r.items()}))
        if verbose:
            print(f"{path.name}: {len(rows) - n0} fits", flush=True)
    return rows


# ------------------------------------------------------------------------------------
# summary
# ------------------------------------------------------------------------------------
def robust(values):
    """``dict(n, median, error, scatter)``: the median, its error and 1.4826 times the median absolute deviation."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return dict(n=0)
    med = float(np.median(v))
    scatter = float(1.4826 * np.median(np.abs(v - med)))
    return dict(n=int(len(v)), median=round(med, 2), error=round(1.2533 * scatter / np.sqrt(len(v)), 2),
                scatter=round(scatter, 2))


def weighted(v, e):
    """Inverse-variance mean and its error."""
    v, e = np.asarray(v, float), np.asarray(e, float)
    w = 1.0 / e**2
    return float(np.sum(w * v) / w.sum()), float(1.0 / np.sqrt(w.sum()))


def normalized(diff, err):
    """Statistics of differences with errors.

    ``dict(n, median, error, scatter)`` as :func:`robust`, and for 5 or more
    values ``normalized_sigma`` (the robust sigma of ``diff / err``) with its
    error and ``excess`` (the scatter that the errors do not give, in
    quadrature).
    """
    diff, err = np.asarray(diff, float), np.asarray(err, float)
    out = robust(diff)
    if out["n"] >= 5:
        z = diff / err
        s = float(1.4826 * np.median(np.abs(z - np.median(z))))
        out.update(normalized_sigma=round(s, 2), normalized_sigma_err=round(1.16 * s / np.sqrt(out["n"]), 2),
                   excess=round(float(np.sqrt(max(out["scatter"] ** 2 - np.median(err**2), 0.0))), 2))
    return out


def good(row):
    """True if a fit is a detection of an emission line with a usable velocity."""
    return (float(row["detection"]) >= DETECTION and not int(row["edge"]) and np.isfinite(float(row["v_err"]))
            and 0 < float(row["v_err"]) <= MAX_ERROR_KMS and float(row["snr"]) >= 5.0)


def between_catalogs(matches):
    """Redshift differences ``c (z_a - z_b) / (1 + z_b)`` of the galaxies that two catalogs share.

    These values do not depend on the spectra of this package: an offset
    here belongs to the catalogs.
    """
    z = {}
    for m in matches:
        if int(m["galaxy"]):
            z.setdefault(m["name"], {})[m["catalog"]] = float(m["z"])
    names = sorted({c for v in z.values() for c in v})
    out = {}
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            d = np.array([C_KMS * (v[a] - v[b]) / (1 + v[b]) for v in z.values() if a in v and b in v])
            if len(d) >= 5:
                out[f"{a}-{b}"] = dict(blunders=int((np.abs(d) > BLUNDER_KMS).sum()),
                                       **robust(d[np.abs(d) <= BLUNDER_KMS]))
    return out


def summarize(lines, matches=None):
    """Return the summary of the fits of ``lines`` (rows of ``lines.csv``); see the module docstring.

    A spectrum is one target in one exposure and arm. Its velocity is the
    weighted mean of its detected groups, and the velocity of a galaxy is
    the weighted mean of its spectra. In the differences between groups,
    arms and exposures the catalog redshift cancels: a spectrum with
    several catalog redshifts counts once.
    """
    rows = [r for r in lines if good(r)]
    out = dict(fits=len(lines), detections=len(rows), catalogs={}, between_catalogs={}, groups={}, overlap={},
               arms={}, repeats={})
    if matches is not None:
        for name in sorted({m["catalog"] for m in matches}):
            ms = [m for m in matches if m["catalog"] == name]
            out["catalogs"][name] = dict(matched=len(ms), secure=sum(int(m["secure"]) for m in ms),
                                         galaxies=sum(int(m["galaxy"]) for m in ms))
        out["between_catalogs"] = between_catalogs(matches)
    spectra, catalog_error, field = {}, {}, {}
    for r in rows:
        spectra.setdefault((r["catalog"], r["name"], r["spectrograph"], r["arm"], r["frame"]), []).append(r)
        catalog_error[(r["catalog"], r["name"])] = float(r["z_err_kms"])
        field[r["name"]] = r["field"]
    spec_v = {k: weighted([float(r["v"]) for r in rs], [float(r["v_err"]) for r in rs]) for k, rs in spectra.items()}

    def galaxies(name, select):
        """Velocity and error of each galaxy of a catalog from its spectra that ``select`` accepts."""
        per = {}
        for k, ve in spec_v.items():
            if k[0] == name and select(k):
                per.setdefault(k[1], []).append(ve)
        return {g: weighted(*zip(*ve)) for g, ve in per.items()}

    def offset(per):
        v = np.array([x[0] for x in per.values()])
        return robust(v[np.abs(v) <= BLUNDER_KMS])

    for name in sorted({k[0] for k in spec_v}):
        per = galaxies(name, lambda k: True)
        v = np.array([x[0] for x in per.values()])
        entry = out["catalogs"].setdefault(name, {})
        cat_err = float(np.median([catalog_error[(name, g)] for g in per]))
        entry.update(with_lines=len(per), blunders=int((np.abs(v) > BLUNDER_KMS).sum()), offset=offset(per),
                     catalog_error_median=round(cat_err, 1) if np.isfinite(cat_err) else None,
                     our_error_median=round(float(np.median([x[1] for x in per.values()])), 2))
        for arm in ("BLUE", "GREEN", "RED"):
            entry[f"offset_{arm.lower()}"] = offset(galaxies(name, lambda k, arm=arm: k[3] == arm))
        for spectrograph in ("LRA", "LRB"):
            entry[f"offset_{spectrograph.lower()}"] = offset(galaxies(name, lambda k, s=spectrograph: k[2] == s))
        entry["fields"] = {f: offset(galaxies(name, lambda k, f=f: field[k[1]] == f))
                           for f in sorted({field[g] for g in per})}
    first = {}
    for k in sorted(spec_v):
        first.setdefault(k[1:], k)
    keep = sorted(first.values())
    # A group against the other groups of the same spectrum.
    for group in ("+".join(g) for g in GROUPS):
        d, e, n = [], [], 0
        for k in keep:
            mine = [r for r in spectra[k] if r["group"] == group]
            others = [r for r in spectra[k] if r["group"] != group]
            n += len(mine)
            if mine and others:
                v0, e0 = weighted([float(r["v"]) for r in others], [float(r["v_err"]) for r in others])
                d.append(float(mine[0]["v"]) - v0)
                e.append(np.hypot(float(mine[0]["v_err"]), e0))
        out["groups"][group] = dict(detections=n, minus_others=normalized(d, e))
    # The same group of the same exposure in two arms (the overlap of the arms); all groups of two arms.
    by_exposure = {}
    for k in keep:
        by_exposure.setdefault((k[1], k[2], k[4]), {})[k[3]] = k
    for a, b in (("BLUE", "GREEN"), ("RED", "GREEN"), ("RED", "BLUE")):
        same, all_groups = ([], []), ([], [])
        for arms in by_exposure.values():
            if a not in arms or b not in arms:
                continue
            all_groups[0].append(spec_v[arms[a]][0] - spec_v[arms[b]][0])
            all_groups[1].append(np.hypot(spec_v[arms[a]][1], spec_v[arms[b]][1]))
            in_b = {r["group"]: r for r in spectra[arms[b]]}
            for r in spectra[arms[a]]:
                if r["group"] in in_b:
                    same[0].append(float(r["v"]) - float(in_b[r["group"]]["v"]))
                    same[1].append(np.hypot(float(r["v_err"]), float(in_b[r["group"]]["v_err"])))
        out["arms"][f"{a.lower()}-{b.lower()}"] = normalized(*all_groups)
        if a != "RED" or b != "BLUE":
            out["overlap"][f"{a.lower()}-{b.lower()}"] = normalized(*same)
    # Two exposures of one galaxy in the same arm.
    by_arm = {}
    for k in keep:
        by_arm.setdefault(k[1:4], []).append(k)
    for arm in ("BLUE", "GREEN", "RED"):
        pairs = [ks for k, ks in by_arm.items() if k[2] == arm and len(ks) >= 2]
        out["repeats"][arm.lower()] = normalized([spec_v[ks[1]][0] - spec_v[ks[0]][0] for ks in pairs],
                                                 [np.hypot(spec_v[ks[1]][1], spec_v[ks[0]][1]) for ks in pairs])
    return out


# ------------------------------------------------------------------------------------
# command line
# ------------------------------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("targets")
    s.add_argument("dirs", nargs="+")
    s.add_argument("--out", required=True)
    s = sub.add_parser("catalogs")
    s.add_argument("targets")
    s.add_argument("catalog_dir")
    s.add_argument("--only", nargs="*", default=sorted(CATALOGS), choices=sorted(CATALOGS))
    s = sub.add_parser("match")
    s.add_argument("targets")
    s.add_argument("catalog_dir")
    s.add_argument("--out", required=True)
    s.add_argument("--radius", type=float, default=1.0, help="arcsec")
    s = sub.add_parser("measure")
    s.add_argument("matches")
    s.add_argument("dirs", nargs="+")
    s.add_argument("--out", required=True)
    s.add_argument("--catalogs", nargs="*", default=None)
    s = sub.add_parser("summarize")
    s.add_argument("lines", nargs="+")
    s.add_argument("--matches", default=None)
    s.add_argument("--out", required=True)
    args = p.parse_args(argv)

    if args.cmd == "targets":
        targets, fields = collect_targets(args.dirs)
        write_csv(args.out, targets, ("name", "ra", "dec", "field", "n_exposures"))
        write_csv(Path(args.out).with_suffix(".fields.csv"), fields,
                  ("field", "ra", "dec", "radius", "n_exposures", "n_targets"))
        print(f"{len(targets)} targets in {len(fields)} fields")
    elif args.cmd == "catalogs":
        get_catalogs(read_csv(Path(args.targets).with_suffix(".fields.csv")), args.catalog_dir, args.only)
    elif args.cmd == "match":
        matches, counts = match_catalogs(read_csv(args.targets), args.catalog_dir, args.radius)
        write_csv(args.out, matches, MATCH_COLUMNS)
        Path(args.out).with_suffix(".counts.json").write_text(json.dumps(
            [dict(catalog=c, field=f, **n) for (c, f), n in sorted(counts.items())], indent=1))
        print(count_table(counts))
    elif args.cmd == "measure":
        rows = measure(read_csv(args.matches), args.dirs, args.catalogs)
        write_csv(args.out, rows, LINE_COLUMNS)
        print(f"{len(rows)} fits, {sum(good(r) for r in rows)} detections")
    else:
        lines = [r for path in args.lines for r in read_csv(path)]
        summary = summarize(lines, read_csv(args.matches) if args.matches else None)
        Path(args.out).write_text(json.dumps(summary, indent=1))
        print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    sys.exit(main())
