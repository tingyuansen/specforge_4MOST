"""Match the targets of reduced 4MOST products with Gaia DR3 or DR4 (positions, magnitudes, XP spectra, velocities).

Usage::

    specforge gaia-reference REDUCED_DIR [REDUCED_DIR ...] --out GAIA_DIR [--release dr3|dr4] [--xp]

:func:`build` reads the fiber table of every single-exposure product of the
green arms (the three arms of a spectrograph have the same targets). It
writes three files into ``GAIA_DIR``:

* ``targets.csv``: one row per target fiber and exposure (night, frame,
  spectrograph, slit position, name, RA, Dec).
* ``gaia_sources.csv``: the Gaia sources brighter than G = 19 in a cone of
  1.35 degrees around each field center (public TAP service). An existing
  file is not downloaded again.
* ``targets_gaia.csv``: one row per target name with its Gaia source. The
  Gaia position moves to the epoch of the observation with the Gaia proper
  motion; the match radius is 1 arcsec. A target with a second Gaia source
  within 3 arcsec has ``neighbor`` 1.

With ``--xp`` it also downloads the continuous XP spectra (BP and RP
coefficients): for DR3, from ``gaiadr3.xp_continuous_mean_spectrum`` into
``xp_continuous_<n>.ecsv``; for DR4, from the ESA Gaia DR4 bulk VOParquet
repository into ``xp_continuous_dr4.parquet`` via HEALPix-indexed HTTP Range
requests. They are the references of the flux calibration
(:mod:`specforge.ops.fluxcal`).
"""

import csv
import io
import re
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from astropy.io import fits

from .archive import night_of_mjd

PRODUCT = re.compile(r"^(?P<spec>[A-Z]+)_GREEN_(?P<frame>\w+)_fibers\.fits$")
TAP = "https://gaia.ari.uni-heidelberg.de/tap/sync"
DR4_XP_CDN = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/XpContinuousMeanSpectrum/"
XP_COLUMNS = ", ".join(
    ["source_id"]
    + [
        f"{band}_{key}"
        for band in ("bp", "rp")
        for key in (
            "basis_function_id",
            "n_parameters",
            "standard_deviation",
            "coefficients",
            "coefficient_errors",
            "coefficient_correlations",
        )
    ]
)
DR4_XP_PARQUET_COLS = ["source_id", "solution_id"] + [
    f"{band}_{key}"
    for band in ("bp", "rp")
    for key in (
        "basis_function_id",
        "n_parameters",
        "standard_deviation",
        "coefficients",
        "coefficient_errors",
        "coefficient_correlations",
    )
]
COLUMNS = (
    "source_id, ra, dec, pmra, pmdec, parallax, ref_epoch, phot_g_mean_mag, phot_bp_mean_mag, "
    "phot_rp_mean_mag, phot_g_mean_flux_over_error, phot_bp_mean_flux_over_error, "
    "phot_rp_mean_flux_over_error, phot_bp_rp_excess_factor, ruwe, phot_variable_flag, non_single_star, "
    "has_xp_continuous, has_xp_sampled, radial_velocity, radial_velocity_error, grvs_mag, rv_template_teff"
)
DR4_COLUMNS = (
    "source_id, ra, dec, pmra, pmdec, parallax, ref_epoch, phot_g_mean_mag, phot_bp_mean_mag, "
    "phot_rp_mean_mag, phot_g_mean_flux_over_error, phot_bp_mean_flux_over_error, "
    "phot_rp_mean_flux_over_error, ruwe, phot_variable_flag, radial_velocity, radial_velocity_error, "
    "grvs_mag, rv_assumed_sb2, rv_renormalised_gof, rv_nb_transits"
)
RADIUS_DEG = 1.35


class _HttpRangeFile(io.RawIOBase):
    """Minimal seekable HTTP Range reader for Parquet footer and row-group reads."""

    def __init__(self, url, size):
        self.url = url
        self.size = int(size)
        self.pos = 0

    def seek(self, offset, whence=0):
        self.pos = offset if whence == 0 else (self.pos + offset if whence == 1 else self.size + offset)
        return self.pos

    def tell(self):
        return self.pos

    def read(self, n=-1):
        if n == 0:
            return b""
        end = self.size - 1 if n < 0 else min(self.pos + n - 1, self.size - 1)
        if self.pos > end:
            return b""
        req = urllib.request.Request(self.url, headers={"Range": f"bytes={self.pos}-{end}"})
        for attempt in range(5):
            try:
                with urllib.request.urlopen(req, timeout=90) as r:
                    data = r.read()
                self.pos += len(data)
                return data
            except OSError:
                if attempt == 4:
                    raise
                time.sleep(2 * (attempt + 1))
        return b""

    def seekable(self):
        return True

    def readable(self):
        return True


def collect_targets(directories):
    """Return the rows of ``targets.csv`` and the field centers ``{(ra, dec) rounded to 0.01 degree: epoch}``."""
    rows, fields = [], {}
    for d in directories:
        for path in sorted(Path(d).glob("*_GREEN_*_fibers.fits")):
            m = PRODUCT.match(path.name)
            if not m or "_stack_" in path.name:
                continue
            with fits.open(path) as h:
                hd, t = h[0].header, h["ORDERS"].data
                kind = np.char.strip(np.asarray(t["TYPE"]).astype(str))
                epoch = 2000.0 + (float(hd["MJD-MID"]) - 51544.5) / 365.25
                fields[(round(float(hd["RA"]), 2), round(float(hd["DEC"]), 2))] = epoch
                for k in np.nonzero(kind == "OBJECT")[0]:
                    if np.isfinite(t["RA"][k]) and np.isfinite(t["DEC"][k]):
                        rows.append(
                            dict(
                                night=night_of_mjd(hd["MJD-MID"]),
                                frame=m["frame"],
                                spectrograph=m["spec"],
                                slit=int(t["ORDER"][k]),
                                name=str(t["NAME"][k]).strip(),
                                ra=float(t["RA"][k]),
                                dec=float(t["DEC"][k]),
                                epoch=round(epoch, 4),
                                quality=int(t["QUALITY"][k]) if "QUALITY" in t.names else 0,
                            )
                        )
    return rows, fields


def tap_sync(query, tap=TAP, fmt="csv", tries=4):
    """Run one ADQL query on a TAP service and return the response (bytes)."""
    data = urllib.parse.urlencode(
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT=fmt, MAXREC=3000000, QUERY=query)
    ).encode()
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(tap, data=data), timeout=1200) as r:
                blob = r.read()
            if b'name="QUERY_STATUS" value="ERROR"' in blob[:3000] or blob[:15].lower().startswith(b"<!doctype html"):
                raise RuntimeError("the TAP service refused the query: " + blob[:600].decode(errors="replace"))
            return blob
        except OSError as e:
            if attempt == tries - 1:
                raise
            print(f"  query failed ({e}); new attempt", flush=True)
            time.sleep(20)


def gaia_sources(fields, path, tap=TAP, release="dr3"):
    """Download the Gaia sources of all fields into ``path`` (CSV) if it does not exist; return the rows."""
    if release not in ("dr3", "dr4"):
        raise ValueError(f"Unsupported Gaia release: {release}")
    path = Path(path)
    if not path.exists():
        cols = COLUMNS if release == "dr3" else DR4_COLUMNS
        table = f"gaia{release}.gaia_source"
        seen, header, lines = set(), None, []
        for i, (ra, dec) in enumerate(sorted(fields)):
            text = tap_sync(
                f"SELECT {cols} FROM {table} WHERE phot_g_mean_mag < 19 AND "
                f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.4f}, {dec:.4f}, {RADIUS_DEG}))",
                tap,
            ).decode()
            rows = text.splitlines()
            header = rows[0]
            new = [r for r in rows[1:] if r.split(",", 1)[0] not in seen]
            seen.update(r.split(",", 1)[0] for r in new)
            lines += new
            print(f"field {i + 1}/{len(fields)} at {ra:.2f} {dec:.2f}: {len(rows) - 1} sources, {len(new)} new",
                  flush=True)
        path.write_text("\n".join([header] + lines) + "\n")
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def fetch_dr4_flags(source_ids, tap=TAP, chunk=2000):
    """Fetch ``has_xp`` and ``non_single_star`` from ``gaiadr4.all_source_flags`` for matched DR4 sources."""
    flags = {}
    ids = sorted({int(s) for s in source_ids})
    for start in range(0, len(ids), chunk):
        part = ", ".join(str(i) for i in ids[start : start + chunk])
        text = tap_sync(
            f"SELECT source_id, has_xp, non_single_star FROM gaiadr4.all_source_flags WHERE source_id IN ({part})",
            tap,
        ).decode()
        for row in csv.DictReader(text.splitlines()):
            flags[int(row["source_id"])] = row
    return flags


def match(targets, sources, radius=1.0, neighbor=3.0):
    """Return one row per target name: the Gaia source within ``radius`` arcsec at the epoch of the observation."""
    def col(key):
        return np.array([float(s[key]) if s[key] not in ("", "null") else np.nan for s in sources])

    ra, dec, pmra, pmdec, epoch0 = (col(k) for k in ("ra", "dec", "pmra", "pmdec", "ref_epoch"))
    order = np.argsort(dec)
    out, done = [], set()
    for t in targets:
        if t["name"] in done or not t["name"]:
            continue
        done.add(t["name"])
        lo, hi = np.searchsorted(dec[order], [t["dec"] - 0.003, t["dec"] + 0.003])
        cand = order[lo:hi]
        if not len(cand):
            continue
        dt = t["epoch"] - epoch0[cand]
        cosd = np.cos(np.radians(t["dec"]))
        d_ra = (ra[cand] - t["ra"]) * cosd * 3600 + np.nan_to_num(pmra[cand]) * dt / 1000.0
        d_dec = (dec[cand] - t["dec"]) * 3600 + np.nan_to_num(pmdec[cand]) * dt / 1000.0
        sep = np.hypot(d_ra, d_dec)
        if sep.min() > radius:
            continue
        j = cand[int(np.argmin(sep))]
        out.append(
            dict(
                name=t["name"],
                target_ra=t["ra"],
                target_dec=t["dec"],
                sep_arcsec=round(float(sep.min()), 3),
                neighbor=int((sep < neighbor).sum() > 1),
                **sources[j],
            )
        )
    return out


def download_xp(source_ids, out_dir, tap=TAP, chunk=500):
    """Download DR3 continuous XP spectra into ``xp_continuous_<n>.ecsv`` files."""
    from astropy.io.votable import parse_single_table

    out_dir = Path(out_dir)
    for n, start in enumerate(range(0, len(source_ids), chunk)):
        path = out_dir / f"xp_continuous_{n:03d}.ecsv"
        if path.exists():
            continue
        ids = ", ".join(str(i) for i in source_ids[start : start + chunk])
        blob = tap_sync(f"SELECT {XP_COLUMNS} FROM gaiadr3.xp_continuous_mean_spectrum WHERE source_id IN ({ids})",
                        tap, fmt="votable")
        table = parse_single_table(io.BytesIO(blob)).to_table()
        table.write(path, format="ascii.ecsv")
        print(f"XP spectra {start + 1} to {min(start + chunk, len(source_ids))}: {len(table)} rows", flush=True)


_FACE_CHAR = "0123456789AB"


def _sid_to_region(sid, reg_set):
    hp12 = int(sid) >> 35
    face = hp12 >> 24
    rem = hp12 & ((1 << 24) - 1)
    digits = "".join(str((rem >> sh) & 3) for sh in range(22, -1, -2))
    cand = _FACE_CHAR[face] + digits
    for length in range(1, len(cand) + 1):
        if cand[:length] in reg_set:
            return cand[:length]
    return None


def download_xp_dr4(source_ids, out_dir, cdn=DR4_XP_CDN, workers=16):
    """Download DR4 continuous XP spectra from the ESA VOParquet repository into ``xp_continuous_dr4.parquet``."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    out_dir = Path(out_dir)
    out_file = out_dir / "xp_continuous_dr4.parquet"
    if out_file.exists():
        return out_file
    with urllib.request.urlopen(cdn + "_data_file_sizes.txt", timeout=60) as r:
        lines = r.read().decode().splitlines()
    regs = {}
    for line in lines:
        rel, sz = line.split()
        rel = rel.lstrip("./")
        m = re.search(r"region=([0-9A-B]+)/", rel)
        if m:
            regs.setdefault(m.group(1), []).append((rel, int(sz)))
    for k in regs:
        regs[k].sort()
    by_reg = {}
    reg_set = set(regs)
    for sid in sorted({int(s) for s in source_ids}):
        reg = _sid_to_region(sid, reg_set)
        if reg is not None:
            by_reg.setdefault(reg, []).append(sid)

    def search_region(reg, sids):
        files, cache, hits = regs[reg], {}, []

        def meta(idx):
            if idx not in cache:
                rel, sz = files[idx]
                pf = pq.ParquetFile(_HttpRangeFile(cdn + rel, sz))
                sid_idx = pf.schema_arrow.get_field_index("source_id")
                rgs = [(int(pf.metadata.row_group(g).column(sid_idx).statistics.min),
                        int(pf.metadata.row_group(g).column(sid_idx).statistics.max))
                       for g in range(pf.num_row_groups)]
                cache[idx] = (rgs[0][0], rgs[-1][1], rgs)
            return cache[idx]

        def recurse(lo, hi, qs):
            if lo > hi or not qs:
                return
            mid = (lo + hi) // 2
            fmin, fmax, rgs = meta(mid)
            left = [x for x in qs if x < fmin]
            right = [x for x in qs if x > fmax]
            here = [x for x in qs if fmin <= x <= fmax]
            if here:
                rel, sz = files[mid]
                for g, (gmin, gmax) in enumerate(rgs):
                    sub = [x for x in here if gmin <= x <= gmax]
                    if sub:
                        hits.append((rel, sz, g, sub))
            if left:
                recurse(lo, mid - 1, left)
            if right:
                recurse(mid + 1, hi, right)

        recurse(0, len(files) - 1, sids)
        return hits

    all_hits = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for fut in as_completed([ex.submit(search_region, r, s) for r, s in by_reg.items()]):
            all_hits.extend(fut.result())

    def fetch_rg(rel, sz, rg, sids):
        pf = pq.ParquetFile(_HttpRangeFile(cdn + rel, sz))
        tbl = pf.read_row_group(rg, columns=DR4_XP_PARQUET_COLS)
        return tbl.filter(pc.is_in(tbl["source_id"], value_set=pa.array(sids, type=pa.int64())))

    tables = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for fut in as_completed([ex.submit(fetch_rg, rel, sz, rg, sids) for rel, sz, rg, sids in all_hits]):
            sub = fut.result()
            if sub.num_rows > 0:
                tables.append(sub)
    if not tables:
        raise RuntimeError("no Gaia DR4 XP spectra matched the requested sources")
    comb = pa.concat_tables(tables)
    _, uidx = np.unique(comb["source_id"].to_numpy(), return_index=True)
    comb = comb.take(np.sort(uidx))
    pq.write_table(comb, out_file, compression="zstd")
    print(f"DR4 XP spectra: {comb.num_rows} rows written to {out_file}", flush=True)
    return out_file


def build(directories, out, xp=False, tap=TAP, release="dr4"):
    """Write the Gaia reference of the targets of ``directories`` into ``out`` (module docstring); return counts."""
    if release not in ("dr3", "dr4"):
        raise ValueError(f"Unsupported Gaia release: {release}")
    targets, fields = collect_targets(directories)
    if not targets:
        raise ValueError("no target fiber in the green-arm products of " + ", ".join(str(d) for d in directories))
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "targets.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, list(targets[0]))
        writer.writeheader()
        writer.writerows(targets)
    print(f"{len(targets)} target fibers in {len({(t['night'], t['frame'], t['spectrograph']) for t in targets})} "
          f"exposures, {len({t['name'] for t in targets})} names, {len(fields)} field centers", flush=True)
    sources = gaia_sources(fields, out / "gaia_sources.csv", tap, release=release)
    matched = match(targets, sources)
    if not matched:
        raise ValueError("no target has a Gaia source within 1 arcsec")
    if release == "dr4":
        flags = fetch_dr4_flags([m["source_id"] for m in matched], tap=tap)
        for m in matched:
            fl = flags.get(int(m["source_id"]), {})
            m["has_xp_continuous"] = fl.get("has_xp", "")
            m["non_single_star"] = fl.get("non_single_star", "0")
    with open(out / "targets_gaia.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, list(matched[0]))
        writer.writeheader()
        writer.writerows(matched)
    g = np.array([float(m["phot_g_mean_mag"]) for m in matched])
    with_xp = [m for m in matched if str(m["has_xp_continuous"]).lower() in ("true", "1", "t")]
    with_rv = [m for m in matched if m["radial_velocity"] not in ("", "null")]
    print(f"{len(sources)} Gaia {release.upper()} sources; {len(matched)} targets matched "
          f"(G median {np.median(g):.1f}); "
          f"{len(with_xp)} with XP spectra, {len(with_rv)} with a Gaia velocity, "
          f"{sum(m['neighbor'] for m in matched)} with a neighbor within 3 arcsec", flush=True)
    if xp and with_xp:
        sids = sorted(int(m["source_id"]) for m in with_xp)
        if release == "dr4":
            download_xp_dr4(sids, out)
        else:
            download_xp(sids, out, tap)
    return dict(targets=len(targets), sources=len(sources), matched=len(matched), with_xp=len(with_xp),
                with_velocity=len(with_rv))
