"""A database of the reduced fiber spectra (one row per fiber and product) and a query API.

``build`` reads the fiber products of one or more output directories
(``*_fibers.fits``: single exposures and stacks) and writes one row per fiber
into an SQLite file: the product, the setup, the field, the times, the
target, its coordinates, the S/N, the fraction of valid pixels, the per-fiber
sky corrections, and the QC values of the exposure. A product that is already
in the database with the same modification time is not read again.

``Archive`` queries the database by position (cone search), name, field,
setup, night, time, S/N and fiber type, and loads the spectrum of a row::

    from specforge.ops.archive import Archive, build
    build(["reduced/night1", "reduced/night2"], "spectra.sqlite")
    db = Archive("spectra.sqlite")
    rows = db.query(ra=57.6, dec=-3.4, radius=2.0, min_snr=20)
    spec = db.spectrum(rows[0])          # EchelleSpectrum of one fiber
"""

from __future__ import annotations

from numbers import Integral
import re
import sqlite3
from pathlib import Path

import numpy as np

# Database diagnostics, not an instrument's pixel-bit definitions or an acceptance verdict.
FLAGS = dict(NO_VALID_DATA=1, PARTIAL_DATA=2, SKY_QC_OUTSIDE=4, NO_SKY_QC=8)

QC_KEYS = ("SKY_CHI2_CV", "DRIFT_APPLIED_KMS", "DRIFT_APPLIED_ERR_KMS", "CROSSTALK_APPLIED", "NOISE_FLOOR",
           "SATURATED_ROWS", "CR_ROWS", "TRACE_SHIFT_PX", "N_SKY")
SCHEMA = """create table if not exists fibers (
    path text, mtime real, stack integer, frame text, field text, setup text, night text, mjd real, exptime real,
    fiber integer, fps integer, type text, name text, ra real, dec real, barycorr real, snr real, valid real,
    sky_shift real, sky_scale real, drift_source text, flags integer, {qc},
    primary key (path, fiber))""".format(qc=", ".join(f"{k.lower()} real" for k in QC_KEYS))


def _rows(path):
    from ..core.qc import applied_drift
    from ..core.spectrum import EchelleSpectrum

    sp = EchelleSpectrum.read(path)
    h = sp.header
    t = sp.order_table
    from ..core.obslog import safe_name

    name = Path(path).name
    stack = name.endswith("_stack_fibers.fits")
    tail = f"_{safe_name(h.get('OBJECT', ''))}_stack_fibers.fits" if stack else f"_{h.get('SFFRAME', '')}_fibers.fits"
    config = re.sub(r"_config\d+_stack_fibers\.fits$", "_stack_fibers.fits", name) if stack else name
    setup = config[: -len(tail)] if config.endswith(tail) else name.split("_")[0]  # <arm>_<frame or field>[_configN]_
    mjd = h.get("MJD-MID")
    night = night_of_mjd(mjd) if mjd is not None else ""
    qc = {k.lower(): h.get(f"HIERARCH SF {k}") for k in QC_KEYS}
    drift, drift_err, source = applied_drift(h)
    qc.update(drift_applied_kms=drift, drift_applied_err_kms=drift_err, drift_source=source)
    out = []
    for i in range(len(sp.orders)):
        f, e = sp.flux[i], sp.err[i]
        ok = np.isfinite(sp.wave[i]) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        out.append(dict(
            frame=h.get("SFFRAME", ""), field=str(h.get("OBJECT", "")), setup=setup, stack=int(stack),
            night=night, mjd=mjd, exptime=h.get("EXPTIME"), fiber=i,
            fps=int(sp.orders[i]), type=str(t.get("type", [""] * len(sp.orders))[i]),
            name=str(t.get("name", [""] * len(sp.orders))[i]),
            ra=_float(t, "ra", i), dec=_float(t, "dec", i), barycorr=_float(t, "barycorr", i),
            snr=float(np.median(f[ok] / e[ok])) if ok.any() else None, valid=float(ok.mean()),
            sky_shift=_float(t, "sky_shift", i), sky_scale=_float(t, "sky_scale", i), **qc))
    return out


def night_of_mjd(mjd):
    """The night of an observation (``YYYYMMDD``): the UT date of ``mjd`` minus 17 hours (``ops.ingest.night_of``)."""
    from astropy.time import Time

    from .ingest import NIGHT_START_UT

    return Time(float(mjd) - NIGHT_START_UT / 24.0, format="mjd").datetime.strftime("%Y%m%d")


def _float(table, key, i):
    v = table.get(key)
    if v is None:
        return None
    x = float(np.asarray(v)[i])
    return x if np.isfinite(x) else None


def build(product_dirs, db_path):
    """Add the fiber products of ``product_dirs`` to the database; return the number of products read.

    Rows of products that are no longer in a scanned directory are removed.
    Rows of other directories stay.
    """
    db = sqlite3.connect(str(db_path))
    db.execute(SCHEMA)
    db.execute("create index if not exists pos on fibers (dec, ra)")
    db.execute("create index if not exists target on fibers (name)")
    if isinstance(product_dirs, (str, Path)):
        product_dirs = [product_dirs]
    n = 0
    for d in product_dirs:
        present = set()
        for path in sorted(Path(d).glob("*_fibers.fits")):
            present.add(str(path))
            mtime = path.stat().st_mtime
            old = db.execute("select mtime from fibers where path=? limit 1", (str(path),)).fetchone()
            if old is not None and old[0] == mtime:
                continue
            db.execute("delete from fibers where path=?", (str(path),))
            for r in _rows(path):
                r.update(path=str(path), mtime=mtime)
                keys = ", ".join(r)
                db.execute(f"insert into fibers ({keys}) values ({', '.join('?' * len(r))})", tuple(r.values()))
            n += 1
        for (old,) in db.execute("select distinct path from fibers").fetchall():
            if Path(old).parent == Path(d) and old not in present:
                db.execute("delete from fibers where path=?", (old,))
    # A missing sky QC value is a flag of its own: it does not count as a pass.
    db.execute(f"""update fibers set flags =
        (case when valid <= 0 then {FLAGS['NO_VALID_DATA']} else 0 end) |
        (case when valid > 0 and valid < 1 then {FLAGS['PARTIAL_DATA']} else 0 end) |
        (case when sky_chi2_cv < 0.8 or sky_chi2_cv > 1.2 then {FLAGS['SKY_QC_OUTSIDE']} else 0 end) |
        (case when sky_chi2_cv is null then {FLAGS['NO_SKY_QC']} else 0 end)""")
    db.commit()
    db.close()
    return n


class Archive:
    """Queries of the fiber database written by :func:`build`."""

    def __init__(self, db_path):
        self.db = sqlite3.connect(str(db_path))
        self.db.row_factory = sqlite3.Row

    def query(self, ra=None, dec=None, radius=None, name=None, field=None, setup=None, night=None,
              mjd_range=None, min_snr=None, type="OBJECT", stack=None, frame=None, flags_any=None, flags_none=None):
        """Return the rows (dicts) that match all given conditions.

        ``radius`` is in arcsec, around (``ra``, ``dec``) in degrees. ``name``,
        ``field`` and ``setup`` accept SQL wildcards (``%``). ``stack`` selects
        stacks (True), single exposures (False), or both (None). ``frame``
        matches one exact exposure identifier. ``flags_any`` requires at least
        one selected diagnostic bit; ``flags_none`` excludes all selected bits.
        See ``FLAGS`` for their meanings. Flags do not establish acceptance.
        """
        where, args = [], []
        for col, val in (("name", name), ("field", field), ("setup", setup), ("night", night), ("type", type)):
            if val is not None:
                where.append(f"{col} like ?")
                args.append(val)
        if frame is not None:
            where.append("frame = ?")
            args.append(frame)
        for mask, expression in ((flags_any, "(flags & ?) != 0"), (flags_none, "(flags & ?) = 0")):
            if mask is not None:
                if not isinstance(mask, Integral) or mask < 0:
                    raise ValueError("Flag masks must be nonnegative integers.")
                where.append(expression)
                args.append(int(mask))
        if mjd_range is not None:
            where.append("mjd between ? and ?")
            args += list(mjd_range)
        if min_snr is not None:
            where.append("snr >= ?")
            args.append(min_snr)
        if stack is not None:
            where.append("stack = ?")
            args.append(int(stack))
        if ra is not None and dec is not None and radius is not None:
            r = radius / 3600.0
            where.append("dec between ? and ?")
            args += [dec - r, dec + r]
        sql = "select * from fibers" + (" where " + " and ".join(where) if where else "") + " order by mjd, fiber"
        rows = [dict(x) for x in self.db.execute(sql, args)]
        if ra is not None and dec is not None and radius is not None:
            rows = [x for x in rows if x["ra"] is not None and _sep(ra, dec, x["ra"], x["dec"]) <= radius]
        return rows

    def spectrum(self, row):
        """Return the spectrum of one row as an :class:`~specforge.core.spectrum.EchelleSpectrum` of one fiber."""
        from ..core.spectrum import EchelleSpectrum

        return EchelleSpectrum.read(row["path"]).single(row["fiber"])

    def close(self):
        """Close the database."""
        self.db.close()


def _sep(ra1, dec1, ra2, dec2):
    """Angular separation (arcsec) of two positions in degrees."""
    r1, d1, r2, d2 = np.radians([ra1, dec1, ra2, dec2])
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return float(np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600.0)
