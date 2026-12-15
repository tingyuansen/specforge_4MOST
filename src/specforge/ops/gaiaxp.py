"""Prepare public Gaia DR3/DR4 XP references for flux calibration.

GaiaXPy is optional. All calls use its public calibrator and dispersion
converters on local arrays. They do not log in or download spectra.
"""

from functools import lru_cache
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np

from ..fiber.fluxcal import ComparisonResponse

# Merge intervals of the GaiaXPy external calibration models (nm).
MERGE_NM = {"dr3": (635.0, 643.0), "dr4": (634.0, 642.0)}
N_PARAMS = {"dr3": (55, 55), "dr4": (51, 55)}
BASIS_IDS = {"dr3": (56, 57), "dr4": (0, 1)}


def _installed_version():
    try:
        return version("gaiaxpy")
    except PackageNotFoundError:
        return None


def _is_v3():
    installed = _installed_version()
    return installed is not None and int(installed.split(".")[0]) >= 3


def _require_model(release="dr3"):
    """Keep the response merge interval tied to a supported calibrated model."""
    installed = _installed_version()
    if release == "dr4":
        if not _is_v3():
            raise RuntimeError('Gaia DR4 XP flux calibration needs GaiaXPy >= 3.0: pip install "gaiaxpy>=3.0"')
    elif installed != "2.1.4" and not _is_v3():
        raise RuntimeError('Gaia XP flux calibration needs GaiaXPy 2.1.4 or >= 3.0: pip install "specforge[fluxcal]"')


@lru_cache(maxsize=1)
def _gaiaxpy_module():
    """Import the optional library without changing the caller's plot style."""
    import matplotlib as mpl

    # GaiaXPy imports its plotter, which enables TeX globally at import time.
    with mpl.rc_context():
        return import_module("gaiaxpy")


def _gaiaxpy(release="dr3"):
    _require_model(release)
    return _gaiaxpy_module()


@lru_cache(maxsize=1)
def _dr4_corrections():
    """Load the official GaiaXPy C5PPV-204 input coefficient corrections for DR4."""
    _require_model("dr4")
    from gaiaxpy.input_reader.input_correction import correct_coefficients, prepare_corrections
    from gaiaxpy.input_reader.utils import read_correction_file

    return prepare_corrections(read_correction_file()), correct_coefficients


def xp_files(gaia_dir):
    """Return continuous XP table paths (Parquet preferred when present, otherwise ECSV)."""
    d = Path(gaia_dir)
    return sorted(d.glob("xp_continuous_*.parquet")) or sorted(d.glob("xp_continuous_*.ecsv"))


def _read_xp_rows(path):
    """Read required continuous XP columns from an ECSV or Parquet file into a list of dicts."""
    path = Path(path)
    required = ["source_id"] + [
        f"{b}_{key}"
        for b in ("bp", "rp")
        for key in ("basis_function_id", "coefficients", "coefficient_errors", "coefficient_correlations")
    ]
    if path.suffix.lower() == ".parquet":
        import pyarrow.parquet as pq

        tbl = pq.read_table(path)
        if not set(required) <= set(tbl.column_names):
            raise ValueError(f"Incomplete continuous XP table: {path}")
        cols = {k: tbl[k].to_pylist() for k in required}
        n = tbl.num_rows
        rows = []
        for i in range(n):
            row = {k: cols[k][i] for k in required}
            # DR4 XP catalogs include rare single-band (BP-only or RP-only) sources; skip incomplete rows.
            if any(row[k] is None for k in required):
                continue
            rows.append(row)
        return rows

    from astropy.table import Table

    table = Table.read(path, format="ascii.ecsv")
    if not set(required) <= set(table.colnames):
        raise ValueError(f"Incomplete continuous XP table: {path}")
    rows = []
    for row in table:
        if any(np.ma.getmaskarray(row[k]).any() for k in required):
            raise ValueError(f"Missing continuous XP values in {path}")
        rows.append({k: row[k] for k in required})
    return rows


def detect_release(paths):
    """Infer ``'dr3'`` or ``'dr4'`` from the basis IDs of the first continuous XP table."""
    for path in paths:
        path = Path(path)
        if path.suffix.lower() == ".parquet":
            import pyarrow.parquet as pq

            tbl = pq.read_table(path, columns=["bp_basis_function_id", "rp_basis_function_id"])
            if tbl.num_rows == 0:
                continue
            bp_col, rp_col = tbl["bp_basis_function_id"].to_pylist(), tbl["rp_basis_function_id"].to_pylist()
            ids = next(((int(b), int(r)) for b, r in zip(bp_col, rp_col) if b is not None and r is not None), None)
            if ids is None:
                continue
        else:
            from astropy.table import Table

            tbl = Table.read(path, format="ascii.ecsv")
            if len(tbl) == 0:
                continue
            ids = (int(tbl["bp_basis_function_id"][0]), int(tbl["rp_basis_function_id"][0]))
        for rel, expected in BASIS_IDS.items():
            if ids == expected:
                return rel
        raise ValueError(f"Unsupported Gaia XP basis IDs {ids} in {path}")
    return "dr3"


def comparison_response(wavelength, release="dr3"):
    """Build the one-Gaia-pixel comparison of Montegriffo et al. (2023) for DR3 or DR4.

    Input and output wavelengths are vacuum Angstrom. The endpoint values
    are the inverse dispersion at u +/- 0.5, sorted for each band. Each
    integral is divided by its wavelength width to preserve flux density.
    This is the paper's effective-resolution comparison for externally
    calibrated spectra, not the raw instrumental line-spread function.
    """
    if release not in MERGE_NM:
        raise ValueError(f"Unsupported Gaia release: {release}")
    gaia = _gaiaxpy(release)
    v3 = _is_v3()

    wave = np.asarray(wavelength, float)
    if wave.ndim != 1 or len(wave) == 0 or np.any(~np.isfinite(wave)) or np.any((wave < 3360) | (wave > 10200)):
        raise ValueError(f"Gaia {release.upper()} comparison wavelengths must be between 3360 and 10200 Angstrom.")
    nm = wave / 10
    lo_nm, hi_nm = MERGE_NM[release]
    bp = np.clip((hi_nm - nm) / (hi_nm - lo_nm), 0, 1)
    lower, upper = [], []
    for band, weight in zip(("bp", "rp"), (bp, 1 - bp)):
        active = weight > 0
        lo, hi = np.full(len(wave), np.nan), np.full(len(wave), np.nan)
        u = gaia.wl_to_pwl(band, nm[active], release=release) if v3 else gaia.wl_to_pwl(band, nm[active])
        if v3:
            ends = np.sort([gaia.pwl_to_wl(band, u - 0.5, release=release),
                            gaia.pwl_to_wl(band, u + 0.5, release=release)], axis=0) * 10
        else:
            ends = np.sort([gaia.pwl_to_wl(band, u - 0.5), gaia.pwl_to_wl(band, u + 0.5)], axis=0) * 10
        lo[active], hi[active] = ends
        lower.append(lo)
        upper.append(hi)
    return ComparisonResponse(wave, lower, upper, [bp, 1 - bp])


@lru_cache(maxsize=8)
def _basis_cached(wavelength, release="dr3"):
    """Measure the public linear calibrator with unit coefficient vectors."""
    import pandas as pd

    gaia = _gaiaxpy(release)
    v3 = _is_v3()
    n_bp, n_rp = N_PARAMS[release]
    counts = (n_bp, n_rp)
    corr_lens = tuple(n * (n - 1) // 2 for n in counts)

    rows = []
    sid = 1
    for band in range(2):
        for index in range(counts[band]):
            row = {"source_id": sid}
            sid += 1
            for b, name in enumerate(("bp", "rp")):
                coef = np.zeros(counts[b])
                if b == band:
                    coef[index] = 1.0
                row.update(
                    {
                        f"{name}_coefficients": coef,
                        f"{name}_coefficient_errors": np.ones(counts[b]),
                        f"{name}_coefficient_correlations": np.zeros(corr_lens[b]),
                        f"{name}_standard_deviation": 1.0,
                        f"{name}_n_parameters": counts[b],
                    }
                )
            rows.append(row)
    kwargs = dict(sampling=np.asarray(wavelength) / 10, save_file=False, with_correlation=False)
    if v3:
        kwargs.update(release=release, input_correction=False, disable_info=True)
    output, grid = gaia.calibrate(pd.DataFrame(rows), **kwargs)
    if not np.array_equal(grid, np.asarray(wavelength) / 10):
        raise ValueError("GaiaXPy changed the requested wavelength grid.")
    output = output.set_index("source_id")
    # W m^-2 nm^-1 to erg s^-1 cm^-2 Angstrom^-1: multiply by 100.
    bp_basis = np.stack([np.asarray(output.loc[i, "flux"]) * 100 for i in range(1, n_bp + 1)])
    rp_basis = np.stack([np.asarray(output.loc[i, "flux"]) * 100 for i in range(n_bp + 1, n_bp + n_rp + 1)])
    bp_basis.flags.writeable = False
    rp_basis.flags.writeable = False
    if n_bp == n_rp:
        basis = np.stack([bp_basis, rp_basis])
        basis.flags.writeable = False
        return basis
    return (bp_basis, rp_basis)


def coefficient_bases(wavelength, release="dr3"):
    """Return BP/RP coefficient maps for Gaia DR3 (basis IDs 56/57) or DR4 (basis IDs 0/1).

    Output units are erg s^-1 cm^-2 Angstrom^-1 per coefficient. Each map
    includes the calibrator's merge weights. Correlations returned by
    GaiaXPy are not used; propagate the input covariance with
    ``fiber.fluxcal.sample_reference`` instead.
    """
    if release not in N_PARAMS:
        raise ValueError(f"Unsupported Gaia release: {release}")
    wave = np.asarray(wavelength, float)
    if (
        wave.ndim != 1
        or len(wave) < 1
        or np.any(~np.isfinite(wave))
        or np.any(np.diff(wave) <= 0)
        or np.any((wave < 3360) | (wave > 10200))
    ):
        raise ValueError(f"Gaia {release.upper()} sample wavelengths must increase within 3360-10200 Angstrom.")
    cached = _basis_cached(tuple(wave), release)
    return tuple(b.copy() for b in cached) if isinstance(cached, tuple) else cached.copy()


def read_references(paths, release=None, source_ids=None):
    """Read the continuous XP rows of ``source_ids`` (all if None): returns ``(rows by source ID, release)``.

    The checks of :func:`load_references` apply. The coefficient columns
    become arrays, so that :func:`sample_references` can sample the same
    rows at other wavelengths without reading the tables again.
    """
    wanted = None if source_ids is None else {int(s) for s in source_ids}
    rows = {}
    detected = release
    for path in paths:
        for row in _read_xp_rows(path):
            sid = int(row["source_id"])
            if wanted is not None and sid not in wanted:
                continue
            if sid in rows:
                raise ValueError(f"Duplicate continuous XP source ID: {sid}")
            ids = (int(row["bp_basis_function_id"]), int(row["rp_basis_function_id"]))
            row_rel = next((r for r, exp in BASIS_IDS.items() if ids == exp), None)
            if row_rel is None:
                raise ValueError(f"Unsupported Gaia XP basis for source {sid}")
            if detected is None:
                detected = row_rel
            elif row_rel != detected:
                raise ValueError(f"Mixed Gaia releases in continuous XP tables for source {sid}")
            n_bp, n_rp = N_PARAMS[detected]
            if np.shape(row["bp_coefficients"]) != (n_bp,) or np.shape(row["rp_coefficients"]) != (n_rp,):
                raise ValueError(f"Gaia {detected.upper()} needs {n_bp}/{n_rp} coefficients for source {sid}")
            rows[sid] = {k: (np.asarray(v, float) if k.endswith(("coefficients", "errors", "correlations")) else v)
                         for k, v in row.items()}
    if not rows:
        raise ValueError("No continuous XP references were supplied.")
    return rows, detected


def sample_references(rows, wavelength, release):
    """Sample rows of :func:`read_references` at ``wavelength``: source ID -> (flux, covariance)."""
    from ..fiber.fluxcal import sample_reference

    if not rows:
        return {}
    bases = coefficient_bases(wavelength) if release == "dr3" else coefficient_bases(wavelength, release=release)
    if release == "dr4":
        corr_by_band, apply_corr = _dr4_corrections()
        out = {}
        for sid, row in rows.items():
            coeffs = [
                np.asarray(apply_corr(np.asarray(row[f"{b}_coefficients"], float), corr_by_band[b], b), float)
                for b in ("bp", "rp")
            ]
            out[sid] = sample_reference(
                coeffs,
                [row[f"{b}_coefficient_errors"] for b in ("bp", "rp")],
                [row[f"{b}_coefficient_correlations"] for b in ("bp", "rp")],
                bases,
            )
        return out
    return {
        sid: sample_reference(
            [row[f"{b}_coefficients"] for b in ("bp", "rp")],
            [row[f"{b}_coefficient_errors"] for b in ("bp", "rp")],
            [row[f"{b}_coefficient_correlations"] for b in ("bp", "rp")],
            bases,
        )
        for sid, row in rows.items()
    }


def load_references(paths, wavelength, release=None, source_ids=None):
    """Read continuous XP ECSV or Parquet tables and return source ID -> (flux, covariance).

    Supports public Gaia DR3 (basis IDs 56/57, 55+55 parameters) and DR4
    (basis IDs 0/1, 51+55 parameters, with official C5PPV-204 coefficient
    correction). Reject duplicate IDs, missing values, mixed releases and
    unsupported basis IDs. No network access or cache mutation occurs.
    """
    rows, detected = read_references(paths, release, source_ids)
    return sample_references(rows, wavelength, detected)
