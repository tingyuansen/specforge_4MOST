"""Regression test on real exposures: compare a reduction of the reference night with the stored reference.

Usage::

    python validation/check_regression.py REDUCED_DIR [--reference FILE] [--identical] [--write] [--out report.json]

``REDUCED_DIR`` holds the native products of the reference night
(``<arm>_<frame>_fibers.fits``), for example ``ROOT/reduced/20261127`` of
``specforge nightly ROOT --since 2026-11-27 --until 2026-11-27``. The
default reference is ``validation/reference/20261127.json``.

The reference has two things for each product:

* **A digest** of its data: every image pixel and table cell (SHA-256; a NaN
  equals a NaN; the headers do not enter). Equal digests mean identical
  products, as ``compare_products.py`` shows it for two directories.
* **Summary values**: the fraction of valid pixels, the medians of the
  wavelength, of the counts and of the errors of the target fibers, and the
  QC values of the header (sky chi^2, applied zero point and its error,
  halo coefficient, applied tilt).

The test passes if every product has the digest of the reference. Two
computers can give different last bits with the same versions of the
numerical libraries (another build of the linear algebra library). The
test then compares the summary values with the tolerances of
:data:`TOLERANCES`, and it passes with the note ``within tolerances`` if
all agree. The reference also has the versions of the libraries of the
computer that wrote it. The exit status is 1 if a product is missing, is
new, or has a summary value outside its tolerance.

``--identical`` accepts only equal digests: use it on the computer of the
reference after a change that must not change results. ``--write`` writes
the reference from ``REDUCED_DIR``. Do this only for a reduction whose
values are in ``docs/validation_4most.md``.
"""

import argparse
import hashlib
import json
import platform
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

REFERENCE = Path(__file__).resolve().parent / "reference" / "20261127.json"
QC_KEYS = ("SKY_CHI2_CV", "DRIFT_APPLIED_KMS", "DRIFT_APPLIED_ERR_KMS", "CROSSTALK_APPLIED", "TILT_APPLIED")
# Summary value: (absolute tolerance, relative tolerance). A value passes if it is within one of the two.
TOLERANCES = dict(valid=(1e-4, 0.0), wave_median=(0.0, 1e-7), flux_median=(0.05, 2e-3), err_median=(0.01, 2e-3),
                  SKY_CHI2_CV=(0.01, 0.0), DRIFT_APPLIED_KMS=(0.02, 0.0), DRIFT_APPLIED_ERR_KMS=(0.01, 0.0),
                  CROSSTALK_APPLIED=(1e-5, 0.0), TILT_APPLIED=(0.02, 0.0))


def environment():
    """The versions of Python and of the numerical libraries, and the machine type."""
    import astropy
    import numba
    import scipy

    return dict(python=platform.python_version(), machine=platform.machine(), numpy=np.__version__,
                scipy=scipy.__version__, numba=numba.__version__, astropy=astropy.__version__)


def _bytes(values):
    """The bytes of an array with one representation of NaN and of the byte order."""
    a = np.asarray(values)
    if a.dtype.kind == "f":
        a = np.where(np.isnan(a), np.nan, a).astype(a.dtype.newbyteorder("<"))
    elif a.dtype.kind in "iub":
        a = a.astype(a.dtype.newbyteorder("<"))
    else:
        a = np.char.rstrip(a.astype(str)).astype("U")
    return np.ascontiguousarray(a).tobytes()


def product_summary(path):
    """Return ``dict(digest, values)`` of one product: the digest of its data and its summary values."""
    digest = hashlib.sha256()
    with fits.open(path, memmap=False) as hdul:
        for hdu in hdul:
            if hdu.data is None:
                continue
            digest.update(hdu.name.encode())
            if isinstance(hdu, fits.BinTableHDU):
                for name in hdu.columns.names:
                    digest.update(name.encode())
                    digest.update(_bytes(hdu.data[name]))
            else:
                digest.update(str(hdu.data.shape).encode())
                digest.update(_bytes(hdu.data))
        header = hdul[0].header
        kind = np.char.strip(np.asarray(hdul["ORDERS"].data["TYPE"]).astype(str))
        wave, flux, err = (np.asarray(hdul[name].data, float) for name in ("WAVE", "FLUX", "ERR"))
    target = (kind == "OBJECT")[:, None] & np.isfinite(flux) & np.isfinite(err)
    values = dict(valid=float(np.isfinite(flux).mean()))
    if target.any():
        values.update(wave_median=float(np.median(wave[target])), flux_median=float(np.median(flux[target])),
                      err_median=float(np.median(err[target])))
    for key in QC_KEYS:
        value = header.get(f"HIERARCH SF {key}", header.get(f"SF {key}"))
        if isinstance(value, (int, float)) and np.isfinite(value):
            values[key] = float(value)
    return dict(digest=digest.hexdigest(), values=values)


def summarize(directory, pattern="*_fibers.fits"):
    """Return ``{file name: product_summary}`` of the single-exposure products of ``directory``."""
    paths = sorted(p for p in Path(directory).glob(pattern) if "_stack_" not in p.name)
    return {p.name: product_summary(p) for p in paths}


def outside(values, reference):
    """Return the summary values that differ from the reference by more than their tolerance: ``{key: (new, old)}``."""
    found = {}
    for key in sorted(set(values) | set(reference)):
        new, old = values.get(key), reference.get(key)
        if new is None or old is None:
            found[key] = (new, old)
            continue
        absolute, relative = TOLERANCES[key]
        if abs(new - old) > max(absolute, relative * abs(old)):
            found[key] = (new, old)
    return found


def check(products, reference, identical=False):
    """Compare the summaries of a reduction with the reference; returns the report (a dict).

    With ``identical``, a product with another digest does not pass, whatever its summary values.
    """
    names, known = set(products), set(reference)
    report = dict(products=len(names | known), identical=0, within_tolerances=0, outside={},
                  missing=sorted(known - names), new=sorted(names - known))
    for name in sorted(names & known):
        if products[name]["digest"] == reference[name]["digest"]:
            report["identical"] += 1
            continue
        found = outside(products[name]["values"], reference[name]["values"])
        if found:
            report["outside"][name] = found
        else:
            report["within_tolerances"] += 1
    report["passed"] = not (report["outside"] or report["missing"] or report["new"]
                            or (identical and report["within_tolerances"]))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("directory")
    parser.add_argument("--reference", default=str(REFERENCE))
    parser.add_argument("--identical", action="store_true", help="pass only if every product has the reference digest")
    parser.add_argument("--write", action="store_true", help="write the reference from this reduction")
    parser.add_argument("--out", help="write the report as JSON")
    a = parser.parse_args()
    products = summarize(a.directory)
    if not products:
        sys.exit(f"no product in {a.directory}")
    if a.write:
        Path(a.reference).parent.mkdir(parents=True, exist_ok=True)
        Path(a.reference).write_text(json.dumps(dict(environment=environment(), products=products), indent=1,
                                                sort_keys=True) + "\n")
        print(f"{len(products)} products in the reference {a.reference}")
        return
    stored = json.loads(Path(a.reference).read_text())
    report = check(products, stored["products"], a.identical)
    report["environment"], report["reference_environment"] = environment(), stored["environment"]
    for name, found in report["outside"].items():
        for key, (new, old) in found.items():
            print(f"{name} {key}: {new} against {old} in the reference")
    for name in report["missing"]:
        print(f"{name}: in the reference, not in the reduction")
    for name in report["new"]:
        print(f"{name}: in the reduction, not in the reference")
    note = ""
    if report["within_tolerances"]:
        note = (" (this computer has other library versions than the reference)"
                if report["environment"] != report["reference_environment"]
                else " (the same library versions: another numerical build, or a change of the code)")
    print(f"{report['products']} products: {report['identical']} identical, {report['within_tolerances']} within "
          f"tolerances{note}, {len(report['outside'])} outside, {len(report['missing'])} missing, "
          f"{len(report['new'])} new: {'PASSED' if report['passed'] else 'FAILED'}")
    if a.out:
        Path(a.out).write_text(json.dumps(report, indent=1))
    sys.exit(0 if report["passed"] else 1)


if __name__ == "__main__":
    main()
