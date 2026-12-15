"""Test that two reductions of the same exposures have identical products, array by array.

Usage::

    python validation/compare_products.py DIR_A DIR_B [--out report.json] [--pattern "*_fibers.fits"]

The script compares each file of ``DIR_A`` that matches ``--pattern`` with the
file of the same name in ``DIR_B``, one file at a time. Two files are
identical if they have the same extensions and every extension has the same
data, bit for bit: each image pixel (a NaN equals a NaN) and each table cell.
The headers are not compared: they hold the time of the reduction and the
paths of the raw frames.

Use it after a change that must not change the results (for example the
number of processes of the reduction), and to show that a second run of the
same code gives the same products. ``specforge compare`` is a different
tool: it gives the scientific differences of two reductions.

Output: one line per file that differs, with the extension, the number of
different values and the largest absolute difference, then the totals. The
exit status is 1 if a file differs or is missing in one directory. ``--out``
writes the same content as JSON.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits


def column_difference(a, b):
    """Return ``(number of different cells, largest absolute difference or None)`` of two table columns."""
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape:
        return max(a.size, b.size), None
    if a.dtype.kind in "fc" and b.dtype.kind in "fc":
        return array_difference(a, b)
    different = a != b
    return int(np.count_nonzero(different)), None


def array_difference(a, b):
    """Return ``(number of different values, largest absolute difference or None)``; a NaN equals a NaN."""
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape or a.dtype != b.dtype:
        return max(a.size, b.size), None
    if a.dtype.kind in "fc":
        different = ~((a == b) | (np.isnan(a) & np.isnan(b)))
    else:
        different = a != b
    n = int(np.count_nonzero(different))
    if n == 0:
        return 0, 0.0
    with np.errstate(invalid="ignore"):
        delta = np.abs(a[different].astype(float) - b[different].astype(float))
    finite = delta[np.isfinite(delta)]
    return n, float(finite.max()) if finite.size else None  # None: a value against a NaN


def compare_files(path_a, path_b):
    """Compare the data of two FITS files; returns a list of ``dict(extension, column, different, largest)``."""
    found = []
    with fits.open(path_a, memmap=False) as ha, fits.open(path_b, memmap=False) as hb:
        names_a = [h.name for h in ha]
        names_b = [h.name for h in hb]
        if names_a != names_b:
            return [dict(extension="(list of extensions)", column=None, different=abs(len(names_a) - len(names_b)) or 1,
                         largest=None)]
        for a, b in zip(ha, hb):
            if a.data is None and b.data is None:
                continue
            if a.data is None or b.data is None:
                found.append(dict(extension=a.name, column=None, different=1, largest=None))
            elif isinstance(a, fits.BinTableHDU):
                if a.columns.names != b.columns.names:
                    found.append(dict(extension=a.name, column="(list of columns)", different=1, largest=None))
                    continue
                for name in a.columns.names:
                    n, largest = column_difference(a.data[name], b.data[name])
                    if n:
                        found.append(dict(extension=a.name, column=name, different=n, largest=largest))
            else:
                n, largest = array_difference(a.data, b.data)
                if n:
                    found.append(dict(extension=a.name, column=None, different=n, largest=largest))
    return found


def compare_directories(dir_a, dir_b, pattern="*_fibers.fits"):
    """Compare the files of two directories; returns ``dict(files, identical, different, missing)``."""
    dir_a, dir_b = Path(dir_a), Path(dir_b)
    names_a = {p.name for p in dir_a.glob(pattern)}
    names_b = {p.name for p in dir_b.glob(pattern)}
    report = dict(dir_a=str(dir_a), dir_b=str(dir_b), pattern=pattern, files=len(names_a | names_b), identical=0,
                  different={}, missing=sorted(names_a ^ names_b))
    for name in sorted(names_a & names_b):
        found = compare_files(dir_a / name, dir_b / name)
        if found:
            report["different"][name] = found
        else:
            report["identical"] += 1
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("dir_a")
    parser.add_argument("dir_b")
    parser.add_argument("--out")
    parser.add_argument("--pattern", default="*_fibers.fits")
    a = parser.parse_args()
    report = compare_directories(a.dir_a, a.dir_b, a.pattern)
    for name, found in report["different"].items():
        for d in found:
            where = d["extension"] + (f".{d['column']}" if d["column"] else "")
            largest = "a value against a NaN, or another shape" if d["largest"] is None else f"{d['largest']:.3g}"
            print(f"{name} {where}: {d['different']} different values, largest difference {largest}")
    for name in report["missing"]:
        print(f"{name}: in one directory only")
    print(f"{report['files']} files: {report['identical']} identical, {len(report['different'])} different, "
          f"{len(report['missing'])} in one directory only")
    if a.out:
        Path(a.out).write_text(json.dumps(report, indent=1))
    sys.exit(1 if report["different"] or report["missing"] else 0)


if __name__ == "__main__":
    main()
