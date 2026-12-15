"""Build the row terms of the near halo of the fibers (``instruments/qmost/halo_rows.json``).

Usage::

    python scripts/build_halo_rows.py REPORT.json [REPORT.json ...] [--test REPORT.json ...]
        [--previous halo_rows.json] --out halo_rows.json

Each ``REPORT`` is a file of ``validation/check_halo_residuals.py REDUCED... --arm ARM --rows 64``: the light that
stays in the sky fibers against the light of their nearest fibers, in parts of the detector rows, over the halo
coefficient of the arm. The reduction must be one without row terms, or the one whose table is ``--previous``:
the script then adds the values of the reports to that table.

The halo of the nearest fibers changes along the dispersion and is not the same on the two sides of a fiber
(``algorithms.md``, B2). For each arm the table has four curves: the fiber one place below, the fiber one place
above, a fiber at 2 places and a fiber at 3 to 5 places. A curve is a list of positions along the rows (fractions,
0 to 1) and a list of values relative to the halo coefficient, with linear interpolation between them
(``fiber.extract.halo_row_terms``).

A curve is a weighted least-squares fit of a broken line to the values of the parts. It starts as a constant. The
script then adds the part with the largest deviation as a node and fits again, until all parts agree within
``NSIGMA`` errors. The error of a part is its bootstrap error and ``FLOOR`` in quadrature, so the noise of the
parts does not become structure of the curve. The halo cannot be negative: a curve stays at or above minus the
weight of the halo profile at its distance (``lowest``: -1 at one place; for 4MOST about -0.2 at 2 places and
-0.05 at 3 to 5 places), for the values of the parts and for the fitted line.

Build the table from nights that are not the test night. With ``--test`` and the reports of a night that the
table was not made from (same reduction, same number of parts), the script keeps a curve only where it passes
there: in each of ``SECTIONS`` sections of the rows it compares the rms of the values of the test night with and
without the curve (after the removal of a constant, the error of the halo coefficient of the night). Where the
curve makes the rms larger by the factor ``WORSE``, and the rms with the curve is above ``NOISE`` times the median
error of the test values, the curve goes to 0 (linearly between the centers of the sections). The row terms
of the middle of the LRS-A blue arm did not pass this test: they are not the same on all nights. The last test is
``check_halo_residuals.py --rows`` on a reduction with the table: all values 0 within their errors.
"""

import argparse
import json
from pathlib import Path

import numpy as np

NEAR = ("below", "above", "second", "third")
NSIGMA = 3.0  # a part that deviates by more from the broken line becomes a node
FLOOR = 0.004  # error floor of a part, relative to the halo coefficient
LOWEST = -1.0  # the halo of a fiber at one place cannot be negative: the weight of the profile there is 1
SECTIONS = 8  # sections of the rows for the test on another night
NOISE = 1.5  # a larger rms with the curve counts only above this number of median errors
WORSE = (1.25, 0.02)  # and only if it is larger by this factor and above this value (relative to the coefficient)


def broken_line(x, nodes, values):
    """The broken line through ``values`` at ``nodes``, at ``x`` (constant beyond the first and the last node)."""
    return np.interp(x, nodes, values)


def fit_line(x, y, w, nodes):
    """Weighted least-squares values of a broken line with ``nodes`` for the points ``(x, y)`` (weights ``w``)."""
    basis = np.array([np.interp(x, nodes, np.eye(len(nodes))[i]) for i in range(len(nodes))]).T
    sw = np.sqrt(w)
    return np.linalg.lstsq(basis * sw[:, None], y * sw, rcond=None)[0]


def fit_curve(x, y, err, nsigma=NSIGMA, floor=FLOOR):
    """Fit a broken line to the values ``y`` (errors ``err``) of the parts at ``x``; return ``(nodes, values)``.

    The first line is a constant. The part with the largest deviation over its error (with ``floor`` in
    quadrature) becomes a node until no part deviates by more than ``nsigma``.
    """
    x, y = np.asarray(x, float), np.asarray(y, float)
    if not len(x):
        return np.array([0.5]), np.array([0.0])
    sigma = np.hypot(np.asarray(err, float), floor)
    w = 1.0 / sigma**2
    nodes = [float(x[np.argmax(w)])]
    while True:
        values = fit_line(x, y, w, np.array(nodes))
        z = np.abs(y - broken_line(x, nodes, values)) / sigma
        z[np.isin(x, nodes)] = 0.0
        worst = int(np.argmax(z))
        if z[worst] <= nsigma or len(nodes) == len(x):
            return np.array(nodes), values
        nodes = sorted(nodes + [float(x[worst])])


def failed_sections(x, y, err, nodes, line, sections=SECTIONS, noise=NOISE):
    """Sections of the rows where the curve ``(nodes, line)`` does not pass on the values ``y`` of another night.

    ``x`` are the positions of the parts of that night, ``y`` and ``err`` their values and errors. A section
    fails if the rms of ``y`` minus the curve is larger than ``WORSE[0]`` times the rms of ``y`` and larger than
    ``noise`` times the median error and than ``WORSE[1]``. The median over all parts is removed from both
    first: the halo coefficient of a night has an error of a few percent, which moves all values of that night
    by a constant.
    """
    failed = []
    finite = np.isfinite(y) & np.isfinite(err)
    plain = y - np.median(y[finite])
    left = y - broken_line(x, nodes, line)
    left = left - np.median(left[finite])
    for s in range(sections):
        pick = (x >= s / sections) & (x < (s + 1) / sections) & finite
        if not pick.any():
            continue
        before, after = np.sqrt(np.mean(plain[pick] ** 2)), np.sqrt(np.mean(left[pick] ** 2))
        if after > WORSE[0] * before and after > max(noise * np.median(err[pick]), WORSE[1]):
            failed.append(s)
    return failed


def without_sections(x, nodes, line, failed, sections=SECTIONS):
    """The curve ``(nodes, line)`` with the value 0 in the ``failed`` sections; linear between the section centers."""
    centers = (np.arange(sections) + 0.5) / sections
    keep = np.interp(x, centers, [0.0 if s in failed else 1.0 for s in range(sections)])
    return fit_curve(x, broken_line(x, nodes, line) * keep, np.zeros(len(x)), floor=1e-5)


def lowest(arm):
    """The lowest value of each curve of ``arm``: minus the smallest weight of its halo profiles at that distance."""
    from specforge.instruments.qmost import HALO, HALO_IMAGE

    profiles = (HALO[arm][0], HALO_IMAGE[arm])
    return dict(below=LOWEST, above=LOWEST, second=-min(float(p[1]) for p in profiles),
                third=-min(float(v) for p in profiles for v in p[2:5]))


def arm_curves(report, previous=None, test=None, bounds=None):
    """The four curves of one arm from the ``rows`` of a report of ``check_halo_residuals.py``; with their source.

    ``previous`` is the entry of the arm in the table of the reduction of the report. ``test`` is the report of
    another night of the same reduction: the curves stay only in the sections where they pass there. ``bounds``
    has the lowest value of each curve (:func:`lowest`); without it only the curves at one place have one.
    """
    bounds = bounds or dict(below=LOWEST, above=LOWEST)
    values = report["rows"]["values"]
    x = np.array([v["rows"] for v in values])
    out, pruned = {}, {}
    for name in NEAR:
        y = np.array([v[name][0] for v in values], float)
        err = np.array([v[name][1] for v in values], float)
        ok = np.isfinite(y) & np.isfinite(err) & (err > 0)
        if previous is not None:
            y = y + broken_line(x, *previous[name])
        low = bounds.get(name, -np.inf)
        y = np.maximum(y, low)
        nodes, line = fit_curve(x[ok], y[ok], err[ok])
        line = np.maximum(line, low)
        if test is not None:
            tx = np.array([v["rows"] for v in test["rows"]["values"]])
            ty = np.array([v[name][0] for v in test["rows"]["values"]], float)
            te = np.array([v[name][1] for v in test["rows"]["values"]], float)
            if previous is not None:
                ty = ty + broken_line(tx, *previous[name])
            failed = failed_sections(tx, ty, te, nodes, line)
            if failed:
                nodes, line = without_sections(x, nodes, line, failed)
                pruned[name] = failed
        out[name] = [[round(float(v), 5) for v in nodes], [round(float(v), 4) for v in line]]
    if test is not None:
        out["sections_without_term"] = pruned
    out["parts"] = report["rows"]["parts"]
    out["exposures"] = report["exposures"]
    out["halo_coefficient"] = float(f"{report['rows']['halo_coefficient']:.3e}")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reports", nargs="+")
    parser.add_argument("--previous", default=None, help="the table of the reduction of the reports")
    parser.add_argument("--test", nargs="*", default=[], help="reports of a night that is not in REPORT")
    parser.add_argument("--out", required=True)
    a = parser.parse_args()
    previous = json.loads(Path(a.previous).read_text()) if a.previous else {}
    tests = {r["arm"]: r for r in (json.loads(Path(path).read_text()) for path in a.test)}
    table = dict(previous)  # an arm without a report keeps its curves
    for path in a.reports:
        report = json.loads(Path(path).read_text())
        arm = report["arm"]
        table[arm] = arm_curves(report, previous.get(arm), tests.get(arm), lowest(arm))
        print(arm + ": nodes " + ", ".join(f"{name} {len(table[arm][name][0])}" for name in NEAR)
              + (f"; sections without a term {table[arm]['sections_without_term']}" if arm in tests else ""))
    Path(a.out).write_text(json.dumps(dict(sorted(table.items())), indent=1) + "\n")


if __name__ == "__main__":
    main()
