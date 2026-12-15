"""Test the halo correction on the products: the light that stays in the sky fibers against that of their neighbors.

Usage::

    python validation/check_halo_residuals.py REDUCED_DIR [REDUCED_DIR ...] --arm ARM [--rows N]
        [--out halo_residuals.json]

A fiber image has a faint halo, and the reduction takes the halo light of
the neighbors from each fiber (``algorithms.md``, C2). If the halo model is
right, the light that stays in a sky fiber after the sky subtraction does
not depend on the light of the fibers near it. For each sky fiber with
``QUALITY`` 0 of each product of ``ARM``, the script takes

* the median of the sky-subtracted counts (flux times the fiber flat), and
* the summed median counts of the fibers at 1, 2, 3 to 5, 6 to 12, 13 to 20,
  21 to 40, 41 to 80 and 81 to 200 places from it on the slit (``BINS``; a
  place is one trace, which is one pitch inside a slitlet),

and fits one coefficient per bin to all sky fibers of all exposures, after
the median of each exposure is removed from both. A coefficient is the
fraction of the light of one fiber at that distance that stays in the sky
fiber. Sky fibers beyond 5 robust sigma are rejected in three iterations;
the errors come from a bootstrap over the sky fibers. The tenth of the
exposures with the largest ``SF SKY_CHI2_CV`` (the fields with the
brightest stars) has a fit of its own.

A halo model that ends at too few pitches leaves positive coefficients
beyond its reach: with a model of 12 pitches the HRS red arm had
+1.7e-5 at 13 to 20 places (34 sigma). A negative coefficient far from the
fiber (41 to 80 places) is the scattered-light model: the gaps between the
slitlets carry the far halo of bright fibers into it.

The report also has a test of the halo along the dispersion (``lines``).
The halo of a fiber is as wide along the dispersion as across the slit, so
a sky fiber gets the spectrum of a bright neighbor smoothed over several
rows. For each sky fiber that the sky model uses (its level within 3 robust
sigma plus 10% of the median of the sky fibers) with one fiber above
``LINE_NEIGHBOR`` counts per row at 1 place (and the same at 2 places), the
script takes the light that stays, and the spectrum of the bright fiber,
both minus their running median over ``LINE_WINDOW`` rows. The coefficient
of the first on the second, over the halo coefficient, is 0 for a right
model. With a halo that was taken away row by row it was -0.65 at 1 place
in the HRS green arm: each absorption line of a star was an emission line
in the fibers next to it. The report gives the coefficient, the reduced
chi^2 of the light that stays (the part above the running median) and the
same after the removal of the coefficient.

With ``--rows N`` the script makes a fit in ``N`` equal parts of the
detector rows (the medians of the rows of each part), with the nearest
fibers apart: the fiber one place below (at the lower trace number), the
fiber one place above, the two fibers at 2 places and the six fibers at 3
to 5 places (``NEAR``); the other bins are those of ``BINS``. The halo of
the nearest fibers changes along the dispersion, and it is not the same on
the two sides. With one halo coefficient for the arm, the coefficient at 1
place went from +14% of that coefficient at the blue end of the HRS green
arm to -10% at the red end; it rose to +150 to +190% at the red end of the
LRS red arms (above 9000 A), and to 6.5 to 41 times the coefficient in the last 8% of
the rows of the LRS blue and green arms, where the dichroic cuts the light.
The report gives each coefficient over the halo coefficient of the nearest
fibers (``SF HALO_NEAR``; ``SF CROSSTALK_APPLIED`` in a product without it)
per part. On a reduction without the row terms
of the near halo (``FiberArm.halo_rows``) these values are the row terms
(``scripts/build_halo_rows.py`` makes the table from them); on a reduction
with the row terms they must be 0 within their errors.
"""

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

BINS = ((1, 1), (2, 2), (3, 5), (6, 12), (13, 20), (21, 40), (41, 80), (81, 200))  # places on both sides
MIN_SKY = 10  # sky fibers of an exposure


def near_coefficient(header):
    """The coefficient of the halo of the nearest fibers of a product: ``SF HALO_NEAR``, else ``SF CROSSTALK_APPLIED``.

    A product of a reduction with a fixed near halo has ``SF HALO_NEAR`` above 0, and its ``SF CROSSTALK_APPLIED``
    is the coefficient of the far halo only.
    """
    near = float(header.get("HIERARCH SF HALO_NEAR", 0.0) or 0.0)
    return near if near > 0 else float(header.get("HIERARCH SF CROSSTALK_APPLIED", np.nan))


def robust_sigma(values):
    values = np.asarray(values, float)
    return float(1.4826 * np.median(np.abs(values - np.median(values)))) if len(values) else np.nan


def neighbor_sums(level, fibers, bins=BINS):
    """Summed light of the fibers at ``lo`` to ``hi`` places on both sides of each of ``fibers``: ``(n, len(bins))``."""
    level = np.nan_to_num(np.asarray(level, float))
    n = len(level)
    total = np.concatenate(([0.0], np.cumsum(level)))
    out = np.zeros((len(fibers), len(bins)))
    for row, k in enumerate(fibers):
        for col, (lo, hi) in enumerate(bins):
            left = total[max(k - lo + 1, 0)] - total[max(k - hi, 0)]
            right = total[min(k + hi + 1, n)] - total[min(k + lo, n)]
            out[row, col] = left + right
    return out


def product_points(path):
    """Sky fibers of one product: ``(light that stays, neighbor sums, SF SKY_CHI2_CV)``; None with too few fibers."""
    with fits.open(path) as hdul:
        header, table = hdul[0].header, hdul["ORDERS"].data
        kind = np.char.strip(np.asarray(table["TYPE"]).astype(str))
        quality = np.asarray(table["QUALITY"], int)
        flux, sky, flat = (np.asarray(hdul[name].data, float) for name in ("FLUX", "SKY", "BLAZE"))
    with np.errstate(invalid="ignore"):
        level = np.nanmedian((flux + sky) * flat, axis=1)
        left = np.nanmedian(flux * flat, axis=1)
    fibers = np.nonzero((kind == "SKY") & (quality == 0) & np.isfinite(left))[0]
    if len(fibers) < MIN_SKY:
        return None
    return left[fibers], neighbor_sums(level, fibers), float(header.get("HIERARCH SF SKY_CHI2_CV", np.nan))


def fit(left, light, group, nboot=200, seed=0, bins=BINS, by_exposure=False):
    """Coefficients of the bins for the sky fibers of some exposures: a dictionary, or None with too few fibers.

    ``left`` and ``light`` are the values of :func:`product_points` for all
    sky fibers, and ``group`` the exposure of each. Each exposure has an
    offset: the mean of its sky fibers that the fit keeps is removed from
    the light that stays and from each bin (medians of the two would not
    be an offset, and large coefficients would then be 2 to 10% too small).
    The errors come from a bootstrap over
    the sky fibers, or with ``by_exposure`` over the exposures: a coefficient
    that is not the same in all fields then has a larger error.
    """
    y, X = np.array(left, float), np.array(light, float)
    group = np.asarray(group)
    finite = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y, X, group = y[finite], X[finite], group[finite]
    if len(y) < 5 * X.shape[1]:
        return None
    index = np.unique(group, return_inverse=True)[1]

    def centered(keep):  # an offset per exposure: the mean of its kept fibers leaves the light and each bin
        n = np.maximum(np.bincount(index, weights=keep.astype(float)), 1.0)
        yc = y - (np.bincount(index, weights=np.where(keep, y, 0.0)) / n)[index]
        Xc = X - np.stack([np.bincount(index, weights=np.where(keep, X[:, j], 0.0)) / n
                           for j in range(X.shape[1])], axis=1)[index]
        return yc, Xc

    first = y.copy()
    for g in np.unique(index):  # the first rejection: against the median of the exposure
        first[index == g] -= np.median(first[index == g])
    keep = np.abs(first) < 6 * robust_sigma(first) + 1e-9
    for _ in range(4):
        y_c, X_c = centered(keep)
        c = np.linalg.lstsq(X_c[keep], y_c[keep], rcond=None)[0]
        resid = y_c - X_c @ c
        new = np.abs(resid) < 5 * robust_sigma(resid[keep]) + 1e-9
        if np.array_equal(new, keep):
            break
        keep = new
    y, X = centered(keep)
    c = np.linalg.lstsq(X[keep], y[keep], rcond=None)[0]
    rng = np.random.default_rng(seed)
    rows = np.nonzero(keep)[0]
    if by_exposure:
        members = [rows[group[rows] == g] for g in np.unique(group[rows])]
        draws = (np.concatenate([members[i] for i in rng.integers(0, len(members), len(members))])
                 for _ in range(nboot))
    else:
        draws = (rng.choice(rows, len(rows)) for _ in range(nboot))
    boot = [np.linalg.lstsq(X[i], y[i], rcond=None)[0] for i in draws]
    err = np.std(boot, axis=0)
    resid = y - X @ c
    return dict(sky_fibers=int(keep.sum()), scatter=round(robust_sigma(y), 3),
                scatter_after=round(robust_sigma(resid[keep]), 3),
                bins=[dict(places=[lo, hi], coefficient=float(f"{v:.3e}"), error=float(f"{e:.2e}"),
                           explains=round(float(np.std(X[keep][:, j] * v)), 3))
                      for j, ((lo, hi), v, e) in enumerate(zip(bins, c, err))])


LINE_NEIGHBOR = 10000.0  # counts per row: a bright fiber for the test of the halo along the dispersion
LINE_WINDOW = 101  # rows: the running median that takes the continuum away
LINE_PLACES = (1, 2)


def line_points(path, place):
    """Sky fibers of one product with one bright fiber at ``place`` places: the sums of the line test.

    Returns ``(rows, halo coefficient)``. A row has, for one sky fiber, the weighted sums of (light that stays x
    lines of the neighbor), (lines of the neighbor squared) and (light that stays squared), and the number of
    pixels; all for the parts above the running median, with the weights ``1 / error^2``.
    """
    with fits.open(path) as hdul:
        header, table = hdul[0].header, hdul["ORDERS"].data
        kind = np.char.strip(np.asarray(table["TYPE"]).astype(str))
        quality = np.asarray(table["QUALITY"], int)
        flux, err, sky, flat = (np.asarray(hdul[name].data, float) for name in ("FLUX", "ERR", "SKY", "BLAZE"))
    c1 = near_coefficient(header)
    nf = len(kind)
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        total = np.nanmedian(flux + sky, axis=1)
        counts = (flux + sky) * flat
        level = np.nan_to_num(np.nanmedian(counts, axis=1))
    fibers = np.nonzero((kind == "SKY") & (quality == 0) & np.isfinite(total))[0]
    if len(fibers) < MIN_SKY:
        return [], c1
    median = np.median(total[fibers])
    limit = 3 * robust_sigma(total[fibers]) + 0.1 * abs(median)
    reach = place + 2
    rows = []
    for k in fibers[np.abs(total[fibers] - median) < limit]:
        if k < reach or k >= nf - reach:
            continue
        j = k - place if level[k - place] >= level[k + place] else k + place
        others = [level[k + o] for o in range(-reach, reach + 1) if o != 0 and k + o != j]
        nearer = [level[k + o] for o in range(-place + 1, place) if o != 0]
        if level[j] < LINE_NEIGHBOR or max(others) > 0.5 * level[j] or (nearer and max(nearer) > 0.1 * level[j]):
            continue
        left, e, light = flux[k] * flat[k], err[k] * flat[k], counts[j]
        ok = np.isfinite(left) & np.isfinite(e) & (e > 0) & np.isfinite(light)
        if ok.sum() < 0.8 * len(ok):
            continue
        left, light = np.where(ok, left, 0.0), np.where(ok, light, np.nanmedian(light))
        high = left - median_filter(left, LINE_WINDOW, mode="nearest")
        lines = light - median_filter(light, LINE_WINDOW, mode="nearest")
        w = np.where(ok, 1.0 / np.where(ok, e, 1.0) ** 2, 0.0)
        rows.append((np.sum(w * high * lines), np.sum(w * lines**2), np.sum(w * high**2), int(ok.sum())))
    return rows, c1


def line_test(points, nboot=200, seed=0):
    """The coefficient of the light that stays on the lines of the bright neighbor, for rows of :func:`line_points`.

    ``points`` is a list of ``(rows, halo coefficient)``. Returns a dictionary, or None with fewer than 5 sky
    fibers: the coefficient over the halo coefficient and its error (bootstrap over the sky fibers), the reduced
    chi^2 of the light that stays above its running median, and that chi^2 without the term of the coefficient.
    """
    rows = np.array([r for p in points for r in p[0]], float)
    if len(rows) < 5 or not np.all(rows[:, 1] > 0):  # too few fibers, or a neighbor without lines
        return None
    c1 = float(np.nanmedian([p[1] for p in points if p[0]]))
    a, b, c, n = rows.T
    rng = np.random.default_rng(seed)
    draws = rng.integers(0, len(rows), (nboot, len(rows)))
    value = a.sum() / b.sum()
    return dict(sky_fibers=len(rows), coefficient=round(float(value / c1), 4),
                error=round(float(np.std(a[draws].sum(axis=1) / b[draws].sum(axis=1)) / c1), 4),
                chi2=round(float(c.sum() / n.sum()), 4),
                chi2_without=round(float((c.sum() - value * a.sum()) / n.sum()), 4))


NEAR = ("below", "above", "second", "third")  # 1 place below, 1 place above, 2 places, 3 to 5 places
FAR_BINS = tuple(b for b in BINS if b[0] > 5)


def near_sums(level, fibers):
    """Light of the nearest fibers of each of ``fibers``, one column per term of ``NEAR``; shape ``(n, 4)``."""
    level = np.nan_to_num(np.asarray(level, float))
    pad = np.concatenate((np.zeros(5), level, np.zeros(5)))
    k = np.asarray(fibers) + 5
    return np.stack([pad[k - 1], pad[k + 1], pad[k - 2] + pad[k + 2],
                     sum(pad[k - d] + pad[k + d] for d in (3, 4, 5))], axis=1)


def row_points(path, parts):
    """Sky fibers of one product in ``parts`` equal parts of the rows.

    Returns ``(light that stays (n, parts), neighbor sums (n, parts, 4 + len(FAR_BINS)), halo coefficient of the
    product, median wavelength of each part)``; None with too few sky fibers. The first four neighbor sums are
    those of :func:`near_sums`.
    """
    with fits.open(path) as hdul:
        header, table = hdul[0].header, hdul["ORDERS"].data
        kind = np.char.strip(np.asarray(table["TYPE"]).astype(str))
        quality = np.asarray(table["QUALITY"], int)
        wave, flux, sky, flat = (np.asarray(hdul[name].data, float) for name in ("WAVE", "FLUX", "SKY", "BLAZE"))
    fibers = np.nonzero((kind == "SKY") & (quality == 0))[0]
    if len(fibers) < MIN_SKY:
        return None
    cuts = np.linspace(0, flux.shape[1], parts + 1).astype(int)
    left = np.full((len(fibers), parts), np.nan)
    light = np.zeros((len(fibers), parts, len(NEAR) + len(FAR_BINS)))
    center = np.full(parts, np.nan)
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # parts of a fiber without a value
        for p, (a, b) in enumerate(zip(cuts[:-1], cuts[1:])):
            left[:, p] = np.nanmedian((flux * flat)[fibers, a:b], axis=1)
            level = np.nanmedian(((flux + sky) * flat)[:, a:b], axis=1)
            light[:, p, :len(NEAR)] = near_sums(level, fibers)
            light[:, p, len(NEAR):] = neighbor_sums(level, fibers, FAR_BINS)
            center[p] = np.nanmedian(wave[fibers, a:b])
    return left, light, near_coefficient(header), center


def rows_report(points, parts):
    """The fit in each part of the rows, for the values of :func:`row_points` of some products.

    Each value of ``NEAR`` is ``(coefficient, error)`` over the halo coefficient: for ``second`` and ``third`` the
    coefficient of one fiber at that distance. The errors come from a bootstrap over the exposures.
    """
    left = np.concatenate([p[0] for p in points])
    light = np.concatenate([p[1] for p in points])
    group = np.concatenate([np.full(len(p[0]), i) for i, p in enumerate(points)])
    c1 = float(np.nanmedian([p[2] for p in points]))
    center = np.nanmedian(np.array([p[3] for p in points]), axis=0)
    out = []
    for part in range(parts):
        result = fit(left[:, part], light[:, part], group, nboot=100,
                     bins=tuple((0, i) for i in range(len(NEAR))) + FAR_BINS, by_exposure=True)
        if result is None or not c1 > 0:
            continue
        entry = dict(part=part, rows=round((part + 0.5) / parts, 5), wavelength=round(float(center[part]), 1),
                     sky_fibers=result["sky_fibers"])
        for name, b in zip(NEAR, result["bins"]):
            entry[name] = (round(b["coefficient"] / c1, 5), round(b["error"] / c1, 5))
        out.append(entry)
    return dict(parts=parts, halo_coefficient=c1, values=out)


def check(directories, arm, out=None, rows=0):
    """Fit the sky fibers of all products of ``arm``; return and write the report."""
    left, light, group, chi2, frames, in_rows = [], [], [], [], [], []
    in_lines = {place: [] for place in LINE_PLACES}
    for d in directories:
        for path in sorted(Path(d).glob(f"{arm}_2*T??????_fibers.fits")):
            points = product_points(path)
            if points is None:
                continue
            for place in LINE_PLACES:
                in_lines[place].append(line_points(path, place))
            if rows:
                in_rows.append(row_points(path, rows))
            left.append(points[0]), light.append(points[1]), group.append(np.full(len(points[0]), len(frames)))
            chi2.append(points[2]), frames.append(path.name.split("_")[-2])
    if not frames:
        raise SystemExit(f"no product of {arm} with {MIN_SKY} sky fibers")
    left, light, group, chi2 = np.concatenate(left), np.vstack(light), np.concatenate(group), np.array(chi2)
    order = np.argsort(np.nan_to_num(chi2, nan=-np.inf))[::-1]
    bright = np.isin(group, order[:max(len(order) // 10, 3)])
    report = dict(arm=arm, exposures=len(frames), all=fit(left, light, group),
                  bright=fit(left[bright], light[bright], group[bright]),
                  bright_exposures=[dict(frame=frames[i], chi2_cv=round(float(chi2[i]), 3))
                                    for i in order[:max(len(order) // 10, 3)]],
                  other=fit(left[~bright], light[~bright], group[~bright]))
    for name in ("all", "bright", "other"):
        part = report[name]
        if part is None:
            continue
        print(f"{arm} {name}: {part['sky_fibers']} sky fibers; light that stays {part['scatter']:.2f} e- (robust "
              f"scatter), {part['scatter_after']:.2f} after the fit")
        for b in part["bins"]:
            sigma = b["coefficient"] / b["error"] if b["error"] > 0 else np.nan
            print(f"   places {b['places'][0]:3d} to {b['places'][1]:3d}: {b['coefficient']:+.2e} +- {b['error']:.1e} "
                  f"({sigma:+.1f} sigma); explains {b['explains']:.2f} e- rms")
    report["lines"] = {str(place): line_test(in_lines[place]) for place in LINE_PLACES}
    for place, part in report["lines"].items():
        if part is not None:
            print(f"{arm} lines of a bright fiber at {place} place(s): {part['sky_fibers']} sky fibers; coefficient "
                  f"over the halo coefficient {part['coefficient']:+.3f} +- {part['error']:.3f}; chi2 of the light "
                  f"that stays above its running median {part['chi2']:.3f}, without this term "
                  f"{part['chi2_without']:.3f}")
    if rows:
        report["rows"] = rows_report([p for p in in_rows if p is not None], rows)
        print(f"{arm} parts of the rows: the coefficient over the halo coefficient "
              f"({report['rows']['halo_coefficient']:.2e}) for the fiber 1 place below, 1 place above, one fiber at 2 "
              "places, one fiber at 3 to 5 places")
        for v in report["rows"]["values"]:
            text = "  ".join(f"{v[name][0]:+.3f} +- {v[name][1]:.3f}" for name in NEAR)
            print(f"   {v['rows']:.3f} ({v['wavelength']:7.1f} A): {text}")
    if out:
        Path(out).write_text(json.dumps(report, indent=1))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reduced", nargs="+")
    parser.add_argument("--arm", required=True)
    parser.add_argument("--rows", type=int, default=0, help="also fit in this number of parts of the rows")
    parser.add_argument("--out", default=None)
    a = parser.parse_args()
    check(a.reduced, a.arm, a.out, a.rows)


if __name__ == "__main__":
    main()
