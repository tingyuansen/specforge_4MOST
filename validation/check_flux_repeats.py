"""One star in two observations: the part of the flux residual that repeats, and the part of one observation.

Usage::

    python validation/check_flux_repeats.py RESIDUALS.npz [RESIDUALS.npz ...] [--limits 15.5 16.5 18]

``RESIDUALS.npz`` is ``fluxcal_residuals.npz`` of
``specforge flux-calibrate --residuals``: the residual of each
star against its Gaia XP spectrum at each sample of the three arms, after
the sensitivity of the exposure (from the other stars) and one gray value.

The residual of a star has two parts. One part is the same in two
observations of the star: the errors of its XP spectrum, a star that is not
constant, and every error of the reduction that the two observations
share. The other part belongs to one observation: the noise of the
spectrum, and the errors of its sky, its fiber, its flat field and the
sensitivity of its exposure that the other observation does not have. Two
observations of one star give both parts:

* the rms over the samples of the mean of the two residual curves: the part
  that repeats;
* the rms of half their difference: the part that does not repeat.

The pairs are in four groups: the same fiber in two exposures; another
fiber of the same spectrograph; another night; and the other spectrograph
(another fiber, slit, detector, flat field, sky model and sensitivity
function).

Limit. The part that repeats is not the error of the XP spectra. The two
spectrographs observe a star at the same place in the field, in the same
conditions, with the same method: an error of the reduction that depends
on these repeats also in the last group. The sky throughput of the fibers
at the field edge was such an error. ``check_photometry.py`` separates the
errors of the XP spectra from the errors that the observations share, with
photometry of a third instrument, and ``check_flux_trends.py`` shows the
residual against the position in the field and the conditions.

Output, for the stars brighter than each limit of ``--limits`` (Gaia G) and
each group: the number of pairs, the median correlation of the two curves,
the two parts (medians over the pairs), the same for the steps between the
arms (the scatter of the three arm means), and the median noise of one
curve from the errors of the spectrum and of the XP spectrum.
"""

import argparse

import numpy as np

GROUPS = ("same fiber", "other fiber", "other night", "other spectrograph")
MIN_SAMPLES = 60


def pair_group(a, b):
    """The group of two observations ``(spectrograph, night, fiber)`` of one star."""
    if a[0] != b[0]:
        return "other spectrograph"
    if a[1] != b[1]:
        return "other night"
    return "same fiber" if a[2] == b[2] else "other fiber"


def pair_parts(r1, r2, arm):
    """Return ``(correlation, repeat, change, repeat of the arm steps, change of the arm steps)`` or None.

    ``r1`` and ``r2`` are two residual curves (NaN: no value) and ``arm`` the
    arm of each sample. The gray value of each curve (its median over the
    common samples) is removed first.
    """
    ok = np.isfinite(r1) & np.isfinite(r2)
    if ok.sum() < MIN_SAMPLES:
        return None
    a, b = r1[ok] - np.median(r1[ok]), r2[ok] - np.median(r2[ok])
    mean, half = 0.5 * (a + b), 0.5 * (a - b)
    steps = [(np.mean(mean[arm[ok] == j]), np.mean(half[arm[ok] == j])) for j in np.unique(arm[ok])
             if (arm[ok] == j).sum() > 5]
    s = np.array(steps)
    return (float(np.corrcoef(a, b)[0, 1]), float(np.std(mean)), float(np.std(half)),
            float(np.std(s[:, 0])) if len(s) > 1 else np.nan, float(np.std(s[:, 1])) if len(s) > 1 else np.nan)


def summarize(residual, variance, arm, name, spectrograph, night, slit, pick):
    """Return ``{group: dict}`` of the pairs of observations of the stars ``pick`` (a mask)."""
    by_star = {}
    for i in np.nonzero(pick)[0]:
        by_star.setdefault(name[i], []).append(i)
    rows = {g: [] for g in GROUPS}
    for idx in by_star.values():
        for m, i in enumerate(idx):
            for j in idx[m + 1:]:
                parts = pair_parts(residual[i], residual[j], arm)
                if parts is None:
                    continue
                ok = np.isfinite(residual[i]) & np.isfinite(residual[j])
                noise = float(np.sqrt(np.nanmean(variance[i][ok])))
                rows[pair_group((spectrograph[i], night[i], slit[i]), (spectrograph[j], night[j], slit[j]))].append(
                    parts + (noise,))
    out = {}
    for group, values in rows.items():
        v = np.array(values, float).reshape(-1, 6)
        out[group] = dict(pairs=len(v)) if len(v) < 5 else dict(
            pairs=len(v), correlation=float(np.median(v[:, 0])), repeat=float(np.median(v[:, 1])),
            change=float(np.median(v[:, 2])), step_repeat=float(np.nanmedian(v[:, 3])),
            step_change=float(np.nanmedian(v[:, 4])), noise=float(np.median(v[:, 5])))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("residuals", nargs="+")
    parser.add_argument("--limits", nargs="*", type=float, default=[15.5, 16.5, 18.0])
    a = parser.parse_args()
    parts = [np.load(p, allow_pickle=False) for p in a.residuals]

    def column(key):
        return np.concatenate([p[key] for p in parts])

    residual, variance = column("residual").astype(float), column("variance").astype(float)
    arm = parts[0]["arm"]
    g = column("g").astype(float)
    for limit in a.limits:
        result = summarize(residual, variance, arm, column("name"), column("spectrograph"), column("night"),
                           column("slit"), g < limit)
        print(f"\nStars brighter than G = {limit:g}: two observations of one star (medians over the pairs)")
        print("| Pairs | Number | Correlation of the curves | Part that repeats | Part that does not | "
              "Arm steps: repeat, not | Noise of one curve |")
        print("|---|---|---|---|---|---|---|")
        for group in GROUPS:
            r = result[group]
            if "repeat" not in r:
                print(f"| {group} | {r['pairs']} | - | - | - | - | - |")
                continue
            print(f"| {group} | {r['pairs']} | {r['correlation']:+.2f} | {100 * r['repeat']:.1f}% | "
                  f"{100 * r['change']:.1f}% | {100 * r['step_repeat']:.1f}%, {100 * r['step_change']:.1f}% | "
                  f"{100 * r['noise']:.1f}% |")


if __name__ == "__main__":
    main()
