"""Print the tables of ``docs/validation_4most.md`` from the files of the target measurements.

Usage::

    python validation/report_targets.py TARGETS.json [--velocities RV_SUMMARY.json]
        [--fluxcal FLUXCAL_SUMMARY.json ...] [--telluric TELLURIC.json ...] [--snr SNR_ETC.json]

``TARGETS.json`` comes from ``validation/measure_targets.py``, the velocity
summary from ``validation/measure_velocities.py summarize``, the flux
calibration summaries from ``specforge flux-calibrate``, the
telluric files from ``validation/measure_telluric_zero.py`` and the S/N file
from ``validation/measure_snr_etc.py predict``. The output
is Markdown: copy it into the validation report, so that no value is typed by
hand.
"""

import argparse
import json


def cell(v, digits=2, key="median"):
    """``median (16th to 84th percentile)`` of one distribution, or a dash."""
    if not v or not v.get("n"):
        return "-"
    return f"{v[key]:.{digits}f} ({v['p16']:.{digits}f} to {v['p84']:.{digits}f})"


def span(v, digits=2):
    return "-" if not v or not v.get("n") else f"{v['min']:.{digits}f} to {v['max']:.{digits}f}"


def table(title, header, rows):
    print(f"\n**{title}**\n")
    print("| " + " | ".join(header) + " |")
    print("|" + "---|" * len(header))
    for row in rows:
        print("| " + " | ".join(str(x) for x in row) + " |")


def targets(report):
    arms = sorted(report)
    s = {arm: report[arm]["summary"] for arm in arms}

    def fraction(arm, key):
        v = s[arm].get(key)
        return "-" if v is None else f"{100 * v:.0f}%"

    table("Sky residuals of the sky fibers (reduced chi^2; target 0.8 to 1.2)",
          ["Arm", "Exposures", "Photon and read noise only", "All exposures", "In 0.8 to 1.2",
           "With the model error (cross-validated)", "All exposures", "In 0.8 to 1.2"],
          [[arm, s[arm]["exposures"], cell(s[arm]["sky_chi2"]), span(s[arm]["sky_chi2"]),
            fraction(arm, "sky_chi2_in_0.8_1.2"), cell(s[arm]["sky_chi2_cv"]), span(s[arm]["sky_chi2_cv"]),
            fraction(arm, "sky_chi2_cv_in_0.8_1.2")] for arm in arms])
    table("Wavelength zero point (km/s; one pixel is the value of the last column)",
          ["Arm", "Exposures with a sky zero point", "Its error", "Comb drift of the calibration fibers",
           "Sky minus comb", "Applied zero point", "Its error", "Source", "km/s per pixel"],
          [[arm, s[arm]["sky_zero_kms"].get("n", 0), cell(s[arm]["sky_zero_err_kms"]), cell(s[arm]["comb_drift_kms"]),
            cell(s[arm]["sky_minus_comb_kms"]), cell(s[arm]["drift_applied_kms"]),
            cell(s[arm]["drift_applied_err_kms"]),
            ", ".join(f"{k}: {n}" for k, n in s[arm].get("drift_sources", {}).items()),
            cell(s[arm]["km_s_per_px"], 1).split(" ")[0]] for arm in arms])
    table("Zero point of the single fibers from their sky lines (pixels; target below 0.1 rms)",
          ["Arm", "Exposures", "Scatter of the sky fibers before their correction (robust rms)", "All exposures",
           "After the correction (with the noise of one measurement)", "All exposures",
           "Error of one measurement", "Intrinsic scatter (tau)", "End to end of the slit",
           "Center against the ends", "Comb drift, high end minus low end (km/s)"],
          [[arm, s[arm]["sky_shift_rms_px"].get("n", 0), cell(s[arm]["sky_shift_rms_px"], 3),
            span(s[arm]["sky_shift_rms_px"], 3), cell(s[arm].get("sky_shift_resid_px"), 3),
            span(s[arm].get("sky_shift_resid_px"), 3), cell(s[arm].get("sky_shift_err_px"), 3).split(" ")[0],
            cell(s[arm]["sky_shift_tau_px"], 3),
            cell(s[arm]["sky_shift_end_to_end_px"], 3), cell(s[arm]["sky_shift_center_px"], 3),
            cell(s[arm]["comb_high_minus_low_kms"])] for arm in arms])
    table("Target fibers with a valid spectrum (target above 97%)",
          ["Arm", "Planned target fibers", "Valid (no fatal flag)", "All exposures", "Exposures above 97%",
           "Without any flag", "All exposures", "Exposures above 97%", "Not converged (warning)", "Off target",
           "No spectrum", "Few pixels", "No wavelength", "Saturated"],
          [[arm, cell(s[arm].get("n_object"), 0).split(" ")[0], cell(s[arm]["valid_fraction"], 3),
            span(s[arm]["valid_fraction"], 3), fraction(arm, "valid_fraction_above_0.97"),
            cell(s[arm].get("clean_fraction"), 3), span(s[arm].get("clean_fraction"), 3),
            fraction(arm, "clean_fraction_above_0.97")]
           + [cell(s[arm].get(k), 0).split(" ")[0] for k in ("not_converged", "off_target", "no_spectrum",
                                                              "few_pixels", "no_wavelength", "saturated")]
           for arm in arms])
    bins = [k for k in s[arms[0]]["error_model_flux"] if k != "all"]
    table("Error model of the flux: robust sigma of the difference of two exposures over its error "
          "(target 0.8 to 1.25), per pair of spectra of a target",
          ["Arm"] + [f"S/N {k[4:].replace('_', ' to ')}: pairs, value" for k in bins] + ["All: pairs, value"],
          [[arm] + [f"{s[arm]['error_model_flux'][k].get('n', 0)}, {cell(s[arm]['error_model_flux'][k], 3)}"
                    for k in bins + ["all"]] for arm in arms])
    table("Other values", ["Arm", "Median S/N per pixel of the targets",
                           "Halo coefficient of the fibers within 5 pitches (fixed)",
                           "Fitted halo coefficient of the calibration block (far halo)",
                           "Noise floor of bright spectra (fraction of the flux), all exposures",
                           "Scatter of the sky throughput of the fibers against the lamp flat (fraction)",
                           "Scatter of the line-width term of the sky fibers (pixels^2)",
                           "Sky line error (fraction of the line)", "Sky continuum error (fraction)",
                           "Sky offset error (e- per pixel)", "Gradient of the sky continuum (fraction per degree)",
                           "Exposures with the gradient applied"],
          [[arm, cell(s[arm]["snr_median_targets"], 1), cell(s[arm].get("halo_near"), 4), cell(s[arm]["crosstalk"], 4),
            span(s[arm].get("noise_floor"), 4),
            cell(s[arm].get("sky_scale_tau"), 3), cell(s[arm].get("sky_width_tau_px2"), 3),
            cell(s[arm]["sky_line_err"], 3),
            cell(s[arm]["sky_cont_err"], 3), cell(s[arm].get("sky_add_err"), 2),
            cell(s[arm].get("sky_gradient"), 3), fraction(arm, "sky_gradient_applied_fraction")] for arm in arms])


def velocities(report):
    def repeat(entry, key):
        v = entry.get(key, {})
        if not v.get("pairs"):
            return "-"
        return (f"{v['pairs']}: {v['single_epoch_sigma']} (formal {v['median_formal_error']}; "
                f"normalized {v['normalized_sigma']})")

    differences = report.get("_arm_differences", {})
    report = {arm: e for arm, e in report.items() if not arm.startswith("_")}
    keys = sorted({k for e in report.values() for k in e if k.startswith("repeat_kms_snr_")},
                  key=lambda k: float(k.split("_")[3]))
    table("Velocity of one exposure from two consecutive exposures of a star (km/s): pairs, scatter of the "
          "difference over sqrt(2) (median formal error; robust sigma of the difference over its error)",
          ["Arm", "Velocities", "Stars"] + [f"S/N {k.split('_')[3]} to {k.split('_')[4]}" for k in keys]
          + ["Normalized, all"],
          [[arm, e["velocities"], e["stars"]] + [repeat(e, k) for k in keys]
           + ["-" if e.get("normalized_sigma_all") is None else f"{e['normalized_sigma_all']:.2f}"]
           for arm, e in report.items()])
    rows = []
    for arm, e in report.items():
        m = e.get("error_model")
        if m and m.get("scale") is not None:
            held_out = "-" if m.get("normalized_sigma_cv") is None else m["normalized_sigma_cv"]
            rows.append([arm, m["pairs"], m["scale"], m["floor_kms"], m["normalized_sigma"], held_out,
                         m.get("pairs_cv", "-")])
    if rows:
        table("Calibrated error model of one velocity: sqrt((scale x fit error)^2 + floor^2), plus the comb drift "
              "error (target for the normalized differences: 0.8 to 1.25)",
              ["Arm", "Pairs", "Scale", "Floor (km/s)", "Normalized, adopted values",
               "Normalized, values from the other nights", "Pairs in that test"], rows)
    rows = []
    for arm, e in report.items():
        g = e.get("gaia")
        if not g or not g.get("stars"):
            continue
        nights = "; ".join(f"{n}: {v['median_offset_kms']} ({v['stars']})"
                           for n, v in e.get("gaia_by_night", {}).items() if v.get("stars"))
        rows.append([arm, g["stars"], g["median_offset_kms"], g["offset_error_kms"], g["robust_scatter_kms"], nights])
    if rows:
        table("Zero point against Gaia (km/s; this work minus Gaia)",
              ["Arm", "Stars", "Median difference", "Its error", "Robust scatter", "Per night: median (stars)"], rows)
    rows = []
    for arm, e in report.items():
        groups = e.get("gaia_by_template")
        if not groups or not any(v.get("stars") for v in groups.values()):
            continue
        rows.append([arm] + [f"{v['median_offset_kms']} ± {v['offset_error_kms']} ({v['stars']})"
                             if v.get("stars") and v.get("offset_error_kms") is not None else f"- ({v.get('stars', 0)})"
                             for v in groups.values()])
        labels = list(groups)
    if rows:
        table("Zero point against Gaia for the stars of each template group (km/s; median, its error, stars)",
              ["Arm"] + labels, rows)
    rows = []
    for spec, pairs in differences.items():
        for pair, e in pairs.items():
            m = e.get("exposure_median_kms", {})
            rows.append([spec, pair.replace("-", " minus ").lower(), e["differences"], e["median_kms"],
                         e.get("median_error_kms"), e["exposures"], m.get("median", "-"), m.get("robust_sigma", "-"),
                         f"{m.get('min', '-')} to {m.get('max', '-')}", e.get("fiber_scatter_kms", "-"),
                         e.get("formal_kms", "-"), e.get("normalized_sigma", "-"), e.get("excess_kms", "-")])
    if rows:
        table("Velocity difference of two arms for the same star in the same exposure (km/s; both with S/N above 10)",
              ["Spectrograph", "Arms", "Differences", "Median", "Its error", "Exposures with 5 stars or more",
               "Median of the exposure medians", "Their robust scatter", "All exposures",
               "Scatter of the stars about the exposure median", "Median formal error", "Normalized", "Excess"], rows)


def fluxcal(report):
    rows = []
    for spec, e in report.items():
        for label in ("all", "g_below_15.5", "g_below_15.5_snr_above_20"):
            v = e.get(label, {})
            if not v.get("rms", {}).get("n"):
                continue
            rows.append([spec, label.replace("_", " "), v["rms"]["n"], cell(v["rms"], 3), cell(v["noise"], 3),
                         cell(v["excess"], 3), f"{100 * v['rms']['fraction_below_0_05']:.0f}%",
                         f"{100 * v['excess']['fraction_below_0_05']:.0f}%", v["color"].get("robust_sigma")])
    table("Relative flux calibration of single stars against their Gaia XP spectra, 4000 to 9000 A "
          "(rms of the logarithm of the flux ratio; target below 0.05)",
          ["Spectrograph", "Stars", "Spectra", "Rms", "Part from the noise of the two spectra", "Excess",
           "Rms below 0.05", "Excess below 0.05", "Scatter of the color term"], rows)


def telluric(reports):
    rows = []
    for report in reports:
        for key, e in report.items():
            if not e.get("spectra"):
                continue
            x = e.get("exposures", {})
            rows.append([key.split(" ")[0], key.split(" ")[1], e["spectra"], e["median_kms"], e["median_error_kms"],
                         e["robust_scatter_kms"], e["median_formal_error_kms"], e.get("median_resolving_power", "-"),
                         x.get("n", "-"), x.get("median_kms", "-"), x.get("robust_scatter_kms", "-"),
                         f"{x.get('min_kms', '-')} to {x.get('max_kms', '-')}"])
    table("Zero point of the starlight from the atmospheric bands in the spectra of bright stars (km/s; a positive "
          "value means that the wavelengths are too red)",
          ["Arm", "Band", "Spectra", "Median", "Its error", "Robust scatter", "Median formal error",
           "Fitted resolving power", "Exposures with 5 spectra or more", "Median of the exposure medians",
           "Their robust scatter", "All exposures"], rows)


def snr(report):
    arms = [arm for arm in sorted(report) if not arm.startswith("_")]
    bins = [k for k in report[arms[0]] if k.startswith("snr_")] if arms else []

    def exposures(e, key):
        x = e.get("exposures")
        return "-" if not x else x[key]

    def inside(e):
        x = e.get("exposures")
        return "-" if not x else f"{100 * x['fraction_in_0_8_1_2']:.0f}%"

    table("S/N per pixel of single stars over the S/N of the exposure time calculator for the same star and "
          "conditions (target 0.8 to 1.2)",
          ["Arm", "Stars with S/N above 3", "Ratio, median (16th to 84th percentile)"]
          + [f"S/N {k[4:].replace('_', ' to ')}: stars, ratio" for k in bins]
          + ["Counts of the star, measured over calculator", "Counts of the sky, measured over calculator",
             "Exposures with 10 stars or more", "Median of the exposure medians", "All exposures",
             "Exposures in 0.8 to 1.2"],
          [[arm, report[arm]["stars"].get("n", 0), cell(report[arm]["stars"])]
           + [f"{report[arm][k].get('n', 0)}, {cell(report[arm][k])}" for k in bins]
           + [cell(report[arm]["target_counts"]), cell(report[arm]["sky_counts"]), exposures(report[arm], "n"),
              exposures(report[arm], "median"),
              f"{exposures(report[arm], 'min')} to {exposures(report[arm], 'max')}",
              inside(report[arm])]
           for arm in arms])
    seeing = [k for k in report[arms[0]] if k.startswith("seeing_")] if arms else []
    if seeing:
        def label(key):
            lo, hi = key[7:].split("_")
            return f"above {lo} arcsec" if hi == "inf" else f"{lo} to {hi} arcsec"

        def guide(key):
            values = [report[arm][key].get("guide_fwhm") for arm in arms if report[arm][key].get("guide_fwhm")]
            return f"{min(values):.2f} to {max(values):.2f}" if values else "-"

        table("Counts of the stars, measured over calculator, in bins of the seeing of the site monitor (stars with "
              "S/N above 10; median, stars)",
              ["Arm"] + [label(k) for k in seeing],
              [[arm] + [f"{report[arm][k]['median']:.2f} ({report[arm][k]['n']})" if report[arm][k].get("n") else "-"
                        for k in seeing] for arm in arms]
              + [["Image size of the guide star (arcsec)"] + [guide(k) for k in seeing]])
    colors = [k for k in report[arms[0]] if k.startswith("color_")] if arms else []
    if colors:
        def color_label(key):
            lo, hi = key[6:].split("_")
            return f"BP - RP above {lo}" if hi == "inf" else f"{lo} to {hi}"

        table("Counts of the stars, measured over calculator, in bins of the Gaia color BP - RP (stars with S/N "
              "above 10; median, stars)",
              ["Arm"] + [color_label(k) for k in colors],
              [[arm] + [f"{report[arm][k]['median']:.2f} ({report[arm][k]['n']})" if report[arm][k].get("n") else "-"
                        for k in colors] for arm in arms])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("targets")
    parser.add_argument("--velocities")
    parser.add_argument("--fluxcal", nargs="*", default=[])
    parser.add_argument("--telluric", nargs="*", default=[])
    parser.add_argument("--snr")
    a = parser.parse_args()
    with open(a.targets) as handle:
        targets(json.load(handle))
    if a.velocities:
        with open(a.velocities) as handle:
            velocities(json.load(handle))
    for name in a.fluxcal:
        print(f"\nFlux calibration test: {name}")
        with open(name) as handle:
            fluxcal(json.load(handle))
    if a.snr:
        with open(a.snr) as handle:
            snr(json.load(handle))
    if a.telluric:
        reports = []
        for name in a.telluric:
            with open(name) as handle:
                reports.append(json.load(handle))
        telluric(reports)


if __name__ == "__main__":
    main()
