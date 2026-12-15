#!/usr/bin/env python3
import argparse
import math
import subprocess

from validate_acoustic import (ROOT, PROJECT, OUTPUT, DATA, FIGURES, PI,
                               case, read_rows, write_rows, result_path, read_nodal_tecplot,
                               probe_rows, line_svg, contour_svg)


IMPEDANCE_CASES = [
    case("impedance_high_z", "acoustic_impedance_duct", "case.in", "impedance_high_z", "impedance", "Z=3"),
    case("impedance_low_z", "acoustic_impedance_duct", "low_z.in", "impedance_low_z", "impedance", "Z=0.5"),
]
TWO_MEDIUM_CASES = [
    case("two_medium", "acoustic_two_medium", "case.in", "two_medium", "two_medium", "Z1=1_Z2=3"),
]
PISTON_CASES = [
    case("piston_coarse", "acoustic_vibrating_piston", "coarse.in", "piston_coarse", "piston", "coarse", 0.1),
    case("piston_medium", "acoustic_vibrating_piston", "case.in", "piston_medium", "piston", "medium", 0.05),
    case("piston_fine", "acoustic_vibrating_piston", "fine.in", "piston_fine", "piston", "fine", 0.025),
]
RADIATION_CASES = [
    case("radiation_stationary", "acoustic_cylinder_radiation", "stationary.in", "radiation_stationary", "radiation", "M=0"),
    case("radiation_convected", "acoustic_cylinder_radiation", "case.in", "radiation_convected", "radiation", "M=0.3"),
]
ALL_CASES = IMPEDANCE_CASES + TWO_MEDIUM_CASES + PISTON_CASES + RADIATION_CASES


def analyze_impedance(failures):
    rows = []
    series = []
    for spec, z_val, color in zip(IMPEDANCE_CASES, (3.0, 0.5), ("#2166ac", "#b2182b")):
        history = [(float(r["time"]), float(r["p"])) for r in probe_rows(spec)]
        # Incident pulse passes x=3.2 at t=2.2 (window [1.7, 2.6]); reflected pulse returns at t=3.8 (window [3.2, 4.0])
        inc_peak = max((p for t, p in history if 1.7 <= t <= 2.6), key=abs)
        ref_peak = max((p for t, p in history if t >= 3.2), key=abs)
        r_num = ref_peak / inc_peak
        r_exact = (z_val - 1.0) / (z_val + 1.0)
        err = abs(r_num - r_exact)
        if err > 0.025:
            failures.append(f"{spec['name']}: impedance reflection {r_num:.4g} vs exact {r_exact:.4g}")
        rows.append({"case": spec["name"], "family": "impedance_duct", "level": spec["level"],
                     "metric_name": "signed_reflection_coeff", "numerical": r_num, "reference": r_exact,
                     "relative_error": abs(err / r_exact), "secondary_error": err, "observed_order": ""})
        series.append({"points": history, "label": f"Z={z_val} (R={r_num:+.3f}, exact {r_exact:+.3f})", "color": color})
    line_svg(FIGURES / "acoustic_impedance_history.svg", series,
             "Finite-impedance duct reflection (median-dual FVM, probe x=3.2)", "time", "pressure p'")
    return rows


def analyze_two_medium(failures):
    spec = TWO_MEDIUM_CASES[0]
    probes = read_rows(spec["directory"] / "results" / "two_medium_probes.csv")
    p0 = [(float(r["time"]), float(r["p"])) for r in probes if int(r["probe"]) == 0]  # x=1.2
    p1 = [(float(r["time"]), float(r["p"])) for r in probes if int(r["probe"]) == 1]  # x=3.0
    # Incident at x=1.2 arrives at t=0.2; reflected arrives at t=1.8 (1.0 -> 2.0 -> 1.2 = 1.8)
    inc = max((p for t, p in p0 if 0.05 <= t <= 0.6), key=abs)
    ref = max((p for t, p in p0 if 1.3 <= t <= 2.2), key=abs)
    # Transmitted at x=3.0 arrives at t = 1.0/1.0 + 1.0/1.5 = 1.6667
    trans = max((p for t, p in p1 if 1.2 <= t <= 2.1), key=abs)
    t_trans_peak = max(((t, p) for t, p in p1 if 1.2 <= t <= 2.1), key=lambda pair: abs(pair[1]))[0]
    r_num, t_num = ref / inc, trans / inc
    r_exact, t_exact = 0.5, 1.5
    t_arrival_exact = 1.0 / 1.0 + 1.0 / 1.5
    if abs(r_num - r_exact) > 0.03 or abs(t_num - t_exact) > 0.05 or abs(t_trans_peak - t_arrival_exact) > 0.04:
        failures.append(f"two_medium: R={r_num:.4g} (exact 0.5), T={t_num:.4g} (exact 1.5), t_arr={t_trans_peak:.4g}")
    line_svg(FIGURES / "acoustic_two_medium_history.svg", [
        {"points": p0, "label": f"Medium 1 x=1.2 (R={r_num:.3f}, exact 0.5)", "color": "#2166ac"},
        {"points": p1, "label": f"Medium 2 x=3.0 (T={t_num:.3f}, exact 1.5)", "color": "#b2182b"},
    ], "Two-medium Fresnel reflection & transmission (median-dual FVM)", "time", "pressure p'")
    return [
        {"case": "two_medium_reflection", "family": "two_medium", "level": "Z1=1_Z2=3",
         "metric_name": "fresnel_R", "numerical": r_num, "reference": r_exact,
         "relative_error": abs(r_num - r_exact) / r_exact, "secondary_error": abs(r_num - r_exact), "observed_order": ""},
        {"case": "two_medium_transmission", "family": "two_medium", "level": "Z1=1_Z2=3",
         "metric_name": "fresnel_T_and_arrival", "numerical": t_num, "reference": t_exact,
         "relative_error": abs(t_num - t_exact) / t_exact, "secondary_error": abs(t_trans_peak - t_arrival_exact), "observed_order": ""},
    ]


def analyze_piston(failures):
    rows = []
    fine_res = None
    omega = 2.0 * PI
    # Exact travelling wave for a_n(t) = omega * cos(omega t): p'(x,t) = sin(omega (t - x/c))
    for spec in PISTON_CASES:
        res = read_nodal_tecplot(result_path(spec))
        t = res["time"]
        exact = [math.sin(omega * (t - x)) for x in res["x"]]
        num = sum(w * (p - pe) ** 2 for w, p, pe in zip(res["dual_area"], res["p"], exact))
        den = sum(w * pe ** 2 for w, pe in zip(res["dual_area"], exact))
        l2 = math.sqrt(num / den)
        linf = max(abs(p - pe) for p, pe in zip(res["p"], exact))
        rows.append({"case": spec["name"], "family": "vibrating_piston", "level": spec["level"],
                     "metric_name": "travelling_wave_l2", "numerical": l2, "reference": 0.0,
                     "relative_error": l2, "secondary_error": linf, "observed_order": ""})
        if spec["name"] == "piston_fine":
            fine_res = (res, exact)
    for fine, coarse in zip(rows[1:], rows):
        fine["observed_order"] = math.log(coarse["relative_error"] / fine["relative_error"]) / math.log(2.0)
    if rows[-1]["relative_error"] > 0.02 or not 1.5 <= rows[-1]["observed_order"] <= 2.5:
        failures.append(f"piston: accuracy/order failed ({rows[-1]['relative_error']:.4g}, {rows[-1]['observed_order']:.3g})")
    if fine_res:
        res, exact = fine_res
        line = sorted([(x, p, pe) for x, y, p, pe in zip(res["x"], res["y"], res["p"], exact) if abs(y - 0.25) < 1e-9])
        line_svg(FIGURES / "acoustic_piston_line.svg", [
            {"points": [(x, p) for x, p, _ in line], "label": "Median-dual FVM", "color": "#2166ac"},
            {"points": [(x, pe) for x, _, pe in line], "label": "Analytical travelling wave", "color": "#b2182b", "dash": "6 3"},
        ], "Vibrating piston-driven duct at t = 5.5 (median-dual FVM)", "x", "pressure p'")
    return rows


def analyze_radiation(failures):
    rows = []
    # Stationary cylindrical spreading: p_rms(r1)/p_rms(r2) ~ sqrt(r2/r1)
    stat_spec = RADIATION_CASES[0]
    probes_s = read_rows(stat_spec["directory"] / "results" / "radiation_stationary_probes.csv")

    def rms_for(rows_list, pid, t_start=4.0):
        vals = [float(r["p"]) for r in rows_list if int(r["probe"]) == pid and float(r["time"]) >= t_start]
        return math.sqrt(sum(v * v for v in vals) / len(vals))

    rms_r1 = rms_for(probes_s, 0)  # (1,0)
    rms_r2 = rms_for(probes_s, 1)  # (2,0)
    rms_r3 = rms_for(probes_s, 2)  # (3,0)
    rms_y1 = rms_for(probes_s, 5)  # (0,1)
    ratio_12 = rms_r1 / rms_r2
    ratio_13 = rms_r1 / rms_r3
    # Asymptotic cylindrical 1/sqrt(r) gives sqrt(2)=1.4142, sqrt(3)=1.7321
    iso_err = abs(rms_r1 - rms_y1) / rms_r1
    if abs(ratio_12 - math.sqrt(2.0)) / math.sqrt(2.0) > 0.08 or iso_err > 0.05:
        failures.append(f"radiation_stationary: spreading {ratio_12:.4g} or isotropy {iso_err:.4g} failed")
    rows.append({"case": "radiation_stationary", "family": "cylinder_radiation", "level": "M=0",
                 "metric_name": "spreading_ratio_r1_r2", "numerical": ratio_12, "reference": math.sqrt(2.0),
                 "relative_error": abs(ratio_12 - math.sqrt(2.0)) / math.sqrt(2.0),
                 "secondary_error": iso_err, "observed_order": ""})

    # Convected Doppler shift along x-axis: upstream lambda = 0.7, downstream lambda = 1.3
    conv_spec = RADIATION_CASES[1]
    res_c = read_nodal_tecplot(result_path(conv_spec))
    centerline = sorted([(x, p) for x, y, p in zip(res_c["x"], res_c["y"], res_c["p"]) if abs(y) < 1e-9])

    def mean_wavelength(pts):
        zeros = []
        for (x0, p0), (x1, p1) in zip(pts, pts[1:]):
            if p0 == 0.0:
                zeros.append(x0)
            elif p0 * p1 < 0.0:
                zeros.append(x0 - p0 * (x1 - x0) / (p1 - p0))
        if len(zeros) < 3:
            return math.nan
        half_waves = [b - a for a, b in zip(zeros, zeros[1:])]
        return 2.0 * sum(half_waves) / len(half_waves)

    lam_up = mean_wavelength([(x, p) for x, p in centerline if -3.5 <= x <= -0.5])
    lam_down = mean_wavelength([(x, p) for x, p in centerline if 0.5 <= x <= 3.5])
    ratio_num = lam_down / lam_up
    ratio_exact = 1.3 / 0.7
    if abs(lam_up - 0.7) / 0.7 > 0.06 or abs(lam_down - 1.3) / 1.3 > 0.06:
        failures.append(f"radiation_convected: Doppler wavelengths up={lam_up:.4g} (0.7), down={lam_down:.4g} (1.3)")
    rows.append({"case": "radiation_convected", "family": "cylinder_radiation", "level": "M=0.3",
                 "metric_name": "doppler_wavelength_ratio", "numerical": ratio_num, "reference": ratio_exact,
                 "relative_error": abs(ratio_num - ratio_exact) / ratio_exact,
                 "secondary_error": max(abs(lam_up - 0.7) / 0.7, abs(lam_down - 1.3) / 1.3), "observed_order": ""})
    res_s = read_nodal_tecplot(result_path(stat_spec))
    contour_svg(FIGURES / "acoustic_radiation_contour.svg", res_c, res_s["p"],
                "2D monopole radiation: Convected M=0.3 (left) vs Stationary M=0 (right)",
                left_label="Convected M = 0.3", right_label="Stationary M = 0.0")
    line_svg(FIGURES / "acoustic_radiation_doppler.svg", [
        {"points": centerline, "label": f"M=0.3 (lam_up={lam_up:.3f}, lam_down={lam_down:.3f})", "color": "#2166ac"},
        {"points": sorted([(x, p) for x, y, p in zip(res_s["x"], res_s["y"], res_s["p"]) if abs(y) < 1e-9]),
         "label": "M=0.0 (lam=1.000)", "color": "#b2182b", "dash": "6 3"},
    ], "2D monopole centreline Doppler wavelength asymmetry (median-dual FVM)", "x", "pressure p'")
    return rows


def main():
    parser = argparse.ArgumentParser(description="Run and analyze complex 2D median-dual FVM acoustic cases")
    parser.add_argument("--run", action="store_true", help="Generate meshes and run complex acoustic cases")
    args = parser.parse_args()
    if args.run:
        subprocess.run(["python3", str(ROOT / "generate_acoustic_meshes.py")], cwd=PROJECT, check=True)
        for spec in ALL_CASES:
            print(f"\n=== {spec['name']} ===", flush=True)
            subprocess.run([str(PROJECT / "multiphysics"), str(spec["input"])], cwd=PROJECT, check=True)
    failures = []
    rows = []
    rows.extend(analyze_impedance(failures))
    rows.extend(analyze_two_medium(failures))
    rows.extend(analyze_piston(failures))
    rows.extend(analyze_radiation(failures))
    write_rows(OUTPUT / "acoustic_complex_metrics.csv",
               ("case", "family", "level", "metric_name", "numerical", "reference",
                "relative_error", "secondary_error", "observed_order"), rows)
    if failures:
        for failure in failures:
            print(f"FAIL: {failure}")
        raise SystemExit(1)
    print(f"Complex acoustic validation passed: {len(rows)} metrics verified")


if __name__ == "__main__":
    main()
