#!/usr/bin/env python3
import argparse
import cmath
import math
import subprocess

from validate_elastic import (ROOT, PROJECT, OUTPUT, DATA, FIGURES, PI, spec,
                              read_rows, write_rows, read_nodal_tecplot, contour_svg, line_svg,
                              summary_metrics, probe_rows)


BEAM_CASES = [
    spec("beam_coarse", "beam", "elastic_timoshenko_beam", "coarse.in", "beam_coarse", "coarse", 1.0 / 6.0),
    spec("beam_medium", "beam", "elastic_timoshenko_beam", "case.in", "beam_medium", "medium", 1.0 / 12.0),
    spec("beam_fine", "beam", "elastic_timoshenko_beam", "fine.in", "beam_fine", "fine", 1.0 / 24.0),
    spec("beam_mixed", "beam", "elastic_timoshenko_beam", "mixed.in", "beam_mixed", "mixed", 1.0 / 12.0),
]
THERMO_CASES = [
    spec("thermo_free", "thermo_free", "elastic_thermoelastic", "free_expansion.in", "thermo_free", "mixed"),
    spec("thermo_coarse", "thermo_cyl", "elastic_thermoelastic", "coarse.in", "thermo_cyl_coarse", "coarse", 0.125),
    spec("thermo_medium", "thermo_cyl", "elastic_thermoelastic", "case.in", "thermo_cyl_medium", "medium", 0.0625),
    spec("thermo_fine", "thermo_cyl", "elastic_thermoelastic", "fine.in", "thermo_cyl_fine", "fine", 0.03125),
]
DAMPED_CASES = [
    spec("damped_sub", "damped", "elastic_damped_harmonic", "sub.in", "damped_sub", "0.6"),
    spec("damped_res", "damped", "elastic_damped_harmonic", "case.in", "damped_res", "1.0"),
    spec("damped_super", "damped", "elastic_damped_harmonic", "super.in", "damped_super", "1.4"),
]
BRACKET_CASES = [
    spec("bracket_coarse", "bracket_static", "elastic_l_bracket", "coarse.in", "bracket_coarse", "coarse", 1.0 / 6.0),
    spec("bracket_medium", "bracket_static", "elastic_l_bracket", "case.in", "bracket_medium", "medium", 1.0 / 12.0),
    spec("bracket_fine", "bracket_static", "elastic_l_bracket", "fine.in", "bracket_fine", "fine", 1.0 / 24.0),
    spec("bracket_impact", "bracket_impact", "elastic_l_bracket", "impact.in", "bracket_impact", "medium", 1.0 / 12.0),
]
ALL_CASES = BEAM_CASES + THERMO_CASES + DAMPED_CASES + BRACKET_CASES


def plt_path(item):
    if item["family"] in ("damped", "bracket_impact"):
        rows = read_rows(item["directory"] / "results" / f"{item['stem']}_summary.csv")
        return item["directory"] / "results" / f"{item['stem']}_{len(rows) - 1}.plt"
    return item["directory"] / "results" / f"{item['stem']}.plt"


def timoshenko_exact(x, y):
    E, nu, L, H, P = 30.0e6, 0.3, 4.0, 1.0, -1000.0
    I = H ** 3 / 12.0
    c = 0.5 * H
    ux = -(P * y / (6.0 * E * I)) * ((6.0 * L - 3.0 * x) * x + (2.0 + nu) * (y * y - c * c))
    uy = (P / (6.0 * E * I)) * (3.0 * nu * y * y * (L - x) + (4.0 + 5.0 * nu) * H * H * x / 4.0 + (3.0 * L - x) * x * x)
    sxx = -P * (L - x) * y / I
    syy = 0.0
    sxy = (P / (2.0 * I)) * (c * c - y * y)
    return ux, uy, (sxx, syy, sxy)


def thermo_cylinder_exact(x, y):
    E, nu, alpha, dT, a, b = 200000.0, 0.25, 1.2e-5, 100.0, 1.0, 2.0
    r = math.hypot(x, y)
    ln_ba = math.log(b / a)
    ln_br = math.log(b / r)
    factor = E * alpha * dT / (2.0 * (1.0 - nu) * ln_ba)
    coeff = a * a / (b * b - a * a)
    srr = factor * (-ln_br - coeff * (1.0 - b * b / (r * r)) * ln_ba)
    stt = factor * (1.0 - ln_br - coeff * (1.0 + b * b / (r * r)) * ln_ba)
    c, s = x / r, y / r
    sxx = srr * c * c + stt * s * s
    syy = srr * s * s + stt * c * c
    sxy = (srr - stt) * s * c
    return srr, stt, (sxx, syy, sxy)


def damped_bar_exact(omega_f):
    E, nu, rho, L, F0 = 100.0, 0.25, 1.0, 2.0, 0.1
    alpha_m, beta_k = 0.6, 0.008
    lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
    mu = E / (2.0 * (1.0 + nu))
    M = lam + 2.0 * mu
    E_star = M * (1.0 + 1j * omega_f * beta_k)
    k_tilde = cmath.sqrt(rho * (omega_f ** 2 - 1j * omega_f * alpha_m) / E_star)
    u_hat = F0 * cmath.tan(k_tilde * L) / (E_star * k_tilde)
    return abs(u_hat), cmath.phase(u_hat)


def analyze_beam(failures):
    rows = []
    fine_result = None
    for item in BEAM_CASES:
        res = read_nodal_tecplot(plt_path(item))
        cells = read_rows(item["directory"] / "results" / f"{item['stem']}_cells.csv")
        geom = read_rows(item["directory"] / "results" / f"{item['stem']}_geometry.csv")
        residual, balance, _ = summary_metrics(item)
        tip = min(range(len(res["x"])), key=lambda n: (res["x"][n] - 4.0) ** 2 + res["y"][n] ** 2)
        tip_uy = res["u_y"][tip]
        exact_tip_uy = timoshenko_exact(4.0, 0.0)[1]
        tip_rel_err = abs(tip_uy - exact_tip_uy) / abs(exact_tip_uy)
        num, den = 0.0, 0.0
        for cell, g in zip(cells, geom):
            x, y = float(cell["x"]), float(cell["y"])
            if x < 0.5:
                continue  # exclude Saint-Venant clamped-end zone where exact Timoshenko warps
            exact_s = timoshenko_exact(x, y)[2]
            num_s = (float(cell["sigma_xx"]), float(cell["sigma_yy"]), float(cell["sigma_xy"]))
            area = float(g["area"])
            num += area * sum((a - b) ** 2 for a, b in zip(num_s, exact_s))
            den += area * sum(b ** 2 for b in exact_s)
        stress_l2 = math.sqrt(num / den)
        if balance > 1e-8 or residual > 1e-8:
            failures.append(f"{item['name']}: beam equilibrium/balance gate failed")
        rows.append({"case": item["name"], "family": "timoshenko_beam", "level": item["level"],
                     "metric_name": "tip_uy_and_stress_l2", "numerical": tip_uy, "reference": exact_tip_uy,
                     "relative_error": tip_rel_err, "secondary_error": stress_l2,
                     "observed_order": "", "residual_norm": residual, "force_balance": balance})
        if item["name"] == "beam_fine":
            fine_result = res
            if tip_rel_err > 0.02 or stress_l2 > 0.02:
                failures.append(f"beam_fine: Timoshenko accuracy gate failed ({tip_rel_err:.4g}, {stress_l2:.4g})")
    q4_rows = [r for r in rows if r["level"] in ("coarse", "medium", "fine")]
    for fine, coarse in zip(q4_rows[1:], q4_rows):
        fine["observed_order"] = math.log(coarse["secondary_error"] / fine["secondary_error"]) / math.log(2.0)
    if fine_result:
        exact_uy = [timoshenko_exact(x, y)[1] for x, y in zip(fine_result["x"], fine_result["y"])]
        contour_svg(FIGURES / "elastic_timoshenko_contour.svg", fine_result,
                    [("Median-dual FVM u_y", fine_result["u_y"], "u_y [m]", True),
                     ("Analytical Timoshenko u_y", exact_uy, "u_y [m]", True)],
                    "Timoshenko cantilever beam deflection (vertex-centered FVM)")
        line = sorted([(x, uy, timoshenko_exact(x, 0.0)[1]) for x, y, uy in
                       zip(fine_result["x"], fine_result["y"], fine_result["u_y"]) if abs(y) < 1e-9])
        line_svg(FIGURES / "elastic_timoshenko_line.svg", [
            {"points": [(x, u) for x, u, _ in line], "label": "Median-dual FVM", "color": "#2166ac"},
            {"points": [(x, ue) for x, _, ue in line], "label": "Timoshenko analytical", "color": "#b2182b", "dash": "6 3"},
        ], "Timoshenko beam centreline deflection", "x [m]", "u_y [m]")
    return rows


def analyze_thermo(failures):
    rows = []
    # Free uniform thermal expansion check
    free_item = THERMO_CASES[0]
    res = read_nodal_tecplot(plt_path(free_item))
    cells = read_rows(free_item["directory"] / "results" / "thermo_free_cells.csv")
    residual, balance, _ = summary_metrics(free_item)
    alpha_dT = 1.2e-5 * 100.0
    num, den = 0.0, 0.0
    for x, y, ux, uy, w in zip(res["x"], res["y"], res["u_x"], res["u_y"], res["dual_area"]):
        ex, ey = alpha_dT * x, alpha_dT * y
        num += w * ((ux - ex) ** 2 + (uy - ey) ** 2)
        den += w * (ex ** 2 + ey ** 2)
    free_l2 = math.sqrt(num / den)
    max_stress = max(max(abs(float(c["sigma_xx"])), abs(float(c["sigma_yy"])), abs(float(c["sigma_xy"]))) for c in cells)
    if free_l2 > 1e-10 or max_stress > 1e-8:
        failures.append(f"thermo_free: free thermal expansion failed (L2={free_l2:.3g}, max_sigma={max_stress:.3g})")
    rows.append({"case": "thermo_free", "family": "thermoelastic_free", "level": "mixed",
                 "metric_name": "free_expansion_l2_and_max_stress", "numerical": free_l2, "reference": 0.0,
                 "relative_error": free_l2, "secondary_error": max_stress,
                 "observed_order": "", "residual_norm": residual, "force_balance": 0.0})

    # Curved hollow cylinder steady thermal stress
    cyl_rows = []
    medium_profile = []
    for item in THERMO_CASES[1:]:
        cells = read_rows(item["directory"] / "results" / f"{item['stem']}_cells.csv")
        geom = read_rows(item["directory"] / "results" / f"{item['stem']}_geometry.csv")
        residual, _, _ = summary_metrics(item)
        num, den = 0.0, 0.0
        for cell, g in zip(cells, geom):
            x, y = float(cell["x"]), float(cell["y"])
            srr_e, stt_e, exact_s = thermo_cylinder_exact(x, y)
            num_s = (float(cell["sigma_xx"]), float(cell["sigma_yy"]), float(cell["sigma_xy"]))
            area = float(g["area"])
            num += area * sum((a - b) ** 2 for a, b in zip(num_s, exact_s))
            den += area * sum(b ** 2 for b in exact_s)
            if item["name"] == "thermo_medium" and abs(math.atan2(y, x) - 0.25 * PI) < 0.06:
                r = math.hypot(x, y)
                c, s = x / r, y / r
                srr_n = num_s[0] * c * c + num_s[1] * s * s + 2.0 * num_s[2] * c * s
                stt_n = num_s[0] * s * s + num_s[1] * c * c - 2.0 * num_s[2] * c * s
                medium_profile.append((r, srr_n, srr_e, stt_n, stt_e))
        stress_l2 = math.sqrt(num / den)
        row = {"case": item["name"], "family": "thermoelastic_cylinder", "level": item["level"],
               "metric_name": "full_thermal_stress_l2", "numerical": stress_l2, "reference": 0.0,
               "relative_error": stress_l2, "secondary_error": "",
               "observed_order": "", "residual_norm": residual, "force_balance": 0.0}
        cyl_rows.append(row)
        rows.append(row)
    for fine, coarse in zip(cyl_rows[1:], cyl_rows):
        fine["observed_order"] = math.log(coarse["relative_error"] / fine["relative_error"]) / math.log(2.0)
    if cyl_rows[-1]["relative_error"] > 0.01 or not 1.5 <= cyl_rows[-1]["observed_order"] <= 2.5:
        failures.append(f"thermo_cylinder: accuracy/order gate failed ({cyl_rows[-1]['relative_error']:.4g}, {cyl_rows[-1]['observed_order']:.3g})")
    medium_profile.sort()
    line_svg(FIGURES / "elastic_thermo_cylinder_profiles.svg", [
        {"points": [(r, sn) for r, sn, _, _, _ in medium_profile], "label": "FVM sigma_rr", "color": "#2166ac"},
        {"points": [(r, se) for r, _, se, _, _ in medium_profile], "label": "Exact sigma_rr", "color": "#2166ac", "dash": "6 3"},
        {"points": [(r, tn) for r, _, _, tn, _ in medium_profile], "label": "FVM sigma_tt", "color": "#b2182b"},
        {"points": [(r, te) for r, _, _, _, te in medium_profile], "label": "Exact sigma_tt", "color": "#b2182b", "dash": "6 3"},
    ], "Thermoelastic hollow cylinder radial & hoop stresses (FVM)", "radius r [m]", "stress [Pa]")
    return rows


def analyze_damped(failures):
    rows = []
    omega1 = math.sqrt(120.0) * PI / 4.0
    freq_series_num = []
    freq_series_exact = []
    res_history = []
    for item in DAMPED_CASES:
        ratio = float(item["level"])
        omega_f = ratio * omega1
        exact_amp, exact_phase = damped_bar_exact(omega_f)
        history = probe_rows(item)
        # Fit harmonic amplitude over final 2 drive periods
        period = 2.0 * PI / omega_f
        t_end = float(history[-1]["time"])
        tail = [(float(r["time"]), float(r["u_x"])) for r in history if float(r["time"]) >= t_end - 2.0 * period - 1e-9]
        # Least-squares sin/cos fit
        s_sin = sum(u * math.sin(omega_f * t) for t, u in tail)
        s_cos = sum(u * math.cos(omega_f * t) for t, u in tail)
        c_ss = sum(math.sin(omega_f * t) ** 2 for t, _ in tail)
        c_cc = sum(math.cos(omega_f * t) ** 2 for t, _ in tail)
        c_sc = sum(math.sin(omega_f * t) * math.cos(omega_f * t) for t, _ in tail)
        det = c_ss * c_cc - c_sc * c_sc
        a_sin = (c_cc * s_sin - c_sc * s_cos) / det
        a_cos = (c_ss * s_cos - c_sc * s_sin) / det
        num_amp = math.hypot(a_sin, a_cos)
        rel_err = abs(num_amp - exact_amp) / exact_amp
        if rel_err > 0.02:
            failures.append(f"{item['name']}: damped harmonic amplitude error {rel_err:.4g} > 2%")
        freq_series_num.append((ratio, num_amp))
        freq_series_exact.append((ratio, exact_amp))
        if item["name"] == "damped_res":
            res_history = [(float(r["time"]), float(r["u_x"])) for r in history]
        rows.append({"case": item["name"], "family": "damped_harmonic", "level": item["level"],
                     "metric_name": "steady_harmonic_amplitude", "numerical": num_amp, "reference": exact_amp,
                     "relative_error": rel_err, "secondary_error": exact_phase,
                     "observed_order": "", "residual_norm": "", "force_balance": ""})
    # Smooth analytical FRF curve for plot
    frf_curve = [(r, damped_bar_exact(r * omega1)[0]) for r in [0.4 + 0.02 * k for k in range(61)]]
    line_svg(FIGURES / "elastic_damped_frf.svg", [
        {"points": frf_curve, "label": "Exact damped FRF", "color": "#b2182b", "dash": "6 3"},
        {"points": freq_series_num, "markers": freq_series_num, "label": "FVM Newmark (3 freqs)", "color": "#2166ac"},
    ], "Rayleigh-damped bar frequency response (median-dual FVM)", "omega / omega_1", "tip amplitude |u_x| [m]")
    line_svg(FIGURES / "elastic_damped_resonance_history.svg", [
        {"points": res_history, "label": "FVM resonant response", "color": "#2166ac"},
    ], "Rayleigh-damped bar transient buildup to steady resonance", "time [s]", "tip u_x [m]")
    return rows


def analyze_bracket(failures):
    rows = []
    static_tips = {}
    fine_res = None
    for item in BRACKET_CASES[:3]:
        res = read_nodal_tecplot(plt_path(item))
        cells = read_rows(item["directory"] / "results" / f"{item['stem']}_cells.csv")
        residual, balance, _ = summary_metrics(item)
        tip = min(range(len(res["x"])), key=lambda n: (res["x"][n] - 2.0) ** 2 + res["y"][n] ** 2)
        tip_uy = res["u_y"][tip]
        max_vm = max(float(c["von_mises"]) for c in cells)
        static_tips[item["level"]] = tip_uy
        if balance > 1e-8 or residual > 1e-8:
            failures.append(f"{item['name']}: L-bracket static balance failed")
        rows.append({"case": item["name"], "family": "l_bracket_static", "level": item["level"],
                     "metric_name": "tip_uy_and_peak_von_mises", "numerical": tip_uy, "reference": max_vm,
                     "relative_error": "", "secondary_error": max_vm,
                     "observed_order": "", "residual_norm": residual, "force_balance": balance})
        if item["name"] == "bracket_fine":
            fine_res = res
    if not (abs(static_tips["fine"]) > abs(static_tips["medium"]) > abs(static_tips["coarse"])):
        failures.append("l_bracket: expected monotonic compliance increase under mesh refinement")
    if fine_res:
        contour_svg(FIGURES / "elastic_l_bracket_contour.svg", fine_res,
                    [("Displacement magnitude |u|", fine_res["displacement_magnitude"], "|u| [m]", False),
                     ("von Mises stress", fine_res["von_mises"], "sigma_vM [Pa]", False)],
                    "Non-convex L-shaped bracket static response (median-dual FVM)")
    # Transient impact check
    imp_item = BRACKET_CASES[3]
    hist = probe_rows(imp_item)
    points = [(float(r["time"]), float(r["u_y"])) for r in hist]
    peak_dyn = min(u for _, u in points)
    daf = peak_dyn / static_tips["medium"]
    if not (1.2 < daf < 2.1):
        failures.append(f"bracket_impact: unexpected dynamic amplification factor {daf:.4g}")
    rows.append({"case": "bracket_impact", "family": "l_bracket_dynamic", "level": "medium",
                 "metric_name": "peak_dynamic_tip_uy_and_DAF", "numerical": peak_dyn,
                 "reference": static_tips["medium"], "relative_error": daf, "secondary_error": "",
                 "observed_order": "", "residual_norm": "", "force_balance": ""})
    line_svg(FIGURES / "elastic_l_bracket_impact.svg", [
        {"points": points, "label": "Dynamic tip u_y(t)", "color": "#2166ac"},
        {"points": [(0.0, static_tips["medium"]), (points[-1][0], static_tips["medium"])],
         "label": "Static equilibrium u_y", "color": "#b2182b", "dash": "6 3"},
    ], "L-bracket damped dynamic impact response (median-dual FVM)", "time [s]", "tip u_y [m]")
    return rows


def main():
    parser = argparse.ArgumentParser(description="Run and analyze complex 2D median-dual FVM elasticity cases")
    parser.add_argument("--run", action="store_true", help="Generate meshes and run complex elasticity cases")
    args = parser.parse_args()
    if args.run:
        subprocess.run(["python3", str(ROOT / "generate_elastic_meshes.py")], cwd=PROJECT, check=True)
        for item in ALL_CASES:
            print(f"\n=== {item['name']} ===", flush=True)
            subprocess.run([str(PROJECT / "multiphysics"), str(item["input"])], cwd=PROJECT, check=True)
    failures = []
    rows = []
    rows.extend(analyze_beam(failures))
    rows.extend(analyze_thermo(failures))
    rows.extend(analyze_damped(failures))
    rows.extend(analyze_bracket(failures))
    write_rows(OUTPUT / "elastic_complex_metrics.csv",
               ("case", "family", "level", "metric_name", "numerical", "reference",
                "relative_error", "secondary_error", "observed_order", "residual_norm", "force_balance"), rows)
    if failures:
        for failure in failures:
            print(f"FAIL: {failure}")
        raise SystemExit(1)
    print(f"Complex elastic validation passed: {len(rows)} cases verified")


if __name__ == "__main__":
    main()
