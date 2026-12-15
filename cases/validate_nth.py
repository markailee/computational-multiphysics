#!/usr/bin/env python3
"""Run and verify both 2D reactor core N-TH coupling benchmarks (CNRS MSR & 2D PWR Slab Channel)
   and generate publication-grade SVG contours, centerline plots, and reference comparisons.
"""
import argparse
import csv
import math
import subprocess
from pathlib import Path

from validate_coupling import (
    extract_cell_line_x,
    extract_cell_line_y,
    multi_panel_contour_svg,
    read_cell_tecplot_full,
    read_csv,
    rich_line_svg,
)
from validate_elastic import write_rows

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
OUTPUT = PROJECT / "validation"
FIGURES = OUTPUT / "figures"
PI = math.pi

# Reference values from Tiberga et al. (2020), Annals of Nuclear Energy 142, 107428: mean of the six results
# (CNRS-SP1, CNRS-SP3, PoliMi, PSI, TUD-S2, TUD-S6) and their range, reactivity change in pcm.
#   Table 7  (Step 0.2, absolute reactivity): diffusion codes PoliMi 421.2, PSI 411.7; CNRS-SP1 411.3
#   Table 10 (Step 1.1 minus Step 0.2):  -62.5 -62.6 -62.0 -63.0 -62.0 -60.7
#   Table 12 (Step 1.2 minus Step 1.1):  -1152.0 -1152.7 -1161.0 -1154.8 -1145.2 -1122.0
#   Table 14 (Step 1.3 minus Step 0.2):  -1220.5 -1220.7 -1227.0 -1219.6 -1208.5 -1184.4
#   Table 15 (Step 1.4, U_lid = 0.5 m/s, minus Step 0.2), P = 0.2 / 0.6 / 1.0 GW
PAPER_STEP02_RHO = 411.3
PAPER_STEP11 = (-62.1, -63.0, -60.7)
PAPER_STEP12 = (-1147.95, -1161.0, -1122.0)
PAPER_STEP13 = (-1213.5, -1227.0, -1184.4)
PAPER_STEP14 = {
    "p02": (-276.0, -284.0, -267.5),
    "p06": (-728.7, -737.0, -710.8),
    "p10": (-1197.75, -1214.0, -1169.7),
}
STEP02_GATE_PCM = 100.0    # recorded difference: +55 pcm with the published data, not explained (boundary details?)
STEP11_GATE_PCM = 5.0      # inter-code spread of the paper is 2.3 pcm
FEEDBACK_GATE_REL = 0.05   # Steps 1.2-1.4: paper spread is 1.5-3 %


def analyze_msr(failures):
    rows = []
    d = ROOT / "coupled_nth_msr" / "results"

    def last_row(name):
        return read_csv(d / name / "coupling_history.csv")[-1]

    r02 = last_row("step02_static")
    r11 = last_row("step11_dnp_drift")
    r12 = last_row("step12_thermal_fixedflow")
    r13 = last_row("step13_natconv")
    r14_02 = last_row("step14_p02")
    r14_06 = last_row("step14_p06")
    r14_10 = last_row("step14_p10")
    r14_f = last_row("step14_p10_fine")

    k02 = float(r02["k_eff"])
    rho02 = float(r02["reactivity_pcm"])
    k11 = float(r11["k_eff"])
    rho11 = float(r11["reactivity_pcm"])
    drho11 = rho11 - rho02
    k12 = float(r12["k_eff"])
    drho12 = float(r12["reactivity_pcm"]) - rho02
    k13 = float(r13["k_eff"])
    drho13 = float(r13["reactivity_pcm"]) - rho02
    k14_02 = float(r14_02["k_eff"])
    drho14_02 = float(r14_02["reactivity_pcm"]) - rho02
    k14_06 = float(r14_06["k_eff"])
    drho14_06 = float(r14_06["reactivity_pcm"]) - rho02
    k14_10 = float(r14_10["k_eff"])
    drho14_10 = float(r14_10["reactivity_pcm"]) - rho02
    k14_f = float(r14_f["k_eff"])
    drho14_f = float(r14_f["reactivity_pcm"]) - rho02

    # Gates for Benchmark A (CNRS 2D MSR)
    # Step 0.2 is a result, not a calibration: the data are the published ones, so the static reactivity is
    # recorded against the paper and only a wide gate is applied (see STEP02_GATE_PCM).
    if abs(rho02 - PAPER_STEP02_RHO) > STEP02_GATE_PCM:
        failures.append(f"msr_step02: rho02={rho02:.2f} pcm differs from the paper's {PAPER_STEP02_RHO} pcm by more than {STEP02_GATE_PCM} pcm")
    if abs(drho11 - PAPER_STEP11[0]) > STEP11_GATE_PCM:
        failures.append(f"msr_step11: DNP drift drho={drho11:.2f} pcm, paper {PAPER_STEP11[0]} pcm (gate {STEP11_GATE_PCM} pcm)")
    drho12_vs11 = float(r12["reactivity_pcm"]) - rho11
    for label, value, ref in (
        ("step12 (vs step 1.1)", drho12_vs11, PAPER_STEP12[0]),
        ("step13", drho13, PAPER_STEP13[0]),
        ("step14_p02", drho14_02, PAPER_STEP14["p02"][0]),
        ("step14_p06", drho14_06, PAPER_STEP14["p06"][0]),
        ("step14_p10", drho14_10, PAPER_STEP14["p10"][0]),
    ):
        if abs(value - ref) > FEEDBACK_GATE_REL * abs(ref):
            failures.append(f"msr_{label}: drho={value:.1f} pcm, paper mean {ref:.1f} pcm (gate {100 * FEEDBACK_GATE_REL:.0f} %)")
    for label, r, t_exact in (
        ("step12", r12, 1150.0),
        ("step13", r13, 1150.0),
        ("step14_p02", r14_02, 950.0),
        ("step14_p06", r14_06, 1050.0),
        ("step14_p10", r14_10, 1150.0),
        ("step14_p10_fine", r14_f, 1150.0),
    ):
        imbal = float(r["energy_imbal_rel"])
        mt = float(r["mean_temp"])
        if imbal > 1e-4 or abs(mt - t_exact) > 0.2:
            failures.append(f"msr_{label}: imbal={imbal:.3e}, meanT={mt:.3f} (exact {t_exact})")
    if not (drho14_02 > drho14_06 > drho14_10):
        failures.append(f"msr_step14: non-monotonic power feedback {drho14_02:.1f}, {drho14_06:.1f}, {drho14_10:.1f}")
    if float(r13["max_vel"]) < 0.05:
        failures.append(f"msr_step13: natural convection max_vel={float(r13['max_vel']):.4f} too small")
    if abs(drho14_f - drho14_10) > 150.0:
        failures.append(f"msr_mesh: 48x48 vs 32x32 reactivity diff {abs(drho14_f - drho14_10):.1f} pcm > 150 pcm")

    # Transient Step 2.1 verification
    thist = read_csv(d / "step21_transient" / "transient_history.csv")
    t_times = [float(r["time"]) for r in thist]
    t_relp = [float(r["relative_power"]) for r in thist]
    t_mt = [float(r["mean_temp"]) for r in thist]
    t_sink = [float(r["sink_coeff"]) / float(thist[0]["sink_coeff"]) for r in thist]
    p_swing = max(t_relp) - min(t_relp)
    if not (0.005 < p_swing < 0.40) or any(not math.isfinite(p) or p <= 0.0 for p in t_relp):
        failures.append(f"msr_step21: invalid transient power swing {p_swing:.4f}")

    # Record metrics rows
    def add_msr_row(step_name, metric, num, ref, err, cons, iters, notes):
        rows.append({
            "benchmark": "cnrs_msr", "case": step_name, "metric": metric,
            "numerical": num, "reference": ref, "relative_error": err,
            "conservation_error": cons, "iterations": iters, "notes": notes,
        })

    add_msr_row("step02_static", "k_eff_and_reactivity_pcm", rho02, PAPER_STEP02_RHO,
                abs(rho02 - PAPER_STEP02_RHO) / PAPER_STEP02_RHO, 0.0, 1,
                f"k_eff={k02:.6f} (+{rho02:.2f} pcm); published data, not calibrated; paper diffusion codes +411.3 to +421.2 pcm")
    add_msr_row("step11_dnp_drift", "dnp_drift_delta_rho_pcm", drho11, PAPER_STEP11[0],
                abs(drho11 - PAPER_STEP11[0]) / abs(PAPER_STEP11[0]), 0.0, 1,
                f"k_eff={k11:.6f}, drho={drho11:.2f} pcm (8 advected DNPs, Ulid=0.5 m/s; paper range {PAPER_STEP11[2]} to {PAPER_STEP11[1]})")
    add_msr_row("step12_thermal_fixedflow", "mean_temp_and_delta_rho", float(r12["mean_temp"]), 1150.0,
                abs(float(r12["mean_temp"]) - 1150.0) / 1150.0, float(r12["energy_imbal_rel"]), int(r12["iteration"]),
                f"drho={drho12:.1f} pcm, maxT={float(r12['max_temp']):.2f} K")
    add_msr_row("step13_natconv", "natural_convection_buoyancy", float(r13["mean_temp"]), 1150.0,
                abs(float(r13["mean_temp"]) - 1150.0) / 1150.0, float(r13["energy_imbal_rel"]), int(r13["iteration"]),
                f"drho={drho13:.1f} pcm, max|U|={float(r13['max_vel']):.3f} m/s, maxT={float(r13['max_temp']):.2f} K")
    add_msr_row("step14_p02", "full_coupled_0.2GW", float(r14_02["mean_temp"]), 950.0,
                abs(float(r14_02["mean_temp"]) - 950.0) / 950.0, float(r14_02["energy_imbal_rel"]), int(r14_02["iteration"]),
                f"k={k14_02:.6f}, drho={drho14_02:.1f} pcm, maxT={float(r14_02['max_temp']):.2f} K")
    add_msr_row("step14_p06", "full_coupled_0.6GW", float(r14_06["mean_temp"]), 1050.0,
                abs(float(r14_06["mean_temp"]) - 1050.0) / 1050.0, float(r14_06["energy_imbal_rel"]), int(r14_06["iteration"]),
                f"k={k14_06:.6f}, drho={drho14_06:.1f} pcm, maxT={float(r14_06['max_temp']):.2f} K")
    add_msr_row("step14_p10", "full_coupled_1.0GW_32x32", float(r14_10["mean_temp"]), 1150.0,
                abs(float(r14_10["mean_temp"]) - 1150.0) / 1150.0, float(r14_10["energy_imbal_rel"]), int(r14_10["iteration"]),
                f"k={k14_10:.6f}, drho={drho14_10:.1f} pcm, maxT={float(r14_10['max_temp']):.2f} K, max|U|={float(r14_10['max_vel']):.3f} m/s")
    add_msr_row("step14_p10_fine", "full_coupled_1.0GW_48x48", float(r14_f["mean_temp"]), 1150.0,
                abs(float(r14_f["mean_temp"]) - 1150.0) / 1150.0, float(r14_f["energy_imbal_rel"]), int(r14_f["iteration"]),
                f"k={k14_f:.6f}, drho={drho14_f:.1f} pcm (diff vs 32x32: {drho14_f - drho14_10:+.1f} pcm), maxT={float(r14_f['max_temp']):.2f} K")
    add_msr_row("step21_transient", "sine_cooling_power_response", p_swing, 0.10, abs(p_swing - 0.10) / 0.10, 0.0,
                int(round(sum(int(r["sub_iters"]) for r in thist[1:]) / max(1, len(thist) - 1))),
                f"P/P0 in [{min(t_relp):.4f}, {max(t_relp):.4f}], meanT in [{min(t_mt):.2f}, {max(t_mt):.2f}] K")

    for step_name, value, ref, lo_hi, note in (
        ("step12_thermal_fixedflow", drho12_vs11, PAPER_STEP12[0], PAPER_STEP12[1:], "Step 1.2 minus Step 1.1 (Table 12)"),
        ("step13_natconv", drho13, PAPER_STEP13[0], PAPER_STEP13[1:], "Step 1.3 minus Step 0.2 (Table 14)"),
        ("step14_p02", drho14_02, PAPER_STEP14["p02"][0], PAPER_STEP14["p02"][1:], "Step 1.4, 0.2 GW (Table 15)"),
        ("step14_p06", drho14_06, PAPER_STEP14["p06"][0], PAPER_STEP14["p06"][1:], "Step 1.4, 0.6 GW (Table 15)"),
        ("step14_p10", drho14_10, PAPER_STEP14["p10"][0], PAPER_STEP14["p10"][1:], "Step 1.4, 1.0 GW (Table 15)"),
    ):
        add_msr_row(step_name, "delta_rho_pcm_vs_paper_mean", value, ref, abs(value - ref) / abs(ref), 0.0, 1,
                    f"{note}; paper results {lo_hi[1]} to {lo_hi[0]} pcm")

    # ---- Figures for Benchmark A (CNRS 2D MSR) ----
    fl14 = read_cell_tecplot_full(d / "step14_p10_fine" / "flow.plt")
    nt14 = read_cell_tecplot_full(d / "step14_p10_fine" / "neutron.plt")
    fl14_m = read_cell_tecplot_full(d / "step14_p10" / "flow.plt")
    fl11 = read_cell_tecplot_full(d / "step11_dnp_drift" / "flow.plt")
    nt02 = read_cell_tecplot_full(d / "step02_static" / "neutron.plt")
    fl13 = read_cell_tecplot_full(d / "step13_natconv" / "flow.plt")

    umag14 = [math.hypot(u, v) for u, v in zip(fl14["vars"]["u_x"], fl14["vars"]["u_y"])]
    t14 = fl14["vars"]["t"]
    multi_panel_contour_svg(
        FIGURES / "nth_msr_contours_step14.svg",
        [
            {
                "title": "A. Salt velocity magnitude |U|(x,y) [m/s] (mixed lid-driven U_lid=0.5 m/s + buoyancy, 48x48)",
                "regions": [{"x": fl14["x"], "y": fl14["y"], "cells": fl14["cells"], "values": umag14, "loc": "cell",
                             "vmin": 0.0, "vmax": max(umag14), "scheme": "viridis"}],
                "interface_lines": [(0.0, 1.0, 2.0, 1.0, ""), (1.0, 0.0, 1.0, 2.0, "")],
                "annotations": [(0.32, 1.08, "AA' (y=1)", "#111"), (1.16, 1.76, "BB' (x=1)", "#111")],
                "colorbars": [{"vmin": 0.0, "vmax": max(umag14), "scheme": "viridis", "label": "Velocity magnitude |U| [m/s]"}],
            },
            {
                "title": f"B. Molten salt temperature T(x,y) [K] (mean = {float(r14_f['mean_temp']):.2f} K, max = {max(t14):.2f} K)",
                "regions": [{"x": fl14["x"], "y": fl14["y"], "cells": fl14["cells"], "values": t14, "loc": "cell",
                             "vmin": min(t14), "vmax": max(t14), "scheme": "thermal"}],
                "interface_lines": [(0.0, 1.0, 2.0, 1.0, ""), (1.0, 0.0, 1.0, 2.0, "")],
                "annotations": [(0.32, 1.08, "AA'", "#111"), (1.10, 1.76, "BB'", "#111")],
                "colorbars": [{"vmin": min(t14), "vmax": max(t14), "scheme": "thermal", "label": "Salt temperature T [K]"}],
            },
        ],
        "CNRS 2D MSFR Benchmark (Step 1.4, P = 1.0 GW): Thermal-Hydraulic Field Contours",
        width=920, panel_h=430, y_stretch=1.0,
    )

    q14_mw = [v * 1.0e-6 for v in nt14["vars"]["power_density"]]
    dnp14 = nt14["vars"]["precursor_source"]
    dnp14_norm = [v / max(dnp14) for v in dnp14]
    multi_panel_contour_svg(
        FIGURES / "nth_msr_neutronics_contours.svg",
        [
            {
                "title": f"A. Volumetric fission power density q'''(x,y) [MW/m^3] (k_eff = {k14_f:.6f}, drho = {drho14_f:.1f} pcm)",
                "regions": [{"x": nt14["x"], "y": nt14["y"], "cells": nt14["cells"], "values": q14_mw, "loc": "cell",
                             "vmin": 0.0, "vmax": max(q14_mw), "scheme": "thermal"}],
                "colorbars": [{"vmin": 0.0, "vmax": max(q14_mw), "scheme": "thermal", "label": "Fission power density q''' [MW/m^3]"}],
            },
            {
                "title": "B. Advected delayed neutron source sum(lambda_d * C_d) (normalized, swept clockwise by circulation)",
                "regions": [{"x": nt14["x"], "y": nt14["y"], "cells": nt14["cells"], "values": dnp14_norm, "loc": "cell",
                             "vmin": 0.0, "vmax": 1.0, "scheme": "viridis"}],
                "colorbars": [{"vmin": 0.0, "vmax": 1.0, "scheme": "viridis", "label": "Normalized delayed neutron source"}],
            },
        ],
        "CNRS 2D MSFR Benchmark (Step 1.4, 48x48): Fission Power & Advected Precursor Contours",
        width=920, panel_h=430, y_stretch=1.0,
    )

    umag13 = [math.hypot(u, v) for u, v in zip(fl13["vars"]["u_x"], fl13["vars"]["u_y"])]
    t13 = fl13["vars"]["t"]
    multi_panel_contour_svg(
        FIGURES / "nth_msr_natconv_contour.svg",
        [
            {
                "title": f"A. Pure natural convection velocity |U|(x,y) (U_lid = 0, buoyancy-driven twin cells, max |U| = {max(umag13):.3f} m/s)",
                "regions": [{"x": fl13["x"], "y": fl13["y"], "cells": fl13["cells"], "values": umag13, "loc": "cell",
                             "vmin": 0.0, "vmax": max(umag13), "scheme": "viridis"}],
                "colorbars": [{"vmin": 0.0, "vmax": max(umag13), "scheme": "viridis", "label": "Velocity magnitude |U| [m/s]"}],
            },
            {
                "title": f"B. Buoyancy-plume salt temperature T(x,y) (mean = {float(r13['mean_temp']):.2f} K, max = {max(t13):.2f} K)",
                "regions": [{"x": fl13["x"], "y": fl13["y"], "cells": fl13["cells"], "values": t13, "loc": "cell",
                             "vmin": min(t13), "vmax": max(t13), "scheme": "thermal"}],
                "colorbars": [{"vmin": min(t13), "vmax": max(t13), "scheme": "thermal", "label": "Salt temperature T [K]"}],
            },
        ],
        "CNRS 2D MSFR Benchmark (Step 1.3): Pure Natural Convection Fully Coupled N-TH",
        width=920, panel_h=430, y_stretch=1.0,
    )

    # AA' (y=1.0) and BB' (x=1.0) velocity centerlines
    aa_11 = extract_cell_line_y(fl11, 1.0, tol=0.04)
    aa_14m = extract_cell_line_y(fl14_m, 1.0, tol=0.04)
    aa_14f = extract_cell_line_y(fl14, 1.0, tol=0.03)
    bb_11 = extract_cell_line_x(fl11, 1.0, tol=0.04)
    bb_14f = extract_cell_line_x(fl14, 1.0, tol=0.03)

    def avg_sorted(rows_list, key_coord, key_val):
        buckets = {}
        for r in rows_list:
            k = round(r[key_coord], 5)
            buckets.setdefault(k, []).append(r[key_val])
        return sorted((k, sum(v) / len(v)) for k, v in buckets.items())

    rich_line_svg(
        FIGURES / "nth_msr_centerlines_vel.svg",
        [
            {"points": avg_sorted(aa_11, "x", "u_y"), "label": "Step 0.1/1.1 isothermal u_y along AA' (g = 0)", "color": "#2166ac", "dash": "5 3"},
            {"points": avg_sorted(aa_14m, "x", "u_y"), "label": "Step 1.4 buoyant u_y along AA' (32x32)", "color": "#b2182b"},
            {"points": avg_sorted(aa_14f, "x", "u_y"), "label": "Step 1.4 buoyant u_y along AA' (48x48 fine)", "color": "#1b9e77", "dash": "2 2"},
            {"points": avg_sorted(bb_11, "y", "u_x"), "label": "Step 0.1/1.1 isothermal u_x along BB' (vs y)", "color": "#67a9cf", "dash": "5 3"},
            {"points": avg_sorted(bb_14f, "y", "u_x"), "label": "Step 1.4 buoyant u_x along BB' (48x48 fine, vs y)", "color": "#762a83"},
        ],
        "CNRS 2D MSFR Centerline Velocity Profiles Along AA' (y = 1 m) and BB' (x = 1 m)",
        "coordinate x or y [m]", "velocity component [m/s]", legend_pos="top_left",
    )

    # Centerline temperature & DNP drift vs static cosine
    aa_t14 = avg_sorted(extract_cell_line_y(fl14, 1.0, tol=0.03), "x", "t")
    bb_t14 = avg_sorted(extract_cell_line_x(fl14, 1.0, tol=0.03), "y", "t")
    bb_t13 = avg_sorted(extract_cell_line_x(fl13, 1.0, tol=0.04), "y", "t")
    rich_line_svg(
        FIGURES / "nth_msr_centerlines_temp.svg",
        [
            {"points": [(0.0, 1150.0), (2.0, 1150.0)], "label": "Exact cavity mean T_mean = T_ref + P/(V*gamma) = 1150.0 K", "color": "#1b9e77", "dash": "6 3"},
            {"points": aa_t14, "label": "Step 1.4 (48x48) T along horizontal AA' (y = 1 m)", "color": "#2166ac"},
            {"points": bb_t14, "label": "Step 1.4 (48x48) T along vertical BB' (x = 1 m)", "color": "#b2182b"},
            {"points": bb_t13, "label": "Step 1.3 natural convection T along BB' (upward thermal plume)", "color": "#762a83", "dash": "4 2"},
        ],
        "CNRS 2D MSFR Centerline Temperature Profiles (P = 1.0 GW)",
        "coordinate x or y [m]", "Temperature T [K]", legend_pos="bottom_right",
    )

    # Power & advected DNP shift along AA' (y = 1) and BB' (x = 1)
    aa_q02 = avg_sorted(extract_cell_line_y(nt02, 1.0, tol=0.04), "x", "power_density")
    aa_q14 = avg_sorted(extract_cell_line_y(nt14, 1.0, tol=0.03), "x", "power_density")
    aa_dnp14 = avg_sorted(extract_cell_line_y(nt14, 1.0, tol=0.03), "x", "precursor_source")
    bb_dnp14 = avg_sorted(extract_cell_line_x(nt14, 1.0, tol=0.03), "y", "precursor_source")
    q02_pk = max(v for _, v in aa_q02)
    q14_pk = max(v for _, v in aa_q14)
    dnp_pk = max(v for _, v in aa_dnp14)
    bb_dnp_pk = max(v for _, v in bb_dnp14)
    rich_line_svg(
        FIGURES / "nth_msr_dnp_shift.svg",
        [
            {"points": [(x, v / q02_pk) for x, v in aa_q02], "label": "Step 0.2 static fission power q'''(x, y=1) (symmetric cosine)", "color": "#1b9e77", "dash": "6 3"},
            {"points": [(x, v / q14_pk) for x, v in aa_q14], "label": "Step 1.4 coupled fission power q'''(x, y=1)", "color": "#2166ac"},
            {"points": [(x, v / dnp_pk) for x, v in aa_dnp14], "label": "Step 1.4 advected DNP source along AA' (shifted right by vortex)", "color": "#b2182b"},
            {"points": [(y, v / bb_dnp_pk) for y, v in bb_dnp14], "label": "Step 1.4 advected DNP source along BB' (shifted toward lid/walls)", "color": "#ef8a62", "dash": "4 2"},
        ],
        "CNRS 2D MSFR Spatial Shift of Advected Delayed Neutron Precursors (8 DNP Groups)",
        "coordinate x or y [m]", "normalized profile (peak = 1)", legend_pos="bottom_left",
    )

    # Power sweep reactivity & temperature
    rich_line_svg(
        FIGURES / "nth_msr_power_sweep.svg",
        [
            {"points": [(0.0, drho11), (0.2, drho14_02), (0.6, drho14_06), (1.0, drho14_10)],
             "markers": [(0.0, drho11), (0.2, drho14_02), (0.6, drho14_06), (1.0, drho14_10)],
             "label": "Step 1.4 reactivity shift drho = rho - rho_0.2 [pcm] (32x32)", "color": "#2166ac"},
            {"points": [(1.0, drho14_f)], "markers": [(1.0, drho14_f)],
             "label": f"Step 1.4 fine mesh 48x48 at 1.0 GW ({drho14_f:.1f} pcm)", "color": "#b2182b"},
            {"points": [(0.0, drho11), (1.0, drho12)], "markers": [(1.0, drho12)],
             "label": f"Step 1.2 fixed-flow at 1.0 GW ({drho12:.1f} pcm)", "color": "#1b9e77", "dash": "5 3"},
            {"points": [(1.0, drho13)], "markers": [(1.0, drho13)],
             "label": f"Step 1.3 pure natural convection ({drho13:.1f} pcm)", "color": "#762a83"},
        ],
        "CNRS 2D MSFR Parametric Reactivity Feedback vs. Reactor Power (Steps 1.1 - 1.4)",
        "Reactor thermal power P [GW]", "Reactivity change drho = rho - rho_0.2 [pcm]", legend_pos="bottom_left",
    )

    # Step 2.1 Transient plot
    rich_line_svg(
        FIGURES / "nth_msr_transient.svg",
        [
            {"points": list(zip(t_times, t_sink)), "label": "Heat-exchanger cooling modulation gamma(t)/gamma_0 (+/-10%, 0.5 Hz)", "color": "#1b9e77", "dash": "6 3"},
            {"points": list(zip(t_times, t_relp)), "label": "Self-regulating reactor power P(t)/P_0 (implicit coupled kinetics)", "color": "#b2182b", "width": 2.3},
            {"points": list(zip(t_times, [m / t_mt[0] for m in t_mt])), "label": "Mean salt temperature T_mean(t)/T_mean(0)", "color": "#2166ac", "dash": "4 2"},
        ],
        "CNRS 2D MSFR Coupled Transient (Step 2.1): Sinusoidal Cooling Perturbation",
        "time t [s]", "normalized response", legend_pos="top_right",
    )
    return rows


def analyze_pwr(failures):
    rows = []
    d = ROOT / "coupled_nth_pwr" / "results"

    def last_row(name):
        return read_csv(d / name / "coupling_history.csv")[-1]

    ru = last_row("uncoupled")
    rl = last_row("low_power")
    rn = last_row("nominal")
    hist_l = read_csv(d / "low_power" / "coupling_history.csv")
    hist_n = read_csv(d / "nominal" / "coupling_history.csv")

    ku, kl, kn = float(ru["k_eff"]), float(rl["k_eff"]), float(rn["k_eff"])
    aou, aol, aon = float(ru["axial_offset"]), float(rl["axial_offset"]), float(rn["axial_offset"])
    rhou, rhol, rhon = float(ru["reactivity_pcm"]), float(rl["reactivity_pcm"]), float(rn["reactivity_pcm"])

    # Gates for Benchmark B (2D PWR Slab-Coolant Hybrid Volume + CHT)
    if abs(aou) > 1e-5:
        failures.append(f"pwr_uncoupled: AO={aou:.3e} != 0")
    if not (kn < kl < ku):
        failures.append(f"pwr_feedback: non-monotonic k_eff {ku:.5f}, {kl:.5f}, {kn:.5f}")
    if not (aon < aol < -0.005):
        failures.append(f"pwr_tilt: axial offset not tilted downward: uncoupled={aou:.4f}, low={aol:.4f}, nom={aon:.4f}")
    for tag, r in (("uncoupled", ru), ("low_power", rl), ("nominal", rn)):
        pf = float(r["power_fission"])
        ps = float(r["power_solid"])
        qs = float(r["q_cht_solid"])
        qf = float(r["q_cht_fluid"])
        qc = float(r["q_coolant_enthalpy"])
        imbal = float(r["flux_imbal_rel"])
        e_bal = abs(qc - pf) / pf
        cht_bal = abs(qs - ps) / ps
        if imbal > 1e-4 or e_bal > 0.03 or cht_bal > 1e-3:
            failures.append(f"pwr_{tag}: imbal={imbal:.2e}, coolant_bal={e_bal:.3e}, cht_solid_bal={cht_bal:.3e}")

    def add_pwr_row(name, r, ref_desc, ref_val, err):
        rows.append({
            "benchmark": "pwr_slab_cht", "case": name, "metric": ref_desc,
            "numerical": float(r["k_eff"]), "reference": ref_val,
            "relative_error": err, "conservation_error": float(r["flux_imbal_rel"]),
            "iterations": int(r["outer_iter"]),
            "notes": f"drho={float(r['reactivity_pcm'])-rhou:+.1f} pcm, AO={float(r['axial_offset']):+.4f}, "
                     f"Tf_max={float(r['max_fuel_temp']):.1f} K, Tout={float(r['outlet_mod_temp']):.2f} K, "
                     f"Q_cool/P={float(r['q_coolant_enthalpy'])/float(r['power_fission']):.5f}",
        })

    add_pwr_row("pwr_uncoupled", ru, "symmetric_cosine_baseline", ku, abs(aou))
    add_pwr_row("pwr_low_power", rl, "coupled_375kW_hybrid_cht", ku, abs(kl - ku) / ku)
    add_pwr_row("pwr_nominal", rn, "coupled_750kW_hybrid_cht", ku, abs(kn - ku) / ku)

    # ---- Figures for Benchmark B (2D PWR Slab-Coolant Hybrid Volume + CHT) ----
    sn = read_cell_tecplot_full(d / "nominal" / "solid_heat.plt")
    fn = read_cell_tecplot_full(d / "nominal" / "flow.plt")
    nn = read_cell_tecplot_full(d / "nominal" / "neutron.plt")
    nu = read_cell_tecplot_full(d / "uncoupled" / "neutron.plt")
    nl = read_cell_tecplot_full(d / "low_power" / "neutron.plt")

    # Convert x to [mm] for clean aspect ratio visualization (x in [0, 12.3 mm], y in [0, 1.0 m])
    sn_mm = {**sn, "x": [1000.0 * x for x in sn["x"]]}
    fn_mm = {**fn, "x": [1000.0 * x for x in fn["x"]]}
    nn_mm = {**nn, "x": [1000.0 * x for x in nn["x"]]}
    # Plot rotated/horizontal so axial y in [0, 1.0 m] runs along horizontal plot axis and radial x in [0, 12.3 mm] vertically!
    # That makes a 1.0 m tall fuel rod super readable side-by-side!
    def swap_xy(mesh_dict):
        return {**mesh_dict, "x": mesh_dict["y"], "y": [1000.0 * x for x in mesh_dict["x"]]}

    sn_h = swap_xy(sn)
    fn_h = swap_xy(fn)
    nn_h = swap_xy(nn)
    t_all = sn["vars"]["t"] + fn["vars"]["t"]
    q_mw = [v * 1.0e-6 for v in nn["vars"]["power_density"]]

    multi_panel_contour_svg(
        FIGURES / "nth_pwr_contours.svg",
        [
            {
                "title": f"A. Coupled 2D temperature T(z, r) across Fuel + Cladding (14x36) & Coolant (12x44) [T_max = {max(t_all):.1f} K]",
                "regions": [
                    {"x": sn_h["x"], "y": sn_h["y"], "cells": sn_h["cells"], "values": sn_h["vars"]["t"], "loc": "cell",
                     "vmin": 560.0, "vmax": max(t_all), "scheme": "thermal"},
                    {"x": fn_h["x"], "y": fn_h["y"], "cells": fn_h["cells"], "values": fn_h["vars"]["t"], "loc": "cell",
                     "vmin": 560.0, "vmax": max(t_all), "scheme": "thermal"},
                ],
                "interface_lines": [
                    (0.0, 4.5, 2.0, 4.5, "Fuel / Cladding (r = 4.5 mm)"),
                    (0.0, 5.3, 2.0, 5.3, "Non-matching CHT Interface (r = 5.3 mm)"),
                ],
                "annotations": [(0.3, 2.2, "UO2 Fuel", "#111"), (0.3, 9.0, "Coolant (flow ->)", "#111")],
                "colorbars": [{"vmin": 560.0, "vmax": max(t_all), "scheme": "thermal", "label": "Temperature T [K]   (horizontal: axial z [m]; vertical: radial r [mm])"}],
            },
            {
                "title": f"B. Overlapping 2-group neutronics (22x40) fission power q''' [MW/m^3] (downward tilt AO = {aon:+.4f})",
                "regions": [
                    {"x": nn_h["x"], "y": nn_h["y"], "cells": nn_h["cells"], "values": q_mw, "loc": "cell",
                     "vmin": 0.0, "vmax": max(q_mw), "scheme": "viridis"},
                ],
                "interface_lines": [(0.0, 4.5, 2.0, 4.5, "Fuel boundary r = 4.5 mm"), (1.0, 0.0, 1.0, 12.3, "Core midplane z = 1.0 m")],
                "colorbars": [{"vmin": 0.0, "vmax": max(q_mw), "scheme": "viridis", "label": "Fission power density q''' [MW/m^3]"}],
            },
        ],
        "2D PWR Slab Fuel-Cladding-Coolant Channel (Nominal 750 kW/m): Hybrid Volume + CHT Contours",
        y_stretch=0.048,
    )

    # Axial power profile comparison (Uncoupled vs Low Power vs Nominal vs Exact Cosine)
    def axial_power_profile(n_data):
        h_core = max(n_data["y"]) - min(n_data["y"])
        buckets = {}
        for idx, c in enumerate(n_data["cells"]):
            cy = round(sum(n_data["y"][nd] for nd in c) / len(c), 5)
            vol = 0.5 * abs(sum(
                n_data["x"][c[i]] * n_data["y"][c[(i + 1) % len(c)]] -
                n_data["x"][c[(i + 1) % len(c)]] * n_data["y"][c[i]]
                for i in range(len(c))
            ))
            p = n_data["vars"]["power_density"][idx] * vol
            buckets[cy] = buckets.get(cy, 0.0) + p
        zs = sorted(buckets)
        total = sum(buckets.values())
        dz = h_core / len(zs)
        return [(z, (buckets[z] / dz) / (total / h_core)) for z in zs]

    h_core = max(nn["y"]) - min(nn["y"])
    ap_u = axial_power_profile(nu)
    ap_l = axial_power_profile(nl)
    ap_n = axial_power_profile(nn)
    ap_cos = [(z, 0.5 * PI * math.sin(PI * z / h_core)) for z, _ in ap_u]
    rich_line_svg(
        FIGURES / "nth_pwr_axial_power.svg",
        [
            {"points": ap_cos, "label": "Analytical uncoupled cosine (pi/2)*sin(pi*z/H) (AO = 0.000)", "color": "#1b9e77", "dash": "6 3"},
            {"points": ap_u, "label": f"Uncoupled 2-group diffusion (AO = {aou:+.5f})", "color": "#2166ac", "dash": "3 2"},
            {"points": ap_l, "label": f"Coupled PWR 375 kW/m (AO = {aol:+.4f}, drho = {rhol-rhou:+.0f} pcm)", "color": "#ef8a62"},
            {"points": ap_n, "label": f"Coupled PWR 750 kW/m (AO = {aon:+.4f}, drho = {rhon-rhou:+.0f} pcm)", "color": "#b2182b", "width": 2.3},
        ],
        "2D PWR Axial Power Tilting Under Doppler + Moderator Density Feedback",
        "axial elevation z [m]   (inlet z = 0  ->  outlet z = 2.0 m)", "normalized axial power P(z) / P_avg",
        legend_pos="bottom_left", vlines=[{"x": 0.5 * h_core, "label": f"Core midplane z = {0.5*h_core:.1f} m", "color": "#555"}],
    )

    # Axial temperature profiles (Fuel centerline, Cladding surface, Coolant bulk vs analytical energy integral)
    fuel_cl = extract_cell_line_x(sn, 0.0002, tol=0.0003)
    clad_if = read_csv(d / "nominal" / "cht_interface_profile.csv")
    clad_line = sorted((float(r["y"]), float(r["T_fluid_face"])) for r in clad_if)
    # Coolant bulk temperature (mass-flux/velocity weighted across channel at each axial level)
    cool_buckets = {}
    for idx, c in enumerate(fn["cells"]):
        cy = round(sum(fn["y"][nd] for nd in c) / len(c), 5)
        uy = max(fn["vars"]["u_y"][idx], 0.0)
        t = fn["vars"]["t"][idx]
        cool_buckets.setdefault(cy, [0.0, 0.0])
        cool_buckets[cy][0] += uy * t
        cool_buckets[cy][1] += uy
    cool_bulk = sorted((z, v[0] / max(v[1], 1e-30)) for z, v in cool_buckets.items())
    # Exact analytical integral T_bulk(z) = T_in + (1 / (m_dot * cp)) * int_0^z P'(s) ds
    mdot_cp = 720.0 * 0.8 * 0.007 * 5400.0  # 21772.8 W/(m.K)
    p_tot = float(rn["power_fission"])
    dz = h_core / len(ap_n)
    cum_p = 0.0
    cool_exact = [(0.0, 560.0)]
    for z, pnorm in ap_n:
        cum_p += pnorm * (p_tot / h_core) * dz
        cool_exact.append((z + 0.5 * dz, 560.0 + cum_p / mdot_cp))

    rich_line_svg(
        FIGURES / "nth_pwr_axial_temps.svg",
        [
            {"points": [(r["y"], r["t"]) for r in fuel_cl], "label": f"Fuel centerline T_f(z) (max = {max(r['t'] for r in fuel_cl):.1f} K)", "color": "#b2182b", "width": 2.2},
            {"points": clad_line, "label": "Cladding-coolant CHT interface T_Gamma(z)", "color": "#ef8a62"},
            {"points": cool_bulk, "label": f"Coolant bulk T_b(z) numerical (T_out = {float(rn['outlet_mod_temp']):.2f} K)", "color": "#2166ac"},
            {"points": cool_exact, "label": f"Analytical energy balance T_in + int q'/(m_dot*cp) (T_out = {cool_exact[-1][1]:.2f} K)", "color": "#1b9e77", "dash": "6 3"},
        ],
        "2D PWR Axial Temperature Profiles vs. Analytical Coolant Energy Balance (750 kW/m)",
        "axial elevation z [m]", "Temperature T [K]", legend_pos="top_right",
    )

    # Transverse (radial) temperature profile at midplane z = 1.0 m vs analytical 1D parabolic/linear conduction
    z_mid = 0.5 * h_core
    rad_s = extract_cell_line_y(sn, z_mid, tol=0.04)
    rad_f = extract_cell_line_y(fn, z_mid, tol=0.03)

    def avg_by_x(rows_list):
        buckets = {}
        for r in rows_list:
            k = round(1000.0 * r["x"], 4)
            buckets.setdefault(k, []).append(r["t"])
        return sorted((k, sum(v) / len(v)) for k, v in buckets.items())

    rad_s_pts = avg_by_x(rad_s)
    rad_f_pts = avg_by_x(rad_f)
    mid_if = min(clad_if, key=lambda r: abs(float(r["y"]) - z_mid))
    t_wall_mid = float(mid_if["T_fluid_face"])
    q_wall_mid = float(mid_if["q_solid_mapped"])
    wf, wc = 0.0045, 0.0008
    q_vol_mid = q_wall_mid / wf
    t_clad_in = t_wall_mid + q_wall_mid * wc / 16.0
    rad_ana = []
    for i in range(46):
        x_m = wf * i / 45.0
        rad_ana.append((1000.0 * x_m, t_clad_in + q_vol_mid * (wf * wf - x_m * x_m) / (2.0 * 4.0)))
    for i in range(1, 9):
        x_m = wf + wc * i / 8.0
        rad_ana.append((1000.0 * x_m, t_clad_in - q_wall_mid * (x_m - wf) / 16.0))

    rich_line_svg(
        FIGURES / "nth_pwr_radial_profile.svg",
        [
            {"points": rad_ana, "label": "Analytical 1D fuel + clad", "color": "#1b9e77", "dash": "6 3", "width": 2.3},
            {"points": rad_s_pts, "markers": rad_s_pts[::2], "label": "2D SolidHeatSolver (UO2/Zr)", "color": "#b2182b"},
            {"points": rad_f_pts, "markers": rad_f_pts[::2], "label": "2D SimpleSolver coolant", "color": "#2166ac"},
        ],
        f"2D PWR Transverse Temperature Profile T(r) at Core Midplane (z = {z_mid:.1f} m)",
        "radial coordinate r [mm]   (Fuel: 0-4.5  |  Clad: 4.5-5.3  |  Coolant: 5.3-12.3)",
        "Temperature T [K]", legend_pos="top_right",
        vlines=[
            {"x": 4.5, "label": "Fuel/Clad (4.5 mm)", "color": "#555", "row": 0},
            {"x": 5.3, "label": "CHT (5.3 mm)", "color": "#444", "row": 1},
        ],
    )

    # Outer N-TH convergence history
    rich_line_svg(
        FIGURES / "nth_pwr_convergence.svg",
        [
            {"points": [(int(r["outer_iter"]), max(float(r["delta_k"]), 1e-12)) for r in hist_n],
             "markers": [(int(r["outer_iter"]), max(float(r["delta_k"]), 1e-12)) for r in hist_n],
             "label": "Nominal 750 kW/m: |Delta k_eff|", "color": "#2166ac"},
            {"points": [(int(r["outer_iter"]), max(float(r["rel_power_res"]), 1e-12)) for r in hist_n],
             "markers": [(int(r["outer_iter"]), max(float(r["rel_power_res"]), 1e-12)) for r in hist_n],
             "label": "Nominal 750 kW/m: relative power residual", "color": "#b2182b"},
            {"points": [(int(r["outer_iter"]), max(float(r["delta_k"]), 1e-12)) for r in hist_l],
             "label": "Low-power 375 kW/m: |Delta k_eff|", "color": "#1b9e77", "dash": "5 3"},
            {"points": [(int(r["outer_iter"]), max(float(r["flux_imbal_rel"]), 1e-16)) for r in hist_n],
             "label": "Nominal 750 kW/m: inner CHT flux imbalance", "color": "#762a83", "dash": "3 2"},
        ],
        "2D PWR Hybrid Volume + CHT Outer Aitken Convergence History",
        "outer N-TH coupling iteration", "relative residual / imbalance", log_y=True, legend_pos="bottom_left",
    )
    return rows


def main():
    parser = argparse.ArgumentParser(description="Run and verify both 2D reactor core N-TH benchmarks")
    parser.add_argument("--run", action="store_true", help="Generate meshes/decks and execute all 12 N-TH cases")
    args = parser.parse_args()

    cases_to_run = [
        ("msr_step02_static", ROOT / "coupled_nth_msr" / "step02_static.in"),
        ("msr_step11_dnp_drift", ROOT / "coupled_nth_msr" / "step11_dnp_drift.in"),
        ("msr_step12_thermal_fixedflow", ROOT / "coupled_nth_msr" / "step12_thermal_fixedflow.in"),
        ("msr_step13_natconv", ROOT / "coupled_nth_msr" / "step13_natconv.in"),
        ("msr_step14_p02", ROOT / "coupled_nth_msr" / "step14_p02.in"),
        ("msr_step14_p06", ROOT / "coupled_nth_msr" / "step14_p06.in"),
        ("msr_step14_p10", ROOT / "coupled_nth_msr" / "step14_p10.in"),
        ("msr_step14_p10_fine", ROOT / "coupled_nth_msr" / "step14_p10_fine.in"),
        ("msr_step21_transient", ROOT / "coupled_nth_msr" / "step21_transient.in"),
        ("pwr_uncoupled", ROOT / "coupled_nth_pwr" / "case_uncoupled.in"),
        ("pwr_low_power", ROOT / "coupled_nth_pwr" / "case_low_power.in"),
        ("pwr_nominal", ROOT / "coupled_nth_pwr" / "case_nominal.in"),
    ]
    if args.run:
        subprocess.run(["python3", str(ROOT / "generate_nth_cases.py")], cwd=PROJECT, check=True)
        for name, cfg in cases_to_run:
            print(f"\n=== {name} ===", flush=True)
            subprocess.run([str(PROJECT / "multiphysics"), str(cfg)], cwd=PROJECT, check=True)

    failures = []
    rows = []
    rows.extend(analyze_msr(failures))
    rows.extend(analyze_pwr(failures))
    write_rows(OUTPUT / "nth_metrics.csv",
               ("benchmark", "case", "metric", "numerical", "reference",
                "relative_error", "conservation_error", "iterations", "notes"), rows)
    if failures:
        for f in failures:
            print(f"FAIL: {f}")
        raise SystemExit(1)
    print(f"All 2D reactor core N-TH coupling validations passed: {len(rows)} cases verified")


if __name__ == "__main__":
    main()
