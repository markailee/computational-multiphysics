#!/usr/bin/env python3
import argparse
import math
import subprocess
from pathlib import Path

from validate_elastic import (ROOT, PROJECT, OUTPUT, DATA, FIGURES, PI, AMPLITUDE, spec,
                              read_rows, write_rows, read_nodal_tecplot, contour_svg, line_svg,
                              geometry_metrics, summary_metrics, probe_rows, measured_frequency)

POTENTIAL_OMEGA = PI * math.sqrt(240.0)
POTENTIAL_PERIOD = 2.0 * PI / POTENTIAL_OMEGA

CASES = [
    spec("lame_coarse", "lame", "elastic_lame_cylinder", "coarse.in", "lame_coarse", "coarse", 0.125),
    spec("lame_medium", "lame", "elastic_lame_cylinder", "case.in", "lame_medium", "medium", 0.0625),
    spec("lame_fine", "lame", "elastic_lame_cylinder", "fine.in", "lame_fine", "fine", 0.03125),
    spec("kirsch_coarse", "kirsch", "elastic_kirsch_hole", "coarse.in", "kirsch_coarse", "coarse", 0.075),
    spec("kirsch_medium", "kirsch", "elastic_kirsch_hole", "case.in", "kirsch_medium", "medium", 0.0375),
    spec("kirsch_fine", "kirsch", "elastic_kirsch_hole", "fine.in", "kirsch_fine", "fine", 0.01875),
    spec("potential_coarse", "potential", "elastic_potential_mode", "coarse.in", "potential_coarse", "coarse", 0.125, 40),
    spec("potential_medium", "potential", "elastic_potential_mode", "case.in", "potential_medium", "medium", 0.0625, 80),
    spec("potential_fine", "potential", "elastic_potential_mode", "fine.in", "potential_fine", "fine", 0.03125, 160),
]


def result_path(item):
    if item["family"] in ("lame", "kirsch"):
        return item["directory"] / "results" / f"{item['stem']}.plt"
    rows = read_rows(item["directory"] / "results" / f"{item['stem']}_summary.csv")
    return item["directory"] / "results" / f"{item['stem']}_{len(rows) - 1}.plt"


def lame_exact(x, y):
    radius = math.hypot(x, y)
    a, b, pi_pressure, po_pressure = 1.0, 2.0, 1000.0, 1000.0 / 10.0
    young, poisson = 200000.0, 0.25
    mu = young / (2.0 * (1.0 + poisson))
    lam = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    stress_a = (pi_pressure * a ** 2 - po_pressure * b ** 2) / (b ** 2 - a ** 2)
    stress_b = (pi_pressure - po_pressure) * a ** 2 * b ** 2 / (b ** 2 - a ** 2)
    radial_stress = stress_a - stress_b / radius ** 2
    hoop_stress = stress_a + stress_b / radius ** 2
    radial_displacement = stress_a / (2.0 * (lam + mu)) * radius + stress_b / (2.0 * mu * radius)
    cosine, sine = x / radius, y / radius
    xx = radial_stress * cosine ** 2 + hoop_stress * sine ** 2
    yy = radial_stress * sine ** 2 + hoop_stress * cosine ** 2
    xy = (radial_stress - hoop_stress) * sine * cosine
    return radial_displacement * cosine, radial_displacement * sine, (xx, yy, xy), radial_stress, hoop_stress


def kirsch_stress(x, y):
    radius2 = x * x + y * y
    ratio = 0.1 ** 2 / radius2
    cosine = (x * x - y * y) / radius2
    sine = 2.0 * x * y / radius2
    radial = 500.0 * (1.0 - ratio + (1.0 - 4.0 * ratio + 3.0 * ratio ** 2) * cosine)
    hoop = 500.0 * (1.0 + ratio - (1.0 + 3.0 * ratio ** 2) * cosine)
    shear = -500.0 * (1.0 + 2.0 * ratio - 3.0 * ratio ** 2) * sine
    cosine2, sine2, sine_cosine = 0.5 * (1.0 + cosine), 0.5 * (1.0 - cosine), 0.5 * sine
    xx = radial * cosine2 + hoop * sine2 - 2.0 * shear * sine_cosine
    yy = radial * sine2 + hoop * cosine2 + 2.0 * shear * sine_cosine
    xy = (radial - hoop) * sine_cosine + shear * (cosine2 - sine2)
    return xx, yy, xy


def potential_exact(x, y, time):
    temporal = AMPLITUDE * math.cos(POTENTIAL_OMEGA * time)
    return (temporal * math.sin(PI * x) * math.cos(PI * y),
            temporal * math.cos(PI * x) * math.sin(PI * y))


def cell_stress_errors(item):
    cells = read_rows(item["directory"] / "results" / f"{item['stem']}_cells.csv")
    geometry = read_rows(item["directory"] / "results" / f"{item['stem']}_geometry.csv")
    numerator = 0.0
    denominator = 0.0
    maximum = 0.0
    comparison = []
    for cell, area_row in zip(cells, geometry):
        x, y = float(cell["x"]), float(cell["y"])
        exact = lame_exact(x, y)[2] if item["family"] == "lame" else kirsch_stress(x, y)
        numerical = tuple(float(cell[name]) for name in ("sigma_xx", "sigma_yy", "sigma_xy"))
        area = float(area_row["area"])
        error2 = sum((value - reference) ** 2 for value, reference in zip(numerical, exact))
        reference2 = sum(value ** 2 for value in exact)
        numerator += area * error2
        denominator += area * reference2
        maximum = max(maximum, math.sqrt(error2))
        comparison.append({"cell": cell["cell"], "x": x, "y": y, "area": area,
                           "numerical_xx": numerical[0], "numerical_yy": numerical[1], "numerical_xy": numerical[2],
                           "analytical_xx": exact[0], "analytical_yy": exact[1], "analytical_xy": exact[2]})
    write_rows(DATA / f"{item['name']}_stress_comparison.csv",
               ("cell", "x", "y", "area", "numerical_xx", "numerical_yy", "numerical_xy",
                "analytical_xx", "analytical_yy", "analytical_xy"), comparison)
    return math.sqrt(numerator / denominator), maximum / 1000.0


def lame_displacement_error(result):
    numerator, denominator, maximum = 0.0, 0.0, 0.0
    exact = []
    for x, y, ux, uy, weight in zip(result["x"], result["y"], result["u_x"], result["u_y"], result["dual_area"]):
        reference = lame_exact(x, y)
        exact.append((reference[0], reference[1]))
        error = math.hypot(ux - reference[0], uy - reference[1])
        numerator += weight * error ** 2
        denominator += weight * (reference[0] ** 2 + reference[1] ** 2)
        maximum = max(maximum, error)
    return math.sqrt(numerator / denominator), maximum, exact


def potential_errors(result):
    exact = [potential_exact(x, y, result["time"]) for x, y in zip(result["x"], result["y"])]
    numerator, denominator, maximum = 0.0, 0.0, 0.0
    for ux, uy, reference, weight in zip(result["u_x"], result["u_y"], exact, result["dual_area"]):
        error = math.hypot(ux - reference[0], uy - reference[1])
        numerator += weight * error ** 2
        denominator += weight * (reference[0] ** 2 + reference[1] ** 2)
        maximum = max(maximum, error)
    return math.sqrt(numerator / denominator), maximum, exact


def potential_history_error(item):
    rows = probe_rows(item)
    numerator, denominator = 0.0, 0.0
    for row in rows:
        time = float(row["time"])
        exact = potential_exact(0.25, 0.25, time)
        numerator += (float(row["u_x"]) - exact[0]) ** 2 + (float(row["u_y"]) - exact[1]) ** 2
        denominator += exact[0] ** 2 + exact[1] ** 2
    return math.sqrt(numerator / denominator)


def analyze(item, failures):
    result = read_nodal_tecplot(result_path(item))
    area_error, gradient_sum = geometry_metrics(item)
    residual, force_balance, energy_drift = summary_metrics(item)
    row = {"case": item["name"], "family": item["family"], "level": item["level"],
           "h": item["h"], "steps": item["steps"] or "", "nodes": len(result["x"]), "cells": len(result["cells"]),
           "time": result["time"], "displacement_l2": "", "displacement_linf": "", "stress_l2": "",
           "stress_linf_normalized": "", "stress_concentration": "", "scf_error_percent": "",
           "history_l2": "", "frequency_relative_error": "", "energy_drift": energy_drift,
           "observed_order_displacement": "", "observed_order_history": "", "observed_order_stress": "",
           "max_area_error": area_error,
           "max_gradient_sum": gradient_sum, "residual_norm": residual,
           "force_balance_relative": "" if item["family"] == "potential" else force_balance}
    if area_error > 1e-9 or gradient_sum > 1e-8 or residual > 1e-8:
        failures.append(f"{item['name']}: geometry or equilibrium gate failed")
    if item["family"] in ("lame", "kirsch"):
        stress_l2, stress_linf = cell_stress_errors(item)
        row["stress_l2"], row["stress_linf_normalized"] = stress_l2, stress_linf
        if force_balance > 1e-8:
            failures.append(f"{item['name']}: reaction balance gate failed")
        if item["family"] == "lame":
            displacement_l2, displacement_linf, exact = lame_displacement_error(result)
            row["displacement_l2"], row["displacement_linf"] = displacement_l2, displacement_linf
            if displacement_l2 > 0.03 or stress_l2 > 0.12:
                failures.append(f"{item['name']}: Lame accuracy gate failed")
            if item["name"] == "lame_medium":
                contour_svg(FIGURES / "elastic_lame_contour.svg", result,
                            [("Numerical", result["displacement_magnitude"], "|u| [m]", False),
                             ("Analytical", [math.hypot(*entry) for entry in exact], "|u| [m]", False)],
                            "Lame quarter-cylinder radial displacement")
                bottom = sorted(({"r": result["x"][node], "u": math.hypot(result["u_x"][node], result["u_y"][node]),
                                  "radial": result["sigma_xx"][node], "hoop": result["sigma_yy"][node]}
                                 for node in range(len(result["x"])) if abs(result["y"][node]) < 1e-10),
                                key=lambda entry: entry["r"])
                write_rows(DATA / "lame_radial_profiles.csv", ("r", "u", "radial", "hoop"), bottom)
                line_svg(FIGURES / "elastic_lame_profiles.svg", [
                    {"points": [(entry["r"], entry["radial"] / 1000.0) for entry in bottom], "label": "Numerical sigma_rr", "color": "#2166ac"},
                    {"points": [(entry["r"], entry["hoop"] / 1000.0) for entry in bottom], "label": "Numerical sigma_theta", "color": "#ef8a62"},
                    {"points": [(entry["r"], lame_exact(entry["r"], 0.0)[3] / 1000.0) for entry in bottom], "label": "Exact sigma_rr", "color": "#2166ac", "dash": "6 3"},
                    {"points": [(entry["r"], lame_exact(entry["r"], 0.0)[4] / 1000.0) for entry in bottom], "label": "Exact sigma_theta", "color": "#b2182b", "dash": "3 2"},
                ], "Lame cylinder radial and hoop stress", "radius r [m]", "stress [kPa]", legend_left=True)
        else:
            top = min(range(len(result["x"])), key=lambda node: result["x"][node] ** 2 + (result["y"][node] - 0.1) ** 2)
            scf = result["sigma_xx"][top] / 1000.0
            row["stress_concentration"] = scf
            row["scf_error_percent"] = 100.0 * (scf - 3.0) / 3.0
            if stress_l2 > 0.20 or (item["name"] == "kirsch_fine" and (scf < 2.6 or stress_l2 > 0.001)):
                failures.append(f"{item['name']}: Kirsch stress/SCF gate failed")
            if item["name"] == "kirsch_medium":
                exact = [kirsch_stress(x, y)[0] for x, y in zip(result["x"], result["y"])]
                contour_svg(FIGURES / "elastic_kirsch_contour.svg", result,
                            [("Numerical", result["sigma_xx"], "sigma_xx [Pa]", True),
                             ("Analytical", exact, "sigma_xx [Pa]", True)],
                            "Kirsch plate with a circular hole")
                left = sorted(({"y": result["y"][node], "numerical": result["sigma_xx"][node],
                                "analytical": kirsch_stress(0.0, result["y"][node])[0]}
                               for node in range(len(result["x"])) if abs(result["x"][node]) < 1e-10),
                              key=lambda entry: entry["y"])
                write_rows(DATA / "kirsch_symmetry_profile.csv", ("y", "numerical", "analytical"), left)
                line_svg(FIGURES / "elastic_kirsch_profile.svg", [
                    {"points": [(entry["y"] / 0.1, entry["numerical"] / 1000.0) for entry in left], "label": "Numerical", "color": "#2166ac"},
                    {"points": [(entry["y"] / 0.1, entry["analytical"] / 1000.0) for entry in left], "label": "Kirsch analytical", "color": "#b2182b", "dash": "6 3"},
                ], "Normal stress on the vertical symmetry boundary", "y / a", "sigma_xx / S", legend_left=True)
    else:
        displacement_l2, displacement_linf, exact = potential_errors(result)
        history_l2 = potential_history_error(item)
        frequency = measured_frequency(probe_rows(item))
        row["displacement_l2"], row["displacement_linf"], row["history_l2"] = displacement_l2, displacement_linf, history_l2
        row["frequency_relative_error"] = (frequency - POTENTIAL_OMEGA) / POTENTIAL_OMEGA
        if displacement_l2 > 0.02 or history_l2 > 0.10 or abs(row["frequency_relative_error"]) > 0.03:
            failures.append(f"{item['name']}: potential-mode accuracy gate failed")
        if abs(energy_drift) > 1e-6:
            failures.append(f"{item['name']}: energy gate failed")
        if item["name"] == "potential_medium":
            contour_svg(FIGURES / "elastic_potential_contour.svg", result,
                        [("Numerical", result["u_x"], "u_x [m]", True),
                         ("Analytical", [entry[0] for entry in exact], "u_x [m]", True)],
                        "Two-dimensional potential mode after one period")
            line = sorted(({"x": result["x"][node], "numerical": result["u_y"][node],
                            "analytical": exact[node][1]} for node in range(len(result["x"]))
                           if abs(result["y"][node] - 0.25) < 1e-10), key=lambda entry: entry["x"])
            write_rows(DATA / "potential_profile.csv", ("x", "numerical", "analytical"), line)
            line_svg(FIGURES / "elastic_potential_profile.svg", [
                {"points": [(entry["x"], entry["numerical"]) for entry in line], "label": "Numerical u_y", "color": "#2166ac"},
                {"points": [(entry["x"], entry["analytical"]) for entry in line], "label": "Analytical u_y", "color": "#b2182b", "dash": "6 3"},
            ], "Potential-mode displacement at y = 0.25", "x [m]", "u_y [m]")
            history = probe_rows(item)
            line_svg(FIGURES / "elastic_potential_history.svg", [
                {"points": [(float(row["time"]), float(row["u_x"])) for row in history], "label": "Numerical u_x", "color": "#2166ac"},
                {"points": [(float(row["time"]), float(row["u_y"])) for row in history], "label": "Numerical u_y", "color": "#ef8a62"},
                {"points": [(float(row["time"]), potential_exact(0.25, 0.25, float(row["time"]))[0]) for row in history], "label": "Analytical u_x = u_y", "color": "#b2182b", "dash": "6 3"},
            ], "Two-component displacement probe history", "time [s]", "displacement [m]", legend_left=True)
    return row


def convergence_analysis(rows, failures):
    for family in ("lame", "kirsch", "potential"):
        group = sorted((row for row in rows if row["family"] == family), key=lambda row: row["h"], reverse=True)
        for fine, coarse in zip(group[1:], group):
            refinement = math.log(coarse["h"] / fine["h"], 2.0)
            if family != "kirsch":
                fine["observed_order_displacement"] = math.log(coarse["displacement_l2"] / fine["displacement_l2"], 2.0) / refinement
            fine["observed_order_stress"] = math.log(coarse["stress_l2"] / fine["stress_l2"], 2.0) / refinement if family != "potential" else ""
        if family != "potential" and not 1.5 <= group[-1]["observed_order_stress"] <= 2.5:
            failures.append(f"{family}: non-second-order stress convergence {group[-1]['observed_order_stress']}")
        if family == "lame" and not 1.5 <= group[-1]["observed_order_displacement"] <= 2.5:
            failures.append(f"lame: non-second-order displacement convergence")
        if family == "kirsch":
            concentrations = [row["stress_concentration"] for row in group]
            if any(fine <= coarse for coarse, fine in zip(concentrations, concentrations[1:])):
                failures.append("kirsch: smoothed stress concentration did not increase under refinement")
        if family == "potential":
            history = sorted(group, key=lambda row: row["h"], reverse=True)
            orders = [math.log(coarse["history_l2"] / fine["history_l2"], 2.0) / math.log(coarse["h"] / fine["h"], 2.0)
                      for fine, coarse in zip(history[1:], history)]
            for fine, order in zip(history[1:], orders):
                fine["observed_order_history"] = order
            if not all(1.5 <= order <= 2.5 for order in orders):
                failures.append(f"potential: non-second-order history convergence {orders}")
        if family != "potential":
            line_svg(FIGURES / f"elastic_{family}_convergence.svg", [
                {"points": [(row["h"], row["stress_l2"]) for row in group],
                 "markers": [(row["h"], row["stress_l2"]) for row in group], "label": "Stress L2", "color": "#2166ac"},
            ], f"{family.capitalize()} stress refinement", "characteristic radial spacing [m]", "relative stress L2", log_x=True, log_y=True)
        else:
            line_svg(FIGURES / "elastic_potential_convergence.svg", [
                {"points": [(row["h"], row["history_l2"]) for row in group],
                 "markers": [(row["h"], row["history_l2"]) for row in group], "label": "History L2", "color": "#2166ac"},
            ], "Two-dimensional potential-mode refinement", "mesh spacing h [m]", "relative history L2", log_x=True, log_y=True)


def main():
    parser = argparse.ArgumentParser(description="Run and analyze curved and fully 2D elastic benchmarks")
    parser.add_argument("--run", action="store_true", help="Generate meshes and run every extended elasticity case")
    args = parser.parse_args()
    if args.run:
        subprocess.run(["python3", str(ROOT / "generate_elastic_meshes.py")], cwd=PROJECT, check=True)
        for item in CASES:
            print(f"\n=== {item['name']} ===", flush=True)
            subprocess.run([str(PROJECT / "multiphysics"), str(item["input"])], cwd=PROJECT, check=True)
    failures = []
    rows = [analyze(item, failures) for item in CASES]
    convergence_analysis(rows, failures)
    fieldnames = ("case", "family", "level", "h", "steps", "nodes", "cells", "time", "displacement_l2",
                  "displacement_linf", "stress_l2", "stress_linf_normalized", "stress_concentration",
                  "scf_error_percent", "history_l2", "frequency_relative_error", "energy_drift",
                  "observed_order_displacement", "observed_order_history", "observed_order_stress", "max_area_error", "max_gradient_sum",
                  "residual_norm", "force_balance_relative")
    write_rows(OUTPUT / "elastic_extended_metrics.csv", fieldnames, rows)
    if failures:
        for failure in failures:
            print(f"FAIL: {failure}")
        raise SystemExit(1)
    print(f"Extended elastic validation passed: {len(rows)} runs; metrics and figures written to {OUTPUT}")


if __name__ == "__main__":
    main()
