#!/usr/bin/env python3
import argparse
import math
import subprocess

from validate_acoustic import (ROOT, PROJECT, OUTPUT, FIGURES, PI, CASES as BASE_CASES,
                               case, read_rows, write_rows, result_path, read_nodal_tecplot,
                               error_metrics, probe_rows, measured_frequency, pulse_step,
                               comparison_data, contour_svg, line_svg)


OBLIQUE_CASES = [
    case("oblique_coarse", "acoustic_oblique", "coarse.in", "oblique_coarse", "oblique", "coarse", 0.1),
    case("oblique_medium", "acoustic_oblique", "case.in", "oblique", "oblique", "medium", 0.05),
    case("oblique_fine", "acoustic_oblique", "fine.in", "oblique_fine", "oblique", "fine", 0.025),
]
FEM_CASES = [
    case("cavity_fem", "acoustic_cavity", "fem.in", "cavity_fem", "cavity", "medium", 0.05),
    case("cavity_fem_triangles", "acoustic_cavity", "fem_triangles.in", "cavity_fem_triangles", "triangles"),
    case("cavity_fem_quadrilaterals", "acoustic_cavity", "fem_quadrilaterals.in", "cavity_fem_quadrilaterals", "quadrilaterals"),
    case("cavity_fem_newmark", "acoustic_cavity", "fem_newmark.in", "cavity_fem_newmark", "newmark"),
    case("plane_fem", "acoustic_plane_wave", "fem.in", "plane_wave_fem", "plane", "medium", 0.025),
    case("convected_fem", "acoustic_convected", "fem.in", "convected_fem", "convected", "medium", 0.025),
    case("absorbing_fem", "acoustic_absorbing", "fem.in", "absorbing_fem", "absorbing"),
    case("oblique_fem", "acoustic_oblique", "fem.in", "oblique_fem", "oblique", "medium", 0.05),
]
BASE_BY_NAME = {item["name"]: item for item in BASE_CASES + OBLIQUE_CASES}
FEM_BY_NAME = {item["name"]: item for item in FEM_CASES}
COMPARISONS = [
    ("cavity_medium", "cavity_fem"),
    ("cavity_triangles", "cavity_fem_triangles"),
    ("cavity_quadrilaterals", "cavity_fem_quadrilaterals"),
    ("cavity_newmark", "cavity_fem_newmark"),
    ("plane_medium", "plane_fem"),
    ("convected_medium", "convected_fem"),
    ("absorbing", "absorbing_fem"),
    ("oblique_medium", "oblique_fem"),
]


def oblique_exact(x, y, time):
    return math.sin(2.0 * PI * (0.6 * x + 0.8 * y) - 2.0 * PI * 1.04 * time + 0.2)


def oblique_metrics(result):
    exact = [oblique_exact(x, y, result["time"]) for x, y in zip(result["x"], result["y"])]
    weights = result["dual_area"]
    numerator = sum(w * (p - reference) ** 2 for w, p, reference in zip(weights, result["p"], exact))
    denominator = sum(w * reference ** 2 for w, reference in zip(weights, exact))
    return {"l2_relative": math.sqrt(numerator / denominator),
            "linf_absolute": max(abs(p - reference) for p, reference in zip(result["p"], exact)),
            "exact": exact}


def field_metrics(spec, result):
    return oblique_metrics(result) if spec["family"] == "oblique" else error_metrics(result, spec["family"])


def metadata(spec, expected, failures):
    summary = read_rows(spec["directory"] / "results" / f"{spec['stem']}_summary.csv")[-1]
    geometry = read_rows(spec["directory"] / "results" / f"{spec['stem']}_geometry.csv")
    area = sum(float(row["area"]) for row in geometry)
    area_error = max(float(row["area_error"]) for row in geometry)
    nodal_area_error = abs(float(summary["nodal_area_sum"]) - area) / area
    asymmetry = float(summary["stiffness_relative_asymmetry"])
    if summary["discretization"] != expected:
        failures.append(f"{spec['name']}: expected {expected}, got {summary['discretization']}")
    if area_error > 1e-9 or nodal_area_error > 1e-10:
        failures.append(f"{spec['name']}: area or nodal-weight gate failed")
    if expected == "finite_element" and asymmetry > 1e-10:
        failures.append(f"{spec['name']}: FEM stiffness is not symmetric ({asymmetry:.4g})")
    return {"case": spec["name"], "discretization": summary["discretization"],
            "max_area_error": area_error, "nodal_area_relative_error": nodal_area_error,
            "stiffness_relative_asymmetry": asymmetry}


def base_metadata(failures):
    rows = [metadata(item, "median_dual", failures) for item in BASE_CASES + OBLIQUE_CASES]
    write_rows(OUTPUT / "acoustic_fvm_metadata_metrics.csv",
               ("case", "discretization", "max_area_error", "nodal_area_relative_error",
                "stiffness_relative_asymmetry"), rows)


def analyze_oblique(spec, failures):
    summary = read_rows(spec["directory"] / "results" / f"{spec['stem']}_summary.csv")
    result = read_nodal_tecplot(result_path(spec))
    metrics = oblique_metrics(result)
    frequency = measured_frequency(probe_rows(spec))
    phase_speed = frequency / (2.0 * PI)
    energy0 = float(summary[0]["energy"])
    energy_drift = (float(summary[-1]["energy"]) - energy0) / max(abs(energy0), 1e-14)
    error_limit = 0.12 if spec["level"] == "coarse" else 0.06
    if metrics["l2_relative"] > error_limit or abs(phase_speed - 1.04) > 0.03:
        failures.append(f"{spec['name']}: oblique field or phase-speed gate failed")
    row = {"case": spec["name"], "level": spec["level"], "h": spec["h"],
           "nodes": len(result["x"]), "cells": len(result["cells"]), "time": result["time"],
           "l2_relative": metrics["l2_relative"], "linf_absolute": metrics["linf_absolute"],
           "phase_speed": phase_speed, "frequency_relative_error": (frequency - 2.0 * PI * 1.04) / (2.0 * PI * 1.04),
           "energy_drift": energy_drift, "observed_order": ""}
    if spec["name"] == "oblique_medium":
        line = comparison_data(spec, result, metrics["exact"])
        contour_svg(FIGURES / "acoustic_oblique_contour.svg", result, metrics["exact"],
                    f"Oblique plane wave in a non-aligned mean flow at t = {result['time']:.6g}")
        line_svg(FIGURES / "acoustic_oblique_line.svg", [
            {"points": [(float(item["x"]), float(item["numerical"])) for item in line], "label": "Numerical", "color": "#2166ac"},
            {"points": [(float(item["x"]), float(item["analytical"])) for item in line], "label": "Analytical", "color": "#b2182b", "dash": "6 3"},
        ], "Oblique plane-wave centreline", "x", "pressure")
    return row


def oblique_convergence(rows, failures):
    group = sorted(rows, key=lambda row: row["h"], reverse=True)
    for fine, coarse in zip(group[1:], group):
        fine["observed_order"] = math.log(coarse["l2_relative"] / fine["l2_relative"]) / math.log(2.0)
    if not 1.5 <= group[-1]["observed_order"] <= 2.5:
        failures.append(f"oblique: expected second-order convergence, got {group[-1]['observed_order']:.4g}")
    line_svg(FIGURES / "acoustic_oblique_convergence.svg", [
        {"points": [(row["h"], row["l2_relative"]) for row in group], "label": "Relative L2 error", "color": "#2166ac"},
    ], "Oblique plane-wave grid/time refinement", "mesh spacing h", "relative L2 error")


def reflection_ratio(spec):
    history = [(float(row["time"]), float(row["p"])) for row in probe_rows(spec)]
    incident = max(abs(p) for t, p in history if 2.0 <= t <= 2.9)
    reflected = max(abs(p) for t, p in history if t >= 3.1)
    return reflected / incident


def comparison_row(fvm_name, fem_name, failures):
    fvm_spec = BASE_BY_NAME[fvm_name]
    fem_spec = FEM_BY_NAME[fem_name]
    fvm_summary = read_rows(fvm_spec["directory"] / "results" / f"{fvm_spec['stem']}_summary.csv")
    fem_summary = read_rows(fem_spec["directory"] / "results" / f"{fem_spec['stem']}_summary.csv")
    fvm_step = pulse_step(fvm_summary) if fvm_spec["family"] == "absorbing" else None
    fem_step = pulse_step(fem_summary) if fem_spec["family"] == "absorbing" else None
    fvm = read_nodal_tecplot(result_path(fvm_spec, fvm_step))
    fem = read_nodal_tecplot(result_path(fem_spec, fem_step))
    coordinate_difference = max(math.hypot(x - xd, y - yd)
                                for x, y, xd, yd in zip(fvm["x"], fvm["y"], fem["x"], fem["y"]))
    difference = max(abs(p - pd) for p, pd in zip(fvm["p"], fem["p"]))
    fvm_error = field_metrics(fvm_spec, fvm)
    fem_error = field_metrics(fem_spec, fem)
    fvm_info = metadata(fvm_spec, "median_dual", failures)
    fem_info = metadata(fem_spec, "finite_element", failures)
    if coordinate_difference > 1e-12:
        failures.append(f"{fvm_name}: FVM/FEM mesh mismatch")
    if fvm_name == "cavity_triangles" and difference > 1e-11:
        failures.append(f"CST FVM/FEM equivalence failed ({difference:.4g})")
    row = {"case": fvm_name, "family": fvm_spec["family"],
           "max_nodal_pressure_difference": difference,
           "fvm_l2": fvm_error["l2_relative"], "fem_l2": fem_error["l2_relative"],
           "fvm_asymmetry": fvm_info["stiffness_relative_asymmetry"],
           "fem_asymmetry": fem_info["stiffness_relative_asymmetry"],
           "fvm_reflection_ratio": "", "fem_reflection_ratio": ""}
    if fvm_spec["family"] == "absorbing":
        fvm_ratio = reflection_ratio(fvm_spec)
        fem_ratio = reflection_ratio(fem_spec)
        row["fvm_reflection_ratio"], row["fem_reflection_ratio"] = fvm_ratio, fem_ratio
        if fvm_ratio > 0.08 or fem_ratio > 0.08:
            failures.append("FVM/FEM absorbing reflection gate failed")
    return row


def comparison_figure(rows):
    selected = [next(row for row in rows if row["case"] == name)
                for name in ("cavity_medium", "plane_medium", "convected_medium", "oblique_medium")]
    line_svg(FIGURES / "acoustic_fvm_fem_comparison.svg", [
        {"points": [(index, row["fvm_l2"]) for index, row in enumerate(selected)],
         "label": "Median-dual FVM", "color": "#2166ac"},
        {"points": [(index, row["fem_l2"]) for index, row in enumerate(selected)],
         "label": "Galerkin FEM", "color": "#b2182b", "dash": "6 3"},
    ], "Medium-grid FVM vs. FEM relative L2 errors (cavity, plane, convected, oblique)",
    "case index", "relative L2 error")


def main():
    parser = argparse.ArgumentParser(description="Validate median-dual FVM acoustics and compare against Galerkin FEM")
    parser.add_argument("--run", action="store_true", help="Generate meshes and run oblique and FEM comparison cases")
    args = parser.parse_args()
    if args.run:
        subprocess.run(["python3", str(ROOT / "generate_acoustic_meshes.py")], cwd=PROJECT, check=True)
        for spec in OBLIQUE_CASES + FEM_CASES:
            print(f"\n=== {spec['name']} ===", flush=True)
            subprocess.run([str(PROJECT / "multiphysics"), str(spec["input"])], cwd=PROJECT, check=True)
    failures = []
    base_metadata(failures)
    oblique_rows = [analyze_oblique(spec, failures) for spec in OBLIQUE_CASES]
    oblique_convergence(oblique_rows, failures)
    rows = [comparison_row(fvm, fem, failures) for fvm, fem in COMPARISONS]
    write_rows(OUTPUT / "acoustic_oblique_metrics.csv",
               ("case", "level", "h", "nodes", "cells", "time", "l2_relative", "linf_absolute",
                "phase_speed", "frequency_relative_error", "energy_drift", "observed_order"), oblique_rows)
    write_rows(OUTPUT / "acoustic_fvm_fem_comparison_metrics.csv",
               ("case", "family", "max_nodal_pressure_difference", "fvm_l2", "fem_l2",
                "fvm_asymmetry", "fem_asymmetry", "fvm_reflection_ratio", "fem_reflection_ratio"), rows)
    comparison_figure(rows)
    if failures:
        for failure in failures:
            print(f"FAIL: {failure}")
        raise SystemExit(1)
    print(f"Acoustic FVM/FEM comparison passed: {len(BASE_CASES)} base cases, {len(OBLIQUE_CASES)} oblique cases, "
          f"and {len(FEM_CASES)} FEM comparison runs")


if __name__ == "__main__":
    main()
