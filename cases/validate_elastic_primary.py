#!/usr/bin/env python3
import argparse
import math
import subprocess

from validate_elastic import (ROOT, PROJECT, OUTPUT, FIGURES, CASES as BASE_CASES,
                              spec, read_rows, write_rows, read_nodal_tecplot, contour_svg, line_svg,
                              result_path as base_result_path, field_errors, summary_metrics)
from validate_elastic_extended import CASES as EXTENDED_CASES


RUN_CASES = [
    spec("shear", "shear", "elastic_shear_patch", "case.in", "shear"),
    spec("rigid_body", "rigid_body", "elastic_rigid_body", "case.in", "rigid_body"),
    spec("patch_fem", "patch", "elastic_patch", "fem.in", "patch_fem"),
]
for level, input_name, h in (("coarse", "coarse.in", 0.006), ("medium", "case.in", 0.003),
                             ("fine", "fine.in", 0.0015), ("refined", "refined.in", 0.00075),
                             ("triangles", "triangles.in", 0.0015)):
    RUN_CASES.append(spec(f"cook_fem_{level}", "cook_triangles" if level == "triangles" else "cook",
                          "elastic_cook", f"fem_{level}.in", f"cook_fem_{level}", level, h))
RUN_CASES.append(spec("longitudinal_fem", "longitudinal", "elastic_longitudinal", "fem.in",
                      "longitudinal_fem", "medium", 0.0625, 80))

BASE_BY_NAME = {item["name"]: item for item in BASE_CASES}
RUN_BY_NAME = {item["name"]: item for item in RUN_CASES}
COMPARISONS = [
    ("patch", "patch_fem"),
    ("cook_coarse", "cook_fem_coarse"),
    ("cook_medium", "cook_fem_medium"),
    ("cook_fine", "cook_fem_fine"),
    ("cook_refined", "cook_fem_refined"),
    ("cook_triangles", "cook_fem_triangles"),
    ("longitudinal_medium", "longitudinal_fem"),
]


def result_path(item):
    if item["family"] not in ("rigid_body", "longitudinal"):
        return item["directory"] / "results" / f"{item['stem']}.plt"
    rows = read_rows(item["directory"] / "results" / f"{item['stem']}_summary.csv")
    return item["directory"] / "results" / f"{item['stem']}_{len(rows) - 1}.plt"


def metadata(item, expected, failures):
    summary = read_rows(item["directory"] / "results" / f"{item['stem']}_summary.csv")[-1]
    geometry = read_rows(item["directory"] / "results" / f"{item['stem']}_geometry.csv")
    area = sum(float(row["area"]) for row in geometry)
    area_error = max(float(row["area_error"]) for row in geometry)
    nodal_area_error = abs(float(summary["nodal_area_sum"]) - area) / area
    asymmetry = float(summary["stiffness_relative_asymmetry"])
    residual = float(summary["residual_norm"])
    if summary["discretization"] != expected:
        failures.append(f"{item['name']}: expected {expected}, got {summary['discretization']}")
    if area_error > 1e-9 or nodal_area_error > 1e-10 or residual > 1e-8:
        failures.append(f"{item['name']}: area, nodal-weight, or equilibrium gate failed")
    if expected == "finite_element" and asymmetry > 1e-10:
        failures.append(f"{item['name']}: FEM stiffness is not symmetric ({asymmetry:.4g})")
    return {"case": item["name"], "discretization": summary["discretization"],
            "max_area_error": area_error, "nodal_area_relative_error": nodal_area_error,
            "stiffness_relative_asymmetry": asymmetry, "residual_norm": residual,
            "total_mass": float(summary["total_mass"])}


def base_metadata(failures):
    rows = [metadata(item, "median_dual", failures) for item in BASE_CASES + EXTENDED_CASES]
    write_rows(OUTPUT / "elastic_fvm_metadata_metrics.csv",
               ("case", "discretization", "max_area_error", "nodal_area_relative_error",
                "stiffness_relative_asymmetry", "residual_norm", "total_mass"), rows)
    return rows


def tip_displacement(result):
    tip = min(range(len(result["x"])), key=lambda node: (result["x"][node] - 0.048) ** 2 +
              (result["y"][node] - 0.060) ** 2)
    return result["u_y"][tip]


def comparison_row(fvm_name, fem_name, failures):
    fvm_item = BASE_BY_NAME[fvm_name]
    fem_item = RUN_BY_NAME[fem_name]
    fvm = read_nodal_tecplot(base_result_path(fvm_item))
    fem = read_nodal_tecplot(result_path(fem_item))
    if len(fvm["x"]) != len(fem["x"]):
        failures.append(f"{fvm_name}: FVM/FEM node-count mismatch")
    coordinate_difference = max(math.hypot(x - xd, y - yd)
                                for x, y, xd, yd in zip(fvm["x"], fvm["y"], fem["x"], fem["y"]))
    difference = max(math.hypot(ux - ud, uy - vd) for ux, uy, ud, vd in
                     zip(fvm["u_x"], fvm["u_y"], fem["u_x"], fem["u_y"]))
    fvm_metadata = metadata(fvm_item, "median_dual", failures)
    fem_metadata = metadata(fem_item, "finite_element", failures)
    _, fvm_balance, _ = summary_metrics(fvm_item)
    _, fem_balance, _ = summary_metrics(fem_item)
    row = {"case": fvm_name, "family": fvm_item["family"], "level": fvm_item["level"],
           "cells": len(fvm["cells"]), "coordinate_max_difference": coordinate_difference,
           "max_nodal_displacement_difference": difference, "fvm_tip_uy": "", "fem_tip_uy": "",
           "fvm_l2": "", "fem_l2": "", "fvm_asymmetry": fvm_metadata["stiffness_relative_asymmetry"],
           "fem_asymmetry": fem_metadata["stiffness_relative_asymmetry"],
           "fvm_force_balance": fvm_balance, "fem_force_balance": fem_balance}
    if fvm_item["family"] == "longitudinal_grid":
        row["fvm_force_balance"], row["fem_force_balance"] = "", ""
    if coordinate_difference > 1e-12:
        failures.append(f"{fvm_name}: FVM/FEM meshes differ")
    if fvm_item["family"] in ("cook", "cook_triangles"):
        row["fvm_tip_uy"] = tip_displacement(fvm)
        row["fem_tip_uy"] = tip_displacement(fem)
        if fvm_balance > 1e-8 or fem_balance > 1e-8:
            failures.append(f"{fvm_name}: static reaction balance failed")
        if fvm_name == "cook_triangles" and difference > 1e-10:
            failures.append(f"CST FVM/FEM equivalence failed ({difference:.4g})")
    else:
        family = "patch" if fvm_item["family"] == "patch" else "longitudinal"
        fvm_l2 = field_errors(fvm, family)[0]
        fem_l2 = field_errors(fem, family)[0]
        row["fvm_l2"], row["fem_l2"] = fvm_l2, fem_l2
        if fvm_item["family"] == "patch" and max(fvm_l2, fem_l2) > 1e-10:
            failures.append("Mixed patch FVM/FEM analytical consistency failed")
    return row


def weighted_field_error(result, exact):
    numerator, denominator, maximum = 0.0, 0.0, 0.0
    for ux, uy, reference, weight in zip(result["u_x"], result["u_y"], exact, result["nodal_area"]):
        error = math.hypot(ux - reference[0], uy - reference[1])
        numerator += weight * error ** 2
        denominator += weight * (reference[0] ** 2 + reference[1] ** 2)
        maximum = max(maximum, error)
    return math.sqrt(numerator / denominator), maximum


def analyze_shear(failures):
    item = RUN_BY_NAME["shear"]
    result = read_nodal_tecplot(result_path(item))
    mu = 200000.0 / (2.0 * (1.0 + 0.25))
    exact = [(500.0 / mu * y, 0.0) for y in result["y"]]
    l2, linf = weighted_field_error(result, exact)
    cells = read_rows(item["directory"] / "results" / "shear_cells.csv")
    stress_error = max(max(abs(float(cell["sigma_xx"])), abs(float(cell["sigma_yy"])),
                           abs(float(cell["sigma_xy"]) - 500.0)) for cell in cells) / 500.0
    residual, force_balance, _ = summary_metrics(item)
    info = metadata(item, "median_dual", failures)
    if l2 > 1e-9 or stress_error > 1e-8 or force_balance > 1e-8:
        failures.append(f"shear: exact displacement, stress, or reaction gate failed ({l2:.3g}, {stress_error:.3g})")
    contour_svg(FIGURES / "elastic_fvm_shear_contour.svg", result,
                [("Vertex-centered FVM", result["u_x"], "u_x [m]", True),
                 ("Analytical simple shear", [entry[0] for entry in exact], "u_x [m]", True)],
                "Simple-shear patch test on a distorted mixed mesh (median-dual FVM)")
    return {"case": "shear", "displacement_l2": l2, "displacement_linf": linf,
            "stress_error": stress_error, "history_max_absolute_error": "", "final_strain_energy": "",
            "final_kinetic_energy": "", "total_mass": info["total_mass"], "residual_norm": residual,
            "force_balance_relative": force_balance}


def analyze_rigid_body(failures):
    item = RUN_BY_NAME["rigid_body"]
    result = read_nodal_tecplot(result_path(item))
    time = result["time"]
    acceleration = (0.5, -0.25)
    exact = [(0.5 * acceleration[0] * time ** 2, 0.5 * acceleration[1] * time ** 2)
             for _ in result["x"]]
    l2, linf = weighted_field_error(result, exact)
    history_error = 0.0
    history = []
    for row in read_rows(item["directory"] / "results" / "rigid_body_probe.csv"):
        t = float(row["time"])
        reference = (0.25 * t ** 2, -0.125 * t ** 2, 0.5 * t, -0.25 * t, 0.5, -0.25)
        numerical = tuple(float(row[name]) for name in ("u_x", "u_y", "v_x", "v_y", "a_x", "a_y"))
        history_error = max(history_error, *(abs(value - exact_value)
                                            for value, exact_value in zip(numerical, reference)))
        history.append((t, numerical, reference))
    cells = read_rows(item["directory"] / "results" / "rigid_body_cells.csv")
    stress_error = max(max(abs(float(cell[name])) for name in
                           ("strain_xx", "strain_yy", "strain_xy", "sigma_xx", "sigma_yy", "sigma_xy"))
                       for cell in cells)
    summary = read_rows(item["directory"] / "results" / "rigid_body_summary.csv")
    final = summary[-1]
    residual, _, _ = summary_metrics(item)
    info = metadata(item, "median_dual", failures)
    mass_error = abs(info["total_mass"] - 8.0)
    force_error = math.hypot(float(final["external_force_x"]) - 4.0,
                             float(final["external_force_y"]) + 2.0)
    strain = float(final["strain_energy"])
    kinetic = float(final["kinetic_energy"])
    if (l2 > 1e-10 or history_error > 1e-10 or stress_error > 1e-8 or mass_error > 1e-11 or
            force_error > 1e-10 or strain > 1e-12 or abs(kinetic - 0.05) > 1e-11):
        failures.append("rigid_body: analytical motion, zero strain, mass, load, or energy gate failed")
    line_svg(FIGURES / "elastic_primary_rigid_history.svg", [
        {"points": [(t, values[0]) for t, values, _ in history], "label": "Numerical u_x", "color": "#2166ac"},
        {"points": [(t, reference[0]) for t, _, reference in history], "label": "Exact u_x", "color": "#2166ac", "dash": "6 3"},
        {"points": [(t, values[1]) for t, values, _ in history], "label": "Numerical u_y", "color": "#b2182b"},
        {"points": [(t, reference[1]) for t, _, reference in history], "label": "Exact u_y", "color": "#b2182b", "dash": "6 3"},
    ], "Unconstrained rigid acceleration under uniform body force", "time [s]", "displacement [m]")
    return {"case": "rigid_body", "displacement_l2": l2, "displacement_linf": linf,
            "stress_error": stress_error, "history_max_absolute_error": history_error,
            "final_strain_energy": strain, "final_kinetic_energy": kinetic,
            "total_mass": info["total_mass"], "residual_norm": residual, "force_balance_relative": ""}


def comparison_figure(rows):
    group = sorted((row for row in rows if row["family"] == "cook"), key=lambda row: row["cells"])
    series = [
        {"points": [(math.sqrt(row["cells"]), 1000.0 * row["fvm_tip_uy"]) for row in group],
         "markers": [(math.sqrt(row["cells"]), 1000.0 * row["fvm_tip_uy"]) for row in group],
         "label": "Median-dual FVM Q4", "color": "#2166ac"},
        {"points": [(math.sqrt(row["cells"]), 1000.0 * row["fem_tip_uy"]) for row in group],
         "markers": [(math.sqrt(row["cells"]), 1000.0 * row["fem_tip_uy"]) for row in group],
         "label": "Galerkin FEM Q4", "color": "#ef8a62"},
        {"points": [(8.0, 32.24), (64.0, 32.24)], "label": "Published midpoint", "color": "#b2182b", "dash": "6 3"},
    ]
    line_svg(FIGURES / "elastic_fvm_fem_cook_comparison.svg", series,
             "Cook membrane: vertex-centered median-dual FVM vs. Galerkin FEM", "elements per side", "u_y [mm]")


def main():
    parser = argparse.ArgumentParser(description="Validate median-dual FVM elasticity and compare against Galerkin FEM")
    parser.add_argument("--run", action="store_true", help="Generate inputs and run FVM/FEM comparison cases")
    args = parser.parse_args()
    if args.run:
        subprocess.run(["python3", str(ROOT / "generate_elastic_meshes.py")], cwd=PROJECT, check=True)
        for item in RUN_CASES:
            print(f"\n=== {item['name']} ===", flush=True)
            subprocess.run([str(PROJECT / "multiphysics"), str(item["input"])], cwd=PROJECT, check=True)
    failures = []
    base_metadata(failures)
    rows = [comparison_row(fvm, fem, failures) for fvm, fem in COMPARISONS]
    additional = [analyze_shear(failures), analyze_rigid_body(failures)]
    write_rows(OUTPUT / "elastic_fvm_fem_comparison_metrics.csv",
               ("case", "family", "level", "cells", "coordinate_max_difference", "max_nodal_displacement_difference",
                "fvm_tip_uy", "fem_tip_uy", "fvm_l2", "fem_l2", "fvm_asymmetry", "fem_asymmetry",
                "fvm_force_balance", "fem_force_balance"), rows)
    write_rows(OUTPUT / "elastic_fvm_additional_metrics.csv",
               ("case", "displacement_l2", "displacement_linf", "stress_error", "history_max_absolute_error",
                "final_strain_energy", "final_kinetic_energy", "total_mass", "residual_norm",
                "force_balance_relative"), additional)
    comparison_figure(rows)
    if failures:
        for failure in failures:
            print(f"FAIL: {failure}")
        raise SystemExit(1)
    print(f"FVM/FEM comparison validation passed: {len(BASE_CASES) + len(EXTENDED_CASES)} median-dual FVM base cases, "
          f"{len(additional)} additional FVM analytical cases, and {len(RUN_CASES) - len(additional)} FEM comparison runs")


if __name__ == "__main__":
    main()
