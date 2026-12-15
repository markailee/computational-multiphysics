#!/usr/bin/env python3
import argparse
import csv
import math
import re
import subprocess
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parent
OUTPUT = PROJECT / "validation"
DATA = OUTPUT / "data"
FIGURES = OUTPUT / "figures"
PI = math.pi
AMPLITUDE = 0.001
WAVE_SPEED = math.sqrt(120.0)
OMEGA = WAVE_SPEED * PI / 4.0
PERIOD = 2.0 * PI / OMEGA


def spec(name, family, directory, input_name, stem, level="", h=None, steps=None):
    return {"name": name, "family": family, "directory": ROOT / directory,
            "input": ROOT / directory / input_name, "stem": stem,
            "level": level, "h": h, "steps": steps}


CASES = [
    spec("patch", "patch", "elastic_patch", "case.in", "patch"),
    spec("cook_coarse", "cook", "elastic_cook", "coarse.in", "cook_coarse", "coarse", 0.006),
    spec("cook_medium", "cook", "elastic_cook", "case.in", "cook_medium", "medium", 0.003),
    spec("cook_fine", "cook", "elastic_cook", "fine.in", "cook_fine", "fine", 0.0015),
    spec("cook_refined", "cook", "elastic_cook", "refined.in", "cook_refined", "refined", 0.00075),
    spec("cook_triangles", "cook_triangles", "elastic_cook", "triangles.in", "cook_triangles", "triangles", 0.0015),
    spec("longitudinal_coarse", "longitudinal_grid", "elastic_longitudinal", "coarse.in", "longitudinal_coarse", "coarse", 0.125, 40),
    spec("longitudinal_medium", "longitudinal_grid", "elastic_longitudinal", "case.in", "longitudinal_medium", "medium", 0.0625, 80),
    spec("longitudinal_fine", "longitudinal_grid", "elastic_longitudinal", "fine.in", "longitudinal_fine", "fine", 0.03125, 160),
    spec("longitudinal_dt20", "longitudinal_time", "elastic_longitudinal", "dt20.in", "longitudinal_dt20", "20", 0.03125, 20),
    spec("longitudinal_dt40", "longitudinal_time", "elastic_longitudinal", "dt40.in", "longitudinal_dt40", "40", 0.03125, 40),
    spec("longitudinal_dt80", "longitudinal_time", "elastic_longitudinal", "dt80.in", "longitudinal_dt80", "80", 0.03125, 80),
    spec("longitudinal_dt160", "longitudinal_time", "elastic_longitudinal", "dt160.in", "longitudinal_dt160", "160", 0.03125, 160),
]


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write_rows(path, fieldnames, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def result_path(item):
    if item["family"] in ("patch", "cook", "cook_triangles"):
        return item["directory"] / "results" / f"{item['stem']}.plt"
    summary = read_rows(item["directory"] / "results" / f"{item['stem']}_summary.csv")
    return item["directory"] / "results" / f"{item['stem']}_{len(summary) - 1}.plt"


def read_nodal_tecplot(path):
    with path.open(encoding="utf-8") as stream:
        line = ""
        while not line.startswith("VARIABLES"):
            line = stream.readline()
            if not line:
                raise ValueError(f"No variables in {path}")
        names = re.findall(r'"([^"]+)"', line)
        result = {"cells": [], "time": 0.0}
        for zone_line in stream:
            if not zone_line.startswith("ZONE"):
                continue
            node_count = int(re.search(r"\bN=(\d+)", zone_line).group(1))
            element_count = int(re.search(r"\bE=(\d+)", zone_line).group(1))
            result["time"] = float(re.search(r"SOLUTIONTIME=([0-9.eE+-]+)", zone_line).group(1))
            blocks = [[float(stream.readline()) for _ in range(node_count)] for _ in names]
            if "x" not in result:
                for name, values in zip(names, blocks):
                    result[name.lower()] = values
            cell_size = 3 if "FETRIANGLE" in zone_line else 4
            for _ in range(element_count):
                connectivity = tuple(int(value) - 1 for value in stream.readline().split())
                if len(connectivity) != cell_size:
                    raise ValueError(f"Invalid connectivity in {path}")
                result["cells"].append(connectivity)
    for name in ("x", "y", "u_x", "u_y", "dual_area"):
        if name not in result:
            raise ValueError(f"Missing field {name} in {path}")
    return result


def exact_displacement(family, x, y, time):
    if family == "patch":
        return 0.005 * x, -0.00125 * y
    return AMPLITUDE * math.sin(PI * x / 4.0) * math.cos(OMEGA * time), 0.0


def field_errors(result, family):
    exact = [exact_displacement(family, x, y, result["time"]) for x, y in zip(result["x"], result["y"])]
    numerator = 0.0
    denominator = 0.0
    maximum = 0.0
    for x, y, weight, ux, uy, reference in zip(result["x"], result["y"], result["dual_area"],
                                               result["u_x"], result["u_y"], exact):
        error = math.hypot(ux - reference[0], uy - reference[1])
        numerator += weight * error ** 2
        denominator += weight * (reference[0] ** 2 + reference[1] ** 2)
        maximum = max(maximum, error)
    return math.sqrt(numerator / denominator), maximum, exact


def summary_metrics(item):
    row = read_rows(item["directory"] / "results" / f"{item['stem']}_summary.csv")[-1]
    external = math.hypot(float(row["external_force_x"]), float(row["external_force_y"]))
    imbalance = math.hypot(float(row["external_force_x"]) + float(row["reaction_force_x"]),
                           float(row["external_force_y"]) + float(row["reaction_force_y"]))
    energy0 = read_rows(item["directory"] / "results" / f"{item['stem']}_summary.csv")[0]["total_energy"]
    drift = (float(row["total_energy"]) - float(energy0)) / max(abs(float(energy0)), 1e-30)
    return float(row["residual_norm"]), imbalance / max(external, 1e-30), drift


def geometry_metrics(item):
    rows = read_rows(item["directory"] / "results" / f"{item['stem']}_geometry.csv")
    return max(float(row["area_error"]) for row in rows), max(float(row["gradient_sum"]) for row in rows)


def probe_rows(item):
    return read_rows(item["directory"] / "results" / f"{item['stem']}_probe.csv")


def measured_frequency(rows):
    crossings = []
    previous_t = None
    previous_u = None
    for row in rows:
        time = float(row["time"])
        value = float(row["u_x"])
        if previous_u is not None and previous_u * value < 0.0:
            fraction = previous_u / (previous_u - value)
            crossings.append(previous_t + fraction * (time - previous_t))
        previous_t, previous_u = time, value
    if len(crossings) < 2:
        return math.nan
    return PI * (len(crossings) - 1) / (crossings[-1] - crossings[0])


def color(value):
    value = min(1.0, max(0.0, value))
    if value < 0.5:
        fraction = 2.0 * value
        rgb = (49 + 206 * fraction, 54 + 201 * fraction, 149 + 106 * fraction)
    else:
        fraction = 2.0 * (value - 0.5)
        rgb = (255 - 75 * fraction, 255 - 190 * fraction, 255 - 205 * fraction)
    return "#%02x%02x%02x" % tuple(round(component) for component in rgb)


def contour_svg(path, result, panels, title):
    triangles = []
    for cell in result["cells"]:
        if len(cell) == 3:
            triangles.append(cell)
        else:
            triangles.extend(((cell[0], cell[1], cell[2]), (cell[0], cell[2], cell[3])))
    xmin, xmax = min(result["x"]), max(result["x"])
    ymin, ymax = min(result["y"]), max(result["y"])
    width, height = 1100, 490
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
             '<rect width="100%" height="100%" fill="white"/>',
             f'<text x="{width / 2}" y="28" text-anchor="middle" font-family="sans-serif" font-size="19">{escape(title)}</text>']
    for panel_index, (label, values, units, signed) in enumerate(panels):
        left, top = 45 + panel_index * 530, 55
        available_width, available_height = 480, 315
        scale = min(available_width / (xmax - xmin), available_height / (ymax - ymin))
        plot_width, plot_height = scale * (xmax - xmin), scale * (ymax - ymin)
        offset_x = left + (available_width - plot_width) / 2
        offset_y = top + (available_height - plot_height) / 2
        vmax = max(abs(min(values)), abs(max(values)), 1e-30) if signed else max(max(values), 1e-30)

        def point(node):
            return (offset_x + (result["x"][node] - xmin) * scale,
                    offset_y + plot_height - (result["y"][node] - ymin) * scale)

        for triangle in triangles:
            coordinates = " ".join(f"{x:.3f},{y:.3f}" for x, y in map(point, triangle))
            value = sum(values[node] for node in triangle) / 3
            normalized = (value / vmax + 1.0) * 0.5 if signed else value / vmax
            band = round(normalized * 40) / 40
            parts.append(f'<polygon points="{coordinates}" fill="{color(band)}" stroke="none"/>')
        parts.append(f'<rect x="{offset_x:.3f}" y="{offset_y:.3f}" width="{plot_width:.3f}" height="{plot_height:.3f}" fill="none" stroke="#333"/>')
        parts.append(f'<text x="{offset_x + plot_width / 2:.3f}" y="395" text-anchor="middle" font-family="sans-serif" font-size="15">{escape(label)}</text>')
        for i in range(80):
            parts.append(f'<rect x="{left + 40 + i * 5}" y="420" width="5" height="15" fill="{color(i / 79)}"/>')
        parts.append(f'<rect x="{left + 40}" y="420" width="400" height="15" fill="none" stroke="#333"/>')
        lower = -vmax if signed else 0.0
        parts.extend([f'<text x="{left + 35}" y="434" text-anchor="end" font-family="sans-serif" font-size="11">{lower:.3g}</text>',
                      f'<text x="{left + 445}" y="434" text-anchor="start" font-family="sans-serif" font-size="11">{vmax:.3g}</text>',
                      f'<text x="{left + 240}" y="458" text-anchor="middle" font-family="sans-serif" font-size="12">{escape(units)}</text>'])
    parts.append('</svg>')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(parts), encoding="utf-8")


def line_svg(path, series, title, xlabel, ylabel, width=900, height=500, log_x=False, log_y=False, legend_left=False):
    left, right, top, bottom = 85, 35, 55, 70
    transformed = []
    for item in series:
        points = []
        for x, y in item["points"]:
            if (log_x and x <= 0.0) or (log_y and y <= 0.0):
                continue
            points.append((math.log10(x) if log_x else x, math.log10(y) if log_y else y))
        if points:
            transformed.append({**item, "points": points})
    all_points = [point for item in transformed for point in item["points"]]
    xmin, xmax = min(p[0] for p in all_points), max(p[0] for p in all_points)
    ymin, ymax = min(p[1] for p in all_points), max(p[1] for p in all_points)
    if xmax == xmin:
        xmax = xmin + 1.0
    if ymax == ymin:
        ymax = ymin + 1.0
    padding = 0.08 * (ymax - ymin)
    ymin -= padding
    ymax += padding

    def point(x, y):
        return (left + (x - xmin) / (xmax - xmin) * (width - left - right),
                top + (ymax - y) / (ymax - ymin) * (height - top - bottom))

    def tick(value, logarithmic):
        return f"{10 ** value:.2g}" if logarithmic else f"{value:.3g}"

    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
             '<rect width="100%" height="100%" fill="white"/>',
             f'<text x="{width / 2}" y="28" text-anchor="middle" font-family="sans-serif" font-size="19">{escape(title)}</text>']
    for index in range(6):
        x_value = xmin + (xmax - xmin) * index / 5
        y_value = ymin + (ymax - ymin) * index / 5
        x, _ = point(x_value, ymin)
        _, y = point(xmin, y_value)
        parts.append(f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" y2="{height - bottom}" stroke="#e5e5e5"/>')
        parts.append(f'<line x1="{left}" y1="{y:.2f}" x2="{width - right}" y2="{y:.2f}" stroke="#e5e5e5"/>')
        parts.append(f'<text x="{x:.2f}" y="{height - bottom + 20}" text-anchor="middle" font-family="sans-serif" font-size="11">{tick(x_value, log_x)}</text>')
        parts.append(f'<text x="{left - 8}" y="{y + 4:.2f}" text-anchor="end" font-family="sans-serif" font-size="11">{tick(y_value, log_y)}</text>')
    parts.append(f'<rect x="{left}" y="{top}" width="{width - left - right}" height="{height - top - bottom}" fill="none" stroke="#333"/>')
    for item in transformed:
        points = " ".join(f"{x:.2f},{y:.2f}" for x, y in (point(*p) for p in item["points"]))
        dash = f' stroke-dasharray="{item["dash"]}"' if "dash" in item else ""
        parts.append(f'<polyline points="{points}" fill="none" stroke="{item["color"]}" stroke-width="1.8"{dash}/>')
        for x, y in item.get("markers", []):
            px, py = point(math.log10(x) if log_x else x, math.log10(y) if log_y else y)
            parts.append(f'<circle cx="{px:.2f}" cy="{py:.2f}" r="3.2" fill="{item["color"]}"/>')
    parts.extend([f'<text x="{width / 2}" y="{height - 15}" text-anchor="middle" font-family="sans-serif" font-size="14">{escape(xlabel)}</text>',
                  f'<text x="18" y="{height / 2}" text-anchor="middle" transform="rotate(-90 18 {height / 2})" font-family="sans-serif" font-size="14">{escape(ylabel)}</text>'])
    for index, item in enumerate(transformed):
        x = left + 20 if legend_left else width - 245
        y = top + 20 + 22 * index
        parts.append(f'<line x1="{x}" y1="{y}" x2="{x + 28}" y2="{y}" stroke="{item["color"]}" stroke-width="2"/>')
        parts.append(f'<text x="{x + 35}" y="{y + 4}" font-family="sans-serif" font-size="12">{escape(item["label"])}</text>')
    parts.append('</svg>')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(parts), encoding="utf-8")


def comparison_data(item, result, exact):
    rows = []
    for x, y, ux, uy, reference, weight in zip(result["x"], result["y"], result["u_x"], result["u_y"],
                                              exact, result["dual_area"]):
        rows.append({"x": x, "y": y, "numerical_u_x": ux, "numerical_u_y": uy,
                     "analytical_u_x": reference[0], "analytical_u_y": reference[1],
                     "error_u_x": ux - reference[0], "error_u_y": uy - reference[1], "dual_area": weight})
    write_rows(DATA / f"{item['name']}_comparison.csv",
               ("x", "y", "numerical_u_x", "numerical_u_y", "analytical_u_x", "analytical_u_y",
                "error_u_x", "error_u_y", "dual_area"), rows)
    return rows


def analyze(item, failures):
    result = read_nodal_tecplot(result_path(item))
    area_error, gradient_sum = geometry_metrics(item)
    residual, force_balance, energy_drift = summary_metrics(item)
    transient = item["family"] in ("longitudinal_grid", "longitudinal_time")
    row = {"case": item["name"], "family": item["family"], "level": item["level"],
           "h": item["h"] if item["h"] is not None else "", "steps": item["steps"] or "",
           "nodes": len(result["x"]), "cells": len(result["cells"]), "time": result["time"],
           "l2_relative": "", "linf_absolute": "", "history_l2_relative": "", "max_stress_error_relative": "",
           "tip_uy": "", "tip_error_percent": "",
           "frequency_relative_error": "", "energy_drift": energy_drift, "observed_order": "",
           "max_area_error": area_error, "max_gradient_sum": gradient_sum,
           "residual_norm": residual, "force_balance_relative": "" if transient else force_balance}
    if area_error > 1e-9 or gradient_sum > 1e-8 or residual > 1e-8:
        failures.append(f"{item['name']}: geometry or discrete residual gate failed")
    if item["family"] in ("patch", "longitudinal_grid", "longitudinal_time"):
        l2, linf, exact = field_errors(result, "patch" if item["family"] == "patch" else "longitudinal")
        row["l2_relative"], row["linf_absolute"] = l2, linf
        rows = comparison_data(item, result, exact)
        if not math.isfinite(l2) or l2 > 0.02:
            failures.append(f"{item['name']}: analytical displacement error gate failed ({l2:.4g})")
        if item["family"] == "patch":
            cells = read_rows(item["directory"] / "results" / "patch_cells.csv")
            stress_error = max(max(abs(float(cell["sigma_xx"]) - 1000.0),
                                   abs(float(cell["sigma_yy"])),
                                   abs(float(cell["sigma_xy"]))) for cell in cells) / 1000.0
            row["max_stress_error_relative"] = stress_error
            if l2 > 1e-10 or stress_error > 1e-8 or force_balance > 1e-8:
                failures.append(f"patch: exact field, stress, or reaction gate failed ({l2:.3g}, {stress_error:.3g})")
            line = sorted((entry for entry in rows if abs(entry["y"] - 1.0) < 1e-10), key=lambda entry: entry["x"])
            contour_svg(FIGURES / "elastic_patch_contour.svg", result,
                        [("Numerical", result["u_x"], "u_x [m]", True),
                         ("Analytical", [entry[0] for entry in exact], "u_x [m]", True)],
                        "Plane-stress uniaxial patch on a distorted mixed mesh")
            line_svg(FIGURES / "elastic_patch_line.svg", [
                {"points": [(entry["x"], entry["numerical_u_x"]) for entry in line], "label": "Numerical", "color": "#2166ac"},
                {"points": [(entry["x"], entry["analytical_u_x"]) for entry in line], "label": "Analytical", "color": "#b2182b", "dash": "6 3"},
            ], "Patch-test top-boundary displacement", "x [m]", "u_x [m]")
        else:
            history = probe_rows(item)
            frequency = measured_frequency(history)
            row["frequency_relative_error"] = (frequency - OMEGA) / OMEGA
            history_error = sum((float(entry["u_x"]) - AMPLITUDE * math.cos(OMEGA * float(entry["time"]))) ** 2
                                for entry in history)
            row["history_l2_relative"] = math.sqrt(history_error / len(history)) / AMPLITUDE
            if abs(row["frequency_relative_error"]) > 0.02 or abs(energy_drift) > 1e-6:
                failures.append(f"{item['name']}: frequency or energy gate failed")
    else:
        tip = min(range(len(result["x"])), key=lambda node: (result["x"][node] - 0.048) ** 2 +
                  (result["y"][node] - 0.060) ** 2)
        uy = result["u_y"][tip]
        row["tip_uy"] = uy
        row["tip_error_percent"] = 100.0 * (uy - 0.03224) / 0.03224
        if force_balance > 1e-8:
            failures.append(f"{item['name']}: reaction balance gate failed")
        if item["name"] == "cook_refined" and not 0.0305 <= uy <= 0.0340:
            failures.append(f"Cook refined tip outside the reference tolerance: {uy:.8g} m")
        if item["name"] == "cook_fine":
            contour_svg(FIGURES / "elastic_cook_contour.svg", result,
                        [("Vertical displacement", [value * 1000.0 for value in result["u_y"]], "u_y [mm]", True),
                         ("von Mises stress", [value / 1e6 for value in result["von_mises"]], "sigma_vM [MPa]", False)],
                        "Cook membrane on the 32 x 32 quadrilateral mesh")
            right = sorted(({"y": result["y"][node], "u_x": result["u_x"][node], "u_y": result["u_y"][node]}
                            for node in range(len(result["x"])) if abs(result["x"][node] - 0.048) < 1e-10),
                           key=lambda entry: entry["y"])
            write_rows(DATA / "cook_right_edge.csv", ("y", "u_x", "u_y"), right)
    return row, result


def cook_analysis(rows, results, failures):
    group = sorted((row for row in rows if row["family"] == "cook"), key=lambda row: row["h"], reverse=True)
    reference_rows = read_rows(PROJECT / "reference" / "elastic" / "cook_membrane_tip.csv")
    reference = [float(entry["displacement_m"]) for entry in reference_rows]
    write_rows(DATA / "cook_tip_convergence.csv",
               ("case", "cells", "tip_uy", "tip_error_percent", "reference_min", "reference_max"),
               [{**{key: row[key] for key in ("case", "cells", "tip_uy", "tip_error_percent")},
                 "reference_min": min(reference), "reference_max": max(reference)} for row in group])
    tips = [row["tip_uy"] for row in group]
    if any(fine <= coarse for coarse, fine in zip(tips, tips[1:])):
        failures.append("Cook quadrilateral tip displacement is not increasing under refinement")
    series = [{"points": [(math.sqrt(row["cells"]), 1000.0 * row["tip_uy"]) for row in reversed(group)],
               "markers": [(math.sqrt(row["cells"]), 1000.0 * row["tip_uy"]) for row in reversed(group)],
               "label": "Present Q4 median-dual FVM", "color": "#2166ac"}]
    for index, entry in enumerate(reference_rows):
        value = float(entry["displacement_mm"])
        series.append({"points": [(8.0, value), (64.0, value)], "label": entry["solver"] + " fine reference",
                       "color": ("#b2182b", "#ef8a62", "#4d4d4d")[index], "dash": "6 3"})
    line_svg(FIGURES / "elastic_cook_tip_convergence.svg", series,
             "Cook membrane top-right vertical displacement", "elements per side", "u_y [mm]")
    edge_series = []
    for index, row in enumerate(reversed(group)):
        result = results[row["case"]]
        edge = sorted((result["y"][node], 1000.0 * result["u_y"][node]) for node in range(len(result["x"]))
                      if abs(result["x"][node] - 0.048) < 1e-10)
        edge_series.append({"points": edge, "label": row["level"], "color": ("#2166ac", "#4393c3", "#f4a582", "#b2182b")[index]})
    line_svg(FIGURES / "elastic_cook_right_edge.svg", edge_series,
             "Cook membrane loaded-edge displacement", "y [m]", "u_y [mm]")


def dynamic_analysis(rows, results, failures):
    for family, filename, title in (("longitudinal_grid", "elastic_longitudinal_grid_convergence.svg", "Combined mesh/time refinement"),
                                    ("longitudinal_time", "elastic_longitudinal_time_convergence.svg", "Newmark time-step refinement on a fixed mesh")):
        group = sorted((row for row in rows if row["family"] == family),
                       key=lambda row: row["h"] if family == "longitudinal_grid" else row["steps"],
                       reverse=family == "longitudinal_grid")
        for fine, coarse in zip(group[1:], group):
            fine["observed_order"] = math.log(coarse["history_l2_relative"] / fine["history_l2_relative"]) / math.log(2.0)
        if not 1.5 <= group[-1]["observed_order"] <= 2.5:
            failures.append(f"{family}: expected second-order convergence, got {group[-1]['observed_order']:.4g}")
        x_values = [row["h"] if family == "longitudinal_grid" else PERIOD / row["steps"] for row in group]
        errors = [row["history_l2_relative"] for row in group]
        anchor_x, anchor_error = x_values[-1], errors[-1]
        line_svg(FIGURES / filename, [
            {"points": list(zip(x_values, errors)), "markers": list(zip(x_values, errors)),
             "label": "Relative displacement L2", "color": "#2166ac"},
            {"points": [(x, anchor_error * (x / anchor_x) ** 2) for x in (x_values[0], x_values[-1])],
             "label": "Slope 2", "color": "#b2182b", "dash": "6 3"},
        ], title, "h [m] (log scale)" if family == "longitudinal_grid" else "dt [s] (log scale)",
        "relative L2 error (log scale)", log_x=True, log_y=True)
    item = next(entry for entry in CASES if entry["name"] == "longitudinal_medium")
    result = results["longitudinal_medium"]
    _, _, exact = field_errors(result, "longitudinal")
    contour_svg(FIGURES / "elastic_longitudinal_contour.svg", result,
                [("Numerical", result["u_x"], "u_x [m]", True),
                 ("Analytical", [entry[0] for entry in exact], "u_x [m]", True)],
                "Fixed-free longitudinal mode after one period")
    line = sorted(({"x": result["x"][node], "numerical": result["u_x"][node], "analytical": exact[node][0]}
                   for node in range(len(result["x"])) if abs(result["y"][node] - 0.25) < 1e-10),
                  key=lambda entry: entry["x"])
    write_rows(DATA / "longitudinal_centerline.csv", ("x", "numerical", "analytical"), line)
    line_svg(FIGURES / "elastic_longitudinal_line.svg", [
        {"points": [(entry["x"], entry["numerical"]) for entry in line], "label": "Numerical", "color": "#2166ac"},
        {"points": [(entry["x"], entry["analytical"]) for entry in line], "label": "Analytical", "color": "#b2182b", "dash": "6 3"},
    ], "Longitudinal displacement after one period", "x [m]", "u_x [m]")
    history = probe_rows(item)
    points = [(float(row["time"]), float(row["u_x"])) for row in history]
    analytical = [(float(row["time"]), AMPLITUDE * math.cos(OMEGA * float(row["time"]))) for row in history]
    write_rows(DATA / "longitudinal_probe_history.csv", ("time", "numerical", "analytical"),
               [{"time": point[0], "numerical": point[1], "analytical": reference[1]}
                for point, reference in zip(points, analytical)])
    line_svg(FIGURES / "elastic_longitudinal_history.svg", [
        {"points": points, "label": "Newmark", "color": "#2166ac"},
        {"points": analytical, "label": "Analytical", "color": "#b2182b", "dash": "6 3"},
    ], "Free-end displacement history", "time [s]", "u_x [m]")
    summary = read_rows(item["directory"] / "results" / "longitudinal_medium_summary.csv")
    line_svg(FIGURES / "elastic_longitudinal_energy.svg", [
        {"points": [(float(row["time"]), float(row["kinetic_energy"])) for row in summary], "label": "Kinetic", "color": "#2166ac"},
        {"points": [(float(row["time"]), float(row["strain_energy"])) for row in summary], "label": "Strain", "color": "#ef8a62"},
        {"points": [(float(row["time"]), float(row["total_energy"])) for row in summary], "label": "Total", "color": "#1b9e77", "dash": "6 3"},
    ], "Undamped Newmark energy history", "time [s]", "energy [J]", legend_left=True)


def main():
    parser = argparse.ArgumentParser(description="Run and analyze 2D steady/transient linear-elasticity cases")
    parser.add_argument("--run", action="store_true", help="Generate meshes and run every elasticity case")
    args = parser.parse_args()
    failures = []
    if args.run:
        subprocess.run(["python3", str(ROOT / "generate_elastic_meshes.py")], cwd=PROJECT, check=True)
        for item in CASES:
            print(f"\n=== {item['name']} ===", flush=True)
            subprocess.run([str(PROJECT / "multiphysics"), str(item["input"])], cwd=PROJECT, check=True)
    analyzed = [analyze(item, failures) for item in CASES]
    rows = [entry[0] for entry in analyzed]
    results = {entry[0]["case"]: entry[1] for entry in analyzed}
    cook_analysis(rows, results, failures)
    dynamic_analysis(rows, results, failures)
    fieldnames = ("case", "family", "level", "h", "steps", "nodes", "cells", "time", "l2_relative",
                  "linf_absolute", "history_l2_relative", "max_stress_error_relative", "tip_uy", "tip_error_percent",
                  "frequency_relative_error", "energy_drift",
                  "observed_order", "max_area_error", "max_gradient_sum", "residual_norm", "force_balance_relative")
    write_rows(OUTPUT / "elastic_metrics.csv", fieldnames, rows)
    if failures:
        for failure in failures:
            print(f"FAIL: {failure}")
        raise SystemExit(1)
    print(f"Elastic validation passed: {len(rows)} runs; metrics and figures written to {OUTPUT}")


if __name__ == "__main__":
    main()
    from validate_elastic_extended import main as extended_main
    extended_main()
    from validate_elastic_primary import main as primary_main
    primary_main()
    from validate_elastic_complex import main as complex_main
    complex_main()
