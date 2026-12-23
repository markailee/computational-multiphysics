"""Figures for structure-elasticity-coupling.md.

Usage (from the project root):
    python3 textbook/ppt/make_structure_coupling_figures.py          # plot from stored data
    python3 textbook/ppt/make_structure_coupling_figures.py --run    # first recompute the locking sweep

The cavity figure reads the current cases/complex_fsi_cavity results and compares them with
assets/fsi-cavity-floor-unconstrained.csv, the floor shape computed before the closed-domain volume
constraint was introduced (same case files, pressure level left at the pinned reference cell).
"""
import argparse
import csv
import pathlib
import re
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ASSETS = HERE / "assets"
BLUE, RED, GREEN, GRAY = "#2166ac", "#b2182b", "#1b7837", "#666666"

plt.rcParams.update({
    "font.sans-serif": ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "svg.fonttype": "path",
    "svg.hashsalt": "structure-coupling",
    "font.size": 11,
})

LOCKING_CSV = ASSETS / "elastic-cook-locking.csv"
MESHES = [("coarse", "coarse.in", 64), ("medium", "case.in", 256), ("fine", "fine.in", 1024),
          ("refined", "refined.in", 4096), ("triangles", "triangles.in", 2048)]


def save(fig, name):
    fig.savefig(ASSETS / f"{name}.svg", metadata={"Date": None}, bbox_inches="tight")
    plt.close(fig)


def tip_displacement(plt_file):
    lines = plt_file.read_text(encoding="utf-8").split("\n")
    names = re.findall(r'"([^"]+)"', next(l for l in lines if l.startswith("VARIABLES")))
    z = next(i for i, l in enumerate(lines) if l.startswith("ZONE"))
    n = int(re.search(r"\bN=(\d+)", lines[z]).group(1))
    values = [float(v) for v in lines[z + 1:z + 1 + n * len(names)]]
    col = {name: values[i * n:(i + 1) * n] for i, name in enumerate(names)}
    tip = max(range(n), key=lambda i: (round(col["X"][i], 9), col["Y"][i]))
    return 1000.0 * col["u_y"][tip]


def run_locking_sweep():
    """Cook membrane (plane strain) at nu = 1/3 and nu = 0.4999."""
    case = ROOT / "cases" / "elastic_cook"
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        work = pathlib.Path(tmp)
        for nu in ("0.3333333333333333", "0.4999"):
            for method in ("median_dual", "finite_element"):
                for level, source, cells in MESHES:
                    text = (case / source).read_text(encoding="utf-8")
                    text = re.sub(r"poisson_ratio = \S+", f"poisson_ratio = {nu}", text)
                    text = re.sub(r"elastic_discretization = \S+", f"elastic_discretization = {method}", text)
                    text = re.sub(r"output = \S+", f"output = results/{method}_{level}.plt", text)
                    text = re.sub(r"mesh = mesh/", f"mesh = {(case / 'mesh').as_posix()}/", text)
                    (work / "case.in").write_text(text, encoding="utf-8")
                    subprocess.run([str(ROOT / "multiphysics"), str(work / "case.in")], check=True,
                                   capture_output=True)
                    rows.append({"poisson_ratio": f"{float(nu):.4f}", "method": method, "mesh": level,
                                 "cells": cells,
                                 "tip_uy_mm": f"{tip_displacement(work / 'results' / f'{method}_{level}.plt'):.4f}"})
    with LOCKING_CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fig_locking():
    with LOCKING_CSV.open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.9), sharey=True)
    for ax, nu, title in zip(axes, ("0.3333", "0.4999"), (r"$\nu=1/3$：随网格收敛", r"$\nu=0.4999$：体积锁定")):
        for method, label, color in (("median_dual", "Q4 中位对偶 FVM", BLUE), ("finite_element", "Q4 有限元", RED)):
            data = [r for r in rows if r["poisson_ratio"] == nu and r["method"] == method and r["mesh"] != "triangles"]
            ax.semilogx([int(r["cells"]) for r in data], [float(r["tip_uy_mm"]) for r in data], "o-",
                        color=color, lw=2, label=label)
        tri = next(r for r in rows if r["poisson_ratio"] == nu and r["mesh"] == "triangles"
                   and r["method"] == "median_dual")
        ax.plot([int(tri["cells"])], [float(tri["tip_uy_mm"])], "^", color=GREEN, ms=10, label="交错对角线 CST")
        ax.set_title(title)
        ax.set_xlabel("单元数")
        ax.grid(True, alpha=0.3)
    axes[0].set_ylabel("Cook 膜右上角 $u_y$ (mm)")
    axes[0].set_ylim(0, 36)
    axes[1].legend(fontsize=9.5, loc="upper left")
    fig.tight_layout()
    save(fig, "elastic-cook-locking")


def fig_cavity():
    sys.path.insert(0, str(ROOT / "cases"))
    from validate_coupling_complex import read_tecplot

    results = ROOT / "cases" / "complex_fsi_cavity" / "results"
    st = read_tecplot(results / "structure.plt")
    fl = read_tecplot(results / "flow.plt")
    with (results / "coupling_history.csv").open(encoding="utf-8") as stream:
        p0 = float(list(csv.DictReader(stream))[-1]["pressure_level"])
    with (ASSETS / "fsi-cavity-floor-unconstrained.csv").open(encoding="utf-8") as stream:
        before = list(csv.DictReader(stream))

    top = np.abs(st["Y"]) < 1e-9
    order = np.argsort(st["X"][top])
    bottom = fl["cy"] < 0.05
    row = np.argsort(fl["cx"][bottom])

    fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.7))
    axes[0].plot([float(r["x_m"]) for r in before], [float(r["u_y_mm"]) for r in before], "s--", color=RED,
                 ms=4, label="未约束体积（整体下沉）")
    axes[0].plot(st["X"][top][order], 1000.0 * st["u_y"][top][order], "o-", color=BLUE, ms=4,
                 label="约束体积（净面积为零）")
    axes[0].axhline(0.0, color=GRAY, lw=0.8)
    axes[0].set(xlabel="x (m)", ylabel="底板上表面 $u_y$ (mm)", title="(a) t = 1.5 s 的底板形状")
    axes[0].set_ylim(-0.82, 0.42)
    axes[0].legend(fontsize=9.5, loc="upper center")

    x = fl["cx"][bottom][row]
    p = fl["p"][bottom][row]
    axes[1].plot(x, p, "--", color=GRAY, lw=1.8, label=r"流场求解器的相对压力 $\hat P$")
    axes[1].plot(x, p + p0, "-", color=BLUE, lw=2.2, label=rf"$P=\hat P+p_0$，$p_0={p0:.4f}$ Pa")
    axes[1].axhline(0.0, color=GRAY, lw=0.8)
    axes[1].set(xlabel="x (m)", ylabel="贴底单元压力 (Pa)", title="(b) 压力水平由结构约束决定")
    axes[1].legend(fontsize=9.5, loc="upper left")
    for ax in axes:
        ax.grid(True, alpha=0.3)
    fig.tight_layout()
    save(fig, "fsi-cavity-volume-fix")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="store_true", help="recompute the locking sweep with the solver")
    if parser.parse_args().run or not LOCKING_CSV.exists():
        run_locking_sweep()
    fig_locking()
    fig_cavity()
    print("figures written to", ASSETS)
