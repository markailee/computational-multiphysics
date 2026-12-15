#!/usr/bin/env python3
from collections import defaultdict
from pathlib import Path

from generate_meshes import boundary_edges, quad_regions, write_msh

ROOT = Path(__file__).resolve().parent


def rect_tube(case, mesh_name, nx, ny, length, height, patch_fn):
    grid = [[(length * i / nx, height * j / ny) for i in range(nx + 1)] for j in range(ny + 1)]
    nodes, cells = quad_regions([grid])
    patches = defaultdict(list)
    for a, b in boundary_edges(cells):
        x = 0.5 * (nodes[a][0] + nodes[b][0])
        y = 0.5 * (nodes[a][1] + nodes[b][1])
        patches[patch_fn(x, y, length, height)].append((a, b))
    write_msh(ROOT / case / "mesh" / mesh_name, nodes, cells, patches)


def ms_nozzle(nx=60, ny=6):
    length = 4.0

    def half_height(x):
        return 0.1 - 0.0125 * x

    grid = [[(length * i / nx, half_height(length * i / nx) * (2.0 * j / ny - 1.0))
             for i in range(nx + 1)] for j in range(ny + 1)]
    nodes, cells = quad_regions([grid])
    patches = defaultdict(list)
    for a, b in boundary_edges(cells):
        x = 0.5 * (nodes[a][0] + nodes[b][0])
        name = "inlet" if abs(x) < 1e-12 else "outlet" if abs(x - length) < 1e-12 else "walls"
        patches[name].append((a, b))
    write_msh(ROOT / "reacting_ms_nozzle" / "mesh" / "ms_nozzle.msh", nodes, cells, patches)


def coflow_duct(case, mesh_name, nx, ny, length, height, split_y, bottom_name="symmetry",
                top_name="wall", lower_inlet="fuel_inlet", upper_inlet="air_inlet",
                stretch_y=1.0):
    # Ensure a grid line lands exactly on split_y
    ny_low = max(4, round(ny * split_y / height))
    ny_high = max(6, ny - ny_low)
    ys_low = [split_y * (j / ny_low) for j in range(ny_low)]
    if stretch_y == 1.0:
        ys_high = [split_y + (height - split_y) * (j / ny_high) for j in range(ny_high + 1)]
    else:
        ys_high = [
            split_y + (height - split_y) * ((stretch_y ** (j / ny_high) - 1.0) / (stretch_y - 1.0))
            for j in range(ny_high + 1)
        ]
    ys = ys_low + ys_high
    xs = [length * i / nx for i in range(nx + 1)]
    grid = [[(x, y) for x in xs] for y in ys]
    nodes, cells = quad_regions([grid])
    patches = defaultdict(list)
    for a, b in boundary_edges(cells):
        x = 0.5 * (nodes[a][0] + nodes[b][0])
        y = 0.5 * (nodes[a][1] + nodes[b][1])
        if abs(x) < 1e-12:
            name = lower_inlet if y < split_y else upper_inlet
        elif abs(x - length) < 1e-12:
            name = "outlet"
        elif abs(y) < 1e-12:
            name = bottom_name
        else:
            name = top_name
        patches[name].append((a, b))
    write_msh(ROOT / case / "mesh" / mesh_name, nodes, cells, patches)


def main():
    ms_nozzle(60, 6)

    # 1D enthalpy-diffusion test (0 <= x <= 0.1 m)
    rect_tube(
        "reacting_enthalpy_diffusion", "enthalpy_diff.msh", 40, 2, 0.1, 0.005,
        lambda x, y, L, H: "left" if abs(x) < 1e-12 else "right" if abs(x - L) < 1e-12 else "walls",
    )

    # 0D batch reactors (closed 2x2 boxes)
    for case in ("reacting_reversible_eq", "reacting_ignition_wd1", "reacting_ignition_wd2"):
        rect_tube(case, "reactor.msh", 2, 2, 0.01, 0.01, lambda x, y, L, H: "walls")

    # 2D Burke-Schumann analytical laminar diffusion flame (L=0.12 m, H=0.01 m, fuel slot a=0.0025 m)
    coflow_duct(
        "reacting_burke_schumann", "burke_schumann.msh",
        nx=60, ny=32, length=0.12, height=0.01, split_y=0.0025,
        bottom_name="symmetry", top_name="wall",
        lower_inlet="fuel_inlet", upper_inlet="air_inlet",
    )

    # 2D Compressible CH4-air laminar co-flow diffusion flame (L=0.08 m, H=0.015 m, fuel slot a=0.002 m)
    coflow_duct(
        "reacting_ch4_laminar_flame", "ch4_laminar.msh",
        nx=64, ny=32, length=0.08, height=0.015, split_y=0.002,
        bottom_name="symmetry", top_name="wall",
        lower_inlet="fuel_inlet", upper_inlet="air_inlet", stretch_y=2.5,
    )

    # 1D Laminar premixed flame (L=0.015 m, 200x2 cells)
    rect_tube(
        "reacting_premixed_1d", "premixed_1d.msh", 200, 2, 0.015, 0.001,
        lambda x, y, L, H: "inlet" if abs(x) < 1e-12 else "outlet" if abs(x - L) < 1e-12 else "walls",
    )

    # Moreau (1977) ONERA 2D planar turbulent premixed combustor (L=0.30 m, H=0.10 m, pilot 0..0.02 m, main 0.02..0.10 m)
    coflow_duct(
        "reacting_moreau_combustor", "moreau.msh",
        nx=75, ny=30, length=0.30, height=0.10, split_y=0.02,
        bottom_name="bottom_wall", top_name="top_wall",
        lower_inlet="pilot_inlet", upper_inlet="main_inlet",
    )

    # 2D Planar turbulent non-premixed CH4-air jet diffusion flame (L=0.40 m, H=0.06 m, fuel slot a=0.010 m)
    coflow_duct(
        "reacting_turbulent_jet", "turbulent_jet.msh",
        nx=72, ny=30, length=0.40, height=0.06, split_y=0.010,
        bottom_name="symmetry", top_name="wall",
        lower_inlet="fuel_inlet", upper_inlet="air_inlet", stretch_y=1.0,
    )


if __name__ == "__main__":
    main()
