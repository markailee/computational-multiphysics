#!/usr/bin/env python3
import math
from collections import defaultdict
from pathlib import Path

from generate_meshes import boundary_edges, write_msh

ROOT = Path(__file__).resolve().parent


def linspace(start, end, count):
    return [start + (end - start) * i / count for i in range(count + 1)]


def rectangle(path, length, height, nx, ny, composition="mixed", distort=True, xmin=0.0, ymin=0.0):
    if nx % 2 or ny % 2:
        raise ValueError("Acoustic validation grids require even node-cell counts")
    xs = linspace(xmin, xmin + length, nx)
    ys = linspace(ymin, ymin + height, ny)
    nodes = []
    for j, y in enumerate(ys):
        for i, x in enumerate(xs):
            if distort and 0 < i < nx and 0 < j < ny:
                envelope = math.sin(math.pi * (x - xmin) / length) * math.sin(math.pi * (y - ymin) / height)
                centreline = math.sin(2.0 * math.pi * (y - ymin) / height)
                x += 0.12 * length / nx * envelope * centreline
                y += 0.10 * height / ny * envelope * centreline * math.sin(2.0 * math.pi * (x - xmin) / length)
            nodes.append((x, y))

    def node(i, j):
        return j * (nx + 1) + i

    cells = []
    for j in range(ny):
        for i in range(nx):
            a = node(i, j)
            b = node(i + 1, j)
            c = node(i + 1, j + 1)
            d = node(i, j + 1)
            triangular = composition == "triangles" or (composition == "mixed" and i >= nx // 2)
            if triangular:
                if (i + j) % 2:
                    cells.extend(((a, b, d), (b, c, d)))
                else:
                    cells.extend(((a, b, c), (a, c, d)))
            else:
                cells.append((a, b, c, d))

    patches = defaultdict(list)
    for a, b in boundary_edges(cells):
        x = (nodes[a][0] + nodes[b][0]) / 2
        y = (nodes[a][1] + nodes[b][1]) / 2
        if abs(x - xmin) < 1e-10:
            name = "left"
        elif abs(x - xmin - length) < 1e-10:
            name = "right"
        elif abs(y - ymin) < 1e-10:
            name = "bottom"
        else:
            name = "top"
        patches[name].append((a, b))
    write_msh(path, nodes, cells, patches)


def main():
    cavity = ROOT / "acoustic_cavity" / "mesh"
    for level, nx, ny in (("coarse", 20, 10), ("medium", 40, 20), ("fine", 80, 40)):
        rectangle(cavity / f"{level}_mixed.msh", 2.0, 1.0, nx, ny)
    rectangle(cavity / "medium_triangles.msh", 2.0, 1.0, 40, 20, "triangles")
    rectangle(cavity / "medium_quadrilaterals.msh", 2.0, 1.0, 40, 20, "quadrilaterals")

    for directory in ("acoustic_plane_wave", "acoustic_convected"):
        base = ROOT / directory / "mesh"
        for level, nx, ny in (("coarse", 40, 8), ("medium", 80, 16), ("fine", 160, 32)):
            rectangle(base / f"{level}_mixed.msh", 2.0, 0.5, nx, ny)

    pulse = ROOT / "acoustic_absorbing" / "mesh"
    rectangle(pulse / "mixed.msh", 4.0, 1.0, 80, 20)
    rectangle(pulse / "fine.msh", 4.0, 1.0, 160, 40)

    aeolian = ROOT / "cylinder_aeolian" / "mesh"
    rectangle(aeolian / "acoustic.msh", 40.0, 30.0, 80, 60, distort=False, xmin=-20.0, ymin=-15.0)

    # Generate FEM comparison inputs from median-dual base inputs
    fem_pairs = [
        ("acoustic_cavity", "case.in", "fem.in", "cavity", "cavity_fem"),
        ("acoustic_cavity", "triangles.in", "fem_triangles.in", "cavity_triangles", "cavity_fem_triangles"),
        ("acoustic_cavity", "quadrilaterals.in", "fem_quadrilaterals.in", "cavity_quadrilaterals", "cavity_fem_quadrilaterals"),
        ("acoustic_cavity", "newmark.in", "fem_newmark.in", "cavity_newmark", "cavity_fem_newmark"),
        ("acoustic_plane_wave", "case.in", "fem.in", "plane_wave", "plane_wave_fem"),
        ("acoustic_convected", "case.in", "fem.in", "convected", "convected_fem"),
        ("acoustic_absorbing", "case.in", "fem.in", "absorbing", "absorbing_fem"),
        ("acoustic_oblique", "case.in", "fem.in", "oblique", "oblique_fem"),
    ]
    for folder, src_name, dst_name, old_stem, new_stem in fem_pairs:
        text = (ROOT / folder / src_name).read_text(encoding="utf-8")
        if "acoustic_discretization" in text:
            text = text.replace("acoustic_discretization = median_dual", "acoustic_discretization = finite_element")
        else:
            text = text.replace("physics = acoustic\n", "physics = acoustic\nacoustic_discretization = finite_element\n", 1)
        text = text.replace(f"results/{old_stem}.plt", f"results/{new_stem}.plt")
        (ROOT / folder / dst_name).write_text(text, encoding="utf-8")

    # 1. Finite acoustic impedance duct (Z = 3*rho*c -> R = +0.5; Z = 0.5*rho*c -> R = -1/3)
    imp = ROOT / "acoustic_impedance_duct"
    rectangle(imp / "mesh" / "duct.msh", 4.0, 0.5, 160, 20, "mixed", True)
    for tag, z_val in (("high_z", 3.0), ("low_z", 0.5)):
        fname = "case.in" if tag == "high_z" else f"{tag}.in"
        (imp / fname).write_text(f"""physics = acoustic
acoustic_discretization = median_dual
mesh = mesh/duct.msh
output = results/impedance_{tag}.plt

density = 1.0
sound_speed = 1.0
mean_velocity = 0 0
time_scheme = central_difference
dt = 0.0025
end_time = 4.0
output_interval = 400
log_interval = 400

initial_condition = gaussian_pulse
initial_amplitude = 1.0
gaussian_center = 1.0 0.25
gaussian_width = 0.12
wave_direction = 1 0
probe_position = 3.2 0.25

[boundary.left]
pressure = absorbing
[boundary.right]
pressure = impedance {z_val}
[boundary.bottom]
pressure = rigid
[boundary.top]
pressure = rigid
""", encoding="utf-8")

    # 2. Heterogeneous two-medium Fresnel transmission & reflection (x < 2: rho=1,c=1; x >= 2: rho=2,c=1.5)
    two = ROOT / "acoustic_two_medium"
    rectangle(two / "mesh" / "duct.msh", 4.0, 0.5, 160, 20, "quadrilaterals", False)
    (two / "case.in").write_text("""physics = acoustic
acoustic_discretization = median_dual
mesh = mesh/duct.msh
output = results/two_medium.plt

density = 1.0
sound_speed = 1.0
second_medium_x_min = 2.0
second_medium_density = 2.0
second_medium_sound_speed = 1.5
mean_velocity = 0 0
time_scheme = newmark
dt = 0.0025
end_time = 2.2
output_interval = 220
log_interval = 220

initial_condition = gaussian_pulse
initial_amplitude = 1.0
gaussian_center = 1.0 0.25
gaussian_width = 0.12
wave_direction = 1 0
probe_positions = 1.2 0.25 3.0 0.25

[boundary.left]
pressure = absorbing
[boundary.right]
pressure = absorbing
[boundary.bottom]
pressure = rigid
[boundary.top]
pressure = rigid
""", encoding="utf-8")

    # 3. Vibrating piston / Neumann normal-acceleration boundary (3 grids)
    # Using ramp_time = 1.0 gives smooth start a_n(0)=0 AND exact zero DC velocity offset
    piston = ROOT / "acoustic_vibrating_piston"
    for level, nx, ny, dt_val in (("coarse", 40, 8, 0.01), ("medium", 80, 16, 0.005), ("fine", 160, 32, 0.0025)):
        rectangle(piston / "mesh" / f"{level}.msh", 4.0, 0.5, nx, ny, "mixed", True)
        fname = "case.in" if level == "medium" else f"{level}.in"
        steps = int(round(5.5 / dt_val))
        (piston / fname).write_text(f"""physics = acoustic
acoustic_discretization = median_dual
mesh = mesh/{level}.msh
output = results/piston_{level}.plt

density = 1.0
sound_speed = 1.0
mean_velocity = 0 0
time_scheme = newmark
dt = {dt_val}
end_time = 5.5
output_interval = {steps}
log_interval = {steps // 4}

initial_condition = zero
probe_position = 1.5 0.25

[boundary.left]
pressure = vibrating 6.283185307179586 1.0 0.0 1.0
[boundary.right]
pressure = absorbing
[boundary.bottom]
pressure = rigid
[boundary.top]
pressure = rigid
""", encoding="utf-8")

    # 4. 2D Monopole cylindrical radiation in stationary & convected mean flow (Doppler shift)
    rad = ROOT / "acoustic_cylinder_radiation"
    rectangle(rad / "mesh" / "domain.msh", 8.0, 8.0, 80, 80, "mixed", False, xmin=-4.0, ymin=-4.0)
    for tag, ux in (("stationary", 0.0), ("convected", 0.3)):
        fname = "case.in" if tag == "convected" else f"{tag}.in"
        (rad / fname).write_text(f"""physics = acoustic
acoustic_discretization = median_dual
mesh = mesh/domain.msh
output = results/radiation_{tag}.plt

density = 1.0
sound_speed = 1.0
mean_velocity = {ux} 0.0
time_scheme = newmark
dt = 0.01
end_time = 6.0
output_interval = 600
log_interval = 150

initial_condition = zero
source_type = harmonic
source_amplitude = 1.0
source_frequency = 1.0
source_position = 0.0 0.0
source_width = 0.15
source_ramp_time = 0.5
probe_positions = 1.0 0.0 2.0 0.0 3.0 0.0 -1.0 0.0 -2.0 0.0 0.0 1.0 0.0 2.0

[boundary.left]
pressure = absorbing
[boundary.right]
pressure = absorbing
[boundary.bottom]
pressure = absorbing
[boundary.top]
pressure = absorbing
""", encoding="utf-8")


if __name__ == "__main__":
    main()
