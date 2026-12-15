#!/usr/bin/env python3
import math
from collections import defaultdict
from pathlib import Path

from generate_meshes import boundary_edges, write_msh

ROOT = Path(__file__).resolve().parent


def linspace(start, end, count):
    return [start + (end - start) * i / count for i in range(count + 1)]


def rectangle(path, length, height, nx, ny, composition="quadrilaterals", distort=False):
    xs = linspace(0.0, length, nx)
    ys = linspace(0.0, height, ny)
    nodes = []
    for j, y in enumerate(ys):
        for i, x in enumerate(xs):
            if distort and 0 < i < nx and 0 < j < ny:
                envelope = math.sin(math.pi * x / length) * math.sin(math.pi * y / height)
                x += 0.16 * length / nx * envelope * math.sin(2.0 * math.pi * y / height)
                y += 0.12 * height / ny * envelope * math.sin(2.0 * math.pi * x / length)
            nodes.append((x, y))

    def node(i, j):
        return j * (nx + 1) + i

    cells = []
    for j in range(ny):
        for i in range(nx):
            a, b = node(i, j), node(i + 1, j)
            c, d = node(i + 1, j + 1), node(i, j + 1)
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
        if abs(x) < 1e-12:
            name = "left"
        elif abs(x - length) < 1e-12:
            name = "right"
        elif abs(y) < 1e-12:
            name = "pin" if max(nodes[a][0], nodes[b][0]) <= length / nx + 1e-12 else "bottom"
        else:
            name = "top"
        patches[name].append((a, b))
    write_msh(path, nodes, cells, patches)


def cook(path, n, triangular=False):
    nodes = []
    for j in range(n + 1):
        t = j / n
        for i in range(n + 1):
            s = i / n
            nodes.append((0.048 * s, 0.044 * s + t * (0.044 - 0.028 * s)))

    def node(i, j):
        return j * (n + 1) + i

    cells = []
    for j in range(n):
        for i in range(n):
            a, b = node(i, j), node(i + 1, j)
            c, d = node(i + 1, j + 1), node(i, j + 1)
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
        if abs(x) < 1e-12:
            name = "left"
        elif abs(x - 0.048) < 1e-12:
            name = "right"
        else:
            y = (nodes[a][1] + nodes[b][1]) / 2
            bottom_y = 0.044 * x
            name = "bottom" if abs(y - bottom_y) < 0.002 else "top"
        patches[name].append((a, b))
    write_msh(path, nodes, cells, patches)


def quarter_annulus(path, inner_radius, outer_radius, radial_count, angular_count, cluster=False):
    nodes = []
    for j in range(angular_count + 1):
        theta = 0.5 * math.pi * j / angular_count
        for i in range(radial_count + 1):
            fraction = i / radial_count
            if cluster:
                fraction = math.expm1(1.5 * fraction) / math.expm1(1.5)
            radius = inner_radius + (outer_radius - inner_radius) * fraction
            nodes.append((radius * math.cos(theta), radius * math.sin(theta)))

    def node(i, j):
        return j * (radial_count + 1) + i

    cells = []
    for j in range(angular_count):
        for i in range(radial_count):
            cells.append((node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)))
    patches = defaultdict(list)
    tolerance = 1e-9 * outer_radius
    for a, b in boundary_edges(cells):
        x = (nodes[a][0] + nodes[b][0]) / 2
        y = (nodes[a][1] + nodes[b][1]) / 2
        radius_a = math.hypot(*nodes[a])
        radius_b = math.hypot(*nodes[b])
        if abs(radius_a - inner_radius) < tolerance and abs(radius_b - inner_radius) < tolerance:
            name = "inner"
        elif abs(radius_a - outer_radius) < tolerance and abs(radius_b - outer_radius) < tolerance:
            name = "outer"
        elif abs(y) < tolerance:
            name = "bottom"
        elif abs(x) < tolerance:
            name = "left"
        else:
            raise ValueError("Unclassified quarter-annulus boundary")
        patches[name].append((a, b))
    write_msh(path, nodes, cells, patches)


def l_bracket(path, n):
    """Non-convex L-shaped bracket: [0,2]x[0,1] U [0,1]x[1,2] with n cells per unit length."""
    h = 1.0 / n
    node_map = {}
    nodes = []

    def get_node(i, j):
        key = (i, j)
        if key not in node_map:
            node_map[key] = len(nodes)
            nodes.append((i * h, j * h))
        return node_map[key]

    cells = []
    for j in range(2 * n):
        i_max = 2 * n if j < n else n
        for i in range(i_max):
            a = get_node(i, j)
            b = get_node(i + 1, j)
            c = get_node(i + 1, j + 1)
            d = get_node(i, j + 1)
            cells.append((a, b, c, d))

    patches = defaultdict(list)
    for a, b in boundary_edges(cells):
        xm = 0.5 * (nodes[a][0] + nodes[b][0])
        ym = 0.5 * (nodes[a][1] + nodes[b][1])
        if abs(ym - 2.0) < 1e-10:
            name = "top_clamp"
        elif abs(xm - 2.0) < 1e-10:
            name = "right_load"
        else:
            name = "free_walls"
        patches[name].append((a, b))
    write_msh(path, nodes, cells, patches)


def timoshenko_beam(path, length, height, nx, ny, composition="quadrilaterals", distort=False):
    xs = linspace(0.0, length, nx)
    ys = linspace(-0.5 * height, 0.5 * height, ny)
    nodes = []
    for j, y in enumerate(ys):
        for i, x in enumerate(xs):
            if distort and 0 < i < nx and 0 < j < ny:
                env = math.sin(math.pi * x / length) * math.sin(math.pi * (y + 0.5 * height) / height)
                x += 0.14 * (length / nx) * env * math.sin(2.0 * math.pi * (y + 0.5 * height) / height)
                y += 0.10 * (height / ny) * env * math.sin(2.0 * math.pi * x / length)
            nodes.append((x, y))

    def node(i, j):
        return j * (nx + 1) + i

    cells = []
    for j in range(ny):
        for i in range(nx):
            a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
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
        xm = 0.5 * (nodes[a][0] + nodes[b][0])
        ym = 0.5 * (nodes[a][1] + nodes[b][1])
        if abs(xm) < 1e-12:
            name = "left"
        elif abs(xm - length) < 1e-12:
            name = "right"
        elif abs(ym + 0.5 * height) < 1e-12:
            name = "bottom"
        else:
            name = "top"
        patches[name].append((a, b))
    write_msh(path, nodes, cells, patches)


def settings(stem, mesh, extra):
    return f"""physics = elastic
elastic_discretization = median_dual
mesh = mesh/{mesh}
output = results/{stem}.plt
youngs_modulus = 100.0
poisson_ratio = 0.25
density = 1.0
thickness = 1.0
plane_condition = plane_strain
elastic_ksp = preonly
elastic_pc = lu
linear_tolerance = 1.0e-12
linear_absolute_tolerance = 1.0e-14
{extra}
"""


def main():
    patch = ROOT / "elastic_patch"
    rectangle(patch / "mesh" / "mixed.msh", 2.0, 1.0, 12, 6, "mixed", True)
    (patch / "case.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/mixed.msh
output = results/patch.plt
time_scheme = steady
youngs_modulus = 200000.0
poisson_ratio = 0.25
density = 1000.0
thickness = 1.0
plane_condition = plane_stress
elastic_ksp = preonly
elastic_pc = lu

[boundary.left]
displacement = rollerX
[boundary.pin]
displacement = rollerY
[boundary.bottom]
displacement = free
[boundary.top]
displacement = free
[boundary.right]
displacement = free
traction = 1000.0 0.0
""", encoding="utf-8")
    (patch / "fem.in").write_text(
        (patch / "case.in").read_text(encoding="utf-8")
        .replace("median_dual", "finite_element")
        .replace("results/patch.plt", "results/patch_fem.plt"), encoding="utf-8")

    cook_dir = ROOT / "elastic_cook"
    for level, n in (("coarse", 8), ("medium", 16), ("fine", 32), ("refined", 64)):
        cook(cook_dir / "mesh" / f"{level}.msh", n)
    cook(cook_dir / "mesh" / "triangles.msh", 32, True)
    for level, stem in (("coarse", "cook_coarse"), ("medium", "cook_medium"),
                        ("fine", "cook_fine"), ("refined", "cook_refined"),
                        ("triangles", "cook_triangles")):
        input_name = "case.in" if level == "medium" else f"{level}.in"
        (cook_dir / input_name).write_text(f"""physics = elastic
elastic_discretization = median_dual
mesh = mesh/{level}.msh
output = results/{stem}.plt
time_scheme = steady
youngs_modulus = 70000000.0
poisson_ratio = 0.3333333333333333
density = 2700.0
thickness = 1.0
plane_condition = plane_strain
elastic_ksp = preonly
elastic_pc = lu

[boundary.left]
displacement = clamped
[boundary.right]
displacement = free
traction = 0.0 6250000.0
[boundary.bottom]
displacement = free
[boundary.top]
displacement = free
""", encoding="utf-8")
        (cook_dir / f"fem_{level}.in").write_text(
            (cook_dir / input_name).read_text(encoding="utf-8")
            .replace("median_dual", "finite_element")
            .replace(f"results/{stem}.plt", f"results/cook_fem_{level}.plt"), encoding="utf-8")

    dynamic = ROOT / "elastic_longitudinal"
    for level, nx, ny in (("coarse", 16, 4), ("medium", 32, 8), ("fine", 64, 16)):
        rectangle(dynamic / "mesh" / f"{level}.msh", 2.0, 0.5, nx, ny)
    wave_speed = math.sqrt(120.0)
    omega = wave_speed * math.pi / 4.0
    period = 2.0 * math.pi / omega
    boundary = """
[boundary.left]
displacement = clamped
[boundary.right]
displacement = free
[boundary.pin]
displacement = rollerY
[boundary.bottom]
displacement = rollerY
[boundary.top]
displacement = rollerY
"""
    for level, steps in (("coarse", 40), ("medium", 80), ("fine", 160)):
        stem = f"longitudinal_{level}"
        input_name = "case.in" if level == "medium" else f"{level}.in"
        extra = f"""time_scheme = newmark
dt = {period / steps:.17g}
end_time = {period:.17g}
initial_condition = longitudinal_mode
initial_amplitude = 0.001
mode_number = 1
probe_position = 2.0 0.25
output_interval = {steps}
log_interval = {max(steps // 4, 1)}
{boundary}"""
        (dynamic / input_name).write_text(settings(stem, f"{level}.msh", extra), encoding="utf-8")
        if level == "medium":
            (dynamic / "fem.in").write_text(
                (dynamic / input_name).read_text(encoding="utf-8")
                .replace("median_dual", "finite_element")
                .replace(f"results/{stem}.plt", "results/longitudinal_fem.plt"), encoding="utf-8")
    for steps in (20, 40, 80, 160):
        stem = f"longitudinal_dt{steps}"
        extra = f"""time_scheme = newmark
dt = {period / steps:.17g}
end_time = {period:.17g}
initial_condition = longitudinal_mode
initial_amplitude = 0.001
mode_number = 1
probe_position = 2.0 0.25
output_interval = {steps}
log_interval = {max(steps // 4, 1)}
{boundary}"""
        (dynamic / f"dt{steps}.in").write_text(settings(stem, "fine.msh", extra), encoding="utf-8")

    lame = ROOT / "elastic_lame_cylinder"
    for level, nr, nt in (("coarse", 8, 16), ("medium", 16, 32), ("fine", 32, 64)):
        quarter_annulus(lame / "mesh" / f"{level}.msh", 1.0, 2.0, nr, nt)
        stem = f"lame_{level}"
        input_name = "case.in" if level == "medium" else f"{level}.in"
        (lame / input_name).write_text(f"""physics = elastic
elastic_discretization = median_dual
mesh = mesh/{level}.msh
output = results/{stem}.plt
time_scheme = steady
youngs_modulus = 200000.0
poisson_ratio = 0.25
density = 2700.0
thickness = 1.0
plane_condition = plane_strain
elastic_ksp = preonly
elastic_pc = lu

[boundary.inner]
displacement = free
pressure = 1000.0
[boundary.outer]
displacement = free
pressure = 100.0
[boundary.bottom]
displacement = rollerY
[boundary.left]
displacement = rollerX
""", encoding="utf-8")

    kirsch = ROOT / "elastic_kirsch_hole"
    for level, nr, nt in (("coarse", 12, 48), ("medium", 24, 96), ("fine", 48, 192)):
        quarter_annulus(kirsch / "mesh" / f"{level}.msh", 0.1, 1.0, nr, nt, True)
        stem = f"kirsch_{level}"
        input_name = "case.in" if level == "medium" else f"{level}.in"
        (kirsch / input_name).write_text(f"""physics = elastic
elastic_discretization = median_dual
mesh = mesh/{level}.msh
output = results/{stem}.plt
time_scheme = steady
youngs_modulus = 200000.0
poisson_ratio = 0.25
density = 1000.0
thickness = 1.0
plane_condition = plane_stress
elastic_ksp = preonly
elastic_pc = lu

[boundary.inner]
displacement = free
[boundary.outer]
displacement = free
traction = kirsch 1000.0 0.1 0.0 0.0
[boundary.bottom]
displacement = rollerY
[boundary.left]
displacement = rollerX
""", encoding="utf-8")

    potential = ROOT / "elastic_potential_mode"
    for level, nx, ny in (("coarse", 16, 8), ("medium", 32, 16), ("fine", 64, 32)):
        rectangle(potential / "mesh" / f"{level}.msh", 2.0, 1.0, nx, ny)
    potential_omega = math.pi * math.sqrt(240.0)
    potential_period = 2.0 * math.pi / potential_omega
    potential_boundary = """
[boundary.left]
displacement = rollerX
[boundary.right]
displacement = rollerX
[boundary.pin]
displacement = rollerY
[boundary.bottom]
displacement = rollerY
[boundary.top]
displacement = rollerY
"""
    for level, steps in (("coarse", 40), ("medium", 80), ("fine", 160)):
        stem = f"potential_{level}"
        input_name = "case.in" if level == "medium" else f"{level}.in"
        extra = f"""time_scheme = newmark
dt = {potential_period / steps:.17g}
end_time = {potential_period:.17g}
initial_condition = potential_mode
initial_amplitude = 0.001
mode_indices = 2 1
probe_position = 0.25 0.25
output_interval = {steps}
log_interval = {max(steps // 4, 1)}
{potential_boundary}"""
        (potential / input_name).write_text(settings(stem, f"{level}.msh", extra), encoding="utf-8")

    shear = ROOT / "elastic_shear_patch"
    shear.mkdir(parents=True, exist_ok=True)
    (shear / "case.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = ../elastic_patch/mesh/mixed.msh
output = results/shear.plt
time_scheme = steady
youngs_modulus = 200000.0
poisson_ratio = 0.25
density = 1000.0
thickness = 1.0
plane_condition = plane_stress
linear_tolerance = 1.0e-12
linear_absolute_tolerance = 1.0e-14

[boundary.left]
displacement = free
traction = 0.0 -500.0
[boundary.pin]
displacement = clamped
[boundary.bottom]
displacement = clamped
[boundary.top]
displacement = free
traction = 500.0 0.0
[boundary.right]
displacement = free
traction = 0.0 500.0
""", encoding="utf-8")

    rigid = ROOT / "elastic_rigid_body"
    rectangle(rigid / "mesh" / "mixed.msh", 2.0, 1.0, 6, 3, "mixed", True)
    (rigid / "case.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/mixed.msh
output = results/rigid_body.plt
time_scheme = newmark
youngs_modulus = 100.0
poisson_ratio = 0.25
density = 4.0
thickness = 1.0
plane_condition = plane_strain
body_force = 2.0 -1.0
dt = 0.005
end_time = 0.2
elastic_ksp = preonly
elastic_pc = lu
probe_position = 1.5 0.5
output_interval = 40
log_interval = 20

[boundary.left]
displacement = free
[boundary.pin]
displacement = free
[boundary.bottom]
displacement = free
[boundary.top]
displacement = free
[boundary.right]
displacement = free
""", encoding="utf-8")

    # 1. Timoshenko cantilever beam (2D bending + parabolic tip shear)
    beam = ROOT / "elastic_timoshenko_beam"
    for level, nx, ny, comp, dist in (
        ("coarse", 24, 6, "quadrilaterals", False),
        ("medium", 48, 12, "quadrilaterals", False),
        ("fine", 96, 24, "quadrilaterals", False),
        ("mixed", 48, 12, "mixed", True),
    ):
        timoshenko_beam(beam / "mesh" / f"{level}.msh", 4.0, 1.0, nx, ny, comp, dist)
        input_name = "case.in" if level == "medium" else f"{level}.in"
        (beam / input_name).write_text(f"""physics = elastic
elastic_discretization = median_dual
mesh = mesh/{level}.msh
output = results/beam_{level}.plt
time_scheme = steady
youngs_modulus = 30000000.0
poisson_ratio = 0.3
density = 7800.0
thickness = 1.0
plane_condition = plane_stress
elastic_ksp = preonly
elastic_pc = lu

[boundary.left]
displacement = clamped
[boundary.right]
displacement = free
traction = parabolic_y -1000.0 -0.5 0.5
[boundary.bottom]
displacement = free
[boundary.top]
displacement = free
""", encoding="utf-8")

    # 2. Thermoelastic validation: free uniform heating + curved hollow cylinder radial thermal stress
    thermo = ROOT / "elastic_thermoelastic"
    rectangle(thermo / "mesh" / "free_plate.msh", 2.0, 1.0, 12, 6, "mixed", True)
    (thermo / "free_expansion.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/free_plate.msh
output = results/thermo_free.plt
time_scheme = steady
youngs_modulus = 200000.0
poisson_ratio = 0.25
density = 7800.0
thickness = 1.0
plane_condition = plane_stress
thermal_expansion = 1.2e-5
reference_temperature = 300.0
temperature_field = uniform 400.0
elastic_ksp = preonly
elastic_pc = lu

[boundary.left]
displacement = rollerX
[boundary.pin]
displacement = rollerY
[boundary.bottom]
displacement = free
[boundary.top]
displacement = free
[boundary.right]
displacement = free
""", encoding="utf-8")
    for level, nr, nt in (("coarse", 8, 16), ("medium", 16, 32), ("fine", 32, 64)):
        quarter_annulus(thermo / "mesh" / f"cylinder_{level}.msh", 1.0, 2.0, nr, nt)
        input_name = "case.in" if level == "medium" else f"{level}.in"
        (thermo / input_name).write_text(f"""physics = elastic
elastic_discretization = median_dual
mesh = mesh/cylinder_{level}.msh
output = results/thermo_cyl_{level}.plt
time_scheme = steady
youngs_modulus = 200000.0
poisson_ratio = 0.25
density = 7800.0
thickness = 1.0
plane_condition = plane_strain
thermal_expansion = 1.2e-5
reference_temperature = 300.0
temperature_field = radial_log 1.0 400.0 2.0 300.0
elastic_ksp = preonly
elastic_pc = lu

[boundary.inner]
displacement = free
[boundary.outer]
displacement = free
[boundary.bottom]
displacement = rollerY
[boundary.left]
displacement = rollerX
""", encoding="utf-8")

    # 3. Rayleigh-damped forced harmonic vibration across 3 frequencies
    damped = ROOT / "elastic_damped_harmonic"
    rectangle(damped / "mesh" / "bar.msh", 2.0, 0.5, 32, 8, "quadrilaterals", False)
    f1 = omega / (2.0 * math.pi)
    for tag, ratio, n_cycles in (("sub", 0.6, 16), ("res", 1.0, 16), ("super", 1.4, 24)):
        freq = ratio * f1
        drive_period = 1.0 / freq
        total_time = n_cycles * drive_period
        steps = n_cycles * 60
        input_name = "case.in" if tag == "res" else f"{tag}.in"
        (damped / input_name).write_text(f"""physics = elastic
elastic_discretization = median_dual
mesh = mesh/bar.msh
output = results/damped_{tag}.plt
time_scheme = newmark
youngs_modulus = 100.0
poisson_ratio = 0.25
density = 1.0
thickness = 1.0
plane_condition = plane_strain
rayleigh_mass = 0.6
rayleigh_stiffness = 0.008
load_time_function = harmonic
load_frequency = {freq:.17g}
dt = {total_time / steps:.17g}
end_time = {total_time:.17g}
elastic_ksp = preonly
elastic_pc = lu
probe_position = 2.0 0.25
output_interval = {steps}
log_interval = {steps // 4}

[boundary.left]
displacement = clamped
[boundary.right]
displacement = free
traction = 0.1 0.0
[boundary.pin]
displacement = rollerY
[boundary.bottom]
displacement = rollerY
[boundary.top]
displacement = rollerY
""", encoding="utf-8")

    # 4. Non-convex L-shaped bracket (static stress concentration + dynamic impact)
    bracket = ROOT / "elastic_l_bracket"
    for level, n in (("coarse", 6), ("medium", 12), ("fine", 24)):
        l_bracket(bracket / "mesh" / f"{level}.msh", n)
        input_name = "case.in" if level == "medium" else f"{level}.in"
        (bracket / input_name).write_text(f"""physics = elastic
elastic_discretization = median_dual
mesh = mesh/{level}.msh
output = results/bracket_{level}.plt
time_scheme = steady
youngs_modulus = 20000000.0
poisson_ratio = 0.3
density = 7800.0
thickness = 1.0
plane_condition = plane_stress
elastic_ksp = preonly
elastic_pc = lu

[boundary.top_clamp]
displacement = clamped
[boundary.right_load]
displacement = free
traction = 0.0 -10000.0
[boundary.free_walls]
displacement = free
""", encoding="utf-8")
    (bracket / "impact.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/medium.msh
output = results/bracket_impact.plt
time_scheme = newmark
youngs_modulus = 20000000.0
poisson_ratio = 0.3
density = 7800.0
thickness = 1.0
plane_condition = plane_stress
rayleigh_mass = 2.0
rayleigh_stiffness = 1.0e-5
load_time_function = ramp
load_ramp_time = 0.01
dt = 0.005
end_time = 1.5
elastic_ksp = preonly
elastic_pc = lu
probe_position = 2.0 0.0
output_interval = 300
log_interval = 75

[boundary.top_clamp]
displacement = clamped
[boundary.right_load]
displacement = free
traction = 0.0 -10000.0
[boundary.free_walls]
displacement = free
""", encoding="utf-8")


if __name__ == "__main__":
    main()
