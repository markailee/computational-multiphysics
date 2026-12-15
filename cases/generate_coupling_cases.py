#!/usr/bin/env python3
"""Generate meshes and multi-region case files for all 5 multiphysics coupling benchmarks."""
import math
from collections import defaultdict
from pathlib import Path

from generate_meshes import boundary_edges, write_msh

ROOT = Path(__file__).resolve().parent


def linspace(start, end, count):
    return [start + (end - start) * i / count for i in range(count + 1)]


def box_mesh(path, xmin, xmax, ymin, ymax, nx, ny, patch_names, composition="quadrilaterals"):
    """patch_names = dict with keys 'left','right','bottom','top' -> patch name string."""
    xs = linspace(xmin, xmax, nx)
    ys = linspace(ymin, ymax, ny)
    nodes = [(x, y) for y in ys for x in xs]

    def node(i, j):
        return j * (nx + 1) + i

    cells = []
    for j in range(ny):
        for i in range(nx):
            a, b, c, d = node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)
            if composition == "mixed" and i >= nx // 2:
                if (i + j) % 2:
                    cells.extend(((a, b, d), (b, c, d)))
                else:
                    cells.extend(((a, b, c), (a, c, d)))
            else:
                cells.append((a, b, c, d))

    patches = defaultdict(list)
    tol = 1e-10
    for a, b in boundary_edges(cells):
        xm = 0.5 * (nodes[a][0] + nodes[b][0])
        ym = 0.5 * (nodes[a][1] + nodes[b][1])
        if abs(xm - xmin) < tol:
            name = patch_names["left"]
        elif abs(xm - xmax) < tol:
            name = patch_names["right"]
        elif abs(ym - ymin) < tol:
            name = patch_names["bottom"]
        elif abs(ym - ymax) < tol:
            name = patch_names["top"]
        else:
            raise ValueError(f"Unclassified edge at ({xm}, {ym})")
        patches[name].append((a, b))
    write_msh(path, nodes, cells, patches)


def generate_flow_heat():
    # 1a. Exact analytical fully-developed composite CHT (Poiseuille flow + solid slab, k_s/k_f = 4)
    d = ROOT / "coupled_flow_heat"
    box_mesh(d / "mesh" / "fluid_match.msh", 0.0, 4.0, 0.5, 1.0, 24, 10,
             {"left": "inlet", "right": "outlet", "bottom": "interface", "top": "top"})
    box_mesh(d / "mesh" / "solid_match.msh", 0.0, 4.0, 0.0, 0.5, 24, 10,
             {"left": "left", "right": "right", "bottom": "bottom", "top": "interface"})

    (d / "flow_match.in").write_text("""physics = flow
flow_model = incompressible
energy = true
mesh = mesh/fluid_match.msh
output = results/flow_match.plt
time_scheme = steady
density = 1.0
viscosity = 0.05
thermal_conductivity = 1.0
specific_heat = 1.0
initial_temperature = 340.0
velocity_relaxation = 0.7
pressure_relaxation = 0.3
energy_relaxation = 0.9
tolerance = 1.0e-8
continuity_tolerance = 1.0e-9

[boundary.inlet]
velocity = parabolic 0.2
pressure = zeroGradient
temperature = zeroGradient
[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0.0
temperature = zeroGradient
[boundary.top]
velocity = noSlip
pressure = zeroGradient
temperature = fixedValue 300.0
[boundary.interface]
velocity = noSlip
pressure = zeroGradient
temperature = coupled
""", encoding="utf-8")

    (d / "solid_match.in").write_text("""physics = heat
mesh = mesh/solid_match.msh
output = results/solid_match.plt
time_scheme = steady
density = 1.0
heat_capacity = 1.0
conductivity = 4.0
initial_temperature = 380.0
tolerance = 1.0e-10

[boundary.left]
temperature = adiabatic
[boundary.right]
temperature = adiabatic
[boundary.bottom]
temperature = fixedValue 400.0
[boundary.interface]
temperature = coupled
""", encoding="utf-8")

    (d / "case.in").write_text("""physics = coupled
coupling_type = flow_heat
flow_case = flow_match.in
solid_heat_case = solid_match.in
flow_interface_patch = interface
solid_interface_patch = interface
max_coupling_iterations = 200
coupling_tolerance = 1.0e-8
coupling_relaxation = 0.85
flow_sub_iterations = 40
solid_sub_iterations = 40
output_dir = results/match
""", encoding="utf-8")

    # 1b. Non-matching grids developing forced-convection CHT (cold inlet T=300K over hot solid T_bot=400K)
    box_mesh(d / "mesh" / "fluid_nonmatch.msh", 0.0, 4.0, 0.5, 1.0, 32, 12,
             {"left": "inlet", "right": "outlet", "bottom": "interface", "top": "top"})
    box_mesh(d / "mesh" / "solid_nonmatch.msh", 0.0, 4.0, 0.0, 0.5, 19, 8,
             {"left": "left", "right": "right", "bottom": "bottom", "top": "interface"})

    (d / "flow_nonmatch.in").write_text(
        (d / "flow_match.in").read_text(encoding="utf-8")
        .replace("mesh/fluid_match.msh", "mesh/fluid_nonmatch.msh")
        .replace("parabolic 0.2", "parabolic 0.5")
        .replace("temperature = zeroGradient\n[boundary.outlet]",
                 "temperature = fixedValue 300.0\n[boundary.outlet]"), encoding="utf-8")
    (d / "solid_nonmatch.in").write_text(
        (d / "solid_match.in").read_text(encoding="utf-8")
        .replace("mesh/solid_match.msh", "mesh/solid_nonmatch.msh"), encoding="utf-8")
    (d / "nonmatching.in").write_text("""physics = coupled
coupling_type = flow_heat
flow_case = flow_nonmatch.in
solid_heat_case = solid_nonmatch.in
flow_interface_patch = interface
solid_interface_patch = interface
max_coupling_iterations = 200
coupling_tolerance = 1.0e-8
coupling_relaxation = 0.8
flow_sub_iterations = 40
solid_sub_iterations = 40
output_dir = results/nonmatching
""", encoding="utf-8")


def generate_flow_structure():
    # 2. Steady 2-way ALE FSI: laminar channel flow over compliant elastic bottom wall
    d = ROOT / "coupled_flow_structure"
    box_mesh(d / "mesh" / "fluid.msh", 0.0, 4.0, 0.2, 1.0, 32, 12,
             {"left": "inlet", "right": "outlet", "bottom": "interface", "top": "top"})
    box_mesh(d / "mesh" / "solid.msh", 0.0, 4.0, 0.0, 0.2, 24, 6,
             {"left": "left", "right": "right", "bottom": "bottom", "top": "interface"})

    (d / "flow.in").write_text("""physics = flow
flow_model = incompressible
mesh = mesh/fluid.msh
output = results/flow.plt
time_scheme = steady
density = 1.0
viscosity = 0.05
velocity_relaxation = 0.7
pressure_relaxation = 0.3
tolerance = 1.0e-8
continuity_tolerance = 1.0e-9

[boundary.inlet]
velocity = parabolic 1.0
pressure = zeroGradient
[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0.0
[boundary.top]
velocity = noSlip
pressure = zeroGradient
[boundary.interface]
velocity = noSlip
pressure = zeroGradient
""", encoding="utf-8")

    (d / "structure.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/solid.msh
output = results/structure.plt
time_scheme = steady
youngs_modulus = 50.0
poisson_ratio = 0.3
density = 1000.0
thickness = 1.0
plane_condition = plane_strain
elastic_ksp = preonly
elastic_pc = lu

[boundary.bottom]
displacement = clamped
[boundary.left]
displacement = rollerX
[boundary.right]
displacement = rollerX
[boundary.interface]
displacement = free
""", encoding="utf-8")

    (d / "case.in").write_text("""physics = coupled
coupling_type = flow_structure
flow_case = flow.in
structure_case = structure.in
flow_interface_patch = interface
structure_interface_patch = interface
flow_fixed_patches = top
ale_mesh_motion = true
max_coupling_iterations = 30
coupling_tolerance = 1.0e-7
coupling_relaxation = 0.6
flow_sub_iterations = 200
output_dir = results/ale_fsi
""", encoding="utf-8")

    (d / "oneway.in").write_text(
        (d / "case.in").read_text(encoding="utf-8")
        .replace("ale_mesh_motion = true", "ale_mesh_motion = false")
        .replace("max_coupling_iterations = 30", "max_coupling_iterations = 2")
        .replace("results/ale_fsi", "results/oneway_fsi"), encoding="utf-8")


def generate_flow_acoustic():
    # 3a. Multi-region flow -> acoustic uniform convected plane wave (separate meshes!)
    d = ROOT / "coupled_flow_acoustic"
    box_mesh(d / "mesh" / "flow_uniform.msh", 0.0, 2.0, 0.0, 0.5, 40, 8,
             {"left": "inlet", "right": "outlet", "bottom": "bottom", "top": "top"})
    box_mesh(d / "mesh" / "acoustic_uniform.msh", 0.0, 2.0, 0.0, 0.5, 80, 16,
             {"left": "left", "right": "right", "bottom": "bottom", "top": "top"}, composition="mixed")

    (d / "flow_uniform.in").write_text("""physics = flow
flow_model = incompressible
mesh = mesh/flow_uniform.msh
output = results/flow_uniform.plt
time_scheme = steady
density = 1.0
viscosity = 0.01
initial_velocity = 0.3 0.0
tolerance = 1.0e-8
continuity_tolerance = 1.0e-9

[boundary.inlet]
velocity = fixedValue 0.3 0.0
pressure = zeroGradient
[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0.0
[boundary.bottom]
velocity = slip
pressure = zeroGradient
[boundary.top]
velocity = slip
pressure = zeroGradient
""", encoding="utf-8")

    period = 1.0 / 1.3
    (d / "acoustic_uniform.in").write_text(f"""physics = acoustic
acoustic_discretization = median_dual
mesh = mesh/acoustic_uniform.msh
output = results/acoustic_uniform.plt
density = 1.0
sound_speed = 1.0
mean_velocity = 0.3 0.0
time_scheme = newmark
dt = {period / 160.0:.17g}
end_time = {period:.17g}
initial_condition = plane_wave
initial_amplitude = 1.0
wave_direction = 1.0 0.0
wave_number = 6.283185307179586

[boundary.left]
pressure = planeWave
[boundary.right]
pressure = planeWave
[boundary.bottom]
pressure = rigid
[boundary.top]
pressure = rigid
""", encoding="utf-8")

    (d / "case.in").write_text(f"""physics = coupled
coupling_type = flow_acoustic
flow_case = flow_uniform.in
acoustic_case = acoustic_uniform.in
transient_flow = false
sound_speed = 1.0
dt = {period / 160.0:.17g}
end_time = {period:.17g}
output_dir = results/uniform
""", encoding="utf-8")

    # 3b. Poiseuille shear-flow refraction of an acoustic pulse
    box_mesh(d / "mesh" / "flow_shear.msh", 0.0, 4.0, 0.0, 1.0, 40, 16,
             {"left": "inlet", "right": "outlet", "bottom": "bottom", "top": "top"})
    box_mesh(d / "mesh" / "acoustic_shear.msh", 0.0, 4.0, 0.0, 1.0, 80, 20,
             {"left": "left", "right": "right", "bottom": "bottom", "top": "top"})

    (d / "flow_shear.in").write_text("""physics = flow
flow_model = incompressible
mesh = mesh/flow_shear.msh
output = results/flow_shear.plt
time_scheme = steady
density = 1.0
viscosity = 0.02
tolerance = 1.0e-8
continuity_tolerance = 1.0e-9

[boundary.inlet]
velocity = parabolic 0.25
pressure = zeroGradient
[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0.0
[boundary.bottom]
velocity = noSlip
pressure = zeroGradient
[boundary.top]
velocity = noSlip
pressure = zeroGradient
""", encoding="utf-8")

    (d / "acoustic_shear.in").write_text("""physics = acoustic
acoustic_discretization = median_dual
mesh = mesh/acoustic_shear.msh
output = results/acoustic_shear.plt
density = 1.0
sound_speed = 1.0
mean_velocity = 0.0 0.0
time_scheme = newmark
dt = 0.01
end_time = 1.5
initial_condition = gaussian_pulse
initial_amplitude = 1.0
gaussian_center = 1.0 0.5
gaussian_width = 0.16
wave_direction = 1.0 0.0

[boundary.left]
pressure = absorbing
[boundary.right]
pressure = absorbing
[boundary.bottom]
pressure = rigid
[boundary.top]
pressure = rigid
""", encoding="utf-8")

    (d / "shear.in").write_text("""physics = coupled
coupling_type = flow_acoustic
flow_case = flow_shear.in
acoustic_case = acoustic_shear.in
transient_flow = false
sound_speed = 1.0
dt = 0.01
end_time = 1.5
output_dir = results/shear
""", encoding="utf-8")


def generate_structure_acoustic():
    # 4. Two-way vibroacoustics: elastic bar [0,1] coupled to acoustic cavity [1,2]
    # Exact coupled dispersion: Z_s*cot(w*L_s/c_s) + Z_a*cot(w*L_a/c_a) = 0
    # Here E=75, nu=0.25 (plane strain -> M=90), rho_s=10 -> c_s=3, Z_s=30;
    # rho_a=1, c_a=2 -> Z_a=2; coupled fundamental freq shifts cleanly below vacuum freq 3*pi/2=4.7124
    d = ROOT / "coupled_structure_acoustic"
    box_mesh(d / "mesh" / "structure.msh", 0.0, 1.0, 0.0, 0.5, 20, 4,
             {"left": "left", "right": "interface", "bottom": "bottom", "top": "top"})
    box_mesh(d / "mesh" / "acoustic.msh", 1.0, 2.0, 0.0, 0.5, 20, 4,
             {"left": "interface", "right": "right", "bottom": "bottom", "top": "top"})

    (d / "structure.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/structure.msh
output = results/structure.plt
time_scheme = newmark
youngs_modulus = 75.0
poisson_ratio = 0.25
density = 10.0
thickness = 1.0
plane_condition = plane_strain
initial_condition = longitudinal_mode
initial_amplitude = 0.001
mode_number = 1
elastic_ksp = preonly
elastic_pc = lu

[boundary.left]
displacement = clamped
[boundary.right]
displacement = free
[boundary.bottom]
displacement = rollerY
[boundary.top]
displacement = rollerY
""", encoding="utf-8")
    # Patch name on right is 'interface'
    (d / "structure.in").write_text(
        (d / "structure.in").read_text(encoding="utf-8").replace("[boundary.right]", "[boundary.interface]"),
        encoding="utf-8")

    (d / "acoustic.in").write_text("""physics = acoustic
acoustic_discretization = median_dual
mesh = mesh/acoustic.msh
output = results/acoustic.plt
density = 1.0
sound_speed = 2.0
mean_velocity = 0.0 0.0
time_scheme = newmark
initial_condition = zero

[boundary.interface]
pressure = vibrating
[boundary.right]
pressure = rigid
[boundary.bottom]
pressure = rigid
[boundary.top]
pressure = rigid
""", encoding="utf-8")

    (d / "case.in").write_text("""physics = coupled
coupling_type = structure_acoustic
structure_case = structure.in
acoustic_case = acoustic.in
structure_interface_patch = interface
acoustic_interface_patch = interface
dt = 0.005
end_time = 4.0
max_coupling_iterations = 25
coupling_tolerance = 1.0e-8
coupling_relaxation = 0.7
output_dir = results/vibro
""", encoding="utf-8")


def generate_flow_heat_structure():
    # 5. 3-Field Multi-Region FTSI: Heated laminar channel + CHT solid slab + thermoelastic deformation + ALE
    d = ROOT / "coupled_flow_heat_structure"
    box_mesh(d / "mesh" / "fluid.msh", 0.0, 4.0, 0.5, 1.0, 32, 10,
             {"left": "inlet", "right": "outlet", "bottom": "interface", "top": "top"})
    box_mesh(d / "mesh" / "solid.msh", 0.0, 4.0, 0.0, 0.5, 24, 8,
             {"left": "left", "right": "right", "bottom": "bottom", "top": "interface"})

    (d / "flow.in").write_text("""physics = flow
flow_model = incompressible
energy = true
mesh = mesh/fluid.msh
output = results/flow.plt
time_scheme = steady
density = 1.0
viscosity = 0.05
thermal_conductivity = 1.0
specific_heat = 1.0
initial_temperature = 320.0
velocity_relaxation = 0.7
pressure_relaxation = 0.3
energy_relaxation = 0.9
tolerance = 1.0e-8
continuity_tolerance = 1.0e-9

[boundary.inlet]
velocity = parabolic 0.5
pressure = zeroGradient
temperature = fixedValue 300.0
[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0.0
temperature = zeroGradient
[boundary.top]
velocity = noSlip
pressure = zeroGradient
temperature = fixedValue 300.0
[boundary.interface]
velocity = noSlip
pressure = zeroGradient
temperature = coupled
""", encoding="utf-8")

    (d / "solid_heat.in").write_text("""physics = heat
mesh = mesh/solid.msh
output = results/solid_heat.plt
time_scheme = steady
density = 1.0
heat_capacity = 1.0
conductivity = 4.0
initial_temperature = 360.0
tolerance = 1.0e-10

[boundary.left]
temperature = adiabatic
[boundary.right]
temperature = adiabatic
[boundary.bottom]
temperature = fixedValue 400.0
[boundary.interface]
temperature = coupled
""", encoding="utf-8")

    (d / "structure.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/solid.msh
output = results/structure.plt
time_scheme = steady
youngs_modulus = 2000.0
poisson_ratio = 0.25
density = 7800.0
thickness = 1.0
plane_condition = plane_strain
thermal_expansion = 4.0e-4
reference_temperature = 300.0
elastic_ksp = preonly
elastic_pc = lu

[boundary.bottom]
displacement = clamped
[boundary.left]
displacement = rollerX
[boundary.right]
displacement = rollerX
[boundary.interface]
displacement = free
""", encoding="utf-8")

    (d / "case.in").write_text("""physics = coupled
coupling_type = flow_heat_structure
flow_case = flow.in
solid_heat_case = solid_heat.in
structure_case = structure.in
flow_interface_patch = interface
solid_heat_interface_patch = interface
structure_interface_patch = interface
flow_fixed_patches = top
ale_mesh_motion = true
max_outer_iterations = 20
max_cht_iterations = 80
cht_tolerance = 1.0e-8
coupling_tolerance = 1.0e-7
cht_relaxation = 0.8
coupling_relaxation = 0.6
flow_sub_iterations = 60
solid_sub_iterations = 40
output_dir = results/ftsi
""", encoding="utf-8")


def main():
    generate_flow_heat()
    generate_flow_structure()
    generate_flow_acoustic()
    generate_structure_acoustic()
    generate_flow_heat_structure()
    print("Generated all 5 multiphysics coupling case suites.")


if __name__ == "__main__":
    main()
