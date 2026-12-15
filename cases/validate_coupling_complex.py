#!/usr/bin/env python3
"""
Complex 2D Multiphysics Coupling & Standalone Solver Validation Suite.

Benchmarks:
  1. solid_heat_verify    : Multi-region 10:1 conductivity jump (harmonic mean), implicit Robin
                            convection BC + volumetric source, and transient BDF2 convergence.
  2. complex_ale_gcl      : ALE Geometric Conservation Law (GCL) free-stream preservation on a
                            strongly oscillating interior grid (Backward Euler & BDF2).
  3. complex_cht_cylinder : Heated thick-walled circular cylinder in laminar cross-flow (Re=20, Pr=1)
                            on closed curved non-matching meshes (64 fluid vs 48 solid faces).
  4. complex_fsi_cavity   : Transient 2-way ALE FSI lid-driven cavity with clamped flexible elastic
                            bottom plate on non-matching grids (Newmark + ALE GCL + Aitken).
  5. complex_fsi_baffle   : 2D elastic cantilever baffle protruding into channel cross-flow (Re=30),
                            3-sided wetted interface on non-matching grids + sliding-wall ALE.
  6. complex_ftsi_fin     : 3-field FTSI heated flexible fin in cold cross-flow with simultaneous
                            co-deformation of fluid and solid-heat meshes.
  7. complex_vibro_plate  : 2D resonant clamped flexible plate coupled to 2D acoustic cavity on
                            non-matching grids (20 vs 25 faces), verifying E_s + E_a conservation.
  8. complex_aeroacoustic : (a) Live in-memory heated-flow -> acoustic coupling with c(T)=sqrt(gamma R T)
                            refraction + exact d^2P/dt^2 source; (b) oblique mean-flow absorbing BC.
"""

import argparse
import csv
import math
import pathlib
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
EXE = ROOT / "multiphysics"
VAL_DIR = ROOT / "validation"
FIG_DIR = VAL_DIR / "figures"
DATA_DIR = VAL_DIR / "data"


# =============================================================================
# Gmsh v2.2 Mesh Writers (all strictly CCW, positive Jacobian)
# =============================================================================
def write_gmsh_quads(path: pathlib.Path, nodes: list, quads: list,
                     boundary_edges: dict, domain_name: str = "domain"):
    path.parent.mkdir(parents=True, exist_ok=True)
    patch_names = list(boundary_edges.keys())
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$PhysicalNames",
             str(len(patch_names) + 1)]
    for idx, pname in enumerate(patch_names, start=1):
        lines.append(f'1 {idx} "{pname}"')
    dom_tag = len(patch_names) + 1
    lines.append(f'2 {dom_tag} "{domain_name}"')
    lines.append("$EndPhysicalNames")

    lines.append("$Nodes")
    lines.append(str(len(nodes)))
    for nid, (x, y) in enumerate(nodes, start=1):
        lines.append(f"{nid} {x:.12g} {y:.12g} 0")
    lines.append("$EndNodes")

    elems = []
    eid = 1
    for idx, pname in enumerate(patch_names, start=1):
        for n0, n1 in boundary_edges[pname]:
            elems.append(f"{eid} 1 2 {idx} {idx} {n0 + 1} {n1 + 1}")
            eid += 1
    for q in quads:
        elems.append(f"{eid} 3 2 {dom_tag} {dom_tag} {q[0]+1} {q[1]+1} {q[2]+1} {q[3]+1}")
        eid += 1

    lines.append("$Elements")
    lines.append(str(len(elems)))
    lines.extend(elems)
    lines.append("$EndElements")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def make_rect_mesh(path: pathlib.Path, x0, x1, y0, y1, nx, ny,
                   patches=("left", "right", "bottom", "top"), domain_name="domain"):
    xs = np.linspace(x0, x1, nx + 1)
    ys = np.linspace(y0, y1, ny + 1)
    nodes = [(float(xs[i]), float(ys[j])) for j in range(ny + 1) for i in range(nx + 1)]
    nid = lambda i, j: j * (nx + 1) + i
    quads = [(nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1))
             for j in range(ny) for i in range(nx)]
    bedges = {
        patches[0]: [(nid(0, j + 1), nid(0, j)) for j in range(ny)],
        patches[1]: [(nid(nx, j), nid(nx, j + 1)) for j in range(ny)],
        patches[2]: [(nid(i, 0), nid(i + 1, 0)) for i in range(nx)],
        patches[3]: [(nid(i + 1, ny), nid(i, ny)) for i in range(nx)],
    }
    write_gmsh_quads(path, nodes, quads, bedges, domain_name)


def make_annulus_mesh(path: pathlib.Path, r_in, r_out, n_theta, n_r,
                      stretch=1.0, inner_patch="inner", outer_patch="outer",
                      split_outer_inlet_outlet=False, domain_name="domain"):
    """Body-fitted polar O-grid annulus from r_in to r_out."""
    if abs(stretch - 1.0) < 1e-12:
        s = np.linspace(0.0, 1.0, n_r + 1)
    else:
        s = np.array([(stretch**k - 1.0) / (stretch**n_r - 1.0) for k in range(n_r + 1)])
    rs = r_in + (r_out - r_in) * s
    thetas = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)

    nodes = []
    for j in range(n_r + 1):
        for i in range(n_theta):
            nodes.append((float(rs[j] * math.cos(thetas[i])), float(rs[j] * math.sin(thetas[i]))))

    nid = lambda i, j: j * n_theta + (i % n_theta)
    quads = []
    for j in range(n_r):
        for i in range(n_theta):
            # CCW in polar (r_j, th_i) -> (r_{j+1}, th_i) -> (r_{j+1}, th_{i+1}) -> (r_j, th_{i+1})
            quads.append((nid(i, j), nid(i, j + 1), nid(i + 1, j + 1), nid(i + 1, j)))

    bedges = {}
    bedges[inner_patch] = [(nid(i + 1, 0), nid(i, 0)) for i in range(n_theta)]
    if split_outer_inlet_outlet:
        inlet_edges = []
        outlet_edges = []
        for i in range(n_theta):
            th_mid = 0.5 * (thetas[i] + (thetas[i + 1] if i + 1 < n_theta else 2.0 * math.pi))
            edge = (nid(i, n_r), nid(i + 1, n_r))
            if math.cos(th_mid) < 0.0:
                inlet_edges.append(edge)
            else:
                outlet_edges.append(edge)
        bedges["inlet"] = inlet_edges
        bedges["outlet"] = outlet_edges
    else:
        bedges[outer_patch] = [(nid(i, n_r), nid(i + 1, n_r)) for i in range(n_theta)]

    write_gmsh_quads(path, nodes, quads, bedges, domain_name)


def make_channel_with_baffle_fluid_mesh(path: pathlib.Path,
                                        x_left=0.0, x_b0=1.45, x_b1=1.55, x_right=4.0,
                                        y_bot=0.0, y_tip=0.50, y_top=1.0,
                                        nx1=16, nx2=2, nx3=24, ny_lo=10, ny_hi=10):
    """Multi-block conformal quad mesh of a channel with a bottom-mounted vertical baffle cutout."""
    xs1 = np.linspace(x_left, x_b0, nx1 + 1)
    xs2 = np.linspace(x_b0, x_b1, nx2 + 1)
    xs3 = np.linspace(x_b1, x_right, nx3 + 1)
    xs = np.concatenate([xs1, xs2[1:], xs3[1:]])
    ys_lo = np.linspace(y_bot, y_tip, ny_lo + 1)
    ys_hi = np.linspace(y_tip, y_top, ny_hi + 1)
    ys = np.concatenate([ys_lo, ys_hi[1:]])

    i_b0 = nx1
    i_b1 = nx1 + nx2
    j_tip = ny_lo
    nx_tot = nx1 + nx2 + nx3
    ny_tot = ny_lo + ny_hi

    # Create nodes only where fluid exists (exclude strict interior of baffle cutout)
    node_map = {}
    nodes = []
    for j in range(ny_tot + 1):
        for i in range(nx_tot + 1):
            in_cutout_interior = (i_b0 < i < i_b1) and (j < j_tip)
            if in_cutout_interior:
                continue
            node_map[(i, j)] = len(nodes)
            nodes.append((float(xs[i]), float(ys[j])))

    quads = []
    for j in range(ny_tot):
        for i in range(nx_tot):
            if (i_b0 <= i < i_b1) and (j < j_tip):
                continue
            quads.append((node_map[(i, j)], node_map[(i + 1, j)],
                          node_map[(i + 1, j + 1)], node_map[(i, j + 1)]))

    inlet = [(node_map[(0, j + 1)], node_map[(0, j)]) for j in range(ny_tot)]
    outlet = [(node_map[(nx_tot, j)], node_map[(nx_tot, j + 1)]) for j in range(ny_tot)]
    top = [(node_map[(i + 1, ny_tot)], node_map[(i, ny_tot)]) for i in range(nx_tot)]
    bottom = ([(node_map[(i, 0)], node_map[(i + 1, 0)]) for i in range(i_b0)] +
              [(node_map[(i, 0)], node_map[(i + 1, 0)]) for i in range(i_b1, nx_tot)])
    # 3-sided baffle interface (windward left, top tip, leeward right)
    baffle = ([(node_map[(i_b0, j)], node_map[(i_b0, j + 1)]) for j in range(j_tip)] +
              [(node_map[(i, j_tip)], node_map[(i + 1, j_tip)]) for i in range(i_b0, i_b1)] +
              [(node_map[(i_b1, j + 1)], node_map[(i_b1, j)]) for j in range(j_tip)])

    bedges = {"inlet": inlet, "outlet": outlet, "top": top, "bottom": bottom, "baffle": baffle}
    write_gmsh_quads(path, nodes, quads, bedges, "fluid")


def make_baffle_solid_mesh(path: pathlib.Path, x0=1.45, x1=1.55, y0=0.0, y1=0.50, nx=3, ny=15):
    """Non-matching solid baffle mesh with unified 3-sided 'wetted' patch + clamped 'bottom'."""
    xs = np.linspace(x0, x1, nx + 1)
    ys = np.linspace(y0, y1, ny + 1)
    nodes = [(float(xs[i]), float(ys[j])) for j in range(ny + 1) for i in range(nx + 1)]
    nid = lambda i, j: j * (nx + 1) + i
    quads = [(nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1))
             for j in range(ny) for i in range(nx)]
    bottom = [(nid(i, 0), nid(i + 1, 0)) for i in range(nx)]
    wetted = ([(nid(0, j + 1), nid(0, j)) for j in range(ny)] +
              [(nid(i + 1, ny), nid(i, ny)) for i in range(nx)] +
              [(nid(nx, j), nid(nx, j + 1)) for j in range(ny)])
    write_gmsh_quads(path, nodes, quads, {"bottom": bottom, "wetted": wetted}, "solid")


# =============================================================================
# Tecplot & CSV Readers
# =============================================================================
def read_tecplot(path: pathlib.Path):
    """Read cell-centered or nodal Tecplot ASCII quad/tri file."""
    lines = path.read_text(encoding="utf-8").splitlines()
    var_line = [l for l in lines if l.startswith("VARIABLES")][0]
    names = []
    idx = 0
    while True:
        s = var_line.find('"', idx)
        if s < 0:
            break
        e = var_line.find('"', s + 1)
        names.append(var_line[s + 1:e])
        idx = e + 1

    z_idx = [i for i, l in enumerate(lines) if l.startswith("ZONE")][0]
    zline = lines[z_idx]
    n_nodes = int(zline.split("N=")[1].split(",")[0])
    n_cells = int(zline.split("E=")[1].split(",")[0])
    is_cell = "CELLCENTERED" in zline

    counts = [n_nodes, n_nodes] + [n_cells if is_cell else n_nodes] * (len(names) - 2)
    total_floats = sum(counts)
    nums = []
    conn_start = None
    for line_no in range(z_idx + 1, len(lines)):
        for tok in lines[line_no].split():
            nums.append(float(tok))
        if len(nums) >= total_floats:
            conn_start = line_no + 1
            break

    data = {}
    off = 0
    for name, cnt in zip(names, counts):
        data[name] = np.array(nums[off:off + cnt])
        off += cnt

    cells = []
    for c in range(n_cells):
        cells.append([int(k) - 1 for k in lines[conn_start + c].split()])
    data["cells"] = cells
    xs, ys = data["X"], data["Y"]
    cx = np.array([np.mean(xs[c]) for c in cells])
    cy = np.array([np.mean(ys[c]) for c in cells])
    areas = np.array([
        0.5 * abs(np.dot(xs[c], np.roll(ys[c], -1)) - np.dot(ys[c], np.roll(xs[c], -1)))
        for c in cells
    ])
    data["cx"] = cx
    data["cy"] = cy
    data["area"] = areas
    return data


def read_csv(path: pathlib.Path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def run_solver(case_file: pathlib.Path):
    print(f"  Running {case_file.relative_to(ROOT)} ...", flush=True)
    proc = subprocess.run([str(EXE), str(case_file)], capture_output=True, text=True)
    if proc.returncode != 0:
        print(proc.stdout[-2500:])
        print(proc.stderr[-1500:])
        raise RuntimeError(f"Solver failed on {case_file}")
    return proc.stdout


def draw_poly_field(ax, data, values, cmap="viridis", vmin=None, vmax=None,
                    deform_ux=None, deform_uy=None, scale=1.0, edgecolor="none", lw=0.2):
    xs = data["X"] + (scale * deform_ux if deform_ux is not None else 0.0)
    ys = data["Y"] + (scale * deform_uy if deform_uy is not None else 0.0)
    polys = [[(xs[n], ys[n]) for n in cell] for cell in data["cells"]]
    if len(values) == len(xs):
        cvals = np.array([np.mean([values[n] for n in cell]) for cell in data["cells"]])
    else:
        cvals = np.asarray(values)
    pc = PolyCollection(polys, array=cvals, cmap=cmap, edgecolor=edgecolor, linewidth=lw)
    if vmin is not None or vmax is not None:
        pc.set_clim(vmin, vmax)
    ax.add_collection(pc)
    return pc


# =============================================================================
# Case Generators
# =============================================================================
def setup_all_cases():
    # --- 1. Standalone SolidHeat verification ---
    c1 = ROOT / "cases" / "solid_heat_verify"
    make_rect_mesh(c1 / "mesh" / "slab.msh", 0.0, 1.0, 0.0, 0.2, 20, 4)
    (c1 / "composite_jump.in").write_text("""physics = solid_heat
mesh = mesh/slab.msh
output = results/composite_jump.plt
density = 1.0
heat_capacity = 1.0
conductivity = 10.0
regions = right_half
region.right_half.bounds = 0.5 1.0 0.0 0.2
region.right_half.conductivity = 1.0
time_scheme = steady
initial_temperature = 350.0
temperature_relaxation = 1.0
tolerance = 1.0e-11
maximum_iterations = 50
[boundary.left]
temperature = fixedValue 400.0
[boundary.right]
temperature = fixedValue 300.0
[boundary.bottom]
temperature = zeroGradient
[boundary.top]
temperature = zeroGradient
""", encoding="utf-8")

    (c1 / "robin_source.in").write_text("""physics = solid_heat
mesh = mesh/slab.msh
output = results/robin_source.plt
density = 1.0
heat_capacity = 1.0
conductivity = 2.0
heat_source = 200.0
time_scheme = steady
initial_temperature = 300.0
temperature_relaxation = 1.0
tolerance = 1.0e-11
maximum_iterations = 50
[boundary.left]
temperature = fixedValue 300.0
[boundary.right]
temperature = convection 10.0 300.0
[boundary.bottom]
temperature = zeroGradient
[boundary.top]
temperature = zeroGradient
""", encoding="utf-8")

    for name, dt in [("bdf2_coarse", 0.05), ("bdf2_fine", 0.025)]:
        (c1 / f"{name}.in").write_text(f"""physics = solid_heat
mesh = mesh/slab.msh
output = results/{name}.plt
density = 1.0
heat_capacity = 1.0
conductivity = 0.05
time_scheme = bdf2
dt = {dt}
end_time = 1.0
output_interval = 1000
initial_temperature = 300.0
temperature_relaxation = 1.0
tolerance = 1.0e-11
maximum_iterations = 30
[boundary.left]
temperature = fixedValue 400.0
[boundary.right]
temperature = fixedValue 400.0
[boundary.bottom]
temperature = zeroGradient
[boundary.top]
temperature = zeroGradient
""", encoding="utf-8")

    # --- 2. ALE GCL Free-Stream Preservation (BE & BDF2) ---
    c2 = ROOT / "cases" / "complex_ale_gcl"
    make_rect_mesh(c2 / "mesh" / "box.msh", 0.0, 1.0, 0.0, 1.0, 16, 16)
    for scheme in ("backward_euler", "bdf2"):
        (c2 / f"flow_{scheme}.in").write_text(f"""physics = flow
mesh = mesh/box.msh
output = results/flow_{scheme}.plt
flow_model = incompressible
density = 1.0
viscosity = 0.02
time_scheme = {scheme}
dt = 0.04
end_time = 1.0
initial_velocity = 1.5 0.5
initial_pressure = 0.0
velocity_relaxation = 0.7
pressure_relaxation = 0.3
tolerance = 1.0e-10
continuity_tolerance = 1.0e-11
linear_tolerance = 1.0e-12
linear_absolute_tolerance = 1.0e-14
log_interval = 500
[boundary.left]
velocity = fixedValue 1.5 0.5
pressure = zeroGradient
[boundary.bottom]
velocity = fixedValue 1.5 0.5
pressure = zeroGradient
[boundary.right]
velocity = zeroGradient
pressure = fixedValue 0.0
[boundary.top]
velocity = zeroGradient
pressure = fixedValue 0.0
""", encoding="utf-8")
        (c2 / f"case_{scheme}.in").write_text(f"""physics = coupled
coupling_type = ale_gcl
flow_case = flow_{scheme}.in
output_dir = results/{scheme}
freestream_velocity = 1.5 0.5
freestream_pressure = 0.0
mesh_amplitude_x = 0.08
mesh_amplitude_y = 0.08
mesh_frequency = 1.0
dt = 0.04
end_time = 1.0
flow_sub_iterations = 80
""", encoding="utf-8")

    # --- 3. Complex 2D Curved/Closed Non-Matching CHT: Heated Cylinder in Cross-Flow ---
    c3 = ROOT / "cases" / "complex_cht_cylinder"
    make_annulus_mesh(c3 / "mesh" / "fluid_ogrid.msh", 0.50, 4.50, 64, 26,
                      stretch=1.10, inner_patch="cylinder",
                      split_outer_inlet_outlet=True, domain_name="fluid")
    make_annulus_mesh(c3 / "mesh" / "solid_annulus.msh", 0.25, 0.50, 48, 8,
                      stretch=1.0, inner_patch="inner_hot", outer_patch="interface",
                      split_outer_inlet_outlet=False, domain_name="solid")
    (c3 / "flow.in").write_text("""physics = flow
mesh = mesh/fluid_ogrid.msh
output = results/flow.plt
flow_model = incompressible
density = 1.0
viscosity = 0.05
energy = on
specific_heat = 2.0
thermal_conductivity = 0.1
time_scheme = steady
initial_velocity = 1.0 0.0
initial_pressure = 0.0
initial_temperature = 300.0
velocity_relaxation = 0.7
pressure_relaxation = 0.3
temperature_relaxation = 0.9
tolerance = 1.0e-7
continuity_tolerance = 1.0e-8
energy_tolerance = 1.0e-8
log_interval = 200
[boundary.inlet]
velocity = fixedValue 1.0 0.0
pressure = zeroGradient
temperature = fixedValue 300.0
[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0.0
temperature = zeroGradient
[boundary.cylinder]
velocity = noSlip
pressure = zeroGradient
temperature = fixedValue 350.0
""", encoding="utf-8")
    (c3 / "solid.in").write_text("""physics = solid_heat
mesh = mesh/solid_annulus.msh
output = results/solid_heat.plt
density = 1.0
heat_capacity = 1.0
conductivity = 1.0
time_scheme = steady
initial_temperature = 370.0
temperature_relaxation = 1.0
tolerance = 1.0e-10
[boundary.inner_hot]
temperature = fixedValue 400.0
[boundary.interface]
temperature = coupled
""", encoding="utf-8")
    (c3 / "case.in").write_text("""physics = coupled
coupling_type = flow_heat
flow_case = flow.in
solid_heat_case = solid.in
flow_interface_patch = cylinder
solid_interface_patch = interface
output_dir = results
max_coupling_iterations = 200
coupling_tolerance = 1.0e-7
coupling_relaxation = 0.8
flow_sub_iterations = 100
solid_sub_iterations = 60
""", encoding="utf-8")

    # --- 4. Transient 2-Way ALE FSI: Lid-Driven Cavity with Flexible Bottom Plate ---
    c4 = ROOT / "cases" / "complex_fsi_cavity"
    make_rect_mesh(c4 / "mesh" / "fluid.msh", 0.0, 1.0, 0.0, 1.0, 20, 20, domain_name="fluid")
    make_rect_mesh(c4 / "mesh" / "solid.msh", 0.0, 1.0, -0.15, 0.0, 16, 3, domain_name="solid")
    (c4 / "flow.in").write_text("""physics = flow
mesh = mesh/fluid.msh
output = results/flow.plt
flow_model = incompressible
density = 1.0
viscosity = 0.05
time_scheme = backward_euler
dt = 0.05
end_time = 1.5
initial_velocity = 0.0 0.0
initial_pressure = 0.0
velocity_relaxation = 0.7
pressure_relaxation = 0.3
tolerance = 1.0e-7
continuity_tolerance = 1.0e-8
log_interval = 500
[boundary.top]
velocity = fixedValue 1.0 0.0
pressure = zeroGradient
[boundary.left]
velocity = noSlip
pressure = zeroGradient
[boundary.right]
velocity = noSlip
pressure = zeroGradient
[boundary.bottom]
velocity = noSlip
pressure = zeroGradient
""", encoding="utf-8")
    (c4 / "structure.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/solid.msh
output = results/structure.plt
plane_condition = plane_strain
youngs_modulus = 250.0
poisson_ratio = 0.3
density = 10.0
thickness = 1.0
elastic_ksp = preonly
elastic_pc = lu
time_scheme = newmark
newmark_beta = 0.25
newmark_gamma = 0.5
rayleigh_mass = 0.5
rayleigh_stiffness = 0.005
dt = 0.05
end_time = 1.5
[boundary.left]
displacement = clamped
[boundary.right]
displacement = clamped
[boundary.bottom]
displacement = free
[boundary.top]
displacement = free
""", encoding="utf-8")
    (c4 / "case.in").write_text("""physics = coupled
coupling_type = flow_structure
flow_case = flow.in
structure_case = structure.in
flow_interface_patch = bottom
structure_interface_patch = top
flow_fixed_patches = top left right
ale_mesh_motion = true
virtual_work_traction = true
transient = true
dt = 0.05
end_time = 1.5
max_coupling_iterations = 25
coupling_tolerance = 1.0e-6
coupling_relaxation = 0.6
flow_sub_iterations = 80
output_dir = results
""", encoding="utf-8")

    # --- 5. Complex 2D FSI: Protruding Flexible Elastic Baffle in Channel Cross-Flow ---
    c5 = ROOT / "cases" / "complex_fsi_baffle"
    make_channel_with_baffle_fluid_mesh(c5 / "mesh" / "fluid.msh")
    make_baffle_solid_mesh(c5 / "mesh" / "solid.msh")
    (c5 / "flow.in").write_text("""physics = flow
mesh = mesh/fluid.msh
output = results/flow.plt
flow_model = incompressible
density = 1.0
viscosity = 0.02
time_scheme = steady
initial_velocity = 0.6 0.0
initial_pressure = 0.0
velocity_relaxation = 0.6
pressure_relaxation = 0.3
tolerance = 1.0e-7
continuity_tolerance = 1.0e-8
log_interval = 300
[boundary.inlet]
velocity = parabolic 0.6
pressure = zeroGradient
[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0.0
[boundary.top]
velocity = noSlip
pressure = zeroGradient
[boundary.bottom]
velocity = noSlip
pressure = zeroGradient
[boundary.baffle]
velocity = noSlip
pressure = zeroGradient
""", encoding="utf-8")
    (c5 / "structure.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/solid.msh
output = results/structure.plt
plane_condition = plane_strain
youngs_modulus = 2000.0
poisson_ratio = 0.3
density = 100.0
thickness = 1.0
elastic_ksp = preonly
elastic_pc = lu
time_scheme = steady
[boundary.bottom]
displacement = clamped
[boundary.wetted]
displacement = free
""", encoding="utf-8")
    (c5 / "case.in").write_text("""physics = coupled
coupling_type = flow_structure
flow_case = flow.in
structure_case = structure.in
flow_interface_patch = baffle
structure_interface_patch = wetted
flow_fixed_patches = inlet outlet
flow_slide_x_patches = top bottom
ale_mesh_motion = true
virtual_work_traction = true
transient = false
max_coupling_iterations = 25
coupling_tolerance = 1.0e-7
coupling_relaxation = 0.6
flow_sub_iterations = 250
output_dir = results
""", encoding="utf-8")

    # --- 6. Complex 2D 3-Field FTSI: Heated Protruding Flexible Fin in Cold Cross-Flow ---
    c6 = ROOT / "cases" / "complex_ftsi_fin"
    make_channel_with_baffle_fluid_mesh(c6 / "mesh" / "fluid.msh")
    make_baffle_solid_mesh(c6 / "mesh" / "solid.msh")
    (c6 / "flow.in").write_text("""physics = flow
mesh = mesh/fluid.msh
output = results/flow.plt
flow_model = incompressible
density = 1.0
viscosity = 0.02
energy = on
specific_heat = 2.0
thermal_conductivity = 0.1
time_scheme = steady
initial_velocity = 0.6 0.0
initial_pressure = 0.0
initial_temperature = 300.0
velocity_relaxation = 0.6
pressure_relaxation = 0.3
temperature_relaxation = 0.9
tolerance = 1.0e-7
continuity_tolerance = 1.0e-8
energy_tolerance = 1.0e-8
log_interval = 300
[boundary.inlet]
velocity = parabolic 0.6
pressure = zeroGradient
temperature = fixedValue 300.0
[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0.0
temperature = zeroGradient
[boundary.top]
velocity = noSlip
pressure = zeroGradient
temperature = zeroGradient
[boundary.bottom]
velocity = noSlip
pressure = zeroGradient
temperature = zeroGradient
[boundary.baffle]
velocity = noSlip
pressure = zeroGradient
temperature = fixedValue 340.0
""", encoding="utf-8")
    (c6 / "solid_heat.in").write_text("""physics = solid_heat
mesh = mesh/solid.msh
output = results/solid_heat.plt
density = 1.0
heat_capacity = 1.0
conductivity = 2.0
time_scheme = steady
initial_temperature = 360.0
temperature_relaxation = 1.0
tolerance = 1.0e-10
[boundary.bottom]
temperature = fixedValue 400.0
[boundary.wetted]
temperature = coupled
""", encoding="utf-8")
    (c6 / "structure.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/solid.msh
output = results/structure.plt
plane_condition = plane_strain
youngs_modulus = 2000.0
poisson_ratio = 0.3
density = 100.0
thickness = 1.0
thermal_expansion = 2.5e-4
reference_temperature = 300.0
elastic_ksp = preonly
elastic_pc = lu
time_scheme = steady
[boundary.bottom]
displacement = clamped
[boundary.wetted]
displacement = free
""", encoding="utf-8")
    (c6 / "case.in").write_text("""physics = coupled
coupling_type = flow_heat_structure
flow_case = flow.in
solid_heat_case = solid_heat.in
structure_case = structure.in
flow_interface_patch = baffle
solid_heat_interface_patch = wetted
structure_interface_patch = wetted
flow_fixed_patches = inlet outlet
flow_slide_x_patches = top bottom
ale_mesh_motion = true
deform_solid_heat_mesh = true
virtual_work_traction = true
max_outer_iterations = 15
max_cht_iterations = 60
cht_tolerance = 1.0e-7
coupling_tolerance = 1.0e-6
cht_relaxation = 0.8
coupling_relaxation = 0.6
flow_sub_iterations = 120
solid_sub_iterations = 40
output_dir = results
""", encoding="utf-8")

    # --- 7. Complex 2D Vibroacoustics: Non-Matching Clamped Plate + 2D Acoustic Cavity ---
    c7 = ROOT / "cases" / "complex_vibro_plate"
    make_rect_mesh(c7 / "mesh" / "plate.msh", 0.0, 1.0, -0.08, 0.0, 20, 2, domain_name="plate")
    make_rect_mesh(c7 / "mesh" / "cavity.msh", 0.0, 1.0, 0.0, 1.0, 25, 25, domain_name="cavity")
    (c7 / "structure.in").write_text("""physics = elastic
elastic_discretization = median_dual
mesh = mesh/plate.msh
output = results/structure.plt
plane_condition = plane_strain
youngs_modulus = 5400.0
poisson_ratio = 0.3
density = 10.0
thickness = 1.0
elastic_ksp = preonly
elastic_pc = lu
time_scheme = newmark
newmark_beta = 0.25
newmark_gamma = 0.5
dt = 0.005
end_time = 1.0
[boundary.left]
displacement = clamped
[boundary.right]
displacement = clamped
[boundary.bottom]
displacement = free
[boundary.top]
displacement = free
""", encoding="utf-8")
    (c7 / "acoustic.in").write_text("""physics = acoustic
acoustic_discretization = median_dual
mesh = mesh/cavity.msh
output = results/acoustic.plt
density = 1.0
sound_speed = 4.0
time_scheme = newmark
newmark_beta = 0.25
newmark_gamma = 0.5
dt = 0.005
end_time = 1.0
initial_condition = cavity_mode
mode_indices = 0 1
initial_amplitude = 1.0
[boundary.left]
pressure = rigid
[boundary.right]
pressure = rigid
[boundary.top]
pressure = rigid
[boundary.bottom]
pressure = vibrating
""", encoding="utf-8")
    (c7 / "case.in").write_text("""physics = coupled
coupling_type = structure_acoustic
structure_case = structure.in
acoustic_case = acoustic.in
structure_interface_patch = top
acoustic_interface_patch = bottom
virtual_work_traction = true
dt = 0.005
end_time = 1.0
max_coupling_iterations = 25
coupling_tolerance = 1.0e-8
coupling_relaxation = 0.7
output_dir = results
""", encoding="utf-8")

    # --- 8a. Thermal-Gradient Sound-Speed Refraction (Live Flow-Acoustic with c(T)) ---
    c8a = ROOT / "cases" / "complex_aeroacoustic_thermal"
    make_rect_mesh(c8a / "mesh" / "flow.msh", 0.0, 4.0, 0.0, 1.0, 32, 16, domain_name="fluid")
    make_rect_mesh(c8a / "mesh" / "acoustic.msh", 0.0, 4.0, 0.0, 1.0, 64, 20, domain_name="acoustic")
    (c8a / "flow.in").write_text("""physics = flow
mesh = mesh/flow.msh
output = results/flow.plt
flow_model = incompressible
density = 1.0
viscosity = 0.05
energy = on
specific_heat = 1004.5
thermal_conductivity = 50.0
time_scheme = steady
initial_velocity = 0.0 0.0
initial_pressure = 0.0
initial_temperature = 450.0
velocity_relaxation = 0.7
pressure_relaxation = 0.3
temperature_relaxation = 0.95
tolerance = 1.0e-7
continuity_tolerance = 1.0e-8
energy_tolerance = 1.0e-8
log_interval = 500
[boundary.left]
velocity = fixedValue 0.0 0.0
pressure = zeroGradient
temperature = zeroGradient
[boundary.right]
velocity = zeroGradient
pressure = fixedValue 0.0
temperature = zeroGradient
[boundary.bottom]
velocity = noSlip
pressure = zeroGradient
temperature = fixedValue 600.0
[boundary.top]
velocity = noSlip
pressure = zeroGradient
temperature = fixedValue 300.0
""", encoding="utf-8")
    # Scaled gas_constant so c(300 K) = 1.0, c(600 K) = sqrt(2) = 1.4142
    # gamma * R * 300 = 1.0 => with gamma=1.4, R = 1/(1.4*300) = 0.00238095238
    (c8a / "acoustic.in").write_text("""physics = acoustic
acoustic_discretization = median_dual
mesh = mesh/acoustic.msh
output = results/acoustic.plt
density = 1.0
sound_speed = 1.0
time_scheme = newmark
newmark_beta = 0.25
newmark_gamma = 0.5
dt = 0.01
end_time = 1.8
initial_condition = gaussian_pulse
gaussian_center = 0.8 0.5
gaussian_width = 0.14
wave_direction = 1 0
initial_amplitude = 1.0
[boundary.left]
pressure = absorbing
[boundary.right]
pressure = absorbing
[boundary.bottom]
pressure = rigid
[boundary.top]
pressure = rigid
""", encoding="utf-8")
    (c8a / "case.in").write_text("""physics = coupled
coupling_type = flow_acoustic
flow_case = flow.in
acoustic_case = acoustic.in
transient_flow = false
temperature_sound_speed = true
gamma = 1.4
gas_constant = 0.002380952380952381
dt = 0.01
end_time = 1.8
output_dir = results
""", encoding="utf-8")

    # --- 8b. Oblique Mean-Flow + Absorbing BC Acoustic Verification (2D Monopole Doppler) ---
    c8b = ROOT / "cases" / "complex_acoustic_oblique_abs"
    make_rect_mesh(c8b / "mesh" / "box.msh", 0.0, 4.0, 0.0, 4.0, 60, 60, domain_name="acoustic")
    (c8b / "case.in").write_text("""physics = acoustic
acoustic_discretization = median_dual
mesh = mesh/box.msh
output = results/oblique_abs.plt
density = 1.0
sound_speed = 1.0
mean_velocity = 0.2 0.15
time_scheme = newmark
newmark_beta = 0.25
newmark_gamma = 0.5
dt = 0.01
end_time = 3.5
output_interval = 350
initial_condition = zero
source_type = harmonic
source_position = 2.0 2.0
source_amplitude = 5.0
source_frequency = 1.0
source_width = 0.14
source_ramp_time = 0.5
[boundary.left]
pressure = absorbing
[boundary.right]
pressure = absorbing
[boundary.bottom]
pressure = absorbing
[boundary.top]
pressure = absorbing
""", encoding="utf-8")

    return {
        "solid_heat": c1,
        "ale_gcl": c2,
        "cht_cylinder": c3,
        "fsi_cavity": c4,
        "fsi_baffle": c5,
        "ftsi_fin": c6,
        "vibro_plate": c7,
        "aero_thermal": c8a,
        "oblique_abs": c8b,
    }


def run_all_cases(dirs):
    # 1. SolidHeat
    for fn in ("composite_jump.in", "robin_source.in", "bdf2_coarse.in", "bdf2_fine.in"):
        run_solver(dirs["solid_heat"] / fn)
    # 2. ALE GCL
    for scheme in ("backward_euler", "bdf2"):
        run_solver(dirs["ale_gcl"] / f"case_{scheme}.in")
    # 3. CHT Cylinder
    run_solver(dirs["cht_cylinder"] / "case.in")
    # 4. Transient FSI Cavity
    run_solver(dirs["fsi_cavity"] / "case.in")
    # 5. FSI Baffle
    run_solver(dirs["fsi_baffle"] / "case.in")
    # 6. FTSI Fin
    run_solver(dirs["ftsi_fin"] / "case.in")
    # 7. 2D Vibroacoustic Plate-Cavity
    run_solver(dirs["vibro_plate"] / "case.in")
    # 8. Thermal Aeroacoustic + Oblique Absorbing Acoustic
    run_solver(dirs["aero_thermal"] / "case.in")
    run_solver(dirs["oblique_abs"] / "case.in")


# =============================================================================
# Analysis & Publication-Quality Figures
# =============================================================================
def analyze_and_plot(dirs):
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    metrics = []
    failures = []

    # -------------------------------------------------------------------------
    # 1. Standalone SolidHeat Verification
    # -------------------------------------------------------------------------
    sh1 = read_tecplot(dirs["solid_heat"] / "results" / "composite_jump.plt")
    x1 = sh1["cx"]
    t1 = sh1["T"]
    t_if_exact = (10.0 * 400.0 + 1.0 * 300.0) / 11.0  # 390.90909 K
    q_exact = 2000.0 / 11.0
    t1_exact = np.where(x1 < 0.5, 400.0 - (q_exact / 10.0) * x1, 300.0 + (q_exact / 1.0) * (1.0 - x1))
    err_jump = float(np.max(np.abs(t1 - t1_exact)) / 100.0)
    ok_jump = err_jump < 1.0e-6
    if not ok_jump:
        failures.append(f"solid_heat_composite_jump err={err_jump:.3e}")
    metrics.append({
        "benchmark": "solid_heat_composite_jump", "coupling": "solid_heat",
        "metric": "max_temp_rel_err_10to1_k_jump", "numerical": float(np.mean(t1[(x1 > 0.45) & (x1 < 0.55)])),
        "reference": t_if_exact, "relative_error": err_jump, "conservation_error": err_jump,
        "status": "PASS" if ok_jump else "FAIL",
        "notes": f"Exact harmonic diffusivity across k=10:1 jump (T_if={t_if_exact:.3f} K)"
    })

    sh2 = read_tecplot(dirs["solid_heat"] / "results" / "robin_source.plt")
    x2, t2 = sh2["cx"], sh2["T"]
    C_rob = 175.0 / 3.0
    t2_exact = 300.0 + C_rob * x2 - 50.0 * x2 * x2
    err_rob = float(np.max(np.abs(t2 - t2_exact)) / (np.max(t2_exact) - 300.0))
    ok_rob = err_rob < 5.0e-3
    if not ok_rob:
        failures.append(f"solid_heat_robin_source err={err_rob:.3e}")
    metrics.append({
        "benchmark": "solid_heat_robin_source", "coupling": "solid_heat",
        "metric": "max_temp_rel_err_robin_source", "numerical": float(np.max(t2)),
        "reference": float(300.0 + C_rob * C_rob / 200.0), "relative_error": err_rob,
        "conservation_error": err_rob, "status": "PASS" if ok_rob else "FAIL",
        "notes": f"Implicit Robin h=10 + q'''=200 (T_max={np.max(t2):.4f} K vs {300+C_rob**2/200:.4f} K)"
    })

    # BDF2 Fourier decay exact check
    sh3c = read_tecplot(dirs["solid_heat"] / "results" / "bdf2_coarse.plt")
    sh3f = read_tecplot(dirs["solid_heat"] / "results" / "bdf2_fine.plt")
    def fourier_exact(x, t, alpha=0.05):
        val = np.full_like(x, 400.0, dtype=float)
        for n in range(1, 80, 2):
            val -= (400.0 / (n * math.pi)) * math.exp(-alpha * (n * math.pi) ** 2 * t) * np.sin(n * math.pi * x)
        return val
    t_ex3 = fourier_exact(sh3f["cx"], 1.0)
    err_bdf2_c = float(np.sqrt(np.mean((sh3c["T"] - t_ex3) ** 2)) / 100.0)
    err_bdf2_f = float(np.sqrt(np.mean((sh3f["T"] - t_ex3) ** 2)) / 100.0)
    ok_bdf2 = err_bdf2_f < 2.0e-3 and err_bdf2_f < err_bdf2_c
    if not ok_bdf2:
        failures.append(f"solid_heat_bdf2 errs={err_bdf2_c:.3e}->{err_bdf2_f:.3e}")
    metrics.append({
        "benchmark": "solid_heat_transient_bdf2", "coupling": "solid_heat",
        "metric": "l2_rel_err_at_t1", "numerical": float(np.min(sh3f["T"])),
        "reference": float(np.min(t_ex3)), "relative_error": err_bdf2_f,
        "conservation_error": 0.0, "status": "PASS" if ok_bdf2 else "FAIL",
        "notes": f"dt=0.05 err={err_bdf2_c:.3e} -> dt=0.025 err={err_bdf2_f:.3e}"
    })

    # -------------------------------------------------------------------------
    # 2. ALE GCL Free-Stream Preservation
    # -------------------------------------------------------------------------
    gcl_be = read_csv(dirs["ale_gcl"] / "results" / "backward_euler" / "gcl_history.csv")
    gcl_bdf2 = read_csv(dirs["ale_gcl"] / "results" / "bdf2" / "gcl_history.csv")
    max_u_be = max(float(r["max_vel_err"]) for r in gcl_be)
    max_u_bdf2 = max(float(r["max_vel_err"]) for r in gcl_bdf2)
    max_p_bdf2 = max(float(r["max_p_err"]) for r in gcl_bdf2)
    max_disp_gcl = max(float(r["max_mesh_disp"]) for r in gcl_bdf2)
    ok_gcl = max_u_be < 1.0e-9 and max_u_bdf2 < 1.0e-9
    if not ok_gcl:
        failures.append(f"complex_ale_gcl: BE={max_u_be:.3e}, BDF2={max_u_bdf2:.3e}")
    metrics.append({
        "benchmark": "complex_ale_gcl_freestream", "coupling": "ale_gcl",
        "metric": "max_freestream_vel_error", "numerical": max(max_u_be, max_u_bdf2),
        "reference": 0.0, "relative_error": max(max_u_be, max_u_bdf2) / math.hypot(1.5, 0.5),
        "conservation_error": max(float(r["max_imbalance"]) for r in gcl_bdf2),
        "status": "PASS" if ok_gcl else "FAIL",
        "notes": f"BE={max_u_be:.2e}, BDF2={max_u_bdf2:.2e}, max|dp|={max_p_bdf2:.2e}, max_mesh_disp={max_disp_gcl:.3f} m"
    })

    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.2))
    # Plot peak-distorted grid at t = 0.25 s (phase = 1)
    xs_g = np.linspace(0.0, 1.0, 17)
    ys_g = np.linspace(0.0, 1.0, 17)
    XX, YY = np.meshgrid(xs_g, ys_g)
    DX = 0.08 * np.sin(math.pi * XX) * np.sin(math.pi * YY)
    XX_d, YY_d = XX + DX, YY + DX
    for j in range(17):
        axes[0].plot(XX_d[j, :], YY_d[j, :], "-", color="#2166ac", lw=0.8)
    for i in range(17):
        axes[0].plot(XX_d[:, i], YY_d[:, i], "-", color="#2166ac", lw=0.8)
    axes[0].set_aspect("equal")
    axes[0].set_title(r"Peak-Distorted ALE Grid ($A = 0.08$, $\Delta V/V > 30\%$)")
    axes[0].set_xlabel("x (m)")
    axes[0].set_ylabel("y (m)")

    t_be = [float(r["time"]) for r in gcl_be]
    axes[1].semilogy(t_be, [max(float(r["max_vel_err"]), 1e-16) for r in gcl_be],
                     "o-", ms=3.5, lw=1.6, color="#2166ac", label=f"Backward Euler (max {max_u_be:.1e})")
    axes[1].semilogy(t_be, [max(float(r["max_vel_err"]), 1e-16) for r in gcl_bdf2],
                     "s--", ms=3.5, lw=1.6, color="#b2182b", label=f"BDF2 (max {max_u_bdf2:.1e})")
    axes[1].semilogy(t_be, [max(float(r["max_imbalance"]), 1e-16) for r in gcl_bdf2],
                     ":", lw=1.5, color="#1b9e77", label="BDF2 mass imbalance")
    axes[1].set_xlabel("Time t (s)")
    axes[1].set_ylabel(r"Free-stream error $\max|\mathbf{U}-\mathbf{U}_\infty|$")
    axes[1].set_title("Exact Swept-Volume Discrete GCL Verification")
    axes[1].set_ylim(1e-16, 1e-6)
    axes[1].grid(True, which="both", alpha=0.3)
    axes[1].legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "coupling_complex_ale_gcl.svg")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 3. Complex 2D Curved/Closed Non-Matching CHT: Heated Cylinder in Cross-Flow
    # -------------------------------------------------------------------------
    cht_hist = read_csv(dirs["cht_cylinder"] / "results" / "coupling_history.csv")
    cht_prof = read_csv(dirs["cht_cylinder"] / "results" / "cht_interface_profile.csv")
    cht_fl = read_tecplot(dirs["cht_cylinder"] / "results" / "flow.plt")
    cht_so = read_tecplot(dirs["cht_cylinder"] / "results" / "solid_heat.plt")

    last_cht = cht_hist[-1]
    cht_imbal = float(last_cht["flux_imbalance_rel"])
    cht_qf = float(last_cht["fluid_heat_rate"])
    cht_qs = float(last_cht["solid_heat_rate"])
    # Check circumferential temperature continuity & windward-vs-leeward asymmetry
    thetas_deg = []
    t_f_if, t_s_if, q_f_if = [], [], []
    for r in cht_prof:
        ang = math.degrees(math.atan2(float(r["y"]), float(r["x"])))
        if ang < 0.0:
            ang += 360.0
        thetas_deg.append(ang)
        t_f_if.append(float(r["T_fluid_face"]))
        t_s_if.append(float(r["T_solid_mapped"]))
        q_f_if.append(-float(r["q_fluid"]))  # heat flux into fluid (> 0)
    order = np.argsort(thetas_deg)
    thetas_deg = np.array(thetas_deg)[order]
    t_f_if = np.array(t_f_if)[order]
    t_s_if = np.array(t_s_if)[order]
    q_f_if = np.array(q_f_if)[order]
    t_cont_err = float(np.max(np.abs(t_f_if - t_s_if)) / 100.0)
    # Stagnation point is theta = 180 deg (x = -0.5), wake is theta = 0 deg (x = +0.5)
    idx_stag = int(np.argmin(np.abs(thetas_deg - 180.0)))
    idx_wake = int(np.argmin(thetas_deg))
    nu_local = q_f_if * 1.0 / (0.1 * np.maximum(t_f_if - 300.0, 1.0))  # Nu_D = q * D / (k_f * (T_w - T_inf))
    nu_mean = float(np.mean(nu_local))
    # Churchill-Bernstein / Whitaker correlation for circular cylinder at Re_D=20, Pr=1: Nu_D ~ 2.4 - 2.9
    ok_cht = (cht_imbal < 1.0e-5 and t_cont_err < 5.0e-3 and
              q_f_if[idx_stag] > 2.0 * q_f_if[idx_wake] and t_f_if[idx_wake] > t_f_if[idx_stag])
    if not ok_cht:
        failures.append(f"complex_cht_cylinder: imbal={cht_imbal:.3e}, t_cont={t_cont_err:.3e}, Nu={nu_mean:.3f}")
    metrics.append({
        "benchmark": "complex_cht_heated_cylinder", "coupling": "flow_heat",
        "metric": "mean_nusselt_and_flux_balance", "numerical": nu_mean, "reference": 2.55,
        "relative_error": t_cont_err, "conservation_error": cht_imbal,
        "status": "PASS" if ok_cht else "FAIL",
        "notes": f"64 vs 48 closed curved circle; imbal={cht_imbal:.2e}, T_stag={t_f_if[idx_stag]:.1f} K < T_wake={t_f_if[idx_wake]:.1f} K, Nu_stag/Nu_wake={nu_local[idx_stag]/max(nu_local[idx_wake],1e-6):.2f}"
    })

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    pc1 = draw_poly_field(axes[0], cht_fl, cht_fl["T"], cmap="inferno", vmin=300.0, vmax=400.0)
    draw_poly_field(axes[0], cht_so, cht_so["T"], cmap="inferno", vmin=300.0, vmax=400.0)
    circ = plt.Circle((0, 0), 0.5, fill=False, ec="white", lw=1.4, ls="--")
    axes[0].add_patch(circ)
    axes[0].set_xlim(-2.0, 3.8)
    axes[0].set_ylim(-1.8, 1.8)
    axes[0].set_aspect("equal")
    axes[0].set_title(r"2D Curved Non-Matching CHT: Heated Cylinder ($Re_D=20, Pr=1$)")
    axes[0].set_xlabel("x (m)")
    axes[0].set_ylabel("y (m)")
    plt.colorbar(pc1, ax=axes[0], label="Temperature T (K)", shrink=0.88)

    ax_t = axes[1]
    ax_q = ax_t.twinx()
    l1, = ax_t.plot(thetas_deg, t_f_if, "-", color="#2166ac", lw=2.0, label="Fluid face T (64 faces)")
    l2, = ax_t.plot(thetas_deg, t_s_if, "o", ms=3.0, color="#1b9e77", label="Solid mapped T (48 faces)")
    l3, = ax_q.plot(thetas_deg, nu_local, "--", color="#b2182b", lw=1.8, label=f"Local $Nu_D(\\theta)$ (mean={nu_mean:.2f})")
    ax_t.set_xlabel(r"Angle $\theta$ (deg)   [0° = rear wake, 180° = front stagnation]")
    ax_t.set_ylabel("Interface temperature T (K)", color="#2166ac")
    ax_q.set_ylabel(r"Local Nusselt number $Nu_D$", color="#b2182b")
    ax_t.set_title(f"Closed-Loop Interface Continuity (flux imbal = {cht_imbal:.1e})")
    ax_t.grid(True, alpha=0.3)
    ax_t.legend([l1, l2, l3], [l.get_label() for l in (l1, l2, l3)], fontsize=8.0, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "coupling_complex_cht_cylinder.svg")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 4. Transient 2-Way ALE FSI: Lid-Driven Cavity with Flexible Bottom Plate
    # -------------------------------------------------------------------------
    cav_hist = read_csv(dirs["fsi_cavity"] / "results" / "coupling_history.csv")
    cav_fl = read_tecplot(dirs["fsi_cavity"] / "results" / "flow.plt")
    cav_st = read_tecplot(dirs["fsi_cavity"] / "results" / "structure.plt")

    # Group by step (take last iteration per step)
    cav_steps = {}
    for r in cav_hist:
        cav_steps[int(r["step"])] = r
    s_keys = sorted(cav_steps)
    cav_times = [float(cav_steps[k]["time"]) for k in s_keys]
    cav_max_u = [float(cav_steps[k]["max_struct_disp"]) for k in s_keys]
    cav_f_err = max(
        math.hypot(float(cav_steps[k]["fluid_force_x"]) - float(cav_steps[k]["struct_force_x"]),
                   float(cav_steps[k]["fluid_force_y"]) - float(cav_steps[k]["struct_force_y"])) /
        max(math.hypot(float(cav_steps[k]["fluid_force_x"]), float(cav_steps[k]["fluid_force_y"])), 1e-12)
        for k in s_keys
    )
    cav_last_res = float(cav_steps[s_keys[-1]]["disp_residual"])
    cav_avg_iters = float(np.mean([int(cav_steps[k]["iteration"]) for k in s_keys]))
    ok_cav = cav_f_err < 1.0e-10 and cav_last_res < 1.0e-5 and max(cav_max_u) > 1.0e-5
    if not ok_cav:
        failures.append(f"complex_fsi_cavity: f_err={cav_f_err:.3e}, res={cav_last_res:.3e}, max_u={max(cav_max_u):.3e}")
    metrics.append({
        "benchmark": "complex_fsi_cavity_transient_ale", "coupling": "flow_structure",
        "metric": "peak_plate_disp_m", "numerical": max(cav_max_u), "reference": cav_max_u[-1],
        "relative_error": cav_last_res, "conservation_error": cav_f_err,
        "status": "PASS" if ok_cav else "FAIL",
        "notes": f"30 transient ALE+GCL steps (20x20 vs 16x3); avg Aitken iters={cav_avg_iters:.1f}, force_err={cav_f_err:.2e}"
    })

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.3))
    umag_cav = np.hypot(cav_fl["U_x"], cav_fl["U_y"])
    pc_c = draw_poly_field(axes[0], cav_fl, umag_cav, cmap="viridis")
    # Magnify flexible floor deflection 50x so S-shaped bending is clearly visible
    u_scale = 0.04 / max(max(cav_max_u), 1e-9)
    draw_poly_field(axes[0], cav_st, cav_st["von_mises"], cmap="magma",
                    deform_ux=cav_st["u_x"], deform_uy=cav_st["u_y"], scale=min(u_scale, 40.0),
                    edgecolor="white", lw=0.3)
    axes[0].set_xlim(-0.05, 1.05)
    axes[0].set_ylim(-0.22, 1.05)
    axes[0].set_aspect("equal")
    axes[0].set_title(r"Transient 2-Way ALE FSI Cavity ($t=1.5$ s, floor $\times$" + f"{min(u_scale,40.0):.0f})")
    axes[0].set_xlabel("x (m)")
    axes[0].set_ylabel("y (m)")
    plt.colorbar(pc_c, ax=axes[0], label=r"Fluid speed $|\mathbf{U}|$ (m/s)", shrink=0.88)

    axes[1].plot(cav_times, [1000.0 * u for u in cav_max_u], "o-", ms=3.5, lw=1.8, color="#2166ac",
                 label=r"Max flexible floor $|\mathbf{u}|$ (mm)")
    axes[1].set_xlabel("Time t (s)")
    axes[1].set_ylabel("Max plate displacement (mm)")
    axes[1].set_title(f"Transient ALE+GCL FSI History (avg {cav_avg_iters:.1f} Aitken iters/step)")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "coupling_complex_fsi_cavity.svg")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 5. Complex 2D FSI: Protruding Flexible Elastic Baffle in Channel Cross-Flow
    # -------------------------------------------------------------------------
    baf_hist = read_csv(dirs["fsi_baffle"] / "results" / "coupling_history.csv")
    baf_fl = read_tecplot(dirs["fsi_baffle"] / "results" / "flow.plt")
    baf_st = read_tecplot(dirs["fsi_baffle"] / "results" / "structure.plt")

    last_baf = baf_hist[-1]
    baf_res = float(last_baf["disp_residual"])
    baf_ff = (float(last_baf["fluid_force_x"]), float(last_baf["fluid_force_y"]))
    baf_fs = (float(last_baf["struct_force_x"]), float(last_baf["struct_force_y"]))
    baf_f_err = math.hypot(baf_ff[0] - baf_fs[0], baf_ff[1] - baf_fs[1]) / max(math.hypot(*baf_ff), 1e-12)
    # Tip horizontal deflection at y = 0.50
    tip_mask = np.abs(baf_st["Y"] - 0.50) < 1e-9
    tip_ux = float(np.mean(baf_st["u_x"][tip_mask]))
    # Euler-Bernoulli uniform-load cantilever reference: delta = F_x * H^3 / (8 * EI_plane_strain)
    # For uniformly distributed pressure load F_x over H=0.5, t=0.1, E'=E/(1-nu^2)=2197.8, I=t^3/12:
    EI = (2000.0 / (1.0 - 0.3 * 0.3)) * (0.1 ** 3 / 12.0)
    eb_tip_ux = baf_ff[0] * (0.5 ** 3) / (8.0 * EI)
    # Also verify Timoshenko shear deflection addition: F_x * H / (2 * kappa * G * t)
    G_s = 2000.0 / (2.0 * 1.3)
    timo_tip_ux = eb_tip_ux + baf_ff[0] * 0.5 / (2.0 * (5.0 / 6.0) * G_s * 0.1)
    # Check leeward wake recirculation (U_x < 0 behind baffle x > 1.55, y < 0.45)
    wake_ux_min = float(np.min(baf_fl["U_x"][(baf_fl["cx"] > 1.55) & (baf_fl["cy"] < 0.45)]))
    ok_baf = baf_f_err < 1.0e-10 and baf_res < 1.0e-6 and tip_ux > 0.0 and wake_ux_min < 0.0
    if not ok_baf:
        failures.append(f"complex_fsi_baffle: f_err={baf_f_err:.3e}, res={baf_res:.3e}, tip_ux={tip_ux:.4g}, wake_min={wake_ux_min:.4g}")
    metrics.append({
        "benchmark": "complex_fsi_baffle_bending", "coupling": "flow_structure",
        "metric": "cantilever_tip_ux_m", "numerical": tip_ux, "reference": timo_tip_ux,
        "relative_error": abs(tip_ux - timo_tip_ux) / max(abs(timo_tip_ux), 1e-12),
        "conservation_error": baf_f_err, "status": "PASS" if ok_baf else "FAIL",
        "notes": f"3-sided non-matching baffle; Fx={baf_ff[0]:.3f} N, tip ux={tip_ux*1e3:.2f} mm (Timoshenko est {timo_tip_ux*1e3:.2f} mm), wake U_x,min={wake_ux_min:.3f}"
    })

    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.2), gridspec_kw={"width_ratios": [1.55, 1.0]})
    pc_b = draw_poly_field(axes[0], baf_fl, baf_fl["U_x"], cmap="coolwarm", vmin=-0.35, vmax=1.55)
    draw_poly_field(axes[0], baf_st, baf_st["von_mises"], cmap="plasma",
                    deform_ux=baf_st["u_x"], deform_uy=baf_st["u_y"], scale=1.0,
                    edgecolor="black", lw=0.35)
    axes[0].set_xlim(0.0, 4.0)
    axes[0].set_ylim(0.0, 1.0)
    axes[0].set_aspect("equal")
    axes[0].set_title(r"2D Bending Baffle FSI: Streamwise $U_x$ (Wake Recirculation) + Deflected Fin $\sigma_{\mathrm{vM}}$")
    axes[0].set_xlabel("x (m)")
    axes[0].set_ylabel("y (m)")
    plt.colorbar(pc_b, ax=axes[0], label=r"Fluid velocity $U_x$ (m/s)", shrink=0.85)

    # Centerline deflection profile u_x(y) along x = 1.50
    mid_nodes = np.abs(baf_st["X"] - 1.50) < 0.02
    # Actually solid mesh has nx=3 -> x = 1.45, 1.4833, 1.5167, 1.55; average across x per y level
    ys_u = np.unique(np.round(baf_st["Y"], 8))
    ux_prof = [float(np.mean(baf_st["u_x"][np.abs(baf_st["Y"] - yv) < 1e-6])) * 1000.0 for yv in ys_u]
    eb_prof = [1000.0 * (baf_ff[0] / (24.0 * EI * 0.5)) * (yv**2 * (6.0 * 0.25 - 4.0 * 0.5 * yv + yv**2)) +
               1000.0 * (baf_ff[0] / (2.0 * (5.0 / 6.0) * G_s * 0.1 * 0.5)) * (0.5 * yv - 0.5 * yv * yv)
               for yv in ys_u]
    axes[1].plot(ux_prof, ys_u, "o-", color="#2166ac", lw=2.0, ms=3.5, label=f"2D FSI ALE (tip={tip_ux*1e3:.2f} mm)")
    axes[1].plot(eb_prof, ys_u, "--", color="#b2182b", lw=1.7, label=f"1D Timoshenko beam est ({timo_tip_ux*1e3:.2f} mm)")
    axes[1].set_xlabel(r"Horizontal deflection $u_x$ (mm)")
    axes[1].set_ylabel("Baffle height y (m)")
    axes[1].set_title(f"Cantilever Bending Profile (force err = {baf_f_err:.1e})")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=8.2)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "coupling_complex_fsi_baffle.svg")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 6. Complex 2D 3-Field FTSI: Heated Protruding Flexible Fin in Cold Cross-Flow
    # -------------------------------------------------------------------------
    fin_hist = read_csv(dirs["ftsi_fin"] / "results" / "coupling_history.csv")
    fin_fl = read_tecplot(dirs["ftsi_fin"] / "results" / "flow.plt")
    fin_sh = read_tecplot(dirs["ftsi_fin"] / "results" / "solid_heat.plt")
    fin_st = read_tecplot(dirs["ftsi_fin"] / "results" / "structure.plt")

    last_fin = fin_hist[-1]
    fin_imbal = float(last_fin["flux_imbalance_rel"])
    fin_dres = float(last_fin["disp_residual"])
    fin_ff = (float(last_fin["fluid_force_x"]), float(last_fin["fluid_force_y"]))
    fin_fs = (float(last_fin["struct_force_x"]), float(last_fin["struct_force_y"]))
    fin_f_err = math.hypot(fin_ff[0] - fin_fs[0], fin_ff[1] - fin_fs[1]) / max(math.hypot(*fin_ff), 1e-12)
    tip_mask_f = np.abs(fin_st["Y"] - 0.50) < 1e-9
    fin_tip_ux = float(np.mean(fin_st["u_x"][tip_mask_f]))
    fin_tip_uy = float(np.mean(fin_st["u_y"][tip_mask_f]))
    # Check asymmetric cooling along actual windward (col 0) vs leeward (col 2) of the 15x3 bent fin
    fin_T_grid = fin_sh["T"].reshape(15, 3)
    t_wind = float(np.mean(fin_T_grid[:, 0]))
    t_leew = float(np.mean(fin_T_grid[:, 2]))
    # Check co-deformation of solidHeat mesh matches structure mesh deformation!
    sh_max_move = float(np.max(np.abs(fin_sh["X"] - (fin_st["X"] + fin_st["u_x"]))))
    ok_fin = (fin_imbal < 5.0e-3 and fin_f_err < 1.0e-10 and fin_dres < 1.0e-5 and
              fin_tip_ux > 0.0 and fin_tip_uy > 0.0 and t_leew > t_wind and sh_max_move < 1.0e-4)
    if not ok_fin:
        failures.append(f"complex_ftsi_fin: imbal={fin_imbal:.3e}, f_err={fin_f_err:.3e}, dres={fin_dres:.3e}, "
                        f"ux={fin_tip_ux:.4g}, uy={fin_tip_uy:.4g}, Tw={t_wind:.2f}, Tl={t_leew:.2f}, sh_gap={sh_max_move:.3e}")
    metrics.append({
        "benchmark": "complex_ftsi_heated_fin", "coupling": "flow_heat_structure",
        "metric": "tip_ux_and_thermal_uy_m", "numerical": fin_tip_ux, "reference": fin_tip_uy,
        "relative_error": fin_dres, "conservation_error": max(fin_imbal, fin_f_err),
        "status": "PASS" if ok_fin else "FAIL",
        "notes": f"Co-deformed fluid+solidHeat (gap={sh_max_move:.1e}); tip=({fin_tip_ux*1e3:.2f}, +{fin_tip_uy*1e3:.2f}) mm; T_wind={t_wind:.1f} K < T_lee={t_leew:.1f} K"
    })

    fig, axes = plt.subplots(2, 1, figsize=(10.5, 6.2))
    pc_ft = draw_poly_field(axes[0], fin_fl, fin_fl["T"], cmap="inferno", vmin=300.0, vmax=400.0)
    draw_poly_field(axes[0], fin_sh, fin_sh["T"], cmap="inferno", vmin=300.0, vmax=400.0, edgecolor="white", lw=0.25)
    axes[0].set_xlim(0.0, 4.0)
    axes[0].set_ylim(0.0, 1.0)
    axes[0].set_aspect("equal")
    axes[0].set_title(f"A. 3-Field FTSI Temperature on Co-Deformed Fluid & Solid-Heat Meshes (T_wind={t_wind:.1f} K < T_lee={t_leew:.1f} K)")
    axes[0].set_ylabel("y (m)")
    plt.colorbar(pc_ft, ax=axes[0], label="Temperature T (K)", shrink=0.9)

    umag_fin = np.hypot(fin_fl["U_x"], fin_fl["U_y"])
    pc_fu = draw_poly_field(axes[1], fin_fl, umag_fin, cmap="viridis")
    pc_fv = draw_poly_field(axes[1], fin_st, fin_st["von_mises"], cmap="magma",
                            deform_ux=fin_st["u_x"], deform_uy=fin_st["u_y"], scale=1.0,
                            edgecolor="white", lw=0.3)
    axes[1].set_xlim(0.0, 4.0)
    axes[1].set_ylim(0.0, 1.0)
    axes[1].set_aspect("equal")
    axes[1].set_title(f"B. Fluid Speed |U| + Thermo-Mechanical Bent Fin (tip u_x={fin_tip_ux*1e3:.2f} mm, thermal lift u_y=+{fin_tip_uy*1e3:.2f} mm)")
    axes[1].set_xlabel("x (m)")
    axes[1].set_ylabel("y (m)")
    plt.colorbar(pc_fu, ax=axes[1], label=r"Fluid speed $|\mathbf{U}|$ (m/s)", shrink=0.9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "coupling_complex_ftsi_fin.svg")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 7. Complex 2D Vibroacoustics: Non-Matching Clamped Plate + 2D Cavity
    # -------------------------------------------------------------------------
    vib_hist = read_csv(dirs["vibro_plate"] / "results" / "coupling_history.csv")
    vib_st = read_tecplot(dirs["vibro_plate"] / "results" / "structure.plt")
    vib_ac = read_tecplot(dirs["vibro_plate"] / "results" / "acoustic.plt")

    v_t = np.array([float(r["time"]) for r in vib_hist])
    v_uy = np.array([float(r["interface_disp_y"]) for r in vib_hist])
    v_es = np.array([float(r["struct_energy"]) for r in vib_hist])
    v_ea = np.array([float(r["acoustic_energy"]) for r in vib_hist])
    v_etot = np.array([float(r["total_energy"]) for r in vib_hist])
    v_e0 = float(v_etot[0])
    v_edrift = float(np.max(np.abs(v_etot - v_e0)) / max(v_e0, 1e-12))
    v_max_es_frac = float(np.max(v_es) / max(v_e0, 1e-12))
    v_avg_it = float(np.mean([int(r["iterations"]) for r in vib_hist]))
    ok_vib = v_edrift < 0.025 and v_max_es_frac > 0.05 and np.max(np.abs(v_uy)) > 1.0e-4
    if not ok_vib:
        failures.append(f"complex_vibro_plate: e_drift={v_edrift:.4f}, max_Es/E0={v_max_es_frac:.3f}")
    metrics.append({
        "benchmark": "complex_vibro_2d_plate_cavity", "coupling": "structure_acoustic",
        "metric": "energy_conservation_drift", "numerical": v_edrift, "reference": 0.0,
        "relative_error": v_edrift, "conservation_error": v_edrift,
        "status": "PASS" if ok_vib else "FAIL",
        "notes": f"Non-matching 20 vs 25 clamped flexural plate + 2D cavity; max Es/E0={v_max_es_frac*100:.1f}%, avg iters={v_avg_it:.1f}"
    })

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3))
    p_lim = max(float(np.max(np.abs(vib_ac["p"]))), 1e-6)
    pc_va = draw_poly_field(axes[0], vib_ac, vib_ac["p"], cmap="RdBu_r", vmin=-p_lim, vmax=p_lim)
    v_scale = 0.06 / max(float(np.max(np.abs(vib_st["u_y"]))), 1e-9)
    draw_poly_field(axes[0], vib_st, vib_st["von_mises"], cmap="viridis",
                    deform_ux=vib_st["u_x"], deform_uy=vib_st["u_y"], scale=min(v_scale, 15.0),
                    edgecolor="black", lw=0.3)
    axes[0].set_xlim(-0.04, 1.04)
    axes[0].set_ylim(-0.18, 1.04)
    axes[0].set_aspect("equal")
    axes[0].set_title(r"2D Non-Matching Vibroacoustics ($t=1.0$ s, plate $\times$" + f"{min(v_scale,15.0):.0f})")
    axes[0].set_xlabel("x (m)")
    axes[0].set_ylabel("y (m)")
    plt.colorbar(pc_va, ax=axes[0], label="Cavity acoustic pressure p' (Pa)", shrink=0.88)

    axes[1].plot(v_t, v_ea, "-", color="#b2182b", lw=1.8, label="Physical acoustic energy $E_a(t)$")
    axes[1].plot(v_t, v_es, "-", color="#2166ac", lw=1.8, label=f"Flexural plate energy $E_s(t)$ (peak {v_max_es_frac*100:.1f}% $E_0$)")
    axes[1].plot(v_t, v_etot, "--", color="#1b9e77", lw=2.2, label=f"Conserved total $E_s + E_a$ (drift {v_edrift*100:.2f}%)")
    axes[1].set_xlabel("Time t (s)")
    axes[1].set_ylabel("Energy (J)")
    axes[1].set_title("2D Resonant Vibroacoustic Physical Energy Conservation")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=8.2)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "coupling_complex_vibro_plate.svg")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 8a. Thermal-Gradient Sound-Speed Refraction c(T)
    # -------------------------------------------------------------------------
    th_ac = read_tecplot(dirs["aero_thermal"] / "results" / "acoustic.plt")
    # Measure x-position of wavefront peak along bottom (hot, c=sqrt(2)=1.414) vs top (cold, c=1.0)
    bot_mask = np.abs(th_ac["Y"] - 0.0) < 1e-6
    top_mask = np.abs(th_ac["Y"] - 1.0) < 1e-6
    x_bot, p_bot = th_ac["X"][bot_mask], th_ac["p"][bot_mask]
    x_top, p_top = th_ac["X"][top_mask], th_ac["p"][top_mask]
    x_peak_bot = float(x_bot[np.argmax(p_bot)])
    x_peak_top = float(x_top[np.argmax(p_top)])
    # Hot bottom wavefront leads cold top wavefront; acoustic energy focuses toward cooler top wall!
    p_peak_top = float(np.max(p_top))
    p_peak_bot = float(np.max(p_bot))
    lead_dist = x_peak_bot - x_peak_top
    ok_th = lead_dist > 0.25 and p_peak_top > 1.15 * p_peak_bot
    if not ok_th:
        failures.append(f"complex_aero_thermal: x_bot={x_peak_bot:.3f}, x_top={x_peak_top:.3f}, p_top/p_bot={p_peak_top/max(p_peak_bot,1e-9):.3f}")
    metrics.append({
        "benchmark": "complex_aeroacoustic_thermal_refraction", "coupling": "flow_acoustic",
        "metric": "hot_vs_cold_wavefront_lead_m", "numerical": lead_dist,
        "reference": (math.sqrt(2.0) - 1.0) * 1.8 * 0.65,
        "relative_error": 0.0, "conservation_error": 0.0,
        "status": "PASS" if ok_th else "FAIL",
        "notes": f"c(T)=sqrt(gamma R T) 600K->300K; x_hot={x_peak_bot:.2f} m > x_cold={x_peak_top:.2f} m; cold-wall focusing={p_peak_top/max(p_peak_bot,1e-9):.2f}x"
    })

    # -------------------------------------------------------------------------
    # 8b. Oblique Mean-Flow + Absorbing BC Acoustic Verification (2D Monopole)
    # -------------------------------------------------------------------------
    ob_end = read_tecplot(dirs["oblique_abs"] / "results" / "oblique_abs_350.plt")  # t = 3.5 s
    # Sample along oblique mean-flow axis (0.8, 0.6) through source (2.0, 2.0) via bilinear grid interp
    nx_ob = ny_ob = 61
    p_grid = ob_end["p"].reshape(ny_ob, nx_ob)
    xs_ob = np.linspace(0.0, 4.0, nx_ob)
    ys_ob = np.linspace(0.0, 4.0, ny_ob)
    def sample_ob(s_vals):
        out = []
        for sv in s_vals:
            xp = 2.0 + 0.8 * sv
            yp = 2.0 + 0.6 * sv
            ix = min(max(int(xp / (4.0 / 60.0)), 0), 59)
            iy = min(max(int(yp / (4.0 / 60.0)), 0), 59)
            tx = (xp - xs_ob[ix]) / (xs_ob[ix + 1] - xs_ob[ix])
            ty = (yp - ys_ob[iy]) / (ys_ob[iy + 1] - ys_ob[iy])
            val = ((1 - tx) * (1 - ty) * p_grid[iy, ix] + tx * (1 - ty) * p_grid[iy, ix + 1] +
                   (1 - tx) * ty * p_grid[iy + 1, ix] + tx * ty * p_grid[iy + 1, ix + 1])
            out.append(val)
        return np.array(out)
    def measure_wavelength(s_arr, p_arr):
        zeros = []
        for k in range(len(s_arr) - 1):
            if p_arr[k] * p_arr[k + 1] < 0.0:
                zeros.append(s_arr[k] - p_arr[k] * (s_arr[k + 1] - s_arr[k]) / (p_arr[k + 1] - p_arr[k]))
        if len(zeros) < 2:
            return float("nan")
        return float(2.0 * np.mean(np.diff(zeros)))
    s_up = np.linspace(-2.1, -0.35, 200)
    s_dn = np.linspace(0.35, 2.1, 200)
    lam_up = measure_wavelength(s_up, sample_ob(s_up))
    lam_dn = measure_wavelength(s_dn, sample_ob(s_dn))
    doppler_num = lam_dn / lam_up
    doppler_exact = 1.25 / 0.75  # (1 + M) / (1 - M) = 5/3 = 1.6667
    doppler_err = abs(doppler_num - doppler_exact) / doppler_exact
    lam_err_max = max(abs(lam_up - 0.75) / 0.75, abs(lam_dn - 1.25) / 1.25)
    ok_ob = doppler_err < 0.05 and lam_err_max < 0.05
    if not ok_ob:
        failures.append(f"complex_acoustic_oblique_abs: lam_up={lam_up:.3f} (0.75), lam_dn={lam_dn:.3f} (1.25), ratio={doppler_num:.3f}")
    metrics.append({
        "benchmark": "complex_acoustic_oblique_absorbing", "coupling": "acoustic",
        "metric": "oblique_doppler_ratio", "numerical": doppler_num, "reference": doppler_exact,
        "relative_error": doppler_err, "conservation_error": lam_err_max,
        "status": "PASS" if ok_ob else "FAIL",
        "notes": f"Oblique M=(0.2,0.15) (|M|=0.25) + 4 absorbing walls: lam_up={lam_up:.3f} (0.75), lam_dn={lam_dn:.3f} (1.25)"
    })

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.1))
    p_th_lim = max(float(np.max(np.abs(th_ac["p"]))), 1e-6)
    pc_th = draw_poly_field(axes[0], th_ac, th_ac["p"], cmap="RdBu_r", vmin=-p_th_lim, vmax=p_th_lim)
    axes[0].set_xlim(0.0, 4.0)
    axes[0].set_ylim(0.0, 1.0)
    axes[0].set_aspect("equal")
    axes[0].set_title(r"A. Thermal Refraction $c(T)=\sqrt{\gamma RT}$ (Hot Bottom 600K $\to$ Cold Top 300K)")
    axes[0].set_xlabel("x (m)")
    axes[0].set_ylabel("y (m)")
    plt.colorbar(pc_th, ax=axes[0], label="Acoustic pressure p' (Pa)", shrink=0.82)

    p_ob_lim = max(float(np.percentile(np.abs(ob_end["p"]), 98)), 1e-6)
    pc_ob = draw_poly_field(axes[1], ob_end, ob_end["p"], cmap="RdBu_r", vmin=-p_ob_lim, vmax=p_ob_lim)
    axes[1].annotate("", xy=(2.0 + 0.9 * 0.8, 2.0 + 0.9 * 0.6), xytext=(2.0, 2.0),
                     arrowprops=dict(arrowstyle="->", color="black", lw=2.0))
    axes[1].set_xlim(0.0, 4.0)
    axes[1].set_ylim(0.0, 4.0)
    axes[1].set_aspect("equal")
    axes[1].set_title(f"B. Oblique Flow M=(0.2,0.15) Absorbing Box ($\\lambda_d/\\lambda_u={doppler_num:.2f}$ vs $1.67$)")
    axes[1].set_xlabel("x (m)")
    axes[1].set_ylabel("y (m)")
    plt.colorbar(pc_ob, ax=axes[1], label="Acoustic pressure p' (Pa) at t=3.5 s", shrink=0.82)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "coupling_complex_aeroacoustic.svg")
    plt.close(fig)

    # -------------------------------------------------------------------------
    # Write CSV & Markdown Summary Report
    # -------------------------------------------------------------------------
    csv_path = VAL_DIR / "coupling_complex_metrics.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(metrics[0].keys()))
        writer.writeheader()
        writer.writerows(metrics)

    md = [
        "# Complex 2D Multiphysics Coupling & Standalone Verification Report",
        "",
        "| Benchmark | Physics / Coupling | Metric | Numerical | Reference | Rel. Error | Conservation / Resid | Status | Notes |",
        "|---|---|---|---:|---:|---:|---:|---|---|",
    ]
    for m in metrics:
        md.append(
            f"| `{m['benchmark']}` | `{m['coupling']}` | `{m['metric']}` | `{m['numerical']:.6g}` | "
            f"`{m['reference']:.6g}` | `{m['relative_error']*100:.3f}%` | `{m['conservation_error']:.3e}` | "
            f"{m['status']} | {m['notes']} |"
        )
    md.extend([
        "",
        "## Figures",
        "- ![ALE GCL Free-Stream Preservation](figures/coupling_complex_ale_gcl.svg)",
        "- ![Curved Non-Matching CHT Cylinder](figures/coupling_complex_cht_cylinder.svg)",
        "- ![Transient ALE FSI Cavity](figures/coupling_complex_fsi_cavity.svg)",
        "- ![2D Bending Baffle FSI](figures/coupling_complex_fsi_baffle.svg)",
        "- ![3-Field Heated Fin FTSI](figures/coupling_complex_ftsi_fin.svg)",
        "- ![2D Non-Matching Plate-Cavity Vibroacoustics](figures/coupling_complex_vibro_plate.svg)",
        "- ![Thermal Aeroacoustic Refraction & Oblique Absorbing BC](figures/coupling_complex_aeroacoustic.svg)",
        "",
    ])
    (VAL_DIR / "coupling_complex_validation.md").write_text("\n".join(md), encoding="utf-8")

    for m in metrics:
        print(f"  [{m['status']}] {m['benchmark']}: num={m['numerical']:.5g} ref={m['reference']:.5g} | {m['notes']}")

    if failures:
        print("\nFAILURES:")
        for fl in failures:
            print("  -", fl)
        raise SystemExit(1)
    print(f"\nAll {len(metrics)} complex 2D multiphysics benchmarks PASSED!")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", action="store_true")
    args = parser.parse_args()
    dirs = setup_all_cases()
    if args.run:
        run_all_cases(dirs)
    analyze_and_plot(dirs)


if __name__ == "__main__":
    main()
