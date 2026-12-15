#!/usr/bin/env python3
"""Generate meshes and input decks for both 2D reactor core N-TH coupling benchmarks:
   Benchmark A: CNRS 2D Molten Salt Fast Reactor (MSFR) cavity (Tiberga et al., 2020)
   Benchmark B: 2D x-z PWR Slab Fuel-Cladding-Coolant Channel (Hybrid Volume + Non-Matching CHT)
"""
from collections import defaultdict
from pathlib import Path

from generate_meshes import boundary_edges, write_msh

ROOT = Path(__file__).resolve().parent


def linspace(start, end, count):
    return [start + (end - start) * i / count for i in range(count + 1)]


def box_mesh(path, xmin, xmax, ymin, ymax, nx, ny, patch_names):
    xs = linspace(xmin, xmax, nx)
    ys = linspace(ymin, ymax, ny)
    nodes = [(x, y) for y in ys for x in xs]

    def node(i, j):
        return j * (nx + 1) + i

    cells = [(node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1))
             for j in range(ny) for i in range(nx)]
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


def generate_cnrs_msr():
    """Benchmark A: CNRS 2D MSFR lid-driven cavity (2m x 2m, 6-group diffusion + 8 advected DNPs + Boussinesq)."""
    d = ROOT / "coupled_nth_msr"
    box_mesh(d / "mesh" / "cavity.msh", 0.0, 2.0, 0.0, 2.0, 32, 32,
             {"left": "left", "right": "right", "bottom": "bottom", "top": "top"})
    box_mesh(d / "mesh" / "cavity_fine.msh", 0.0, 2.0, 0.0, 2.0, 48, 48,
             {"left": "left", "right": "right", "bottom": "bottom", "top": "top"})

    # 6-group data of Tiberga et al. (2020), Appendix A, Tables A.16-A.23 (JEFF-3.1 via Serpent, 900 K).
    # The paper lists cm^-1 and cm; they are converted to m^-1 and m here. Nothing is calibrated, so the
    # static reactivity of Step 0.2 is a result (the paper's diffusion codes obtain +411 to +421 pcm).
    # As in the paper there is no Doppler term: cross sections follow the salt density only
    # (Sigma ~ rho, D ~ 1/rho, Eq. 2 of the paper).
    sigma_t_cm = (1.65512e-1, 2.17253e-1, 3.18009e-1, 2.42093e-1, 2.50351e-1, 2.72159e-1)      # Table A.16
    sigma_f_cm = (1.11309e-3, 1.08682e-3, 1.52219e-3, 2.58190e-3, 5.36326e-3, 1.44917e-2)      # Table A.16
    nu_total = (2.85517, 2.54532, 2.43328, 2.43127, 2.43330, 2.43330)                            # Table A.22
    chi_prompt = (3.53812e-1, 5.23642e-1, 1.21033e-1, 1.35457e-3, 1.51226e-4, 7.37236e-6)       # Table A.22
    chi_delayed = (4.30325e-3, 3.87734e-1, 5.81848e-1, 2.27947e-2, 2.89130e-3, 4.28935e-4)      # Table A.22
    energy_per_fission = 3.240722e-11                                                            # Table A.22 (J)
    diffusion_cm = (2.80064, 1.84021, 1.13110, 1.44786, 1.39750, 1.28252)                        # Table A.21
    inv_velocity_s_per_cm = (4.00367e-10, 7.39846e-10, 2.61748e-9, 6.69270e-9, 1.55845e-8, 4.24462e-8)
    # Table A.17: P0 scattering, row = source group g', column = destination group g (cm^-1)
    p0_cm = (
        (1.08476e-1, 5.23316e-2, 4.01805e-3, 1.09869e-4, 2.53290e-5, 3.78334e-6),
        (0.0, 1.83666e-1, 3.19138e-2, 2.34218e-5, 2.25259e-6, 2.00405e-7),
        (0.0, 0.0, 2.98293e-1, 1.63470e-2, 1.70575e-5, 1.24625e-6),
        (0.0, 0.0, 0.0, 2.17472e-1, 1.90243e-2, 1.36858e-8),
        (0.0, 0.0, 0.0, 0.0, 2.27173e-1, 1.05885e-2),
        (0.0, 0.0, 0.0, 0.0, 0.0, 2.37826e-1),
    )
    sigma_a = [100.0 * (sigma_t_cm[g] - sum(p0_cm[g])) for g in range(6)]
    # The solver wants rows = destination group; the paper lists rows = source group.
    scat_6g = " ".join(f"{100.0 * p0_cm[src][dst]:.9g}" for dst in range(6) for src in range(6))
    nusf = [100.0 * nu_total[g] * sigma_f_cm[g] for g in range(6)]
    sigf = [100.0 * v for v in sigma_f_cm]
    nusf_str = " ".join(f"{v:.9g}" for v in nusf)
    sigf_str = " ".join(f"{v:.9g}" for v in sigf)
    sigma_a_str = " ".join(f"{v:.9g}" for v in sigma_a)
    diff_str = " ".join(f"{v / 100.0:.9g}" for v in diffusion_cm)
    velocity_str = " ".join(f"{1.0 / (100.0 * v):.9g}" for v in inv_velocity_s_per_cm)
    chi_p_str = " ".join(f"{v:.9g}" for v in chi_prompt)
    chi_d_str = " ".join(f"{v:.9g}" for v in chi_delayed)
    # Table A.23 (beta_tot = 688.25 pcm)
    beta_str = "2.33102e-4 1.03262e-3 6.81878e-4 1.37726e-3 2.14493e-3 6.40917e-4 6.05805e-4 1.66016e-4"
    lambda_str = "1.24667e-2 2.82917e-2 4.25244e-2 1.33042e-1 2.92467e-1 6.66488e-1 1.63478 3.55460"

    neutron_base = f"""physics = neutron
neutron_model = diffusion
neutron_problem = eigenvalue
mesh = mesh/cavity.msh
output = results/neutron.plt
energy_groups = 6
materials = salt
default_material = salt
target_power = 1.0e9
tolerance = 1.0e-9
eigen_tolerance = 1.0e-10
balance_tolerance = 1.0e-7
maximum_iterations = 400
linear_tolerance = 1.0e-11
linear_solver = gmres
preconditioner = ilu
precursor_scheme = central

neutron_velocity = {velocity_str}
delayed_beta = {beta_str}
delayed_lambda = {lambda_str}
delayed_chi = {chi_d_str}

[material.salt]
sigma_absorption = {sigma_a_str}
nu_sigma_fission = {nusf_str}
sigma_fission = {sigf_str}
energy_release = {" ".join([f"{energy_per_fission:.9g}"] * 6)}
chi = {chi_p_str}
diffusion_coefficient = {diff_str}
scattering = {scat_6g}
feedback_model = msr_log_density
reference_temperature = 900.0
thermal_expansion = 2.0e-4

[boundary.left]
neutron = vacuum
[boundary.right]
neutron = vacuum
[boundary.bottom]
neutron = vacuum
[boundary.top]
neutron = vacuum
"""
    (d / "neutron.in").write_text(neutron_base, encoding="utf-8")
    (d / "neutron_fine.in").write_text(
        neutron_base.replace("mesh/cavity.msh", "mesh/cavity_fine.msh"), encoding="utf-8")

    # Tiberga et al. (2020) fluid properties:
    # rho0=2000 kg/m3, mu=50 Pa.s (nu=0.025 -> Re=40 at Ulid=0.5), cp=3075 J/(kg.K),
    # k=0.5 W/(m.K) (Pr=3.075e5), beta_T=2e-4 K^-1, g=-9.81 m/s2, gamma=1e6 W/(m3.K), T_ref=900 K
    def make_flow(lid_vel, gravity_y, time_scheme="steady", mesh_name="mesh/cavity.msh"):
        return f"""physics = flow
flow_model = boussinesq
mesh = {mesh_name}
output = results/flow.plt
time_scheme = {time_scheme}
density = 2000.0
viscosity = 50.0
specific_heat = 3075.0
thermal_conductivity = 0.5
thermal_expansion = 2.0e-4
reference_temperature = 900.0
initial_temperature = 900.0
gravity = 0.0 {gravity_y}
volumetric_heat_sink = 1.0e6
volumetric_heat_sink_temperature = 900.0
velocity_relaxation = 0.6
pressure_relaxation = 0.3
energy_relaxation = 0.85
energy_second_order = false
gradient_limiter = barth_jespersen
tolerance = 1.0e-7
continuity_tolerance = 1.0e-8

[boundary.left]
velocity = noSlip
pressure = zeroGradient
temperature = adiabatic
[boundary.right]
velocity = noSlip
pressure = zeroGradient
temperature = adiabatic
[boundary.bottom]
velocity = noSlip
pressure = zeroGradient
temperature = adiabatic
[boundary.top]
velocity = fixedValue {lid_vel} 0.0
pressure = zeroGradient
temperature = adiabatic
"""

    (d / "flow_forced.in").write_text(make_flow(0.5, 0.0), encoding="utf-8")
    (d / "flow_buoyant.in").write_text(make_flow(0.5, -9.81), encoding="utf-8")
    (d / "flow_natconv.in").write_text(make_flow(0.0, -9.81), encoding="utf-8")
    (d / "flow_buoyant_fine.in").write_text(make_flow(0.5, -9.81, "steady", "mesh/cavity_fine.msh"), encoding="utf-8")
    (d / "flow_transient.in").write_text(make_flow(0.5, -9.81, "backward_euler"), encoding="utf-8")

    # Step 0.2: Static isothermal neutronics (T = 900 K, U = 0)
    (d / "step02_static.in").write_text("""physics = coupled
coupling_type = neutron_flow_heat_msr
flow_case = flow_forced.in
neutron_case = neutron.in
advect_precursors = false
thermal_feedback = false
coupled_flow = false
solve_temperature = false
initial_flow_iterations = 0
max_coupling_iterations = 1
output_dir = results/step02_static
""", encoding="utf-8")

    # Step 1.1: Circulating fuel (Ulid = 0.5 m/s) + 8-group advected DNPs at constant T = 900 K
    (d / "step11_dnp_drift.in").write_text("""physics = coupled
coupling_type = neutron_flow_heat_msr
flow_case = flow_forced.in
neutron_case = neutron.in
advect_precursors = true
thermal_feedback = false
coupled_flow = false
solve_temperature = false
initial_flow_iterations = 400
max_coupling_iterations = 1
output_dir = results/step11_dnp_drift
""", encoding="utf-8")

    # Step 1.2: Fixed forced flow (g = 0) + P = 1.0 GW + Doppler/density thermal feedback + DNP drift
    (d / "step12_thermal_fixedflow.in").write_text("""physics = coupled
coupling_type = neutron_flow_heat_msr
flow_case = flow_forced.in
neutron_case = neutron.in
advect_precursors = true
thermal_feedback = true
coupled_flow = true
solve_temperature = true
target_power = 1.0e9
initial_flow_iterations = 300
flow_sub_iterations = 80
max_coupling_iterations = 40
coupling_tolerance = 1.0e-7
coupling_relaxation = 0.7
output_dir = results/step12_thermal_fixedflow
""", encoding="utf-8")

    # Step 1.3: Pure natural convection (Ulid = 0, g = -9.81) + DNP drift + thermal feedback
    (d / "step13_natconv.in").write_text("""physics = coupled
coupling_type = neutron_flow_heat_msr
flow_case = flow_natconv.in
neutron_case = neutron.in
advect_precursors = true
thermal_feedback = true
coupled_flow = true
solve_temperature = true
target_power = 1.0e9
initial_flow_iterations = 10
flow_sub_iterations = 100
max_coupling_iterations = 50
coupling_tolerance = 1.0e-7
coupling_relaxation = 0.65
output_dir = results/step13_natconv
""", encoding="utf-8")

    # Step 1.4: Full steady coupling (Ulid = 0.5 + buoyancy + DNP drift + thermal feedback) at P = 0.2, 0.6, 1.0 GW
    for tag, pval in (("p02", 2.0e8), ("p06", 6.0e8), ("p10", 1.0e9)):
        (d / f"step14_{tag}.in").write_text(f"""physics = coupled
coupling_type = neutron_flow_heat_msr
flow_case = flow_buoyant.in
neutron_case = neutron.in
advect_precursors = true
thermal_feedback = true
coupled_flow = true
solve_temperature = true
target_power = {pval:.6e}
initial_flow_iterations = 300
flow_sub_iterations = 90
max_coupling_iterations = 50
coupling_tolerance = 1.0e-7
coupling_relaxation = 0.7
output_dir = results/step14_{tag}
""", encoding="utf-8")

    # Fine-mesh Step 1.4 verification (48x48) at P = 1.0 GW
    (d / "step14_p10_fine.in").write_text("""physics = coupled
coupling_type = neutron_flow_heat_msr
flow_case = flow_buoyant_fine.in
neutron_case = neutron_fine.in
advect_precursors = true
thermal_feedback = true
coupled_flow = true
solve_temperature = true
target_power = 1.0e9
initial_flow_iterations = 350
flow_sub_iterations = 90
max_coupling_iterations = 50
coupling_tolerance = 1.0e-7
coupling_relaxation = 0.7
output_dir = results/step14_p10_fine
""", encoding="utf-8")

    # Step 2.1: Coupled transient — sinusoidal +/-10% cooling perturbation (f = 0.5 Hz over 4.0 s)
    (d / "step21_transient.in").write_text("""physics = coupled
coupling_type = neutron_flow_heat_msr
flow_case = flow_transient.in
neutron_case = neutron.in
advect_precursors = true
thermal_feedback = true
coupled_flow = true
solve_temperature = true
transient = true
target_power = 1.0e9
initial_flow_iterations = 250
flow_sub_iterations = 50
max_coupling_iterations = 30
coupling_tolerance = 1.0e-6
coupling_relaxation = 0.7
dt = 0.05
end_time = 4.0
sink_perturbation_type = sine
sink_perturbation_amplitude = 0.10
sink_perturbation_frequency = 0.5
max_transient_coupling_iterations = 12
transient_coupling_tolerance = 1.0e-6
output_dir = results/step21_transient
""", encoding="utf-8")


def generate_pwr_slab():
    """Benchmark B: 2D x-z PWR Slab Fuel-Cladding-Coolant Channel (Hybrid Volume + Non-Matching CHT).
    Authentic PWR pin-slab half-pitch:
      Fuel:     x in [0.0000, 0.0045] m (4.5 mm half-thickness, k_f = 4.0 W/mK)
      Cladding: x in [0.0045, 0.0053] m (0.8 mm Zircaloy-4,     k_c = 16.0 W/mK)
      Coolant:  x in [0.0053, 0.0123] m (7.0 mm half-channel,   U_in = 0.8 m/s, T_in = 560 K, rho0 = 720, cp = 5400)
      Height:   y in [0.0, 1.0] m
    """
    d = ROOT / "coupled_nth_pwr"
    # Three independent, intentionally non-matching meshes (H = 2.0 m axial height -> realistic PWR dominance ratio & axial tilt):
    #   Solid (Fuel + Cladding): 14 x 36
    #   Fluid (Coolant channel): 12 x 44
    #   Neutronics (Full slice): 22 x 40
    box_mesh(d / "mesh" / "solid.msh", 0.0, 0.0053, 0.0, 2.0, 14, 36,
             {"left": "symmetry", "right": "interface", "bottom": "bottom", "top": "top"})
    box_mesh(d / "mesh" / "fluid.msh", 0.0053, 0.0123, 0.0, 2.0, 12, 44,
             {"left": "interface", "right": "symmetry", "bottom": "inlet", "top": "outlet"})
    box_mesh(d / "mesh" / "neutron.msh", 0.0, 0.0123, 0.0, 2.0, 22, 40,
             {"left": "left", "right": "right", "bottom": "bottom", "top": "top"})

    # 2-group PWR diffusion calibrated so cold uncoupled k_eff ~ 1.020 (+1960 pcm BOL excess reactivity)
    # Strong moderator density feedback (beta_T = 2.5e-3 K^-1) + fuel Doppler broadening (sqrt(T_f))
    (d / "neutron.in").write_text("""physics = neutron
neutron_model = diffusion
neutron_problem = eigenvalue
mesh = mesh/neutron.msh
output = results/neutron.plt
energy_groups = 2
materials = fuel cladding coolant
default_material = coolant
regions = fuel_reg clad_reg
target_power = 7.5e5
tolerance = 1.0e-9
eigen_tolerance = 1.0e-10
balance_tolerance = 1.0e-7
maximum_iterations = 400
linear_tolerance = 1.0e-11
linear_solver = gmres
preconditioner = ilu

[region.fuel_reg]
material = fuel
bounds = 0.0 0.0045 0.0 2.0

[region.clad_reg]
material = cladding
bounds = 0.0045 0.0053 0.0 2.0

[material.fuel]
sigma_absorption = 1.05 11.20
nu_sigma_fission = 0.50 18.80
sigma_fission = 0.206 7.74
energy_release = 3.204e-11 3.204e-11
chi = 1.0 0.0
diffusion_coefficient = 0.014 0.0040
scattering = 0.0 0.0 0.25 0.0
feedback_model = pwr_linear
reference_temperature = 560.0
reference_moderator_temperature = 560.0
doppler_absorption = 0.025 0.0
doppler_nu_sigma_fission = 0.0 0.0

[material.cladding]
sigma_absorption = 0.25 1.10
diffusion_coefficient = 0.012 0.0045
scattering = 0.0 0.0 0.15 0.0

[material.coolant]
sigma_absorption = 0.02 0.55
diffusion_coefficient = 0.015 0.0030
scattering = 0.0 0.0 3.40 0.0
feedback_model = pwr_linear
reference_temperature = 560.0
reference_moderator_temperature = 560.0
thermal_expansion = 2.5e-3
mod_dens_absorption = 0.02 0.55
mod_dens_diffusion = -0.015 -0.0030
mod_dens_scattering = 0.0 0.0 3.40 0.0

[boundary.left]
neutron = reflective
[boundary.right]
neutron = reflective
[boundary.bottom]
neutron = vacuum
[boundary.top]
neutron = vacuum
""", encoding="utf-8")

    (d / "solid_heat.in").write_text("""physics = heat
mesh = mesh/solid.msh
output = results/solid_heat.plt
time_scheme = steady
density = 10400.0
heat_capacity = 300.0
conductivity = 4.0
regions = cladding
initial_temperature = 620.0
temperature_relaxation = 0.95
tolerance = 1.0e-10

[region.cladding]
bounds = 0.0045 0.0053 0.0 2.0
conductivity = 16.0

[boundary.symmetry]
temperature = adiabatic
[boundary.bottom]
temperature = adiabatic
[boundary.top]
temperature = adiabatic
[boundary.interface]
temperature = coupled
""", encoding="utf-8")

    # Forced-convection Boussinesq water channel: U_in = 0.8 m/s, Re = 720*0.8*0.014/0.02 = 403, Ri = 1.28 (stable!)
    # Effective coolant thermal conductivity k_eff = 60 W/(m.K) gives realistic PWR film h ~ 23,000 W/(m2.K)
    (d / "flow.in").write_text("""physics = flow
flow_model = boussinesq
mesh = mesh/fluid.msh
output = results/flow.plt
time_scheme = steady
density = 720.0
viscosity = 0.02
specific_heat = 5400.0
thermal_conductivity = 60.0
thermal_expansion = 2.5e-3
reference_temperature = 560.0
initial_temperature = 560.0
gravity = 0.0 -9.81
velocity_relaxation = 0.65
pressure_relaxation = 0.3
energy_relaxation = 0.9
energy_second_order = false
tolerance = 1.0e-8
continuity_tolerance = 1.0e-9

[boundary.inlet]
velocity = fixedValue 0.0 0.8
pressure = zeroGradient
temperature = fixedValue 560.0
[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0.0
temperature = zeroGradient
[boundary.symmetry]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
[boundary.interface]
velocity = noSlip
pressure = zeroGradient
temperature = coupled
""", encoding="utf-8")

    # Case B1: Uncoupled baseline (P = 750 kW/m, thermal_feedback = false -> exact symmetric cosine AO = 0)
    (d / "case_uncoupled.in").write_text("""physics = coupled
coupling_type = neutron_flow_heat_pwr
neutron_case = neutron.in
solid_heat_case = solid_heat.in
flow_case = flow.in
flow_interface_patch = interface
solid_interface_patch = interface
flow_inlet_patch = inlet
flow_outlet_patch = outlet
thermal_feedback = false
direct_moderator_heating_fraction = 0.0
target_power = 7.5e5
max_outer_iterations = 1
max_cht_iterations = 150
cht_tolerance = 1.0e-8
cht_relaxation = 0.85
flow_sub_iterations = 40
solid_sub_iterations = 40
initial_flow_iterations = 150
reference_fuel_temperature = 560.0
reference_moderator_temperature = 560.0
output_dir = results/uncoupled
""", encoding="utf-8")

    # Case B2: Low-power coupled (P = 375 kW/m, 2.5% direct moderator heating)
    (d / "case_low_power.in").write_text("""physics = coupled
coupling_type = neutron_flow_heat_pwr
neutron_case = neutron.in
solid_heat_case = solid_heat.in
flow_case = flow.in
flow_interface_patch = interface
solid_interface_patch = interface
flow_inlet_patch = inlet
flow_outlet_patch = outlet
thermal_feedback = true
direct_moderator_heating_fraction = 0.025
target_power = 3.75e5
max_outer_iterations = 35
max_cht_iterations = 150
coupling_tolerance = 1.0e-7
cht_tolerance = 1.0e-8
coupling_relaxation = 0.7
cht_relaxation = 0.85
flow_sub_iterations = 40
solid_sub_iterations = 40
initial_flow_iterations = 150
reference_fuel_temperature = 560.0
reference_moderator_temperature = 560.0
output_dir = results/low_power
""", encoding="utf-8")

    # Case B3: Nominal-power coupled (P = 750 kW/m, 2.5% direct moderator heating)
    (d / "case_nominal.in").write_text("""physics = coupled
coupling_type = neutron_flow_heat_pwr
neutron_case = neutron.in
solid_heat_case = solid_heat.in
flow_case = flow.in
flow_interface_patch = interface
solid_interface_patch = interface
flow_inlet_patch = inlet
flow_outlet_patch = outlet
thermal_feedback = true
direct_moderator_heating_fraction = 0.025
target_power = 7.5e5
max_outer_iterations = 35
max_cht_iterations = 150
coupling_tolerance = 1.0e-7
cht_tolerance = 1.0e-8
coupling_relaxation = 0.7
cht_relaxation = 0.85
flow_sub_iterations = 40
solid_sub_iterations = 40
initial_flow_iterations = 150
reference_fuel_temperature = 560.0
reference_moderator_temperature = 560.0
output_dir = results/nominal
""", encoding="utf-8")


def main():
    generate_cnrs_msr()
    generate_pwr_slab()
    print("Generated both 2D reactor N-TH coupling benchmark suites (CNRS MSR & PWR Slab Channel).")


if __name__ == "__main__":
    main()
