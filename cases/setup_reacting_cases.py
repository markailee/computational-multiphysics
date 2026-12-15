#!/usr/bin/env python3
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
R_U = 8.31446261815324


def write_case(rel_path, content):
    path = ROOT / rel_path
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content.strip() + "\n", encoding="utf-8")


def solve_isentropic_nozzle(u_in, t_in, p_in, area_ratio, gas_r, cp):
    # Solve u * (T/T_in)^((cp - R)/R) = area_ratio * u_in
    lo, hi = u_in, math.sqrt(2.0 * cp * t_in + u_in * u_in) * 0.999
    # Subsonic branch lies below sonic velocity
    gamma = cp / (cp - gas_r)
    t_total = t_in + 0.5 * u_in * u_in / cp
    t_sonic = 2.0 * t_total / (gamma + 1.0)
    u_sonic = math.sqrt(gamma * gas_r * t_sonic)
    hi = min(hi, u_sonic * 0.9999)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        t = t_in + 0.5 * (u_in * u_in - mid * mid) / cp
        lhs = mid * (t / t_in) ** ((cp - gas_r) / gas_r)
        if lhs < area_ratio * u_in:
            lo = mid
        else:
            hi = mid
    u = 0.5 * (lo + hi)
    t = t_in + 0.5 * (u_in * u_in - u * u) / cp
    p = p_in * (t / t_in) ** (cp / gas_r)
    return u, t, p


def ch4_species_block(diffusivity=2.5e-5, conductivity_scale=1.0, viscosity_scale=1.0, include_co=False):
    lines = [
        "[species.CH4]",
        "molar_mass = 0.01604",
        f"viscosity = {1.8e-5 * viscosity_scale:.6e}",
        f"thermal_conductivity = {0.065 * conductivity_scale:.6e}",
        "specific_heat = 2400.0",
        "formation_enthalpy = -4.664588528678304e6",
        f"diffusivity = {diffusivity:.6e}",
        "",
        "[species.O2]",
        "molar_mass = 0.03200",
        f"viscosity = {2.4e-5 * viscosity_scale:.6e}",
        f"thermal_conductivity = {0.048 * conductivity_scale:.6e}",
        "specific_heat = 1100.0",
        "formation_enthalpy = 0.0",
        f"diffusivity = {diffusivity:.6e}",
    ]
    if include_co:
        lines.extend([
            "",
            "[species.CO]",
            "molar_mass = 0.02801",
            f"viscosity = {2.2e-5 * viscosity_scale:.6e}",
            f"thermal_conductivity = {0.045 * conductivity_scale:.6e}",
            "specific_heat = 1180.0",
            "formation_enthalpy = -3.946090681899322e6",
            f"diffusivity = {diffusivity:.6e}",
        ])
    lines.extend([
        "",
        "[species.CO2]",
        "molar_mass = 0.04401",
        f"viscosity = {2.2e-5 * viscosity_scale:.6e}",
        f"thermal_conductivity = {0.045 * conductivity_scale:.6e}",
        "specific_heat = 1300.0",
        "formation_enthalpy = -8.941149738695751e6",
        f"diffusivity = {diffusivity:.6e}",
        "",
        "[species.H2O]",
        "molar_mass = 0.018015",
        f"viscosity = {2.0e-5 * viscosity_scale:.6e}",
        f"thermal_conductivity = {0.055 * conductivity_scale:.6e}",
        "specific_heat = 2450.0",
        "formation_enthalpy = -1.342325839578129e7",
        f"diffusivity = {diffusivity:.6e}",
        "",
        "[species.N2]",
        "molar_mass = 0.0280134",
        f"viscosity = {2.2e-5 * viscosity_scale:.6e}",
        f"thermal_conductivity = {0.046 * conductivity_scale:.6e}",
        "specific_heat = 1200.0",
        "formation_enthalpy = 0.0",
        f"diffusivity = {diffusivity:.6e}",
    ])
    return "\n".join(lines)


def main():
    # 1a. Multi-species compressible isentropic converging nozzle (He-O2-N2)
    y_he, y_o2, y_n2 = 0.05, 0.22, 0.73
    m_he, m_o2, m_n2 = 0.0040026, 0.0319988, 0.0280134
    cp_he, cp_o2, cp_n2 = 5193.0, 918.0, 1040.0
    gas_r_mix = R_U * (y_he / m_he + y_o2 / m_o2 + y_n2 / m_n2)
    cp_mix = y_he * cp_he + y_o2 * cp_o2 + y_n2 * cp_n2
    u_out, t_out, p_out = solve_isentropic_nozzle(120.0, 300.0, 100000.0, 2.0, gas_r_mix, cp_mix)

    write_case("reacting_ms_nozzle/case.in", f"""
physics = flow
flow_model = compressible
material_model = ideal_gas_mixture
species_model = transport
flow_coupling = compressible
mesh = mesh/ms_nozzle.msh
output = results/ms_nozzle.plt

time_scheme = steady
gradient = least_squares
gradient_limiter = barth_jespersen
viscous_dissipation = false

species = He O2 N2
diffusion_model = constant
initial_mass_fractions = {y_he:.10f} {y_o2:.10f} {y_n2:.10f}
initial_velocity = 120.0 0.0
initial_pressure = 100000.0
initial_temperature = 300.0

velocity_relaxation = 0.3
pressure_relaxation = 0.02
energy_relaxation = 0.3
species_relaxation = 0.7
maximum_iterations = 6000
tolerance = 1.0e-6
continuity_tolerance = 1.0e-8
log_interval = 200

[species.He]
molar_mass = {m_he}
viscosity = 0.0
thermal_conductivity = 0.0
specific_heat = {cp_he}
diffusivity = 0.0

[species.O2]
molar_mass = {m_o2}
viscosity = 0.0
thermal_conductivity = 0.0
specific_heat = {cp_o2}
diffusivity = 0.0

[species.N2]
molar_mass = {m_n2}
viscosity = 0.0
thermal_conductivity = 0.0
specific_heat = {cp_n2}
diffusivity = 0.0

[boundary.inlet]
velocity = fixedValue 120.0 0.0
pressure = zeroGradient
temperature = fixedValue 300.0
mass_fractions = fixedValue {y_he:.10f} {y_o2:.10f} {y_n2:.10f}

[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue {p_out:.10f}
temperature = zeroGradient
mass_fractions = zeroGradient

[boundary.walls]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
""")

    # 1b. Species enthalpy diffusion verification (1D zero-flow counter-diffusion, unequal cp)
    write_case("reacting_enthalpy_diffusion/case.in", """
physics = flow
flow_model = compressible
material_model = ideal_gas_mixture
species_model = transport
flow_coupling = compressible
mesh = mesh/enthalpy_diff.msh
output = results/enthalpy_diff.plt

time_scheme = steady
gradient = least_squares
viscous_dissipation = false

species = A B
diffusion_model = constant
enthalpy_reference_temperature = 0.0
initial_mass_fractions = 0.5 0.5
initial_velocity = 0.0 0.0
initial_pressure = 101325.0
initial_temperature = 450.0

velocity_relaxation = 0.5
pressure_relaxation = 0.3
energy_relaxation = 0.85
species_relaxation = 0.8
maximum_iterations = 2500
tolerance = 1.0e-7
energy_tolerance = 1.0e-6
species_tolerance = 1.0e-8
density_tolerance = 1.0e-7
continuity_tolerance = 1.0e-10
log_interval = 250

[species.A]
molar_mass = 0.028
viscosity = 1.8e-5
thermal_conductivity = 0.04
specific_heat = 2000.0
diffusivity = 5.0e-5

[species.B]
molar_mass = 0.028
viscosity = 1.8e-5
thermal_conductivity = 0.04
specific_heat = 1000.0
diffusivity = 5.0e-5

[boundary.left]
velocity = zeroGradient
pressure = fixedValue 101325.0
temperature = fixedValue 300.0
mass_fractions = fixedValue 0.9 0.1

[boundary.right]
velocity = zeroGradient
pressure = fixedValue 101325.0
temperature = fixedValue 600.0
mass_fractions = fixedValue 0.1 0.9

[boundary.walls]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
""")

    # 2a. Reversible elementary reaction A <-> B (BDF2 time-convergence study)
    for level, dt, interval in (("coarse", 0.004, 1), ("medium", 0.002, 2), ("fine", 0.001, 4)):
        write_case(f"reacting_reversible_eq/{level}/case.in", f"""
physics = flow
flow_model = compressible
material_model = ideal_gas_mixture
species_model = transport
flow_coupling = compressible
chemistry_model = finite_rate
reactions = R1
mesh = ../mesh/reactor.msh
output = results/rev_{level}.plt

time_scheme = bdf2
dt = {dt}
end_time = 0.04
output_interval = {interval}
gradient = least_squares
viscous_dissipation = false

species = A B
diffusion_model = constant
initial_mass_fractions = 0.9 0.1
initial_velocity = 0.0 0.0
initial_pressure = 101325.0
initial_temperature = 1000.0

velocity_relaxation = 0.7
pressure_relaxation = 0.3
energy_relaxation = 0.8
species_relaxation = 0.8
maximum_iterations = 200
tolerance = 1.0e-10
species_tolerance = 1.0e-11
energy_tolerance = 1.0e-10
density_tolerance = 1.0e-10
continuity_tolerance = 1.0e-10
log_interval = 100

[species.A]
molar_mass = 0.028
viscosity = 1.8e-5
thermal_conductivity = 0.025
specific_heat = 1000.0
formation_enthalpy = 0.0
diffusivity = 2.0e-5

[species.B]
molar_mass = 0.028
viscosity = 1.8e-5
thermal_conductivity = 0.025
specific_heat = 1000.0
formation_enthalpy = 0.0
diffusivity = 2.0e-5

[reaction.R1]
reactants = A:1
products = B:1
reversible = true
A = 500.0
b = 0.0
Ea = 20000.0
Ar = 125.0
br = 0.0
Ear = 20000.0

[boundary.walls]
velocity = noSlip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
""")

    # 2b. Stoichiometric CH4-air constant-volume adiabatic auto-ignition (Westbrook-Dryer 1-step)
    m_ch4, m_o2, m_n2 = 0.01604, 0.03200, 0.0280134
    m_tot = m_ch4 + 2.0 * m_o2 + 7.52 * m_n2
    y_ch4_st = m_ch4 / m_tot
    y_o2_st = 2.0 * m_o2 / m_tot
    y_n2_st = 1.0 - y_ch4_st - y_o2_st

    for tag, formulation in (("total", "total_enthalpy"), ("sensible", "sensible_enthalpy")):
        write_case(f"reacting_ignition_wd1/{tag}/case.in", f"""
physics = flow
flow_model = compressible
material_model = ideal_gas_mixture
species_model = transport
flow_coupling = compressible
chemistry_model = finite_rate
chemistry_ode = true
chemistry_ode_mode = constant_volume
energy_formulation = {formulation}
reactions = CH4_ox
mesh = ../mesh/reactor.msh
output = results/ignition_wd1_{tag}.plt

time_scheme = backward_euler
dt = 0.0001
end_time = 0.012
output_interval = 1
gradient = least_squares
viscous_dissipation = false

species = CH4 O2 CO2 H2O N2
diffusion_model = constant
enthalpy_reference_temperature = 298.15
initial_mass_fractions = {y_ch4_st:.12f} {y_o2_st:.12f} 0.0 0.0 {y_n2_st:.12f}
initial_velocity = 0.0 0.0
initial_pressure = 101325.0
initial_temperature = 1150.0

velocity_relaxation = 0.7
pressure_relaxation = 0.3
energy_relaxation = 0.7
species_relaxation = 0.7
maximum_iterations = 400
tolerance = 1.0e-7
species_tolerance = 1.0e-9
energy_tolerance = 1.0e-6
density_tolerance = 1.0e-8
continuity_tolerance = 1.0e-8
log_interval = 200

{ch4_species_block(include_co=False)}

[reaction.CH4_ox]
reactants = CH4:1 O2:2
products = CO2:1 H2O:2
orders = CH4:0.2 O2:1.3
reversible = false
A = 6.70087e9
b = 0.0
Ea = 202700.0

[boundary.walls]
velocity = noSlip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
""")

    # 2c. Stoichiometric CH4-air constant-volume auto-ignition (Westbrook-Dryer 2-step with reversible CO <-> CO2)
    write_case("reacting_ignition_wd2/case.in", f"""
physics = flow
flow_model = compressible
material_model = ideal_gas_mixture
species_model = transport
flow_coupling = compressible
chemistry_model = finite_rate
chemistry_ode = true
chemistry_ode_mode = constant_volume
energy_formulation = total_enthalpy
reactions = R1_CH4_to_CO R2_CO_to_CO2
mesh = mesh/reactor.msh
output = results/ignition_wd2.plt

time_scheme = backward_euler
dt = 0.0001
end_time = 0.015
output_interval = 1
gradient = least_squares
viscous_dissipation = false

species = CH4 O2 CO CO2 H2O N2
diffusion_model = constant
enthalpy_reference_temperature = 298.15
initial_mass_fractions = {y_ch4_st:.12f} {y_o2_st:.12f} 0.0 0.0 0.0 {y_n2_st:.12f}
initial_velocity = 0.0 0.0
initial_pressure = 101325.0
initial_temperature = 1150.0

velocity_relaxation = 0.7
pressure_relaxation = 0.3
energy_relaxation = 0.7
species_relaxation = 0.7
maximum_iterations = 400
tolerance = 1.0e-7
species_tolerance = 1.0e-9
energy_tolerance = 1.0e-6
density_tolerance = 1.0e-8
continuity_tolerance = 1.0e-8
log_interval = 200

{ch4_species_block(include_co=True)}

[reaction.R1_CH4_to_CO]
reactants = CH4:1 O2:1.5
products = CO:1 H2O:2
orders = CH4:0.2 O2:1.3
reversible = false
A = 5.0e9
b = 0.0
Ea = 202700.0

[reaction.R2_CO_to_CO2]
reactants = CO:1 O2:0.5
products = CO2:1
orders = CO:1.0 O2:0.5
reversible = true
A = 3.0e8
b = 0.0
Ea = 167360.0
Ar = 2.5e12
br = 0.0
Ear = 450000.0

[boundary.walls]
velocity = noSlip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
""")

    # 3a. 2D Planar Burke-Schumann analytical laminar diffusion flame
    # Equal M=0.028, cp=1000, D=5e-5, lambda = rho*cp*D (at 300 K, 101325 Pa: rho = 1.13763265, lambda = 0.05688163)
    rho_bs = 101325.0 * 0.028 / (R_U * 300.0)
    lam_bs = rho_bs * 1000.0 * 5.0e-5
    write_case("reacting_burke_schumann/case.in", f"""
physics = flow
flow_model = compressible
material_model = ideal_gas_mixture
species_model = transport
flow_coupling = compressible
chemistry_model = finite_rate
reactions = BS_fast
mesh = mesh/burke_schumann.msh
output = results/burke_schumann.plt

time_scheme = steady
gradient = least_squares
gradient_limiter = barth_jespersen
viscous_dissipation = false

species = F O P N2
diffusion_model = constant
enthalpy_reference_temperature = 300.0
initial_mass_fractions = 0.0 0.2 0.0 0.8
initial_velocity = 0.5 0.0
initial_pressure = 101325.0
initial_temperature = 300.0

velocity_relaxation = 0.5
pressure_relaxation = 0.1
energy_relaxation = 0.6
species_relaxation = 0.6
maximum_iterations = 3000
tolerance = 1.0e-5
species_tolerance = 1.0e-6
energy_tolerance = 1.0e-4
density_tolerance = 1.0e-5
continuity_tolerance = 1.0e-8
log_interval = 200

[species.F]
molar_mass = 0.028
viscosity = 1.8e-5
thermal_conductivity = {lam_bs:.10f}
specific_heat = 1000.0
formation_enthalpy = 0.0
diffusivity = 5.0e-5

[species.O]
molar_mass = 0.028
viscosity = 1.8e-5
thermal_conductivity = {lam_bs:.10f}
specific_heat = 1000.0
formation_enthalpy = 0.0
diffusivity = 5.0e-5

[species.P]
molar_mass = 0.028
viscosity = 1.8e-5
thermal_conductivity = {lam_bs:.10f}
specific_heat = 1000.0
formation_enthalpy = -2.0e4
diffusivity = 5.0e-5

[species.N2]
molar_mass = 0.028
viscosity = 1.8e-5
thermal_conductivity = {lam_bs:.10f}
specific_heat = 1000.0
formation_enthalpy = 0.0
diffusivity = 5.0e-5

[reaction.BS_fast]
reactants = F:1 O:1
products = P:2
reversible = false
A = 5.0e3
b = 0.0
Ea = 0.0

[boundary.fuel_inlet]
velocity = fixedValue 0.5 0.0
pressure = zeroGradient
temperature = fixedValue 300.0
mass_fractions = fixedValue 0.2 0.0 0.0 0.8

[boundary.air_inlet]
velocity = fixedValue 0.5 0.0
pressure = zeroGradient
temperature = fixedValue 300.0
mass_fractions = fixedValue 0.0 0.2 0.0 0.8

[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 101325.0
temperature = zeroGradient
mass_fractions = zeroGradient

[boundary.symmetry]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient

[boundary.wall]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
""")

    # 3b. 2D Compressible exothermic CH4-air laminar co-flow diffusion flame
    write_case("reacting_ch4_laminar_flame/case.in", f"""
physics = flow
flow_model = compressible
material_model = ideal_gas_mixture
species_model = transport
flow_coupling = compressible
chemistry_model = finite_rate
reactions = CH4_lam
mesh = mesh/ch4_laminar.msh
output = results/ch4_laminar.plt

time_scheme = steady
gradient = least_squares
gradient_limiter = barth_jespersen
viscous_dissipation = false

species = CH4 O2 CO2 H2O N2
diffusion_model = constant
enthalpy_reference_temperature = 298.15
initial_mass_fractions = 0.0 0.233 0.0 0.0 0.767
initial_velocity = 0.25 0.0
initial_pressure = 101325.0
initial_temperature = 500.0

ignition_box = 0.0 0.0 0.06 0.008
ignition_temperature = 2000.0
ignition_mass_fractions = 0.03 0.12 0.08 0.06 0.71

velocity_relaxation = 0.3
pressure_relaxation = 0.04
energy_relaxation = 0.3
species_relaxation = 0.3
chemistry_relaxation = 0.5
maximum_iterations = 4500
tolerance = 5.0e-4
species_tolerance = 1.0e-5
energy_tolerance = 5.0e-3
density_tolerance = 1.0e-4
continuity_tolerance = 1.0e-7
log_interval = 200

{ch4_species_block(diffusivity=6.0e-5, conductivity_scale=1.5, viscosity_scale=1.5, include_co=False)}

[reaction.CH4_lam]
reactants = CH4:1 O2:2
products = CO2:1 H2O:2
orders = CH4:1.0 O2:1.0
reversible = false
A = 5.0e7
b = 0.0
Ea = 70000.0

[boundary.fuel_inlet]
velocity = fixedValue 0.25 0.0
pressure = zeroGradient
temperature = fixedValue 500.0
mass_fractions = fixedValue 0.25 0.0 0.0 0.0 0.75

[boundary.air_inlet]
velocity = fixedValue 0.25 0.0
pressure = zeroGradient
temperature = fixedValue 500.0
mass_fractions = fixedValue 0.0 0.233 0.0 0.0 0.767

[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 101325.0
temperature = zeroGradient
mass_fractions = zeroGradient

[boundary.symmetry]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient

[boundary.wall]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
""")

    # 4. 1D Burner-stabilized compressible laminar premixed flame (lean CH4-air phi=0.7)
    # phi = 0.7: 0.7 CH4 + 2 O2 + 7.52 N2 -> 0.7 CO2 + 1.4 H2O + 0.6 O2 + 7.52 N2
    m_lean = 0.7 * m_ch4 + 2.0 * m_o2 + 7.52 * m_n2
    yf_lean = 0.7 * m_ch4 / m_lean
    yo_lean = 2.0 * m_o2 / m_lean
    yn_lean = 1.0 - yf_lean - yo_lean
    # Burned composition
    yco2_b = 0.7 * 0.04401 / m_lean
    yh2o_b = 1.4 * 0.018015 / m_lean
    yo_b = 0.6 * m_o2 / m_lean
    yn_b = 1.0 - yco2_b - yh2o_b - yo_b

    write_case("reacting_premixed_1d/case.in", f"""
physics = flow
flow_model = compressible
material_model = ideal_gas_mixture
species_model = transport
flow_coupling = compressible
chemistry_model = finite_rate
reactions = CH4_prem
mesh = mesh/premixed_1d.msh
output = results/premixed_1d.plt

time_scheme = steady
gradient = least_squares
gradient_limiter = venkatakrishnan
species_second_order = false
viscous_dissipation = false

species = CH4 O2 CO2 H2O N2
diffusion_model = constant
enthalpy_reference_temperature = 298.15
initial_mass_fractions = {yf_lean:.12f} {yo_lean:.12f} 0.0 0.0 {yn_lean:.12f}
initial_velocity = 0.35 0.0
initial_pressure = 101325.0
initial_temperature = 400.0

ignition_x = 0.004
ignition_width = 0.0015
ignition_temperature = 1950.0
ignition_mass_fractions = 0.0 {yo_b:.12f} {yco2_b:.12f} {yh2o_b:.12f} {yn_b:.12f}

velocity_relaxation = 0.3
pressure_relaxation = 0.03
energy_relaxation = 0.3
species_relaxation = 0.3
chemistry_relaxation = 0.5
maximum_iterations = 5000
tolerance = 1.0e-5
species_tolerance = 1.0e-6
energy_tolerance = 1.0e-4
density_tolerance = 1.0e-5
continuity_tolerance = 1.0e-8
log_interval = 250

{ch4_species_block(diffusivity=4.0e-5, conductivity_scale=1.2, viscosity_scale=1.0, include_co=False)}

[reaction.CH4_prem]
reactants = CH4:1 O2:2
products = CO2:1 H2O:2
orders = CH4:1.0 O2:1.0
reversible = false
A = 4.5e7
b = 0.0
Ea = 95000.0

[boundary.inlet]
velocity = fixedValue 0.35 0.0
pressure = zeroGradient
temperature = fixedValue 400.0
mass_fractions = fixedValue {yf_lean:.12f} {yo_lean:.12f} 0.0 0.0 {yn_lean:.12f}

[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 101325.0
temperature = zeroGradient
mass_fractions = zeroGradient

[boundary.walls]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
""")

    # 5a. Moreau (1977) ONERA 2D planar turbulent premixed CH4-air combustor (phi = 0.8)
    m_m8 = 0.8 * m_ch4 + 2.0 * m_o2 + 7.52 * m_n2
    yf_m8 = 0.8 * m_ch4 / m_m8
    yo_m8 = 2.0 * m_o2 / m_m8
    yn_m8 = 1.0 - yf_m8 - yo_m8
    yco2_m8 = 0.8 * 0.04401 / m_m8
    yh2o_m8 = 1.6 * 0.018015 / m_m8
    yo_p8 = 0.4 * m_o2 / m_m8
    yn_p8 = 1.0 - yco2_m8 - yh2o_m8 - yo_p8

    # Turbulence inlet BCs (I = 5%, length scale l = 0.007 m)
    k_main = 1.5 * (0.05 * 65.0) ** 2
    eps_main = (0.09 ** 0.75) * (k_main ** 1.5) / 0.007
    omega_main = eps_main / (0.09 * k_main)
    k_pilot = 1.5 * (0.05 * 130.0) ** 2
    eps_pilot = (0.09 ** 0.75) * (k_pilot ** 1.5) / 0.005
    omega_pilot = eps_pilot / (0.09 * k_pilot)

    moreau_variants = [
        ("cold", "k_epsilon", "none", "", ""),
        ("keps_edm", "k_epsilon", "edm", "reactions = CH4_edm", """
[reaction.CH4_edm]
reactants = CH4:1 O2:2
products = CO2:1 H2O:2
edm_A = 4.0
edm_B = 0.5
"""),
        ("sst_edm", "sst", "edm", "reactions = CH4_edm", """
[reaction.CH4_edm]
reactants = CH4:1 O2:2
products = CO2:1 H2O:2
edm_A = 4.0
edm_B = 0.5
"""),
        ("keps_fred", "k_epsilon", "finite_rate_edm", "reactions = CH4_fred", """
[reaction.CH4_fred]
reactants = CH4:1 O2:2
products = CO2:1 H2O:2
orders = CH4:0.2 O2:1.3
A = 6.70087e9
b = 0.0
Ea = 202700.0
edm_A = 4.0
edm_B = 0.5
"""),
    ]
    for vname, turb, chem, rxn_key, rxn_block in moreau_variants:
        scale_name = "epsilon" if turb == "k_epsilon" else "omega"
        scale_init = eps_main if turb == "k_epsilon" else omega_main
        scale_main = eps_main if turb == "k_epsilon" else omega_main
        scale_pilot = eps_pilot if turb == "k_epsilon" else omega_pilot
        write_case(f"reacting_moreau_combustor/{vname}/case.in", f"""
physics = flow
flow_model = compressible
material_model = ideal_gas_mixture
species_model = transport
flow_coupling = compressible
turbulence_model = {turb}
chemistry_model = {chem}
{rxn_key}
mesh = ../mesh/moreau.msh
output = results/moreau_{vname}.plt

time_scheme = steady
gradient = least_squares
gradient_limiter = barth_jespersen
viscous_dissipation = false

species = CH4 O2 CO2 H2O N2
diffusion_model = constant
enthalpy_reference_temperature = 298.15
initial_mass_fractions = {yf_m8:.10f} {yo_m8:.10f} 0.0 0.0 {yn_m8:.10f}
initial_velocity = 75.0 0.0
initial_pressure = 101325.0
initial_temperature = 900.0
initial_k = {k_main:.6f}
initial_{scale_name} = {scale_init:.6f}

ignition_box = 0.0 0.0 0.30 0.025
ignition_temperature = 2000.0
ignition_mass_fractions = 0.0 {yo_p8:.10f} {yco2_m8:.10f} {yh2o_m8:.10f} {yn_p8:.10f}

velocity_relaxation = 0.35
pressure_relaxation = 0.08
energy_relaxation = 0.35
species_relaxation = 0.35
turbulence_relaxation = 0.35
chemistry_relaxation = 0.5
turbulent_prandtl = 0.85
turbulent_schmidt = 0.7
maximum_eddy_viscosity_ratio = 5000.0
maximum_iterations = 4000
tolerance = 5.0e-3
species_tolerance = 1.0e-5
energy_tolerance = 1.0e-2
turbulence_tolerance = 1.0e-4
density_tolerance = 1.0e-4
continuity_tolerance = 1.0e-6
log_interval = 200

{ch4_species_block(diffusivity=4.0e-5, include_co=False)}

{rxn_block.strip()}

[boundary.main_inlet]
velocity = fixedValue 65.0 0.0
pressure = zeroGradient
temperature = fixedValue 600.0
mass_fractions = fixedValue {yf_m8:.10f} {yo_m8:.10f} 0.0 0.0 {yn_m8:.10f}
k = fixedValue {k_main:.6f}
{scale_name} = fixedValue {scale_main:.6f}

[boundary.pilot_inlet]
velocity = fixedValue 130.0 0.0
pressure = zeroGradient
temperature = fixedValue 2000.0
mass_fractions = fixedValue 0.0 {yo_p8:.10f} {yco2_m8:.10f} {yh2o_m8:.10f} {yn_p8:.10f}
k = fixedValue {k_pilot:.6f}
{scale_name} = fixedValue {scale_pilot:.6f}

[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 101325.0
temperature = zeroGradient
mass_fractions = zeroGradient
k = zeroGradient
{scale_name} = zeroGradient

[boundary.bottom_wall]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
k = zeroGradient
{scale_name} = zeroGradient

[boundary.top_wall]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
k = zeroGradient
{scale_name} = zeroGradient
""")

    # 5b. 2D Planar turbulent non-premixed CH4-air co-flow jet diffusion flame (EDM vs EDC)
    k_fuel = 1.5 * (0.08 * 24.0) ** 2
    eps_fuel = (0.09 ** 0.75) * (k_fuel ** 1.5) / 0.004
    k_air = 1.5 * (0.05 * 12.0) ** 2
    eps_air = (0.09 ** 0.75) * (k_air ** 1.5) / 0.012

    jet_variants = [
        ("keps_edm", "edm", "reactions = CH4_jet", """
[reaction.CH4_jet]
reactants = CH4:1 O2:2
products = CO2:1 H2O:2
edm_A = 4.0
edm_B = 0.0
"""),
        ("keps_edc", "edc", "reactions = CH4_jet", """
[reaction.CH4_jet]
reactants = CH4:1 O2:2
products = CO2:1 H2O:2
orders = CH4:1.0 O2:1.0
A = 2.0e9
b = 0.0
Ea = 65000.0
"""),
    ]
    for vname, chem, rxn_key, rxn_block in jet_variants:
        write_case(f"reacting_turbulent_jet/{vname}/case.in", f"""
physics = flow
flow_model = compressible
material_model = ideal_gas_mixture
species_model = transport
flow_coupling = compressible
turbulence_model = k_epsilon
chemistry_model = {chem}
{rxn_key}
mesh = ../mesh/turbulent_jet.msh
output = results/jet_{vname}.plt

time_scheme = steady
gradient = least_squares
gradient_limiter = barth_jespersen
viscous_dissipation = false

species = CH4 O2 CO2 H2O N2
diffusion_model = constant
enthalpy_reference_temperature = 298.15
initial_mass_fractions = 0.0 0.233 0.0 0.0 0.767
initial_velocity = 14.0 0.0
initial_pressure = 101325.0
initial_temperature = 300.0
initial_k = 1.0
initial_epsilon = 100.0

ignition_box = 0.0 0.0 0.25 0.025
ignition_temperature = 1900.0
ignition_mass_fractions = 0.0 0.05 0.12 0.10 0.73

velocity_relaxation = 0.3
pressure_relaxation = 0.05
energy_relaxation = 0.3
species_relaxation = 0.3
turbulence_relaxation = 0.3
chemistry_relaxation = 0.4
turbulent_prandtl = 0.85
turbulent_schmidt = 0.7
maximum_eddy_viscosity_ratio = 5000.0
maximum_iterations = 5000
tolerance = 5.0e-3
species_tolerance = 1.0e-5
energy_tolerance = 1.0e-2
turbulence_tolerance = 1.0e-4
density_tolerance = 1.0e-4
continuity_tolerance = 1.0e-6
log_interval = 200

{ch4_species_block(diffusivity=4.0e-5, include_co=False)}

{rxn_block.strip()}

[boundary.fuel_inlet]
velocity = fixedValue 24.0 0.0
pressure = zeroGradient
temperature = fixedValue 300.0
mass_fractions = fixedValue 0.25 0.0 0.0 0.0 0.75
k = fixedValue {k_fuel:.6f}
epsilon = fixedValue {eps_fuel:.6f}

[boundary.air_inlet]
velocity = fixedValue 12.0 0.0
pressure = zeroGradient
temperature = fixedValue 300.0
mass_fractions = fixedValue 0.0 0.233 0.0 0.0 0.767
k = fixedValue {k_air:.6f}
epsilon = fixedValue {eps_air:.6f}

[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 101325.0
temperature = zeroGradient
mass_fractions = zeroGradient
k = zeroGradient
epsilon = zeroGradient

[boundary.symmetry]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
k = zeroGradient
epsilon = zeroGradient

[boundary.wall]
velocity = slip
pressure = zeroGradient
temperature = adiabatic
mass_fractions = zeroGradient
k = zeroGradient
epsilon = zeroGradient
""")
    print("Generated all 15 reacting-flow case configurations.")


if __name__ == "__main__":
    main()
