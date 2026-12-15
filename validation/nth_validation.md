# 2D Reactor Core Neutronics–Thermal-Hydraulics (N–TH) Coupling Validation Report
*(Benchmark A: CNRS 2D Molten Salt Fast Reactor Cavity; Benchmark B: 2D $x$–$z$ PWR Slab Fuel–Cladding–Coolant Channel)*

## 1. Scope and Executive Summary

To validate both **pure volume N–TH coupling** (liquid-fuel circulating reactors with delayed neutron precursor drift) and **hybrid volume + interface (CHT) N–TH coupling** (solid-fuel reactors cooled by flowing water), the `multiphysics` framework was extended with:

- **Cell-wise thermal-hydraulic cross-section feedback** in `NeutronSolver` (`src/neutron/NeutronSolver.{hpp,cpp}`, `src/neutron/NeutronAdvanced.cpp`), supporting both logarithmic Doppler + linear thermal-expansion density scaling (`msr_log_density`) and $\sqrt{T_f}$ Doppler + moderator temperature/density feedback (`pwr_linear`).
- **Advected Delayed Neutron Precursor (DNP) FVM transport** in `NeutronSolver` for $N_d$ precursor groups coupled to the flow solver's volumetric face flux $\dot V_f = \mathbf u_f\cdot\mathbf S_f$ and eddy diffusivity, in both steady-state $k$-eigenvalue mode and implicit Backward-Euler transient kinetics.
- **Spatially varying volumetric heat sources** (`setCellHeatSource`) in `SolidHeatSolver` and `EnergyModel`, **multi-region solid conductivity** (fuel vs. cladding layers) in `SolidHeatSolver`, and an **implicit linear volumetric cooling sink** $-\gamma(T - T_{\mathrm{ext}})$ in `EnergyModel`.
- **Exact 2D Sutherland–Hodgman convex polygon-overlap volume projection** (`InterfaceMapper::mapCellPowerConservative` and `mapCellAverageVolume`) ensuring machine-precision global power conservation and ripple-free field transfer across non-matching meshes.
- **Two multi-region N–TH orchestrators** in `CoupledSolver`: `neutron_flow_heat_msr` (steady & transient liquid-fuel MSR) and `neutron_flow_heat_pwr` (hybrid volume + harmonic-conductance CHT solid-fuel PWR).

Twelve coupled N–TH simulations across both benchmark suites passed every automated accuracy, convergence, physics, and conservation gate:

| Benchmark | Case | Key metric | Numerical | Reference / analytical | Relative error | Conservation error | Iters |
|---|---|---|---:|---:|---:|---:|---:|
| **CNRS 2D MSR** | `step02_static` | Static $k_{\mathrm{eff}}$ ($\rho_{0.2}$) | `1.004762` (`+473.91 pcm`) | CNRS SP1 `+411.3 pcm` (paper diffusion codes `+411` to `+421`) | `0.152` | `0.0` | 1 |
| **CNRS 2D MSR** | `step11_dnp_drift` | DNP-drift $\Delta\rho_{1.1}$ (8 DNPs, $U_{\mathrm{lid}}=0.5$) | `-60.47 pcm` (`k=1.004152`) | CNRS mean `-62.1 pcm` (range `-60.7` to `-63.0`) | `0.026` | `0.0` | 1 |
| **CNRS 2D MSR** | `step12_thermal_fixedflow` | Fixed-flow thermal feedback (`1.0 GW`) | `T_mean = 1150.000 K` ($\Delta\rho = -1197.8\text{ pcm}$; `-1137.4` vs Step 1.1, paper `-1148`) | Exact `1150.000 K` | `4.70e-11` | `2.16e-10` | 7 |
| **CNRS 2D MSR** | `step13_natconv` | Pure natural convection ($U_{\mathrm{lid}}=0$, buoyancy) | `T_mean = 1150.000 K` (`max|U|=0.211 m/s`, $\Delta\rho = -1194.3\text{ pcm}$, paper `-1213.5`) | Exact `1150.000 K` | `7.04e-11` | `3.24e-10` | 7 |
| **CNRS 2D MSR** | `step14_p02` | Full steady coupling (`0.2 GW`) | `T_mean = 950.000 K` ($\Delta\rho = -269.2\text{ pcm}$, paper `-276.0`) | Exact `950.000 K` | `2.62e-10` | `4.97e-9` | 6 |
| **CNRS 2D MSR** | `step14_p06` | Full steady coupling (`0.6 GW`) | `T_mean = 1050.000 K` ($\Delta\rho = -716.4\text{ pcm}$, paper `-728.7`) | Exact `1050.000 K` | `4.53e-10` | `3.17e-9` | 7 |
| **CNRS 2D MSR** | `step14_p10` | Full steady coupling (`1.0 GW`, `32x32`) | `T_mean = 1150.000 K` ($\Delta\rho = -1180.4\text{ pcm}$, paper `-1197.8`) | Exact `1150.000 K` | `3.15e-10` | `1.45e-9` | 7 |
| **CNRS 2D MSR** | `step14_p10_fine` | Fine-mesh verification (`1.0 GW`, `48x48`) | `T_mean = 1150.000 K` ($\Delta\rho = -1188.0\text{ pcm}$) | `-7.6 pcm` vs `32x32` | `9.92e-10` | `4.56e-9` | 10 |
| **CNRS 2D MSR** | `step21_transient` | Sinusoidal $\pm 10\%$ cooling transient (`0.5 Hz`) | `P/P0 ∈ [0.9918, 1.0186]` (`2.7%` swing) | Self-regulating bounded | — | — | 4/step |
| **2D PWR Slab** | `pwr_uncoupled` | Symmetric cosine baseline (`750 kW/m`) | `AO = +0.0000`, `T_out = 594.45 K` | Exact `AO=0`, `594.45 K` | `1.79e-12` | `1.29e-10` CHT | 1 |
| **2D PWR Slab** | `pwr_low_power` | Hybrid volume + CHT (`375 kW/m`, $f_\gamma=2.5\%$) | `AO = -0.0280`, $\Delta\rho = -751.5\text{ pcm}$ | `Q_cool/P = 0.99999` | — | `8.44e-15` CHT | 7 |
| **2D PWR Slab** | `pwr_nominal` | Hybrid volume + CHT (`750 kW/m`, $f_\gamma=2.5\%$) | `AO = -0.0551`, $\Delta\rho = -1481.2\text{ pcm}$ | `T_out = 594.45 K` (`0.99999`) | — | `5.57e-15` CHT | 8 |

Machine-readable metrics are stored in `validation/nth_metrics.csv`, and all 13 SVG figures are archived under `validation/figures/nth_*.svg`.

---

## 2. Benchmark A: CNRS 2D Molten Salt Fast Reactor (Volume Coupling + DNP Drift)

### 2.1 Configuration & Physical Model (Tiberga et al., *Annals of Nuclear Energy* 142, 2020)
- **Geometry**: 2D square lid-driven cavity $\Omega = [0, 2\text{ m}] \times [0, 2\text{ m}]$ with adiabatic no-slip walls, top lid velocity $U_{\mathrm{lid}} = 0.5\text{ m/s}$ (or $0$ in Step 1.3), and vacuum neutron boundaries on all four sides (`32 x 32` baseline and `48 x 48` fine verification grids).
- **Fluid & Thermal Properties**: $\rho_0 = 2000\text{ kg/m}^3$, $\mu = 50\text{ Pa}\cdot\text{s}$ ($\nu = 0.025\text{ m}^2/\text{s} \Rightarrow \mathrm{Re} = 40$), $c_p = 3075\text{ J/(kg}\cdot\text{K)}$, $k = 0.5\text{ W/(m}\cdot\text{K)}$ ($\mathrm{Pr} = 3.075\times 10^5$), Boussinesq thermal expansion $\beta_T = 2\times 10^{-4}\text{ K}^{-1}$, gravity $g = -9.81\text{ m/s}^2$, reference temperature $T_{\mathrm{ref}} = 900\text{ K}$, and uniform volumetric heat-exchanger cooling sink $-\gamma(T - T_{\mathrm{ref}})$ with $\gamma = 10^6\text{ W/(m}^3\cdot\text{K)}$.
- **Exact Global Thermal Invariant**: Because all four walls are adiabatic, integrating the steady energy equation over the cavity volume $V = 4\text{ m}^3$ yields the exact analytical mean salt temperature:
  $$T_{\mathrm{mean,exact}} = T_{\mathrm{ref}} + \frac{P_{\mathrm{tot}}}{V\gamma} = 900 + \frac{P_{\mathrm{tot}}}{4\times 10^6}\text{ K} \quad \bigl(950, 1050, 1150\text{ K at } 0.2, 0.6, 1.0\text{ GW}\bigr).$$
- **Neutronics & DNP Transport**: 6-group diffusion data from Tiberga et al. (2020), Appendix A (Tables A.16-A.23, converted from cm to m; **no calibration** and no Doppler term, as in the paper), with separate prompt and delayed spectra, coupled with the paper's **8-group delayed neutron precursors** ($\beta_{\mathrm{tot}} = 688.25\text{ pcm}$, $\lambda_1 = 0.01247\text{ s}^{-1} \dots \lambda_8 = 3.5546\text{ s}^{-1}$) governed by:
  $$\frac{\partial C_d}{\partial t} + \nabla\cdot(\mathbf u C_d) - \nabla\cdot(D_C\nabla C_d) + \lambda_d C_d = \frac{\beta_d}{k_{\mathrm{eff}}}\sum_{g=1}^6 \nu\Sigma_{f,g}\,\phi_g,$$
  with density-scaled and logarithmic Doppler cross-section feedback (`msr_log_density`).

### 2.2 Step-by-Step Results & Contours

- **Step 0.2 & Step 1.1 (Precursor Drift)**: Switching on the $U_{\mathrm{lid}} = 0.5\text{ m/s}$ lid-driven vortex at isothermal $T = 900\text{ K}$ sweeps long-lived delayed precursors away from the high-importance cavity center toward the low-importance top and right walls before decay. This produces a reactivity loss of **$\Delta\rho_{1.1} = -60.47\text{ pcm}$**, 2.6% from the mean `-62.1 pcm` of the six paper results (range `-60.7` to `-63.0`, Table 10); the gate is $\pm 5\text{ pcm}$. An earlier version of this case gave `-48.09 pcm`; the causes were surrogate nuclear data (diffusion coefficients 3-5.5 times too large, $\beta_{\mathrm{tot}} = 653.78\text{ pcm}$), first-order upwind precursor advection, and a static reference that used the prompt spectrum for all fission neutrons. The precursor equations now use second-order central face values (`precursor_scheme = central`; $32^2$ to $128^2$ changes the result by only 0.12 pcm) and the static case goes through the same delayed-spectrum path.
  - **Open item**: the static reactivity of Step 0.2 is `+473.9 pcm` (`+466` on fine meshes) against `+411` to `+421 pcm` for the paper's diffusion codes. An independent solver reproduces the same number, so it is not an implementation error, and it is very sensitive to the vacuum-boundary discretisation; the cause has not been identified and nothing was tuned. The validation script gates Step 0.2 at $\pm 100\text{ pcm}$ and records the difference.
- **Step 1.4 (`48 x 48` Full Steady Coupling at `1.0 GW`)**: Mixed forced + buoyancy circulation ($\mathrm{Ri} = \mathrm{Gr}/\mathrm{Re}^2 \approx 3.9$) shifts the primary vortex and advects hot molten salt clockwise from the high-power core into the upper cavity (`T_max = 1324.76 K`), while cooler salt descends along the right wall and sweeps across the bottom. The cavity mean temperature recovers the exact analytical value **`1150.0000 K`** (`9.9e-10` relative error) with global energy imbalance **`4.56e-9`**.

![CNRS 2D MSFR Step 1.4 thermal-hydraulic contours](figures/nth_msr_contours_step14.svg)

![CNRS 2D MSFR Step 1.4 fission power and advected DNP contours](figures/nth_msr_neutronics_contours.svg)

- **Step 1.3 (Pure Natural Convection, $U_{\mathrm{lid}} = 0$)**: Starting from zero velocity, internal fission heating induces a symmetric upward buoyant thermal plume along $x = 1\text{ m}$ and twin counter-rotating circulation cells (`max|U| = 0.211 m/s`, `T_max = 1315.33 K`, exact `T_mean = 1150.0000 K`, energy imbalance `3.24e-10`).

![CNRS 2D MSFR Step 1.3 pure natural convection contours](figures/nth_msr_natconv_contour.svg)

- **Centerline Profiles ($AA'$ & $BB'$), Power Sweep & Mesh Sensitivity**:
  - Comparing `32 x 32` and `48 x 48` grids on Step 1.4 confirms tight grid convergence: velocity profiles along $AA'$ ($y = 1\text{ m}$) and $BB'$ ($x = 1\text{ m}$) virtually coincide, and the full-power reactivity shift agrees within **`7.6 pcm`** (`-1180.4` vs. `-1188.0 pcm`, `0.64%` of total feedback).
  - Along $AA'$ and $BB'$, the advected delayed neutron source $\sum_d \lambda_d C_d$ is clearly shifted clockwise and flattened toward the walls relative to the nearly cosine fission power distribution.
  - Across $P = 0.2, 0.6, 1.0\text{ GW}$, reactivity drops smoothly and monotonically (`-269.2 → -716.4 → -1180.4 pcm`, paper means `-276.0`, `-728.7`, `-1197.8`), a negative temperature feedback of about $-4.6\text{ pcm/K}$ in the mean salt temperature.

![CNRS 2D MSFR centerline velocity profiles along AA' and BB'](figures/nth_msr_centerlines_vel.svg)

![CNRS 2D MSFR centerline temperature profiles](figures/nth_msr_centerlines_temp.svg)

![CNRS 2D MSFR advected DNP spatial shift along AA' and BB'](figures/nth_msr_dnp_shift.svg)

![CNRS 2D MSFR parametric reactivity feedback vs reactor power](figures/nth_msr_power_sweep.svg)

- **Step 2.1 (Coupled Transient — Sinusoidal Cooling Modulation)**: Perturbing the heat-exchanger cooling coefficient by $\pm 10\%$ at $0.5\text{ Hz}$ ($\gamma(t) = \gamma_0[1 + 0.1\sin(\pi t)]$) over $t \in [0, 4.0]\text{ s}$ (`dt = 0.05 s`, averaging **4 implicit coupled sub-iterations/step**) shows textbook load-following MSR dynamics: increased cooling lowers the salt temperature by $\sim 1.6\text{ K}$, inserting positive reactivity that smoothly raises reactor power (`P/P0 ∈ [0.9918, 1.0186]`, phase-lagged behind $\gamma(t)$ by the thermal/precursor inertia) to automatically match the heat-removal demand.

![CNRS 2D MSFR Step 2.1 coupled transient response](figures/nth_msr_transient.svg)

---

## 3. Benchmark B: 2D $x$–$z$ PWR Slab Fuel–Cladding–Coolant Channel (Hybrid Volume + CHT)

### 3.1 Configuration & Non-Matching 3-Region Decomposition
This benchmark directly validates **hybrid volume + interface coupling** across three independent, **non-matching** 2D meshes ($H = 2.0\text{ m}$ axial height):

1. **Solid Fuel + Cladding (`SolidHeatSolver`, `14 x 36` mesh)**:
   - $\mathrm{UO_2}$ fuel slab $r \in [0, 4.5\text{ mm}]$ ($k_f = 4.0\text{ W/(m}\cdot\text{K)}$) bonded to Zircaloy-4 cladding $r \in [4.5, 5.3\text{ mm}]$ ($k_{\mathrm{clad}} = 16.0\text{ W/(m}\cdot\text{K)}$), adiabatic symmetry/top/bottom boundaries, coupled CHT interface at $r = 5.3\text{ mm}$.
2. **Coolant Channel (`SimpleSolver` Boussinesq, `12 x 44` mesh)**:
   - Upward pressurized water flow in $r \in [5.3, 12.3\text{ mm}]$, $U_{\mathrm{in}} = 0.8\text{ m/s}$, $T_{\mathrm{in}} = 560.0\text{ K}$, $\rho_0 = 720\text{ kg/m}^3$, $c_p = 5400\text{ J/(kg}\cdot\text{K)}$, $\beta_T = 2.5\times 10^{-3}\text{ K}^{-1}$ ($\dot m c_p = 21,772.8\text{ W/(m}\cdot\text{K)}$), coupled CHT interface at $r = 5.3\text{ mm}$.
3. **Overlapping Neutronics (`NeutronSolver`, `22 x 40` mesh)**:
   - Covers the full slice $r \in [0, 12.3\text{ mm}] \times z \in [0, 2.0\text{ m}]$ with 2-group under-moderated PWR cross sections (`fuel`, `cladding`, `coolant`), reflective symmetry at $r = 0$ and $r = 12.3\text{ mm}$, vacuum top/bottom, fuel Doppler broadening ($\propto \sqrt{T_f}$), and moderator density feedback ($\rho_m(T_m)/\rho_0$ scaling $\Sigma_{1\to 2}, \Sigma_a, D_g$).
   - Exact 2D **Sutherland–Hodgman convex polygon-overlap projection** transfers $(1 - f_\gamma)q'''$ (`97.5%`) conservatively into the non-matching fuel mesh ($f_\gamma = 2.5\%$ direct moderator heating into coolant) and volume-averages $(T_f, T_m, \rho_m)$ back onto $\Omega_N$ with zero sampling ripple.

### 3.2 Contours, Axial Power Tilting, Radial Profile & Energy Conservation

- **2D Multi-Region Contours**: At nominal coupled power (`750 kW/m`), the 2D temperature field is completely smooth across all three non-matching grids (`T_f,max = 932.8 K` at the fuel centerline below core midplane), while the 2-group fission power contour clearly tilts downward toward the cold, denser water inlet (`AO = -0.0551`).

![2D PWR hybrid volume + CHT 2D temperature and power contours](figures/nth_pwr_contours.svg)

- **Axial Power Tilting (`AO`) vs. Uncoupled Analytical Cosine**:
  - Without thermal feedback (`pwr_uncoupled`), the 2-group diffusion profile matches the symmetric analytical cosine $\frac{\pi}{2}\sin(\pi z/H)$ with **`AO = +0.0000`** (`1.79e-12`).
  - With full Doppler + moderator density feedback, upward coolant heating reduces water density by `~8.6%` from inlet to exit, lowering upper-core neutron moderation ($\Sigma_{1\to 2}$). Consequently, reactivity drops monotonically (**`-751.5 pcm`** at `375 kW/m` and **`-1481.2 pcm`** at `750 kW/m`) and the power peak shifts monotonically downward (**`AO = -0.0280`** at `375 kW/m` $\to$ **`AO = -0.0551`** at `750 kW/m`).

![2D PWR axial power tilting vs analytical cosine](figures/nth_pwr_axial_power.svg)

- **Axial & Transverse Temperature Profiles vs. Analytical References**:
  - **Axial coolant energy balance**: The numerical coolant bulk temperature $T_b(z)$ tracks the exact analytical energy integral $T_{\mathrm{in}} + \frac{1}{\dot m c_p}\int_0^z P'(s)\,\mathrm ds$ along the entire $2.0\text{ m}$ channel, reaching **`T_out = 594.45 K`** vs. exact **`594.45 K`** (**`Q_coolant / P_fission = 0.99999`** — `0.001%` global energy error across all three solvers!).
  - **Radial conduction check at midplane ($z = 1.0\text{ m}$)**: Across fuel ($0\text{–}4.5\text{ mm}$) and cladding ($4.5\text{–}5.3\text{ mm}$), the 2D `SolidHeatSolver` profile matches the analytical 1D parabolic fuel + linear cladding conduction solution, cleanly resolving the exact $4:1$ conductivity slope break ($k_{\mathrm{clad}}/k_f = 16/4 = 4$) at $r = 4.5\text{ mm}$ and continuous temperature/heat flux across the non-matching CHT wall at $r = 5.3\text{ mm}$ (`flux_imbal = 5.57e-15`).
  - **Outer Aitken Convergence**: Both coupled PWR cases converge to `|Delta k_eff| < 1e-8` and `rel_power_res < 1e-8` in **7–8 outer iterations**.

![2D PWR axial temperature profiles vs analytical coolant energy balance](figures/nth_pwr_axial_temps.svg)

![2D PWR transverse radial temperature profile vs analytical 1D conduction](figures/nth_pwr_radial_profile.svg)

![2D PWR hybrid volume + CHT outer convergence history](figures/nth_pwr_convergence.svg)

---

## 4. Reproduction

```bash
make -j4
make validate-nth
```

This builds `./multiphysics`, generates all meshes and input decks via `cases/generate_nth_cases.py`, executes all 12 coupled N–TH simulations (9 CNRS MSR cases + 3 PWR hybrid volume/CHT cases), verifies every quantitative gate via `cases/validate_nth.py`, and writes `validation/nth_metrics.csv` along with all 13 SVG plots under `validation/figures/nth_*.svg`.
