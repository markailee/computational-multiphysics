# Multi-species compressible flow and combustion models: verification and validation report

## 1. Scope and conclusion

This report documents the implementation, verification, and validation of the coupled **multi-species compressible flow** and **chemical reaction / combustion** extensions in the 2D unstructured finite-volume SIMPLE solver (`src/flow/`, `src/material/`), implementing the models in Sections 5.11.4 and 5.12 of `textbook/Chap5-2-SIMPLE-scheme-multiphase-multispecies.md`:

- compressible ideal-gas mixture thermodynamics with species formation enthalpies $h_{f,k}^0$, temperature-dependent specific heat $c_{p,k}(T)$, Wilke mixture viscosity, arithmetic/harmonic mixture conductivity, and exact Newton–Raphson temperature inversion $T(H, \mathbf{Y})$;
- conservative multi-species transport coupled to variable-density compressible SIMPLE (`flow_coupling = compressible`), including exact zero-sum Fick diffusion flux correction and turbulent diffusion $\mu_t / \mathrm{Sc}_t$;
- compressible multi-species energy transport supporting both **total enthalpy** (`energy_formulation = total_enthalpy`, Eq. 5.144) and **sensible enthalpy** (`energy_formulation = sensible_enthalpy`, Eq. 5.155) forms, with the exact conservative species enthalpy diffusion term $-\nabla \cdot \sum_k h_k \mathbf{j}_{k,\mathrm{eff}}$;
- variable-property RANS turbulence closures (standard $k$–$\varepsilon$ with wall functions and Menter SST-2003 $k$–$\omega$) accepting local cell density and molecular viscosity fields $\rho(\mathbf{x}, t)$, $\mu(\mathbf{x}, t)$;
- general multi-step chemical kinetics and turbulent combustion closures in `src/flow/ChemistryModel.*`: laminar Arrhenius / global / elementary reversible reactions with arbitrary reaction orders and third-body efficiencies (`finite_rate`), Eddy Dissipation Model (`edm`), combined Finite-Rate/Eddy-Dissipation (`finite_rate_edm`), Eddy Dissipation Concept (`edc`) and Partially Stirred Reactor (`pasr`) local fine-structure reactors, Patankar positivity-preserving linearization with product overshoot guards, and adaptive RK2 midpoint operator-split ODE integration (`chemistry_ode = true`).

All **17 validation runs across 10 benchmark cases passed** every automated convergence, accuracy, conservation, boundedness, and composition-closure gate (`validation/reacting_metrics.csv`):

| Case | Validation family | Conv. | Iterations | Primary metric | Secondary metric | Max cell imbalance | $\max|\sum Y_k - 1|$ | $T_{\min}$–$T_{\max}$ (K) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `ms_nozzle` | Compressible multispecies | 1 | 2,185 | $p$ rel. $L_2 = 1.08\%$ | $T$ rel. $L_2 = 0.0598\%$ | `8.88e-16` | `0.0` | 265.4–300.0 |
| `enthalpy_diffusion` | Compressible multispecies | 1 | 1,494 | $T$ rel. $L_2 = 4.14\times 10^{-5}$ | $Y_A$ rel. $L_2 = 7.72\times 10^{-5}$ | `0.00e+00` | `0.0` | 302.5–594.6 |
| `reversible_coarse` | Elementary kinetics | 1 | 120 | $|Y_A - Y_A^{\mathrm{ex}}| = 5.57\times 10^{-5}$ | — | `8.88e-19` | `0.0` | 1000.0–1000.0 |
| `reversible_medium` | Elementary kinetics | 1 | 240 | $|Y_A - Y_A^{\mathrm{ex}}| = 2.94\times 10^{-6}$ | BDF2 order `4.25` | `3.55e-18` | `0.0` | 1000.0–1000.0 |
| `reversible_fine` | Elementary kinetics | 1 | 479 | $|Y_A - Y_A^{\mathrm{ex}}| = 9.61\times 10^{-7}$ | BDF2 order `1.61` | `8.53e-18` | `0.0` | 1000.0–1000.0 |
| `ignition_wd1_total` | Auto-ignition (1-step) | 1 | 783 | $\max|\Delta T|/T_{\mathrm{ODE}} = 2.23\times 10^{-5}$ | Total vs. Sensible `1.28e-7` | `2.00e-12` | `0.0` | 1153.0–3631.1 |
| `ignition_wd1_sensible` | Auto-ignition (1-step) | 1 | 730 | Total vs. Sensible `1.28e-7` | $T_{\mathrm{final}} = 3631.09\ \mathrm{K}$ | `4.90e-13` | `0.0` | 1153.0–3631.1 |
| `ignition_wd2` | Auto-ignition (2-step rev.) | 1 | 1,191 | $\max|\Delta T|/T_{\mathrm{ODE}} = 5.85\times 10^{-5}$ | Carbon rel. err `1.45e-7` | `2.17e-12` | `0.0` | 1151.4–3313.6 |
| `burke_schumann` | Laminar diffusion flame | 1 | 349 | $Z$ rel. $L_2 = 0.816\%$ | $\Delta T$ rel. $L_2 = 1.172\%$ | `1.48e-17` | `0.0` | 300.0–303.9 |
| `ch4_laminar_flame` | Laminar diffusion flame | 1 | 1,541 | $T_{\max} = 1603.7\ \mathrm{K}$ | $U_{\max} = 0.6824\ \mathrm{m/s}$ | `5.68e-18` | `0.0` | 500.0–1603.7 |
| `premixed_1d` | Laminar premixed flame | 1 | 1,486 | $T_b$ rel. err $= 1.04\%$ | $U_b/U_u = 4.360$ | `5.42e-20` | `0.0` | 444.6–1744.1 |
| `moreau_cold` | Turbulent premixed comb. | 1 | 888 | $T_{\max} = 2000.0\ \mathrm{K}$ | $U_{\max} = 132.40\ \mathrm{m/s}$ | `5.55e-17` | `0.0` | 599.9–2000.0 |
| `moreau_keps_edm` | Turbulent premixed comb. | 1 | 698 | $T_{\max} = 2140.2\ \mathrm{K}$ | $U_{\max} = 157.84\ \mathrm{m/s}$ | `8.33e-17` | `0.0` | 599.0–2140.2 |
| `moreau_sst_edm` | Turbulent premixed comb. | 1 | 469 | $T_{\max} = 2070.5\ \mathrm{K}$ | $U_{\max} = 151.55\ \mathrm{m/s}$ | `6.94e-17` | `0.0` | 599.0–2070.5 |
| `moreau_keps_fred` | Turbulent premixed comb. | 1 | 743 | $T_{\max} = 2109.7\ \mathrm{K}$ | $U_{\max} = 145.84\ \mathrm{m/s}$ | `1.53e-16` | `0.0` | 599.3–2109.7 |
| `turbulent_jet_keps_edm` | Turbulent diffusion flame | 1 | 4,192 | $T_{\max} = 1690.2\ \mathrm{K}$ | $U_{\max} = 41.60\ \mathrm{m/s}$ | `9.37e-17` | `0.0` | 300.0–1690.2 |
| `turbulent_jet_keps_edc` | Turbulent diffusion flame | 1 | 4,211 | $T_{\max} = 1933.7\ \mathrm{K}$ | $U_{\max} = 43.15\ \mathrm{m/s}$ | `5.20e-17` | `0.0` | 300.0–1933.7 |

All existing regression suites (`make validate-multispecies` — 10 runs, `cases/validate_thermal_compressible.py --run` — 8 runs) were also re-verified with zero regression.

---

## 2. Implemented mathematical and numerical formulation

### 2.1 Compressible ideal-gas mixture thermodynamics (`src/material/IdealGasMixture.*`)

The mixture equation of state and specific gas constant are

$$
\rho = \frac{p}{R_{\mathrm{mix}} T},
\qquad
R_{\mathrm{mix}} = R_u \sum_{k=1}^N \frac{Y_k}{M_k},
\qquad
M_{\mathrm{mix}} = \left(\sum_{k=1}^N \frac{Y_k}{M_k}\right)^{-1}.
$$

Each species carries formation enthalpy $h_{f,k}^0$ at reference temperature $T_{\mathrm{ref}}$ (default `298.15 K` when any species defines `formation_enthalpy`, else `0 K`), baseline specific heat $c_{p,k}^0$, and optional linear slope $c_{p,k}'$:

$$
c_{p,k}(T) = c_{p,k}^0 + c_{p,k}'(T - T_{\mathrm{ref}}),
\qquad
h_{s,k}(T) = \int_{T_{\mathrm{ref}}}^T c_{p,k}(T')\,\mathrm{d}T',
\qquad
h_k(T) = h_{f,k}^0 + h_{s,k}(T).
$$

Mixture total enthalpy $H = \sum_k Y_k h_k(T) + \frac{1}{2}|\mathbf{u}|^2$ (or sensible enthalpy $H_s = \sum_k Y_k h_{s,k}(T) + \frac{1}{2}|\mathbf{u}|^2$) is inverted for static temperature $T$ via Newton–Raphson iteration using $\partial h / \partial T = c_{p,\mathrm{mix}}(T) = \sum_k Y_k c_{p,k}(T)$. Mixture viscosity uses the Wilke rule and thermal conductivity uses the arithmetic–harmonic average of pure-component conductivities.

### 2.2 Coupled species and energy transport (`src/flow/MultiSpeciesModel.*`, `EnergyModel.*`)

For the first $N-1$ species, the coupled finite-volume transport equation is

$$
\frac{\partial(\rho Y_k)}{\partial t} + \nabla\cdot(\rho\mathbf{u} Y_k)
= -\nabla\cdot\mathbf{j}_{k,\mathrm{eff}} + \dot\omega_k,
\qquad
Y_N = 1 - \sum_{k=1}^{N-1} Y_k,
$$

with zero-sum conservative diffusive face fluxes $J_{k,f} = \mathbf{j}_{k,\mathrm{eff}}\cdot\mathbf{A}_f$ combining molecular and turbulent diffusion ($\Gamma_{k,\mathrm{eff}} = \rho D_{k,\mathrm{mix}} + \mu_t/\mathrm{Sc}_t$) plus the Fick correction velocity so $\sum_{k=1}^N J_{k,f} = 0$ identically on every face.

The energy equation supports both textbook formulations:

- **Total enthalpy form** (`energy_formulation = total_enthalpy`, default, Eq. 5.144): chemical enthalpy $h_{f,k}^0$ is carried inside $H = \sum_k Y_k h_k(T) + \frac{1}{2}|\mathbf{u}|^2$, so no explicit $S_{\mathrm{chem}}$ source appears (preventing double counting of chemical heat release), while the species enthalpy diffusion flux is assembled conservatively on every face:

$$
\frac{\partial(\rho H)}{\partial t} + \nabla\cdot(\rho\mathbf{u} H)
= \frac{\partial p}{\partial t}
+ \nabla\cdot\left(\Gamma_{H,\mathrm{eff}}\nabla H\right)
- \nabla\cdot\sum_{k=1}^N h_k(T)\left(\mathbf{j}_{k,\mathrm{eff}} + \Gamma_{H,\mathrm{eff}}\nabla Y_k\right)
+ \nabla\cdot(\boldsymbol{\tau}\cdot\mathbf{u}) + \rho\mathbf{g}\cdot\mathbf{u}.
$$

- **Sensible enthalpy form** (`energy_formulation = sensible_enthalpy`, Eq. 5.155): uses $h_{s,k}(T)$ in $H_s$ and the diffusion flux, and adds the explicit chemical heat-release rate $S_{\mathrm{chem}} = -\sum_k h_{f,k}^0 \dot\omega_k$.

### 2.3 Variable-property turbulence and chemical reaction models (`src/flow/TurbulenceModel.*`, `ChemistryModel.*`)

Both `k_epsilon` and `sst` accept cell-wise $(\rho, \rho^n, \rho^{n-1}, \mu)$ fields at every SIMPLE outer iteration via `TurbulenceModel::setProperties(...)`, and expose local dissipation rate $\varepsilon$ and turbulent mixing frequency $\omega_{\mathrm{mix}} = \varepsilon/k$ (for $k$–$\varepsilon$) or $\beta^*\omega$ (for SST).

`ChemistryModel` implements five reaction/combustion closures:

1. **Finite-rate Arrhenius / multi-step elementary & reversible (`finite_rate`)**: supports arbitrary stoichiometric coefficients $\nu'_{kj}, \nu''_{kj}$, arbitrary non-stoichiometric reaction orders (`orders`), reversible reactions (`Ar, br, Ear`), and third-body efficiencies (`third_body`, `efficiencies`), verifying exact stoichiometric mass conservation $\sum_k (\nu''_{kj}-\nu'_{kj}) M_k = 0$ at startup.
2. **Eddy Dissipation Model (`edm`, Eq. 5.157)**: $\mathcal{R}_r = A \rho \omega_{\mathrm{mix}} \min\left(\min_{\mathcal{R}} \frac{Y_{\mathcal{R}}}{\nu'_{\mathcal{R},r} M_{\mathcal{R}}},\, B \frac{\sum_{\mathcal{P}} Y_{\mathcal{P}}}{\sum_{\mathcal{P}} \nu''_{\mathcal{P},r} M_{\mathcal{P}}}\right)$ (with the product term active when $B > 0$).
3. **Combined Finite-Rate / Eddy-Dissipation (`finite_rate_edm`)**: takes the local minimum of Arrhenius and EDM rates so cold premixed reactants cannot burn unphysically prior to thermal ignition while hot turbulent zones remain mixing-limited.
4. **Eddy Dissipation Concept (`edc`, Eqs. 5.159–5.160)** and **Partially Stirred Reactor (`pasr`, Eq. 5.161)**: integrates each cell's fine-structure reactor over $\tau^*$ using an adaptive second-order RK2 midpoint integrator under constant-pressure adiabatic enthalpy conservation, then evaluates $\dot\omega_k = \rho \kappa (Y_k^* - Y_k)/\tau^*$.
5. **Linearization and stiff ODE splitting**: steady/moderate-stiffness cases linearize $\dot\omega_k$ via Patankar positivity-preserving source splitting ($S_k^+ \ge 0$, $d_k = \max(\dot\omega_k^-/Y_k, -\partial\dot\omega_k/\partial Y_k) \ge 0$) with a fixed-point-preserving product overshoot guard ($\dot\omega_k^+/0.1$) for fast chemistry ($Da \gg 1$). Stiff transient auto-ignition uses `chemistry_ode = true` (operator-split adaptive RK2 midpoint reactor at constant volume or constant pressure).

### 2.4 Reproduction

From the project root in WSL:

```bash
make -j4
make validate-reacting
```

`make validate-reacting` executes `python3 cases/validate_reacting.py --run`, regenerating all 10 meshes, 17 case configurations, running `./multiphysics` on every case, comparing against independent analytical/ODE/BVP references, and writing `validation/reacting_metrics.csv` and all 13 SVG figures under `validation/figures/reacting_*.svg`.

---

## 3. Multi-species compressible flow verification

### 3.1 He–O₂–N₂ compressible subsonic converging nozzle (`ms_nozzle`)

An inviscid converging duct ($0 \le x \le 4\ \mathrm{m}$, $h(x) = 0.2 - 0.025x\ \mathrm{m}$, area ratio 2:1, $60\times 6$ grid) carries a ternary ideal-gas mixture ($Y_{\mathrm{He}} = 0.05$, $Y_{\mathrm{O}_2} = 0.22$, $Y_{\mathrm{N}_2} = 0.73$). The helium fraction raises the mixture gas constant to $R_{\mathrm{mix}} = 377.694\ \mathrm{J/(kg\cdot K)}$, $c_{p,\mathrm{mix}} = 1220.810\ \mathrm{J/(kg\cdot K)}$, and $\gamma_{\mathrm{mix}} = 1.4480$ (distinct from pure air's 1.40). With inlet $U_{\mathrm{in}} = 120\ \mathrm{m/s}$, $T_{\mathrm{in}} = 300\ \mathrm{K}$, $p_{\mathrm{in}} = 100\ \mathrm{kPa}$, the flow accelerates smoothly from $M = 0.297$ to $M = 0.825$.

Compared against the exact quasi-1D isentropic solution for this ternary mixture:

- Static pressure relative $L_2$ error: **`1.083%`**
- Static temperature relative $L_2$ error: **`0.0598%`**
- Maximum cell mass imbalance: `8.88e-16`, composition error: `0.0` (mass fractions remain constant to machine precision throughout the acceleration).

![Multi-species compressible subsonic nozzle profiles](figures/reacting_ms_nozzle_profiles.svg)

### 3.2 Species enthalpy diffusion verification (`enthalpy_diffusion`)

To directly verify the multi-species enthalpy diffusion term $-\nabla\cdot\sum_k h_k \mathbf{j}_k$ in the compressible energy equation, a 1D zero-flow binary mixture ($0 \le x \le 0.1\ \mathrm{m}$, $40\times 2$ grid) counter-diffuses species A ($c_{p,A} = 2000\ \mathrm{J/(kg\cdot K)}$) and species B ($c_{p,B} = 1000\ \mathrm{J/(kg\cdot K)}$) with equal molar mass $0.028\ \mathrm{kg/mol}$, $D = 5\times 10^{-5}\ \mathrm{m^2/s}$, and $\lambda = 0.04\ \mathrm{W/(m\cdot K)}$ between $(T=300\ \mathrm{K}, Y_A=0.9)$ at $x=0$ and $(T=600\ \mathrm{K}, Y_A=0.1)$ at $x=L$.

Even with zero bulk velocity ($\mathbf{u} = \mathbf{0}$), the unequal specific heats produce a net diffusive enthalpy flux $(c_{p,A} - c_{p,B}) T j_A$ that strongly bows the temperature profile downward relative to linear pure conduction:

- At the midpoint $x = 0.05\ \mathrm{m}$: pure conduction gives `450.00 K`, the coupled 1D BVP reference gives **`420.65 K`** (a `-29.35 K` enthalpy-diffusion shift), and the FVM solver gives **`420.65 K`**.
- Full-profile relative $L_2$ error: **`4.14e-5`** for temperature and **`7.72e-5`** for $Y_A(x)$ (capturing the variable-density $\rho(T) \propto 1/T$ curvature as well).

![Species enthalpy diffusion temperature and mass fraction profiles](figures/reacting_enthalpy_diff_profiles.svg)

---

## 4. Laminar chemical kinetics and auto-ignition verification

### 4.1 Elementary reversible reaction $A \rightleftharpoons B$ (`reversible_*`)

An isothermal closed batch reactor at $T = 1000\ \mathrm{K}$ solves the reversible elementary reaction $A \rightleftharpoons B$ with $A_f = 500\ \mathrm{s}^{-1}$, $A_r = 125\ \mathrm{s}^{-1}$, $E_{a,f} = E_{a,r} = 20\ \mathrm{kJ/mol}$ ($K_{\mathrm{eq}} = 4.0$, exact equilibrium $Y_{A,\mathrm{eq}} = 0.2$) using BDF2 time integration from $Y_A(0) = 0.9$ to $t = 0.04\ \mathrm{s}$:

| Refinement level | $\Delta t$ (s) | Steps | Total outer iters | $|Y_A(0.04) - Y_{A,\mathrm{exact}}|$ | Observed order |
|---|---:|---:|---:|---:|---:|
| Coarse | `0.004` | 10 | 120 | `5.5697e-5` | — |
| Medium | `0.002` | 20 | 240 | `2.9372e-6` | `4.25` |
| Fine | `0.001` | 40 | 479 | `9.6087e-7` | `1.61` |

The numerical trajectory relaxes monotonically to the exact equilibrium $Y_{A,\mathrm{eq}} = 0.2$ with sub-ppm accuracy (`9.61e-7`) on the fine step size.

![Reversible elementary reaction A <-> B equilibrium and BDF2 convergence](figures/reacting_reversible_convergence.svg)

### 4.2 Stoichiometric CH₄–air constant-volume auto-ignition (`ignition_wd1_*`, `ignition_wd2`)

A closed adiabatic stoichiometric CH₄–air reactor ($T_0 = 1150\ \mathrm{K}$, $p_0 = 101325\ \mathrm{Pa}$, $\Delta t = 10^{-4}\ \mathrm{s}$) tests stiff thermal runaway with two mechanisms based on Westbrook & Dryer (1981):

1. **1-step global CH₄ oxidation (`ignition_wd1_total` vs. `ignition_wd1_sensible`)**: $\mathrm{CH}_4 + 2\mathrm{O}_2 \to \mathrm{CO}_2 + 2\mathrm{H}_2\mathrm{O}$ with non-stoichiometric orders $[\mathrm{CH}_4]^{0.2}[\mathrm{O}_2]^{1.3}$, run with both `energy_formulation = total_enthalpy` and `energy_formulation = sensible_enthalpy`.
2. **2-step reversible mechanism (`ignition_wd2`)**: $\mathrm{CH}_4 + 1.5\mathrm{O}_2 \to \mathrm{CO} + 2\mathrm{H}_2\mathrm{O}$ coupled with reversible $\mathrm{CO} + 0.5\mathrm{O}_2 \rightleftharpoons \mathrm{CO}_2$, testing intermediate CO accumulation and high-temperature CO₂ dissociation equilibrium.

Comparison against an independent adaptive RK2 constant-volume ODE solver:

| Case | $T_{\mathrm{final}}$ FVM (K) | $T_{\mathrm{final}}$ ODE (K) | Max rel. $T$ error (all steps) | $p_{\mathrm{final}}/p_0$ FVM (ODE) | Additional check |
|---|---:|---:|---:|---:|---|
| `ignition_wd1_total` | `3631.089` | `3631.076` | **`2.23e-5`** | `3.1575` (`3.1575`) | $\max|T_{\mathrm{tot}}-T_{\mathrm{sen}}|/T = 1.28\times 10^{-7}$ |
| `ignition_wd1_sensible` | `3631.089` | `3631.076` | **`2.23e-5`** | `3.1575` (`3.1575`) | $|T_{\mathrm{tot}}-T_{\mathrm{sen}}|_{\mathrm{end}} = 5.29\times 10^{-6}\ \mathrm{K}$ |
| `ignition_wd2` | `3313.597` | `3313.522` | **`5.85e-5`** | `2.9356` (`2.9356`) | $Y_{\mathrm{CO}}$ peak/eq `0.03812` vs. `0.03813`; C err `1.45e-7` |

The exact agreement (`1.28e-7` relative, `5.3e-6 K` at burnout) between `total_enthalpy` and `sensible_enthalpy` confirms that chemical formation enthalpy in `total_enthalpy` and explicit $S_{\mathrm{chem}} = -\sum_k h_{f,k}^0 \dot\omega_k$ in `sensible_enthalpy` are mathematically and discretely consistent. In the 2-step mechanism, reversible CO₂ dissociation lowers the equilibrium temperature by `317.5 K` relative to complete 1-step combustion and sustains `Y_CO = 0.03812` while conserving elemental carbon to `1.45e-7`.

![Westbrook-Dryer 1-step and 2-step constant-volume CH4-air auto-ignition](figures/reacting_ignition_wd_profiles.svg)

---

## 5. Laminar flame validation

### 5.1 2D planar Burke–Schumann analytical diffusion flame (`burke_schumann`)

A classic Burke & Schumann (1928) planar co-flow channel ($L = 0.12\ \mathrm{m}$, $H = 0.01\ \mathrm{m}$, fuel slot $a = 0.0025\ \mathrm{m}$, $60\times 32$ mesh) injects equal-velocity streams ($U = 0.5\ \mathrm{m/s}$, $T = 300\ \mathrm{K}$) of fuel ($Y_F = 0.2$) and oxidizer ($Y_O = 0.2$) with $Le = 1$ ($\lambda = \rho c_p D$) and fast single-step reaction $F + O \to 2P$ ($A = 5\times 10^3$, $E_a = 0$). Using the conserved mixture fraction $Z = (Y_F - Y_O + 0.2)/0.4$, the exact 2D Fourier-series solution predicts an over-ventilated closed flame sheet along $Z(x, y) = Z_{\mathrm{st}} = 0.5$ with peak $Y_{P,\max} = 0.200$ and $\Delta T_{\max} = 4.00\ \mathrm{K}$.

- Mixture fraction relative $L_2$ error across all 1,920 cells: **`0.816%`**
- Temperature rise $\Delta T$ relative $L_2$ error: **`1.172%`** ($T_{\max} = 303.95\ \mathrm{K}$ vs. exact `304.00 K`; $Y_{P,\max} = 0.1977$ vs. exact `0.2000`)
- Converged in 349 SIMPLE iterations with `max_cell_imbalance = 1.48e-17` and `Ysum = 0.0`.

![2D Burke-Schumann temperature and product contours with analytical flame sheet](figures/reacting_burke_schumann_contour.svg)

![2D Burke-Schumann transverse species profiles vs exact Fourier solution](figures/reacting_burke_schumann_lines.svg)

### 5.2 2D compressible exothermic CH₄–air laminar co-flow diffusion flame (`ch4_laminar_flame`)

To test full density–velocity–temperature–chemistry coupling in a realistic exothermic hydrocarbon flame, a 2D planar co-flow channel ($L = 0.08\ \mathrm{m}$, $H = 0.015\ \mathrm{m}$, fuel slot $a = 0.002\ \mathrm{m}$, $64\times 32$ stretched mesh) injects diluted methane ($Y_{\mathrm{CH}_4}=0.25, Y_{\mathrm{N}_2}=0.75$) and air ($Y_{\mathrm{O}_2}=0.233, Y_{\mathrm{N}_2}=0.767$) at $U = 0.25\ \mathrm{m/s}$, $T = 500\ \mathrm{K}$ with finite-rate Arrhenius kinetics ($A = 5\times 10^7$, $E_a = 70\ \mathrm{kJ/mol}$).

- Exothermic heat release peaks along the stoichiometric contour ($Z_{\mathrm{st}} = 0.1894$), reaching $T_{\max} = 1603.7\ \mathrm{K}$ and $\dot Q_{\max} = 7.45\times 10^8\ \mathrm{W/m^3}$.
- Density drops by a factor of `3.41` ($\rho = 0.7032 \to 0.2061\ \mathrm{kg/m^3}$), driving strong compressible thermal-expansion acceleration from $0.25\ \mathrm{m/s}$ to $U_{x,\max} = 0.6824\ \mathrm{m/s}$ (`2.73x`).
- In Bilger mixture-fraction state space $T(Z)$ and $Y_k(Z)$, all 2,048 cells lie cleanly beneath the Burke–Schumann adiabatic equilibrium sheet ($T_{\mathrm{eq}}(Z_{\mathrm{st}}) = 2243.1\ \mathrm{K}$), exhibiting finite-rate reactant leakage and fuel/oxidizer crossover near the flame base and approaching the equilibrium branches downstream.

![2D compressible CH4-air laminar diffusion flame contours](figures/reacting_ch4_laminar_contour.svg)

![2D CH4-air laminar diffusion flame mixture-fraction state space](figures/reacting_ch4_laminar_state.svg)

### 5.3 1D burner-stabilized compressible laminar premixed CH₄–air flame (`premixed_1d`)

A lean premixed CH₄–air mixture ($\phi = 0.7$, $T_u = 400\ \mathrm{K}$, $p = 101325\ \mathrm{Pa}$, $U_{\mathrm{in}} = 0.35\ \mathrm{m/s}$) enters a $15\ \mathrm{mm}$ channel ($200\times 2$ mesh) with finite-rate Arrhenius kinetics ($A = 4.5\times 10^7$, $E_a = 95\ \mathrm{kJ/mol}$). Because $U_{\mathrm{in}}$ is below the unstretched adiabatic flame speed, conductive heat loss to the fixed-temperature porous burner face stabilizes the flame just downstream of $x = 0$, lowering the burned gas temperature from the adiabatic value (`1896.9 K`) to a burner-stabilized equilibrium.

Comparison against an independent 300-cell 1D steady finite-difference BVP solver using the identical mixture transport properties and chemical kinetics:

| Quantity | Compressible FVM (200 cells) | 1D BVP reference (300 cells) | Relative difference |
|---|---:|---:|---:|
| Burned temperature $T_b$ (K) | `1744.09` | `1762.48` | **`1.04%`** |
| Burned axial velocity $U_b$ (m/s) | `1.5261` | `1.5422` | **`1.04%`** |
| Thermal expansion ratio $U_b / U_{\mathrm{in}}$ | `4.360` | `4.406` | **`1.04%`** |
| Density ratio $\rho_{\mathrm{in}} / \rho_b$ | `3.922` (`0.7667 -> 0.1955`) | `3.963` | **`1.04%`** |
| Outlet fuel mass fraction $Y_{\mathrm{CH}_4}$ | `9.53e-16` | `< 1e-12` | Complete burnout |

The small `1.04%` difference in $T_b$ reflects grid sensitivity of the steep conductive heat-loss gradient $\lambda \partial T/\partial x|_{x=0}$ right at the cooled burner face.

![1D burner-stabilized compressible laminar premixed CH4-air flame profiles](figures/reacting_premixed_1d_profiles.svg)

---

## 6. Turbulent reacting flow validation

### 6.1 Moreau (1977) ONERA 2D planar turbulent premixed combustor (`moreau_*`)

Following the classic Moreau (1977) ONERA planar premixed combustor benchmark, a $0.30\ \mathrm{m} \times 0.10\ \mathrm{m}$ channel ($75\times 30$ mesh) admits a hot burned pilot stream ($0 \le y \le 0.02\ \mathrm{m}$, $U = 130\ \mathrm{m/s}$, $T = 2000\ \mathrm{K}$) parallel to a fresh premixed CH₄–air stream ($\phi = 0.8$, $0.02 \le y \le 0.10\ \mathrm{m}$, $U = 65\ \mathrm{m/s}$, $T = 600\ \mathrm{K}$). Four configurations were run to full convergence:

1. `moreau_cold`: inert compressible $k$–$\varepsilon$ mixing without combustion;
2. `moreau_keps_edm`: compressible $k$–$\varepsilon$ + Eddy Dissipation Model (`edm_A = 4.0, edm_B = 0.5`);
3. `moreau_sst_edm`: compressible Menter SST $k$–$\omega$ + Eddy Dissipation Model;
4. `moreau_keps_fred`: compressible $k$–$\varepsilon$ + combined Finite-Rate/Eddy-Dissipation (Westbrook–Dryer 1-step Arrhenius + EDM).

| Configuration | Iterations | $T_{\max}$ (K) | $U_{x,\max}$ (m/s) | $U_{x,\max}(x=0.282\ \mathrm{m})$ | Flame width $y(T>1200\ \mathrm{K})$ at $x=0.282\ \mathrm{m}$ | $\rho_{\min}$ (kg/m³) |
|---|---:|---:|---:|---:|---:|---:|
| Inert cold ($k$–$\varepsilon$) | 888 | `2000.0` | `132.40` | `121.72` | `18.3 mm` | `0.1698` |
| $k$–$\varepsilon$ + EDM | 698 | `2140.2` | `157.84` | `157.24` | `41.7 mm` | `0.1586` |
| SST $k$–$\omega$ + EDM | 469 | `2070.5` | `151.55` | `151.07` | `41.7 mm` | `0.1640` |
| $k$–$\varepsilon$ + FR/ED | 743 | `2109.7` | `145.84` | `145.67` | `35.0 mm` | `0.1609` |

Key physical observations matching the Moreau (1977) experimental trends:

- **Turbulent flame spreading**: while the inert hot pilot mixes and narrows its $T > 1200\ \mathrm{K}$ core to `18.3 mm` at $x = 0.282\ \mathrm{m}$, all three reacting models establish an oblique turbulent premixed flame propagating into the fresh stream (`35–42 mm` transverse penetration by $x = 0.282\ \mathrm{m}$).
- **Flame-induced flow acceleration**: combustion heat release expands the confined duct gas and accelerates the streamwise velocity from `121.7 m/s` (inert) to `145.7–157.2 m/s` (`+20%` to `+29%`) at the exit plane $x = 0.282\ \mathrm{m}$, reproducing the strong downstream acceleration documented in Moreau (1977).
- **Model sensitivity**: EDM (`k–ε` and `SST`) ignites immediately upon mixing with hot pilot products, whereas FR/ED (`moreau_keps_fred`) suppresses burning on the cold fresh-mixture edge ($T < 1000\ \mathrm{K}$) via the Arrhenius kinetic limit, producing a slightly thinner flame (`35.0 mm` vs. `41.7 mm`) and lower exit acceleration (`145.7` vs. `157.2 m/s`).

![Moreau 1977 turbulent premixed combustor contours (k-epsilon + EDM)](figures/reacting_moreau_contour.svg)

![Moreau 1977 transverse temperature and velocity profiles across models](figures/reacting_moreau_profiles.svg)

### 6.2 2D planar turbulent non-premixed CH₄–air jet diffusion flame: EDM vs. EDC (`turbulent_jet_*`)

A planar confined turbulent jet ($L = 0.40\ \mathrm{m}$, $H = 0.06\ \mathrm{m}$, fuel slot $a = 0.010\ \mathrm{m}$, $72\times 30$ mesh) injects diluted CH₄ ($Y_{\mathrm{CH}_4}=0.25$, $U = 24\ \mathrm{m/s}$, $T = 300\ \mathrm{K}$, $I = 8\%$) into a co-flowing air stream ($Y_{\mathrm{O}_2}=0.233$, $U = 12\ \mathrm{m/s}$, $T = 300\ \mathrm{K}$, $I = 5\%$) using compressible $k$–$\varepsilon$ with two turbulent combustion closures:

- **`turbulent_jet_keps_edm`** (fast-chemistry mixing-limited EDM, `edm_A = 4.0, edm_B = 0.0`);
- **`turbulent_jet_keps_edc`** (fine-structure reactor EDC, Eqs. 5.159–5.160, with finite-rate kinetics $A = 2.0\times 10^9$, $E_a = 65\ \mathrm{kJ/mol}$).

| Model | Iterations | $T_{\max}$ (K) | Adiabatic $T_{\mathrm{eq}}(Z_{\mathrm{st}})$ (K) | $U_{x,\max}$ (m/s) | $\rho_{\min}$ (kg/m³) | $\dot Q_{\max}$ (W/m³) |
|---|---:|---:|---:|---:|---:|---:|
| $k$–$\varepsilon$ + EDM | 4,192 | `1690.2` | `2059.2` | `41.60` | `0.1961` | `1.06e9` |
| $k$–$\varepsilon$ + EDC | 4,211 | `1933.7` | `2059.2` | `43.15` | `0.1731` | `2.25e9` |

Both closures converge cleanly (`max_cell_imbalance <= 9.4e-17`, `Ysum = 0.0`) and stay strictly bounded beneath the adiabatic equilibrium sheet $T_{\mathrm{eq}}(Z)$ (`2059.2 K` at $Z_{\mathrm{st}} = 0.1894$). EDM distributes heat release broadly from the splitter plate at the integral mixing rate $\varepsilon/k$, whereas EDC concentrates intense reaction inside the high-temperature fine-structure zone once finite-rate ignition is sustained, yielding a sharper heat-release layer and a higher centerline/peak temperature (`1933.7 K` vs. `1690.2 K`).

![2D turbulent non-premixed CH4-air jet diffusion flame contours (EDM vs EDC)](figures/reacting_turbulent_jet_contour.svg)

![2D turbulent non-premixed CH4-air jet flame state space and centerline temperature](figures/reacting_turbulent_jet_state.svg)

---

## 7. Conservation, boundedness, and numerical integrity

Across all 17 runs:

- **Composition closure**: $\max_P |\sum_k Y_{k,P} - 1| = 0.0$ at printed double-precision output on every run.
- **Mass-fraction boundedness**: all mass fractions stay within $[0, 1]$ up to floating-point round-off (worst minimum across all 17 cases is `-6.68e-12` on `burke_schumann`, and `<= 1.0` everywhere).
- **Mass conservation**: maximum cell mass imbalance is `<= 2.17e-12` on transient closed reactors and `<= 1.53e-16` on all steady 1D/2D reacting flow cases; net boundary mass flux is `<= 5.58e-14`.
- **Elemental conservation**: in the 2-step reversible `ignition_wd2` test, total molar carbon $Y_{\mathrm{CH}_4}/M_{\mathrm{CH}_4} + Y_{\mathrm{CO}}/M_{\mathrm{CO}} + Y_{\mathrm{CO}_2}/M_{\mathrm{CO}_2}$ is conserved to `1.45e-7` relative error over the entire ignition and CO–CO₂ equilibration transient.

---

## 8. Limitations and scope boundaries

- **Thermochemistry**: species specific heats use constant or linear $c_{p,k}(T)$ rather than full 7-coefficient NASA polynomials; therefore high-temperature adiabatic flame temperatures (e.g., `3631 K` in constant-volume 1-step `ignition_wd1`) exceed real dissociated CH₄–air temperatures (`~2600–2700 K`) because dissociation radicals (H, O, OH, H₂, NO) and nonlinear $c_p(T)$ are absent in 1-step/2-step global mechanisms.
- **Diffusion and radiation**: molecular diffusion uses mixture-averaged or constant Fick coefficients rather than full Maxwell–Stefan matrices, and Soret/Dufour thermal diffusion and radiative heat transfer are not included.
- **Compressibility regime**: the segregated pressure-based compressible SIMPLE solver targets subsonic and low-to-moderate Mach reacting flows ($M < 0.85$); strong shocks and supersonic detonation/DDT waves require a density-based shock-capturing solver as noted in Section 5.12.8.
- **2D planar RANS**: the Moreau (1977) and turbulent jet cases are 2D steady RANS simulations using slip/adiabatic confining walls and 1-step kinetics rather than 3D wall-resolved LES or detailed multi-species mechanisms; Moreau comparisons validate qualitative/semi-quantitative flame spreading, model sensitivity, and thermal acceleration rather than pointwise experimental certification.
