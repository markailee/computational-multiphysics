# 2D Multiphysics Finite-Volume Solver

A C++17 finite-volume project for two-dimensional multiphysics calculations on unstructured meshes. The executable implements:

- **Incompressible, Boussinesq thermal-dilation, and ideal-gas compressible Navier–Stokes solvers** (`SimpleSolver`) with cell-centered SIMPLE pressure–velocity coupling, standard $k$–$\varepsilon$ and Menter SST-2003 RANS turbulence, multi-species transport and reacting combustion (Arrhenius, EDM, FR/ED, EDC, PaSR, RK2 ODE splitting), four **multiphase flow** models (VOF CICSAM + Balanced-Force CSF, Algebraic Slip, Euler–Euler PEA, Lagrangian DPM), and exact swept-volume **ALE moving-mesh GCL** (`textbook/Chap5-1-SIMPLE-scheme-basic-flow.md`, `textbook/Chap5-2-SIMPLE-scheme-multiphase-multispecies.md`).
- **Solid heat conduction** (`SolidHeatSolver`) with distance-weighted harmonic diffusivity, implicit Robin boundaries, and co-deforming geometry (`textbook/Chap4-finite-volume-method.md`).
- **Steady, thermoelastic, and transient linear elasticity** (`ElasticSolver`) defaulting to the vertex-centered **median-dual finite-volume formulation** (`median_dual`) of `textbook/Chap5-3-structure-steady-dynamics.md` (with $C^0$ primary-element `finite_element` retained for same-mesh comparison).
- **Convected linear acoustics** (`AcousticSolver`) defaulting to the vertex-centered **median-dual finite-volume formulation** (`median_dual`) of `textbook/Chap5-4-acoustic.md` (with $C^0$ `finite_element` retained for comparison), supporting spatially non-uniform media, finite impedance, vibrating walls, zero-monopole Curle dipoles, and physical acoustic energy integration.
- **Steady and transient multigroup $S_N$ transport and diffusion neutronics** (`NeutronSolver`) following `textbook/Chap5-5-neutron.md`, including second-order limited MUSCL $S_N$, Kahn topological sweep, DSA, higher eigenmodes, adjoints, kinetic parameters, and advected delayed neutron precursors (DNP).
- **Partitioned multiphysics coupling** (`CoupledSolver` + `InterfaceMapper`) following `textbook/Chap6-acoustic-structure-flow-coupling.md`: conjugate heat transfer (`flow_heat`), steady/transient ALE fluid–structure interaction (`flow_structure`), aeroacoustics (`flow_acoustic`), vibroacoustics (`structure_acoustic`), co-deformed fluid–thermal–structure interaction (`flow_heat_structure`), ALE GCL verification (`ale_gcl`), and 2D reactor neutronics–thermal-hydraulics coupling for molten-salt (`nth_msr`) and pressurized-water (`nth_pwr`) reactors.

The primary purpose of this solver is to support **course teaching for computational multiphysics**. It is also intended for numerical-method development. It emphasizes conservative face fluxes, explicit mesh connectivity, readable operator implementations, and reproducible benchmark cases.

**Copyright:** © Wanai Li, Sino-French Institute of Nuclear Engineering and Technology, Sun Yat-Sen University. All rights reserved.

> **Current scope:** serial two-dimensional unstructured finite-volume solvers for laminar/turbulent/thermal/compressible/multispecies/reacting/multiphase flow, solid heat conduction, thermoelastic statics/dynamics, convected linear acoustics, steady/transient multigroup $S_N$/diffusion neutronics, and 8 partitioned multiphysics coupling modes (CHT, ALE-FSI, Flow–Acoustic, Structure–Acoustic, co-deformed FTSI, ALE-GCL, MSR N–TH, PWR N–TH). Flow, solid heat, species, multiphase, and neutronics use cell-centered fields; elasticity and acoustics default to vertex-centered `median_dual` FVM (with `finite_element` comparison). MPI-distributed assembly, 3D geometries, real-gas EOS, LES, Maxwell–Stefan matrix diffusion, finite-strain plasticity, and acoustic PML remain future extensions.

## Contents

- [Implemented features](#implemented-features)
- [Numerical formulation](#numerical-formulation)
- [Project layout](#project-layout)
- [Prerequisites](#prerequisites)
- [Build and run in WSL](#build-and-run-in-wsl)
- [Testing and the CMake build](#testing-and-the-cmake-build)
- [Case configuration](#case-configuration)
- [Boundary conditions](#boundary-conditions)
- [Material and multispecies configuration](#material-and-multispecies-configuration)
- [Acoustic configuration](#acoustic-configuration)
- [Elastic configuration](#elastic-configuration)
- [Neutron configuration](#neutron-configuration)
- [Gmsh meshes](#gmsh-meshes)
- [Output files](#output-files)
- [Validation cases](#validation-cases)
- [Adding a new case](#adding-a-new-case)
- [Adding another physics solver](#adding-another-physics-solver)
- [Current limitations](#current-limitations)
- [To-do work](#to-do-work)
- [Troubleshooting](#troubleshooting)

## Implemented features

### Unstructured mesh support

- Two-dimensional cell-centered control volumes.
- Linear Gmsh triangles and quadrilaterals.
- ASCII Gmsh 2.2 and 4.1 input.
- Physical boundary names read from Gmsh line elements.
- Owner/neighbour face connectivity and cell-to-face connectivity.
- Cell volumes, centroids, face areas, outward normals, interpolation weights, and non-orthogonal geometry data.
- Conservative internal-face fluxes: one flux is stored and used with opposite signs for the two adjacent cells.

### General finite-volume infrastructure

The reusable code under `src/fvm/` includes:

- Scalar and vector cell fields with boundary values.
- Green–Gauss gradient reconstruction with reconstructed-face corrections.
- Weighted least-squares gradient reconstruction.
- Steady, first-order backward-Euler, and constant-step BDF2 time terms. BDF2 uses backward Euler for its first step.
- Second-order upwind face reconstruction with an implicit upwind/deferred-correction convection operator and optional `barth_jespersen` or smooth `venkatakrishnan` gradient limiters.
- Over-relaxed orthogonal diffusion with explicit non-orthogonal correction, distance-weighted harmonic diffusivity (`harmonicDiffusivity`), implicit Robin boundary elimination, and exact swept-volume ALE geometric conservation (GCL).
- PETSc sparse-matrix, vector, KSP, and preconditioner wrappers.
- Tecplot ASCII output for unstructured triangles and quadrilaterals.
- A `PhysicsSolver` interface for future physics modules.

### Pressure-based Navier–Stokes solvers

The code under `src/flow/` implements:

- The SIMPLE algorithm on collocated unstructured grids.
- A shared cell-centered velocity and pressure arrangement.
- Rhie–Chow momentum-weighted face interpolation to suppress odd–even pressure decoupling.
- Conservative mass-flux updates in the pressure-correction equation.
- Separate velocity and pressure under-relaxation.
- Configurable PETSc linear solvers and preconditioners.
- Fixed-value, no-slip, zero-gradient, slip/symmetry, and parabolic velocity boundaries.
- Fixed-value and zero-gradient pressure boundaries.
- Automatic pressure-reference fixing when all pressure boundaries are Neumann conditions.
- Optional steady or transient calculations and a spatially uniform body force.
- Boussinesq thermal dilation with reference-density transport, hydrostatically modified pressure, integrated buoyancy, and coupled temperature transport.
- Single-component ideal-gas compressible flow with absolute pressure, cell-variable density, density storage and pressure convection in pressure correction, and conservative total-enthalpy energy with pressure work, kinetic-energy diffusion correction, and viscous-work fluxes.
- Pressure-based compressible SIMPLE for subsonic, transonic, and supersonic flow, with upwind pressure convection and consistent extrapolated-outflow density correction.
- Fixed-temperature, adiabatic/zero-gradient, and inward-positive fixed-heat-flux thermal boundaries, plus uniform volumetric heating.
- Standard high-Reynolds-number \(k\)-\(\varepsilon\) turbulence with logarithmic-law wall functions.
- Menter SST-2003 \(k\)-\(\omega\) turbulence with strain-based eddy-viscosity limiting and low-\(y^+\) wall integration.
- Conservative transport of turbulence variables with implicit upwind matrices and second-order upwind deferred reconstruction.
- Turbulence fields, wall shear, friction velocity, and \(y^+\) diagnostics in Tecplot and CSV output.

### Material models, multispecies, reacting combustion, and multiphase flow

The `src/material/` layer provides `ConstantMaterial`, single-component `IdealGas`, multicomponent `IdealGasMixture` (Wilke viscosity, arithmetic/harmonic conductivity, mass-weighted $c_p(T)$ with formation enthalpies, Newton $T(h,\mathbf y)$ inversion, and mixture-averaged diffusivities), and `VolumeFractionMixture`.

- **Multispecies & reacting flow** (`MultiSpeciesModel.*`, `ChemistryModel.*`): supports both passive constant-property species transport (`incompressible`) and fully coupled compressible variable-property reacting combustion (`compressible`), with zero-sum corrected Fick diffusion, conservative species-enthalpy diffusion, total/sensible enthalpy formulations, reversible multi-step Arrhenius, EDM, FR/ED, EDC, PaSR, Patankar positivity linearization, and adaptive RK2 ODE operator splitting.
- **Multiphase flow** (`src/flow/multiphase/`): implements four complete models coupled with balanced-force CSF/gravity and hydrostatic wall pressure (`fixedFluxPressure`) in `SimpleSolver`:
  - `VofModel` (`vof`): CICSAM compressive bounded advection + Francois balanced-force CSF;
  - `AlgebraicSlipModel` (`algebraic_slip`): Manninen + Schiller–Naumann slip with packing limiter and drift stress;
  - `EulerEulerModel` (`euler_euler`): cancellation-free algebraic PEA + bounded phase convection;
  - `DpmModel` (`dpm`): exact exponential Lagrangian parcel integrator with wall reflection/escape/trap and optional two-way momentum feedback.

### Linear acoustic solver

The code under `src/acoustic/` implements `textbook/Chap5-4-acoustic.md`, defaulting to **vertex-centered median-dual FVM** (`median_dual`, with `finite_element` retained for comparison):

- Shared-nodal $C^0$ acoustic pressure on conforming mixed linear-triangle/quadrilateral meshes, supporting spatially non-uniform cell-wise $(\rho_0, c_0, \mathbf M)$ and live updates for aeroacoustic coupling.
- Full `(I - M ⊗ M)` tensor stiffness, sub-control-volume convective mixed matrix, natural two-medium interface continuity, rigid/vibrating/impedance/absorbing/Dirichlet boundaries, and zero-monopole Curle flow-dipole sources.
- Centered three-level and cached-matrix implicit Newmark time integration, plus Gauss-point particle velocity integration for true physical acoustic energy $E_a$.

### Linear elasticity and solid heat solvers

- `src/elastic/ElasticSolver.*` implements `textbook/Chap5-3-structure-steady-dynamics.md`, defaulting to **vertex-centered median-dual FVM** (`median_dual`, with `finite_element` comparison): plane-stress/plane-strain elasticity with thickness $h$, dual-face thermoelastic loads with zero spurious free-expansion stress, virtual-work external nodal force injection, static and cached-matrix implicit Newmark dynamics with Rayleigh damping.
- `src/heat/SolidHeatSolver.*` implements steady/transient cell-centered FVM solid heat conduction with harmonic diffusivity across material jumps, implicit Robin boundaries, non-orthogonal CHT fluxes, and co-deforming mesh updates.

### Neutron transport, diffusion, and multiphysics coupling

- `src/neutron/` implements `textbook/Chap5-5-neutron.md`: cell-centered multigroup $S_N$ transport (first-order upwind and second-order limited MUSCL, Kahn topological sweep, DSA) and multigroup diffusion (harmonic interface conductance, axial buckling $D_g B_z^2$), fixed-source, eigenvalue ($k_{\mathrm{eff}}$), higher eigenmodes (Rayleigh–Ritz), adjoints, kinetic parameters ($\beta_{\mathrm{eff}}, \Lambda$), transient kinetics (Backward Euler / Crank–Nicolson precursor elimination), and advected delayed neutron precursors (DNP).
- `src/coupling/` (`InterfaceMapper.*`, `CoupledSolver.*`) implements `textbook/Chap6-acoustic-structure-flow-coupling.md`: local-tangent normal-aligned overlap projection for straight/curved/closed-loop/two-sided non-matching interfaces, virtual-work traction projection, segment-wise conservative CHT with non-orthogonal effective temperatures, Sutherland–Hodgman 2D convex polygon-clipping conservative volume mapping, sliding-wall Laplacian ALE smoothing, and 8 coupling modes (`flow_heat`, `flow_structure`, `flow_acoustic`, `structure_acoustic`, `flow_heat_structure`, `ale_gcl`, `nth_msr`, `nth_pwr`).

## Numerical formulation

### Governing equations

With the default `flow_model = incompressible`, the solver uses constant density \(\rho\) and constant dynamic viscosity \(\mu\). The incompressible momentum and continuity equations are

$$
\frac{\partial(\rho\mathbf{U})}{\partial t}
+\nabla\cdot(\rho\mathbf{U}\otimes\mathbf{U})
=-\nabla p+\mu\nabla^2\mathbf{U}+\rho\mathbf{f},
$$

$$
\nabla\cdot\mathbf{U}=0.
$$

The `viscosity` setting is the **dynamic viscosity** \(\mu\), not the kinematic viscosity \(\nu=\mu/\rho\). The supplied cases use \(\rho=1\), so their numerical dynamic and kinematic viscosities have the same value.

Integrating the momentum equation over control volume \(P\) gives a balance of time accumulation, convection, diffusion, pressure, and body-force terms. Each internal face has a single owner-oriented normal and mass flux, which preserves discrete conservation.

With `flow_model = boussinesq`, density remains at its reference value except for the buoyancy source \(-\rho_0\beta(T-T_0)\mathbf gV_P\), and `p` is hydrostatically modified pressure. Boussinesq flow solves the conservative temperature/static-enthalpy equation. With `flow_model = compressible`, the energy unknown is total enthalpy \(H=c_pT+|\mathbf U|^2/2\); temperature is recovered from \(H\) and the latest velocity, and `material_model = ideal_gas` evaluates \(\rho=p/(RT)\) from absolute pressure and recovered temperature. The pressure equation additionally contains density storage and upwind pressure convection. The same pressure-based SIMPLE formulation is used through Mach one and for supersonic flow; extrapolated outflows include the outgoing density correction in both the pressure matrix and mass-flux update. The full equations and implementation notes are in `textbook/Chap5-1-SIMPLE-scheme-basic-flow.md`, sections 5.7.7 and 5.7.8.

### Gradient reconstruction

Two cell-gradient options are available:

- `gradient = gauss`: Green–Gauss integration using face-interpolated values, followed by reconstructed-face correction sweeps.
- `gradient = least_squares`: a weighted least-squares fit to neighbouring cell differences, with Dirichlet boundary constraints where applicable. This is the default.

The same gradient interface is used for scalar fields and both components of vector fields. Set `gradient_limiter = barth_jespersen` to limit these gradients for convective reconstruction; the default is `none`. The Barth–Jespersen coefficient is computed independently for every scalar or vector component from the cell and its immediate neighbours. Face-centroid reconstructions are constrained to the local minimum and maximum, and the whole gradient of that component is scaled by one coefficient in `[0,1]`. Pressure correction, Rhie–Chow interpolation, and diffusive gradients remain unlimited.

### Convection

Convection uses second-order upwind reconstruction by default. For upwind cell \(U\), the face value is

$$
\phi_f^{\mathrm{SOU}}=\phi_U+\alpha_U\mathbf g_U\cdot(\mathbf x_f-\mathbf x_U),
$$

where \(\alpha_U=1\) without a limiter and is the Barth–Jespersen coefficient when enabled. The implicit matrix retains first-order upwind convection for robust diagonal properties. The deferred correction

$$
F_f^{\mathrm{SOU}}=F_f^{\mathrm{upwind}}
+\dot m_f\left(\phi_f^{\mathrm{SOU}}-\phi_U\right)
$$

is evaluated with the current outer-iteration field. Momentum, energy, turbulence, and species transport all use this operator; there is no central/blended convection option.

### Diffusion

The face-normal diffusive derivative uses an over-relaxed orthogonal decomposition. The implicit contribution is based on the centre-to-centre or centre-to-boundary distance. The remaining non-orthogonal contribution is evaluated explicitly from reconstructed cell gradients.

### Time derivative

The `time_scheme` setting accepts:

- `steady`: no time-derivative contribution.
- `euler` or `backward_euler`: first-order implicit backward Euler.
- `bdf2`: second-order backward differentiation for constant time steps, with backward-Euler startup.

For transient cases, SIMPLE outer iterations are repeated within each time step until the requested update and continuity tolerances are reached.

### SIMPLE and Rhie–Chow coupling

Each outer iteration performs the following operations:

1. Reconstruct velocity and pressure gradients.
2. Assemble and solve the two momentum components using the current pressure and face mass flux.
3. Recompute face mass fluxes from the predicted velocity using Rhie–Chow interpolation.
4. Assemble and solve the pressure-correction equation so that the corrected face fluxes satisfy discrete continuity; compressible flow also includes density storage and pressure convection.
5. Correct cell velocities, pressure, and face mass fluxes, then update density from the equation of state in compressible mode.
6. Solve energy when enabled, update temperature-dependent density and properties, and check velocity, pressure, temperature, density, and cell mass imbalances.

The Rhie–Chow normal velocity contains the difference between the face-normal pressure derivative and the interpolated cell pressure gradient. Its momentum weighting uses the relaxed momentum diagonal.

If no fixed-pressure boundary exists, the pressure-correction equation has a constant nullspace. The code removes it by fixing the pressure correction in cell zero. With a fixed-pressure outlet, no additional reference cell is needed.

### Linear systems

`src/fvm/PetscLinearSystem.hpp` provides the sparse-matrix and PETSc interface. The present implementation uses sequential `MATSEQAIJ` matrices and sequential vectors. Momentum and pressure-correction systems have separate persistent matrix/vector/KSP objects, but their nonzero values are refreshed during outer iterations.

Default linear-solver choices are:

| Equation | KSP | Preconditioner |
|---|---|---|
| Momentum | `bcgs` | `ilu` |
| Pressure correction | `cg` | `icc` |

Compressible pressure correction defaults to `bcgs` with `ilu` because density convection makes its matrix nonsymmetric. Energy also defaults to `bcgs`/`ilu`. These choices can be changed in `case.in`. Standard PETSc command-line options are passed through solver initialization. Turbulence equations default to `bcgs` with `ilu`.

### RANS equations and eddy viscosity

With `turbulence_model` different from `laminar`, the solver uses the Reynolds-averaged Navier–Stokes equations. The Boussinesq closure is

$$
-\rho\overline{u_i'u_j'}=2\mu_t\left(S_{ij}-\frac13S_{kk}\delta_{ij}\right)-\frac23\rho k\delta_{ij}.
$$

Momentum assembly uses \(\mu+\mu_t\) in the normal diffusion operator and includes the variable-\(\mu_t\) transpose-stress correction. The isotropic \(-2\rho k/3\) gradient is assembled explicitly with the current turbulent kinetic energy, so `p` remains static pressure rather than modified pressure. Production uses the full strain expression; no curvature or rotation correction is applied.

Each SIMPLE outer iteration solves momentum, pressure correction, \(k\), and the selected turbulence scale equation sequentially. Turbulence source terms and eddy viscosity are frozen within each linear solve and updated between outer iterations. Turbulence equations support the same steady, backward-Euler, and BDF2 time histories as momentum.

### Standard \(k\)-\(\varepsilon\) with wall functions

The standard model solves

$$
\mu_t=C_\mu\rho k^2/\varepsilon,\qquad C_\mu=0.09,\quad C_{\varepsilon1}=1.44,\quad
C_{\varepsilon2}=1.92,\quad \sigma_k=1.0,\quad \sigma_\varepsilon=1.3.
$$

At a no-slip wall, tangential momentum diffusion is replaced by wall-function shear. With \(u_\tau=C_\mu^{1/4}\sqrt{k_P}\), the implementation uses the molecular relation below \(y^+=11.53\) and

$$
U^+=\frac1\kappa\ln(Ey^+),\qquad \kappa=0.41,\quad E=9.8,
$$

above it. The near-wall kinetic-energy equation has zero normal gradient, consistent wall production, and the equilibrium value

$$
\varepsilon_P=\frac{C_\mu^{3/4}k_P^{3/2}}{\kappa y_P}.
$$

The nonzero wall-cell constraint is eliminated with its value retained in neighboring right-hand sides. The first-cell center should lie in the logarithmic layer, normally \(30\lesssim y^+\lesssim200\); the implementation does not make a low-Reynolds-number \(k\)-\(\varepsilon\) model out of a fine near-wall mesh.

A configurable `maximum_eddy_viscosity_ratio = 1000` is available as a numerical realizability safeguard against singular startup values. It is not a model constant. Cap usage is reported by the validation driver and should be negligible in a converged, physically meaningful solution.

### Menter SST-2003 \(k\)-\(\omega\)

The SST implementation uses the 2003 strain-invariant form, \(F_1/F_2\) blending, cross-diffusion, limited production in both equations, and

$$
\mu_t=\frac{\rho a_1k}{\max(a_1\omega,SF_2)},\qquad a_1=0.31.
$$

Constants are \(\beta^*=0.09\), \(\gamma_1=5/9\), \(\gamma_2=0.44\), \(\sigma_{k1}=0.85\), \(\sigma_{k2}=1.0\), \(\sigma_{\omega1}=0.5\), \(\sigma_{\omega2}=0.856\), \(\beta_1=0.075\), and \(\beta_2=0.0828\). Wall distance is the exact minimum point-to-segment distance to a no-slip wall. At the wall, \(k=0\) and

$$
\omega_w=\frac{6\nu}{\beta_1y_P^2}.
$$

SST is integrated to the wall and should use a wall-resolved mesh, normally \(y^+\approx1\) or smaller. The standard \(k\)-\(\varepsilon\) wall function is not used for SST.

### Turbulence boundary and initial settings

Select the model and initialize positive fields, for example:

```ini
turbulence_model = k_epsilon       # laminar, k_epsilon, or sst_k_omega
initial_velocity = 1 0
initial_k = 1.5e-4
initial_epsilon = 1.125           # use initial_omega for SST
turbulence_relaxation = 0.3
gradient_limiter = barth_jespersen
turbulence_tolerance = 2.0e-6
maximum_eddy_viscosity_ratio = 1000
```

Every patch of a turbulent case needs `k` and the appropriate scale entry in addition to `velocity` and `pressure`:

```ini
[boundary.inlet]
velocity = fixedValue 1 0
pressure = zeroGradient
k = fixedValue 1.5e-4
epsilon = fixedValue 1.125

[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0
k = zeroGradient
epsilon = zeroGradient

[boundary.walls]
velocity = noSlip
pressure = zeroGradient
k = zeroGradient                 # SST: fixedValue 0
epsilon = wallFunction           # SST: omega = wallFunction
```

For an inlet with turbulence intensity \(I\) and eddy-viscosity ratio \(r=\mu_t/\mu\),

$$
k=\frac32(IU)^2,\qquad
\varepsilon=\frac{C_\mu\rho k^2}{r\mu},\qquad
\omega=\frac{\rho k}{r\mu}.
$$

Alternatively, \(\varepsilon=C_\mu^{3/4}k^{3/2}/\ell\) and \(\omega=\varepsilon/(\beta^*k)\) can be used with a chosen turbulence length scale \(\ell\). The supplied plate cases use \(I=1\%\) and \(r=0.009\) for \(k\)-\(\varepsilon\), and \(I=0.039\%\) and \(r=0.009\) for SST; the elbow cases use \(I=5\%\) and \(\ell=0.07D\).

Turbulence lower bounds default to `minimum_k = 1e-12`, `minimum_epsilon = 1e-12`, and `minimum_omega = 1e-8`. `turbulence_ksp` and `turbulence_pc` select the scalar linear solver and preconditioner. The summary's `turbulence_change` is the larger infinity-norm update of \(k\) and its scale, normalized by the corresponding current field maximum.

## Project layout

```text
.
├── Makefile                    Build, mesh-generation, and validation targets
├── README.md                   This document
├── src/
│   ├── main.cpp                Program entry and PETSc lifetime management
│   ├── mesh/
│   │   ├── Vector2.hpp         Two-dimensional vector arithmetic
│   │   ├── Mesh.hpp/.cpp       Geometry and unstructured connectivity
│   │   └── GmshReader.hpp/.cpp Gmsh 2.2/4.1 ASCII reader
│   ├── fvm/
│   │   ├── Field.hpp           Scalar/vector fields and boundary values
│   │   ├── Gradient.hpp/.cpp   Gauss and least-squares reconstruction
│   │   ├── Operators.hpp/.cpp  Interpolation, convection, and diffusion data
│   │   ├── ScalarTransport.*   Conservative variable-diffusivity scalar equations
│   │   ├── TimeDerivative.*    Steady, Euler, and BDF2 coefficients
│   │   ├── PetscLinearSystem.* Sparse matrices and PETSc KSP wrapper
│   │   ├── TecplotWriter.*     Unstructured Tecplot ASCII output
│   │   ├── Config.hpp/.cpp     Case-file parser
│   │   └── PhysicsSolver.hpp   Common interface for physics modules
│   ├── material/
│   │   ├── MaterialModel.*     Material interface, constant fluid, and factory
│   │   ├── IdealGasMixture.*   Ideal gas, Wilke viscosity, and mixture diffusivities
│   │   └── VolumeFractionMixture.* Phase-fraction property mixing
│   ├── flow/
│   │   ├── BoundaryConditions.* Flow boundary-condition handling (incl. totalPressure/totalTemperature & ALE)
│   │   ├── EnergyModel.*       Temperature, total/sensible enthalpy, species-enthalpy diffusion, CHT fluxes
│   │   ├── TurbulenceModel.*   Standard k-epsilon and SST-2003 (compressible + analytical G/nu_t)
│   │   ├── MultiSpeciesModel.* Species transport, zero-sum flux closure, and diagnostics
│   │   ├── ChemistryModel.*    Arrhenius, EDM, FR/ED, EDC, PaSR, and RK2 ODE splitting
│   │   ├── multiphase/         VOF (CICSAM+CSF), ASM, Euler–Euler (PEA), and DPM implementations
│   │   └── SimpleSolver.*      SIMPLE, Rhie–Chow, ALE+GCL, balanced gravity, and module scheduling
│   ├── heat/
│   │   └── SolidHeatSolver.*   Harmonic-diffusivity FVM solid conduction with Robin & CHT boundaries
│   ├── acoustic/
│   │   ├── AcousticBoundaryConditions.* Acoustic patch parsing
│   │   └── AcousticSolver.*    Median-dual FVM (default) / C0 FEM convected acoustics & physical energy
│   ├── elastic/
│   │   ├── ElasticBoundaryConditions.* Component-wise displacement, traction, and Kirsch parsing
│   │   └── ElasticSolver.*     Median-dual FVM (default) / C0 FEM thermoelasticity & Newmark dynamics
│   ├── neutron/
│   │   ├── NeutronQuadrature.* Product Gauss–Legendre / uniform azimuthal $S_N$ quadrature
│   │   ├── NeutronAdvanced.*   MUSCL $S_N$, Kahn sweep, DSA, higher modes, adjoints, transient kinetics
│   │   └── NeutronSolver.*     Multigroup $S_N$/diffusion and advected DNP transport
│   └── coupling/
│       ├── InterfaceMapper.*   Curved/two-sided overlap CHT, virtual-work FSI, polygon-clipping N–TH
│       └── CoupledSolver.*     8-mode partitioned multiphysics coordinator with Aitken & ALE GCL
├── cases/
│   ├── generate_meshes.py      Reproducible supplied Gmsh meshes
│   ├── validate.py             Laminar conservation and benchmark checks
│   ├── validate_turbulence.py  Turbulence runs, reference errors, and plots
│   ├── generate_acoustic_meshes.py Mixed acoustic mesh generation
│   ├── validate_acoustic.py    Analytical acoustic runs and extended-driver entry
│   ├── validate_acoustic_primary.py Primary-element checks and median-dual comparisons
│   ├── generate_multispecies_meshes.py Structured species-verification meshes
│   ├── validate_multispecies.py Species analytical/property checks and grid refinement
│   ├── generate_thermal_meshes.py Structured thermal-cavity, nozzle, and bump meshes
│   ├── validate_thermal_compressible.py Boussinesq/compressible analytical validation
│   ├── generate_neutron_meshes.py Structured neutron-verification meshes
│   ├── validate_neutron.py     SN/diffusion analytical and conservation validation
│   ├── neutron_*/              Attenuation, criticality, diffusion, and Marshak cases
│   ├── boussinesq_cavity/      de Vahl Davis natural-convection grids
│   ├── compressible_conduction/ Zero-flow ideal-gas conduction
│   ├── compressible_closed_heating/ Transient constant-mass heating
│   ├── compressible_nozzle/    Subsonic isentropic nozzle grids
│   ├── compressible_bump/      Subsonic/transonic/supersonic compressible-SIMPLE bump cases
│   ├── species_stefan_tube/    Binary analytical Stefan diffusion at three resolutions
│   ├── species_flux_correction/ Unequal-diffusivity analytical flux-closure checks
│   ├── species_diffusion/      Three-species transient analytical diffusion
│   ├── species_air_properties/ Ideal-gas and Wilke property verification
│   ├── acoustic_*/             Cavity, plane-wave, oblique convection, and absorption cases
│   ├── elastic_patch/          Exact plane-stress patch and primary/dual comparison
│   ├── elastic_shear_patch/    Exact simple-shear C0 patch test with CG/ICC
│   ├── elastic_rigid_body/     Unconstrained analytical rigid acceleration and mass/load checks
│   ├── elastic_cook/           Cook membrane primary/dual triangle/quadrilateral refinement
│   ├── elastic_longitudinal/   Analytical transient vibration and mesh/time refinement
│   ├── elastic_lame_cylinder/  Curved thick-walled-cylinder analytical pressure cases
│   ├── elastic_kirsch_hole/    Circular-hole stress-concentration refinement cases
│   ├── elastic_potential_mode/ Two-component analytical Navier-mode cases
│   ├── generate_elastic_meshes.py Reproducible elastic verification meshes and inputs
│   ├── validate_elastic.py     Original analytical/reference checks and other driver entries
│   ├── validate_elastic_extended.py Curved and fully 2D analytical stress/wave checks
│   ├── validate_elastic_primary.py Primary-element checks and median-dual comparisons
│   ├── cylinder_aeolian/       Transient cylinder flow to Curle-dipole acoustic propagation
│   ├── run_cylinder_aeolian.py Hybrid flow/source/acoustic workflow and plots
│   ├── cavity/                 Lid-driven cavity configuration and mesh
│   ├── backstep/               Backward-facing step configuration and mesh
│   ├── cylinder/               Flow-around-cylinder configuration and mesh
│   ├── plate_*/                Flat-plate cases for both turbulence models
│   └── elbow_*/                90-degree elbow cases for both models
├── reference/                 NASA and Enayet/Ansys comparison data
└── validation/               Turbulence report, metrics, data, and figures
```

Additional teaching material is under `textbook/` and `texbook-ppt/`. The median-dual elasticity formulation and its mixed-boundary notes are in `textbook/Chap5-3-structure-steady-dynamics.md`; the default primary-element \(C^0\) elastic algorithm and its finite-volume/finite-element distinction are derived in `textbook/Chap5-3a-structure-primary-element-c0.md`. `textbook/Chap5-4-acoustic.md` presents the corresponding primary-element acoustic weak form, mean-flow matrices, and natural-boundary decomposition, with median-dual equivalence notes. Final numerical evidence is in `validation/elastic_validation.md` and `validation/acoustic_validation.md`.

## Prerequisites

The supported build environment is WSL Ubuntu with:

- A C++17 compiler.
- GNU Make.
- MPICH providing `mpic++`.
- PETSc 3.21.0, including its KSP library and external-link configuration.
- Python 3 for mesh generation and validation.

The configured installation paths are:

```text
PETSc: /home/lwa/program/petsc-3.21.0
MPICH: /home/lwa/program/mpich-4.2.0
```

Python uses only the standard library. Gmsh is **not required** to run the supplied cases because their `.msh` files are already included. Gmsh is only needed if you want to generate independent meshes from your own geometry.

## Build and run in WSL

### 1. Configure the environment

From Git Bash, WSL commands may need `MSYS_NO_PATHCONV=1` so that Linux paths are not rewritten. Inside WSL, set:

```bash
export PETSC_DIR=/home/lwa/program/petsc-3.21.0
export PATH=/home/lwa/program/mpich-4.2.0/bin:/usr/local/bin:/usr/bin:/bin:/usr/sbin:/sbin
export LD_LIBRARY_PATH=/home/lwa/program/petsc-3.21.0/lib:/home/lwa/program/lapack-3.12.1/lib:/home/lwa/program/mpich-4.2.0/lib:${LD_LIBRARY_PATH:-}
```

Then enter the project directory. On the current machine it is:

```bash
cd "/mnt/d/LessonTeaching/计算多物理场/课件"
```

A non-interactive Bash invocation does not necessarily source the profile that normally defines these paths.

### 2. Build

```bash
make -j
```

The executable is created as:

```text
multiphysics
```

Object and dependency files are placed under `build/`. To use a different PETSc prefix:

```bash
make -j PETSC_DIR=/path/to/petsc
```

For a clean rebuild:

```bash
make clean
make -j
```

### 3. Run a case

Pass either a case directory or the full path to a `case.in` file:

```bash
./multiphysics cases/cavity
./multiphysics cases/backstep/case.in
./multiphysics cases/cylinder
./multiphysics cases/plate_k_epsilon
./multiphysics cases/plate_sst_k_omega
./multiphysics cases/elbow_k_epsilon
./multiphysics cases/elbow_sst_k_omega
./multiphysics cases/species_stefan_tube/medium
./multiphysics cases/species_flux_correction/medium
./multiphysics cases/species_diffusion/medium
./multiphysics cases/species_air_properties
./multiphysics cases/boussinesq_cavity/fine
./multiphysics cases/compressible_conduction
./multiphysics cases/compressible_closed_heating
./multiphysics cases/compressible_nozzle/fine
./multiphysics cases/compressible_bump/subsonic
./multiphysics cases/compressible_bump/transonic
./multiphysics cases/compressible_bump/supersonic
./multiphysics cases/acoustic_cavity
./multiphysics cases/acoustic_plane_wave
./multiphysics cases/acoustic_convected
./multiphysics cases/acoustic_oblique
./multiphysics cases/acoustic_absorbing
./multiphysics cases/elastic_patch
./multiphysics cases/elastic_shear_patch
./multiphysics cases/elastic_rigid_body
./multiphysics cases/elastic_cook
./multiphysics cases/elastic_longitudinal
./multiphysics cases/elastic_lame_cylinder
./multiphysics cases/elastic_kirsch_hole
./multiphysics cases/elastic_potential_mode
./multiphysics cases/neutron_attenuation
./multiphysics cases/neutron_sn_critical
./multiphysics cases/neutron_diffusion
./multiphysics cases/neutron_diffusion_two_group
./multiphysics cases/neutron_diffusion_marshak
```

Mesh and output paths in `case.in` are resolved relative to that case directory, not relative to the shell's working directory.

Run the solver directly, without `mpirun`; the current implementation intentionally rejects multi-rank execution rather than allowing independent ranks to overwrite the same output.

### Make targets

| Command | Purpose |
|---|---|
| `make` or `make -j` | Build `multiphysics`. |
| `make meshes` | Regenerate all supplied Gmsh meshes. This overwrites the generated `.msh` files. |
| `make validate` | Run all laminar regressions and the complete plate/elbow turbulence matrix. |
| `make validate-turbulence` | Run both models at all plate/elbow resolutions, check conservation and accuracy, and generate comparison data and SVG plots. |
| `make validate-acoustic` | Run 25 primary-element cavity/plane-wave/oblique/pulse cases and median-dual comparisons, check errors/reflection, and generate metrics and SVG plots. |
| `make validate-elastic` | Run 31 primary-element patch/Cook/curved/transient/new analytical cases and median-dual comparisons, then generate metrics and SVG plots. |
| `make validate-multispecies` | Run ten species/property cases, check analytical errors, grid order, conservation, and generate metrics and SVG plots. |
| `make validate-thermal` | Run the thermal and nozzle cases plus subsonic, transonic, and supersonic bump flows. |
| `make validate-bump` | Run the three compressible-SIMPLE circular-arc bump regimes and reference comparisons. |
| `make validate-neutron` | Run eight analytical/conservation neutronics cases and generate metrics, a report, and SVG distribution plots. |
| `make cylinder-aeolian` | Run transient `Re = 150` cylinder flow, construct a Curle dipole from its force history, propagate the sound, and plot the results. |
| `make clean` | Remove the executable and `build/`. It does not remove case results or `validation/`. |

## Testing and the CMake build

The Makefile remains the primary build. A CMake build (library `mpcore` + `multiphysics` + tests) is provided for tests and IDE use; it builds out of tree and does not touch `./build` or `./multiphysics`.

```bash
export PETSC_DIR=/path/to/petsc-prefix          # prefix install: contains lib/pkgconfig/PETSc.pc
cmake -S . -B build-cmake -DCMAKE_CXX_COMPILER=mpicxx
cmake --build build-cmake -j
ctest --test-dir build-cmake --output-on-failure
```

| Test | Label | What it checks |
|---|---|---|
| `test_config` | unit | `case.in` parsing, typed accessors, unused-key tracking and "did you mean" hints |
| `test_mesh` | unit | owner/neighbour ordering, `faceSigns`, closed-cell identity, areas, weights, ALE `recomputeGeometry` |
| `test_gradient` | unit | Green–Gauss and least-squares exactness on linear fields, vector gradients, Barth–Jespersen bounds |
| `test_time_derivative` | unit | Euler/BDF2 coefficients, BDF2 start-up, consistency and quadratic exactness |
| `test_element_kernel` | unit | shape functions / gradients of the shared FE kernel (partition of unity, linear exactness, inverse mapping on skewed quads) |
| `test_newmark` | unit | Newmark coefficients and the effective-matrix cache |
| `test_state_registry` | unit | `StateRegistry` capture/apply/rollback semantics |
| `test_coupling_kernel` | unit | order of snapshot / restore / commit calls of `CouplingKernel`, iteration cap, Aitken reset, `TimeSchedule` |
| `config_unused_key_warning` | unit | the solver prints a warning for a misspelled setting and stays quiet for a clean case |
| `metrics_vs_baseline` | regression | `validation/*_metrics.csv` against `tests/regression/baseline/` (rtol 1e-6) |

Unit tests use a tiny header-only harness (`tests/TestHarness.hpp`); add a test by creating `tests/test_<name>.cpp` with `TEST(name) { CHECK(...); }` and re-running CMake.

**Regression baseline.** After changing the code, re-run the validation drivers (`make validate-*`, or configure with `-DMP_REGRESSION_CASES=ON` and run `ctest -L slow`) and then `ctest -R metrics_vs_baseline`. A refactoring PR should leave every metric unchanged. When a change is intentional, refresh the baseline with
`python3 tests/regression/compare_metrics.py --baseline tests/regression/baseline --current validation --update` and commit it together with the explanation.

**Unused-setting warnings.** Every `case.in` (and each sub-case file of a coupled case) is audited at the end of a run: keys that were never read are listed on stderr, with a suggestion when a similar key was looked up and defaulted:

```text
Warning: 1 setting(s) in cases/x/case.in were never read in this run (typo, or option of a disabled module):
  velocty_relaxation   (did you mean 'velocity_relaxation'?)
```

**Structure-only refactorings (bit-identity guard).** `tests/regression/compare_cases.py` runs every case under `cases/` with two binaries (reference and candidate) on scratch copies and compares stdout (paths normalised), stderr, exit status and every written file byte by byte:

```bash
python3 tests/regression/compare_cases.py --old /path/to/reference/multiphysics --new build-cmake/multiphysics --jobs 8 --timeout 60
```

Keep a frozen copy of the reference binary (not the one you keep rebuilding). Changes such as the `ElementKernel`/`Newmark` extraction, `StateRegistry`, and the `CouplingKernel` migration were accepted only when this comparison reported zero differences. With `-std=c++17` (no FMA contraction) a refactoring that preserves expression order is expected to be bit-identical.

**Coupling kernel.** `src/coupling/CouplingKernel.*` owns the partitioned loop (snapshot, restore, Aitken relaxation, commit); `CoupledPhysics.hpp` adapts the solvers to one `snapshot/restore/trialStep/steadyStep/commit` interface; `CouplingSchemes.hpp` holds the physics-specific part of each mode (CHT, FSI, structure–acoustic, MSR transient, shared `ChtInterface`). A new coupling mode implements a `CouplingScheme` (`iterate()` returns whether it has converged) instead of re-writing the loop.

The warning never changes results. A key that is legitimately ignored in some mode (for example `dt` of a sub-case inside a coupled run) also appears here; this is intentional because it is a silent override.

## Case configuration

A case is defined by a `case.in` file. Settings use `key = value`; `#` starts a comment. Boundary sections use the Gmsh physical name:

```ini
[boundary.top]
velocity = fixedValue 1 0
pressure = zeroGradient
```

### Main settings

| Setting | Default | Meaning |
|---|---:|---|
| `physics` | `flow` | `flow` for cell-centered SIMPLE, `acoustic` for nodal acoustics, `elastic` for nodal linear elasticity, or `neutron` for cell-centered neutronics. |
| `flow_model` | `incompressible` | `incompressible`, `boussinesq`, or `compressible` (pressure-based ideal-gas SIMPLE). |
| `mesh` | required | Gmsh file, relative to the case directory unless absolute. |
| `output` | `results/flow.plt` | Tecplot output path. |
| `time_scheme` | `steady` | Flow: `steady`, `euler`, `backward_euler`, or `bdf2`. See the acoustic section for its schemes. |
| `density` | `1.0` | Constant density \(\rho\). Must be positive. |
| `viscosity` | `0.01` | Constant dynamic viscosity \(\mu\). |
| `initial_velocity` | `0 0` | Initial cell velocity, two components. |
| `initial_pressure` | `0.0` (`101325` compressible) | Initial pressure; compressible cases use positive absolute pressure. |
| `initial_temperature` | `300` | Initial absolute temperature for thermal models. |
| `turbulence_model` | `laminar` | `laminar`, `k_epsilon`, or `sst_k_omega`. |
| `initial_k` | `1e-6` | Initial turbulent kinetic energy; must exceed its floor. |
| `initial_epsilon` | `1e-6` | Initial dissipation for `k_epsilon`. |
| `initial_omega` | `1.0` | Initial specific dissipation for SST. |
| `turbulence_relaxation` | `0.5` | Under-relaxation for turbulence equations in `(0,1]`. |
| `turbulence_tolerance` | value of `tolerance` | Maximum normalized turbulence update. |
| `turbulence_ksp` | `bcgs` | PETSc KSP type for turbulence transport. |
| `turbulence_pc` | `ilu` | PETSc preconditioner for turbulence transport. |
| `maximum_eddy_viscosity_ratio` | `1000` | Numerical \(\mu_t/\mu\) safeguard for standard \(k\)-\(\varepsilon\). |
| `body_force` | `0 0` | Body force per unit mass, two components. |
| `gradient` | `least_squares` | `least_squares`/`lsq` or `gauss`/`green_gauss`. |
| `gradient_limiter` | `none` | `none` or `barth_jespersen` (`barth-jespersen` and `bj` are aliases), applied to convective reconstruction. |
| `velocity_relaxation` | `0.7` | Momentum under-relaxation in `(0,1]`. |
| `pressure_relaxation` | `0.3` | Pressure under-relaxation in `(0,1]`. |
| `maximum_iterations` | `2000` steady, `100` transient | Maximum SIMPLE iterations per steady solve or time step. |
| `tolerance` | `1e-6` | Maximum absolute velocity and pressure-update tolerance. |
| `continuity_tolerance` | `1e-8` | Maximum absolute cell mass-imbalance tolerance. |
| `linear_tolerance` | `1e-9` | PETSc relative linear residual tolerance. |
| `linear_absolute_tolerance` | `1e-12` | PETSc absolute linear residual tolerance. |
| `maximum_linear_iterations` | `1000` | Maximum iterations for each PETSc solve. |
| `momentum_ksp` | `bcgs` | PETSc KSP type for both momentum components. |
| `momentum_pc` | `ilu` | PETSc preconditioner for momentum. |
| `pressure_ksp` | `cg` | PETSc KSP type for pressure correction. |
| `pressure_pc` | `icc` | PETSc preconditioner for pressure correction. |
| `log_interval` | `10` | SIMPLE console-output interval. |

The outer `tolerance` and `continuity_tolerance` are absolute quantities. They should be reconsidered if the mesh, density, velocity scale, or units change substantially.

### Thermal and compressible settings

| Setting | Default | Meaning |
|---|---:|---|
| `material_model` | `constant` | Use `constant` for Boussinesq or `ideal_gas` for compressible flow. |
| `thermal_expansion` | `0` | Boussinesq \(\beta\) in 1/K; required to be positive. |
| `reference_temperature` | `initial_temperature` | \(T_0\) in the Boussinesq buoyancy source. |
| `gravity` | `0 0` | Gravity vector. Boussinesq pressure is hydrostatically modified; compressible flow applies \(\rho\mathbf g\) directly. |
| `thermal_conductivity` | `0` | Molecular conductivity \(k\) in W/(m K). |
| `specific_heat` | `0` | Constant \(c_p\) in J/(kg K); must be positive for energy transport. |
| `gas_constant` | `287` | Specific gas constant \(R\) for the single-component ideal gas. |
| `heat_source` | `0` | Uniform volumetric heat source in W/m³. |
| `viscous_dissipation` | `true` compressible, `false` Boussinesq | Include viscous dissipation in energy. |
| `energy_relaxation` | `0.7` | Energy-equation under-relaxation in `(0,1]`. |
| `turbulent_prandtl` | `0.9` | Turbulent Prandtl number for Boussinesq/RANS heat transport. |
| `energy_tolerance` | `tolerance` | Maximum absolute temperature update in K. |
| `density_tolerance` | `tolerance` | Maximum absolute density update in kg/m³ for compressible convergence. |
| `energy_ksp`, `energy_pc` | `bcgs`, `ilu` | Linear solver and preconditioner for energy. |

Every patch in a thermal case needs a `temperature` entry:

| Syntax | Behaviour |
|---|---|
| `temperature = fixedValue T` | Fixed positive absolute temperature in K. |
| `temperature = zeroGradient` | Zero normal temperature gradient; `adiabatic` is an alias. |
| `temperature = fixedHeatFlux q` | Prescribed heat flux in W/m², positive into the fluid. |

For compressible flow, `initial_pressure` and every `pressure = fixedValue ...` are absolute pressures in Pa. A steady compressible case requires at least one fixed-pressure boundary. Compressible mode currently supports laminar single-component ideal gas only; Boussinesq mode uses the existing laminar/RANS models with constant reference density.

### Transient settings

| Setting | Default | Meaning |
|---|---:|---|
| `dt` | `0.01` | Time-step size. |
| `end_time` | `1.0` | Physical end time. |
| `maximum_steps` | `1000000` | Safety limit on the number of time steps. |
| `allow_incomplete_time_steps` | `false` | Allow limited-iteration intermediate steps for transient-to-steady calculations. |
| `final_maximum_iterations` | `maximum_iterations` | Required fully converged iteration budget for the final step. |
| `restart` | disabled | Optional Tecplot file providing cell-centered `U`, `p`, and `T`, relative to the case directory. |
| `output_interval` | `10` | Write a Tecplot file every this many steps. |
| `force_patch` | disabled | Physical patch on which to integrate pressure and viscous force. |
| `force_output` | `results/forces.csv` | Force-history CSV path when `force_patch` is set. |
| `force_reference_velocity` | `1.0` | Reference velocity for `Cd` and `Cl`. |
| `force_reference_length` | `1.0` | Reference length/span for `Cd` and `Cl`. |
| `output_vorticity` | `false` | Add cell-centered `dv/dx - du/dy` to Tecplot output. |

The final step is shortened if necessary to finish exactly at `end_time`. Constant-step BDF2 is intended for a fixed `dt`; variable-step BDF2 coefficients are not yet implemented. Force histories include total, pressure, and viscous components. Coefficients use `0.5 * density * force_reference_velocity^2 * force_reference_length` as their normalization.

### Cavity example

```ini
mesh = mesh/cavity.msh
output = results/cavity.plt

time_scheme = steady
density = 1.0
viscosity = 0.01
gradient = least_squares

velocity_relaxation = 0.7
pressure_relaxation = 0.3
maximum_iterations = 3000
tolerance = 1.0e-6
continuity_tolerance = 1.0e-8
linear_tolerance = 1.0e-9
linear_absolute_tolerance = 1.0e-12
maximum_linear_iterations = 1000
log_interval = 25

[boundary.top]
velocity = fixedValue 1 0
pressure = zeroGradient

[boundary.walls]
velocity = noSlip
pressure = zeroGradient
```

## Boundary conditions

For flow cases, every Gmsh physical boundary patch must have both a `velocity` and a `pressure` entry. Acoustic patches require only their acoustic `pressure` entry, as described below. Patch names in `case.in` must exactly match the mesh's physical names, including case.

### Velocity conditions

| Syntax | Behaviour |
|---|---|
| `velocity = fixedValue ux uy` | Prescribed boundary velocity vector. |
| `velocity = noSlip` | Zero velocity at the boundary. |
| `velocity = zeroGradient` | Extrapolated velocity; normally paired with fixed pressure at an outlet. |
| `velocity = slip` | Free-slip/symmetry treatment with zero face-normal mass flux. |
| `velocity = symmetry` | Alias for `slip`. |
| `velocity = parabolic meanVelocity` | X-directed parabolic profile on a vertical inlet. |
| `velocity = parabolicX meanVelocity` | Explicit alias for `parabolic`. |

For a vertical inlet with \(y\) normalized between its endpoints as \(\eta\), the parabolic condition is

$$
u=6U_{\mathrm{mean}}\eta(1-\eta),\qquad v=0.
$$

Thus `meanVelocity` is the profile's mean value, not its centreline maximum.

### Pressure conditions

| Syntax | Behaviour |
|---|---|
| `pressure = fixedValue p` | Prescribed pressure and zero boundary pressure correction. |
| `pressure = zeroGradient` | Zero normal pressure-gradient boundary condition. |

A common open-boundary combination is:

```ini
[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0
```

For a closed flow such as the cavity, all pressure boundaries can be `zeroGradient`; the solver then supplies the required discrete pressure reference.

## Material and multispecies configuration

For single-component compressible flow, use `flow_model = compressible` and `material_model = ideal_gas` without a `species` list; `gas_constant`, `specific_heat`, `thermal_conductivity`, and `viscosity` define the fluid. For inert multispecies transport, set `material_model = ideal_gas`, provide a `species` list, and set `species_model = transport`. In the latter passive module, the legacy `density` and `viscosity` settings remain the constant carrier properties used by momentum, continuity, and species convection. `flow_coupling = passive` is the only currently implemented species coupling. `temperature` and `thermo_pressure` are the passive material temperature and absolute thermodynamic pressure; `thermo_pressure` is not the incompressible SIMPLE gauge pressure.

| Setting | Default | Meaning |
|---|---:|---|
| `material_model` | `constant` | `constant`, `ideal_gas`, or `volume_fraction_mixture`. The last currently provides a property API only. |
| `species_model` | `none` | `none` or `transport`. |
| `flow_coupling` | `passive` | Passive constant-density/viscosity coupling; other values are rejected. |
| `species` | required for mixtures | Space-separated unique names; use letters, digits, and underscores, starting with a letter or underscore. |
| `diffusion_model` | `constant` | `constant` per-species diffusivities or `mixture_averaged` binary-pair mixing. |
| `temperature` | `300` | Constant material temperature in K; no energy equation is solved. |
| `thermo_pressure` | `101325` | Absolute pressure in Pa for the ideal-gas equation of state. |
| `initial_mass_fractions` | required | One non-negative value per species, summing to one within `1e-8`. |
| `species_relaxation` | `0.7` | Species linear-equation under-relaxation in `(0,1]`. |
| `turbulent_schmidt` | `0.7` | Turbulent Schmidt number; adds `mu_t/Sc_t` to each species diffusion coefficient. |
| `species_tolerance` | `tolerance` | Maximum absolute mass-fraction update. |
| `species_composition_tolerance` | `1e-8` | Allowed sum-closure error and bound tolerance at outer convergence. |
| `species_ksp`, `species_pc` | `bcgs`, `ilu` | Linear solver and preconditioner shared by the species solves. |
| `multiphase_model` | `none` | `vof`, `asm`, `euler_euler`, or `dpm` select interfaces that currently throw an explicit not-implemented exception. |

Each `[species.NAME]` section requires SI-valued `molar_mass` (kg/mol), `viscosity` (Pa s), `thermal_conductivity` (W/(m K)), `specific_heat` (J/(kg K)), and `diffusivity` (m²/s). For `diffusion_model = mixture_averaged`, every upper-triangular binary pair is also required. Pair settings use the first species as a section name:

```ini
material_model = ideal_gas
species_model = transport
flow_coupling = passive
species = N2 O2
diffusion_model = mixture_averaged
temperature = 300
thermo_pressure = 101325
density = 1.1719579191113527
viscosity = 1.8188965989347983e-5
initial_mass_fractions = 0.7670824885424203 0.23291751145757966
species_relaxation = 1.0
turbulent_schmidt = 0.7

[species.N2]
molar_mass = 0.0280134
viscosity = 1.76e-5
thermal_conductivity = 0.0259
specific_heat = 1040
diffusivity = 2.0e-5

[species.O2]
molar_mass = 0.0319988
viscosity = 2.04e-5
thermal_conductivity = 0.0266
specific_heat = 918
diffusivity = 2.0e-5

[binary_diffusion.N2]
O2 = 2.0e-5
```

Every flow boundary patch additionally needs one composition condition:

```ini
[boundary.inlet]
velocity = fixedValue 0.001 0
pressure = zeroGradient
mass_fractions = fixedValue 0.7670824885424203 0.23291751145757966

[boundary.outlet]
velocity = zeroGradient
pressure = fixedValue 0
mass_fractions = zeroGradient
```

All species on a patch share either `fixedValue` or `zeroGradient`; fixed values must sum to one. Zero-gradient outlets with substantial reverse flow need a more complete backflow treatment and are not a general outflow boundary model.

`VolumeFractionMixture` independently implements volume-weighted density, viscosity and thermal conductivity, and mass-weighted heat capacity from `phases` and `[phase.NAME]` data. It is available to future multiphase implementations; selecting it in the current executable without an active multiphase model is rejected. The full mathematical formulation and module ownership are documented in `textbook/Chap5-2-SIMPLE-scheme-multiphase-multispecies.md`, sections 5.11.7–5.11.9.

## Acoustic configuration

Select the nodal mixed-grid solver with `physics = acoustic`. The default `primary_element` mode integrates the convected pressure-wave weak form on the original cells with shared-nodal \(C^0\) pressure, as derived in `textbook/Chap5-4-acoustic.md`; this is a \(P_1/Q_1\) Galerkin formulation, not a cell-centered pressure FVM. `median_dual` retains the former node-centered dual-face fluxes. Neither mode is the cell-centered SIMPLE discretization. Implementation notes are in `src/acoustic/IMPLEMENTATION_PLAN.md`.

### Main acoustic settings

| Setting | Default | Meaning |
|---|---:|---|
| `density` | `1.0` | Uniform background density; must be positive. |
| `acoustic_discretization` | `primary_element` | `primary_element` for original-element \(C^0\) integration (`primary`, `element`, and `finite_element` aliases), or `median_dual` for nodal dual-face fluxes (`dual` and `node_centered` aliases). |
| `sound_speed` | `1.0` | Uniform background sound speed \(c_0\); must be positive. |
| `mean_velocity` | `0 0` | Uniform background velocity; `|u0| < c0` is required. |
| `time_scheme` | `newmark` | `newmark` or `central_difference` (`central`/`explicit` aliases). |
| `newmark_beta` | `0.25` | Newmark displacement coefficient; must be positive. |
| `newmark_gamma` | `0.5` | Newmark velocity coefficient; must be positive. |
| `dt` | automatic | Target maximum time step. If zero/negative, computed from `cfl`. |
| `cfl` | `0.4` | Automatic-step Courant factor using minimum element edge and `c0 + |u0|`. |
| `end_time` | `1.0` | Physical end time. The solver uses equal steps `end_time/ceil(end_time/dt)`. |
| `output_interval` | final step | Write numbered Tecplot files every this many steps and at the final step. |
| `probe_position` | disabled | Two coordinates; the nearest node is written to `<stem>_probe.csv`. |
| `probe_positions` | disabled | Space-separated `x y` pairs; all nearest-node histories are written to `<stem>_probes.csv`. |
| `acoustic_ksp` | `bcgs` | PETSc KSP for non-diagonal acoustic systems. |
| `acoustic_pc` | `ilu` | PETSc preconditioner for non-diagonal acoustic systems. |
| `linear_tolerance` | `1e-10` | PETSc relative residual tolerance. |
| `linear_absolute_tolerance` | `1e-13` | PETSc absolute residual tolerance. |
| `maximum_linear_iterations` | `1000` | Maximum PETSc iterations per time step. |

### Initial conditions and sources

`initial_condition` accepts `zero`, `cavity_mode`, `plane_wave`, or `gaussian_pulse`. Relevant settings are:

| Setting | Default | Meaning |
|---|---:|---|
| `initial_amplitude` | `1.0` | Pressure amplitude for the selected analytical field. |
| `initial_pressure` | `0.0` | Uniform pressure for `zero`. |
| `initial_pressure_rate` | `0.0` | Uniform initial pressure rate; also used by `cavity_mode`. |
| `mode_indices` | `2 1` | Non-negative integer cavity-mode indices, not both zero. Domain extents are inferred from the mesh. |
| `wave_direction` | `1 0` | Plane-wave or pulse propagation direction; normalized internally. |
| `wave_number` | `2*pi` | Plane-wave wavenumber magnitude. `omega = c0 |k| + u0·k`. |
| `wave_phase` | `0.0` | Plane-wave initial phase in radians. |
| `gaussian_center` | domain center | Two coordinates for the directed pulse center. |
| `gaussian_width` | `0.1` | Gaussian standard deviation; must be positive. |
| `source_type` | `none`/`harmonic` | `none`, `harmonic` monopole, or `flow_dipole` from a force-history CSV. Defaults to `harmonic` when `source_amplitude` is nonzero. |
| `source_amplitude` | `0.0` | Integrated harmonic source amplitude; zero disables the source. |
| `source_file` | required for `flow_dipole` | CSV with increasing `time`, `force_x`, and `force_y` columns, relative to the case directory. |
| `source_scale` | `1.0` | Multiplier applied to the flow-force history. |
| `source_ramp_time` | `0.0` | Cosine startup-ramp duration; zero disables ramping. |
| `source_position` | domain center | Gaussian source center. |
| `source_width` | `0.1` | Gaussian source standard deviation. |
| `source_frequency` | `1.0` | Harmonic source frequency in cycles per unit time. |
| `source_phase` | `0.0` | Harmonic source phase in radians. |

The Gaussian source is normalized over nodal dual areas so its discrete weights sum to one. The directed Gaussian pulse uses `p_t = -(c0 + u0·n) n·grad(p)` initially. For `flow_dipole`, the implementation evaluates `div(F g / rho)`, where `F` is the force of the fluid on the body and the force of the body on the fluid is `-F`. `cases/run_cylinder_aeolian.py` supplies this convention after mean removal. If `end_time` is omitted for a flow dipole, the last source timestamp determines it.

### Acoustic boundaries

Every physical patch needs one `pressure` entry:

```ini
[boundary.left]
pressure = planeWave

[boundary.right]
pressure = absorbing

[boundary.bottom]
pressure = rigid

[boundary.top]
pressure = fixedValue 0
```

- `rigid` (`hardWall`, `wall`, and `zeroGradient` aliases): zero normal acoustic flux.
- `absorbing` (`nonreflecting`/`impedance` aliases): local outgoing characteristic relation \(p_t/(c_0+U_n)+p_n=0\). The weak natural flux is split into row-sum-lumped normal damping and mean-flow tangential stiffness; primary-element edge integration uses \(N_a=1/2\) at the midpoint. It is exact only in the normal-incidence cases for which it is derived; oblique and near-field reflection must be assessed separately.
- `fixedValue p`: prescribed constant pressure with degree-of-freedom elimination.
- `planeWave`: prescribed analytical pressure using the global wave settings; also provides consistent initial boundary rates/accelerations.

### Cavity example

```ini
physics = acoustic
acoustic_discretization = primary_element
mesh = mesh/medium_mixed.msh
output = results/cavity.plt
density = 1.0
sound_speed = 1.0
mean_velocity = 0 0
time_scheme = central_difference
dt = 0.005
end_time = 1.4142135623730951
initial_condition = cavity_mode
mode_indices = 2 1
probe_position = 0.25 0.25

[boundary.left]
pressure = rigid
[boundary.right]
pressure = rigid
[boundary.bottom]
pressure = rigid
[boundary.top]
pressure = rigid
```

Acoustic Tecplot zones contain nodal `p`, `p_t`, `p_tt`, and `nodal_area`. In primary-element mode this is \(\sum_e\int_eN_a\,dA\); in median-dual mode it is the true dual area. `dual_area` is retained as a compatibility alias. Each run also writes `<stem>_summary.csv` with pressure extrema, quadratic energy, linear diagnostics, Courant number, discretization, nodal-area sum, and stiffness asymmetry, plus `<stem>_geometry.csv` with integrated-area closure (`integrated_area_sum`, with legacy `subarea_sum` alias) and `sum(grad N)` checks.

## Elastic configuration

Select the small-strain solver with `physics = elastic` (`elasticity` and `solid` are aliases). The default `primary_element` formulation integrates the \(C^0\) nodal weak form on the original triangles/quadrilaterals as derived in `textbook/Chap5-3a-structure-primary-element-c0.md`; this is mathematically the \(P_1/Q_1\) displacement-finite-element Galerkin operator, not a cell-centered displacement FVM. `median_dual` retains the node-centered flux formulation of `textbook/Chap5-3-structure-steady-dynamics.md`. Neither mode is the cell-centered SIMPLE discretization. All inputs use SI units.

### Material and analysis settings

| Setting | Default | Meaning |
|---|---:|---|
| `youngs_modulus` | `1.0` | Young's modulus \(E\), required positive. `elastic_modulus` is an alias. |
| `poisson_ratio` | `0.0` | Poisson's ratio \(\nu\), required in `(-1, 0.5)`. |
| `density` | `1.0` | Material density, required positive even though it does not affect a static result. |
| `thickness` | `1.0` | Uniform out-of-plane thickness multiplying mass, stiffness, and integrated loads. |
| `elastic_discretization` | `primary_element` | `primary_element` for original-element \(C^0\) domain integration (`primary`, `element`, and `finite_element` aliases), or `median_dual` for nodal dual-face fluxes (`dual` and `node_centered` aliases). |
| `plane_condition` | `plane_stress` | `plane_stress` or `plane_strain`; selects the correct two-dimensional elastic matrix. |
| `body_force` | `0 0` | Uniform body force per unit volume, not per unit mass. |
| `time_scheme` | `steady` | `steady` for \(Kd=F\), or `newmark` for transient dynamics. `static` and `dynamic` are aliases. |
| `newmark_beta` | `0.25` | Positive Newmark displacement coefficient. |
| `newmark_gamma` | `0.5` | Positive Newmark velocity coefficient. |
| `rayleigh_mass` | `0.0` | Non-negative \(\alpha_M\) in \(C=\alpha_M M+\beta_K K\). |
| `rayleigh_stiffness` | `0.0` | Non-negative \(\beta_K\) in the Rayleigh damping matrix. |
| `dt` | `0.01` | Target transient time step. The solver uses equal steps `end_time/ceil(end_time/dt)`. |
| `end_time` | `1.0` | Positive physical transient end time. |
| `maximum_steps` | `1000000` | Transient step-count safety limit. |
| `output_interval` | final step | Write numbered Tecplot fields every this many steps and at the final step. |
| `log_interval` | `100` | Transient console-output interval. |
| `elastic_ksp`, `elastic_pc` | `cg`, `icc` (primary); `bcgs`, `ilu` (dual) | PETSc solver/preconditioner. `preonly`/`lu` selects a sequential direct solve. |
| `linear_tolerance` | `1e-11` | PETSc relative residual tolerance for iterative solves. |
| `linear_absolute_tolerance` | `1e-13` | PETSc absolute residual tolerance. |
| `maximum_linear_iterations` | `2000` | Maximum PETSc iterations per static solve or time step. |

Average acceleration (`beta = 0.25`, `gamma = 0.5`) is the default. Unconditional stability does not remove the need to resolve the highest relevant modal frequency. Primary-element matrices use full \(2\times2\) Gauss integration on Q4 cells and row-sum-lumped consistent mass; they are symmetric positive definite after adequate constraints. Distorted-quadrilateral dual-flux matrices can be non-symmetric, so do not select CG/ICC for `median_dual` without first establishing symmetry and positive definiteness.

### Elastic boundaries

Every physical patch requires a `displacement` entry. `traction` and `pressure` are optional and mutually exclusive; omitted values mean zero natural traction.

| Syntax | Behaviour |
|---|---|
| `displacement = free` | No displacement constraint. `tractionFree`/`zeroTraction` aliases are accepted. |
| `displacement = clamped` | Zero `u_x` and `u_y`. `fixed` is an alias. |
| `displacement = fixedValue ux uy` | Prescribe both constant displacement components. `fixedDisplacement` is an alias. |
| `displacement = rollerX` | Prescribe `u_x = 0` and leave `t_y` natural. `symmetryX`/`fixedX` are aliases. |
| `displacement = rollerY` | Prescribe `u_y = 0` and leave `t_x` natural. `symmetryY`/`fixedY` are aliases. |
| `traction = tx ty` | Uniform outward-boundary traction vector. `traction = constant tx ty` is equivalent. |
| `traction = kirsch S a cx cy` | Kirsch traction for remote x-tension `S` around a hole of radius `a` centred at `(cx,cy)`. The centre defaults to `(0,0)` if omitted. This is a specialized verification boundary, not a general load-expression parser. |
| `pressure = p` | Uniform pressure giving \(t=-p n\), where `n` is the structure's outward normal. |

Constraints are eliminated component by component, so roller/symmetry boundaries do not require a single global displacement/traction partition. At patch intersections, repeated equal displacement values are accepted and conflicting values are rejected. Uniform boundary loads are integrated with half of each straight edge assigned to each endpoint. Reaction recovery uses the original unconstrained equation:

\[
R_{support}=M a+C v+K u-F_{applied}
\]

on constrained degrees of freedom. Prescribed displacements are currently constant in time, and their velocity/acceleration constraints are zero. Time-dependent essential boundary motion is not yet implemented.

### Elastic initial and load histories

`initial_displacement = ux uy` and `initial_velocity = vx vy` specify uniform initial vectors. `initial_condition` accepts:

- `zero` (or `constant`): use those uniform vectors, with zero defaults;
- `longitudinal_mode`: initialize \(u_x=A\sin(k_m x)\), \(u_y=v=0\), where \(k_m=(m-1/2)\pi/L_x\), using `initial_amplitude` for \(A\) and positive integer `mode_number` for \(m\). This is a fixed–free verification mode based on the mesh bounding box.
- `potential_mode`: initialize the two-component irrotational Navier mode \(u_x=A\sin(k_xx)\cos(k_yy)\), \(u_y=A(k_y/k_x)\cos(k_xx)\sin(k_yy)\), with zero initial velocity. Positive integer `mode_indices = m n` define \(k_x=m\pi/L_x\) and \(k_y=n\pi/L_y\). It is compatible with x/y roller boundaries and has \(\omega^2=(\lambda+2\mu)(k_x^2+k_y^2)/\rho\).

The initial acceleration on free degrees of freedom is computed from \(M a_0=F(0)-C v_0-K u_0\), not arbitrarily set to zero.

`load_time_function` applies one common multiplier to body force, traction, and pressure:

| Value | Multiplier |
|---|---|
| `constant` | One. |
| `ramp` | Smooth \(0.5[1-\cos(\pi t/T_r)]\) up to `load_ramp_time` \(T_r\), then one. |
| `harmonic` | \(\sin(2\pi f t+\phi)\), using `load_frequency` and `load_phase`. |
| `ramped_harmonic` | Product of the smooth ramp and harmonic multiplier. |

The defaults are `load_frequency = 1`, `load_phase = 0`, and `load_ramp_time = 0`. A zero ramp time disables ramping.

### Elastic example

```ini
physics = elastic
elastic_discretization = primary_element
mesh = mesh/medium.msh
output = results/solid.plt
time_scheme = newmark
youngs_modulus = 100.0
poisson_ratio = 0.25
density = 1.0
thickness = 1.0
plane_condition = plane_strain
dt = 0.005
end_time = 1.0
elastic_ksp = preonly
elastic_pc = lu
probe_position = 2.0 0.25

[boundary.left]
displacement = clamped
[boundary.right]
displacement = free
traction = 1000.0 0.0
[boundary.bottom]
displacement = rollerY
[boundary.top]
displacement = rollerY
```

For a static solve, the configured Tecplot file is written directly. Transient zones are numbered by step. Nodal fields include displacement, velocity, acceleration, displacement magnitude, area-smoothed stresses/von Mises stress, and `nodal_area`. In `primary_element` mode this is \(\sum_e\int_eN_a\,dA\); in `median_dual` mode it is the actual dual area. The `dual_area` name is retained as a compatibility alias in both modes. Plane-strain von Mises stress includes \(\sigma_{zz}=\lambda(\varepsilon_{xx}+\varepsilon_{yy})\).

Companion files use the output stem:

- `_summary.csv`: time, displacement extrema, kinetic/strain/total energy, free-degree-of-freedom residual, applied/reaction force sums, PETSc diagnostics, discretization, stiffness asymmetry, nodal-area sum, and total mass;
- `_cells.csv`: raw cell-centre engineering strains, stresses, and von Mises stress without nodal smoothing;
- `_reactions.csv`: constrained nodes, reaction components, and displacements;
- `_geometry.csv`: element area/quadrature closure (`integrated_area_sum`, with legacy `subarea_sum` alias) and shape-gradient partition checks;
- `_probe.csv` and `_probes.csv`: nearest-node transient state histories for `probe_position` or space-separated `probe_positions` coordinate pairs.

## Neutron configuration

Select the steady cell-centered neutronics solver with `physics = neutron`. The governing equations and FVM coefficients are derived in `textbook/Chap5-5-neutron.md`.

### Main neutron settings

| Setting | Default | Meaning |
|---|---:|---|
| `neutron_model` | `sn` | `sn`/`transport` for discrete ordinates or `diffusion` for multigroup diffusion. |
| `problem_type` | `eigenvalue` | `eigenvalue` for \(k_{\mathrm{eff}}\) or `fixed_source`. |
| `energy_groups` | `1` | Number of neutron energy groups. |
| `sn_polar` | `2` | Even Gauss–Legendre polar order, at least 2. |
| `sn_azimuth` | `4` | Uniform azimuthal direction count; must be a multiple of 4. |
| `initial_flux` | `1.0` | Initial scalar flux; angular flux starts isotropically. Eigenvalue problems require a positive value. |
| `target_power` | `0.0` | If positive, normalize an eigenvalue solution to this total fission power; otherwise normalize its mean total scalar flux to one. |
| `maximum_iterations` | `100` | Maximum fixed-source or power iterations. |
| `maximum_source_iterations` | `100` | Maximum scattering/source iterations per \(S_N\) outer solve. |
| `tolerance` | `1e-8` | Normalized flux-shape convergence tolerance. |
| `eigen_tolerance` | `1e-10` | Relative \(k_{\mathrm{eff}}\) update tolerance. |
| `source_tolerance` | `1e-9` | Inner \(S_N\) scattering-source tolerance. |
| `balance_tolerance` | `1e-8` | Independent particle-balance and reaction-rate eigenvalue tolerance. |
| `linear_solver`, `preconditioner` | `gmres`, `ilu` | PETSc KSP and preconditioner used for every angular or multigroup system. |
| `linear_tolerance` | `1e-10` | PETSc relative residual tolerance. |
| `linear_absolute_tolerance` | `1e-12` | PETSc absolute residual tolerance. |
| `maximum_linear_iterations` | `1000` | Maximum iterations per PETSc solve. |
| `log_interval` | `1` | Console-output interval for outer iterations. |

### Materials and regions

Define one or more named materials. Values can be a scalar replicated over groups or a space-separated list with `energy_groups` entries. Cross sections and diffusion coefficients must use consistent units; the solver does not convert cm, m, barn, or energy-release units.

```ini
energy_groups = 2
materials = fuel reflector
default_material = reflector
regions = fuel_block

[material.fuel]
sigma_total = 1.2 2.0
sigma_absorption = 1.0 2.0
sigma_fission = 0.5 1.0
nu = 16.0 40.0
chi = 0.8 0.2
scattering = 0.0 0.0 0.2 0.0
diffusion_coefficient = 1.0 0.5
energy_release = 2.0 2.0
external_source = 0.0 0.0

[material.reflector]
sigma_total = 1.0 1.5
sigma_absorption = 0.2 0.4
scattering = 0.7 0.0 0.1 1.0
diffusion_coefficient = 0.4 0.3

[region.fuel_block]
material = fuel
bounds = 0.0 1.0 0.0 1.0
```

- `sigma_total` is required and must be positive. `sigma_absorption` can be omitted and is then computed as total minus outgoing scattering. If supplied, the code requires \(\Sigma_t=\Sigma_a+\sum_{g'}\Sigma_{s,g\to g'}\).
- `scattering` is a row-major \(G\times G\) matrix with destination groups as rows and source groups as columns: entry `g * G + source` is \(\Sigma_{s,\mathrm{source}\to g}\). In the example, `0.2` is downscatter from group 1 to group 2.
- `sigma_fission` is optional. Every fissile material requires `nu`; production uses \(\nu\Sigma_f\). `chi` is normalized to sum to one and defaults to the first group if omitted.
- `diffusion_coefficient` is optional and defaults to \(1/(3\Sigma_t)\) for isotropic scattering. It is used only by the diffusion model.
- `energy_release` is optional and defaults to one per fission. Power uses `energy_release * sigma_fission * phi`; alternatively interpret the resulting values as normalized rather than SI watts.
- `external_source` is the isotropic volume-integrated source \(Q_g\); the angular equation receives \(Q_g/(4\pi)\).
- Each `regions` entry assigns one material to cells whose centres lie in `bounds = xmin xmax ymin ymax`. Later regions override earlier ones; unassigned cells use `default_material`. Material interfaces should align with mesh faces.

### Neutron boundaries

Every physical patch needs a `neutron` entry:

| Syntax | \(S_N\) transport | Diffusion |
|---|---|---|
| `neutron = vacuum` | Zero incoming angular flux. | Marshak vacuum with \(\gamma=1/2\). |
| `neutron = reflective` | Specular reflection with exact ordinate pairing on x/y-aligned boundaries. | Zero normal current. |
| `neutron = albedo beta` | Specular return scaled by `beta`. | \(J_n=\gamma\phi\), \(\gamma=(1-\beta)/[2(1+\beta)]\). |
| `neutron = incident_flux value` | Non-negative isotropic incoming angular flux for all groups. | Not available. |
| `neutron = fixed_flux value` | Not available. | Scalar Dirichlet flux. |
| `neutron = incident_current value` | Not available. | Non-negative prescribed incoming partial current. |
| `neutron = marshak gamma` | Not available. | Robin current \(J_n=\gamma\phi\); `gamma` defaults to `0.5`. |
| `neutron = zero_current` | Use `reflective` instead. | Zero normal current. |

### Neutron output

Each run writes the configured Tecplot file and these companions using the same stem:

- `_cells.csv`: cell centres, material, group and total scalar flux, current components, absorption, fission rate, neutron production, and power density.
- `_summary.csv`: model, iteration count, \(k_{\mathrm{eff}}\), balance-based \(k\), reactivity, normalization, flux extrema/integral, production, absorption, net leakage, incoming current, external source, fission power, particle-balance residual, and PETSc diagnostics.
- `_history.csv`: outer iteration, eigenvalue, normalized flux change, balance residual, source iterations, and linear iterations.
- `_directions.csv`: \(S_N\) direction cosines and angular weights.

Tecplot fields include `phi_g1`, ..., `phi_total`, `current_x/current_y`, `absorption_rate`, `fission_rate`, `neutron_production`, `power_density`, and `material_index`. Eigenvalue output is normalized to unit mean total flux unless `target_power` is specified; fixed-source output retains its physical source-based magnitude. The implementation is currently steady and isotropic-scattering only, with first-order \(S_N\) upwinding and two-point diffusion on essentially orthogonal meshes.

## Gmsh meshes

### Supported input

- ASCII Gmsh format 2.2 or 4.1.
- Two-dimensional linear triangles and quadrilaterals.
- Linear line elements for boundary faces.
- Physical names for robust boundary assignment.
- Z coordinates are read but ignored by the two-dimensional geometry.

Curved/high-order elements, binary Gmsh files, three-dimensional elements, and mixed 2D/3D models are not supported. Every geometric boundary edge must have a corresponding Gmsh line element; otherwise mesh construction stops with an error rather than silently omitting a boundary condition.

### Supplied meshes

Regenerate the flow and acoustic meshes with:

```bash
make meshes
```

Alternatively, run `python3 cases/generate_meshes.py` for flow or `python3 cases/generate_acoustic_meshes.py` for acoustics. The generators use only Python's standard library and write ASCII Gmsh 2.2 files.

| Case | Geometry and mesh |
|---|---|
| Cavity | Unit square, 3,200 triangles. |
| Backstep | Inlet region `[-1,0] × [0.5,1]` and expanded region `[0,8] × [0,1]`, 4,896 triangles. |
| Cylinder | Diameter-one cylinder at the origin, outer domain `[-4,16] × [-4,4]`, 2,304 body-fitted quadrilaterals. |
| Flat plate | Symmetry run-up and plate `0 ≤ x ≤ 2`; 4,500 / 9,380 / 20,000 quadrilaterals by level. |
| Elbow | Planar 90° annulus with `Rc/D = 2.8`, 5D upstream and 10D downstream; 3,960 / 8,500 / 16,800 quadrilaterals. |

The cylinder generator classifies inner-wall edges using both endpoint radii. This avoids mistakenly assigning a chord's midpoint to a far-field patch. Plate and elbow meshes use different first-cell heights for wall-function and wall-resolved models.

## Output files

### Tecplot fields

The default output is ASCII Tecplot. Nodal coordinates and cell-centered fields use finite-element triangle or quadrilateral zones:

| Variable | Location | Meaning |
|---|---|---|
| `X`, `Y` | Nodes | Mesh coordinates. |
| `U_x`, `U_y` | Cell centres | Velocity components. |
| `p` | Cell centres | Static pressure; hydrostatically modified for Boussinesq and absolute for compressible flow. |
| `T` | Cell centres | Absolute temperature for thermal models; recovered from total enthalpy in compressible flow. |
| `H0` | Cell centres | Total enthalpy \(c_pT+|\mathbf U|^2/2\) for compressible flow. |
| `rho` | Cell centres | Reference or equation-of-state density for thermal models. |
| `Mach` | Cell centres | Local Mach number for compressible models. |
| `lambda`, `cp` | Cell centres | Molecular conductivity and specific heat for thermal models. |
| `mass_imbalance` | Cell centres | Signed integrated cell mass imbalance, including transient density accumulation for compressible flow. |
| `vorticity` | Cell centres | `dv/dx - du/dy`, enabled by `output_vorticity = true`. |
| `k` | Cell centres | Turbulent kinetic energy, for turbulent cases. |
| `epsilon` | Cell centres | Dissipation, for `k_epsilon`. |
| `omega` | Cell centres | Specific dissipation, for SST. |
| `mu_t` | Cell centres | Turbulent dynamic eddy viscosity. |
| `F1`, `F2` | Cell centres | SST blending functions. |
| `Y_NAME` | Cell centres | Mass fraction of species `NAME`, for multispecies cases. |
| `D_NAME` | Cell centres | Molecular mixture-averaged diffusivity of species `NAME`. |
| `rho_mix`, `mu_mix` | Cell centres | Material density and dynamic viscosity; diagnostic in the current passive coupling. |
| `lambda_mix`, `cp_mix` | Cell centres | Material thermal conductivity and mass-specific heat capacity. |

Mixed meshes are written as separate triangle and quadrilateral zones. A steady case writes the configured file directly. A transient case appends the time-step number to the stem, for example `flow_100.plt`.

Turbulent cases also write `<output-stem>_wall.csv` with patch name, face-center coordinates, wall distance, shear-stress vector, friction velocity, and \(y^+\) for every no-slip face.

### Convergence summary

Each run also writes `<output-stem>_summary.csv` with:

- `time`
- `iterations`
- `velocity_change`
- `pressure_change`
- `max_cell_imbalance`
- `net_boundary_flux`
- `turbulence_change`
- `turbulence_linear_iterations`
- `species_change`
- `species_composition_error`
- `minimum_mass_fraction`, `maximum_mass_fraction`
- `species_linear_iterations`
- `temperature_change`, `density_change`, `energy_linear_iterations`
- `converged`

The console log uses `dU` for the maximum cell-velocity update, `dp` for the maximum relaxed pressure update, `dTurb` for the normalized turbulence update, `continuity` for the maximum absolute cell mass imbalance, and `linear` for the total PETSc iterations used by that outer iteration's momentum, pressure, energy, turbulence, and species solves. Thermal cases additionally print `dTemp` and `drho`; multispecies cases print `dY` and `Ysum`. Single-component laminar output retains zero turbulence diagnostics.

## Validation cases

Run the complete workflow:

```bash
make validate
```

This runs the three laminar regressions, all twelve plate/elbow turbulence cases, the analytical acoustic matrix, the thirty-one elasticity cases, the ten multispecies/material cases, the eight thermal/compressible cases, and the eight neutronics verification cases. `cases/validate.py` checks the laminar cases; `cases/validate_turbulence.py --run` executes the turbulence matrix and writes `validation/metrics.csv`, comparison CSVs, and SVG plots. The detailed model-validation reports are under `validation/`.

### Current results

| Case | Cells | SIMPLE iterations | Maximum cell imbalance | Selected result |
|---|---:|---:|---:|---|
| Cavity | 3,200 | 1,173 | `4.998e-16` | Interpolated `u(0.5,0.5) = -0.24359` |
| Backstep | 4,896 | 1,488 | `1.390e-15` | Near-wall minimum `u = -0.07173`; estimated reattachment `x = 2.35117` |
| Cylinder | 2,304 | 333 | `2.320e-14` | Wake minimum `u = -0.10540`; estimated reattachment `x = 2.16189` |

The absolute net boundary mass fluxes are zero for the closed cavity to printed precision, `1.051e-14` for backstep, and `9.548e-15` for cylinder.

### Checks performed

For every case, the script requires:

- SIMPLE convergence.
- Finite velocity and pressure values.
- Maximum cell mass imbalance below `1e-8`.
- Absolute net boundary mass flux below `1e-8`.

Case-specific checks are:

- **Cavity:** inverse-distance interpolation estimates the horizontal velocity at `(0.5,0.5)`. It is compared with the Ghia-type Re = 100 value `-0.20581`, using an absolute error allowance of `0.08` on this coarse mesh. The current absolute difference is approximately `0.03778`.
- **Backstep:** a negative near-wall velocity and a subsequent reattachment inside the downstream domain are required.
- **Cylinder:** a negative centreline wake velocity and subsequent reattachment are required.

These are useful regression and physical-sanity checks, but they are **not a grid-convergence study**. The backstep and cylinder checks are currently qualitative; they are not yet quantitative drag, lift, or reattachment-length benchmark certifications.

The supplied physical parameters are:

| Case | Parameters |
|---|---|
| Cavity | Lid speed `1`, `rho = 1`, `mu = 0.01`, giving Re = 100 for unit length. |
| Backstep | Mean inlet speed `1`, inlet height `0.5`, `rho = 1`, `mu = 0.005`, giving Re = 100 based on inlet height. |
| Cylinder | Freestream speed `1`, diameter `1`, `rho = 1`, `mu = 0.025`, giving Re = 40. |

### Turbulence validation

The flat-plate study compares both models with NASA's Kármán–Schoenherr \(C_f(Re_\theta)\) relation and Coles \(u^+(y^+)\) profile at \(Re_\theta=10{,}000\), using three grid/near-wall-spacing levels. The elbow study compares the 75° streamwise section with Enayet's experimental points, also at three levels. All turbulence cases require coupled convergence, finite positive turbulence fields, local/global mass conservation, and appropriate near-wall spacing. Flat-plate normalized RMSE above 10% is a validation failure; elbow errors are reported without a hard accuracy gate because the solver is planar while the experiment is three-dimensional.

The reference files, digitization uncertainty, and source URLs are under `reference/`. See `validation/turbulence_validation.md` for final values, grid sensitivity, cap usage, and the limitations of comparing a 2D elbow with a 3D pipe experiment.

### Acoustic analytical validation

Run `make validate-acoustic` for 25 runs: 14 established cavity/plane-wave/mean-flow/pulse cases with `primary_element`, three oblique-plane-wave grids in a non-aligned mean flow, and eight same-mesh median-dual comparisons. The drivers check integrated-area closure, nodal-weight conservation, primary stiffness symmetry, CST equivalence, analytical field and frequency errors, grid convergence, energy drift, and outlet reflection. They write `validation/acoustic_metrics.csv`, `validation/acoustic_oblique_metrics.csv`, `validation/acoustic_primary_metadata_metrics.csv`, `validation/acoustic_primary_comparison_metrics.csv`, comparison CSVs under `validation/data/`, and SVG contours/profiles under `validation/figures/`.

| Finest-grid or refined case | Selected result |
|---|---|
| Rigid cavity `(2,1)` mode | Relative L2 error `0.07884%`; observed grid orders `1.962`, `2.159` |
| Stationary plane wave | Relative L2 error `0.10501%`; phase speed `0.999696` versus exact `1` |
| Plane wave with `M = 0.3` | Relative L2 error `0.24392%`; phase speed `1.299116` versus exact `1.3` |
| Oblique wave with `U = (0.2,-0.1)` | Relative L2 error `0.61691%`; phase speed `1.039950` versus exact `1.04`; orders `2.036`, `2.000` |
| Gaussian pulse at `t = 1` | Relative L2 error `2.05392%` |
| Absorbing versus rigid outlet | Reflected/incident peak ratios `0.234994%` versus `99.558516%` |

See `validation/acoustic_validation.md` for the complete metrics, contours, comparison plots, acceptance criteria, references, and limitations. `make validate` runs the laminar, turbulence, acoustic, elasticity, multispecies, thermal/compressible, and neutronics checks.

### Multispecies analytical and material validation

`make validate-multispecies` runs three binary Stefan-tube grids, three unequal-diffusivity flux-correction grids, three transient three-species diffusion grids, and one uniform N₂/O₂ property case. The driver checks SIMPLE convergence, analytical mass-fraction profiles, grid-error reduction, boundedness, composition closure, continuity, ideal-gas density, Wilke viscosity, thermal conductivity, heat capacity, and diffusivity. It writes `validation/multispecies_metrics.csv`, comparison CSVs, and SVG profiles/convergence plots.

The finest-grid relative L2 errors are approximately `3.41e-5` for Stefan diffusion, `4.14e-5` for unequal-diffusivity flux correction, and `2.28e-4` for transient three-species diffusion, with observed grid orders near two. The uniform air case gives `rho = 1.1719579191 kg/m³` and `mu = 1.8188965989e-5 Pa s`. These are analytical and material-rule verifications, not full Maxwell–Stefan, reacting-flow, or composition-driven low-Mach validation. See `validation/multispecies_validation.md` for equations, measured metrics, acceptance criteria, references, and limitations.

### Boussinesq and compressible-flow validation

`make validate-thermal` runs three de Vahl Davis natural-convection grids (`Ra = 10^4`, `Pr = 0.71`), zero-flow ideal-gas conduction, transient closed-volume heating, and three subsonic isentropic-nozzle grids. The driver checks coupled convergence, mass conservation, analytical temperature/pressure/density profiles, Nusselt number, mid-plane velocity maxima, and grid refinement. The finest cavity gives `Nu = 2.27680` versus `2.243` (`1.507%` error). The finest nozzle has pressure, density, temperature, and velocity relative L2 errors of `0.969%`, `1.003%`, `0.0741%`, and `0.695%`, respectively. See [`validation/thermal_compressible_validation.md`](validation/thermal_compressible_validation.md) for equations, all eleven runs, acceptance criteria, source links, and model limitations.

### Bump-flow validation

`make validate-bump` runs the 10% circular-arc bump at inlet Mach `0.5` (subsonic) and `0.675` (transonic), and the 4% bump at Mach `1.4` (supersonic) using the pressure-based compressible SIMPLE solver. All three use `90 x 24` body-fitted quadrilateral grids and second-order upwind convection with `gradient_limiter = barth_jespersen`. The subsonic case checks fore/aft symmetry and isentropic exit Mach number; the transonic case compares exit Mach numbers `0.670` and `0.615` from Favini et al.; the supersonic case checks shock topology and approximate wall Mach profiles. The clean-run results and source links are documented in `validation/thermal_compressible_validation.md` and `cases/compressible_bump/README.md`.

### Cylinder vortex shedding and aeolian tone

`make cylinder-aeolian` runs the hybrid case under `cases/cylinder_aeolian/`: transient `Re = 150` flow, force-history extraction over three measured shedding periods, and acoustic propagation at `M = 0.2`. The workflow compares `St`, mean `Cd`, lift amplitude, and drag second harmonic with Inoue and Hatakeyama's published values and checks transverse-dipole directivity. Case equations, source conventions, commands, and limitations are in `cases/cylinder_aeolian/README.md`; final metrics and figures are described in `validation/cylinder_aeolian.md`.

### Linear-elasticity analytical and Cook-membrane validation

`make validate-elastic` runs 31 cases: the 22 established patch/Cook/longitudinal/Lamé/Kirsch/potential-mode cases with the default primary-element formulation, exact simple-shear and rigid-acceleration cases, and seven median-dual comparison runs. The drivers check element/quadrature closure, nodal-weight conservation, primary stiffness symmetry, shape-gradient partitions, free-degree-of-freedom equilibrium, static reactions, analytical displacement/stress fields, reference tip displacement, stress concentration, frequency, energy, and convergence orders. They write `validation/elastic_metrics.csv`, `validation/elastic_extended_metrics.csv`, three primary-element metadata/additional/comparison CSVs, comparison data under `validation/data/`, and SVG contours/profiles/convergence plots under `validation/figures/`. `cases/validate_elastic.py` invokes the extended and primary-element drivers after completing the original matrix.

The tension and shear patch tests have relative displacement L2 errors `1.485e-13` and `1.042e-13`; rigid acceleration has final L2 error `5.726e-14`, exact integrated mass, and zero strain to round-off. Cook's primary-element top-right displacement converges from `28.698 mm` on an `8 x 8` mesh to `32.089 mm` on a `64 x 64` mesh, compared with published fine-mesh values `32.20–32.28 mm`. CST primary/dual results differ by only `3.61e-14 m`; distorted Q4 results differ and converge toward each other. The fixed–free transient mode has analytical angular frequency `8.60337 s^-1`; combined mesh/time refinement gives observed orders `1.989` and `1.995`, while the fixed-mesh Newmark history study gives `1.960`, `1.938`, and `1.806` as the spatial error floor is approached.

The curved cases add full-field quantitative checks. The finest Lamé cylinder has displacement/stress L2 errors `1.657e-4` and `1.764e-4`, both with observed order near two. Kirsch full-stress L2 error reaches `4.409e-4`; its smoothed nodal SCF rises from `2.183` to `2.742` toward the exact value `3`, explicitly demonstrating boundary stress-recovery error. The two-component potential mode reaches `0.5189%` full-history error with observed orders `1.986` and `1.992`. Every primary stiffness has relative asymmetry below `1.81e-16`, and undamped total energy is conserved to the written summary precision. See [`validation/elastic_validation.md`](validation/elastic_validation.md) for equations, all metrics, contours, line/history comparisons, acceptance criteria, references, and limitations.

### Neutron analytical and conservation validation

`make validate-neutron` runs eight 2D cases covering pure-absorption \(S_N\) attenuation on quadrilateral and triangle grids, uniform reflective \(S_N\) criticality, one-group diffusion at two grid levels, two-group downscatter diffusion, and fixed-source Marshak diffusion. The validator checks scalar-flux distributions, discrete and continuous eigenvalue references, fission production/absorption/leakage balances, and refinement trends. It writes `validation/neutron_metrics.csv`, `validation/neutron_validation.md`, and four SVG distribution plots.

| Case | Computed result | Reference/check |
|---|---|---|
| Reflective \(S_N\) criticality | \(k_{\mathrm{eff}}=1.2000000000\) | Exact \(k=\nu\Sigma_f/\Sigma_a=1.2\); uniform flux and zero net leakage |
| One-group diffusion, 16×16 | \(k_{\mathrm{eff}}=1.0640421394\) | Discrete reference `1.064042139426`; distribution L2 `1.01e-13` |
| One-group diffusion, 32×32 | \(k_{\mathrm{eff}}=1.0616039328\) | Discrete reference `1.061603932808`; continuous reference `1.060792637262` |
| Two-group diffusion, 32×32 | \(k_{\mathrm{eff}}=1.0061060454\) | Discrete reference `1.006106045418`; distribution L2 `1.87e-13` |
| 64×8 attenuation / 32×8 Marshak diffusion | Relative L2 `6.51e-3` / `1.15e-4` | Analytical attenuation / Marshak profiles |

The one-group continuous-eigenvalue refinement order is `2.0019`; attenuation L2 refinement order is `1.9458` (and second-order MUSCL reaches `L2 = 7.00e-4`). The extended 28-case `make validate-neutron` matrix also validates Reed $S_8$ with DSA, IAEA 2D (`k_eff = 1.029434`, Richardson `1.029499` vs. `1.029585`), TWIGL step/ramp kinetics, higher eigenmodes, pincell/lattice $S_8$, and dogleg shielding. See [`validation/neutron_validation.md`](validation/neutron_validation.md).

### Multiphase, reacting, multiphysics coupling, and reactor N–TH validation

Additional Makefile verification targets cover all extended physics and multiphysics couplings (all results & SVG figures are embedded directly into `textbook/Chap4..Chap6`):

- `make validate-multiphase`: 6/6 benchmarks — VOF static droplet (`0.049%` Laplace $\Delta P$ error), VOF CICSAM 2D dambreak (`vol_err = 2.26e-15`), ASM & Euler–Euler Kynch batch settling (`0.000%` / `0.0004%` terminal slip error), DPM Stokes settling (`2.03e-12`) & Poiseuille dispersion (`validation/multiphase_validation.md`).
- `make validate-reacting`: 17 compressible multispecies & combustion runs — He–O₂–N₂ nozzle, unequal-$c_p$ enthalpy diffusion, reversible kinetics, Westbrook–Dryer 1-/2-step ignition, Burke–Schumann flame, 1D laminar premixed flame, Moreau (1977) combustor, and turbulent non-premixed jets (`validation/reacting_compressible_validation.md`).
- `make validate-coupling`: 7/7 standard multiphysics benchmarks — matching/non-matching CHT (`fluxImbal = 4.48e-15`), ALE channel FSI (`force_err = 0`), Poiseuille shear aeroacoustics, 1D bar–cavity vibroacoustics (`0.61%` coupled frequency), and heated-channel FTSI (`fluxImbal = 1.56e-15`, `0.059%` lift error).
- `make validate-coupling-complex`: 11/11 complex 2D benchmarks — 10:1 composite harmonic heat jump, implicit Robin + source, BDF2 solid conduction, large-distortion ALE GCL free-stream (`BE = 2.29e-14`, `BDF2 = 3.61e-14`), 64 vs. 48 closed curved heated cylinder CHT (`imbal = 2.47e-6`), 30-step transient ALE FSI cavity (`force_err = 0`), 3-sided cantilever baffle FSI (`tip = 75.87 mm`), co-deformed heated fin FTSI (`gap = 4.9e-13 m`), 2D resonant clamped-plate/cavity vibroacoustics (`89.2%` energy exchange, `0.007%` true $E_s+E_a$ drift), $c(T)$ thermal aeroacoustic refraction (`2.48x` cold-wall focusing), and oblique mean-flow 4-wall absorbing Doppler box (`1.10%` error) (`validation/coupling_complex_validation.md`).
- `make validate-nth`: 12/12 2D reactor core N–TH benchmarks — CNRS 2D MSR (Steps 0.2–2.1 steady power sweep, advected 8-group DNPs, and implicit transient cooling perturbation) and 2D PWR hybrid volume-projection + CHT channel (`fluxImbal = 2.07e-15`, `AO = -5.51%`, `T_f,max = 944.1 K`) (`validation/nth_validation.md`).

## Adding a new case

1. Create a directory under `cases/`.
2. Add a supported ASCII Gmsh mesh with named physical line boundaries.
3. Create `case.in` with at least `mesh`, material properties, and one boundary section per physical patch.
4. Choose the gradient, convection, relaxation, and convergence settings.
5. Run:

   ```bash
   ./multiphysics cases/your-case
   ```

6. Inspect the console convergence, `<case>_summary.csv`, and the Tecplot result.
7. Check both local cell mass imbalance and global boundary mass conservation before interpreting the flow field.

For difficult cases, enable `gradient_limiter = barth_jespersen`, lower the SIMPLE relaxation factors, or improve the mesh. Tightening linear-solver tolerances does not by itself guarantee nonlinear SIMPLE convergence.

## Adding another physics solver

The general FVM layer is intended to be shared by flow, elastic, and acoustic modules. A new solver can reuse:

- `Mesh`, `Cell`, `Face`, and `BoundaryPatch` for geometry and connectivity.
- `ScalarField` and `VectorField` (or `Field<double>` and `Field<Vector2>`) for unknowns and boundary data.
- `GradientScheme` for scalar/vector reconstruction.
- `TimeDerivative` for time-term coefficients.
- Interpolation and flux utilities in `Operators.hpp`.
- `SparseMatrix` and `PetscLinearSystem` for algebraic systems.
- `TecplotWriter` for output.
- `PhysicsSolver` as the basic lifecycle interface:

```cpp
class PhysicsSolver {
public:
    virtual ~PhysicsSolver() = default;
    virtual std::string name() const = 0;
    virtual void initialize() = 0;
    virtual void advance(double dt) = 0;
    virtual void write(const std::filesystem::path& file) const = 0;
};
```

`src/main.cpp` selects `SimpleSolver`, `AcousticSolver`, or `NeutronSolver` from `physics` in `case.in`. Inter-solver field exchange and coupled scheduling still need to be added before this becomes a coupled multiphysics executable.

## Current limitations

- Serial execution only (`MATSEQAIJ`); no MPI domain decomposition or distributed assembly.
- Two-dimensional linear triangles and quadrilaterals only (no 3D or curved high-order elements).
- Single- and multi-component compressible flow uses ideal-gas EOS and pressure-based SIMPLE (no real-gas EOS, NASA 7-coeff polynomials, or Riemann shock-capturing solvers).
- Multispecies diffusion uses mixture-averaged Fick law with zero-sum correction (no full Maxwell–Stefan matrix or Soret/Dufour effects).
- Turbulence is 2D RANS (`k_epsilon` and `sst_k_omega`); no LES, DES, or 3D Dean/secondary-flow modeling.
- Elasticity is small-strain isotropic linear thermoelasticity (no finite strain, plasticity, or contact).
- Acoustic absorbing boundaries are first-order characteristic/impedance conditions (no PML or frequency-domain Helmholtz solver).
- Neutronics is isotropic-scattering 2D $S_N$/diffusion (no $P_N$ anisotropic scattering or 3D curvilinear redistribution).

## To-do work

### Physics modules and multiphysics coupling

- [x] Material models, passive & compressible reacting multispecies transport, and combustion closures (Arrhenius, EDM, FR/ED, EDC, PaSR, RK2 ODE splitting).
- [x] Four multiphase flow solvers: VOF (CICSAM + Balanced-Force CSF), Algebraic Slip, Euler–Euler (PEA), and Lagrangian DPM.
- [x] Two-dimensional steady/thermoelastic/transient elasticity (`median_dual` FVM default + `finite_element` comparison) and harmonic-diffusivity solid heat conduction.
- [x] Two-dimensional convected linear acoustics (`median_dual` FVM default + `finite_element` comparison) with non-uniform media, impedance, vibrating walls, zero-monopole Curle dipole, and true physical acoustic energy.
- [x] Multigroup $S_N$ (upwind & limited MUSCL, Kahn sweep, DSA) and diffusion neutronics with eigenvalues, higher modes, adjoints, transient kinetics, and advected DNPs.
- [x] Partitioned multiphysics coupling (`CoupledSolver` + `InterfaceMapper`): CHT, steady/transient ALE+GCL FSI, Flow–Acoustic, Structure–Acoustic, co-deformed FTSI, and 2D reactor MSR/PWR N–TH coupling.
- [ ] Add Maxwell–Stefan matrix diffusion, real-gas EOS, LES, acoustic PML/Helmholtz, anisotropic $S_N$ scattering, and finite-strain elasticity.

### Mesh and geometry

- [ ] Add curved Gmsh elements and high-order geometry representation.
- [ ] Support binary Gmsh files if input size becomes a limitation.
- [ ] Add mesh-quality reporting for aspect ratio, skewness, non-orthogonality, and minimum face delta.
- [ ] Add mesh-refinement and grid-convergence workflows.
- [ ] Consider general polygonal control volumes and hanging-node meshes.
- [ ] Add moving-mesh support for elastic boundaries and fluid–structure interaction.

### Finite-volume numerics

- [x] Add bounded second-order upwind convection with an optional Barth–Jespersen gradient limiter.
- [ ] Add additional convection schemes such as QUICK.
- [ ] Improve robustness of non-orthogonal corrections on highly skewed meshes.
- [x] Add ideal-gas density and cell-property fields to SIMPLE.
- [ ] Add temperature-dependent viscosity, conductivity, and heat capacity where appropriate.
- [ ] Add variable-step BDF2 and adaptive time-step control.
- [ ] Add residual normalization based on problem scales in addition to absolute update tolerances.
- [ ] Review and expand outlet/backflow treatments for strongly recirculating outflows.
- [ ] Add Robin and more general mixed boundary conditions to the shared discretization layer.

### Linear algebra and parallel computing

- [ ] Replace sequential matrices with distributed PETSc `MPIAIJ` matrices.
- [ ] Add mesh partitioning, local/global numbering, ghost cells, and halo exchange.
- [ ] Support distributed gradient reconstruction and conservative face-flux assembly.
- [ ] Add configurable parallel preconditioners and solver prefixes for individual equations.
- [ ] Study linear and nonlinear convergence scaling with mesh size and rank count.
- [ ] Add parallel-aware output without concurrent writes to the same files.

### Verification and validation

- [ ] Add unit tests for polygon geometry, face orientation, Gmsh 2.2/4.1 reading, and boundary connectivity.
- [ ] Verify that Gauss and least-squares gradients reproduce exact linear fields on disturbed meshes.
- [ ] Add manufactured-solution tests for convection, diffusion, time integration, and complete Navier–Stokes residuals.
- [ ] Measure spatial convergence on at least three systematically refined meshes.
- [ ] Verify backward-Euler and BDF2 temporal convergence rates.
- [ ] Compare complete cavity centreline profiles with benchmark data.
- [ ] Add quantitative backstep reattachment comparisons over a Reynolds-number range.
- [ ] Add cylinder drag, lift, wake length, and pressure coefficients.
- [ ] Add transient cylinder cases with lift history and Strouhal-number validation above the steady-wake regime.
- [ ] Add automated regression runs in a clean WSL environment.

### Usability and productivity

- [x] Add checkpoint/restart support for steady and transient calculations.
- [ ] Add optional binary or parallel Tecplot output for large meshes.
- [ ] Add command-line overrides for frequently changed case parameters.
- [ ] Add more diagnostic fields such as vorticity, Courant number, forces, and boundary flux reports.
- [ ] Add example transient and coupled-physics cases as those features become available.

## Troubleshooting

### `mpic++` is not found

Set the MPICH binary directory explicitly before running Make:

```bash
export PATH=/home/lwa/program/mpich-4.2.0/bin:$PATH
```

### PETSc configuration or libraries cannot be found

Confirm that this file exists:

```text
/home/lwa/program/petsc-3.21.0/lib/petsc/conf/variables
```

If PETSc is installed elsewhere, set `PETSC_DIR` or pass it to Make:

```bash
make PETSC_DIR=/your/petsc/prefix
```

For shared-library loading errors, include PETSc, LAPACK, and MPICH library directories in `LD_LIBRARY_PATH` as shown in the build section.

### `Only ASCII Gmsh files are supported`

Export the mesh as ASCII. The reader supports Gmsh 2.2 and 4.1, but not binary `.msh` files.

### `Only linear Gmsh lines, triangles, and quadrilaterals are supported`

Generate first-order two-dimensional elements, or add high-order support before using curved elements.

### `A geometric boundary face has no Gmsh line element`

Every exterior and internal physical boundary edge must belong to a Gmsh line element. Define the corresponding curves and physical groups in the geometry/mesh generator.

### `Missing required case setting: boundary...`

Check that every physical curve name has a matching section such as `[boundary.walls]`, and that both `velocity` and `pressure` are specified. Names are case-sensitive.

### SIMPLE converges slowly or diverges

- Check mesh quality and boundary-condition consistency.
- Reduce `velocity_relaxation` and `pressure_relaxation`.
- Enable `gradient_limiter = barth_jespersen` if reconstructed convection produces local overshoots.
- Confirm that at least one pressure reference exists, either explicitly or through the automatic closed-domain reference.
- Inspect whether the PETSc KSP itself is diverging; nonlinear relaxation cannot repair an invalid mesh or an inconsistent linear system.

### The residual is small but the result looks unphysical

Check the actual mesh boundary patches, local and global mass conservation, Reynolds-number definition, and whether the grid is adequate. Algebraic convergence alone does not establish physical accuracy.
