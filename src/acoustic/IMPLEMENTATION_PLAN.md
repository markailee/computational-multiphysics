# Two-dimensional primary-element C0 acoustic solver: implementation notes

## Objective and scope

`src/acoustic/` implements the primary-element formulation of `textbook/Chap5-4-acoustic.md` for conforming linear triangles and bilinear quadrilaterals. It solves

\[
\frac{1}{\rho_0c_0^2}p'_{tt}
=\nabla\cdot\left(\frac1{\rho_0}\mathsf A\nabla p'\right)
-\frac{2}{\rho_0c_0}\frac{\partial(\mathbf M\cdot\nabla p')}{\partial t}
+\mathcal S,
\qquad
\mathsf A=\mathsf I-\mathbf M\otimes\mathbf M,
\]

for a steady, spatially uniform, subsonic background. Pressure and its time derivatives use shared nodal \(C^0\) \(P_1/Q_1\) interpolation. The default `acoustic_discretization = primary_element` needs no dual geometry; `median_dual` retains the former face-flux implementation for comparisons. Neither mode is a cell-centred piecewise-constant pressure method.

## 1. Primary-element assembly

The semi-discrete system is

\[
\mathsf M\ddot p+\mathsf C\dot p+\mathsf Kp=F(t).
\]

Each original element contributes

\[
m_a^e=\int_e\frac{N_a}{\rho_0c_0^2}\,dA,
\]

\[
C_{ab}^{e,\mathrm{conv}}=\int_e\frac{2N_a}{\rho_0c_0}
\mathbf M\cdot\nabla N_b\,dA,
\qquad
K_{ab}^e=\int_e\frac{\nabla N_a\cdot(\mathsf A\nabla N_b)}{\rho_0}\,dA.
\]

The mass is the row sum of the consistent mass and remains diagonal. `nodal_area` is \(\sum_e\int_eN_a\,dA\); the `dual_area` output name is retained as a compatibility alias. The convective mixed derivative is generally non-symmetric and is not physical damping. The tensor stiffness is symmetric in the domain and retains all mean-flow cross terms.

CST uses one centroid integration point. Q4 uses full `2 x 2` Gauss integration, reference-coordinate shape functions, physical gradients, and a positive-Jacobian check. Geometry output checks integrated area, shape-gradient partition, total nodal area, and stiffness asymmetry. The median-dual branch retains its original subarea and dual-face implementation.

## 2. Natural boundaries and sources

The weak natural flux is

\[
q_n=\frac1{\rho_0}(\mathsf A\nabla p')\cdot\mathbf n.
\]

- `rigid`: zero natural flux.
- `fixedValue`: prescribed constant pressure by degree-of-freedom elimination.
- `planeWave`: prescribed analytical pressure, rate, and acceleration from the global wave definition.
- `absorbing`: outgoing relation `p_t/(c+U_n) + p_n = 0`, decomposed into normal damping and tangential stiffness.

The absorbing boundary contributes

\[
q_n=-\frac{1-M_n^2}{\rho_0c_0(1+M_n)}p_t
-\frac{M_n}{\rho_0}\mathbf M\cdot\nabla_tp.
\]

The boundary time term is row-sum lumped to preserve diagonal centered updates in a stationary medium. The primary-element tangential stiffness uses edge-midpoint \(N_a=1/2\); the dual branch retains its half-edge dual weight. Dirichlet boundaries eliminate both column contributions and prescribed values from the free system.

Normalized harmonic Gaussian monopoles and flow-force dipoles use the same `nodal_area` weights as the selected spatial discretization. Initial fields include zero, cavity mode, plane wave, and directed Gaussian pulse. Initial acceleration is computed from the complete discrete balance.

## 3. Time integration and algebra

- Centered three-level integration uses the existing second-order Taylor startup and fixed time step.
- Newmark uses configurable `beta` and `gamma`, with average acceleration by default.
- Diagonal effective matrices use direct nodal updates; non-diagonal convective or Newmark systems use PETSc BiCGStab/ILU by default, with other PETSc options available.
- Automatic time steps use `cfl`, minimum element edge, and `c + |U|`; accuracy still requires a separate period-resolution study.
- Output includes nodal `p`, `p_t`, `p_tt`, `nodal_area`, legacy `dual_area`, per-step energy/pressure diagnostics, probes, integrated-area checks, scheme name, and stiffness asymmetry.

## 4. Verification workflow

`make validate-acoustic` runs 25 cases through `cases/validate_acoustic.py` and `cases/validate_acoustic_primary.py`:

1. Fourteen established cases: mixed cavity refinement, pure-element cavity controls, Newmark, stationary and convected plane waves, and absorbing/rigid pulse outlets, all using `primary_element`.
2. Three non-aligned mean-flow oblique-plane-wave grids with simultaneous mesh/time refinement. These exercise mixed derivatives and the complete tensor stiffness.
3. Eight same-mesh `median_dual` comparisons: mixed/pure-element cavity, Newmark, stationary/convected plane waves, absorption, and oblique propagation.

The drivers require integrated-area and total-nodal-weight closure, primary stiffness symmetry, CST primary/dual equivalence, analytical field/frequency accuracy, grid convergence, limited energy drift where applicable, and low absorbing/high rigid reflection. They write base, metadata, oblique, and primary/dual comparison CSVs plus SVG contours, profiles, convergence plots, and histories.

## 5. Current limitations

Execution is serial and limited to linear triangles/quadrilaterals, uniform steady subsonic backgrounds, row-sum-lumped mass, and the local first-order absorbing relation. General frequency-dependent impedance, vibrating walls, non-uniform media, PML, frequency-domain Helmholtz solves, and fluid–structure coupling are not implemented. Full integration and shared-node \(C^0\) pressure do not by themselves eliminate low-order dispersion or guarantee accurate long-distance propagation.
