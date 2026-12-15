# Two-dimensional steady and transient linear elasticity (Vertex-Centered Median-Dual FVM): validation report

## 1. Scope and conclusion

The structural solver under `src/elastic/` implements the **vertex-centered median-dual finite volume method (median-dual FVM)** derived in `textbook/Chap5-3-structure-steady-dynamics.md`. Unknown displacements are stored at mesh vertices, material properties and stresses are evaluated on primary triangles and quadrilaterals, and momentum equilibrium is integrated over each vertex's median-dual control volume using Gauss's divergence theorem to obtain pairwise-conservative internal dual-face traction fluxes. The optional primary-element Galerkin weak form (`finite_element`) is retained strictly as an explicit **finite element (FEM)** comparison scheme, since integrating directly on primary cells with shared-vertex shape functions as weights is mathematically $P_1/Q_1$ FEM rather than a finite volume method.

Forty-six runs were completed and **all automated acceptance gates passed**:

- **22 base & extended median-dual FVM benchmarks**: mixed-mesh tension patch, Cook membrane (4 Q4 grids + 1 CST control), fixed–free longitudinal vibration (spatial + Newmark time-step refinement), curved Lamé thick-walled cylinder (3 grids), curved Kirsch plate with hole (3 grids), and 2D two-component potential mode (3 grids);
- **2 additional exact FVM benchmarks**: simple-shear patch test on a distorted mixed mesh and unconstrained rigid-body acceleration under uniform body force;
- **7 same-mesh FVM vs. FEM comparison runs**: confirming machine-precision CST equivalence and quantifying distorted-Q4 differences under refinement;
- **15 new complex static, thermoelastic, damped-harmonic, and non-convex dynamic cases**:
  1. **Timoshenko cantilever beam** under parabolic tip shear (3 Q4 grids + 1 distorted mixed grid);
  2. **Thermoelasticity**: free uniform thermal expansion (zero-stress test) and steady radial logarithmic **hollow-cylinder thermal stress** (3 curved grids);
  3. **Rayleigh-damped forced harmonic vibration** across sub-resonant, resonant, and super-resonant driving frequencies against the exact viscoelastic-damped continuous FRF;
  4. **Non-convex L-shaped bracket**: static re-entrant corner stress concentration (3 grids) and damped dynamic impact response (dynamic amplification factor).

Principal quantitative findings (median-dual FVM):

- **Exact mixed-mesh tests**: uniaxial tension (`1.482e-13`), simple shear (`1.042e-13`), free thermal expansion (`1.769e-13`, max stress `2.05e-12 Pa`), and unconstrained rigid acceleration (`5.726e-14`, zero strain to round-off, exact mass `8 kg` and kinetic energy `0.05 J`).
- **Cook membrane**: tip vertical displacement converges from `27.479 mm` (`8 x 8`) to `32.027 mm` (`64 x 64`), within `0.54%` of the nearest published fine-mesh FEM reference (`32.20 mm`) and `0.66%` of the published midpoint (`32.24 mm`). On the `32 x 32` CST control mesh, median-dual FVM and $P_1$ FEM agree to `3.606e-14 m`.
- **Curved benchmarks (Lamé, Kirsch, Thermoelastic cylinder)**: median-dual FVM achieves clean second-order convergence on all three curved domains — Lamé fine displacement/stress L2 `1.381e-4` / `1.742e-4` (orders `1.998` / `1.999`), Kirsch fine full-tensor stress L2 `3.696e-4` (order `1.967`), and thermoelastic hollow-cylinder full-tensor thermal stress L2 `3.537e-4` (order `2.001`). Notably, on these curved Q4 grids, median-dual FVM yields slightly lower displacement and stress L2 errors than $Q_1$ FEM.
- **Timoshenko cantilever beam**: fine-grid tip deflection `-8.8915 mm` matches the exact 2D Timoshenko value `-8.9000 mm` to `0.095%`, with interior full-tensor stress L2 error `0.207%`.
- **Transient & damped dynamics**: longitudinal mode (`0.0385%` fine history RMS, order `1.995`), 2D two-component potential mode (`0.4715%` fine full-history L2, order `1.992`), Rayleigh-damped forced harmonic bar matches the exact complex FRF amplitude to `0.105%` (sub-resonant), `0.283%` (resonance peak), and `0.440%` (super-resonant), and the L-bracket damped impact exhibits physical dynamic amplification (`DAF = 1.593`) oscillating cleanly around static equilibrium.
- **Dual-mesh geometry & conservation**: across all 46 runs, sub-control-volume area closure error $\le 4.44\times 10^{-16}$, closed dual-face area-vector sum $\le 2.48\times 10^{-16}$, shape-function gradient sum $\le 1.02\times 10^{-12}$, normalized equilibrium residual $\le 1.84\times 10^{-11}$, and static force balance $\le 1.60\times 10^{-11}$.

Machine-readable tables are stored in `elastic_metrics.csv`, `elastic_extended_metrics.csv`, `elastic_fvm_metadata_metrics.csv`, `elastic_fvm_additional_metrics.csv`, `elastic_fvm_fem_comparison_metrics.csv`, and `elastic_complex_metrics.csv`.

---

## 2. Numerical algorithm: Vertex-centered median-dual FVM vs. Galerkin FEM

Following `textbook/Chap5-3-structure-steady-dynamics.md` (Eqs. 5.187–5.200), around every vertex $a$ we construct the median-dual control volume $\Omega_a = \bigcup_{e\in\mathcal E_a}\Omega_{a,e}$ by connecting adjacent edge midpoints to element centroids. Integrating the momentum balance over $\Omega_a$ and applying Gauss's divergence theorem yields:

$$
m_a\ddot{\mathbf u}_a - \sum_{e\in\mathcal E_a}\int_{\Gamma_{a,e}}\boldsymbol\sigma_e\mathbf n\,\mathrm d\Gamma
= \int_{\Omega_a}\mathbf b\,\mathrm d\Omega + \int_{\Gamma_{a,t}}\overline{\mathbf t}\,\mathrm d\Gamma,
\qquad
m_a = \sum_{e\in\mathcal E_a}\rho_e h|\Omega_{a,e}|.
$$

Substituting the thermoelastic constitutive law $\boldsymbol\sigma_v = \mathbf D\mathbf B_e\mathbf d_e - \boldsymbol\sigma_{\mathrm{th}}$ ($\boldsymbol\sigma_{\mathrm{th}} = \beta_{\mathrm{th}}(T - T_{\mathrm{ref}})[1,1,0]^{\mathrm T}$) gives the positive dual-flux stiffness block and compatible dual-flux thermal load:

$$
\mathbf K_{ab}^{e,\mathrm{FVM}} = -\int_{\Gamma_{a,e}}\mathsf N(\mathbf n)\mathbf D\mathbf B_b\,\mathrm d\Gamma,
\qquad
\mathbf F_{\mathrm{th},a}^{\mathrm{FVM}} = -\sum_{e\in\mathcal E_a}\int_{\Gamma_{a,e}}\mathsf N(\mathbf n)\boldsymbol\sigma_{\mathrm{th}}(\mathbf x)\,\mathrm d\Gamma.
$$

Key structural properties verified by the suite:

1. **Local pairwise flux conservation**: every internal dual segment shared by two adjacent vertices of an element is evaluated at the same midpoint with opposite outward normal vectors, guaranteeing exact local force conservation.
2. **Distinction from primary-element FEM**: integrating over the original element $\Omega_e$ with nodal shape function $N_a$ as test function produces $\mathbf K_{ab}^{e,\mathrm{FEM}} = \int_{\Omega_e}\mathbf B_a^{\mathrm T}\mathbf D\mathbf B_b\,\mathrm d\Omega$, which is standard $P_1/Q_1$ Galerkin FEM.
3. **Exact CST equivalence and Q4 difference**: on a constant-strain triangle, $\int_{\Gamma_{a,e}}\mathbf n\,\mathrm d\Gamma = -A_e\nabla N_a$ (proportional to the **full element area** $A_e$, not $A_e/3$), so $\mathbf K_{ab}^{e,\mathrm{FVM}} = A_e\mathbf B_a^{\mathrm T}\mathbf D\mathbf B_b = \mathbf K_{ab}^{e,\mathrm{FEM}}$. On distorted bilinear quadrilaterals, $\mathbf B_b$ varies along the dual segments, so the median-dual FVM stiffness is generally non-symmetric (measured asymmetry `0.0185` on `8 x 8` Cook, decreasing to `0.0024` on `64 x 64`) and requires a non-symmetric solver (BiCGStab/ILU or direct LU), whereas FEM stiffness stays symmetric (`< 1.8e-16`).

---

## 3. Exact consistency, Cook membrane, and FVM vs. FEM comparison

### 3.1 Mixed-mesh consistency benchmarks

| Benchmark | Mesh | Displacement L2 | Max stress error | Residual norm | Force imbalance |
|---|---|---:|---:|---:|---:|
| Uniaxial tension patch | Distorted mixed (72 CST + 36 Q4) | `1.482e-13` | `3.886e-15` | `1.211e-14` | `7.692e-16` |
| Simple shear patch | Distorted mixed (72 CST + 36 Q4) | `1.042e-13` | `7.758e-13` | `1.62e-14` | `1.58e-13` |
| Free uniform thermal expansion | Distorted mixed (72 CST + 36 Q4) | `1.769e-13` | `2.046e-12 Pa` | `4.594e-15` | Exact zero |
| Unconstrained rigid acceleration | Distorted mixed (27 cells, Newmark) | `5.726e-14` | `< 1e-15` | `< 1e-13` | Exact `m=8 kg, KE=0.05 J` |

![Simple shear contour (median-dual FVM)](figures/elastic_fvm_shear_contour.svg)

![Rigid acceleration history](figures/elastic_primary_rigid_history.svg)

### 3.2 Cook membrane and same-mesh FVM vs. FEM comparison

Published fine-mesh references (solids4foam benchmark): CalculiX `32.27 mm`, Code\_Aster `32.20 mm`, Elmer `32.28 mm` (midpoint `32.24 mm`).

| Mesh | Cells | Median-dual FVM `u_y` | Galerkin FEM `u_y` | Max nodal `|u_FVM - u_FEM|` | FVM asymmetry | FEM asymmetry |
|---|---:|---:|---:|---:|---:|---:|
| `8 x 8` Q4 | 64 | `27.479 mm` | `28.698 mm` | `1.653 mm` | `1.849e-2` | `7.07e-17` |
| `16 x 16` Q4 | 256 | `30.512 mm` | `30.971 mm` | `0.633 mm` | `9.423e-3` | `1.28e-16` |
| `32 x 32` Q4 | 1024 | `31.624 mm` | `31.788 mm` | `0.232 mm` | `4.773e-3` | `1.21e-16` |
| `64 x 64` Q4 | 4096 | `32.027 mm` | `32.089 mm` | `0.089 mm` | `2.401e-3` | `1.77e-16` |
| `32 x 32` CST | 2048 | `31.593 mm` | `31.593 mm` | `3.606e-14 m` | `3.015e-15` | `8.09e-17` |

Both schemes converge monotonically toward the `32.20–32.28 mm` benchmark range, their distorted-Q4 difference shrinks at ~`O(h^1.4)` under refinement, and the CST control confirms machine-precision equivalence.

![Cook membrane FVM vs FEM comparison](figures/elastic_fvm_fem_cook_comparison.svg)

![Cook membrane displacement and von Mises contours](figures/elastic_cook_contour.svg)

---

## 4. Curved-geometry static benchmarks (Lamé, Kirsch, Thermoelastic cylinder)

### 4.1 Lamé pressurized thick-walled cylinder & Kirsch plate with circular hole

| Benchmark | Grid | Displacement L2 (Order) | Full-tensor stress L2 (Order) | Notes |
|---|---|---:|---:|---|
| Lamé cylinder | `8 x 16` | `2.196e-3` (—) | `2.773e-3` (—) | Plane strain, $p_i=1000, p_o=100\text{ Pa}$ |
| Lamé cylinder | `16 x 32` | `5.518e-4` (`1.993`) | `6.960e-4` (`1.994`) | |
| Lamé cylinder | `32 x 64` | `1.381e-4` (`1.998`) | `1.742e-4` (`1.999`) | Outperforms $Q_1$ FEM (`1.657e-4`) |
| Kirsch hole | `12 x 48` | — | `5.310e-3` (—) | Smoothed rim SCF `2.177` (exact `3.0`) |
| Kirsch hole | `24 x 96` | — | `1.445e-3` (`1.878`) | Smoothed rim SCF `2.522` |
| Kirsch hole | `48 x 192` | — | `3.696e-4` (`1.967`) | Smoothed rim SCF `2.741` (raw cell L2 `0.037%`) |

![Lame cylinder radial and hoop stresses](figures/elastic_lame_profiles.svg)

![Kirsch stress contours](figures/elastic_kirsch_contour.svg)

### 4.2 New complex case: Steady thermoelastic hollow cylinder

A traction-free quarter annulus ($a=1\text{ m}, b=2\text{ m}$, plane strain, $E=2\times 10^5\text{ Pa}, \nu=0.25, \alpha_T=1.2\times 10^{-5}\text{ K}^{-1}$) carries the exact steady conduction profile $T(r)=400 - 100\frac{\ln(r/a)}{\ln(b/a)}\text{ K}$ relative to $T_{\mathrm{ref}}=300\text{ K}$. Comparing cell-centre Cartesian stresses against the exact Timoshenko–Goodier radial and hoop thermal stress formulas:

| Grid | Cells | Full-tensor thermal stress L2 | Observed order | Residual norm |
|---|---:|---:|---:|---:|
| `8 x 16` | 128 | `5.675e-3` | — | `6.488e-15` |
| `16 x 32` | 512 | `1.416e-3` | `2.003` | `2.364e-14` |
| `32 x 64` | 2048 | `3.537e-4` | `2.001` | `7.255e-14` |

Clean second-order convergence (`2.001`) validates the dual-face thermal stress flux $\mathbf F_{\mathrm{th},a} = -\sum_e\int_{\Gamma_{a,e}}\mathsf N(\mathbf n)\boldsymbol\sigma_{\mathrm{th}}\,\mathrm d\Gamma$ and plane-strain thermal stress recovery on curved geometry.

![Thermoelastic hollow cylinder radial and hoop stresses](figures/elastic_thermo_cylinder_profiles.svg)

---

## 5. New complex static cases: Timoshenko cantilever beam & non-convex L-bracket

### 5.1 Timoshenko cantilever beam under parabolic tip shear

Domain `[0,4] x [-0.5,0.5]` ($L/H = 4$), plane stress, $E=3\times 10^7\text{ Pa}, \nu=0.3$, clamped at $x=0$, parabolic shear traction $P=-1000\text{ N}$ on $x=L$. Exact 2D Timoshenko tip deflection is $u_y(L,0) = -8.9000\text{ mm}$.

| Mesh | Cells | Tip `u_y` | Tip error | Interior stress L2 ($x\ge 0.5$) | Force imbalance |
|---|---:|---:|---:|---:|---:|
| `24 x 6` Q4 | 144 | `-8.7119 mm` | `2.113%` | `1.931%` | `1.98e-12` |
| `48 x 12` Q4 | 576 | `-8.8527 mm` | `0.532%` | `0.521%` | `2.03e-13` |
| `96 x 24` Q4 | 2304 | `-8.8915 mm` | `0.095%` | `0.207%` | `1.60e-11` |
| `48 x 12` distorted mixed | 864 | `-8.8399 mm` | `0.675%` | `4.343%` | `1.34e-12` |

Both tip deflection and interior bending/shear stresses converge accurately toward the exact 2D elasticity solution, while the distorted mixed mesh confirms robustness across Q4/CST transitions.

![Timoshenko cantilever beam deflection contour](figures/elastic_timoshenko_contour.svg)

![Timoshenko beam centreline deflection](figures/elastic_timoshenko_line.svg)

### 5.2 Non-convex L-shaped bracket (static singularity + dynamic impact)

The L-bracket `[0,2]x[0,1] U [0,1]x[1,2]` is clamped at the top ($y=2$) and loaded vertically downward (`-10 kPa`) along $x=2$.

| Mesh | Cells | Tip `u_y(2,0)` | Peak cell von Mises (at re-entrant corner `(1,1)`) | Force imbalance |
|---|---:|---:|---:|---:|
| `n = 6` (`coarse`) | 108 | `-22.656 mm` | `95.81 kPa` | `9.06e-14` |
| `n = 12` (`medium`) | 432 | `-23.694 mm` | `135.46 kPa` | `3.08e-13` |
| `n = 24` (`fine`) | 1728 | `-24.100 mm` | `185.50 kPa` | `2.09e-12` |

As expected for a $270^\circ$ re-entrant corner singularity ($\sigma \propto r^{-0.4555}$), global tip compliance converges smoothly while peak corner stress intensifies with mesh refinement (`185.5 / 135.5 = 1.369 \approx 2^{0.453}`, matching the analytical Williams singularity exponent `0.4555`!).

In the transient impact test (`ramp_time = 0.01 s`, Rayleigh damping $\alpha_M=2.0, \beta_K=10^{-5}$, `dt = 0.005 s`, `end_time = 1.5 s`), the tip reaches a first dynamic peak of `-37.756 mm` — yielding a dynamic amplification factor `DAF = 1.593` — and oscillates damped around the static equilibrium `-23.694 mm`.

![L-bracket static contours](figures/elastic_l_bracket_contour.svg)

![L-bracket dynamic impact response](figures/elastic_l_bracket_impact.svg)

---

## 6. Transient elastodynamics & Rayleigh-damped frequency response

### 6.1 Undamped longitudinal & 2D potential modes

| Case | Grid / steps | History L2 error | Observed order | Frequency error | Energy drift |
|---|---|---:|---:|---:|---:|
| Longitudinal coarse | `16 x 4` / 40 | `6.094e-3` | — | `-0.245%` | `0.0` |
| Longitudinal medium | `32 x 8` / 80 | `1.535e-3` | `1.989` | `-0.061%` | `0.0` |
| Longitudinal fine | `64 x 16` / 160 | `3.852e-4` | `1.995` | `-0.015%` | `0.0` |
| 2D Potential coarse | `16 x 8` / 40 | `7.417e-2` | — | `-2.100%` | `0.0` |
| 2D Potential medium | `32 x 16` / 80 | `1.875e-2` | `1.984` | `-0.531%` | `0.0` |
| 2D Potential fine | `64 x 32` / 160 | `4.715e-3` | `1.992` | `-0.133%` | `0.0` |

Newmark time-step refinement (`dt = T/20` to `T/160` on the `64 x 16` grid) yields temporal orders `1.960`, `1.938`, and `1.806`, with exact total energy conservation to 12 written digits.

![2D potential mode probe history](figures/elastic_potential_history.svg)

### 6.2 New complex dynamic case: Rayleigh-damped forced harmonic vibration

The `[0,2] x [0,0.5]` plane-strain bar with Rayleigh damping ($\alpha_M = 0.6\text{ s}^{-1}, \beta_K = 0.008\text{ s}$) is driven by a right-end harmonic traction $t_x(t) = 0.1\sin(\omega_f t)\text{ Pa}$ across three frequency ratios $\omega_f/\omega_1 \in \{0.6, 1.0, 1.4\}$. Steady-state amplitudes extracted via least-squares harmonic fitting over the final two drive periods match the exact closed-form damped continuum solution $\hat u_x(L) = \frac{F_0\tan(\tilde k L)}{M(1+\mathrm i\omega_f\beta_K)\tilde k}$:

| Frequency ratio $\omega_f/\omega_1$ | FVM Newmark amplitude | Exact analytical FRF amplitude | Relative error |
|---:|---:|---:|---:|
| `0.6` (sub-resonant) | `2.4176e-3 m` | `2.4151e-3 m` | `0.105%` |
| `1.0` (resonance peak) | `9.7539e-3 m` | `9.7817e-3 m` | `0.283%` |
| `1.4` (super-resonant) | `1.0379e-3 m` | `1.0424e-3 m` | `0.440%` |

![Rayleigh-damped frequency response function](figures/elastic_damped_frf.svg)

![Rayleigh-damped resonant transient buildup](figures/elastic_damped_resonance_history.svg)

---

## 7. Reproduction and limitations

```bash
make -j4
make validate-elastic
```

Limitations: small-strain linear isotropic elasticity in 2D (`P1/Q1` dual-mesh FVM); general distorted Q4 dual-flux matrices are non-symmetric and use direct LU or BiCGStab/ILU; lumped dual mass is used rather than consistent mass; nonlinear large-strain kinematics and plasticity are not yet implemented.
