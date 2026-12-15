# Two-dimensional mixed-grid acoustic solver (Vertex-Centered Median-Dual FVM): validation report

## 1. Scope and conclusion

The acoustic solver under `src/acoustic/` implements the **vertex-centered median-dual finite volume method (median-dual FVM)** derived in `textbook/Chap5-4-acoustic.md`. Acoustic pressure $p'$ is stored at mesh vertices, background properties $(\rho_0, c_0, \mathbf M)$ are stored per primary cell, and the convected acoustic wave equation is integrated directly over each vertex's median-dual control volume $\Omega_a$, using Gauss's divergence theorem on internal dual faces $\Gamma_{a,e}$ to guarantee pairwise-conservative acoustic fluxes. The optional primary-element Galerkin weak form (`finite_element`) is retained strictly as an explicit **finite element (FEM)** comparison scheme.

Thirty-three runs were completed across nine distinct problem classes, and **all automated acceptance checks passed**:

- **14 established + 3 oblique convected median-dual FVM benchmarks**: rigid rectangular cavity (3 mixed grids + pure CST + pure Q4 + Newmark control), stationary plane wave (3 grids), axial convected plane wave (3 grids), oblique plane wave in a non-aligned mean flow (3 grids), and directed Gaussian pulse with absorbing/rigid outlets;
- **8 same-mesh FVM vs. FEM comparisons**: verifying exact CST equivalence (`1.000e-13`) and demonstrating that median-dual FVM actually achieves slightly lower L2 errors than $Q_1$ FEM across the distorted mixed and quadrilateral benchmarks;
- **8 new complex acoustic runs** covering four additional physical regimes:
  1. **Finite local acoustic impedance boundaries** ($Z = 3\rho_0 c_0$ positive reflection and $Z = 0.5\rho_0 c_0$ phase-inverted negative reflection);
  2. **Heterogeneous two-medium Fresnel transmission and reflection** across a sharp impedance jump ($Z_1=1 \to Z_2=3$, $c_1=1 \to c_2=1.5$);
  3. **Harmonically vibrating piston / Neumann normal-acceleration boundary** ($\partial p'/\partial n = -\rho_0 a_n$) across 3 mixed distorted grids;
  4. **2D harmonic monopole cylindrical radiation** in both stationary ($M=0$, $1/\sqrt{r}$ spreading) and convected ($M=0.3$, Doppler wavelength shift) backgrounds.

Principal quantitative results (median-dual FVM):

- **Second-order spatial/temporal convergence**: fine-grid relative L2 errors are **0.0628%** (cavity, order `2.239`), **0.1050%** (stationary plane wave, order `2.004`), **0.2439%** (axial convected wave, order `2.002`), **0.5494%** (oblique convected wave in non-aligned mean flow, order `1.997`), and **1.594%** (vibrating piston duct, order `2.016`).
- **Absorbing & finite-impedance boundaries**: absorbing reflection ratio is **0.235%** (vs. **99.56%** rigid control); finite impedance $Z = 3\rho_0 c_0$ gives $R = +0.4947$ (exact `+0.5000`, error `1.06%`), while $Z = 0.5\rho_0 c_0$ gives $R = -0.3330$ (exact `-0.3333`, error `0.086%`, accurately capturing phase reversal).
- **Two-medium heterogeneous interface**: measured Fresnel reflection $R = 0.4978$ (exact `0.5000`, error `0.45%`) and transmission $T = 1.4971$ (exact `1.5000`, error `0.19%`), with transmitted arrival speed matching $c_2 = 1.5$.
- **2D monopole radiation & Doppler shift**: stationary cylindrical spreading ratio $p_{\mathrm{rms}}(r=1)/p_{\mathrm{rms}}(r=2) = 1.4172$ (exact $\sqrt{2} = 1.4142$, error `0.21%`, isotropy error `1.12%`); convected $M=0.3$ downstream-to-upstream Doppler wavelength ratio `1.8406` vs. exact $(1+M)/(1-M) = 1.8571$ (`0.89%` error).
- **Dual-mesh diagnostics**: across all 33 runs, sub-area closure $\le 1.78\times 10^{-15}$, closed dual-face flux sum $\le 4.44\times 10^{-16}$, and gradient partition sum $\le 2.25\times 10^{-14}$.

Machine-readable tables are stored in `acoustic_metrics.csv`, `acoustic_oblique_metrics.csv`, `acoustic_fvm_metadata_metrics.csv`, `acoustic_fvm_fem_comparison_metrics.csv`, and `acoustic_complex_metrics.csv`.

---

## 2. Implemented discrete formulation (Vertex-Centered Median-Dual FVM)

Following `textbook/Chap5-4-acoustic.md` (Eqs. 5.227–5.238), integrating the convected wave equation over vertex $a$'s median-dual control volume $\Omega_a = \bigcup_{e\in\mathcal E_a}\Omega_{a,e}$ and applying Gauss's divergence theorem yields:

$$
g_a\ddot p'_a + \sum_{b} C_{ab}\dot p'_b + \sum_{b} K_{ab}p'_b = F_a(t),
$$

with:

$$
g_a^e = \frac{|\Omega_{a,e}|}{\rho_{0e}c_{0e}^2},
\qquad
C_{ab}^{e,\mathrm{conv}} = \frac{2|\Omega_{a,e}|}{\rho_{0e}c_{0e}}\mathbf M_e\cdot\nabla N_b(\mathbf x_{a,e}^*),
\qquad
K_{ab}^e = -\int_{\Gamma_{a,e}}\frac{1}{\rho_{0e}}(\mathsf A_e\nabla N_b)\cdot\mathbf n\,\mathrm d\Gamma,
$$

where $\mathsf A_e = \mathsf I - \mathbf M_e\otimes\mathbf M_e$ and $\mathbf x_{a,e}^*$ is the sub-control-volume centroid. Boundary half-edges of length $A_f/2$ directly contribute:

- **Rigid wall**: $q_n = 0$;
- **Finite local impedance $Z$**: $C_{aa}^{b,f} = \frac{A_f}{2Z}$;
- **Convected absorbing boundary**: $C_{aa}^{b,f} = \frac{A_f}{2}\frac{1-M_n^2}{\rho_0 c_0(1+M_n)}$ plus tangential mean-flow stiffness $K_{ab}^{b,f} = -\frac{A_f}{2\rho_0}(\mathsf A^{\mathrm T}\mathbf n_f)\cdot\nabla_t N_b$;
- **Vibrating wall ($a_{n,\mathrm{in}} = \ddot{\mathbf u}_s\cdot\mathbf n_s$)**: $F_a^{b,f} = +\frac{A_f}{2} a_{n,\mathrm{in}}$.

---

## 3. Base benchmarks & FVM vs. FEM comparison

### 3.1 Grid/time convergence summary (median-dual FVM)

| Benchmark | Coarse L2 | Medium L2 (Order) | Fine L2 (Order) | Fine speed / freq error |
|---|---:|---:|---:|---:|
| Rigid cavity `(2,1)` mode | `1.149%` | `0.2965%` (`1.954`) | `0.0628%` (`2.239`) | `-0.0604%` freq |
| Stationary plane wave | `1.691%` | `0.4212%` (`2.005`) | `0.1050%` (`2.004`) | `c_h = 0.99970` (exact `1.0`) |
| Axial convected wave (`M=0.3`) | `3.954%` | `0.9772%` (`2.017`) | `0.2439%` (`2.002`) | `c_h = 1.29912` (exact `1.3`) |
| Oblique convected wave (`U=(0.2,-0.1)`) | `8.973%` | `2.1922%` (`2.033`) | `0.5494%` (`1.997`) | `c_h = 1.03996` (exact `1.04`) |

![Oblique convected wave contours](figures/acoustic_oblique_contour.svg)

![Oblique convected wave convergence](figures/acoustic_oblique_convergence.svg)

### 3.2 Same-mesh vertex-centered FVM vs. Galerkin FEM

| Medium-grid case | Median-dual FVM L2 | Galerkin FEM L2 | Max nodal `|p_FVM - p_FEM|` | FVM asymmetry |
|---|---:|---:|---:|---:|
| Mixed cavity | `0.2965%` | `0.3522%` | `1.014e-3` | `2.092e-3` |
| CST cavity (`triangles`) | `0.3251%` | `0.3251%` | `1.000e-13` | `3.214e-15` |
| Q4 cavity | `0.1055%` | `0.1190%` | `1.989e-4` | `2.787e-3` |
| Newmark mixed cavity | `0.2809%` | `0.3390%` | `1.001e-3` | `2.092e-3` |
| Stationary plane wave | `0.4212%` | `0.4213%` | `1.281e-4` | `2.300e-3` |
| Convected plane wave | `0.9772%` | `0.9773%` | `4.263e-4` | `2.335e-3` |
| Oblique convected wave | `2.1922%` | `2.4669%` | `7.766e-3` | `2.079e-3` |

On CST triangles, the identity $\int_{\Gamma_{a,e}}\mathbf n\,\mathrm d\Gamma = -A_e\nabla N_a$ guarantees machine-precision operator equivalence (`1.000e-13`). On distorted mixed/Q4 grids, median-dual FVM preserves exact pairwise dual-face flux conservation and yields consistently lower L2 errors than $Q_1$ FEM across every test.

![Medium-grid FVM vs FEM comparison](figures/acoustic_fvm_fem_comparison.svg)

---

## 4. New complex acoustic benchmarks

### 4.1 Finite acoustic impedance boundaries

A directed Gaussian pulse propagates down a `[0,4] x [0,0.5]` mixed-grid duct (`3381` nodes) toward a finite-impedance outlet $Z$. Theory predicts signed reflection $R = (Z - \rho_0 c_0)/(Z + \rho_0 c_0)$:

| Outlet impedance | Measured $R$ | Analytical $R$ | Relative error | Physics verified |
|---|---:|---:|---:|---|
| $Z = 3.0\,\rho_0 c_0$ | `+0.49469` | `+0.50000` | `1.06%` | Positive partial reflection |
| $Z = 0.5\,\rho_0 c_0$ | `-0.33305` | `-0.33333` | `0.086%` | Phase-inverted negative reflection |
| $Z = 1.0\,\rho_0 c_0$ (absorbing) | `0.00235` | `0.00000` | — | Matched non-reflecting absorption |

![Finite-impedance duct reflection histories](figures/acoustic_impedance_history.svg)

### 4.2 Heterogeneous two-medium Fresnel transmission and reflection

Medium 1 ($x < 2$: $\rho_1 = 1, c_1 = 1, Z_1 = 1$) meets Medium 2 ($x \ge 2$: $\rho_2 = 2, c_2 = 1.5, Z_2 = 3$). Probes at $x=1.2$ and $x=3.0$ record the incident, reflected, and transmitted pulses:

| Quantity | Median-dual FVM | Exact Fresnel theory | Error |
|---|---:|---:|---:|
| Reflection coefficient $R = (Z_2-Z_1)/(Z_2+Z_1)$ | `0.49777` | `0.50000` | `0.45%` |
| Transmission coefficient $T = 2Z_2/(Z_2+Z_1)$ | `1.49708` | `1.50000` | `0.19%` |
| Transmitted arrival time at $x=3.0$ | `1.6750 s` | `1.6667 s` | `0.50%` |

![Two-medium Fresnel reflection and transmission](figures/acoustic_two_medium_history.svg)

### 4.3 Harmonically vibrating piston (Neumann normal-acceleration boundary)

The left end of `[0,4] x [0,0.5]` oscillates with inward normal acceleration $a_n(t) = 2\pi\cos(2\pi t)$ (with a 1-period cosine startup ramp having exact zero DC velocity offset), radiating the exact travelling wave $p'(x,t) = \sin(2\pi(t-x))$ into an absorbing right outlet:

| Grid | Nodes / Cells | Travelling-wave L2 error | Max nodal error | Observed order |
|---|---:|---:|---:|---:|
| `40 x 8` mixed | 369 / 480 | `26.884%` | `0.5012` | — |
| `80 x 16` mixed | 1377 / 1920 | `6.445%` | `0.1123` | `2.061` |
| `160 x 32` mixed | 5313 / 7680 | `1.594%` | `0.0278` | `2.016` |

![Vibrating piston travelling wave profile](figures/acoustic_piston_line.svg)

### 4.4 2D harmonic monopole cylindrical radiation & Doppler shift

A normalized Gaussian monopole ($f = 1\text{ Hz}$) radiates in `[-4,4] x [-4,4]` (`6561` nodes, mixed grid, absorbing outer boundaries) for $M=0$ and $M=0.3$:

- **Stationary ($M=0$)**: $p_{\mathrm{rms}}(r=1)/p_{\mathrm{rms}}(r=2) = 1.4172$ vs. cylindrical $1/\sqrt{r}$ asymptotic ratio $\sqrt{2} = 1.4142$ (`0.21%` error); x/y directional isotropy error `1.12%`.
- **Convected ($M=0.3$)**: upstream wavelength compresses toward $\lambda_{\mathrm{up}} = 0.70$ and downstream wavelength stretches toward $\lambda_{\mathrm{down}} = 1.30$; measured ratio $\lambda_{\mathrm{down}}/\lambda_{\mathrm{up}} = 1.8406$ vs. exact $1.3/0.7 = 1.8571$ (`0.89%` error).

![2D monopole radiation contours](figures/acoustic_radiation_contour.svg)

![2D monopole Doppler centerline profiles](figures/acoustic_radiation_doppler.svg)

---

## 5. Reproduction and limitations

```bash
make -j4
make validate-acoustic
```

Limitations: 2D linear triangles and quadrilaterals; steady piecewise-uniform or flow-mapped subsonic backgrounds (`|M| < 1`); first-order local absorbing boundaries (no PML implemented in C++); low-order spatial dispersion requires $\ge 10$–$15$ nodes per wavelength for multi-wavelength propagation.
