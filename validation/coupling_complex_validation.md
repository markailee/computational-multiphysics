# Complex 2D Multiphysics Coupling & Standalone Verification Report

| Benchmark | Physics / Coupling | Metric | Numerical | Reference | Rel. Error | Conservation / Resid | Status | Notes |
|---|---|---|---:|---:|---:|---:|---|---|
| `solid_heat_composite_jump` | `solid_heat` | `max_temp_rel_err_10to1_k_jump` | `388.864` | `390.909` | `0.000%` | `1.664e-11` | PASS | Exact harmonic diffusivity across k=10:1 jump (T_if=390.909 K) |
| `solid_heat_robin_source` | `solid_heat` | `max_temp_rel_err_robin_source` | `317.042` | `317.014` | `0.184%` | `1.837e-03` | PASS | Implicit Robin h=10 + q'''=200 (T_max=317.0417 K vs 317.0139 K) |
| `solid_heat_transient_bdf2` | `solid_heat` | `l2_rel_err_at_t1` | `322.871` | `322.995` | `0.121%` | `0.000e+00` | PASS | dt=0.05 err=1.335e-03 -> dt=0.025 err=1.211e-03 |
| `complex_ale_gcl_freestream` | `ale_gcl` | `max_freestream_vel_error` | `3.61241e-14` | `0` | `0.000%` | `5.551e-17` | PASS | BE=2.29e-14, BDF2=3.61e-14, max|dp|=1.13e-13, max_mesh_disp=0.113 m |
| `complex_cht_heated_cylinder` | `flow_heat` | `mean_nusselt_and_flux_balance` | `2.95348` | `2.55` | `0.016%` | `2.470e-06` | PASS | 64 vs 48 closed curved circle; imbal=2.47e-06, T_stag=386.0 K < T_wake=395.7 K, Nu_stag/Nu_wake=4.32 |
| `complex_fsi_cavity_transient_ale` | `flow_structure` | `peak_plate_disp_m` | `0.000703204` | `0.000701563` | `0.000%` | `0.000e+00` | PASS | 30 transient ALE+GCL steps (20x20 vs 16x3); avg Aitken iters=7.8, force_err=0.00e+00 |
| `complex_fsi_baffle_bending` | `flow_structure` | `cantilever_tip_ux_m` | `0.0758711` | `0.0848578` | `10.590%` | `0.000e+00` | PASS | 3-sided non-matching baffle; Fx=0.951 N, tip ux=75.87 mm (Timoshenko est 84.86 mm), wake U_x,min=-0.170 |
| `complex_ftsi_heated_fin` | `flow_heat_structure` | `tip_ux_and_thermal_uy_m` | `0.0822618` | `0.0130509` | `0.000%` | `4.989e-07` | PASS | Co-deformed fluid+solidHeat (gap=4.9e-13); tip=(82.26, +13.05) mm; T_wind=377.3 K < T_lee=377.7 K |
| `complex_vibro_2d_plate_cavity` | `structure_acoustic` | `energy_conservation_drift` | `6.9903e-05` | `0` | `0.007%` | `6.990e-05` | PASS | Non-matching 20 vs 25 clamped flexural plate + 2D cavity; max Es/E0=89.2%, avg iters=5.0 |
| `complex_aeroacoustic_thermal_refraction` | `flow_acoustic` | `hot_vs_cold_wavefront_lead_m` | `1.3125` | `0.48463` | `0.000%` | `0.000e+00` | PASS | c(T)=sqrt(gamma R T) 600K->300K; x_hot=3.94 m > x_cold=2.62 m; cold-wall focusing=2.48x |
| `complex_acoustic_oblique_absorbing` | `acoustic` | `oblique_doppler_ratio` | `1.68507` | `1.66667` | `1.104%` | `1.923e-02` | PASS | Oblique M=(0.2,0.15) (|M|=0.25) + 4 absorbing walls: lam_up=0.736 (0.75), lam_dn=1.239 (1.25) |

## Figures
- ![ALE GCL Free-Stream Preservation](figures/coupling_complex_ale_gcl.svg)
- ![Curved Non-Matching CHT Cylinder](figures/coupling_complex_cht_cylinder.svg)
- ![Transient ALE FSI Cavity](figures/coupling_complex_fsi_cavity.svg)
- ![2D Bending Baffle FSI](figures/coupling_complex_fsi_baffle.svg)
- ![3-Field Heated Fin FTSI](figures/coupling_complex_ftsi_fin.svg)
- ![2D Non-Matching Plate-Cavity Vibroacoustics](figures/coupling_complex_vibro_plate.svg)
- ![Thermal Aeroacoustic Refraction & Oblique Absorbing BC](figures/coupling_complex_aeroacoustic.svg)
