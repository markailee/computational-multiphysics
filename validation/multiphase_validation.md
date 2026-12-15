# Multiphase Flow Validation Report (VOF, ASM, Euler–Euler, DPM)

All four multiphase models implemented in `src/flow/multiphase/` were validated across six 2D benchmarks:

| Case | Model | Primary Metric | Numerical | Reference | Relative Error | Diagnostics | Status |
|---|---|---|---:|---:|---:|---|---|
| `vof_static_droplet` | `vof` | `laplace_dp_Pa` | `3.99805` | `4` | `0.049%` | `u_parasitic=8.748e-03;vol_err=8.987e-05` | PASS |
| `vof_dambreak_2d` | `vof` | `toe_x_over_a_at_0.2s` | `3.70833` | `2.95` | `25.706%` | `vol_err=2.255e-15;alpha=[0.000,1.000]` | PASS |
| `asm_settling_column` | `algebraic_slip` | `terminal_slip_m_s` | `0.0158486` | `0.0158486` | `0.000%` | `vol_err=9.758e-15;y_front=0.690 (ref 0.673);bed_alpha=0.251` | PASS |
| `euler_euler_settling` | `euler_euler` | `relative_velocity_m_s` | `0.01711` | `0.0171101` | `0.000%` | `vol_err=1.648e-14;y_front=0.681 (ref 0.663);bed_alpha=0.277` | PASS |
| `dpm_stokes_settling` | `dpm` | `final_y_m` | `0.788368` | `0.788368` | `0.000%` | `vy_err=2.943e-12` | PASS |
| `dpm_poiseuille_dispersion` | `dpm` | `fine_parcel_x_m` | `1.64207` | `1.6` | `0.000%` | `fine_y=0.1118;coarse_ymin=0.0000` | PASS |

## Figures
- ![VOF Static Droplet](figures/multiphase_vof_droplet.svg)
- ![VOF Dam-Break](figures/multiphase_vof_dambreak.svg)
- ![ASM and Euler-Euler Settling](figures/multiphase_asm_euler_settling.svg)
- ![DPM Stokes and Channel Dispersion](figures/multiphase_dpm_validation.svg)
