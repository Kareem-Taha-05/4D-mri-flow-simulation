# Report 06: Pulsatile (Womersley) flow over 16 cardiac phases

**Goal:** (A) implement the exact Womersley solution and verify it independently of MRI; (B) run the 1D phase-contrast acquisition at 16 cardiac phases and check that the velocity waveform is recovered; (C) preview how a simple two-point wall shear stress estimate behaves over the cycle.

**Theory (PDE course and Nishimura flow encoding):** for a periodic pressure gradient -dp/dz = P0 + Re(sum_n Pn exp(i n w t)) in a rigid straight tube of radius R, the axial velocity is
u(r,t) = P0 (R^2 - r^2) / (4 mu) + Re( sum_n [Pn / (i n w rho)] [1 - J0(L_n r/R) / J0(L_n)] exp(i n w t) ), with L_n = i^(3/2) Wo_n and Wo_n = R sqrt(n w rho / mu).
The wall shear stress is tau(t) = P0 R / 2 + Re( sum_n [Pn R / L_n] [J1(L_n) / J0(L_n)] exp(i n w t) ). The oscillatory boundary layer thickness is sqrt(2 mu / (rho w)).
MRI side: as in Reports 04 and 05 (flow-encoding lobes, frequency encoding, inverse DFT, v = angle(I_A conj(I_B)) / k).

**Setup (julia/08_womersley_pulsatile.jl):** R = 3 mm, mu = 3.5 mPa s, rho = 1060 kg/m3, heart rate 1 Hz (Wo_1 = 4.138), three harmonics with P0 = 1, P1 = 1.5, P2 = 0.8 exp(-i pi/2), P3 = 0.4 exp(-i pi) (synthetic waveform), scaled so that the peak centreline speed is 0.5 m/s. 16 phases at t = m/16 s. For each phase the spin velocities are the instantaneous Womersley velocities (quasi-static). Same acquisition as Report 04: 480 spins, FOV 24 mm, 48 pixels (0.5 mm), G = 10 mT/m, tau = 1 ms, k = 2.675 rad per m/s, VENC = 1.174 m/s, no noise. Two-point WSS estimate: mu * mean(v at +/-(R - h)) / h.

**Results, part A (checks of the exact solution):**
1. No-slip: max |u(R,t)| = 9.9e-17.
2. Low-frequency limit (Wo = 0.131) versus Poiseuille: max relative difference 4.4e-3.
3. PDE residual (rho u_t - mu(u_rr + u_r/r) - P) / max|P|: 1.06e-5 (finite differences).
4. Exact WSS versus finite-difference derivative: max relative difference 4.1e-7.

**Results, part B (16 phases; velocities in m/s, errors divided by the peak speed 0.5 m/s):**
- Centreline waveform: max |measured - true| / peak = 7.7e-4 (0.077 percent).
- Interior RMS error 1e-4 to 9e-4; wall RMS error 0.005 to 0.025, largest in the phases with the largest tau (0.0251 at phase 3, tau = 1.458 Pa) and smallest in diastole (0.005 at tau = 0.294 Pa).

**Results, part C (two-point WSS estimate, Pa):**

| phase | t (s) | tau exact | tau two-point | ratio |
|---|---|---|---|---|
| 0 | 0.000 | 0.949 | 0.782 | 0.82 |
| 1 | 0.062 | 1.169 | 0.943 | 0.81 |
| 2 | 0.125 | 1.397 | 1.134 | 0.81 |
| 3 | 0.188 | 1.458 | 1.242 | 0.85 |
| 4 | 0.250 | 1.247 | 1.161 | 0.93 |
| 5 | 0.312 | 0.847 | 0.904 | 1.07 |
| 6 | 0.375 | 0.476 | 0.603 | 1.27 |
| 7 | 0.438 | 0.294 | 0.400 | 1.36 |
| 8 | 0.500 | 0.294 | 0.335 | 1.14 |
| 9 | 0.562 | 0.354 | 0.348 | 0.98 |
| 10 | 0.625 | 0.391 | 0.367 | 0.94 |
| 11 | 0.688 | 0.423 | 0.384 | 0.91 |
| 12 | 0.750 | 0.503 | 0.432 | 0.86 |
| 13 | 0.812 | 0.623 | 0.516 | 0.83 |
| 14 | 0.875 | 0.731 | 0.606 | 0.83 |
| 15 | 0.938 | 0.818 | 0.684 | 0.84 |

Ratio of estimate to exact: minimum 0.807, mean 0.952, maximum 1.357. Peak WSS is underestimated by about 15 percent (1.242 versus 1.458 Pa); the time average by about 9.5 percent (0.678 versus 0.748 Pa, computed from the table). Largest absolute error 0.263 Pa (18 percent of the peak WSS) at phase 2.

**Interpretation:**
- The exact solution passes four independent checks, including the momentum equation itself, so it is a reliable ground truth.
- The whole pulsatile cycle is recovered through the simulated phase-contrast scanner: centreline error below 0.1 percent of the peak speed.
- The wall error follows the wall shear stress because partial volume grows with the near-wall velocity slope.
- Wall shear stress peaks (phase 3) before the centreline velocity (phase 4), a characteristic Womersley phase relation.
- The two-point WSS estimate is not a constant fraction of the true value: it is 15 to 19 percent low during acceleration and up to 36 percent high during deceleration. A plausible cause, not tested here, is that the oscillatory boundary layer (sqrt(2 mu / (rho w)) = 1.0 mm, two pixels) is poorly resolved and its profile changes shape over the cycle. This motivates a model-based estimator (future work).
- Quasi-static justification: the centreline acceleration is up to about 0.9 m/s2, so the velocity changes by about 0.002 m/s (0.4 percent of the peak) during the 2 ms of encoding.

**Limitations:** quasi-static treatment (velocity constant during encoding); 1D chord of spins; synthetic pressure waveform; no noise; one pixel size and one estimator; straight rigid tube.

**Next steps:** test the boundary-layer explanation with 0.25 mm pixels; VENC (wrapping) sweep and non-laminar experiments on the full profile.