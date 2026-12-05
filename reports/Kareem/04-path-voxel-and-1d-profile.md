# Report 04: Per-spin Path motion and a 1D phase-contrast velocity profile

**Goal:** (A) check that a single Path with one row per spin reproduces the velocity-encoded voxel signal from Report 03; (B) simulate a 1D phase-contrast image across a tube and measure how velocity error depends on pixel size, especially near the wall.

**Theory (Nishimura, flow encoding and frequency encoding):**
- A bipolar gradient (+G then -G, each lasting tau) gives a spin with velocity v the phase k v, with k = 2 pi gamma G tau^2.
- A readout gradient Gy sampled every dt gives a field of view FOV = 1 / (gamma Gy dt) and a pixel size FOV / N. The image is the inverse Fourier transform of the N samples.
- Velocity in a pixel: v = angle(I_A conj(I_B)) / k, where I_A is the image with the flow-encoding lobes and I_B the reference without them.

**Part A setup (julia/05_path_voxel.jl):** 41 spins across a tube (R = 3 mm, Vmax = 0.5 m/s, parabolic), one Motion(Path(dx, dy, dz), TimeRange(0, 1), SpinRange(1:41)); dx is a 41 x 11 matrix with row i equal to v_i times the 11 evenly spaced times; G = 5, 10, 20, 40 mT/m, tau = 1 ms.

**Part A results:** identical to Report 03 for all four gradient strengths (|S| = 0.9783, 0.9152, 0.6925, 0.2853 and phase = 0.4357, 0.8776, 1.8152, -1.7051 rad), matching the independent prediction mean(exp(i k v)). This confirms the Path layout (row = spin, column = time, evenly spaced over TimeRange) and that one Path handles all spins.

**Part B setup (julia/06_pc_profile_1d.jl):**
- 480 spins on a line along y, spacing 0.05 mm, FOV 24 mm, all with rho = 1, T1 = T2 = 1 s. The tube (|y| < 3 mm) has Poiseuille velocity along x (Vmax = 0.5 m/s); outside it spins are static. Motion: one Path for all spins.
- Sequence: hard 90 degree RF; (flow scan only) bipolar lobes on x with G = 5 mT/m, tau = 1 ms (k = 1.338 rad per m/s); y prephaser; y readout with Gy = 1 / (gamma dt FOV) about 9.79 mT/m, dt = 100 us, N = 24, 48 and 96 samples (pixel 1.0, 0.5 and 0.25 mm; 20, 10 and 5 spins per pixel).
- Reconstruction: centered inverse DFT written in plain Julia. Velocity compared with the true velocity at the pixel center and with the box-average of the spin velocities in the pixel.
- Metrics: RMS error divided by Vmax; interior = |y| <= R - 1.5 mm; wall = pixels within 0.75 mm of |y| = R.

**Part B results:**
- Magnitude is flat across pixels (|I| = 19.95, 9.96, 4.97 for N = 24, 48, 96), equal to the spins per pixel times about 0.996.
- Velocity error (RMS / Vmax):

| Pixel size | Interior vs true | Wall vs true | Wall vs box-average |
|---|---|---|---|
| 1.0 mm | 0.0029 | 0.0683 | 0.0104 |
| 0.5 mm | 0.0005 | 0.0199 | 0.0046 |
| 0.25 mm | 0.0001 | 0.0071 | 0.0075 |

- Profile at 0.5 mm (y in mm; v_true / v_box / v_meas in m/s): -3.0: 0.0 / 0.02 / 0.017; -2.5: 0.153 / 0.152 / 0.151; -2.0: 0.278 / 0.277 / 0.278; -1.0: 0.444 / 0.443 / 0.445; 0.0: 0.5 / 0.499 / 0.5.

**Interpretation:**
- The simulated phase-contrast pipeline (RF, flow encoding, frequency encoding, reconstruction) recovers the Poiseuille profile to a few hundredths of a percent of Vmax in the interior.
- Near the wall the error is much larger and grows by about a factor of 3 per doubling of pixel size, because wall pixels mix blood and static tissue (partial volume). The measured value is close to the box-average of the pixel, which shows the effect is mainly spatial averaging.
- The wall pixel at y = -3.0 mm has true velocity 0 but measured 0.017 m/s for this reason.
- Preliminary, one case, 1D chord only: the slope between the wall pixel and the next pixel at 0.5 mm is 268 1/s versus the true wall gradient 2 Vmax / R = 333 1/s (about 20% low); this is the motivation for the later wall shear stress work.

**Limitations / open issues:** 1D line of spins (not an area-weighted 2D tube); no noise; steady flow; the wall-versus-box-average error at 0.25 mm (0.0075) is larger than at 0.5 mm (0.0046), possibly due to only 5 spins per pixel or the finite k-space response, to be tested with more spins.

**Next steps:** more spins per pixel (Nsp = 1920); add noise (SNR sweep); pulsatile flow over cardiac phases; phase wrapping at low VENC; non-laminar fluctuations; 2D tube cross-section.