# Report 07: Wrapping, non-laminar flow, spins per pixel and pixel size

**Goal:** (A) show phase wrapping at low VENC and spatial unwrapping; (B) model non-laminar flow as random per-spin velocity fluctuations and measure signal loss; (C) find how many spins per pixel are needed; (D) test whether finer pixels reduce the phase-dependent error of a two-point WSS estimate (Report 06).

**Theory (Nishimura, flow encoding):** phase = k v with k = 2 pi gamma G tau^2 and VENC = pi / k; the measured phase is known only modulo 2 pi, so |v| > VENC aliases by 2 VENC. For N spins with independent Gaussian velocity fluctuations (standard deviation sigma) the rms signal magnitude relative to the unfluctuating signal is sqrt(1/N + (1 - 1/N) exp(-(k sigma)^2)).

**Setup (julia/pcsim.jl, julia/09_wrap_nonlaminar.jl):** the Womersley tube of Report 06 (R = 3 mm, peak speed 0.5 m/s, Wo = 4.1), FOV 24 mm, 48 pixels (0.5 mm) unless stated, flow-encoding lobes of 1 ms, no noise. A: peak systole (t = 0.25 s), G = 5, 10, 20, 40 mT/m, spatial unwrapping along y starting in static tissue. B: G = 15 mT/m (VENC 0.783 m/s, k = 4.013 rad per m/s), 10 spins per pixel, Gaussian fluctuation of each spin inside the tube with sigma = 0, 5, 10, 20, 40 percent of the peak speed, 20 realizations. C: G = 10 mT/m, 480, 960, 1920 spins, 48 and 96 pixels. D: 1920 spins, 16 phases, two-point estimate mu * mean(v at +/-(R - h)) / h against the exact Womersley WSS.

**Results:**

A (velocities in m/s, RMS divided by the peak speed):

| G (mT/m) | VENC | centre raw | RMS raw | wrapped pixels | centre unwrapped | RMS unwrapped |
|---|---|---|---|---|---|---|
| 5 | 2.349 | 0.5000 | 0.0007 | 0 | 0.5000 | 0.0007 |
| 10 | 1.174 | 0.5001 | 0.0009 | 0 | 0.5001 | 0.0009 |
| 20 | 0.587 | 0.4999 | 0.0007 | 0 | 0.4999 | 0.0007 |
| 40 | 0.294 | -0.0891 | 1.1737 | 9 | 0.4981 | 0.0041 |

B:

| sigma / peak | magnitude ratio measured | predicted | velocity RMS / peak measured | sigma / sqrt(N) / peak |
|---|---|---|---|---|
| 0 | 0.9983 | 1.0000 | 0.0010 | 0.0000 |
| 0.05 | 0.9937 | 0.9955 | 0.0158 | 0.0158 |
| 0.1 | 0.9802 | 0.9821 | 0.0314 | 0.0316 |
| 0.2 | 0.9283 | 0.9307 | 0.0624 | 0.0632 |
| 0.4 | 0.7504 | 0.7567 | 0.1261 | 0.1265 |

C (wall pixels, RMS / peak):

| spins | pixels | spins per pixel | wall vs true | wall vs box-average |
|---|---|---|---|---|
| 480 | 48 | 10 | 0.0217 | 0.0050 |
| 960 | 48 | 20 | 0.0216 | 0.0050 |
| 1920 | 48 | 40 | 0.0216 | 0.0050 |
| 480 | 96 | 5 | 0.0076 | 0.0083 |
| 960 | 96 | 10 | 0.0075 | 0.0021 |
| 1920 | 96 | 20 | 0.0075 | 0.0021 |

D (two-point WSS estimate divided by exact, over the 16 phases where |tau| > 20 percent of its peak):

| pixel | min | mean | max | peak WSS ratio | time-average ratio |
|---|---|---|---|---|---|
| 0.5 mm | 0.807 | 0.952 | 1.357 | 0.852 | 0.905 |
| 0.25 mm | 0.890 | 0.971 | 1.187 | 0.921 | 0.947 |

**Interpretation:**
- A: with VENC below the peak speed the centre wraps (raw -0.089 m/s instead of +0.5 m/s, predicted -0.087). The raw RMS of 1.1737 equals 2 VENC / peak = 1.1745 because all interior pixels wrapped. Spatial unwrapping recovers the profile (centre 0.498 m/s) because neighbouring pixels differ by less than pi in phase. The unwrapped RMS (0.0041) is larger than at weak encoding, probably because strong encoding makes the pixel phase deviate from k times the mean velocity (not tested).
- B: signal magnitude falls with fluctuation strength as predicted, within 0.8 percent (the measured values are 0.2 to 0.6 percent lower, and 0.17 percent lower even without fluctuations, probably from the ordinary velocity gradient across pixels, not tested). The velocity RMS equals sigma / sqrt(N), which is a finite-spin-count effect (10 spins per pixel), not a physical turbulence effect; the physical consequence of non-laminar flow is the magnitude loss, which lowers the effective SNR (Report 05) and so raises velocity noise.
- C: results at 0.5 mm do not depend on the spin count from 10 to 40 per pixel. At 0.25 mm, 5 spins per pixel gave a wall-versus-box error of 0.0083, but 10 and 20 gave 0.0021, which explains the unexplained result in Report 04 and agrees with the 10 to 20 spins per voxel reported in the literature. The wall error against the true velocity does not depend on spin count, so it is partial volume.
- D: the 0.5 mm results are identical to Report 06. Halving the pixel size roughly halves the error (peak WSS error from 15 to 8 percent, time-average from 9.5 to 5.3 percent) and narrows the range of the ratio (0.81 to 1.36 becomes 0.89 to 1.19). This is consistent with a poorly resolved boundary layer (sqrt(2 mu / (rho w)) = 1.0 mm: 2 pixels at 0.5 mm, 4 at 0.25 mm) but does not prove it, and the phase-dependent error remains (up to +19 percent at 0.25 mm).

**Limitations:** 1D chord; noise-free (A, C, D); white fluctuations uncorrelated between spins (B); quasi-static velocity; synthetic pressure waveform; one simple estimator; unwrapping only along one line with a smooth profile.

**Next steps:** slice-selective RF check; figures and a live demo; decide on a 2D cross-section.