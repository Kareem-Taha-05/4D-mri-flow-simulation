# Report 08: Independent Python cross-check and a 2D plus time extension

**Goal:** (A) check the KomaMRI results against an independent implementation; (B) describe and check the teammate's 2D plus time phase-contrast simulator (`python/pc4d_sim.py`) and relate it to our 1D results.

**Files (all under `python/`; outputs under `results/`):** `bloch_python.py` (NumPy Bloch solver with six tests), `crosscheck_python_vs_koma.py` (our comparison), `koma_reference.py` and `results/koma_reference.csv` (analytic targets, different gradients), `pc4d_sim.py` (2D plus time simulator). Not used: `koma_tests.jl` (never run, outdated Koma motion call; superseded by scripts 02 to 05).

## A. Independent Bloch solver against Koma

**Method of the solver:** per time step, rotate each spin's magnetization about the effective field (Rodrigues formula), then apply exact T1/T2 relaxation; spins move as r0 + v t; gradient along z. Written without any Koma code.

**Its own tests (all passed):** T2 decay after 90 degrees, max error 1.0e-4; off-resonance frequency 50.000 Hz for 50 Hz; T1 recovery after 180 degrees, max error 6.5e-4; bipolar gradient M0 = 0 and M1 = -1.000e-8 T s^2/m, phase equal to gamma v M1 to 3.3e-16 rad; VENC check 0.600 m/s and v = 0.8 m/s aliased to -0.400 m/s; intravoxel dephasing, |S|/N falling from 1.00 to 0.62 as the velocity SD goes 0 to 0.2 m/s; Poiseuille voxels, worst wall-voxel error 0.0007 m/s.

**Comparison with our Koma scripts (`crosscheck_python_vs_koma.py`, G = 10 mT/m for the single spin, tau = 1 ms):**

| quantity | Python | Koma |
|---|---|---|
| phase slope (rad per m/s) | -2.675222 | +2.675221 |
| phase at v = 1.5 m/s (wrapped) | +2.2704 | -2.2704 |

41-spin Poiseuille voxel (R = 3 mm, Vmax = 0.5 m/s), tau = 1 ms:

| G (mT/m) | abs(S) Python | abs(S) Koma | angle(S) Python | angle(S) Koma |
|---|---|---|---|---|
| 5 | 0.9783 | 0.9783 | -0.4357 | +0.4357 |
| 10 | 0.9152 | 0.9152 | -0.8776 | +0.8776 |
| 20 | 0.6925 | 0.6925 | -1.8152 | +1.8152 |
| 40 | 0.2853 | 0.2853 | +1.7051 | -1.7051 |

**Interpretation:** magnitudes agree to the four printed digits (the slope to 2.5e-7 relative) and the angles agree up to a global sign, which is a phase convention (documented in `bloch_python.py`; Koma's convention was also seen in the FID test, where +100 Hz off-resonance gave -100 Hz). Two independent implementations (Julia/Koma and NumPy) therefore give the same physics for relaxation, precession, velocity-encoded phase, wrapping and the complex voxel sum.

## B. The 2D plus time simulator (`pc4d_sim.py`)

**What it is:** the signal of each spin is `exp(i phase)` with the phase computed analytically (`gamma * integral of G z dt`, either with constant velocity or with the time-varying velocity during encoding); the signals are summed explicitly into a 2D k-space, complex noise is added, and the image is reconstructed with an inverse DFT. A disc-shaped vessel with through-plane flow (Poiseuille or Womersley) is imaged with a velocity-encoded and a flow-compensated acquisition. It is **not** a Bloch simulation (no RF pulse, no relaxation, ideal gradients, no sequence timing).

**Check against the Bloch solver:** max |phase(sim) - phase(Bloch)| = 1.33e-15 rad.

**Results printed by the script (errors are mean absolute, as a percentage of the 0.5 m/s peak):**
- Womersley number 4.14, peak centreline speed 0.500 m/s.
- Steady Poiseuille, 48 x 48 pixels (0.5 mm), SNR 50: interior error 2.73 percent, wall-voxel error 1.64 percent.
- Womersley, 24 x 24 pixels (1 mm), 16 phases, SNR 50: centre-voxel rms error 1.42 percent. Noise-free interior error 1.53 percent with a constant-velocity assumption against 1.44 percent with the velocity varying during encoding (lobes of 2 ms in this code).
- VENC sweep at peak systole (centre truth +0.484 m/s): recovered -0.020, -0.021, -0.304, +0.498, +0.496, +0.486 m/s for VENC = 0.25, 0.5, 0.8, 1.0, 1.2, 2.0 times the peak. Wrapping starts below VENC = peak; at 0.8 x peak the error is about 2 VENC (0.8 m/s).
- Random velocity fluctuation (0, 5, 10, 20 percent of the peak; 50 spins per voxel): lumen magnitude 1.014, 1.005, 0.980, 0.888, i.e. normalized 0.9911, 0.9665, 0.8757. Our formula `sqrt(1/N + (1 - 1/N) exp(-(k sigma)^2))` with N = 50 and k = pi / 0.6 = 5.236 gives 0.9916, 0.9669, 0.8746.
- Voxel size and SNR sweep (rows 2.0, 1.0, 0.5 mm; columns noise-free, 50, 20, 10): interior errors 6.16/4.09/4.61/5.45, 4.42/3.89/4.00/4.28, 2.07/2.46/2.93/4.05 percent; wall errors 2.43/3.23/3.80/5.22, 3.57/3.52/3.71/4.34, 1.96/2.27/2.78/4.00 percent. Noise-free wall error at 0.5 mm: 1.96 percent, consistent with our 1D value of about 2 percent (RMS, different geometry).
- Interior error against spins per voxel (5, 10, 20, 50): median 4.91, 4.87, 2.81, 2.30 percent.

**Fixes made to the received code (no change to the physics):** output paths changed from an absolute sandbox path to `results/figures/` (relative to the file); the x-axis offset `FOV / 2e3` (0.012 mm) corrected to `FOV / 2 * 1e3` (12 mm), which had shifted the recovered profiles 12 mm away from the analytic curve in figures 1 and 2; the layout of figure 2 rebuilt because its axes overlapped. Figures regenerated.

**Differences from our 1D chain (so numbers must not be mixed):** 2D disc against a 1D chord; mean absolute error against RMS; randomly placed spins against evenly spaced spins; its SNR is magnitude over the total complex noise standard deviation (so SNR 50 there is about 71 in our per-component definition); a different Womersley waveform (same Wo, different harmonics, with flow reversal in diastole); flow-compensated reference with 2 ms lobes against our no-gradient reference with 1 ms lobes.

**Interpretation:** the analytic-phase model reproduces the Bloch phase to machine precision, so the 2D maps are a valid picture of phase-contrast signal formation for ideal gradients. Its results agree qualitatively and, where comparable, quantitatively with ours: wrapping, magnitude loss for random fluctuation (formula to about 0.1 percent), and a wall error of about 2 percent at 0.5 mm. Its interior errors (2 to 6 percent) are larger than ours (0.05 percent); a likely cause is the random placement of spins inside each voxel on a curved profile (not tested).

**Open items:** (1) in the fluctuation experiment the interior error decreases from 2.46 to 1.69 percent as the fluctuation grows from 0 to 20 percent, which is counter-intuitive and should be explained by the author; (2) test the spin-placement explanation by repeating with stratified (evenly spaced) spins; (3) a Koma run with the teammate's gradient design (2 ms lobes, G0 = 4.89 mT/m, flow-compensated reference) would complete the comparison with `koma_reference.csv`.

**Limitations:** the 2D simulator has no RF, relaxation or sequence timing; the cross-check covers constant-velocity spins and a single gradient axis.

## C. Interactive 2D demo (`python/demo_2d.py`)

A viewer built on `pc4d_sim.py`: through-plane flow in a disc, 48 x 48 (0.5 mm) or 24 x 24 (1 mm) pixels, sliders for the cardiac phase, VENC and random fluctuation, buttons for the flow model, pixel size and noise. Panels: signal retained (|flow-encoded| / |reference|), phase difference, measured velocity, error map (measured minus voxel-averaged truth), radial profile (rings one pixel wide) and numbers, including a ring-based two-point wall shear stress estimate (mu x mean velocity in the ring one pixel inside the wall / pixel size) against the exact value (-mu du/dr at the wall from a one-sided difference of the flow model). One update takes about 0.5 s. Same limits as section B (analytic phase, ideal gradients, no RF or relaxation).

**Observations (this waveform, SNR 50, 16 phases; one run, not a systematic study):**
- Centreline velocity is recovered closely over the cycle (the velocity maps and waveform agree with the voxel-averaged truth).
- Peak |wall shear stress|: exact 2.045 Pa at phase 1. The ring estimate is 1.712 Pa at 0.5 mm pixels (ratio 0.84, about 16 percent low) and 1.347 Pa at 1 mm pixels (ratio 0.66, about 34 percent low). The estimate also peaks one phase later than the exact value (phase 2 against phase 1 at 1 mm). Correlation between the exact and estimated waveforms over the cycle: 0.96 at 0.5 mm and 0.85 at 1 mm.
- For comparison, our Koma 1D chain gave a peak ratio of 0.85 (about 15 percent low) at 0.5 mm and 0.92 at 0.25 mm. The two models differ (2D ring against 1D chord, different waveform with diastolic flow reversal), so this is a qualitative agreement, not a validation.
- The mean of the signed wall shear stress over the cycle is not a meaningful comparison for this waveform because the wall shear stress changes sign in diastole; the demo prints the mean of the absolute value instead (0.658 Pa exact, 0.594 Pa estimated at 0.5 mm).
- With VENC set to 0.5 times the peak speed, the phase-difference map shows concentric wrap rings, the measured centre velocity is wrong (-0.006 against 0.496 m/s) and 68 pixels wrap.
