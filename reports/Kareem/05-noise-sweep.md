# Report 05: Noise (SNR) in the 1D phase-contrast velocity profile

**Goal:** test the effect of noise on velocity accuracy, check the standard phase-contrast noise formula, and explain an anomaly at low SNR.

**Theory (Nishimura, SNR and noise):** thermal noise is complex Gaussian. A pixel with SNR = S / sigma (sigma per real or imaginary part) has phase noise of about 1/SNR rad. A velocity map computed from the phase difference of two scans has sigma_v = sqrt(2) / (k SNR) = sqrt(2) VENC / (pi SNR), proportional to VENC and inversely proportional to SNR. Speeds above VENC wrap (alias) by 2 VENC.

**Setup (julia/07_noise_sweep.jl):**
- The 1D tube of Report 04: 480 spins, R = 3 mm, Vmax = 0.5 m/s, FOV 24 mm, dt = 100 us, flow-encoding lobes of 1 ms.
- The flow-encoded and reference scans were simulated once in Koma. Complex Gaussian noise was then added to the raw samples, independently in the two scans, 400 trials per case with a fixed seed.
- Reconstruction: inverse DFT matrix including the 1/N factor, so pixel noise = raw noise / sqrt(N). SNR_ref is the pixel SNR of the 0.5 mm reference image; the same raw noise was used for every pixel size in Table C.
- Interior = |y| <= R - 1.5 mm (7 pixels at 0.5 mm); wall = within 0.75 mm of |y| = R. Errors are RMS divided by Vmax.

**Results:**

Table A, 0.5 mm pixels, G = 20 mT/m (VENC 0.587 m/s):

| SNR_ref | sigma_v measured | predicted | RMS interior | RMS wall |
|---|---|---|---|---|
| 10 | 0.0634 | 0.0529 | 0.0676 | 0.0585 |
| 20 | 0.0268 | 0.0264 | 0.0268 | 0.0344 |
| 50 | 0.0107 | 0.0106 | 0.0107 | 0.0234 |
| 100 | 0.0054 | 0.0053 | 0.0054 | 0.0213 |
| infinite | 0.0 | 0.0 | 0.0007 | 0.0205 |

Table B, 0.5 mm pixels, SNR_ref = 30:

| G (mT/m) | VENC (m/s) | sigma_v measured | predicted | RMS interior |
|---|---|---|---|---|
| 5 | 2.349 | 0.0705 | 0.0705 | 0.0707 |
| 10 | 1.174 | 0.0354 | 0.0352 | 0.0355 |
| 20 | 0.587 | 0.0179 | 0.0176 | 0.0179 |

Table C, G = 20 mT/m, same raw noise for all pixel sizes:

| SNR_ref | pixel (mm) | effective SNR | sigma_v meas | pred | RMS interior | RMS wall |
|---|---|---|---|---|---|---|
| 30 | 1.0 | 42.5 | 0.0127 | 0.0124 | 0.0144 | 0.0754 |
| 30 | 0.5 | 30.0 | 0.0179 | 0.0176 | 0.0179 | 0.0276 |
| 30 | 0.25 | 21.2 | 0.0257 | 0.0250 | 0.0257 | 0.0261 |
| 100 | 1.0 | 141.6 | 0.0038 | 0.0037 | 0.0075 | 0.0746 |
| 100 | 0.5 | 100.0 | 0.0054 | 0.0053 | 0.0054 | 0.0213 |
| 100 | 0.25 | 70.5 | 0.0077 | 0.0075 | 0.0077 | 0.0104 |

Table D, wrap check at SNR_ref = 10, 0.5 mm pixels:

| G (mT/m) | VENC (m/s) | sigma_v measured | predicted | RMS interior | wrapped samples (of 19200) |
|---|---|---|---|---|---|
| 20 | 0.587 | 0.0634 | 0.0529 | 0.0676 | 1 |
| 10 | 1.174 | 0.1066 | 0.1057 | 0.1068 | 0 |

**Interpretation:**
- Measured velocity noise agrees with sqrt(2) / (k SNR) within about 2 percent for SNR >= 20 and in every row of Tables B and C. This validates the noise model and the SNR definition.
- sigma_v is proportional to VENC (measured ratios 3.94 : 1.98 : 1 for VENC ratios 4 : 2 : 1). A smaller VENC gives better velocity sensitivity but wraps sooner.
- In the tube interior the error is almost all noise. At the wall it flattens to a resolution floor (about 0.02 at 0.5 mm) as SNR rises, so more SNR cannot fix partial volume; only smaller pixels can.
- With fixed raw noise, finer pixels hold fewer spins and have lower SNR. At SNR_ref = 30, going from 0.5 to 0.25 mm improves the wall error by only about 5 percent (resolution error falls, noise error rises). At SNR_ref = 100 the improvement is large. The best pixel size depends on SNR.
- Anomaly at SNR 10, G = 20 mT/m: measured sigma_v was 20 percent above the prediction and the RMS exceeded sigma_v (biased errors). Repeating at G = 10 mT/m (VENC 1.174 m/s) gave a measured/predicted ratio of 1.008 and no bias (RMS 0.1068 vs sigma 0.1066).
- Cause: a direct count (400 trials x 48 pixels = 19200 samples) found 1 wrapped sample at G = 20 mT/m and 0 at G = 10 mT/m. The tube centre moves at 0.5 m/s, 15 percent below the G = 20 wrap point (0.587 m/s), so noise occasionally pushes it over. A wrapped sample has an error of 2 VENC = 1.174 m/s, i.e. 2.35 Vmax, squared 5.5.
- Check 1 (RMS): one such sample adds 5.5 / (7 interior pixels x 400 trials) = 2.0e-3 to the interior mean-square error. The observed excess is 0.0676^2 - 0.0529^2 = 1.8e-3 (agreement within about 10 percent).
- Check 2 (spread): if the sample is in the central pixel, that pixel's standard deviation becomes sqrt(0.0529^2 + 5.5/400) = 0.129, and the average over the 7 interior pixels is (6 x 0.0529 + 0.129) / 7 = 0.064, matching the measured 0.0634.
- Design implication: VENC needs a margin above the peak speed, at the price of higher velocity noise (sigma_v is proportional to VENC). Rare wrap events dominate RMS errors.

**Limitations:** white Gaussian noise on the raw signal only, independent between the two scans; the sigma_v formula assumes high SNR; steady flow; 1D chord of spins; no coil sensitivities or parallel imaging; the single wrapped sample is a rare event (one in 19200), so the diagnosis rests on one observation plus two consistency checks and a control case with zero wraps.

**Next steps:** pulsatile (Womersley) flow over about 16 cardiac phases; wrapping (VENC sweep) and non-laminar experiments on a full profile.