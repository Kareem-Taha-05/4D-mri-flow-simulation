# Report 03: Intravoxel dephasing for a Poiseuille velocity distribution

**Goal:** check that Koma handles many spins with different velocities, summing their complex signals in one voxel, and observe intravoxel dephasing.

**Theory (Nishimura, flow encoding):** each spin gets phase k·v with k = 2π γ G τ² (bipolar gradient, +G then -G, each lasting τ). The voxel signal is the complex sum S = Σ exp(i k v_n). Its magnitude drops when the velocities spread (intravoxel dephasing), approximately 1 - k²σ_v²/2 for small k, and its phase equals k·v_mean only for weak encoding.

**Setup:** 41 spins evenly spaced across a tube of radius 3 mm (spread along y), parabolic velocity along x with Vmax = 0.5 m/s (mean 0.333 m/s, σ_v about 0.149 m/s), one Motion(Translate, TimeRange, SpinRange) per spin, T1 = T2 = 1 s, τ = 1 ms, G = 5, 10, 20, 40 mT/m. Signals are normalized by a no-gradient reference. File: julia/04_poiseuille_voxel.jl.

**Results (Koma vs independent prediction mean(exp(i k v))):**

| G (mT/m) | k (rad per m/s) | abs Koma | abs predicted | angle Koma | angle predicted |
|---|---|---|---|---|---|
| 5 | 1.338 | 0.9783 | 0.9783 | 0.4357 | 0.4357 |
| 10 | 2.675 | 0.9152 | 0.9152 | 0.8776 | 0.8776 |
| 20 | 5.35 | 0.6925 | 0.6925 | 1.8152 | 1.8152 |
| 40 | 10.701 | 0.2853 | 0.2853 | -1.7051 | -1.7051 |

**Interpretation:** Koma reproduces the complex sum over spins exactly. The magnitude falls as encoding gets stronger (dephasing). At G = 40 mT/m the measured phase (-1.71 rad) differs from the phase of the mean velocity (3.57 rad wrapped to -2.71 rad), so the voxel phase is not the phase of the mean velocity when the velocity spread is large.

**Limitations / next steps:** one voxel, a 1D line of spins (evenly spaced, not area-weighted), no spatial encoding. Next: add a readout gradient to get a 1D profile (magnitude and phase vs position) and compare with the analytic velocity profile.