# Report 01: Single-spin FID check in KomaMRI

**Goal:** check that Koma's Bloch engine reproduces T2 relaxation and free precession for one spin.

**Theory (Nishimura, Bloch equation):** after a 90° pulse, the transverse magnetization decays as exp(-t/T2) and rotates at the off-resonance frequency.

**Setup:** one spin, hard 90° RF pulse, T1 = 0.5 s, T2 = 0.05 s, 100 ADC samples over 50 ms. File: julia/02_fid_check.jl. KomaMRI v0.15.0 (core 0.14.0), CPU, Float32.

**Results:**
- T2 from the slope of log|s|: 0.0500000494 s (true 0.05; relative error about 1e-6).
- With off-resonance 2π·100 rad/s, the estimated precession frequency was -100.0001 Hz (magnitude matches to about 1e-6; the sign is Koma's phase convention).

**Interpretation:** Koma's relaxation and precession match the analytic Bloch solution for one spin.

**Limitations / open issues:** single spin, no gradients, no motion.