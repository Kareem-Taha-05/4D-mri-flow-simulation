# Report 02: Phase of a moving spin under a bipolar gradient

**Goal:** check that a spin moving at constant velocity v accumulates phase proportional to v under a bipolar gradient (the basis of phase-contrast MRI).

**Theory (Nishimura, flow encoding):** phase = -2π γ ∫ G(t) x(t) dt in Koma's convention. With x = x0 + v t, this gives phase = -2π γ v M1, where M1 = ∫ G t dt. For +G then -G, each lasting τ, M1 = -G τ², so phase = 2π γ v G τ². VENC (for a stationary reference) = π / (2π γ G τ²).

**Setup:** one spin, G = 10 mT/m, τ = 1 ms, v in {-1, -0.5, 0, 0.5, 1} m/s, motion defined with Motion(Translate, TimeRange, AllSpins). File: julia/03_moving_spin.jl.

**Results:**
- Phase (rad) relative to v = 0: -2.6752, -1.3376, 0, 1.3376, 2.6752.
- Fitted slope 2.67522132 rad per m/s versus theory 2.67522126 (relative difference about 2e-8, Float32 precision).
- Signal magnitude 0.9978 for every v (T2 decay over about 2 ms, independent of v).
- VENC for this test about 1.17 m/s.
- Wrapping test: for v = 1.5 m/s the phase was -2.2704 rad, which equals 2.6752 × 1.5 = 4.0128 rad minus 2π, as predicted (the scanner would report about -0.849 m/s). The linear fit uses only points below VENC (about 1.17 m/s).

**Interpretation:** Koma's gradient phase accumulation for a moving spin matches theory. Sign convention: phase = -2π γ ∫ G x dt, consistent with the FID test.

**Limitations / next steps:** one spin, constant velocity. Next: wrapping test (v = 1.5 m/s), different velocities per spin, many spins in a voxel, spins leaving the volume.
