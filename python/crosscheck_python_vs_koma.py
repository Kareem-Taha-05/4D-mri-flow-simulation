"""Cross-check: the independent NumPy Bloch solver (bloch_python.py) against the numbers printed by our KomaMRI scripts.

Koma numbers come from julia/03_moving_spin.jl and julia/04_poiseuille_voxel.jl (also 05_path_voxel.jl):
  bipolar gradient +G then -G, tau = 1 ms, G = 10 mT/m: phase slope 2.67522132 rad per (m/s); v = 1.5 m/s wraps to -2.2704 rad.
  41 spins across a tube (R = 3 mm, Vmax = 0.5 m/s, parabolic): voxel signal for G = 5, 10, 20, 40 mT/m.
Koma's phase sign convention is the negative of this solver's (global sign), so we compare magnitudes and the negated angle.

Run:  python crosscheck_python_vs_koma.py      (prints a table and PASS / FAIL)
"""
import numpy as np
from bloch_python import lobes, pc_phase

dt, tau = 1e-5, 1e-3
ok = True

# ---- 1) single moving spin
G = lobes([+1, -1], tau, dt, 0.01)
vs = np.array([-1.0, -0.5, 0.0, 0.5, 1.0])
ph = np.array([pc_phase(v, G, dt) for v in vs])
slope = np.polyfit(vs, ph, 1)[0]
koma_slope = 2.67522132
rel = abs(abs(slope) - koma_slope) / koma_slope
print(f"slope: python {slope:+.6f} rad per m/s, Koma {koma_slope:+.6f}  (relative difference of magnitudes {rel:.1e})")
ok &= rel < 1e-5
w = np.angle(np.exp(1j * pc_phase(1.5, G, dt)))
print(f"v = 1.5 m/s wraps to: python {w:+.4f} rad, Koma -2.2704 rad (negated python: {-w:+.4f})")
ok &= abs(-w - (-2.2704)) < 1e-3

# ---- 2) 41-spin Poiseuille voxel
R, Vmax, N = 3e-3, 0.5, 41
y = np.linspace(-R, R, N)
v = Vmax * (1 - (y / R) ** 2)
koma = {5: (0.9783, 0.4357), 10: (0.9152, 0.8776), 20: (0.6925, 1.8152), 40: (0.2853, -1.7051)}
print("\nG (mT/m) | |S| python | |S| Koma | -angle python | angle Koma")
for g, (km, ka) in koma.items():
    Gg = lobes([+1, -1], tau, dt, g * 1e-3)
    p = np.array([pc_phase(x, Gg, dt) for x in v])
    S = np.mean(np.exp(1j * p))
    print(f"{g:8d} | {abs(S):10.4f} | {km:8.4f} | {-np.angle(S):+13.4f} | {ka:+10.4f}")
    ok &= abs(abs(S) - km) < 6e-4 and abs(-np.angle(S) - ka) < 6e-4
print("\nRESULT:", "PASS" if ok else "FAIL")
