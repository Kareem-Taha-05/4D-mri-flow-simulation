"""Writes koma_reference.csv: the numbers KomaMRI must reproduce (koma_tests.jl, STEP 4-5).
Same gradients as pc4d_sim.py (lobe tau = 2 ms, VENC = 0.6 m/s)."""
import os
import numpy as np
from bloch_python import GAMMA, make_pc_pair, first_moment, pc_phase
dt, tau, venc = 1e-5, 2e-3, 0.6
Gref, Genc = make_pc_pair(venc, dt, tau)
M1r, M1e = first_moment(Gref, dt), first_moment(Genc, dt)
print(f"G0_enc = {Genc[:,2].max():.5f} T/m, G0_ref = {Gref[:,2].max():.5f} T/m, tau = {tau}")
print(f"M1_ref = {M1r:.3e}, M1_enc = {M1e:.3e}, dM1 = {M1e-M1r:.3e}")
v = np.array([0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8])
rows = ["v_mps,phase_ref_rad,phase_enc_rad,dphi_rad,v_recovered_mps"]
for x in v:
    pr, pe = pc_phase(x, Gref, dt), pc_phase(x, Genc, dt)
    d = np.angle(np.exp(1j*(pe-pr)))
    rows.append(f"{x},{pr:.6f},{pe:.6f},{d:.6f},{d/(GAMMA*(M1e-M1r)):.6f}")
# 4-spin voxel (complex-sum test): velocities 0.1..0.4 -> expected |S|/N and velocity from arg(S)
vs = np.array([0.1, 0.2, 0.3, 0.4])
Se = np.mean([np.exp(1j*pc_phase(x, Genc, dt)) for x in vs]); Sr = np.mean([np.exp(1j*pc_phase(x, Gref, dt)) for x in vs])
print(f"4-spin voxel: |S_enc|/N = {abs(Se):.4f}, v from arg(S) = {np.angle(Se*np.conj(Sr))/(GAMMA*(M1e-M1r)):.4f} m/s (mean v = 0.25)")
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
os.makedirs(RES, exist_ok=True)
open(os.path.join(RES, "koma_reference.csv"), "w").write("\n".join(rows) + "\n")
print("\n".join(rows))
