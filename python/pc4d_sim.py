"""
2D+time phase-contrast (4D-flow style) MRI simulator  -  extends bloch_python.py
==========================================================================
Pipeline (matches the proposal, Sections 3-6):
  vessel phantom (random spins in every voxel, static tissue + lumen)
  -> flow model (Poiseuille / Womersley, optional random fluctuation)
  -> two acquisitions (flow-compensated + bipolar velocity-encoded), through-plane (z) encoding
  -> per-spin phase  phi = gamma * integral G(t) z(t) dt   (z(t) from time-dependent velocity)
  -> Cartesian k-space  S(kx,ky) = sum_n exp(-i2pi(kx x_n + ky y_n)) exp(i phi_n)
  -> complex Gaussian noise -> inverse DFT -> magnitude / phase-difference / velocity maps
Spins are summed as complex numbers (never averaged velocities), so intravoxel dephasing,
partial volume at the wall, spin-sampling error and Gibbs truncation all appear naturally.
Ideal gradients/RF are assumed (as in the proposal's baseline); relaxation during the short
encode is neglected (all spins have equal weight). Validated against the Bloch engine in
bloch_python.py (cross_check()).
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import jv
from bloch_python import GAMMA, make_pc_pair, first_moment, pc_phase

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "figures") + os.sep
os.makedirs(OUT, exist_ok=True)
R, FOV, PEAK = 3e-3, 24e-3, 0.5          # vessel radius, FOV, peak speed [SI]
TAU, DT = 2e-3, 1e-5                       # lobe duration, gradient raster


# ------------------------------------------------------------------ flow models
class Poiseuille:
    name = "Poiseuille"
    def __init__(self, umax=PEAK, R=R): self.umax, self.R, self.T = umax, R, 1.0
    def u(self, r, t):
        r = np.asarray(r, float); t = np.atleast_1d(t)[:, None]
        return np.broadcast_to(self.umax * np.clip(1 - (r / self.R) ** 2, 0, None), (t.shape[0], r.size)).copy()


class Womersley:
    """u(r,t) = Us(1-r^2/R^2) + Re sum_n A_n [1 - J0(L_n r/R)/J0(L_n)] exp(i n w t),
       L_n = i^1.5 Wo sqrt(n);  A_n = P_n/(i n w rho) (velocity amplitudes, chosen for a
       carotid-like waveform) ; whole profile scaled so the max centreline speed = peak."""
    name = "Womersley"
    def __init__(self, R=R, bpm=60, rho=1060., mu=3.5e-3, peak=PEAK, Us=0.10, A=None):
        self.R, self.T = R, 60. / bpm
        self.w = 2 * np.pi / self.T
        self.Wo = R * np.sqrt(self.w * rho / mu)
        self.Us = Us
        self.A = np.array([0.30 * np.exp(-0.6j), 0.16 * np.exp(-1.5j), 0.07 * np.exp(-2.5j),
                           0.03 * np.exp(-3.4j)]) if A is None else np.asarray(A, complex)
        self.L = 1j ** 1.5 * self.Wo * np.sqrt(np.arange(1, len(self.A) + 1))
        tt = np.linspace(0, self.T, 400, endpoint=False)
        self.scale = 1.0
        self.scale = peak / self.u(np.array([0.0]), tt).max()
    def u(self, r, t):
        r = np.atleast_1d(np.asarray(r, float)); t = np.atleast_1d(np.asarray(t, float))[:, None]
        x = np.clip(r / self.R, 0, 1)[None, :]
        out = self.Us * (1 - x ** 2) * np.ones_like(t)
        for n, (A, L) in enumerate(zip(self.A, self.L), start=1):
            prof = 1 - jv(0, L * x) / jv(0, L)                     # complex, (1,m)
            out = out + np.real(A * prof * np.exp(1j * n * self.w * t))
        out = out * self.scale
        return np.where(r[None, :] <= self.R, out, 0.0)


# ------------------------------------------------------------ encoding phases
def radial_phase(flow, G, t0, mode, rg):
    """Phase vs radius for gradient waveform G (z) starting at cardiac time t0.
       mode 'quasi' : constant velocity u(r, t_mid)        -> gamma * v * M1   (proposal's assumption)
       mode 'full'  : z(t)=int u dt  with time-varying u   -> gamma * sum G z dt  (includes acceleration)"""
    n = len(G); tk = t0 + (np.arange(n) + .5) * DT
    if mode == "quasi":
        v = flow.u(rg, t0 + 0.5 * n * DT)[0]
        return GAMMA * v * first_moment(np.stack([0 * G, 0 * G, G], 1), DT)
    v = flow.u(rg, tk)                                   # (n, m)
    z = np.cumsum(v, axis=0) * DT - 0.5 * v * DT         # midpoint position
    return GAMMA * np.sum(G[:, None] * z, axis=0) * DT


# --------------------------------------------------------------- the simulator
def voxel_truth(flow, t, N, sub=8):
    """analytic voxel-averaged velocity (includes static tissue / partial volume)."""
    dx = FOV / N
    s = (np.arange(N * sub) + .5) * dx / sub - FOV / 2
    X, Y = np.meshgrid(s, s, indexing="ij")
    v = flow.u(np.hypot(X, Y).ravel(), t)[0].reshape(N * sub, N * sub)
    return v.reshape(N, sub, N, sub).mean(axis=(1, 3))

def acquire(flow, phase_idx=0, nphase=16, venc=1.2 * PEAK, N=24, nspv=20, snr=np.inf,
            mode="full", sigma_v=0.0, seed=0, ref_shared_noise=False):
    rng = np.random.default_rng(seed)
    dx = FOV / N
    ii, jj = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
    x = ((ii[..., None] + rng.random((N, N, nspv))) * dx - FOV / 2).ravel()
    y = ((jj[..., None] + rng.random((N, N, nspv))) * dx - FOV / 2).ravel()
    r = np.hypot(x, y)
    t0 = phase_idx / nphase * flow.T
    Gref, Genc = (g[:, 2] for g in make_pc_pair(venc, DT, TAU))
    rg = np.linspace(0, flow.R if hasattr(flow, "R") else R, 241)
    ph = {}
    for name, G in (("ref", Gref), ("enc", Genc)):
        ph[name] = np.interp(r, rg, radial_phase(flow, G, t0, mode, rg), right=0.0)
    if sigma_v > 0:                                   # frozen random velocity fluctuation per spin
        dv = rng.normal(0, sigma_v, r.size) * (r < flow.R)
        for name, G in (("ref", Gref), ("enc", Genc)):
            ph[name] = ph[name] + GAMMA * dv * first_moment(np.stack([0 * G, 0 * G, G], 1), DT)
    dM1 = first_moment(np.stack([0 * Genc, 0 * Genc, Genc], 1), DT) - \
          first_moment(np.stack([0 * Gref, 0 * Gref, Gref], 1), DT)
    k = (np.arange(N) - N // 2) / FOV
    xc = (np.arange(N) + .5) * dx - FOV / 2
    Ex, Ey = np.exp(-2j * np.pi * k[:, None] * x[None]), np.exp(-2j * np.pi * k[:, None] * y[None])
    Fx = np.exp(2j * np.pi * xc[:, None] * k[None])
    norm = N * N * nspv
    img = {}
    for name in ("ref", "enc"):
        S = Ex @ (np.exp(1j * ph[name])[:, None] * Ey.T)
        img[name] = (S, )
    # noise level from noise-free lumen magnitude
    I0 = Fx @ img["ref"][0] @ Fx.T / norm
    Xc, Yc = np.meshgrid(xc, xc, indexing="ij"); rc = np.hypot(Xc, Yc)
    lumen = rc < 0.7 * flow.R
    sig_img = 0.0 if np.isinf(snr) else np.abs(I0[lumen]).mean() / snr
    out = {}
    for name in ("ref", "enc"):
        S = img[name][0]
        if sig_img > 0:
            sk = sig_img * N * nspv
            S = S + sk * (rng.normal(size=S.shape) + 1j * rng.normal(size=S.shape)) / np.sqrt(2)
        out[name] = Fx @ S @ Fx.T / norm
    dphi = np.angle(out["enc"] * np.conj(out["ref"]))
    v = dphi / (GAMMA * dM1)
    tmid = t0 + 0.5 * len(Genc) * DT
    return dict(mag=np.abs(out["ref"]), mag_enc=np.abs(out["enc"]), dphi=dphi, v=v,
                vtrue=voxel_truth(flow, tmid, N), rc=rc, dx=dx, N=N, venc=venc, t=tmid)

def metrics(a):
    err = np.abs(a["v"] - a["vtrue"]) / PEAK
    interior = a["rc"] < 0.5 * R
    wall = np.abs(a["rc"] - R) < 0.75 * a["dx"] + 1e-9
    f = lambda m: err[m].mean() if m.any() else np.nan
    return f(interior), f(wall)


# ------------------------------------------------------------------ validation
def cross_check():
    """quasi-steady phase of this simulator vs the independent Bloch solver (bloch_python)"""
    fl = Poiseuille(); rg = np.array([0.0, 1e-3, 2e-3, 2.9e-3])
    Gref, Genc = (g[:, 2] for g in make_pc_pair(0.6, DT, TAU))
    G3 = make_pc_pair(0.6, DT, TAU)[1]
    mine = radial_phase(fl, Genc, 0.0, "quasi", rg)
    bloch = np.array([pc_phase(float(fl.u(r, 0)[0, 0]), G3, DT) for r in rg])
    print(f"[cross-check] max |phase(sim) - phase(Bloch engine)| = {np.max(np.abs(mine-bloch)):.2e} rad")


# ------------------------------------------------------------------ experiments
def main():
    cross_check()
    wo, po = Womersley(), Poiseuille()
    print(f"Womersley number = {wo.Wo:.2f}  (proposal: about 4),  peak centreline speed = "
          f"{wo.u(np.array([0.]), np.linspace(0, 1, 400, endpoint=False)).max():.3f} m/s")
    cm = "RdBu_r"
    ext = [-FOV/2e-3, FOV/2e-3] * 2

    # ---- S2: steady Poiseuille, 0.5 mm voxels
    a = acquire(po, N=48, nspv=20, snr=50)
    i, w = metrics(a)
    print(f"[S2 Poiseuille N=48 SNR50]  interior err {100*i:.2f}% of peak, wall-voxel err {100*w:.2f}%")
    fig, ax = plt.subplots(1, 4, figsize=(17, 4))
    for k_, (im, tt, kw) in enumerate([(a["mag"], "Magnitude", dict(cmap="gray")),
                                      (a["dphi"], "Phase difference (rad)", dict(cmap=cm, vmin=-np.pi, vmax=np.pi)),
                                      (a["v"], "Velocity (m/s)", dict(cmap=cm, vmin=-PEAK, vmax=PEAK))]):
        h = ax[k_].imshow(im.T, origin="lower", extent=ext, **kw); ax[k_].set_title(tt); plt.colorbar(h, ax=ax[k_])
    c = a["N"] // 2
    xs = (np.arange(a["N"]) + .5) * a["dx"] * 1e3 - FOV / 2 * 1e3
    xx = np.linspace(-3, 3, 200)
    ax[3].plot(xx, po.u(np.abs(xx) * 1e-3, 0)[0], "--", label="analytic (point)")
    ax[3].plot(xs, a["vtrue"][:, c], "x", label="voxel-averaged analytic")
    ax[3].plot(xs, a["v"][:, c], "o-", ms=3, label="recovered")
    ax[3].set_xlabel("x (mm)"); ax[3].set_title("Profile through centre"); ax[3].legend(fontsize=7)
    plt.tight_layout(); plt.savefig(OUT + "fig1_steady_flow.png", dpi=110); plt.close()

    # ---- S3: Womersley, 16 phases, N=24
    nph = 16
    res = [acquire(wo, p, nph, N=24, nspv=20, snr=50, seed=p) for p in range(nph)]
    resq = [acquire(wo, p, nph, N=24, nspv=20, snr=np.inf, mode="quasi", seed=p) for p in range(nph)]
    resf = [acquire(wo, p, nph, N=24, nspv=20, snr=np.inf, mode="full", seed=p) for p in range(nph)]
    c = 12
    rec = np.array([r_["v"][c, c] for r_ in res]); tru = np.array([r_["vtrue"][c, c] for r_ in res])
    tt = np.linspace(0, 1, 200, endpoint=False)
    errq = np.mean([np.abs(q["v"] - q["vtrue"])[q["rc"] < .5*R].mean() for q in resq]) / PEAK
    errf = np.mean([np.abs(q["v"] - q["vtrue"])[q["rc"] < .5*R].mean() for q in resf]) / PEAK
    print(f"[S3 Womersley N=24, 16 phases, SNR50] centre-voxel rms err = "
          f"{100*np.sqrt(np.mean((rec-tru)**2))/PEAK:.2f}% of peak")
    print(f"[S3 noise-free] interior err: constant-velocity assumption {100*errq:.2f}% vs "
          f"time-varying velocity during encode {100*errf:.2f}% of peak")
    fig = plt.figure(figsize=(18, 8.5))
    gs = fig.add_gridspec(3, 8, height_ratios=[1, 1, 1.6])
    for p in range(nph):
        a_ = fig.add_subplot(gs[p // 8, p % 8])
        a_.imshow(res[p]["v"].T, origin="lower", cmap=cm, vmin=-PEAK, vmax=PEAK, extent=ext)
        a_.set_title(f"t={p/nph:.2f} s", fontsize=8); a_.axis("off")
    axw = fig.add_subplot(gs[2, 0:4])
    axw.plot(tt, wo.u(np.array([0.]), tt)[:, 0], "--", label="Womersley centreline")
    axw.plot(np.arange(nph) / nph, tru, "x", label="voxel-averaged analytic")
    axw.plot(np.arange(nph) / nph, rec, "o-", label="recovered (SNR 50)")
    axw.set_xlabel("time in cycle (s)"); axw.set_ylabel("m/s"); axw.legend(fontsize=7); axw.set_title("Centre voxel waveform")
    axp = fig.add_subplot(gs[2, 4:8])
    pk = int(np.argmax(tru)); xs = (np.arange(24) + .5) * FOV / 24 * 1e3 - FOV / 2 * 1e3
    axp.plot(xs, resf[pk]["vtrue"][:, 12], "x", label="analytic (voxel avg)")
    axp.plot(xs, resf[pk]["v"][:, 12], "o-", label="recovered, noise-free")
    axp.plot(xs, res[pk]["v"][:, 12], "s-", ms=3, label="recovered, SNR 50")
    axp.set_title(f"Profile at peak systole (phase {pk})"); axp.set_xlabel("x (mm)"); axp.legend(fontsize=7)
    plt.tight_layout(); plt.savefig(OUT + "fig2_pulsatile_16phases.png", dpi=110); plt.close()

    # ---- S4: VENC sweep (peak-systole phase)
    pk = int(np.argmax([wo.u(np.array([0.]), p / nph)[0, 0] for p in range(nph)]))
    mult = [0.25, 0.5, 0.8, 1.0, 1.2, 2.0]
    fig, ax = plt.subplots(2, 4, figsize=(17, 8))
    cen_err = []
    for m_ in mult:
        b = acquire(wo, pk, nph, venc=m_ * PEAK, N=24, nspv=20, mode="full")
        cen_err.append((b["v"][12, 12], b["vtrue"][12, 12]))
        print(f"[S4] VENC={m_:.2f}xpeak ({m_*PEAK:.3f} m/s): centre v_rec={b['v'][12,12]:+.3f}, "
              f"true={b['vtrue'][12,12]:+.3f}")
    for k_, m_ in enumerate([0.5, 1.2]):
        b = acquire(wo, pk, nph, venc=m_ * PEAK, N=24, nspv=20, mode="full")
        h = ax[0, k_].imshow(b["v"].T, origin="lower", cmap=cm, vmin=-PEAK, vmax=PEAK, extent=ext)
        ax[0, k_].set_title(f"velocity map, VENC={m_}×peak"); plt.colorbar(h, ax=ax[0, k_])
    ax[0, 2].plot(mult, [c_[0] for c_ in cen_err], "o-", label="recovered"); ax[0, 2].plot(mult, [c_[1] for c_ in cen_err], "--", label="true")
    ax[0, 2].set_xlabel("VENC / peak"); ax[0, 2].set_ylabel("centre velocity (m/s)"); ax[0, 2].legend(); ax[0, 2].set_title("Wrapping onset")

    # ---- S5: non-laminar fluctuation
    sig_list = [0, 0.05, 0.10, 0.20]
    mg, ve, pn = [], [], []
    for s in sig_list:
        b = acquire(wo, pk, nph, venc=1.2 * PEAK, N=24, nspv=50, sigma_v=s * PEAK, seed=3)
        lum = b["rc"] < 0.5 * R
        mg.append(b["mag_enc"][lum].mean()); ve.append(np.abs(b["v"] - b["vtrue"])[lum].mean() / PEAK)
    print("[S5] enc-image lumen magnitude vs fluctuation SD (0,5,10,20% peak):", np.round(mg, 3),
          " interior err % of peak:", np.round(100 * np.array(ve), 2))
    ax[0, 3].plot(np.array(sig_list) * 100, np.array(mg) / mg[0], "o-"); ax[0, 3].set_xlabel("velocity SD (% of peak)")
    ax[0, 3].set_ylabel("lumen |S| (normalised)"); ax[0, 3].set_title("S5: intravoxel dephasing")

    # ---- S6: voxel size x SNR, spins per voxel
    Ns, snrs, nreal = [12, 24, 48], [np.inf, 50, 20, 10], 4
    tab_i = np.zeros((len(Ns), len(snrs))); tab_w = tab_i.copy()
    for a_i, N in enumerate(Ns):
        for b_i, s in enumerate(snrs):
            vals = [metrics(acquire(wo, pk, nph, N=N, nspv=20, snr=s, seed=100 + q)) for q in range(1 if np.isinf(s) else nreal)]
            tab_i[a_i, b_i], tab_w[a_i, b_i] = np.nanmean([v_[0] for v_ in vals]), np.nanmean([v_[1] for v_ in vals])
    print("[S6] interior error % of peak (rows voxel 2.0/1.0/0.5 mm, cols SNR inf/50/20/10):\n",
          np.round(100 * tab_i, 2))
    print("[S6] wall-voxel error % of peak:\n", np.round(100 * tab_w, 2))
    for k_, (tab, nm) in enumerate([(tab_i, "interior"), (tab_w, "wall voxels")]):
        for a_i, N in enumerate(Ns):
            ax[1, k_].plot(range(len(snrs)), 100 * tab[a_i], "o-", label=f"{FOV/N*1e3:.1f} mm voxel")
        ax[1, k_].set_xticks(range(len(snrs))); ax[1, k_].set_xticklabels(["noise-free", "50", "20", "10"])
        ax[1, k_].set_xlabel("SNR"); ax[1, k_].set_ylabel("error (% of peak)"); ax[1, k_].set_title(f"S6: {nm} error"); ax[1, k_].legend(fontsize=7)
    spv = [5, 10, 20, 50]; med, p90 = [], []
    for n_ in spv:
        e = [metrics(acquire(wo, pk, nph, N=24, nspv=n_, seed=200 + q))[0] for q in range(20)]
        med.append(np.median(e)); p90.append(np.percentile(e, 90))
    print("[S6] interior error vs spins/voxel (5,10,20,50), 20 random seeds:  median",
          np.round(100 * np.array(med), 2), " 90th pct", np.round(100 * np.array(p90), 2), "% of peak")
    ax[1, 2].plot(spv, 100 * np.array(med), "o-", label="median"); ax[1, 2].plot(spv, 100 * np.array(p90), "s--", label="90th percentile")
    ax[1, 2].set_xlabel("spins per voxel"); ax[1, 2].set_ylabel("interior error (% of peak)"); ax[1, 2].legend(fontsize=7)
    ax[1, 2].set_title("S6: spin-sampling error (noise-free)")
    ax[1, 3].axis("off")
    plt.tight_layout(); plt.savefig(OUT + "fig3_experiments.png", dpi=110); plt.close()

if __name__ == "__main__":
    main()
