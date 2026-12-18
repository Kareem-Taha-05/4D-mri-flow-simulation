"""
Interactive 2D demo: a slice of the artery (built on pc4d_sim.py).

    python demo_2d.py                 interactive window with sliders (needs a display)
    python demo_2d.py --cycle         16 cardiac phases of velocity maps + wall shear stress over time
    python demo_2d.py --save out.png  save one snapshot of the default view without opening a window

What you see (through-plane flow along z, imaged in the x-y plane):
  magnitude | phase difference | measured velocity map (white circle = vessel wall)
  error map (measured - voxel-averaged truth, % of peak) | radial profile | numbers

Model: analytic per-spin phase + explicit 2D k-space sum + complex noise + inverse DFT
(see pc4d_sim.py). NOT a Bloch simulation: ideal gradients, no RF, no relaxation.
"""
import sys
import numpy as np
import matplotlib
import pc4d_sim as P                     # importing it selects the Agg backend
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, RadioButtons
from matplotlib.patches import Circle

MU = 3.5e-3                              # blood viscosity (Pa s)
FLOWS = {"Poiseuille": P.Poiseuille(), "Womersley": P.Womersley()}


def wss_exact(flow, t, h=1e-6):
    """exact wall shear stress -mu du/dr at r = R (second-order one-sided difference of the flow model)"""
    u = flow.u(np.array([P.R, P.R - h, P.R - 2 * h]), t)[0]
    return -MU * (3 * u[0] - 4 * u[1] + u[2]) / (2 * h)


def radial_profile(a, field):
    """mean and standard deviation of a map in rings one pixel wide"""
    rc, f, dx = a["rc"].ravel(), field.ravel(), a["dx"]
    edges = np.arange(0, 1.6 * P.R + dx, dx)
    idx = np.digitize(rc, edges) - 1
    cen = 0.5 * (edges[:-1] + edges[1:])
    mean = np.array([f[idx == i].mean() if (idx == i).any() else np.nan for i in range(len(cen))])
    std = np.array([f[idx == i].std() if (idx == i).any() else np.nan for i in range(len(cen))])
    return cen, mean, std


def ring_wss(a, v):
    """two-point wall shear stress estimate from the ring one pixel inside the wall (zero velocity at the wall)"""
    ring = np.abs(a["rc"] - (P.R - a["dx"])) < a["dx"] / 2
    return MU * v[ring].mean() / a["dx"] if ring.any() else np.nan


def compute(flow="Womersley", phase=4, venc_rel=1.2, N=48, snr=np.inf, fluct=0.0, nspv=20):
    fl = FLOWS[flow]
    a = P.acquire(fl, phase_idx=int(phase), nphase=16, venc=venc_rel * P.PEAK, N=int(N), nspv=nspv,
                  snr=snr, sigma_v=fluct * P.PEAK, seed=0)
    a["flow"] = fl
    a["wss_true"] = wss_exact(fl, a["t"])
    a["wss_est"] = ring_wss(a, a["v"])
    return a


class Demo2D:
    def __init__(self, flow="Womersley", phase=2, venc_rel=1.2, N=48, snr=np.inf, fluct=0.0):
        self.state = dict(flow=flow, phase=phase, venc_rel=venc_rel, N=N, snr=snr, fluct=fluct)
        self.fig = plt.figure(figsize=(16, 9.6))
        gs = self.fig.add_gridspec(2, 3, left=0.05, right=0.985, top=0.94, bottom=0.34, wspace=0.34, hspace=0.38)
        self.ax = [self.fig.add_subplot(gs[i // 3, i % 3]) for i in range(6)]
        ext = [-P.FOV / 2e-3, P.FOV / 2e-3] * 2
        kw = dict(origin="lower", extent=ext)
        a = compute(**self.state)
        self.im_mag = self.ax[0].imshow(self._retained(a).T, cmap="gray", vmin=0.3, vmax=1.1, **kw)
        self.im_ph = self.ax[1].imshow(a["dphi"].T, cmap="RdBu_r", vmin=-np.pi, vmax=np.pi, **kw)
        self.im_v = self.ax[2].imshow(a["v"].T, cmap="RdBu_r", vmin=-P.PEAK, vmax=P.PEAK, **kw)
        self.im_err = self.ax[3].imshow(100 * (a["v"] - a["vtrue"]).T / P.PEAK, cmap="PuOr", vmin=-15, vmax=15, **kw)
        for ax, im, ttl in ((self.ax[0], self.im_mag, "Signal retained: |flow-encoded| / |reference|"), (self.ax[1], self.im_ph, "Phase difference (rad)"),
                            (self.ax[2], self.im_v, "Measured velocity (m/s)"),
                            (self.ax[3], self.im_err, "Error: measured - truth (% of peak)")):
            ax.set_title(ttl); ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)")
            self.fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        for ax in self.ax[:4]:
            ax.add_patch(Circle((0, 0), P.R * 1e3, fill=False, ec="k", lw=0.8, ls="--"))
        self.ax[4].set_title("Radial profile (rings one pixel wide)")
        self.ax[5].axis("off")
        self._controls()
        self.update()

    @staticmethod
    def _retained(a):
        return a["mag_enc"] / np.maximum(a["mag"], 1e-12)

    def _controls(self):
        f = self.fig
        self.s_phase = Slider(f.add_axes([0.08, 0.22, 0.30, 0.03]), "cardiac phase", 0, 15, valinit=self.state["phase"], valstep=1)
        self.s_venc = Slider(f.add_axes([0.08, 0.15, 0.30, 0.03]), "VENC / peak", 0.25, 2.0, valinit=self.state["venc_rel"], valstep=0.05)
        self.s_fl = Slider(f.add_axes([0.08, 0.08, 0.30, 0.03]), "fluctuation / peak", 0.0, 0.2, valinit=self.state["fluct"], valstep=0.025)
        self.r_flow = RadioButtons(f.add_axes([0.46, 0.04, 0.13, 0.18]), list(FLOWS), active=list(FLOWS).index(self.state["flow"]))
        self.r_N = RadioButtons(f.add_axes([0.62, 0.04, 0.13, 0.18]), ["24 (1.0 mm)", "48 (0.5 mm)"], active=1 if self.state["N"] == 48 else 0)
        self.r_snr = RadioButtons(f.add_axes([0.78, 0.04, 0.13, 0.18]), ["no noise", "SNR 50", "SNR 20", "SNR 10"])
        f.text(0.46, 0.225, "flow", fontsize=9); f.text(0.62, 0.225, "pixels", fontsize=9); f.text(0.78, 0.225, "noise", fontsize=9)
        for w in (self.s_phase, self.s_venc, self.s_fl):
            w.on_changed(self._changed)
        for w in (self.r_flow, self.r_N, self.r_snr):
            w.on_clicked(self._changed)

    def _changed(self, _=None):
        self.state.update(flow=self.r_flow.value_selected, phase=int(self.s_phase.val), venc_rel=float(self.s_venc.val),
                          fluct=float(self.s_fl.val), N=24 if self.r_N.value_selected.startswith("24") else 48,
                          snr={"no noise": np.inf, "SNR 50": 50.0, "SNR 20": 20.0, "SNR 10": 10.0}[self.r_snr.value_selected])
        self.update()
        self.fig.canvas.draw_idle()

    def update(self):
        a = compute(**self.state)
        ext = [-P.FOV / 2e-3, P.FOV / 2e-3] * 2
        for im, data in ((self.im_mag, self._retained(a)), (self.im_ph, a["dphi"]), (self.im_v, a["v"]),
                         (self.im_err, 100 * (a["v"] - a["vtrue"]) / P.PEAK)):
            im.set_data(data.T); im.set_extent(ext)
        ax = self.ax[4]; ax.clear()
        r = np.linspace(0, 1.6 * P.R, 300)
        ax.plot(r * 1e3, a["flow"].u(r, a["t"])[0], "--", color="C0", label="analytic (point values)")
        cen, mv, sv = radial_profile(a, a["v"]); _, mt, _ = radial_profile(a, a["vtrue"])
        ax.plot(cen * 1e3, mt, "x", color="C1", label="voxel-averaged truth")
        ax.errorbar(cen * 1e3, mv, yerr=sv, fmt="o-", ms=4, color="C2", capsize=2, label="measured (mean +/- sd over the ring)")
        ax.axvline(P.R * 1e3, color="r", ls=":", lw=1)
        ax.axhline(a["venc"], color="gray", ls=":", lw=0.8); ax.axhline(-a["venc"], color="gray", ls=":", lw=0.8)
        ax.set_xlabel("distance from the axis (mm)"); ax.set_ylabel("velocity (m/s)")
        ax.set_title("Radial profile (red: wall, grey: +/-VENC)"); ax.legend(fontsize=7, loc="upper right")
        ax.set_ylim(-1.1 * max(a["venc"], P.PEAK), 1.1 * max(a["venc"], P.PEAK))
        ei, ew = P.metrics(a)
        nwrap = int(np.sum(np.abs(a["v"] - a["vtrue"]) > a["venc"]))
        ic = np.unravel_index(np.argmin(a["rc"]), a["rc"].shape)
        ratio = a["wss_est"] / a["wss_true"] if abs(a["wss_true"]) > 1e-9 else float("nan")
        txt = (f"VENC {a['venc']:.2f} m/s | pixel {a['dx']*1e3:.2f} mm | {a['N']} x {a['N']}\n"
               f"cardiac time {a['t']:.3f} s\n\n"
               f"centre velocity (truth / measured)\n    {a['vtrue'][ic]:.3f} / {a['v'][ic]:.3f} m/s\n"
               f"wrapped pixels: {nwrap}\n"
               f"mean |error| (% of peak)\n    interior {100*ei:.2f} %   wall ring {100*ew:.2f} %\n\n"
               f"wall shear stress\n    exact {a['wss_true']:.3f} Pa\n"
               f"    two-point estimate {a['wss_est']:.3f} Pa\n"
               f"    ratio estimate / exact {ratio:.2f}")
        self.ax[5].clear(); self.ax[5].axis("off")
        self.ax[5].text(0.0, 0.98, txt, va="top", ha="left", family="monospace", fontsize=8.5)
        self.ax[5].text(0.0, 0.05, "2D model: analytic phase + explicit k-space sum.\nNot a Bloch simulation (ideal gradients, no RF, no relaxation).",
                        va="bottom", ha="left", fontsize=8, color="dimgray")


def cycle_figure(N=48, snr=50.0, venc_rel=1.2, flow="Womersley", save=None):
    """the whole cardiac cycle: 16 velocity maps, centreline waveform, wall shear stress over time"""
    res = [compute(flow=flow, phase=p, venc_rel=venc_rel, N=N, snr=snr) for p in range(16)]
    fig = plt.figure(figsize=(18, 8.5))
    gs = fig.add_gridspec(3, 8, height_ratios=[1, 1, 1.6])
    ext = [-P.FOV / 2e-3, P.FOV / 2e-3] * 2
    for p, a in enumerate(res):
        ax = fig.add_subplot(gs[p // 8, p % 8])
        ax.imshow(a["v"].T, origin="lower", cmap="RdBu_r", vmin=-P.PEAK, vmax=P.PEAK, extent=ext)
        ax.add_patch(Circle((0, 0), P.R * 1e3, fill=False, ec="k", lw=0.6, ls="--"))
        ax.set_title(f"t = {a['t']:.2f} s", fontsize=8); ax.axis("off")
    t = np.array([a["t"] for a in res])
    ic = lambda a: np.unravel_index(np.argmin(a["rc"]), a["rc"].shape)
    ax1 = fig.add_subplot(gs[2, 0:4])
    tt = np.linspace(0, res[0]["flow"].T, 200, endpoint=False)
    ax1.plot(tt, res[0]["flow"].u(np.array([0.0]), tt)[:, 0], "--", label="analytic centreline")
    ax1.plot(t, [a["vtrue"][ic(a)] for a in res], "x", label="voxel-averaged truth")
    ax1.plot(t, [a["v"][ic(a)] for a in res], "o-", label="measured")
    ax1.set_xlabel("time in the cycle (s)"); ax1.set_ylabel("m/s"); ax1.set_title("Centre voxel velocity"); ax1.legend(fontsize=8)
    ax2 = fig.add_subplot(gs[2, 4:8])
    ax2.plot(t, [a["wss_true"] for a in res], "-", lw=2, label="exact wall shear stress")
    ax2.plot(t, [a["wss_est"] for a in res], "o-", label="two-point estimate from the ring one pixel inside")
    ax2.set_xlabel("time in the cycle (s)"); ax2.set_ylabel("Pa"); ax2.set_title("Wall shear stress over the cycle"); ax2.legend(fontsize=8)
    fig.tight_layout()
    ex = np.array([a["wss_true"] for a in res]); es = np.array([a["wss_est"] for a in res])
    k = int(np.argmax(np.abs(ex)))
    print(f"{N} x {N} pixels ({P.FOV/N*1e3:.2f} mm), SNR {snr}: peak |WSS| exact {abs(ex[k]):.3f} Pa (phase {k}), "
          f"estimate at that phase {es[k]:.3f} Pa (ratio {es[k]/ex[k]:.2f}); max |estimate| {np.abs(es).max():.3f} Pa; "
          f"mean |WSS| exact {np.abs(ex).mean():.3f} Pa, estimate {np.abs(es).mean():.3f} Pa")
    if save:
        fig.savefig(save, dpi=110)
    return fig


if __name__ == "__main__":
    if "--cycle" in sys.argv:
        out = sys.argv[sys.argv.index("--save") + 1] if "--save" in sys.argv else None
        plt.switch_backend("TkAgg") if out is None else None
        cycle_figure(save=out)
        if out is None:
            plt.show()
    elif "--save" in sys.argv:
        d = Demo2D(); d.fig.savefig(sys.argv[sys.argv.index("--save") + 1], dpi=110)
    else:
        plt.switch_backend("TkAgg")
        Demo2D()
        plt.show()
