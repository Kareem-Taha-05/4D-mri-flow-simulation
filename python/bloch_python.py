"""
Minimal independent Bloch solver in plain Python (NumPy) + validation tests
for phase-contrast (4D-flow) MRI.  SI units everywhere (m, s, T, rad).

Method: operator splitting per time step dt
  1) rotate each spin's magnetization about the effective field (Rodrigues)
  2) apply exact T2 / T1 relaxation over dt
Spins move as r(t) = r0 + v t (constant velocity), gradient along z only.

Run:  python bloch_python.py      -> prints errors, saves ../results/figures/bloch_validation.png
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

GAMMA = 2.675222e8          # rad/s/T  (gamma/2pi = 42.577 MHz/T)
HERE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(HERE, "..", "results", "figures")   # figures are saved here



# ---------------------------------------------------------------- core engine
class Spins:
    def __init__(self, pos, vel=None, rho=None, T1=1.0, T2=0.1, df=0.0):
        pos = np.atleast_2d(np.asarray(pos, float))
        n = len(pos)
        self.r0 = pos
        self.v = np.zeros((n, 3)) if vel is None else np.atleast_2d(np.asarray(vel, float))
        self.rho = np.ones(n) if rho is None else np.broadcast_to(rho, n).astype(float)
        self.T1 = np.broadcast_to(T1, n).astype(float)
        self.T2 = np.broadcast_to(T2, n).astype(float)
        self.df = np.broadcast_to(df, n).astype(float)     # off-resonance [Hz]
        self.n = n


def simulate(sp, dt, G, b1=None, M_init=None, record=True):
    """
    sp : Spins
    dt : time step [s]
    G  : (nt,3) gradient waveform [T/m]
    b1 : (nt,) complex RF [T] (real=Bx, imag=By, rotating frame) or None
    Returns signal (nt,) = sum_n rho_n * Mxy_n(t)  and final M (n,3).
    """
    nt = len(G)
    b1 = np.zeros(nt, complex) if b1 is None else b1
    M = np.tile([0.0, 0.0, 1.0], (sp.n, 1)) if M_init is None else M_init.copy()
    E2 = np.exp(-dt / sp.T2)
    E1 = np.exp(-dt / sp.T1)
    sig = np.zeros(nt, complex)
    for k in range(nt):
        t_mid = (k + 0.5) * dt
        r = sp.r0 + sp.v * t_mid                       # moving spins
        Bz = r @ G[k]                                  # gradient field [T]
        om = np.stack([GAMMA * b1[k].real * np.ones(sp.n),
                       GAMMA * b1[k].imag * np.ones(sp.n),
                       GAMMA * Bz + 2 * np.pi * sp.df], axis=1)   # rad/s
        w = np.linalg.norm(om, axis=1)
        ang = w * dt
        ax = np.divide(om, w[:, None], out=np.zeros_like(om), where=w[:, None] > 0)
        # Rodrigues rotation by +ang about the field axis.
        # (Sign convention: phases here are the negative of the physical dM/dt = gamma M x B
        #  convention; velocity recovery v = dphi/(gamma dM1) is unaffected up to a global sign.)
        c, s = np.cos(ang)[:, None], np.sin(ang)[:, None]
        cross = np.cross(ax, M)
        dot = np.sum(ax * M, axis=1)[:, None]
        M = M * c + s * cross + ax * dot * (1 - c)
        # relaxation
        M[:, 0] *= E2; M[:, 1] *= E2
        M[:, 2] = 1.0 + (M[:, 2] - 1.0) * E1
        if record:
            sig[k] = np.sum(sp.rho * (M[:, 0] + 1j * M[:, 1]))
    return sig, M


def hard_pulse(flip_deg, dt, phase=0.0):
    """One-sample hard RF pulse giving the requested flip angle."""
    b = np.radians(flip_deg) / (GAMMA * dt)
    return b * np.exp(1j * phase)


# ------------------------------------------------------- gradient waveforms
def lobes(amps_rel, tau, dt, G0):
    """Piecewise-constant z-gradient: lobes of relative amplitudes, each tau long."""
    n = int(round(tau / dt))
    gz = np.concatenate([np.full(n, a * G0) for a in amps_rel])
    G = np.zeros((len(gz), 3)); G[:, 2] = gz
    return G

def first_moment(G, dt):
    t = (np.arange(len(G)) + 0.5) * dt
    return np.sum(G[:, 2] * t) * dt

def zeroth_moment(G, dt):
    return np.sum(G[:, 2]) * dt


def pc_phase(vel, G, dt):
    """Phase of the complex signal of a spin moving at vel (m/s) along z (after 90 deg)."""
    sp = Spins(np.zeros((1, 3)), vel=[[0, 0, vel]], T1=1e9, T2=1e9)
    M0 = np.array([[1.0, 0.0, 0.0]])
    sig, _ = simulate(sp, dt, G, M_init=M0)
    return np.angle(sig[-1])


# ------------------------------------------------------------------- tests
def test_T2_and_offresonance(ax):
    dt = 1e-5; T2 = 0.1; df = 50.0
    sp = Spins([[0, 0, 0]], T1=1.0, T2=T2, df=df)
    nt = 20000                                   # 200 ms
    b1 = np.zeros(nt, complex); b1[0] = hard_pulse(90, dt)
    sig, _ = simulate(sp, dt, np.zeros((nt, 3)), b1)
    t = (np.arange(nt) + 1) * dt
    mag_ref = np.exp(-(t - dt) / T2)
    err = np.max(np.abs(np.abs(sig) - mag_ref))
    # phase: unwrap and compare to 2*pi*df*t  (sign: gamma*B>0 -> clockwise in this convention)
    ph = np.unwrap(np.angle(sig))
    slope = np.polyfit(t, ph, 1)[0] / (2 * np.pi)
    print(f"[T2/off-res] max |magnitude error| = {err:.2e}   fitted freq = {slope:.3f} Hz (|true| = {df})")
    ax.plot(t * 1e3, np.abs(sig), label="simulated"); ax.plot(t * 1e3, mag_ref, "--", label="exp(-t/T2)")
    ax.set_title("T2 decay after 90°"); ax.set_xlabel("ms"); ax.legend()

def test_T1(ax):
    dt = 1e-4; T1 = 0.3
    sp = Spins([[0, 0, 0]], T1=T1, T2=0.05)
    nt = 20000
    b1 = np.zeros(nt, complex); b1[0] = hard_pulse(180, dt)
    rec = np.zeros(nt); M = np.array([[0, 0, 1.0]])
    # run in chunks to record Mz
    Mz = []
    for chunk in range(200):
        s, M = simulate(sp, dt, np.zeros((100, 3)), b1[chunk*100:(chunk+1)*100], M_init=M, record=False)
        Mz.append(M[0, 2])
    t = (np.arange(200) + 1) * 100 * dt
    ref = 1 - 2 * np.exp(-(t - dt) / T1)
    print(f"[T1 recovery] max |Mz error| = {np.max(np.abs(np.array(Mz)-ref)):.2e}")
    ax.plot(t, Mz, label="simulated"); ax.plot(t, ref, "--", label="1-2exp(-t/T1)")
    ax.set_title("T1 recovery after 180°"); ax.set_xlabel("s"); ax.legend()

def test_bipolar_phase(ax):
    dt = 1e-5; tau = 1e-3; G0 = 0.01
    Gbip = lobes([+1, -1], tau, dt, G0)
    M1 = first_moment(Gbip, dt)
    print(f"[bipolar] M0 = {zeroth_moment(Gbip, dt):.2e} (should be 0), M1 = {M1:.3e} T s^2/m")
    v = np.linspace(-0.2, 0.2, 9)
    ph = np.array([pc_phase(x, Gbip, dt) for x in v])
    ref = GAMMA * v * M1
    print(f"[bipolar] max phase error vs gamma*v*M1 = {np.max(np.abs(ph-ref)):.2e} rad")
    ax.plot(v, ph, "o", label="simulated"); ax.plot(v, ref, "-", label="γ v M1")
    ax.set_title("Phase vs velocity (bipolar)"); ax.set_xlabel("v (m/s)"); ax.set_ylabel("rad"); ax.legend()

def make_pc_pair(venc, dt=1e-5, tau=1e-3):
    """Flow-compensated (+1,-2,+1) and velocity-encoded (bipolar) pair with chosen VENC."""
    ref_u = lobes([+1, -2, +1], tau, dt, 1.0)           # M1 = 0 for this shape
    enc_u = lobes([+1, -1], tau, dt, 1.0)
    # set G0 so that VENC = pi / (gamma |dM1|)
    dM1_unit = abs(first_moment(enc_u, dt) - first_moment(ref_u, dt))
    G0 = np.pi / (GAMMA * venc * dM1_unit)
    return ref_u * G0, enc_u * G0

def test_venc_wrap(ax, venc=0.6):
    dt = 1e-5
    Gref, Genc = make_pc_pair(venc, dt)
    dM1 = first_moment(Genc, dt) - first_moment(Gref, dt)
    print(f"[PC pair] M1(ref) = {first_moment(Gref,dt):.2e}, dM1 = {dM1:.3e}, "
          f"VENC check = {np.pi/(GAMMA*abs(dM1)):.3f} m/s")
    v = np.linspace(-1.0, 1.0, 41)
    rec = []
    for x in v:
        dphi = np.angle(np.exp(1j * (pc_phase(x, Genc, dt) - pc_phase(x, Gref, dt))))
        rec.append(dphi / (GAMMA * dM1))
    rec = np.array(rec)
    inside = np.abs(v) < venc * 0.98
    print(f"[VENC] max error for |v|<VENC = {np.max(np.abs(rec[inside]-v[inside])):.2e} m/s; "
          f"v=0.8 -> recovered {rec[np.argmin(abs(v-0.8))]:.3f} (aliased)")
    ax.plot(v, v, "--", label="true"); ax.plot(v, rec, "o-", ms=3, label="recovered")
    ax.axvline(venc, c="gray", lw=.5); ax.axvline(-venc, c="gray", lw=.5)
    ax.set_title(f"Phase wrapping, VENC={venc} m/s"); ax.set_xlabel("true v"); ax.legend()

def test_dephasing(ax, venc=0.6, vmean=0.3):
    dt = 1e-5
    Gref, Genc = make_pc_pair(venc, dt)
    dM1 = first_moment(Genc, dt) - first_moment(Gref, dt)
    rng = np.random.default_rng(0)
    sigmas = np.linspace(0, 0.2, 9) * 1.0
    mags, verr = [], []
    for s in sigmas:
        v = rng.normal(vmean, s, 2000)
        ph_e = np.array([pc_phase(x, Genc, dt) for x in v[:400]])
        ph_r = np.array([pc_phase(x, Gref, dt) for x in v[:400]])
        Se, Sr = np.sum(np.exp(1j * ph_e)), np.sum(np.exp(1j * ph_r))
        mags.append(np.abs(Se) / 400)
        verr.append(np.angle(Se * np.conj(Sr)) / (GAMMA * dM1) - vmean)
    print(f"[dephasing] |S| falls from {mags[0]:.2f} to {mags[-1]:.2f} as velocity SD goes 0 -> {sigmas[-1]} m/s")
    ax.plot(sigmas, mags, "o-"); ax.set_title("Intravoxel dephasing: |S| vs velocity SD")
    ax.set_xlabel("velocity SD (m/s)"); ax.set_ylabel("|sum|/N")

def test_poiseuille_voxels(ax, venc=0.6, R=3e-3, Umax=0.5, vox=1e-3):
    """Ideal imaging: complex sum of spins per voxel, then phase difference -> velocity."""
    dt = 1e-5
    Gref, Genc = make_pc_pair(venc, dt)
    dM1 = first_moment(Genc, dt) - first_moment(Gref, dt)
    rng = np.random.default_rng(1)
    n = 40000
    x = rng.uniform(-4e-3, 4e-3, n); y = rng.uniform(-4e-3, 4e-3, n)
    # NOTE: vox is swept in the final study; here one value
    r = np.hypot(x, y)
    v = np.where(r < R, Umax * (1 - (r / R) ** 2), 0.0)      # static tissue outside
    # analytic phase of constant-velocity spin = gamma v M1 (checked in test_bipolar_phase)
    # -> use closed form here for speed with 40k spins
    ph_e = GAMMA * v * first_moment(Genc, dt); ph_r = GAMMA * v * first_moment(Gref, dt)
    edges = np.arange(-4e-3, 4e-3 + vox / 2, vox) + 0.37 * vox   # offset: wall cuts through voxels
    ix = np.digitize(x, edges) - 1; iy = np.digitize(y, edges) - 1
    centers, vrec, vtrue = [], [], []
    for i in range(len(edges) - 1):
        m = (ix == i) & (iy == np.digitize(0.0, edges) - 1)
        if m.sum() < 5: continue
        Se, Sr = np.sum(np.exp(1j * ph_e[m])), np.sum(np.exp(1j * ph_r[m]))
        vrec.append(np.angle(Se * np.conj(Sr)) / (GAMMA * dM1))
        vtrue.append(v[m].mean()); centers.append(0.5 * (edges[i] + edges[i + 1]))
    centers = np.array(centers) * 1e3
    vrec, vtrue = np.array(vrec), np.array(vtrue)
    interior = np.abs(centers) < 1.5
    print(f"[Poiseuille voxels] interior error (|x|<1.5 mm) = {np.mean(np.abs(vrec-vtrue)[interior]):.4f} m/s; "
          f"worst wall-voxel error = {np.max(np.abs(vrec-vtrue)):.4f} m/s")
    xs = np.linspace(-4, 4, 200); ax.plot(xs, np.where(abs(xs) < R*1e3, Umax*(1-(xs/(R*1e3))**2), 0), "--", label="analytic")
    ax.plot(centers, vrec, "o-", label="recovered (complex sum)")
    ax.plot(centers, vtrue, "x", label="voxel mean of true v")
    ax.set_title("Poiseuille profile, 1 mm voxels"); ax.set_xlabel("x (mm)"); ax.legend(fontsize=7)


if __name__ == "__main__":
    fig, axs = plt.subplots(2, 3, figsize=(15, 8))
    axs = axs.ravel()
    test_T2_and_offresonance(axs[0])
    test_T1(axs[1])
    test_bipolar_phase(axs[2])
    test_venc_wrap(axs[3])
    test_dephasing(axs[4])
    test_poiseuille_voxels(axs[5])
    os.makedirs(FIGDIR, exist_ok=True)
    plt.tight_layout(); plt.savefig(os.path.join(FIGDIR, "bloch_validation.png"), dpi=120)
    print("saved bloch_validation.png")
