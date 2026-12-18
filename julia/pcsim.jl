# Shared code for the phase-contrast simulator (scripts 09 and later)
using KomaMRI, Statistics, Logging, SpecialFunctions

# ---------- set-up (same values as scripts 06-08) ----------
R   = 3e-3          # tube radius (m)
FOV = 24e-3         # field of view along y (m)
dt  = 100e-6        # ADC dwell time (s)
τg  = 1e-3          # flow-encoding lobe duration (s)
sys = Scanner()
rf  = PulseDesigner.RF_hard(sys.limits.B1, π/2/(2π*γ*sys.limits.B1), sys)
kflow(G) = 2π*γ*G*τg^2                      # rad per (m/s)

# ---------- Womersley flow (exact solution) ----------
μb = 3.5e-3;  ρb = 1060.0;  f0 = 1.0;  ω0 = 2π*f0
P0 = 1.0
Pn = [1.5, 0.8*exp(-im*π/2), 0.4*exp(-im*π)]
Λ(n) = R*sqrt(n*ω0*ρb/μb) * (-1 + im)/sqrt(2)

function womersley_unscaled(r, t)
    u = P0*(R^2 - r^2)/(4μb)
    for n in eachindex(Pn)
        Λn = Λ(n)
        u += real( Pn[n]/(im*n*ω0*ρb) * (1 - besselj(0, Λn*r/R)/besselj(0, Λn)) * exp(im*n*ω0*t) )
    end
    return u
end
SCALE = 0.5 / maximum(womersley_unscaled(0.0, t) for t in range(0, 1/f0, length=400))   # peak centreline speed 0.5 m/s
womersley(r, t) = SCALE*womersley_unscaled(r, t)

function wss_exact(t)
    τ = P0*R/2
    for n in eachindex(Pn)
        Λn = Λ(n)
        τ += real( Pn[n]*R/Λn * besselj(1, Λn)/besselj(0, Λn) * exp(im*n*ω0*t) )
    end
    return SCALE*τ
end

vel_at(y, t) = abs(y) < R ? womersley(abs(y), t) : 0.0
spins(Nsp)  = ((0:Nsp-1) .+ 0.5) .* (FOV/Nsp) .- FOV/2
pixels(Nro) = ((0:Nro-1) .- Nro÷2) .* (FOV/Nro)

# ---------- Koma acquisition and reconstruction ----------
function make_seq(Gflow, Nro)
    Gy = 1/(γ*dt*FOV); Tadc = (Nro - 1)*dt; Tpre = 1e-3
    seq = Sequence(); seq += rf
    if Gflow != 0
        seq += Grad( Gflow, τg, 0, 0)
        seq += Grad(-Gflow, τg, 0, 0)
    end
    seq += Sequence([Grad(0.0, Tpre, 0, 0); Grad(-Gy*(Nro/2)*dt/Tpre, Tpre, 0, 0);;], [RF(0,0);;], [ADC(0,0)])
    seq += Sequence([Grad(0.0, Tadc, 0, 0); Grad(Gy, Tadc, 0, 0);;], [RF(0,0);;], [ADC(Nro, Tadc)])
    return seq
end

function acquire(ys, vs, Gflow; Nro=48)
    Nsp = length(ys)
    Nt = 11
    ts = collect(range(0, 1.0, length=Nt))
    motion = Motion(Path(vs * ts', zeros(Nsp, Nt), zeros(Nsp, Nt)), TimeRange(0.0, 1.0), SpinRange(1:Nsp))
    obj = Phantom(x=zeros(Nsp), y=ys, motion=MotionList(motion))
    obj.ρ .= 1; obj.T1 .= 1.0; obj.T2 .= 1.0
    raw = with_logger(NullLogger()) do
        simulate(obj, make_seq(Gflow, Nro), sys)
    end
    return vec(raw.profiles[1].data)
end

function recon(sig)
    N = length(sig)
    n = collect(0:N-1) .- N÷2
    return (exp.(2π*im .* (n * n') ./ N) * sig) ./ N
end

# images with and without flow encoding
function phasemap(ys, vs, G; Nro=48)
    IB = recon(acquire(ys, zeros(length(ys)), 0.0; Nro=Nro))
    IA = recon(acquire(ys, vs, G; Nro=Nro))
    return IA, IB
end

# remove 2*pi jumps along y (starts in static tissue, where the phase is 0)
function unwrap1d(ph)
    out = copy(ph)
    for i in 2:length(out)
        out[i] -= 2π*round((out[i] - out[i-1])/(2π))
    end
    return out
end

rmsv(a, b, mask) = sqrt(mean((a[mask] .- b[mask]).^2)) / 0.5     # divided by the peak speed