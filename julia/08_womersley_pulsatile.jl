using KomaMRI, Statistics, Logging, SpecialFunctions

# ================= 1. Womersley flow (exact solution) =================
R   = 3e-3          # tube radius (m)
μb  = 3.5e-3        # blood viscosity (Pa s)
ρb  = 1060.0        # blood density (kg/m^3)
f0  = 1.0           # heart rate (Hz)
ω0  = 2π*f0

# pressure gradient  -dp/dz = s*( P0 + Re sum_n Pn exp(i n w t) )   (unscaled amplitudes)
P0 = 1.0
Pn = [1.5, 0.8*exp(-im*π/2), 0.4*exp(-im*π)]

Λ(n, ω) = R*sqrt(n*ω*ρb/μb) * (-1 + im)/sqrt(2)          # i^(3/2) * Wo_n

pgrad(t, s; ω=ω0) = s*(P0 + sum(real(Pn[n]*exp(im*n*ω*t)) for n in eachindex(Pn)))

function womersley(r, t, s; ω=ω0)
    u = s*P0*(R^2 - r^2)/(4μb)
    for n in eachindex(Pn)
        Λn = Λ(n, ω)
        u += real( s*Pn[n]/(im*n*ω*ρb) * (1 - besselj(0, Λn*r/R)/besselj(0, Λn)) * exp(im*n*ω*t) )
    end
    return u
end

function wss_exact(t, s; ω=ω0)
    τ = s*P0*R/2
    for n in eachindex(Pn)
        Λn = Λ(n, ω)
        τ += real( s*Pn[n]*R/Λn * besselj(1, Λn)/besselj(0, Λn) * exp(im*n*ω*t) )
    end
    return τ
end

tgrid = range(0, 1/f0, length=400)
s = 0.5 / maximum(womersley(0.0, t, 1.0) for t in tgrid)    # scale so the peak centreline speed is 0.5 m/s
println("Wo_1 = ", round(R*sqrt(ω0*ρb/μb), digits=3), "   scale s = ", round(s, digits=2),
        "   max |v| over the cycle = ", round(maximum(abs(womersley(r, t, s)) for r in range(0, R, length=61), t in tgrid), digits=4))

# ---------- validation of the Womersley code (no MRI involved) ----------
println("\n--- Womersley checks ---")
println("1) no-slip, max |u(R,t)|            : ", maximum(abs(womersley(R, t, s)) for t in tgrid))

ωl = 2π*1e-3; tl = range(0, 1/1e-3, length=50); rs = range(0, R, length=31)
err = maximum(abs(womersley(r, t, s; ω=ωl) - pgrad(t, s; ω=ωl)*(R^2 - r^2)/(4μb)) for r in rs, t in tl)
ref = maximum(abs(pgrad(t, s; ω=ωl)) for t in tl)*R^2/(4μb)
println("2) low-frequency limit vs Poiseuille : max relative difference = ", err/ref, "  (Wo = ", round(R*sqrt(ωl*ρb/μb), digits=3), ")")

function residual(r, t, s; hr=1e-5, ht=1e-5)
    u(rr, tt) = womersley(rr, tt, s)
    ut  = (u(r, t+ht) - u(r, t-ht))/(2ht)
    ur  = (u(r+hr, t) - u(r-hr, t))/(2hr)
    urr = (u(r+hr, t) - 2u(r, t) + u(r-hr, t))/hr^2
    return ρb*ut - μb*(urr + ur/r) - pgrad(t, s)
end
res = maximum(abs(residual(r, t, s)) for r in (0.5e-3, 1.5e-3, 2.5e-3), t in (0.1, 0.35, 0.6, 0.85))
println("3) PDE residual (rho u_t - mu(u_rr+u_r/r) - P) / max|P| : ", res/maximum(abs(pgrad(t, s)) for t in tgrid))

function wss_fd(t, s; h=1e-6)
    u(r) = womersley(r, t, s)
    return -μb*(3u(R) - 4u(R-h) + u(R-2h))/(2h)
end
println("4) exact WSS vs finite difference    : max relative difference = ",
        maximum(abs(wss_exact(t, s) - wss_fd(t, s)) for t in tgrid)/maximum(abs(wss_exact(t, s)) for t in tgrid))

# ================= 2. MRI part: 16 cardiac phases =================
sys = Scanner()
durRF = π/2/(2π*γ*sys.limits.B1)
rf  = PulseDesigner.RF_hard(sys.limits.B1, durRF, sys)

FOV = 24e-3;  dt = 100e-6;  Nro = 48;  h = FOV/Nro
Gf  = 10e-3;  τg = 1e-3                      # flow-encoding gradient (VENC about 1.17 m/s)
k   = 2π*γ*Gf*τg^2
Nsp = 480
ys  = ((0:Nsp-1) .+ 0.5) .* (FOV/Nsp) .- FOV/2
ym  = ((0:Nro-1) .- Nro÷2) .* h

function acquire_flow(vs, Gflow)
    Nt = 11
    ts = collect(range(0, 1.0, length=Nt))
    dx = vs * ts'
    motion = Motion(Path(dx, zeros(Nsp, Nt), zeros(Nsp, Nt)), TimeRange(0.0, 1.0), SpinRange(1:Nsp))
    obj = Phantom(x=zeros(Nsp), y=ys, motion=MotionList(motion))
    obj.ρ .= 1; obj.T1 .= 1.0; obj.T2 .= 1.0
    Gy = 1/(γ*dt*FOV); Tadc = (Nro - 1)*dt; Tpre = 1e-3
    seq = Sequence(); seq += rf
    if Gflow != 0
        seq += Grad( Gflow, τg, 0, 0)
        seq += Grad(-Gflow, τg, 0, 0)
    end
    seq += Sequence([Grad(0.0, Tpre, 0, 0); Grad(-Gy*(Nro/2)*dt/Tpre, Tpre, 0, 0);;], [RF(0,0);;], [ADC(0,0)])
    seq += Sequence([Grad(0.0, Tadc, 0, 0); Grad(Gy, Tadc, 0, 0);;], [RF(0,0);;], [ADC(Nro, Tadc)])
    raw = with_logger(NullLogger()) do
        simulate(obj, seq, sys)
    end
    return vec(raw.profiles[1].data)
end

function recon(sig)
    N = length(sig)
    n = collect(0:N-1) .- N÷2
    return (exp.(2π*im .* (n * n') ./ N) * sig) ./ N
end

IB = recon(acquire_flow(zeros(Nsp), 0.0))                 # reference scan (no flow encoding)

Nph  = 16
tph  = (0:Nph-1) .* (1/f0/Nph)
vel_at(y, t) = abs(y) < R ? womersley(abs(y), t, s) : 0.0
interior = abs.(ym) .<= R - 1.5e-3
wall     = abs.(abs.(ym) .- R) .< 0.75e-3
ic  = argmin(abs.(ym))
iw1 = argmin(abs.(ym .- (-R + h)));  iw2 = argmin(abs.(ym .- (R - h)))
Vpk = 0.5
println("\nVENC = ", round(π/k, digits=3), " m/s   pixel = ", h*1e3, " mm")
println("phase  t(s)   v_ctr_true  v_ctr_meas  RMS_int  RMS_wall   tau_exact  tau_secant  (Pa)")

vc_true = zeros(Nph); vc_meas = zeros(Nph); tau_ex = zeros(Nph); tau_est = zeros(Nph)
for m in 1:Nph
    t  = tph[m]
    vs = [vel_at(y, t) for y in ys]
    IA = recon(acquire_flow(vs, Gf))
    vmeas = angle.(IA .* conj.(IB)) ./ k
    vtrue = [vel_at(y, t) for y in ym]
    vc_true[m] = vtrue[ic];  vc_meas[m] = vmeas[ic]
    tau_ex[m]  = wss_exact(t, s)
    tau_est[m] = μb*mean((vmeas[iw1], vmeas[iw2]))/h          # two-point estimate: zero at the wall, first pixel inside
    rmsI = sqrt(mean((vmeas[interior] .- vtrue[interior]).^2))/Vpk
    rmsW = sqrt(mean((vmeas[wall] .- vtrue[wall]).^2))/Vpk
    println(rpad(m-1, 7), rpad(round(t, digits=3), 7), rpad(round(vc_true[m], digits=4), 12), rpad(round(vc_meas[m], digits=4), 12),
            rpad(round(rmsI, digits=4), 9), rpad(round(rmsW, digits=4), 11),
            rpad(round(tau_ex[m], digits=3), 11), round(tau_est[m], digits=3))
end

pk  = maximum(abs.(tau_ex))
big = abs.(tau_ex) .> 0.2*pk
println("\ncentreline waveform: max |meas - true| / peak speed = ", maximum(abs.(vc_meas .- vc_true))/Vpk)
println("WSS two-point estimate / exact (phases with |tau| > 20% of peak): min ", round(minimum(tau_est[big] ./ tau_ex[big]), digits=3),
        "  mean ", round(mean(tau_est[big] ./ tau_ex[big]), digits=3), "  max ", round(maximum(tau_est[big] ./ tau_ex[big]), digits=3))
println("max |tau_est - tau_exact| / peak |tau_exact| = ", maximum(abs.(tau_est .- tau_ex))/pk)