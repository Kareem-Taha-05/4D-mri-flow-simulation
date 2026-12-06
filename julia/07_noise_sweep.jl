using KomaMRI, Statistics, Logging, Random

# ---------- phantom, sequence, reconstruction (same as 06) ----------
sys = Scanner()
durRF = π/2/(2π*γ*sys.limits.B1)
rf  = PulseDesigner.RF_hard(sys.limits.B1, durRF, sys)

R    = 3e-3;  Vmax = 0.5;  FOV = 24e-3;  dt = 100e-6;  τ = 1e-3
Nsp = 480
ys  = ((0:Nsp-1) .+ 0.5) .* (FOV/Nsp) .- FOV/2
vel(y) = abs(y) < R ? Vmax*(1 - (y/R)^2) : 0.0
vs  = vel.(ys)

T  = 1.0; Nt = 11
ts = collect(range(0, T, length=Nt))
dx = vs * ts'
motion = Motion(Path(dx, zeros(Nsp, Nt), zeros(Nsp, Nt)), TimeRange(0.0, T), SpinRange(1:Nsp))
obj = Phantom(x=zeros(Nsp), y=ys, motion=MotionList(motion))
obj.ρ .= 1; obj.T1 .= 1.0; obj.T2 .= 1.0

function acquire(Nro, Gflow)
    Gy   = 1/(γ*dt*FOV)
    Tadc = (Nro - 1)*dt
    Tpre = 1e-3
    seq = Sequence(); seq += rf
    if Gflow != 0
        seq += Grad( Gflow, τ, 0, 0)
        seq += Grad(-Gflow, τ, 0, 0)
    end
    pre = Sequence([Grad(0.0, Tpre, 0, 0); Grad(-Gy*(Nro/2)*dt/Tpre, Tpre, 0, 0);;],
                   [RF(0,0);;], [ADC(0,0)])
    ro  = Sequence([Grad(0.0, Tadc, 0, 0); Grad(Gy, Tadc, 0, 0);;],
                   [RF(0,0);;], [ADC(Nro, Tadc)])
    seq += pre; seq += ro
    raw = with_logger(NullLogger()) do
        simulate(obj, seq, sys)
    end
    return vec(raw.profiles[1].data)
end

# reconstruction as a matrix (includes the 1/N factor), so many noisy trials are cheap
function recon_matrix(N)
    n = collect(0:N-1) .- N÷2
    return exp.(2π*im .* (n * n') ./ N) ./ N
end

# clean (noise-free) acquisitions are simulated once and cached
const CACHE = Dict{Tuple{Int,Float64},Any}()
clean(Nro, Gflow) = get!(() -> acquire(Nro, Gflow), CACHE, (Nro, Gflow))

# ---------- noise level ----------
# SNR_ref = pixel SNR of the 48-pixel (0.5 mm) image; the same raw-signal noise is used for every pixel size
S0ref = mean(abs.(recon_matrix(48) * clean(48, 0.0)))
σs_for(snr) = snr == Inf ? 0.0 : S0ref/snr*sqrt(48)

function montecarlo(Nro, Gflow, σs; ntrial=400)
    rng = MersenneTwister(1)
    k  = 2π*γ*Gflow*τ^2
    sA, sB = clean(Nro, Gflow), clean(Nro, 0.0)
    F  = recon_matrix(Nro)
    h  = FOV/Nro
    ym = ((0:Nro-1) .- Nro÷2) .* h
    vtrue = vel.(ym)
    vm = zeros(ntrial, Nro)
    for t in 1:ntrial
        nA = σs .* (randn(rng, Nro) .+ im .* randn(rng, Nro))
        nB = σs .* (randn(rng, Nro) .+ im .* randn(rng, Nro))
        IA = F * (sA .+ nA);  IB = F * (sB .+ nB)
        vm[t, :] = angle.(IA .* conj.(IB)) ./ k
    end
    interior = abs.(ym) .<= R - 1.5e-3
    wall     = abs.(abs.(ym) .- R) .< 0.75e-3
    S0   = mean(abs.(F * sB))
    snr  = S0 / (σs/sqrt(Nro))
    σv   = vec(std(vm, dims=1))
    tot(mask) = sqrt(mean((vm[:, mask] .- vtrue[mask]').^2)) / Vmax
    return (snr = snr, venc = π/k, sig_meas = mean(σv[interior])/Vmax,
            sig_pred = sqrt(2)/(k*snr)/Vmax, rms_int = tot(interior), rms_wall = tot(wall))
end

f(x) = round(x, digits=4)

println("\n=== A. SNR sweep (0.5 mm pixels, G = 20 mT/m) ===")
println("SNR_ref | sigma_v/Vmax measured | predicted | RMS interior | RMS wall")
for snr in (10, 20, 50, 100, Inf)
    r = montecarlo(48, 20e-3, σs_for(snr))
    println(rpad(snr, 8), "| ", rpad(f(r.sig_meas), 22), "| ", rpad(f(r.sig_pred), 10),
            "| ", rpad(f(r.rms_int), 13), "| ", f(r.rms_wall))
end

println("\n=== B. VENC trade-off (0.5 mm pixels, SNR_ref = 30) ===")
println("G (mT/m) | VENC (m/s) | sigma_v/Vmax measured | predicted | RMS interior")
for G in (5e-3, 10e-3, 20e-3)
    r = montecarlo(48, G, σs_for(30))
    println(rpad(G*1e3, 9), "| ", rpad(f(r.venc), 11), "| ", rpad(f(r.sig_meas), 22),
            "| ", rpad(f(r.sig_pred), 10), "| ", f(r.rms_int))
end

println("\n=== C. Pixel size under the same raw noise (G = 20 mT/m) ===")
println("SNR_ref | pixel (mm) | effective SNR | sigma_v/Vmax meas | pred | RMS interior | RMS wall")
for snr in (30, 100), Nro in (24, 48, 96)
    r = montecarlo(Nro, 20e-3, σs_for(snr))
    println(rpad(snr, 8), "| ", rpad(f(FOV/Nro*1e3), 11), "| ", rpad(round(r.snr, digits=1), 14),
            "| ", rpad(f(r.sig_meas), 18), "| ", rpad(f(r.sig_pred), 7),
            "| ", rpad(f(r.rms_int), 13), "| ", f(r.rms_wall))
end