include(joinpath(@__DIR__, "pcsim.jl"))
using Random

f(x; d=4) = round(x, digits=d)
t0  = 0.25                                    # peak systole
ys  = spins(480);  ym = pixels(48)
vs  = [vel_at(y, t0) for y in ys]
vtr = [vel_at(y, t0) for y in ym]
interior = abs.(ym) .<= R - 1.5e-3
ic = argmin(abs.(ym))

# ===== A. VENC and phase wrapping, with spatial unwrapping =====
println("\n=== A. VENC and wrapping at peak systole (centre speed 0.5 m/s) ===")
println("G(mT/m)  VENC    v_ctr(raw)  RMS_int(raw)  wrapped_px  v_ctr(unwrapped)  RMS_int(unwrapped)")
for G in (5e-3, 10e-3, 20e-3, 40e-3)
    k = kflow(G); venc = π/k
    IA, IB = phasemap(ys, vs, G)
    ph   = angle.(IA .* conj.(IB))
    vraw = ph ./ k
    vunw = unwrap1d(ph) ./ k
    println(rpad(G*1e3, 9), rpad(f(venc, d=3), 8), rpad(f(vraw[ic]), 12), rpad(f(rmsv(vraw, vtr, interior)), 14),
            rpad(count(abs.(vraw .- vtr) .> venc), 12), rpad(f(vunw[ic]), 18), f(rmsv(vunw, vtr, interior)))
end

# ===== B. Non-laminar flow: random velocity fluctuations =====
println("\n=== B. Random velocity fluctuations (G = 15 mT/m, t = 0.25 s) ===")
G = 15e-3; k = kflow(G)
Nspix = length(ys) ÷ length(ym)                 # spins per pixel
core = abs.(ym) .<= 1.0e-3
println("VENC = ", f(π/k, d=3), " m/s;  k = ", f(k, d=3), " rad per m/s;  spins per pixel = ", Nspix)
println("sigma/Vpk | |I| ratio meas | predicted | RMS_int meas | sigma/sqrt(N)/Vpk")
for frac in (0.0, 0.05, 0.1, 0.2, 0.4)
    σ = frac*0.5
    ratios = Float64[]; errs = Float64[]
    for rep in 1:20
        rng = MersenneTwister(100 + rep)
        vsn = vs .+ σ .* randn(rng, length(vs)) .* (abs.(ys) .< R)      # fluctuate only inside the tube
        IA, IB = phasemap(ys, vsn, G)
        push!(ratios, sqrt(mean(abs.(IA[core]).^2) / mean(abs.(IB[core]).^2)))
        vm = angle.(IA .* conj.(IB)) ./ k
        push!(errs, rmsv(vm, vtr, interior))
    end
    pred = sqrt(1/Nspix + (1 - 1/Nspix)*exp(-(k*σ)^2))
    println(rpad(frac, 10), "| ", rpad(f(mean(ratios)), 15), "| ", rpad(f(pred), 10), "| ",
            rpad(f(mean(errs)), 13), "| ", f(σ/sqrt(Nspix)/0.5))
end

# ===== C. Spins per pixel and pixel size (noise-free) =====
println("\n=== C. Spins per pixel and pixel size (t = 0.25 s, G = 10 mT/m) ===")
println("Nsp   Nro  spins/px  RMS_wall vs true  RMS_wall vs box-avg")
for Nsp in (480, 960, 1920), Nro in (48, 96)
    ys2 = spins(Nsp); ym2 = pixels(Nro); h2 = FOV/Nro
    vs2 = [vel_at(y, t0) for y in ys2]
    IA, IB = phasemap(ys2, vs2, 10e-3; Nro=Nro)
    vm = angle.(IA .* conj.(IB)) ./ kflow(10e-3)
    vt = [vel_at(y, t0) for y in ym2]
    vb = [mean(vs2[abs.(ys2 .- y) .<= h2/2]) for y in ym2]
    wall = abs.(abs.(ym2) .- R) .< 0.75e-3
    println(rpad(Nsp, 6), rpad(Nro, 5), rpad(Nsp÷Nro, 10), rpad(f(rmsv(vm, vt, wall)), 18), f(rmsv(vm, vb, wall)))
end

# ===== D. Two-point WSS estimate over the cycle: 0.5 mm vs 0.25 mm pixels =====
println("\n=== D. Two-point WSS estimate versus pixel size (Nsp = 1920, G = 10 mT/m) ===")
for Nro in (48, 96)
    ys2 = spins(1920); ym2 = pixels(Nro); h2 = FOV/Nro
    τex = Float64[]; τes = Float64[]
    for m in 0:15
        t = m/16
        vs2 = [vel_at(y, t) for y in ys2]
        IA, IB = phasemap(ys2, vs2, 10e-3; Nro=Nro)
        vm = angle.(IA .* conj.(IB)) ./ kflow(10e-3)
        i1 = argmin(abs.(ym2 .- (-R + h2))); i2 = argmin(abs.(ym2 .- (R - h2)))
        push!(τes, μb*mean((vm[i1], vm[i2]))/h2)
        push!(τex, wss_exact(t))
    end
    big = abs.(τex) .> 0.2*maximum(abs.(τex))
    r = τes[big] ./ τex[big]
    println("pixel ", f(h2*1e3, d=2), " mm: ratio estimate/exact  min ", f(minimum(r), d=3), "  mean ", f(mean(r), d=3),
            "  max ", f(maximum(r), d=3), "   peak ratio ", f(maximum(τes)/maximum(τex), d=3),
            "   time-average ratio ", f(mean(τes)/mean(τex), d=3))
end