### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 5e1f0002-0000-4000-8000-000000000002
begin
    import Pkg
    Pkg.activate(@__DIR__)
    import PlutoUI, Plots
    using KomaMRI, Statistics, Random
    include(joinpath(@__DIR__, "pcsim.jl"))
    pcsim_ready = true
end

# ╔═╡ 5e1f0001-0000-4000-8000-000000000001
md"""
# Phase-contrast MRI simulator: live 1D demo

Every plot on this page comes from a real **KomaMRI** Bloch simulation that runs when you move a control.

**What is simulated:** a line of spins across a blood vessel (radius 3 mm) with static tissue around it. Blood moves along the vessel axis with a steady (Poiseuille) or pulsatile (Womersley) velocity profile. The sequence is a 90 degree RF pulse, a bipolar flow-encoding gradient, and a frequency-encoding readout along the line. Two scans (with and without flow encoding) are reconstructed with an inverse Fourier transform, and the **phase difference** gives the velocity in every pixel.

**What this is not:** a 3D flow or a 2D image. It is the 4D-flow principle reduced to one spatial dimension plus time.
"""

# ╔═╡ 5e1f0003-0000-4000-8000-000000000003
begin
    pcsim_ready
    md"""
    #### Controls

    **Flow type:** $(@bind flow_d PlutoUI.Select(["Steady (Poiseuille)", "Pulsatile (Womersley)"]; default="Pulsatile (Womersley)"))

    **Cardiac phase (0 to 15, pulsatile only):** $(@bind phase_d PlutoUI.Slider(0:15; default=4, show_value=true))

    **VENC (cm/s):** $(@bind VENCcm_d PlutoUI.Slider(25:5:250; default=120, show_value=true))

    **Pixel size:** $(@bind Nro_d PlutoUI.Select([24 => "1.0 mm", 48 => "0.5 mm", 96 => "0.25 mm"]; default=48))

    **Noise:** $(@bind snr_d PlutoUI.Select([Inf => "none", 100.0 => "SNR 100", 50.0 => "SNR 50", 20.0 => "SNR 20", 10.0 => "SNR 10"]; default=Inf))

    **Random velocity fluctuation (non-laminar flow):** $(@bind fluct_d PlutoUI.Select([0 => "none", 5 => "5 %", 10 => "10 %", 20 => "20 %", 40 => "40 %"]; default=0))

    **Unwrap the phase:** $(@bind unwrap_d PlutoUI.CheckBox(default=false))
    """
end

# ╔═╡ 5e1f0004-0000-4000-8000-000000000004
begin
    pcsim_ready
    VENC_d = VENCcm_d / 100
    ys_d   = spins(960)
    ym_d   = pixels(Nro_d)
    G_d    = (π / VENC_d) / (2π * γ * τg^2)
    k_d    = kflow(G_d)
    tc_d   = phase_d / 16
    vfun_d(y) = flow_d == "Steady (Poiseuille)" ? (abs(y) < R ? 0.5 * (1 - (y / R)^2) : 0.0) : vel_at(y, tc_d)
    rng_d  = MersenneTwister(7)
    vs_d   = [vfun_d(y) for y in ys_d] .+ (fluct_d / 100 * 0.5) .* randn(rng_d, length(ys_d)) .* (abs.(ys_d) .< R)
    vt_d   = [vfun_d(y) for y in ym_d]
    sA_d   = acquire(ys_d, vs_d, G_d; Nro=Nro_d)
    sB_d   = acquire(ys_d, zeros(length(ys_d)), 0.0; Nro=Nro_d)
    S0_d   = mean(abs.(recon(sB_d)))
    σs_d   = isinf(snr_d) ? 0.0 : S0_d / snr_d * sqrt(Nro_d)
    noise_d() = σs_d .* (randn(rng_d, Nro_d) .+ im .* randn(rng_d, Nro_d))
    sAn_d  = sA_d .+ noise_d()
    sBn_d  = sB_d .+ noise_d()
    IA_d   = recon(sAn_d)
    IB_d   = recon(sBn_d)
    ph_d   = angle.(IA_d .* conj.(IB_d))
    vraw_d = ph_d ./ k_d
    vunw_d = unwrap1d(ph_d) ./ k_d
    vshow_d = unwrap_d ? vunw_d : vraw_d
    nothing
end

# ╔═╡ 5e1f0005-0000-4000-8000-000000000005
begin
    pcsim_ready
    interior_d = abs.(ym_d) .<= R - 1.5e-3
    wall_d     = abs.(abs.(ym_d) .- R) .< 0.75e-3
    ic_d       = argmin(abs.(ym_d))
    nwrap_d    = count(abs.(vraw_d .- vt_d) .> π / k_d)
    md"""
    | Quantity | Value |
    |:--|:--|
    | Flow-encoding gradient | $(round(G_d * 1e3, digits=1)) mT/m (k = $(round(k_d, digits=2)) rad per m/s) |
    | VENC | $(round(VENC_d, digits=2)) m/s |
    | Pixel size / spins per pixel | $(round(FOV / Nro_d * 1e3, digits=2)) mm / $(length(ys_d) ÷ Nro_d) |
    | Centre velocity: true / measured | $(round(vt_d[ic_d], digits=3)) / $(round(vshow_d[ic_d], digits=3)) m/s |
    | Pixels that wrapped (raw phase) | $(nwrap_d) |
    | RMS error, tube interior (% of 0.5 m/s) | $(round(100 * rmsv(vshow_d, vt_d, interior_d), digits=2)) % |
    | RMS error, wall pixels (% of 0.5 m/s) | $(round(100 * rmsv(vshow_d, vt_d, wall_d), digits=2)) % |
    """
end

# ╔═╡ 5e1f0006-0000-4000-8000-000000000006
begin
    pcsim_ready
    p1 = Plots.plot(ym_d .* 1e3, vt_d, label="true velocity", lw=2,
        xlabel="y across the tube (mm)", ylabel="velocity (m/s)",
        title="Velocity profile: true vs measured", legend=:topright, size=(700, 380))
    Plots.scatter!(p1, ym_d .* 1e3, vshow_d, label=(unwrap_d ? "measured (unwrapped)" : "measured (raw phase)"), ms=4)
    Plots.hline!(p1, [π / k_d], color=:gray, ls=:dash, label="+VENC")
    Plots.hline!(p1, [-π / k_d], color=:gray, ls=:dash, label="-VENC")
    Plots.vline!(p1, [-R * 1e3], color=:red, ls=:dot, label="wall")
    Plots.vline!(p1, [R * 1e3], color=:red, ls=:dot, label="")
    p1
end

# ╔═╡ 5e1f0007-0000-4000-8000-000000000007
begin
    pcsim_ready
    p2a = Plots.plot(ym_d .* 1e3, abs.(IB_d), label="reference scan", lw=2, ls=:dash,
        ylabel="|image|", ylims=(0, :auto), title="Magnitude (flat; drops where velocities spread)")
    Plots.plot!(p2a, ym_d .* 1e3, abs.(IA_d), label="flow-encoded scan", lw=2)
    p2b = Plots.plot(ym_d .* 1e3, ph_d, label="phase difference", lw=2,
        xlabel="y across the tube (mm)", ylabel="rad", ylims=(-3.6, 3.6),
        title="Phase difference (wraps at +/- pi)")
    Plots.hline!(p2b, [π], color=:gray, ls=:dash, label="+/- pi")
    Plots.hline!(p2b, [-π], color=:gray, ls=:dash, label="")
    Plots.plot(p2a, p2b, layout=(2, 1), size=(700, 520))
end

# ╔═╡ 5e1f0008-0000-4000-8000-000000000008
begin
    pcsim_ready
    p3 = Plots.plot(1:Nro_d, real.(sAn_d), label="real part", lw=2,
        xlabel="ADC sample", ylabel="signal (a.u.)",
        title="Raw ADC signal of the flow-encoded scan", size=(700, 320))
    Plots.plot!(p3, 1:Nro_d, imag.(sAn_d), label="imaginary part", lw=2)
    p3
end

# ╔═╡ 5e1f0009-0000-4000-8000-000000000009
begin
    pcsim_ready
    plot_seq(make_seq(G_d, Nro_d); slider=false, height=380)
end

# ╔═╡ 5e1f0010-0000-4000-8000-000000000010
begin
    pcsim_ready
    cyc_d = if flow_d == "Pulsatile (Womersley)"
        hpx_d = FOV / Nro_d
        i1_d  = argmin(abs.(ym_d .- (-R + hpx_d)))
        i2_d  = argmin(abs.(ym_d .- (R - hpx_d)))
        icc_d = argmin(abs.(ym_d))
        map(0:15) do m
            t   = m / 16
            vs  = [vel_at(y, t) for y in ys_d]
            IAc = recon(acquire(ys_d, vs, G_d; Nro=Nro_d) .+ noise_d())
            IBc = recon(sB_d .+ noise_d())
            v   = unwrap1d(angle.(IAc .* conj.(IBc))) ./ k_d
            (vc = v[icc_d], vtrue = vel_at(0.0, t),
             τest = μb * mean((v[i1_d], v[i2_d])) / hpx_d, τex = wss_exact(t))
        end
    else
        nothing
    end
    nothing
end

# ╔═╡ 5e1f0011-0000-4000-8000-000000000011
begin
    pcsim_ready
    if cyc_d === nothing
        md"*Choose Pulsatile (Womersley) to see the whole cardiac cycle.*"
    else
        tt = (0:15) ./ 16
        pa = Plots.plot(tt, [c.vtrue for c in cyc_d], label="true", lw=2,
            xlabel="time (s)", ylabel="centre velocity (m/s)", title="Centreline velocity over the cycle")
        Plots.scatter!(pa, tt, [c.vc for c in cyc_d], label="measured", ms=4)
        Plots.vline!(pa, [phase_d / 16], label="selected phase", color=:gray, ls=:dash)
        pb = Plots.plot(tt, [c.τex for c in cyc_d], label="exact WSS", lw=2,
            xlabel="time (s)", ylabel="WSS (Pa)", title="Wall shear stress: exact vs two-point estimate")
        Plots.scatter!(pb, tt, [c.τest for c in cyc_d], label="two-point estimate", ms=4)
        Plots.vline!(pb, [phase_d / 16], label="", color=:gray, ls=:dash)
        Plots.plot(pa, pb, layout=(1, 2), size=(900, 350))
    end
end

# ╔═╡ 5e1f0012-0000-4000-8000-000000000012
md"""
### What to look for

- **Velocity profile:** measured points follow the true curve in the interior; the largest deviation is in the wall pixels (partial volume), and it grows with pixel size.
- **VENC:** lower it below the peak speed (about 50 cm/s) and the centre wraps to a wrong, even negative, velocity. Tick *Unwrap the phase* to recover it.
- **Noise:** velocity noise is proportional to VENC and inversely proportional to SNR.
- **Random velocity fluctuation:** the magnitude plot drops where velocities spread inside a pixel (intravoxel dephasing).
- **Cardiac cycle:** the centreline waveform is recovered; the two-point wall shear stress estimate is not a constant fraction of the exact value.

### Limits (say these out loud)

One spatial dimension (a line across the vessel), a straight rigid tube, velocity treated as constant during the 2 ms of encoding, a synthetic pressure waveform, and a simple two-point wall shear stress estimator. 2D and 3D are the planned extension.
"""

# ╔═╡ Cell order:
# ╟─5e1f0001-0000-4000-8000-000000000001
# ╠═5e1f0002-0000-4000-8000-000000000002
# ╠═5e1f0003-0000-4000-8000-000000000003
# ╠═5e1f0004-0000-4000-8000-000000000004
# ╠═5e1f0005-0000-4000-8000-000000000005
# ╠═5e1f0006-0000-4000-8000-000000000006
# ╠═5e1f0007-0000-4000-8000-000000000007
# ╠═5e1f0008-0000-4000-8000-000000000008
# ╠═5e1f0009-0000-4000-8000-000000000009
# ╠═5e1f0010-0000-4000-8000-000000000010
# ╠═5e1f0011-0000-4000-8000-000000000011
# ╟─5e1f0012-0000-4000-8000-000000000012
