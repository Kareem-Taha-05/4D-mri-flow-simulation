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
Every plot is a real **KomaMRI** Bloch simulation, re-run when you move a control (the **control panel on the right stays in place** while you scroll). A line of spins across a vessel (radius 3 mm) with static tissue around it; 90 degree RF pulse, bipolar flow-encoding gradient, frequency-encoding readout; two scans; the **phase difference** gives the velocity. *This is the 4D-flow principle in one spatial dimension plus time, not a 3D flow or a 2D image.*
"""

# ╔═╡ 5e1f0013-0000-4000-8000-000000000013
begin
    pcsim_ready
    HTML("""
    <style>
    /* control panel: pinned to the right edge, always visible */
    pluto-cell[id="5e1f0003-0000-4000-8000-000000000003"] {
        position: fixed !important; top: 70px; right: 12px; width: 320px; z-index: 1000;
        background: var(--main-bg-color, #ffffff);
        border: 1px solid #888888; border-radius: 8px; padding: 6px 10px;
        box-shadow: 0 2px 10px rgba(0,0,0,0.30);
    }
    /* leave room for the panel and use more of the page width for the plots */
    main { max-width: 1180px !important; margin-left: 20px !important; margin-right: 360px !important; }
    </style>
    """)
end

# ╔═╡ 5e1f0003-0000-4000-8000-000000000003
begin
    pcsim_ready
    md"""
    ### Controls

    **Flow** $(@bind flow_d PlutoUI.Select(["Steady (Poiseuille)", "Pulsatile (Womersley)"]; default="Pulsatile (Womersley)"))

    **Cardiac phase (0 to 15)** $(@bind phase_d PlutoUI.Slider(0:15; default=4, show_value=true))

    **VENC (cm/s)** $(@bind VENCcm_d PlutoUI.Slider(25:5:250; default=120, show_value=true))

    **Pixel size** $(@bind Nro_d PlutoUI.Select([24 => "1.0 mm", 48 => "0.5 mm", 96 => "0.25 mm"]; default=48))

    **Noise** $(@bind snr_d PlutoUI.Select([Inf => "none", 100.0 => "SNR 100", 50.0 => "SNR 50", 20.0 => "SNR 20", 10.0 => "SNR 10"]; default=Inf))

    **Random velocity fluctuation** $(@bind fluct_d PlutoUI.Select([0 => "none", 5 => "5 %", 10 => "10 %", 20 => "20 %", 40 => "40 %"]; default=0))

    **Unwrap phase** $(@bind unwrap_d PlutoUI.CheckBox(default=false))
    """
end

# ╔═╡ 5e1f0012-0000-4000-8000-000000000012
md"""
### What to look for

- **Velocity profile:** measured points follow the true curve in the interior; the largest deviation is in the wall pixels (partial volume) and it grows with pixel size.
- **VENC:** lower it below the peak speed (about 50 cm/s) and the centre wraps to a wrong, even negative, velocity. Tick *Unwrap phase* to recover it.
- **Noise:** velocity noise is proportional to VENC and inversely proportional to SNR.
- **Random velocity fluctuation:** the magnitude panel drops where velocities spread inside a pixel (intravoxel dephasing).
- **Cardiac cycle:** the centreline waveform is recovered; the two-point wall shear stress estimate is not a constant fraction of the exact value.
- **Pulse sequence (above):** 90 degree RF pulse, bipolar flow-encoding lobes on x, a prephaser and the readout with the ADC on y.

### Limits (say these out loud)

One spatial dimension (a line across the vessel), a straight rigid tube, velocity treated as constant during the 2 ms of encoding, a synthetic pressure waveform, a simple two-point wall shear stress estimator. 2D and 3D are the planned extension.
"""

# ╔═╡ 5e1f0015-0000-4000-8000-000000000015
begin
    pcsim_ready
    VENC_d = VENCcm_d / 100
    ys_d   = spins(960)
    ym_d   = pixels(Nro_d)
    hpx_d  = FOV / Nro_d
    G_d    = (π / VENC_d) / (2π * γ * τg^2)
    k_d    = kflow(G_d)
    nothing
end

# ╔═╡ 5e1f0009-0000-4000-8000-000000000009
begin
    pcsim_ready
    plot_seq(make_seq(G_d, Nro_d); slider=false, height=380)
end

# ╔═╡ 5e1f0004-0000-4000-8000-000000000004
begin
    pcsim_ready
    vfun_d(y) = flow_d == "Steady (Poiseuille)" ? (abs(y) < R ? 0.5 * (1 - (y / R)^2) : 0.0) : vel_at(y, phase_d / 16)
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
    **G** $(round(G_d * 1e3, digits=1)) mT/m  |  **VENC** $(round(VENC_d, digits=2)) m/s  |  **pixel** $(round(hpx_d * 1e3, digits=2)) mm, $(length(ys_d) ÷ Nro_d) spins per pixel  |  **centre velocity, true / measured** $(round(vt_d[ic_d], digits=3)) / $(round(vshow_d[ic_d], digits=3)) m/s  |  **wrapped pixels** $(nwrap_d)  |  **RMS error, interior / wall** $(round(100 * rmsv(vshow_d, vt_d, interior_d), digits=2)) % / $(round(100 * rmsv(vshow_d, vt_d, wall_d), digits=2)) % of 0.5 m/s
    """
end

# ╔═╡ 5e1f0014-0000-4000-8000-000000000014
begin
    pcsim_ready
    yy_d = ym_d .* 1e3
    pp1 = Plots.plot(yy_d, vt_d, label="true", lw=2, xlabel="y across the tube (mm)", ylabel="velocity (m/s)",
        title="Velocity profile")
    Plots.scatter!(pp1, yy_d, vshow_d, label=(unwrap_d ? "measured (unwrapped)" : "measured (raw)"), ms=3)
    Plots.hline!(pp1, [π / k_d, -π / k_d], color=:gray, ls=:dash, label=["+/- VENC" ""])
    Plots.vline!(pp1, [-R * 1e3, R * 1e3], color=:red, ls=:dot, label=["wall" ""])
    pp2 = Plots.plot(yy_d, abs.(IB_d), label="reference scan", ls=:dash, lw=2, ylims=(0, :auto),
        xlabel="y (mm)", title="Magnitude")
    Plots.plot!(pp2, yy_d, abs.(IA_d), label="flow-encoded scan", lw=2)
    pp3 = Plots.plot(yy_d, ph_d, label="phase difference", lw=2, ylims=(-3.6, 3.6),
        xlabel="y (mm)", ylabel="rad", title="Phase difference (wraps at +/- pi)")
    Plots.hline!(pp3, [π, -π], color=:gray, ls=:dash, label=["+/- pi" ""])
    pp4 = Plots.plot(1:Nro_d, real.(sAn_d), label="real", lw=2, xlabel="ADC sample",
        title="Raw signal (flow-encoded scan)")
    Plots.plot!(pp4, 1:Nro_d, imag.(sAn_d), label="imaginary", lw=2)
    Plots.plot(pp1, pp2, pp3, pp4, layout=(2, 2), size=(900, 520))
end

# ╔═╡ 5e1f0010-0000-4000-8000-000000000010
begin
    pcsim_ready
    cyc_d = if flow_d == "Pulsatile (Womersley)"
        rng_c = MersenneTwister(11)
        sBc_d = acquire(ys_d, zeros(length(ys_d)), 0.0; Nro=Nro_d)
        S0c_d = mean(abs.(recon(sBc_d)))
        σc_d  = isinf(snr_d) ? 0.0 : S0c_d / snr_d * sqrt(Nro_d)
        nzc() = σc_d .* (randn(rng_c, Nro_d) .+ im .* randn(rng_c, Nro_d))
        i1_d  = argmin(abs.(ym_d .- (-R + hpx_d)))
        i2_d  = argmin(abs.(ym_d .- (R - hpx_d)))
        icc_d = argmin(abs.(ym_d))
        map(0:15) do m
            t   = m / 16
            vs  = [vel_at(y, t) for y in ys_d]
            IAc = recon(acquire(ys_d, vs, G_d; Nro=Nro_d) .+ nzc())
            IBc = recon(sBc_d .+ nzc())
            v   = unwrap1d(angle.(IAc .* conj.(IBc))) ./ k_d
            (vc = v[icc_d], vtrue = vel_at(0.0, t),
             τest = μb * mean((v[i1_d], v[i2_d])) / hpx_d, τex = wss_exact(t))
        end
    else
        nothing
    end
    nothing
end

# ╔═╡ 5e1f0016-0000-4000-8000-000000000016
begin
    pcsim_ready
    if cyc_d === nothing
        pp5 = Plots.plot(title="Centreline velocity (pulsatile flow only)", framestyle=:box)
        pp6 = Plots.plot(title="Wall shear stress (pulsatile flow only)", framestyle=:box)
    else
        tt  = (0:15) ./ 16
        pp5 = Plots.plot(tt, [c.vtrue for c in cyc_d], label="true", lw=2, xlabel="time (s)",
            ylabel="m/s", title="Centreline velocity over the cycle")
        Plots.scatter!(pp5, tt, [c.vc for c in cyc_d], label="measured", ms=3)
        Plots.vline!(pp5, [phase_d / 16], label="selected phase", color=:gray, ls=:dash)
        pp6 = Plots.plot(tt, [c.τex for c in cyc_d], label="exact", lw=2, xlabel="time (s)",
            ylabel="Pa", title="Wall shear stress")
        Plots.scatter!(pp6, tt, [c.τest for c in cyc_d], label="two-point estimate", ms=3)
        Plots.vline!(pp6, [phase_d / 16], label="", color=:gray, ls=:dash)
    end
    Plots.plot(pp5, pp6, layout=(1, 2), size=(900, 280))
end

# ╔═╡ Cell order:
# ╟─5e1f0001-0000-4000-8000-000000000001
# ╠═5e1f0002-0000-4000-8000-000000000002
# ╟─5e1f0013-0000-4000-8000-000000000013
# ╟─5e1f0003-0000-4000-8000-000000000003
# ╠═5e1f0005-0000-4000-8000-000000000005
# ╠═5e1f0014-0000-4000-8000-000000000014
# ╠═5e1f0016-0000-4000-8000-000000000016
# ╠═5e1f0009-0000-4000-8000-000000000009
# ╟─5e1f0012-0000-4000-8000-000000000012
# ╟─5e1f0015-0000-4000-8000-000000000015
# ╟─5e1f0004-0000-4000-8000-000000000004
# ╟─5e1f0010-0000-4000-8000-000000000010
