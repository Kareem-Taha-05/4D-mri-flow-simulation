using KomaMRI, Statistics, Logging

sys = Scanner()
durRF = π/2/(2π*γ*sys.limits.B1)
rf  = PulseDesigner.RF_hard(sys.limits.B1, durRF, sys)

R    = 3e-3            # tube radius (m)
Vmax = 0.5             # peak velocity (m/s)
FOV  = 24e-3           # field of view along y (m)
dt   = 100e-6          # ADC dwell time (s)
G    = 5e-3            # flow-encoding gradient (T/m)
τ    = 1e-3
k    = 2π*γ*G*τ^2      # rad per (m/s)

# spins on a fine line along y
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
    Gy   = 1/(γ*dt*FOV)               # readout gradient so that FOV = 1/(γ Gy dt)
    Tadc = (Nro - 1)*dt               # ADC samples are spaced exactly dt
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

function recon(s)                      # centered inverse DFT, no extra packages
    N = length(s)
    n = collect(0:N-1) .- N÷2
    F = exp.(2π*im .* (n * n') ./ N)
    return (F * s) ./ N
end

rms(a, b, mask) = sqrt(mean((a[mask] .- b[mask]).^2)) / Vmax

function experiment(Nro; table=false)
    IB = recon(acquire(Nro, 0.0))
    IA = recon(acquire(Nro, G))
    vmeas = angle.(IA .* conj.(IB)) ./ k
    h     = FOV/Nro
    ym    = ((0:Nro-1) .- Nro÷2) .* h
    vtrue = vel.(ym)
    vbox  = [mean(vs[abs.(ys .- y) .<= h/2]) for y in ym]
    interior = abs.(ym) .<= R - 1.5e-3
    wall     = abs.(abs.(ym) .- R) .< 0.75e-3
    println("Nro=", Nro, "  voxel=", round(h*1e3, digits=3), " mm",
            "  |I| range=", round.(extrema(abs.(IB)), digits=3))
    println("   RMS error / Vmax   interior vs true: ", round(rms(vmeas, vtrue, interior), digits=4),
            "   wall vs true: ", round(rms(vmeas, vtrue, wall), digits=4),
            "   wall vs box-avg: ", round(rms(vmeas, vbox, wall), digits=4))
    if table
        println("   y(mm)   v_true   v_box   v_meas")
        for i in eachindex(ym)
            if -5e-3 <= ym[i] <= 0.5e-3
                println("   ", rpad(round(ym[i]*1e3, digits=2), 7), rpad(round(vtrue[i], digits=3), 9),
                        rpad(round(vbox[i], digits=3), 8), round(vmeas[i], digits=3))
            end
        end
    end
end

experiment(48; table=true)
for Nro in (24, 48, 96)
    experiment(Nro)
end