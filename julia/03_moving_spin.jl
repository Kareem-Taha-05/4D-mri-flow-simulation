using KomaMRI, Statistics

sys = Scanner()
durRF = π/2/(2π*γ*sys.limits.B1)
rf  = PulseDesigner.RF_hard(sys.limits.B1, durRF, sys)

G   = 10e-3                  # T/m
τ   = 1e-3                   # s
g1  = Grad( G, τ, 0, 0)
g2  = Grad(-G, τ, 0, 0)
adc = ADC(10, 1e-3)

seq = Sequence(); seq += rf; seq += g1; seq += g2; seq += adc

function phase_for(v)
    obj = Phantom(x=[0.0],
        motion = MotionList(Motion(Translate(v, 0.0, 0.0), TimeRange(0.0, 1.0), AllSpins())))
    obj.ρ .= 1; obj.T1 .= 1.0; obj.T2 .= 1.0
    raw = simulate(obj, seq, sys)
    return raw.profiles[1].data[1]          # first ADC sample (complex)
end

vs  = [-1.0, -0.5, 0.0, 0.5, 1.0, 1.5]            # m/s
sig = [phase_for(v) for v in vs]
ph  = angle.(sig)
dph = angle.(exp.(im .* (ph .- ph[3])))      # relative to v = 0, wrapped
slope  = sum(dph .* vs) / sum(vs .^ 2)       # rad per (m/s)
theory = 2π*γ*G*τ^2

println("magnitudes : ", round.(abs.(sig), digits=4))
println("phase vs v : ", round.(dph, digits=4))
println("slope = ", slope, "   |theory| = ", theory)