using KomaMRI, Statistics

sys = Scanner()
durRF = π/2/(2π*γ*sys.limits.B1)
rf  = PulseDesigner.RF_hard(sys.limits.B1, durRF, sys)
τ   = 1e-3
adc = ADC(10, 1e-3)

# phantom: N spins across a tube of radius R, parabolic velocity along x
N    = 41
R    = 3e-3
Vmax = 0.5
ys = collect(range(-R, R, length=N))
vs = Vmax .* (1 .- (ys ./ R).^2)              # Poiseuille profile (m/s)

motions = [Motion(Translate(vs[i], 0.0, 0.0), TimeRange(0.0, 1.0), SpinRange(i:i)) for i in 1:N]
obj = Phantom(x=zeros(N), y=ys, motion=MotionList(motions...))
obj.ρ .= 1; obj.T1 .= 1.0; obj.T2 .= 1.0

function signal_for(G)
    seq = Sequence(); seq += rf
    seq += Grad( G, τ, 0, 0)
    seq += Grad(-G, τ, 0, 0)
    seq += adc
    raw = simulate(obj, seq, sys)
    return raw.profiles[1].data[1]
end

s0 = signal_for(0.0)                          # reference without flow encoding
for G in [5e-3, 10e-3, 20e-3, 40e-3]
    k    = 2π*γ*G*τ^2                          # rad per (m/s)
    meas = signal_for(G) / s0
    pred = mean(exp.(im .* k .* vs))           # independent prediction
    println("G=", G*1e3, " mT/m  k=", round(k, digits=3),
            "  |meas|=", round(abs(meas), digits=4), "  |pred|=", round(abs(pred), digits=4),
            "  ∠meas=", round(angle(meas), digits=4), "  ∠pred=", round(angle(pred), digits=4))
end