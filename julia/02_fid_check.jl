using KomaMRI, Statistics

sys = Scanner()
durRF = π/2/(2π*γ*sys.limits.B1)                # 90 degree hard pulse
rf  = PulseDesigner.RF_hard(sys.limits.B1, durRF, sys)
adc = ADC(100, 50e-3)                           # 100 samples over 50 ms
seq = Sequence(); seq += rf; seq += adc

obj = Phantom(x=[0.0])                          # ONE spin
obj.ρ  .= 1
obj.T1 .= 0.5                                   # 500 ms
obj.T2 .= 0.05                                  # 50 ms

raw = simulate(obj, seq, sys)
s = vec(raw.profiles[1].data)                   # complex signal
t = collect(range(0, 50e-3; length=100))        # time within the ADC window, seconds

# 1) T2 from the slope of log|signal|
A = [ones(length(t)) t]
coef = A \ log.(abs.(s))
println("T2 estimate = ", -1/coef[2], " s   (true: 0.05)")

# 2) Off-resonance: precession frequency from the phase
obj.Δw .= 2π*100                                # 100 Hz, in rad/s
raw2 = simulate(obj, seq, sys)
s2 = vec(raw2.profiles[1].data)
dphi = angle.(s2[2:end] ./ s2[1:end-1])
println("Frequency estimate = ", mean(dphi)/(2π*(t[2]-t[1])), " Hz   (true: 100, sign may differ)")