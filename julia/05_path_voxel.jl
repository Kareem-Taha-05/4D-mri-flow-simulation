using KomaMRI, Statistics

sys = Scanner()
durRF = π/2/(2π*γ*sys.limits.B1)
rf  = PulseDesigner.RF_hard(sys.limits.B1, durRF, sys)
τ   = 1e-3
adc = ADC(10, 1e-3)

N    = 41
R    = 3e-3
Vmax = 0.5
ys = collect(range(-R, R, length=N))
vs = Vmax .* (1 .- (ys ./ R).^2)              # Poiseuille velocity per spin (m/s)

# one trajectory per spin: displacement = v_i * t, sampled at Nt times over TimeRange(0, T)
T  = 1.0
Nt = 11
ts = collect(range(0, T, length=Nt))
dx = vs * ts'                                  # N x Nt matrix
dy = zeros(N, Nt)
dz = zeros(N, Nt)

motion = Motion(Path(dx, dy, dz), TimeRange(0.0, T), SpinRange(1:N))
obj = Phantom(x=zeros(N), y=ys, motion=MotionList(motion))
obj.ρ .= 1; obj.T1 .= 1.0; obj.T2 .= 1.0

function signal_for(G)
    seq = Sequence(); seq += rf
    seq += Grad( G, τ, 0, 0)
    seq += Grad(-G, τ, 0, 0)
    seq += adc
    raw = simulate(obj, seq, sys)
    return raw.profiles[1].data[1]
end

s0 = signal_for(0.0)
for G in [5e-3, 10e-3, 20e-3, 40e-3]
    k    = 2π*γ*G*τ^2
    meas = signal_for(G) / s0
    pred = mean(exp.(im .* k .* vs))
    println("G=", G*1e3, " mT/m  |meas|=", round(abs(meas), digits=4), "  |pred|=", round(abs(pred), digits=4),
            "  ∠meas=", round(angle(meas), digits=4), "  ∠pred=", round(angle(pred), digits=4))
end