using KomaMRI
sys = Scanner()                          # default scanner
obj = brain_phantom2D()                  # built-in 2D brain
seq = PulseDesigner.EPI_example()        # built-in EPI sequence
raw = simulate(obj, seq, sys)            # the actual simulation
println(length(raw.profiles))            # number of readout lines
println(size(raw.profiles[1].data))      # samples in the first line