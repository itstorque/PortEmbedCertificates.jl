using CircuitDynamics, PortEmbedCertificates
using IntervalArithmetic

frequencies = collect(range(0.0, 1e9; length=201))
delay = 0.7e-9
attenuation = 0.8
core = RationalScattering(zeros(0, 0), zeros(0, 2), zeros(2, 0),
    [0.0 attenuation; attenuation 0.0])
measured = Array{ComplexF64}(undef, 2, 2, length(frequencies))
for (k, frequency) in enumerate(frequencies)
    noise = [1e-5 * complex(sin(0.37k + row), cos(0.61k + col))
        for row in 1:2, col in 1:2]
    measured[:, :, k] = exp(-2pi * im * frequency * delay) * core.D + noise
end
raw = ScatteringData(frequencies, measured; radius=3e-5)
delayed = deembed_exact_common_delay(raw, delay;
    provenance="conditional ideal attenuating line, exact common transit time, no dispersion")

physical_feedthrough = [interval(0.0) interval(0.799, 0.801);
                       interval(0.799, 0.801) interval(0.0)]
priors = rational_family_assumptions(core,
    zeros(0, 0), zeros(0, 2), zeros(2, 0), physical_feedthrough;
    sigma=1e9, reciprocal=true,
    provenance="matched memoryless core, attenuation in [0.799,0.801], no omitted dynamics")
certificate = certify_scattering(delayed.core, core, priors)
certificate.status == :bounded || error(certificate.reason)

core_times = collect(range(0.0, 2e-9; length=101))
simulation = circuitdynamics_transient(core,core_times)
trace = certify_matched_delay_step(delayed, certificate, simulation.times;
    delay_provenance="exact common transit time, matched 50-ohm source and load",
    delay_radius=0.0, source_voltage=0.2, output_port=2, tolerance=0.005,
    centers=simulation.values)
trace.status in (:trusted, :partial) || error(trace.reason)
verify_certificate(trace) || error("delay certificate replay failed")

println("status = ", trace.status, ", valid_until = ", trace.valid_until, " seconds")
for time in (0.0, prevfloat(delay), delay, delay + 0.5e-9)
    ball = output_ball(trace, time)
    oracle = time < delay ? 0.0 : 0.2attenuation / 2
    abs(ball.center - oracle) <= ball.radius ||
        error("independent ideal-line response escaped the certified ball at $time")
    println("t = ", time, ": ", ball.center, " +/- ", ball.radius, " V")
end
