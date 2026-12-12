using Test, LinearAlgebra, PortEmbedCertificates, CircuitDynamics

@testset "Noisy delayed RLC fit encloses the delayed physical-circuit oracle" begin
    tau = 0.7e-9
    frequency = collect(range(0.0, 40e9; length=2001))
    physical = (; R=5.004, L=2.001e-9, C=.5002e-12)
    measured = sample_rlc_scattering(frequency; physical...)
    raw_values = similar(measured.s)
    for (j, f) in enumerate(frequency)
        noise = [1e-5 * complex(sin(.37j + row), cos(.61j + col))
            for row in 1:2, col in 1:2]
        raw_values[:,:,j] = cis(-2pi*f*tau) * measured.s[:,:,j] + noise
    end
    raw = ScatteringData(frequency, raw_values; radius=4e-5)
    delayed = deembed_exact_common_delay(raw, tau;
        provenance="exact equal reference-plane propagation and causal physical RLC core")
    core_network = Network(Frequency(delayed.core.frequency_hz), delayed.core.s; z0=50.)
    fitted = rational_scattering(vector_fit(core_network; poles=2, passivity=false))
    assumptions = rlc_family_assumptions(fitted;
        R=(4.98,5.02), L=(1.998e-9,2.002e-9), C=(.4995e-12,.5005e-12),
        sigma=1e10, provenance="independently bounded physical core components")
    scattering = certify_scattering(delayed.core, fitted, assumptions)
    @test scattering.status == :bounded
    times = collect(range(0.0, 2e-9; length=501))
    nominal = circuitdynamics_step(fitted, times; source_voltage=.2)
    trace = certify_matched_delay_step(delayed, scattering, times;
        delay_provenance="known exact common delay and matched 50-ohm connection",
        source_voltage=.2, tolerance=.025, centers=nominal.values)
    @test trace.status == :trusted
    @test verify_certificate(trace)
    @test output_ball(trace, prevfloat(tau)).center == 0.
    oracle = pec_original_rlc_step(times; physical...)
    truth = node_voltage(oracle, "p2")
    for j in 1:10:length(times)
        time = tau + times[j]
        time <= trace.valid_until || continue
        ball = output_ball(trace, time)
        @test abs(ball.center - truth[j]) <= ball.radius
        @test ball.radius <= .025
    end
end
