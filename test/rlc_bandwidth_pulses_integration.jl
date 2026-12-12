using Test, CircuitDynamics, PortEmbedCertificates, IntervalArithmetic

include(joinpath(@__DIR__,"..","examples","rlc_bandwidth_pulses.jl"))
const RBP = RLCBandwidthPulses

@testset "Nine-panel RLC bandwidth and finite-energy pulse example" begin
    result = RBP.main()
    @test length(result.rows) == 3
    @test map(row -> row.bandwidth,result.rows) == (.5e9,5e9,40e9)
    @test map(row -> length(row.data.frequency_hz),result.rows) == (26,251,2001)
    @test result.parameters == (;R=5.004,L=2.001e-9,C=.5002e-12)
    for row in result.rows
        @test row.step_simulation.backend == :CircuitDynamics
        @test row.pulse_simulation.backend == :CircuitDynamics
        @test row.step.centers == row.step_simulation.values || row.step.status == :inconclusive
        @test row.pulse.centers == row.pulse_simulation.values || row.pulse.status == :inconclusive
        n = length(row.data.frequency_hz)
        @test row.data.frequency_hz == result.data.frequency_hz[1:n]
        @test row.data.s == result.data.s[:,:,1:n]
        @test row.fit.rms_error < 5e-5
    end
    for row in result.rows[1:2]
        @test row.certificate.status == :inconclusive
        @test row.step.status == row.pulse.status == :inconclusive
        @test isempty(row.rf_lower) && isempty(row.pulse.segment_radii)
        @test !RBP.verify_pulse(row.pulse)
        @test_throws UntrustedTimeError RBP.pulse_ball(row.pulse,0.)
    end
    wide = result.rows[end]
    @test wide.step.status == wide.pulse.status == :trusted
    @test wide.step.valid_until == 2e-9
    @test wide.pulse.valid_until == 100e-9
    @test maximum(wide.step.segment_radii) < .05
    @test maximum(wide.pulse.segment_radii) < .01
    @test verify_certificate(wide.step)
    @test RBP.verify_pulse(wide.pulse)
    @test result.rows[1].step_error > 100wide.step_error
    @test result.rows[1].pulse_error > 10wide.pulse_error
    @test length(result.schedule) == 5
    @test length(RBP.pulse_edges(result.schedule)) == 10
    @test [p.on for p in result.schedule] ≈ collect(0:4).*20e-9
    @test [p.off-p.on for p in result.schedule] ≈ fill(2e-9,5)
    @test all(>(0),diff(result.train_times))
    @test all(edge -> edge.time in result.train_times,RBP.pulse_edges(result.schedule))
    duration = RBP.elapsed_on(100e-9,result.schedule)
    exact_duration = sum(BigFloat(p.off)-BigFloat(p.on) for p in result.schedule)
    @test inf(duration) <= exact_duration <= sup(duration)
    @test sup(RBP.elapsed_on(200e-9,result.schedule)) == sup(duration)
    @test_throws UntrustedTimeError RBP.pulse_ball(wide.pulse,nextfloat(100e-9))
    @test_throws ArgumentError RBP.pulse_ball(wide.pulse,Inf)
    changed = deepcopy(wide.pulse)
    changed.centers[2] += 1.
    @test !RBP.verify_pulse(changed)
    @test_throws UntrustedTimeError RBP.pulse_ball(changed,0.)
    changed_source = deepcopy(wide.pulse)
    changed_source.schedule[1] = (;on=0.,off=1e-9)
    @test !RBP.verify_pulse(changed_source)
    @test_throws UntrustedTimeError RBP.pulse_ball(changed_source,0.)
    svg = read(joinpath(@__DIR__,"..","docs","assets","rlc-bandwidth-pulses.svg"),String)
    @test length(collect(eachmatch(r"<clipPath id=",svg))) == 9
    @test length(collect(eachmatch(r"\([abc][123]\)",svg))) == 9
    @test length(collect(eachmatch(r"NO FINITE CERTIFIED BAND",svg))) == 6
    @test length(collect(eachmatch(r"True response",svg))) == 9
    @test length(collect(eachmatch(r"Estimated response",svg))) == 9
    @test occursin("20 ns",svg) && occursin("10% duty",svg)
    @test !occursin(r"(?<![A-Za-z])(?:NaN|Inf)(?![A-Za-z])",svg)
end

@testset "Pulse superposition handles fitted jumps and refuses invalid schedules" begin
    model = RationalScattering(zeros(0,0),zeros(0,2),zeros(2,0),[0. .1;.1 0.])
    physical = [0. .11;.11 0.]
    assumptions = rational_family_assumptions(model,model.A,model.B,model.C,physical;
        sigma=1e8,uniform_sigma=5e7,provenance="independently specified static passive two-port")
    data = ScatteringData([0.,1.],cat(physical,physical;dims=3);radius=1e-14)
    certificate = certify_scattering(data,model,assumptions)
    bound = uniform_step_bound(resistive_embedding(model),certificate)
    schedule = RBP.pulse_schedule()
    times = sort!(unique!([0.;[e.time for e in RBP.pulse_edges(schedule)];100e-9]))
    centers = RBP.nominal_pulses(RBP.nominal_system(bound.embedding),times,schedule)
    pulse = RBP.pulse_proof(bound,times,centers,schedule;tolerance=.05)
    @test pulse.status == :trusted
    @test maximum(pulse.chord_radii) >= .01
    @test RBP.verify_pulse(pulse)
    for time in (0.,1e-9,prevfloat(2e-9),2e-9,nextfloat(2e-9),20e-9,21e-9,100e-9)
        input_on = any(p -> p.on <= time < p.off,schedule)
        exact = .1*physical[2,1]*input_on
        ball = RBP.pulse_ball(pulse,time)
        @test abs(exact-ball.center) <= ball.radius
    end
    @test_throws ArgumentError RBP.pulse_proof(bound,times[1:end-2],centers[1:end-2],schedule)
    overlapping = copy(schedule)
    overlapping[2] = (;on=1e-9,off=22e-9)
    @test_throws ArgumentError RBP.pulse_proof(bound,times,centers,overlapping)
    tight = RBP.pulse_proof(bound,times,centers,schedule;tolerance=1e-8)
    @test tight.status == :inconclusive
    @test_throws UntrustedTimeError RBP.pulse_ball(tight,0.)
end
