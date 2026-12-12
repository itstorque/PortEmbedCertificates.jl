using Test, LinearAlgebra, Random, PortEmbedCertificates

function diagnostic_data(f, value; radius=0.0, z0=50.0)
    values = cat((value(x) for x in f)...; dims=3)
    ScatteringData(f, values; radius, z0)
end

@testset "Diagnostics are advisory, dimensioned and non-mutating" begin
    tau = 2e-9
    f = collect(range(0.0, 1e9; length=1001))
    data = diagnostic_data(f, x -> [0.0 exp(-2pi*im*x*tau); exp(-2pi*im*x*tau) 0.0];
        radius=1e-4, z0=[50.0, 75.0])
    before = deepcopy(data)
    report = diagnose_scattering(data; entries=[(2, 1), (1, 1)],
        sigma=1e10, residual_shifted_bound=3.0, interpolation_budget=.02)
    @test !report.certifying
    @test report.evidence_kind == :diagnostic
    @test report.grid.port_count == 2
    @test report.grid.sample_count == 1001
    @test report.grid.includes_dc && report.grid.is_uniform
    @test report.measurement_tubes.radius == data.radius
    @test data.s == before.s && data.radius == before.radius && data.z0 == before.z0
    @test maximum(abs.(report.group_delay[1].estimates_seconds .- tau)) < 1e-20
    @test !report.group_delay[2].available
    @test report.group_delay[2].excluded_near_zero_pairs == 1000
    @test report.reciprocity.compatible_at_samples
    @test !report.passivity.violation_candidate
    @test report.upper_octave.rolloff_exponent ≈ 0.0 atol=1e-12
    @test report.grid_damping.within_budget
    @test report.grid_damping.interpolation_bound_estimate ≈ (2pi*1e6)^2*3/(4e20)
    report.measurement_tubes.radius[1] = 100
    @test data.radius[1] == 1e-4
    @test report.assumption_requirements.causal_delay_support == :external_evidence_required

    allpass = diagnostic_data(collect(range(0, .1; length=101)),
        x -> fill(((1-2pi*im*x)/(1+2pi*im*x))^2, 1, 1))
    @test minimum(diagnose_scattering(allpass).group_delay[1].estimates_seconds) > 0
    negative = diagnostic_data(collect(range(0, .01; length=101)),
        x -> fill((2pi*im*x+1)/(2pi*im*x+2), 1, 1))
    @test maximum(diagnose_scattering(negative).group_delay[1].estimates_seconds) < 0
    @test !hasproperty(diagnose_scattering(allpass), :assumptions)

    one = ScatteringData([1.0], zeros(ComplexF64, 1, 1, 1); radius=.1)
    single = diagnose_scattering(one)
    @test !single.grid.includes_dc
    @test single.grid.max_step_hz === nothing
    @test !single.noise.available && !single.upper_octave.available
    @test !single.group_delay[1].available
    @test !single.grid_damping.available
    uneven = diagnostic_data([0.0, 1.0, 3.0, 4.0, 6.0], _ -> ones(1,1))
    @test !diagnose_scattering(uneven).noise.available
    narrow = diagnostic_data([9.0, 10.0], _ -> ones(1,1))
    @test !diagnose_scattering(narrow).upper_octave.available
    for kwargs in ((; amplitude_floor=-1), (; amplitude_floor=true),
                   (; entries=[(0,1)]), (; entries=[(true,1)]),
                   (; passband=(2,1)), (; sigma=1),
                   (; sigma=-1, residual_shifted_bound=3, interpolation_budget=.02))
        @test_throws ArgumentError diagnose_scattering(data; kwargs...)
    end
end

@testset "Noise estimate is not a deterministic tube" begin
    rng = MersenneTwister(78)
    sigma = 3e-4
    f = collect(0.0:10000)
    values = .2 .+ sigma .* (randn(rng, 1, 1, length(f)) +
                             im .* randn(rng, 1, 1, length(f)))
    data = ScatteringData(f, values; radius=.02)
    report = diagnose_scattering(data)
    @test report.noise.available
    @test .9sigma < report.noise.real_component_std_estimate < 1.1sigma
    @test all(==(.02), data.radius)
end

@testset "Verified full-matrix passivity and asserted reciprocity" begin
    model = RationalScattering(zeros(0,0), zeros(0,2), zeros(2,0), zeros(2,2))
    priors = ScatteringAssumptions(; sigma=1, shifted_bound=2,
        provenance="test passive physics")
    values = fill(.6, 2, 2)
    @test all(sum(abs2, values[:,j]) < 1 for j in 1:2)
    data = diagnostic_data([0.0, 1.0], _ -> values; radius=.01)
    @test diagnose_scattering(data).passivity.violation_candidate
    @test certify_scattering(data, model, priors).status == :inconsistent
    boundary = diagnostic_data([0.0, 1.0], _ -> Matrix{Float64}(I,2,2); radius=0)
    @test certify_scattering(boundary, model, priors).status == :inconclusive
    covered = diagnostic_data([0.0, 1.0], _ -> 1.05 .* Matrix{Float64}(I,2,2); radius=.06)
    @test certify_scattering(covered, model, priors).status == :inconclusive
    nonreciprocal = diagnostic_data([0.0, 1.0], _ -> [0 .5; 0 0]; radius=.01)
    @test certify_scattering(nonreciprocal, model, priors).status == :inconclusive
    reciprocal = ScatteringAssumptions(; sigma=1, shifted_bound=2, reciprocal=true,
        provenance="independently reciprocal device")
    @test certify_scattering(nonreciprocal, model, reciprocal).status == :inconsistent
    loose = diagnostic_data([0.0, 1.0], _ -> [0 .5; 0 0]; radius=.3)
    @test certify_scattering(loose, model, reciprocal).status == :inconclusive
    @test_throws ArgumentError ScatteringAssumptions(; sigma=1, shifted_bound=2,
        reciprocal=1, provenance="bad flag")
    # Full matrix passivity does not require reciprocity.
    circulator = [0.0 0 1; 1 0 0; 0 1 0]
    three = RationalScattering(zeros(0,0), zeros(0,3), zeros(3,0), circulator)
    circdata = diagnostic_data([0.0, 1.0], _ -> circulator; radius=1e-6)
    @test certify_scattering(circdata, three, priors).status == :inconclusive
    @test certify_scattering(circdata, three, reciprocal).status == :inconsistent

    capped = ScatteringAssumptions(; sigma=1, shifted_bound=10,
        tail=ResidualTail(0,1,1; starts_at=0), provenance="passive zero family")
    uncapped = ScatteringAssumptions(; sigma=1, shifted_bound=10, passive=false,
        tail=ResidualTail(0,1,1; starts_at=0), provenance="gain allowed")
    zerodata = diagnostic_data([0.0, 1e6], _ -> zeros(2,2); radius=0)
    capcert = certify_scattering(zerodata, model, capped)
    widecert = certify_scattering(zerodata, model, uncapped)
    @test capcert.status == :bounded
    @test capcert.gamma2 < 2
    @test capcert.gamma2 < widecert.gamma2
end
