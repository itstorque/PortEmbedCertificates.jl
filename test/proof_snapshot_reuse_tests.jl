if !isdefined(@__MODULE__, :ir_fixture)
    fixture_path = joinpath(@__DIR__, "native_ir_network_tests.jl")
    include_string(@__MODULE__, first(split(read(fixture_path, String), "@testset")),
        fixture_path)
end

const PROOF_MUTATION_TARGET = Ref{Any}(nothing)
struct ProofMutatingSource end
P._waveform_assurance(::ProofMutatingSource) = :audited
P._waveform_continuous(::ProofMutatingSource) = true
P._waveform_zero_history(::ProofMutatingSource) = true
P.waveform_breakpoints(::ProofMutatingSource) = ()
P.waveform_nominal(::ProofMutatingSource, time) = 0.
P.waveform_nominal_enclosure(::ProofMutatingSource, time) = interval(0.)
function P.waveform_enclosure(::ProofMutatingSource, time)
    target = PROOF_MUTATION_TARGET[]
    if target !== nothing
        PROOF_MUTATION_TARGET[] = nothing
        target.channels.A[1, 1] += interval(1.)
    end
    interval(0.)
end

@testset "one immutable model for nominal and physical certificate fields" begin
    network = ir_fixture(ir_electrothermal();
        parameter_bounds=(; xdevice=(; alpha=(.25, .75), beta=(.1, .2))))
    source = ScalarWaveform([0., .25], [0., .1])
    simulation = circuitdynamics_ir_transient(network, [0., .125, .25];
        sources=[source])
    certificate = certify_ir_reconstruction(network, simulation.reconstruction;
        sources=[source], max_subdivisions=4)
    @test certificate.status === :trusted
    @test certificate.nominal_field.network === certificate.tube.field.network
    @test certificate.nominal_field.network.origin_snapshot == network.snapshot
    @test !certificate.nominal_field.physical
    @test certificate.tube.field.physical
    @test P._native_ir_deeply_immutable(certificate.nominal_field)
    @test P._native_ir_deeply_immutable(certificate.tube.field)
    @test verify_certificate(certificate)
    physical = native_ir_field(network, [source];
        disturbance=certificate.tube.field.disturbance,
        domain=certificate.tube.field.domain)
    @test physical.network.snapshot == certificate.tube.field.network.snapshot
    @test P._tube_digest(physical) == P._tube_digest(certificate.tube.field)
    @test P._tube_digest(native_ir_field(network, [source]; physical=false)) ==
        P._tube_digest(certificate.nominal_field)
    for field in (certificate.nominal_field, certificate.tube.field)
        expected = P.hermite_field_value(field, interval(.1), interval.([.01, .001]))
        independent = native_ir_field(network, [source];
            disturbance=field.disturbance, physical=field.physical, domain=field.domain)
        actual = P.hermite_field_value(independent, interval(.1), interval.([.01, .001]))
        @test all(isequal_interval(a, b) for (a, b) in zip(actual, expected))
    end
    replay = certify_ir_reconstruction(network, simulation.reconstruction;
        sources=[source], max_subdivisions=4)
    @test replay.snapshot == certificate.snapshot
    @test_throws ArgumentError certify_ir_reconstruction(network,
        simulation.reconstruction; sources=[source], subdivisions=0)
    old_field = certificate.tube.field
    before = P.hermite_field_value(old_field, interval(.1), interval.([.01, .001]))
    network.channels.A[1, 1] += interval(1.)
    @test_throws VerificationError certify_ir_reconstruction(network,
        simulation.reconstruction; sources=[source])
    @test_throws VerificationError waveform_bounds(certificate, .1)
    @test !verify_certificate(certificate)
    @test verify_certificate(certificate.tube)
    after = P.hermite_field_value(old_field, interval(.1), interval.([.01, .001]))
    @test all(isequal_interval(a, b) for (a, b) in zip(before, after))
end

@testset "live circuit is checked after immutable-snapshot proof" begin
    network = ir_fixture(ir_electrothermal())
    reconstruction = HermiteTrace([0., .125], zeros(2, 2), zeros(2, 2))
    PROOF_MUTATION_TARGET[] = network
    try
        @test_throws VerificationError certify_ir_reconstruction(network,
            reconstruction; sources=[ProofMutatingSource()], max_subdivisions=1)
        @test PROOF_MUTATION_TARGET[] === nothing
        @test !verify_certificate(network)
    finally
        PROOF_MUTATION_TARGET[] = nothing
    end
end
