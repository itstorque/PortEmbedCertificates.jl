using Test,CircuitDynamics,PortEmbedCertificates,IntervalArithmetic
include(joinpath(@__DIR__,"../examples/standard_certification.jl"))

@testset "physical native circuit wrapper guards and exact static hold" begin
    scattering=nonlinear_measured_rlc(;samples=4001)
    fixture=first(standard_circuit_fixtures(scattering))
    network=circuitdynamics_ir_network(fixture.family;
        blocks=fixture.blocks,outputs=fixture.outputs,
        hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        provenance="private physical wrapper checks",allow_unstable_blocks=true)
    @test_throws ArgumentError certify_ir_transient(network,[1.,2.])
    @test_throws ArgumentError certify_ir_transient(network,Float64[])
    shifted=HermiteTrace([1.,2.],zeros(size(network.channels.A,1),2),
        zeros(size(network.channels.A,1),2))
    @test_throws ArgumentError certify_ir_reconstruction(network,shifted;sources=[0.])
    @test_throws VerificationError certify_ir_transient(network,[0.,1.];sources=[t->0.])
    @test_throws ArgumentError certify_ir_transient(network,[0.,1.];
        sources=Dict("wrong"=>0.))
    @test_throws DimensionMismatch certify_ir_transient(network,[0.,1.];sources=[])
    @test_throws ArgumentError certify_ir_transient(network,[0.,1.];
        sources=[0.],waveforms=Dict("vdrive"=>0.))
    history=UncertainPWL([0.,1.],[0.,0.];prehistory=1.)
    @test_throws VerificationError certify_ir_transient(network,[0.,1.];sources=[history])

    zero_run=certify_ir_transient(network,[0.,25.,50.,100.];sources=Dict("vdrive"=>0.),
        tolerances=[0.,0.],max_subdivisions=1)
    certificate=zero_run.certificate
    @test certificate.status===:trusted
    @test certificate.valid_until==100.
    @test certificate.residual.proved
    @test certificate.residual.bound==0.
    @test all(iszero,certificate.error_bounds)
    @test all(cell->cell.proof===:equilibrium,certificate.tube.cells)
    for t in (0.,.125,25.,37.,50.,99.,100.)
        b=waveform_bounds(certificate,t)
        @test all(iszero,b.nominal)
        @test all(x->isequal_interval(x,interval(0.)),b.interval)
        @test all(isguaranteed,b.interval)
    end
    @test_throws UntrustedTimeError output_interval(certificate,100.1)
    @test verify_certificate(certificate)
    @test certify_crossing(certificate;output=1,level=.1).status===:no_crossing
    peak=certify_peak(certificate;output=1,reference=0.)
    @test peak.status===:trusted
    @test isequal_interval(peak.feature.peak,interval(0.))
    wrong_nominal=native_ir_field(network,[ScalarWaveform([0.,100.],[1.,1.])];
        physical=false)
    nominal_index=findfirst(==(:nominal_field),fieldnames(typeof(certificate)))
    args=ntuple(i->i==nominal_index ? wrong_nominal : getfield(certificate,i),
        fieldcount(typeof(certificate)))
    changed_nominal=CertifiedIRWaveform(args...)
    @test !verify_certificate(changed_nominal)
    @test_throws VerificationError waveform_bounds(changed_nominal,0.)

    simulation=circuitdynamics_ir_transient(network,[0.,.125,.25,.375,.5];
        sources=[fixture.sources["vdrive"]],solver_options=fixture.solver_options)
    failed=certify_ir_reconstruction(network,simulation.reconstruction;
        sources=fixture.sources,tolerances=[1e-15,1e-15],max_subdivisions=1)
    @test failed.status!==:trusted
    @test occursin("accuracy",failed.reason)
    @test_throws UntrustedTimeError output_interval(failed,.25)
    @test !verify_certificate(failed)
    operating=certify_ir_reconstruction(network,simulation.reconstruction;
        sources=fixture.sources,incident_wave_limit=1e-15,max_subdivisions=1)
    @test operating.status!==:trusted
    @test_throws UntrustedTimeError waveform_bounds(operating,.25)

    changed=deepcopy(certificate)
    changed.network.channels.A[1,1]+=interval(1.)
    @test !verify_certificate(changed)
    @test_throws VerificationError output_interval(changed,0.)
end
