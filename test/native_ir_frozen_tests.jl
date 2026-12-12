if !isdefined(@__MODULE__,:ir_fixture)
    fixture_path = joinpath(@__DIR__,"native_ir_network_tests.jl")
    include_string(@__MODULE__,first(split(read(fixture_path,String),"@testset")),fixture_path)
end

struct MutableBackingIRSource
    values::Vector{Float64}
end

ir_same_box(a,b) = length(a)==length(b) &&
    all(inf(x)==inf(y) && sup(x)==sup(y) &&
        decoration(x)==decoration(y) && isguaranteed(x)==isguaranteed(y) for (x,y) in zip(a,b))

function ir_no_mutable_backing(value)
    value isa Union{String,Symbol,Nothing} && return true
    value isa Union{BigInt,Rational{BigInt},Type,Ptr,Function} && return false
    ismutabletype(typeof(value)) && return false
    value isa AbstractArray && !(value isa P._IRFrozenMatrix) && return false
    all(name -> ir_no_mutable_backing(getfield(value,name)),fieldnames(typeof(value)))
end

@testset "fully immutable native proof model" begin
    network = ir_fixture(ir_electrothermal();
        parameter_bounds=(;xdevice=(;alpha=(.25,.75),beta=(.1,.2))))
    nominal = ScalarWaveform([0.,1.],[.5,.5])
    sources = [nominal]
    disturbance = [interval(-.01,.01)]
    domain = [interval(-1.,1.),interval(-1.,1.)]
    field = native_ir_field(network,sources;disturbance,domain)
    @test field.network isa P._NativeIRProofModel
    @test field.network.origin_snapshot==network.snapshot
    @test !hasproperty(field.network,:compiled)
    @test !hasproperty(field.network,:linear)
    @test !hasproperty(field.network,:scattering)
    @test ir_no_mutable_backing(field.network)
    @test P._native_ir_deeply_immutable(field)
    @test field.network.channels.A isa P._IRFrozenMatrix
    @test eltype(field.network.channels.A)===Interval{Float64}
    @test all(isguaranteed,field.network.channels.A)
    @test field.network.output_units==Tuple(network.linear.embedding.output_units)
    @test all(r -> all(v -> v isa Float64,r.parameters),field.network.devices)
    @test all(r -> all(v -> v.constant isa Interval{Float64},r.analysis.residuals),
        field.network.devices)
    point,time = interval.([.25,.125]),interval(.2)
    before = (
        value=P.hermite_field_value(field,time,point),
        jacobian=P.hermite_field_jacobian(field,time,point),
        incident=P.ir_incident(field,time,point),
        observables=P.ir_observables(field,time,point),
        incident_jacobian=P.ir_incident_jacobian_w(field,time,point))
    digest = P._tube_digest(field)
    @test P._tube_digest(deepcopy(field))==digest
    @test_throws Base.CanonicalIndexError setindex!(field.network.channels.A,interval(0.),1,1)
    copied = Matrix(field.network.channels.A)
    copied[1,1] += interval(10.)
    @test inf(copied[1,1])!=inf(field.network.channels.A[1,1])
    sources[1] = ScalarWaveform([0.,1.],[10.,10.])
    disturbance[1] = interval(-10.,10.)
    domain[1] = interval(100.,101.)
    @test field.sources==(nominal,)
    @test inf(field.disturbance[1])==-.01 && sup(field.disturbance[1])==.01
    @test inf(field.domain[1])==-1. && sup(field.domain[1])==1.
    # The circuit remains independently audited, but no live alias reaches
    # the mathematical field through operators, metadata or affine analysis.
    network.channels.A[1,1] += interval(1.)
    network.devices[1].analysis.E[1,1] += 1.
    network.compiled.devices[end].cols[1] = 0
    @test !verify_certificate(network)
    @test_throws VerificationError native_ir_field(network,[nominal])
    after = (
        value=P.hermite_field_value(field,time,point),
        jacobian=P.hermite_field_jacobian(field,time,point),
        incident=P.ir_incident(field,time,point),
        observables=P.ir_observables(field,time,point),
        incident_jacobian=P.ir_incident_jacobian_w(field,time,point))
    @test all(ir_same_box(before[i],after[i]) for i in eachindex(before))
    @test P._tube_digest(field)==digest
    second = native_ir_field(field.network,[nominal];disturbance=(interval(-.01,.01),),
        domain=field.domain)
    @test ir_same_box(P.hermite_field_value(second,time,point),before.value)
    @test second.network===field.network
end

@testset "owned immutable sources retain assurance" begin
    network = ir_fixture(ir_electrothermal())
    source = ScalarWaveform([0.,1.],[.5,.5])
    declared = native_ir_field(network,[DeclaredIRSource(source)])
    @test P.hermite_field_assurance(declared)===:assumed
    @test P._native_ir_deeply_immutable(declared;allow_functions=true)
    @test all(isguaranteed,P.hermite_field_value(declared,interval(.2),interval.([.25,.125])))
    @test_throws ArgumentError native_ir_field(network,[MutableBackingIRSource([.5,.5])])
    backing = Ref(.5)
    callback = let backing=backing; t -> backing[] end
    @test_throws ArgumentError native_ir_field(network,[callback])
    delayed = UncertainPWL([0.,1.],[0.,.5];delay=(0.,.1),nominal_delay=.05)
    delayed_field = native_ir_field(network,[delayed])
    @test P.hermite_field_assurance(delayed_field)===:audited
    @test P._native_ir_deeply_immutable(delayed_field)
end

@testset "physical certificate retains live circuit identity" begin
    network = ir_fixture(ir_electrothermal())
    source = ScalarWaveform([0.,1.],[0.,0.])
    result = P.certify_ir_transient(network,[0.,.125,.25];sources=[source],
        subdivisions=1,max_subdivisions=1,max_residual_iterations=2)
    certificate = result.certificate
    @test certificate.status===:trusted
    @test verify_certificate(certificate)
    proof_field = certificate.tube.field
    before = P.hermite_field_value(proof_field,interval(.1),interval.([0.,0.]))
    network.channels.A[1,1] += interval(1.)
    @test !verify_certificate(network)
    @test !verify_certificate(certificate)
    @test_throws VerificationError output_interval(certificate,.1)
    @test ir_same_box(before,P.hermite_field_value(proof_field,interval(.1),interval.([0.,0.])))
    @test verify_certificate(certificate.tube)
end
