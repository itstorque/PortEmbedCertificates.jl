using Test,CircuitDynamics,PortEmbedCertificates,IntervalArithmetic
include(joinpath(@__DIR__,"../examples/standard_certification.jl"))

function replace_record(record,name,value)
    names=fieldnames(typeof(record))
    args=ntuple(i->names[i]===name ? value : getfield(record,i),length(names))
    typeof(record)(args...)
end

struct MutatingQueryTimes{F} <: AbstractVector{Float64}
    data::Vector{Float64}
    mutate::F
end
Base.size(times::MutatingQueryTimes)=size(times.data)
Base.IndexStyle(::Type{<:MutatingQueryTimes})=IndexLinear()
function Base.getindex(times::MutatingQueryTimes,index::Int)
    index==lastindex(times.data) && times.mutate()
    times.data[index]
end

@testset "complete proof guards and checked waveform batches" begin
    scattering=nonlinear_measured_rlc(;samples=257)
    fixture=first(standard_circuit_fixtures(scattering))
    network=circuitdynamics_ir_network(fixture.family;blocks=fixture.blocks,
        outputs=fixture.outputs,hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        provenance="post-review guard checks",allow_unstable_blocks=true)
    certificate=certify_ir_transient(network,[0.,.25,.5];
        sources=[0.],max_subdivisions=1).certificate
    @test certificate.status===:trusted
    times=[0.,.125,.25,.375,.5]
    scalar=[waveform_bounds(certificate,t) for t in times]
    batch=waveform_bounds(certificate,times)
    @test length(batch)==length(times)
    for (a,b) in zip(scalar,batch)
        @test a.time==b.time && a.nominal==b.nominal
        @test a.labels==b.labels && a.units==b.units
        @test all(isequal_interval(x,y) for (x,y) in zip(a.interval,b.interval))
        @test all(isequal_interval(x,y) for (x,y) in zip(a.error,b.error))
    end
    @test_throws ArgumentError waveform_bounds(certificate,Float64[])
    @test_throws PortEmbedCertificates.UntrustedTimeError waveform_bounds(certificate,[0.,.6])

    forged_tube=replace_record(certificate.tube,:initial_box,
        Tuple(fill(interval(100.),certificate.reconstruction.dimension)))
    forged=replace_record(certificate,:tube,forged_tube)
    @test !verify_certificate(forged_tube)
    @test !verify_certificate(forged)
    @test_throws VerificationError state_enclosure(forged_tube,0.)
    @test_throws VerificationError waveform_bounds(forged,0.)
    @test_throws VerificationError waveform_bounds(forged,times)

    changed=deepcopy(certificate)
    query=MutatingQueryTimes(times,()->(changed.network.channels.A[1,1]+=interval(1.)))
    @test_throws VerificationError waveform_bounds(changed,query)
    @test verify_certificate(certificate)
end

@testset "nonlinear state-only observable chain rule" begin
    scattering=nonlinear_measured_rlc(;samples=4001)
    fixture=first(standard_circuit_fixtures(scattering))
    clock=constitutive_device("quadratic_clock_output",("p","n"),
        (y,p)->((zero(y[1]),zero(y[2]),y[3],zero(y[4])),
            (y[4],-y[4],-one(y[3]),y[1]-y[2]-y[3]^2));
        states=("clock",ConstitutiveQuantity("output_current",:current,:ampere)))
    base=fixture.family.assembly
    elements=vcat(base.base.elements,parse_netlist("Rread readout 0 1").elements)
    instance=device_instance(clock,"xclock";terminals=["readout","0"],
        reservoir="active quadratic clock")
    assembly=ModelAssembly(ModelRegistry(),Netlist(elements);
        instances=[base.instances;instance])
    network=circuitdynamics_ir_network(assembly;blocks=fixture.blocks,
        outputs=[CircuitVoltage("readout")],
        hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        provenance="native quadratic state readout",allow_unstable_blocks=true)
    c=certify_ir_transient(network,collect(range(0.,2.;length=97));sources=[.125],
        max_subdivisions=16).certificate
    @test c.status===:trusted
    c.status===:trusted || error(string((;c.reason,c.residual,c.attempts)))
    observable=PortEmbedCertificates._ir_observable(c,1)
    @test observable.state_only
    @test !observable.linear_state
    crossing=certify_crossing(c;output=1,level=1.)
    @test crossing.status===:guaranteed_first_crossing
    @test crossing.feature.uniqueness
    @test first(crossing.feature.time_interval)<=1<=last(crossing.feature.time_interval)
    @test verify_certificate(crossing)
    for t in (0.,.125,.5,1.,1.5,2.)
        b=waveform_bounds(c,t)
        exact=Rational{BigInt}(t)^2
        @test inf(only(b.interval))<=exact<=sup(only(b.interval))
    end
end
