using Test, LinearAlgebra, IntervalArithmetic, PortEmbedCertificates
const FP=PortEmbedCertificates

fcontains(x,y)=inf(x)<=y<=sup(x)
fzero(n=1,T=1.)=HermiteTrace([0.,T],zeros(n,2),zeros(n,2))
function ffield(f,j;n=1,domain=fill((-100.,100.),n))
    DeclaredHermiteField(f,j;domain,
        provenance="explicit test field/regularity assumptions; no assurance upgrade")
end
function fchanged(record;kwargs...)
    changes=(;kwargs...)
    values=Tuple(haskey(changes,name) ? getfield(changes,name) : getfield(record,name)
        for name in fieldnames(typeof(record)))
    typeof(record)(values...)
end
function fforged(v,cells)
    provisional=fchanged(v;cells,snapshot="")
    fchanged(provisional;snapshot=FP._tube_digest(FP._tube_trace_payload(provisional)))
end

@testset "Negative forcing cannot be clipped or upgraded" begin
    field=ffield((T,X)->[interval(-.1)],(T,X)->fill(interval(0.),1,1))
    v=validate_reachable_trace(fzero(),field;transport=:history,subdivisions=8)
    @test v.status===:trusted
    @test v.assurance===:assumed
    @test all(isempty(c.facets) && isempty(c.facet_values) for c in v.cells)
    @test sup(only(state_enclosure(v,.5)))<0
    @test fcontains(only(state_enclosure(v,1.)),-big(.1))
    @test verify_certificate(v)
    step=validate_reachable_trace(fzero(),field;transport=:step,subdivisions=8)
    @test step.status===:trusted
    @test all(isempty(c.facets) for c in step.cells)
    @test_throws ArgumentError validate_reachable_trace(fzero(),field;
        transport=:history,nonnegative=:assume)
    negative_initial=ffield((T,X)->[-X[1]],(T,X)->fill(interval(-1.),1,1))
    family=validate_reachable_trace(fzero(),negative_initial;
        initial_box=[interval(-.1,0.)],transport=:history,subdivisions=8)
    @test family.status===:trusted
    @test all(isempty(c.facets) for c in family.cells)
    @test inf(only(state_enclosure(family,.5)))<0
end

@testset "Joint facets and removal of invalid mutual support" begin
    positive=ffield((T,X)->[X[2]+interval(1.),X[1]+interval(1.)],
        (T,X)->[interval(0.) interval(1.);interval(1.) interval(0.)];n=2)
    v=validate_reachable_trace(fzero(2),positive;transport=:history,subdivisions=16)
    @test v.status===:trusted
    @test first(v.cells).facets==(1,2)
    @test all(inf(value)>=0 && isguaranteed(value) for c in v.cells for value in c.facet_values)
    @test all(FP._tube_strict_inside(c.error_whole,c.candidate) for c in v.cells)
    for t in range(0.,1.;length=21)
        X=state_enclosure(v,t)
        @test all(inf(x)>=0 && fcontains(x,exp(big(t))-1) for x in X)
    end
    @test verify_certificate(v)
    # x'=y, y'=-1: x's proposed positivity initially relies on y>=0.
    # Dropping y must trigger re-evaluation of x with signed y.
    invalid=ffield((T,X)->[X[2],interval(-1.)],
        (T,X)->[interval(0.) interval(1.);interval(0.) interval(0.)];n=2)
    X,facets,values=FP._tube_zero_facets(invalid,FP.hermite_field_domain(invalid),
        interval(0.,.1),[interval(0.),interval(0.)],
        [interval(-1.,1.),interval(-1.,1.)],[interval(0.),interval(0.)],true)
    @test isempty(facets) && isempty(values)
    @test all(inf(x)<0 for x in X)
    rejected=validate_reachable_trace(fzero(2),invalid;transport=:history,subdivisions=16)
    @test rejected.status===:trusted
    @test all(isempty(c.facets) for c in rejected.cells)
    @test sup(state_enclosure(rejected,.5)[1])<0
    @test sup(state_enclosure(rejected,.5)[2])<0
    @test verify_certificate(rejected)
end

const FACET_MIN_JACOBIAN_STATE=Ref(Inf)
function signed_heating_jacobian(T,X)
    FACET_MIN_JACOBIAN_STATE[]=min(FACET_MIN_JACOBIAN_STATE[],inf(X[1]))
    [interval(-1.) interval(2.)*X[2];interval(0.) interval(0.)]
end
@testset "Heating positivity with signed source and negative reconstruction" begin
    delta=1e-10
    h=HermiteTrace([0.,1.],[-delta -delta;0. 0.],zeros(2,2))
    field=ffield((T,X)->[-X[1]+X[2]^2,interval(-1.)],
        signed_heating_jacobian;n=2)
    FACET_MIN_JACOBIAN_STATE[]=Inf
    v=validate_reachable_trace(h,field;transport=:history,subdivisions=32)
    @test v.status===:trusted
    @test v.assurance===:assumed
    @test any(1 in c.facets for c in v.cells)
    @test all(!(2 in c.facets) for c in v.cells)
    @test FACET_MIN_JACOBIAN_STATE[]<=-delta
    @test all(inf(c.state_whole[1])>=0 for c in v.cells)
    @test any(inf(c.candidate[1])<inf(c.error_whole[1]) for c in v.cells)
    for t in range(0.,1.;length=41)
        X=state_enclosure(v,t)
        theta=big(t)^2-2big(t)+2-2exp(-big(t))
        @test inf(X[1])>=0 && fcontains(X[1],theta)
        @test fcontains(X[2],-big(t))
    end
    whole=state_enclosure(v,(0.,1.))
    @test inf(whole[1])>=0
    @test inf(whole[2])<0
    @test verify_certificate(v)
    off=validate_reachable_trace(h,field;transport=:history,subdivisions=32,nonnegative=:off)
    @test off.status===:trusted
    @test all(isempty(c.facets) for c in off.cells)
    @test inf(off.cells[1].state_whole[1])<0
    @test verify_certificate(off)
    outside=ffield((T,X)->[-X[1]+X[2]^2,interval(-1.)],
        signed_heating_jacobian;n=2,domain=[(0.,100.),(-100.,100.)])
    @test validate_reachable_trace(h,outside;transport=:history).status===:refused
end

@testset "Boundary regularity/domain failures and unnecessary facets" begin
    singular=ffield((T,X)->[sqrt(X[1])+interval(1.)],
        (T,X)->reshape([interval(.5)/sqrt(X[1])],1,1);domain=[(0.,100.)])
    refused=validate_reachable_trace(fzero(),singular;transport=:history)
    @test refused.status===:refused
    @test isempty(refused.cells)
    @test !verify_certificate(refused)
    positive_h=HermiteTrace([0.,.125],ones(1,2),zeros(1,2))
    undefined=ffield((T,X)->[log(X[1])],
        (T,X)->reshape([inv(X[1])],1,1);domain=[(0.,2.)])
    bad=validate_reachable_trace(positive_h,undefined;transport=:history)
    @test bad.status===:refused
    @test occursin("nonfinite",bad.reason) || occursin("empty",bad.reason)
    # Zero is outside this valid domain, but no zero facet is needed.
    ordinary=ffield((T,X)->[-X[1]],(T,X)->fill(interval(-1.),1,1);domain=[(.5,2.)])
    no_facet=validate_reachable_trace(positive_h,ordinary;
        transport=:history,initial_box=[1.],subdivisions=4)
    @test no_facet.status===:trusted
    @test all(isempty(c.facets) for c in no_facet.cells)
    @test fcontains(only(state_enclosure(no_facet,.125)),exp(-big(.125)))
    @test verify_certificate(no_facet)
    equilibrium=ffield((T,X)->[-X[1]],(T,X)->fill(interval(-1.),1,1);domain=[(0.,2.)])
    boundary=validate_reachable_trace(fzero(),equilibrium;transport=:history)
    @test boundary.status===:trusted
    @test only(boundary.cells).facets==(1,)
    @test all(FP._iv_exact_zero,state_enclosure(boundary,(0.,1.)))
    @test verify_certificate(boundary)
    partial_domain=ffield((T,X)->[sqrt(interval(-1.,1.))],
        (T,X)->fill(interval(0.),1,1))
    truncated=validate_reachable_trace(fzero(),partial_domain;transport=:history)
    @test truncated.status===:refused
    @test occursin("COM",truncated.reason)
    nonguaranteed=DeclaredHermiteField((T,X)->[interval(1.)+X[1]*0.],
        (T,X)->fill(interval(0.),1,1);domain=[(-100.,100.)],
        provenance="explicit assumed bound, not a computed guaranteed facet",
        trusted_bounds=true)
    invalid_facet=validate_reachable_trace(fzero(),nonguaranteed;transport=:history)
    @test invalid_facet.status===:refused
    @test occursin("guaranteed",invalid_facet.reason)
end

@testset "Adopting a facet after a signed initial interval" begin
    field=ffield((T,X)->[interval(1.)],(T,X)->fill(interval(0.),1,1))
    # First exact-constant cell proves x(.25)>0 for every initial member.
    # The next deliberately poor candidate polynomial needs the facet.
    h=HermiteTrace([0.,.25,1.],zeros(1,3);
        left_rates=reshape([0.,0.,-8.],1,:),
        right_rates=reshape([0.,8.,0.],1,:))
    v=validate_reachable_trace(h,field;initial_box=[interval(-.1,-.05)],transport=:history)
    @test v.status===:trusted
    @test isempty(first(v.cells).facets)
    @test any(1 in c.facets for c in v.cells[2:end])
    for t in (.25,.5,.75,1.)
        @test inf(only(state_enclosure(v,t)))>=0
        for x0 in (-.1,-.05)
            exact=big(x0)+big(t)
            @test fcontains(only(state_enclosure(v,t)),exact)
        end
    end
    @test verify_certificate(v)
end

struct FacetMutableField <: AbstractHermiteField
    forcing::Vector{Float64}
end
FP.hermite_field_domain(::FacetMutableField)=(interval(-100.,100.),)
FP.hermite_field_provenance(::FacetMutableField)="owned mutable test field"
FP.hermite_field_value(f::FacetMutableField,T,X)=[interval(f.forcing[1])]
FP.hermite_field_jacobian(::FacetMutableField,T,X)=fill(interval(0.),1,1)
@testset "Facet metadata and field replay" begin
    v=validate_reachable_trace(fzero(),FacetMutableField([1.]);
        transport=:history,subdivisions=4)
    @test verify_certificate(v)
    index=findfirst(c->!isempty(c.facets),v.cells)
    @test index!==nothing
    c=v.cells[index]
    changed=fchanged(c;facet_values=(interval(-1.),))
    cells=Base.setindex(v.cells,changed,index)
    @test !verify_certificate(fforged(v,cells))
    changed=fchanged(c;facets=(),facet_values=())
    @test !verify_certificate(fforged(v,Base.setindex(v.cells,changed,index)))
    @test c.facets isa Tuple && c.facet_values isa Tuple
    v.field.forcing[1]=-1.
    @test !verify_certificate(v)
    @test_throws VerificationError state_enclosure(v,.5)
end

if get(ENV,"FACET_NATIVE","true")=="true"
    using CircuitDynamics
    include(joinpath(@__DIR__,"..","examples","standard_certification.jl"))
    @testset "Unchanged owned IR hotspot: explicit three- and six-second scopes" begin
        scattering=nonlinear_measured_rlc(;samples=4001)
        fixture=only(filter(f->f.name=="electrothermal_hotspot",
            standard_circuit_fixtures(scattering)))
        network=circuitdynamics_ir_network(fixture.family;
            blocks=fixture.blocks,outputs=fixture.outputs,
            hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
            provenance=fixture.description,allow_unstable_blocks=true)
        times=collect(range(0.,6.;length=193))
        simulation=circuitdynamics_ir_transient(network,times;
            sources=[fixture.sources[name] for name in network.source_names],
            solver_options=fixture.solver_options)
        full_h=simulation.reconstruction
        stop=findlast(t->t<=3.,full_h.times)
        h=HermiteTrace(full_h.times[1:stop],full_h.states[:,1:stop];
            left_rates=full_h.left_rates[:,1:stop],right_rates=full_h.right_rates[:,1:stop],
            provenance="explicit retained hotspot window [0,3]; unchanged physical law/family")
        baseline=certify_ir_reconstruction(network,h;sources=fixture.sources,
            subdivisions=4,max_subdivisions=8,tube_options=(;nonnegative=:off))
        seconds=@elapsed positive=certify_ir_reconstruction(network,h;sources=fixture.sources,
            subdivisions=4,max_subdivisions=8,tube_options=(;nonnegative=:auto))
        @test baseline.status===positive.status===:trusted
        @test length(baseline.tube.cells)==length(positive.tube.cells)==384
        @test positive.tube.assurance===:audited
        @test positive.error_bounds[1]<baseline.error_bounds[1]
        @test positive.error_bounds[2]<baseline.error_bounds[2]
        @test any(!isempty(c.facets) for c in positive.tube.cells)
        @test all(inf(y)>=0 && isguaranteed(y) for c in positive.tube.cells for y in c.facet_values)
        @test all(FP._tube_strict_inside(c.error_whole,c.candidate) for c in positive.tube.cells)
        for t in range(0.,3.;length=97)
            @test inf(output_interval(positive,t)[1])>=0
        end
        @test inf(output_interval(positive,(0.,3.))[1])>=0
        @test verify_certificate(positive)
        crossing=certify_crossing(positive;output=1,level=.5)
        @test crossing.feature.existence || crossing.status in (:possible,:inconclusive)
        println((;test="same-grid native hotspot",seconds,
            baseline_errors=baseline.error_bounds,positive_errors=positive.error_bounds,
            crossing=crossing.status,facets=count(c->!isempty(c.facets),positive.tube.cells)))
        seconds=@elapsed full=certify_ir_reconstruction(network,full_h;sources=fixture.sources,
            max_subdivisions=8,tube_options=(;nonnegative=:auto))
        if full.status===:trusted
            @test verify_certificate(full)
            @test inf(output_interval(full,(0.,6.))[1])>=0
        else
            @test full.status===:inconclusive
            @test full.valid_until==0.
            @test !isempty(full.tube.cells)
            @test_throws UntrustedTimeError output_interval(full,.1)
            @test !verify_certificate(full)
        end
        println((;test="full native hotspot, no shortening",seconds,status=full.status,
            reason=full.reason,conditional_until=Float64(full.tube.valid_until_exact),
            errors=full.error_bounds))
    end
end
