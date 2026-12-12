using Test, LinearAlgebra, IntervalArithmetic, PortEmbedCertificates
const TP = PortEmbedCertificates
isdefined(TP,:ValidatedTubeTrace) ||
    Base.include(TP,joinpath(@__DIR__,"..","src","reachable_tubes.jl"))
isdefined(TP,:AbstractTubeObservable) ||
    Base.include(TP,joinpath(@__DIR__,"..","src","feature_certificates.jl"))

inside(x,y) = inf(x)<=y<=sup(x)
const scalar_observable = TP.LinearTubeObservable([1];labels=["state"],units=["V"])
function zerotrace(n=1;horizon=1.)
    TP.HermiteTrace([0.,horizon],zeros(n,2),zeros(n,2))
end
function field(f,j;n=1,domain=fill((-100.,100.),n))
    TP.DeclaredHermiteField(f,j;domain,provenance="explicit test field enclosure assumptions")
end

@testset "Signed physical tubes and retained exact reconstruction" begin
    h = zerotrace()
    uncertain = field((t,x)->[interval(1.,2.)],(t,x)->fill(interval(0.),1,1))
    v = TP.validate_reachable_trace(h,uncertain;subdivisions=8)
    @test v.status===:trusted
    @test v.assurance===:assumed
    @test TP.verify_certificate(v)
    @test length(v.cells)==8
    for t in (0.,.0625,.3,.5,1.)
        x = TP.state_enclosure(v,t)[1]
        @test inside(x,big(t))
        @test inside(x,2big(t))
        @test inf(x)>=t-1e-12
        @test sup(x)<=2t+1e-12
    end
    for (a,b) in ((0.,0.),(.1,.2),(.125,.375),(0.,1.))
        x = TP.state_enclosure(v,(a,b))[1]
        @test inside(x,big(a))
        @test inside(x,2big(b))
    end
    @test inf(TP.state_enclosure(v,.5)[1])>0.49
    @test_throws TP.UntrustedTimeError TP.state_enclosure(v,-eps())
    @test_throws TP.UntrustedTimeError TP.state_enclosure(v,(0.,nextfloat(1.)))
    @test_throws TP.UntrustedTimeError TP.state_enclosure(v,(.7,.3))
    @test_throws ArgumentError TP.validate_reachable_trace(h,uncertain;resets=(.5,))
    @test_throws ArgumentError TP.validate_reachable_trace(h,uncertain;subdivisions=0)
    @test_throws ArgumentError TP.validate_reachable_trace(h,uncertain;max_cells=true)
    @test_throws ArgumentError TP.validate_reachable_trace(h,uncertain;endpoint_method=:guess)

    # Default initial physical state is zero, not the Hermite initial value.
    shifted = TP.HermiteTrace([0.,1.],fill(3.,1,2),zeros(1,2))
    constant = field((t,x)->[interval(0.)],(t,x)->fill(interval(0.),1,1))
    z = TP.validate_reachable_trace(shifted,constant;subdivisions=4)
    @test z.status===:trusted
    @test inside(TP.state_enclosure(z,.5)[1],0.)
    @test sup(TP.state_enclosure(z,.5)[1])<1e-12
    box = [interval(-1.,2.)]
    initial = TP.validate_reachable_trace(h,constant;initial_box=box)
    box[1] = interval(30.)
    @test inside(TP.state_enclosure(initial,1.)[1],-1.)
    @test inside(TP.state_enclosure(initial,1.)[1],2.)
end

@testset "Exact polynomial, affine and nonlinear analytic families" begin
    h = TP.HermiteTrace([0.,1.],reshape([0.,1.],1,:),ones(1,2))
    constant = field((t,x)->[interval(1.)],(t,x)->fill(interval(0.),1,1))
    v = TP.validate_reachable_trace(h,constant)
    @test v.status===:trusted
    @test all(inf(e)==sup(e)==0 for e in v.cells[1].error_whole)
    @test TP.verify_certificate(v)

    f = field((t,x)->[-interval(2.)*x[1]+interval(1.)],
        (t,x)->fill(interval(-2.),1,1))
    affine = TP.validate_reachable_trace(zerotrace(),f;subdivisions=32)
    @test affine.status===:trusted
    for t in range(0.,1.;length=37)
        @test inside(TP.state_enclosure(affine,t)[1],(1-exp(-2big(t)))/2)
    end
    @test TP.verify_certificate(affine)

    nonlinear = field((t,x)->[x[1]^2],(t,x)->reshape([interval(2.)*x[1]],1,1);
        domain=[(-2.,3.)])
    n = TP.validate_reachable_trace(zerotrace(1;horizon=.5),nonlinear;
        initial_box=[1.],subdivisions=64,max_iterations=32)
    @test n.status===:trusted
    for t in range(0.,.5;length=31)
        @test inside(TP.state_enclosure(n,t)[1],1/(1-big(t)))
    end
    @test TP.verify_certificate(n)

    invariant = field((t,x)->[-x[1],interval(0.)],
        (t,x)->[interval(-1.) interval(0.);interval(0.) interval(0.)];n=2)
    z = TP.validate_reachable_trace(zerotrace(2),invariant;subdivisions=8)
    @test z.status===:trusted
    @test inf(TP.state_enclosure(z,1.)[2])==sup(TP.state_enclosure(z,1.)[2])==0
    @test all(inf(c.candidate[2])<0<sup(c.candidate[2]) for c in z.cells)
end

@testset "Stable stiff endpoint propagation and explicit resource refusal" begin
    stiff = field((t,x)->[-interval(1000.)*x[1]+interval(1.)],
        (t,x)->fill(interval(-1000.),1,1);domain=[(-1.,1.)])
    h = zerotrace(1;horizon=.01)
    refused = TP.validate_reachable_trace(h,stiff;subdivisions=1,max_iterations=8)
    @test refused.status===:refused
    @test isempty(refused.cells)
    @test !TP.verify_certificate(refused)
    @test_throws TP.UntrustedTimeError TP.state_enclosure(refused,0.)
    v = TP.validate_reachable_trace(h,stiff;subdivisions=64,max_iterations=32)
    @test v.status===:trusted
    @test inside(TP.state_enclosure(v,.01)[1],(1-exp(-big(10)))/1000)
    @test sup(TP.state_enclosure(v,.01)[1])<.00101
    partial = TP.validate_reachable_trace(h,stiff;subdivisions=64,max_cells=3)
    @test partial.status===:partial
    @test length(partial.cells)==3
    @test TP.verify_certificate(partial)
    @test all(isfinite,[inf(x) for x in TP.state_enclosure(partial,partial.valid_until_exact)])
    @test_throws TP.UntrustedTimeError TP.state_enclosure(partial,.01)
    @test_throws TP.UntrustedTimeError TP.certify_peak(partial,scalar_observable)
    prefixpeak = TP.certify_peak(partial,scalar_observable;
        window=(0,partial.valid_until_exact))
    @test prefixpeak.status===:trusted
end

struct TestBreakpointField <: TP.AbstractHermiteField end
TP.hermite_field_domain(::TestBreakpointField) = (interval(-10.,10.),)
TP.hermite_field_provenance(::TestBreakpointField) = "test time corner"
TP.hermite_field_breakpoints(::TestBreakpointField) = (.5,)
TP.hermite_field_value(::TestBreakpointField,T,X) = [interval(0.,1.)]
TP.hermite_field_jacobian(::TestBreakpointField,T,X) = fill(interval(0.),1,1)
struct MutableTestField <: TP.AbstractHermiteField
    forcing::Vector{Float64}
end
TP.hermite_field_domain(::MutableTestField) = (interval(-10.,10.),)
TP.hermite_field_provenance(::MutableTestField) = "owned test mutable field"
TP.hermite_field_value(f::MutableTestField,T,X) = [interval(f.forcing[1])]
TP.hermite_field_jacobian(::MutableTestField,T,X) = fill(interval(0.),1,1)
const HIDDEN_TUBE_FORCING = Ref(1.)

@testset "Full operator domains, callbacks, corners and mutation" begin
    tiny = field((t,x)->[interval(1.)],(t,x)->fill(interval(0.),1,1);
        domain=[(-.1,.1)])
    refusal = TP.validate_reachable_trace(zerotrace(),tiny)
    @test refusal.status===:refused
    @test occursin("domain",refusal.reason)
    ordinary = field((t,x)->[1.],(t,x)->zeros(1,1))
    @test TP.validate_reachable_trace(zerotrace(),ordinary).status===:refused
    nonguaranteed = field((t,x)->[x[1]*1.],(t,x)->fill(interval(1.),1,1))
    @test TP.validate_reachable_trace(zerotrace(),nonguaranteed).status===:refused
    broken = field((t,x)->error("callback unavailable"),(t,x)->fill(interval(1.),1,1))
    @test_throws ErrorException TP.validate_reachable_trace(zerotrace(),broken)
    methodbug = field((t,x)->sqrt("not a number"),(t,x)->fill(interval(1.),1,1))
    @test_throws MethodError TP.validate_reachable_trace(zerotrace(),methodbug)
    for expected in (TP.VerificationError("test bound refusal"),DomainError(0),
            ArgumentError("test invalid input"),DimensionMismatch("test dimension"),
            BoundsError([1],2),LinearAlgebra.SingularException(1))
        invalid = field((t,x)->throw(expected),(t,x)->fill(interval(1.),1,1))
        @test TP.validate_reachable_trace(zerotrace(),invalid).status===:refused
    end
    # A branch that cannot handle an interval crossing its discontinuity
    # returns no outward enclosure and is refused, rather than sampled.
    branch = field((t,x)->[inf(t)<.5<sup(t) ? interval(-Inf,Inf) : interval(1.)],
        (t,x)->fill(interval(0.),1,1))
    @test TP.validate_reachable_trace(zerotrace(),branch).status===:refused
    @test_throws ArgumentError TP.validate_reachable_trace(zerotrace(),TestBreakpointField())
    corners = TP.HermiteTrace([0.,.5,1.],zeros(1,3),zeros(1,3))
    @test TP.validate_reachable_trace(corners,TestBreakpointField()).status===:trusted
    data = [1.]
    owned = TP.validate_reachable_trace(zerotrace(),MutableTestField(data))
    data[1] = 5.
    @test TP.verify_certificate(owned)
    owned.field.forcing[1] = 2.
    @test !TP.verify_certificate(owned)
    @test_throws TP.VerificationError TP.state_enclosure(owned,.5)
    changing = Ref(1.)
    callback = field((t,x)->[interval(changing[])],(t,x)->fill(interval(0.),1,1))
    conditional = TP.validate_reachable_trace(zerotrace(),callback)
    @test conditional.assurance===:assumed
    @test TP.verify_certificate(conditional)
    changing[] = 2.
    @test TP.verify_certificate(conditional) # captured data were deep-copied
    hidden = field((t,x)->[interval(HIDDEN_TUBE_FORCING[])],
        (t,x)->fill(interval(0.),1,1))
    global_callback = TP.validate_reachable_trace(zerotrace(),hidden)
    HIDDEN_TUBE_FORCING[] = 2.
    @test !TP.verify_certificate(global_callback)
    HIDDEN_TUBE_FORCING[] = 1.
end

const REPLAY_PROGRAMMING_BUG = Ref(false)
function replay_programming_field(T,X)
    REPLAY_PROGRAMMING_BUG[] && return sqrt("not a number")
    return [interval(1.)]
end

struct GuardCountingField <: TP.AbstractHermiteField end
TP.hermite_field_domain(::GuardCountingField) = (interval(-10.,10.),)
TP.hermite_field_provenance(::GuardCountingField) = "constant test forcing"
TP.hermite_field_value(::GuardCountingField,T,X) = [interval(1.)]
TP.hermite_field_jacobian(::GuardCountingField,T,X) = fill(interval(0.),1,1)
const FIELD_DIGEST_CALLS = Ref(0)
function TP._nonlinear_write(io,f::GuardCountingField)
    FIELD_DIGEST_CALLS[] += 1
    TP._delay_write(io,"GuardCountingField without mutable state")
end

struct ReadCountingCells <: AbstractVector{TP.TubeCellWitness}
    cells::Tuple{Vararg{TP.TubeCellWitness}}
    reads::Base.RefValue{Int}
end
Base.size(c::ReadCountingCells) = (length(c.cells),)
function Base.getindex(c::ReadCountingCells,i::Int)
    c.reads[] += 1
    return c.cells[i]
end

@testset "Expected refusal errors versus propagated programming bugs" begin
    f = field(replay_programming_field,(t,x)->fill(interval(0.),1,1))
    v = TP.validate_reachable_trace(zerotrace(),f;subdivisions=8)
    crossing = TP.certify_crossing(v,scalar_observable;level=.53)
    peak = TP.certify_peak(v,scalar_observable)
    REPLAY_PROGRAMMING_BUG[] = true
    try
        @test_throws MethodError TP.verify_certificate(v)
        @test_throws MethodError TP.verify_certificate(crossing)
        @test_throws MethodError TP.verify_certificate(peak)
    finally
        REPLAY_PROGRAMMING_BUG[] = false
    end
    @test TP.verify_certificate(v)
end

@testset "Logarithmic cell location and one identity guard per feature" begin
    count = 4096
    h = TP.HermiteTrace([0.,1.],reshape([0.,1.],1,:),ones(1,2))
    v = TP.validate_reachable_trace(h,GuardCountingField();
        subdivisions=count,endpoint_method=:picard)
    @test v.status===:trusted
    counted = ReadCountingCells(v.cells,Ref(0))
    for t in (0//1,1//2,4095//4096,1//1)
        counted.reads[] = 0
        index = TP._tube_first_cell(counted,t)
        @test counted.reads[]<=ceil(Int,log2(count+1))
        @test 1<=index<=count
        @test v.cells[index].segment[2]>=t
        @test index==1 || v.cells[index-1].segment[2]<t
    end
    counted.reads[] = 0
    @test TP._tube_first_cell(counted,1//1;exclude_touching=true)==count+1
    @test counted.reads[]<=ceil(Int,log2(count+1))
    FIELD_DIGEST_CALLS[] = 0
    @test inside(TP.state_enclosure(v,4095//4096)[1],4095//4096)
    @test FIELD_DIGEST_CALLS[]==1
    FIELD_DIGEST_CALLS[] = 0
    @test inside(TP.state_enclosure(v,(4094//4096,1//1))[1],1.)
    @test FIELD_DIGEST_CALLS[]==1
    FIELD_DIGEST_CALLS[] = 0
    peak = TP.certify_peak(v,scalar_observable)
    @test peak.status===:trusted
    @test FIELD_DIGEST_CALLS[]==1
    FIELD_DIGEST_CALLS[] = 0
    crossing = TP.certify_crossing(v,scalar_observable;level=.99)
    @test crossing.existence && crossing.uniqueness
    @test FIELD_DIGEST_CALLS[]==1
    FIELD_DIGEST_CALLS[] = 0
    @test TP.certify_peak(v,scalar_observable;window=(.99,1.)).status===:trusted
    @test FIELD_DIGEST_CALLS[]==1
    @test TP.verify_certificate(peak) && TP.verify_certificate(crossing)
end

@testset "Separately recorded exact equilibrium theorem" begin
    stiff = field((t,x)->[-interval(1e12)*x[1]],
        (t,x)->fill(interval(-1e12),1,1);domain=[(-1.,1.)])
    equilibrium = TP.validate_reachable_trace(zerotrace(),stiff;max_iterations=1)
    @test equilibrium.status===:trusted
    @test only(equilibrium.cells).proof===:equilibrium
    @test all(inf(x)<0<sup(x) for x in only(equilibrium.cells).candidate)
    for t in (0.,.5,1.), x in TP.state_enclosure(equilibrium,t)
        @test inf(x)==sup(x)==0
    end
    @test TP.verify_certificate(equilibrium)
    @test all(inf(x)==sup(x)==0 for x in TP.state_enclosure(equilibrium,(.1,.9)))
    shifted = TP.HermiteTrace([0.,1.],fill(2.,1,2),zeros(1,2))
    affine = field((t,x)->[-interval(1e12)*(x[1]-interval(2.))],
        (t,x)->fill(interval(-1e12),1,1);domain=[(-3.,3.)])
    nonzero = TP.validate_reachable_trace(shifted,affine;initial_box=[2.],max_iterations=1)
    @test nonzero.status===:trusted
    @test only(nonzero.cells).proof===:equilibrium
    @test inf(only(TP.state_enclosure(nonzero,.5)))==
        sup(only(TP.state_enclosure(nonzero,.5)))==2
    family = field((t,x)->[-interval(1e12)*x[1]+interval(0.,1e-12)],
        (t,x)->fill(interval(-1e12),1,1);domain=[(-1.,1.)])
    uncertain = TP.validate_reachable_trace(zerotrace(),family;max_iterations=1)
    @test uncertain.status===:refused
    @test isempty(uncertain.cells)
    invalid_neighborhood = field((t,x)->[interval(0.)],(t,x)->fill(interval(-Inf,Inf),1,1))
    @test TP.validate_reachable_trace(zerotrace(),invalid_neighborhood).status===:refused
    no_neighborhood = field((t,x)->[interval(0.)],(t,x)->fill(interval(0.),1,1);
        domain=[(0.,0.)])
    @test TP.validate_reachable_trace(zerotrace(),no_neighborhood).status===:refused
end

struct UnspecifiedObservation <: TP.AbstractTubeObservable end
TP.tube_observe(::UnspecifiedObservation,T,X) = X
struct InvalidObservation <: TP.AbstractTubeObservable end
TP.tube_observe(::InvalidObservation,T,X) = [1.]
TP.tube_observable_continuity(::InvalidObservation) = true
struct TestPolynomialField <: TP.AbstractHermiteField
    h::TP.HermiteTrace
end
TP.hermite_field_domain(::TestPolynomialField) = (interval(-10.,10.),)
TP.hermite_field_provenance(::TestPolynomialField) = "owned exact piecewise cubic derivative"
TP.hermite_field_assurance(::TestPolynomialField) = :audited
TP.hermite_field_breakpoints(f::TestPolynomialField) = f.h.times[2:end-1]
TP.hermite_field_jacobian(::TestPolynomialField,T,X) = fill(interval(0.),1,1)
function TP.hermite_field_value(f::TestPolynomialField,T,X)
    lo,hi = Rational{BigInt}(inf(T)),Rational{BigInt}(sup(T))
    result = nothing
    for cell in 1:length(f.h.times)-1
        a,b = Rational{BigInt}.(f.h.times[cell:cell+1])
        a>hi || b<lo || begin
            y = TP.hermite_derivative_range(f.h,cell;subinterval=(max(a,lo),min(b,hi)))
            result = result===nothing ? y : TP._tube_hull(result,y)
        end
    end
    return result
end

@testset "First crossing, event uncertainty and grazing" begin
    h = TP.HermiteTrace([0.,1.],reshape([0.,1.],1,:),ones(1,2))
    f = field((t,x)->[interval(1.)],(t,x)->fill(interval(0.),1,1))
    v = TP.validate_reachable_trace(h,f;subdivisions=16)
    event = TP.certify_crossing(v,scalar_observable;level=.53)
    @test event.status===:guaranteed_first_crossing
    @test event.existence && event.uniqueness
    @test event.time_interval[1]<=big(.53)<=event.time_interval[2]
    @test event.time_interval[1]>=.5
    @test TP.verify_certificate(event)
    noevent = TP.certify_crossing(v,scalar_observable;level=2.)
    @test noevent.status===:no_crossing
    @test noevent.time_interval===nothing
    @test !noevent.existence
    @test TP.verify_certificate(noevent)
    fall = TP.certify_crossing(v,TP.LinearTubeObservable([-1]);level=-.53,direction=:falling)
    @test fall.existence && fall.uniqueness
    @test TP.certify_crossing(v,UnspecifiedObservation();level=.5).status===:inconclusive
    @test_throws TP.VerificationError TP.certify_crossing(v,InvalidObservation();level=.5)
    @test_throws ArgumentError TP.certify_crossing(v,scalar_observable;level=.5,direction=:both)
    @test_throws DimensionMismatch TP.certify_crossing(v,scalar_observable;level=.5,component=2)
    maybe = TP.validate_reachable_trace(zerotrace(),
        field((t,x)->[interval(0.,2.)],(t,x)->fill(interval(0.),1,1));subdivisions=8)
    uncertain = TP.certify_crossing(maybe,scalar_observable;level=1.)
    @test uncertain.status===:possible
    @test !uncertain.existence && !uncertain.uniqueness
    @test TP.verify_certificate(uncertain)
    intervalevent = TP.certify_crossing(v,scalar_observable;level=(.51,.54))
    @test intervalevent.existence && intervalevent.uniqueness
    @test intervalevent.time_interval[1]<=.51<.54<=intervalevent.time_interval[2]
    parabola = TP.HermiteTrace([0.,1.],reshape([0.,0.],1,:),reshape([1.,-1.],1,:))
    pf = field((t,x)->[interval(1.)-interval(2.)*t],
        (t,x)->fill(interval(0.),1,1))
    grazing = TP.validate_reachable_trace(parabola,pf;subdivisions=32)
    touch = TP.certify_crossing(grazing,scalar_observable;level=.25)
    @test touch.status in (:inconclusive,:possible)
    @test !touch.existence && !touch.uniqueness
end

@testset "Finite-window multimodal peaks and declared overshoot" begin
    times = [0.,1.,2.,3.,4.]
    h = TP.HermiteTrace(times,reshape([0.,1.,0.,2.,0.],1,:),zeros(1,5))
    # Broad field encloses the exact reconstruction derivative everywhere.
    f = field((t,x)->[interval(-4.,4.)],(t,x)->fill(interval(0.),1,1))
    v = TP.validate_reachable_trace(h,f;subdivisions=16)
    @test v.status===:trusted
    peak = TP.certify_peak(v,scalar_observable;reference=(.25,.5))
    @test peak.status===:trusted
    @test inside(peak.peak,0.) # the admitted zero physical trajectory
    @test sup(peak.peak)>=2.
    @test inf(peak.overshoot)>=0
    @test !isempty(peak.possible_peak_times)
    @test occursin("not a proved steady state",peak.correlation_caveat)
    @test TP.verify_certificate(peak)
    @test TP.certify_peak(v,UnspecifiedObservation()).status===:refused
    point = TP.certify_peak(v,scalar_observable;window=(0.,0.),reference=1.)
    @test inf(point.peak)==sup(point.peak)==0
    @test inf(point.overshoot)==sup(point.overshoot)==0
    @test TP.verify_certificate(point)
    affine = TP.LinearTubeObservable([1 -2; -1 0];offset=[3,0],units=["K","V"])
    Y = TP.tube_observe(affine,interval(0.,1.),[interval(1.,2.),interval(-1.,1.)])
    @test inside(Y[1],2.) && inside(Y[1],7.)
    @test inside(Y[2],-2.) && inside(Y[2],-1.)
    @test affine.units==("K","V")

    equalpeaks = TP.HermiteTrace(times,reshape([0.,1.,0.,1.,0.],1,:),zeros(1,5))
    exact = TP.validate_reachable_trace(equalpeaks,TestPolynomialField(equalpeaks);
        subdivisions=64)
    @test exact.status===:trusted
    @test exact.assurance===:audited
    multimodal = TP.certify_peak(exact,scalar_observable;reference=.5)
    @test multimodal.assurance===:audited
    @test inside(multimodal.peak,1.)
    @test length(multimodal.possible_peak_times)==2
    @test any(a<=1<=b for (a,b) in multimodal.possible_peak_times)
    @test any(a<=3<=b for (a,b) in multimodal.possible_peak_times)
    @test !any(a<=2<=b for (a,b) in multimodal.possible_peak_times)
    @test inside(multimodal.overshoot,.5)
    @test TP.verify_certificate(multimodal)
end
