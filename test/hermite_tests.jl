using Test
using LinearAlgebra
using IntervalArithmetic
using PortEmbedCertificates

const HP = PortEmbedCertificates
isdefined(HP, :HermiteTrace) || Base.include(HP, joinpath(@__DIR__, "..", "src", "hermite.jl"))

hcontains(x, y) = inf(x) <= y <= sup(x)

@testset "Owned exact Hermite reconstruction" begin
    t = [0., .5, 1.]
    x = reshape([1., .125, 0.],1,:)
    d = reshape([-2., -1.25, 1.],1,:)
    h = HP.HermiteTrace(t,x,d)
    x[1] = -100.
    d[1] = 100.
    t[2] = .25
    @test h.times == (0.,.5,1.)
    @test h.states[1] == 1.
    owned = h.states
    owned[1] = 30.
    @test h.states[1] == 1.
    for z in [0.,.1,.25,.5,.75,.9,1.]
        q = Rational{BigInt}(z)
        @test hcontains(HP.hermite_value(h,z)[1],q^3-2q+1)
        @test hcontains(HP.hermite_derivative(h,z)[1],3q^2-2)
    end
    for cell in 1:2, z in range(h.times[cell],h.times[cell+1];length=31)
        q = Rational{BigInt}(z)
        @test hcontains(HP.hermite_range(h,cell)[1],q^3-2q+1)
        @test hcontains(HP.hermite_derivative_range(h,cell)[1],3q^2-2)
    end
    @test HP.hermite_value(h,.5) == HP.hermite_value(h,.5;side=:left)
    @test inf(HP.hermite_value(h,.5)[1]) == sup(HP.hermite_value(h,.5)[1]) == .125
    @test_throws ArgumentError HP.hermite_value(h,-.1)
    @test_throws ArgumentError HP.hermite_derivative(h,.5;side=:average)
    @test_throws ArgumentError HP.hermite_range(h,1;subinterval=(0.,1.))
    @test_throws ArgumentError HP.HermiteTrace([0.,0.],zeros(1,2),zeros(1,2))
    @test_throws ArgumentError HP.HermiteTrace([0.,1.],zeros(1,2),zeros(1,2);resets=(1.,))
    @test_throws ArgumentError HP.HermiteTrace([0.,1.],zeros(1,2),zeros(1,2);coordinates=:algebraic)
    @test_throws ArgumentError HP.HermiteTrace((0.,1//3),zeros(1,2),zeros(1,2))
end

@testset "Tiny cells, exact endpoint identities and sided rates" begin
    for (a,b) in ((1.,nextfloat(1.)),(0.,nextfloat(0.)))
        h = HP.HermiteTrace([a,b],reshape([a,b],1,:),ones(1,2))
        q = (Rational{BigInt}(a)+Rational{BigInt}(b))/2
        @test hcontains(HP.hermite_value(h,q)[1],q)
        @test inf(HP.hermite_derivative(h,q)[1]) == sup(HP.hermite_derivative(h,q)[1]) == 1.
        @test inf(HP.hermite_derivative_range(h,1)[1]) == sup(HP.hermite_derivative_range(h,1)[1]) == 1.
    end
    h = HP.HermiteTrace([1.,nextfloat(1.)],reshape([1e16,nextfloat(1e16)],1,:),
        reshape([1e16,-1e16],1,:))
    @test inf(HP.hermite_value(h,1.)[1]) == sup(HP.hermite_value(h,1.)[1]) == 1e16
    @test inf(HP.hermite_value(h,nextfloat(1.))[1]) ==
        sup(HP.hermite_value(h,nextfloat(1.))[1]) == nextfloat(1e16)
    @test inf(HP.hermite_derivative(h,1.)[1]) == sup(HP.hermite_derivative(h,1.)[1]) == 1e16
    @test inf(HP.hermite_derivative(h,nextfloat(1.))[1]) ==
        sup(HP.hermite_derivative(h,nextfloat(1.))[1]) == -1e16

    h = HP.HermiteTrace([0.,1.,2.],reshape([0.,1.,3.],1,:);
        left_rates=reshape([9.,1.,2.],1,:),right_rates=reshape([1.,2.,9.],1,:))
    @test hcontains(HP.hermite_value(h,1.;side=:left)[1],1.)
    @test hcontains(HP.hermite_value(h,1.;side=:right)[1],1.)
    @test inf(HP.hermite_derivative(h,1.;side=:left)[1]) == 1.
    @test inf(HP.hermite_derivative(h,1.;side=:right)[1]) == 2.
    @test inf(HP.hermite_derivative_range(h,1)[1]) == 1.
    @test inf(HP.hermite_derivative_range(h,2)[1]) == 2.
end

@testset "Continuous defects, not endpoint samples" begin
    h = HP.HermiteTrace([0.,1.],zeros(1,2),zeros(1,2))
    f = HP.DeclaredHermiteField((t,x)->[t*(interval(1.)-t)],(t,x)->fill(interval(0.),1,1);
        domain=[(-3.,3.)],provenance="assume exact polynomial field")
    coarse = HP.hermite_defect(h,f)
    fine = HP.hermite_defect(h,f;subdivisions=16)
    @test coarse.assurance == :assumed
    @test coarse isa HP.HermiteDefectEvidence
    @test HP.verify_certificate(coarse)
    @test HP.verify_certificate(fine)
    @test inf(coarse.cells[1].defect[1]) <= -.25
    @test all(iszero, [t*(1-t) for t in (0.,1.)])
    @test maximum(-inf(c.defect[1]) for c in fine.cells) <
        maximum(-inf(c.defect[1]) for c in coarse.cells)
    @test maximum(-inf(c.defect[1]) for c in fine.cells) >= .25
    refusal = HP.validate_hermite_trace(h,f;tube_radius=.01,subdivisions=16)
    @test refusal.status in (:partial,:refused)
    @test refusal.valid_until_exact < 1
    @test_throws HP.UntrustedTimeError HP.hermite_state_enclosure(refusal,1.)

    # Endpoint values are in-domain, but the center curve is not.
    overshoot = HP.HermiteTrace([0.,1.],zeros(1,2),reshape([4.,-4.],1,:))
    domain = HP.DeclaredHermiteField((t,x)->[interval(0.)],(t,x)->fill(interval(0.),1,1);
        domain=[(-.5,.5)],provenance="bounded nominal domain")
    @test hcontains(HP.hermite_value(overshoot,0.)[1],0.)
    @test hcontains(HP.hermite_value(overshoot,1.)[1],0.)
    @test HP.validate_hermite_trace(overshoot,domain).status == :refused
    @test_throws HP.VerificationError HP.hermite_defect(overshoot,domain)
end

@testset "Field-matched endpoint slopes still have interior defect" begin
    h = HP.HermiteTrace([0.,1.],ones(1,2),-ones(1,2))
    f = HP.DeclaredHermiteField((t,x)->[-x[1]],(t,x)->fill(interval(-1.),1,1);
        domain=[(-4.,4.)],provenance="exact scalar field F(x)=-x")
    for t in (0.,1.)
        endpoint_defect = HP.hermite_derivative(h,t)[1]+HP.hermite_value(h,t)[1]
        @test inf(endpoint_defect) == sup(endpoint_defect) == 0.
    end
    midpoint_defect = HP.hermite_derivative(h,.5)[1]+HP.hermite_value(h,.5)[1]
    @test inf(midpoint_defect) == sup(midpoint_defect) == 1.5
    cells = HP.hermite_defect(h,f).cells
    @test hcontains(cells[1].defect[1],1.5)
    @test HP.validate_hermite_trace(h,f;tube_radius=.1,lognorm_bound=-1.).status == :refused
    validated = HP.validate_hermite_trace(h,f;subdivisions=32,lognorm_bound=-1.)
    @test validated.status == :trusted
    @test validated.cells[end].radius_end >= 1-exp(-big(1.))
    @test HP.verify_certificate(validated)
end

@testset "Proof-field outputs require outward enclosures" begin
    h = HP.HermiteTrace([0.,1.],zeros(1,2),zeros(1,2))
    scalar = HP.DeclaredHermiteField((t,x)->[0.],(t,x)->zeros(1,1);
        domain=[(-1.,1.)],provenance="ordinary Float64 execution is not a bound")
    refused = HP.validate_hermite_trace(h,scalar)
    @test refused.status == :refused
    @test occursin("ordinary scalar",refused.reason)
    @test_throws HP.VerificationError HP.hermite_defect(h,scalar)
    trusted = HP.DeclaredHermiteField((t,x)->[0.],(t,x)->zeros(1,1);
        domain=[(-1.,1.)],provenance="explicit exact zero bound assumption",
        trusted_bounds=true)
    conditional = HP.validate_hermite_trace(h,trusted)
    @test conditional.status == :trusted
    @test conditional.assurance == :assumed
    @test HP.verify_certificate(conditional)
    nonguaranteed = HP.DeclaredHermiteField((t,x)->[x[1]*1.],(t,x)->fill(interval(1.),1,1);
        domain=[(-1.,1.)],provenance="implicit scalar conversion is not outward evidence")
    @test HP.validate_hermite_trace(h,nonguaranteed).status == :refused
    scalar_jacobian = HP.DeclaredHermiteField((t,x)->[interval(0.)],(t,x)->zeros(1,1);
        domain=[(-1.,1.)],provenance="Jacobian also requires enclosing arithmetic")
    @test HP.validate_hermite_trace(h,scalar_jacobian).status == :refused
    malformed = HP.DeclaredHermiteField((t,x)->[interval(0.),interval(0.)],
        (t,x)->fill(interval(0.),1,1);domain=[(-1.,1.)],provenance="bad shape")
    @test HP.validate_hermite_trace(h,malformed).status == :refused
    @test_throws DimensionMismatch HP.hermite_defect(h,malformed)
    nonfinite = HP.DeclaredHermiteField((t,x)->[interval(-Inf,Inf)],
        (t,x)->fill(interval(0.),1,1);domain=[(-1.,1.)],provenance="nonfinite bound")
    @test HP.validate_hermite_trace(h,nonfinite).status == :refused
end

@testset "Verified continuous numerical radii" begin
    h = HP.HermiteTrace([0.,1.],reshape([0.,1.],1,:),ones(1,2))
    f = HP.DeclaredHermiteField((t,x)->[interval(1.)],(t,x)->fill(interval(0.),1,1);
        domain=[(-2.,3.)],provenance="constant nominal field")
    v = HP.validate_hermite_trace(h,f)
    @test v.status == :trusted
    @test v.assurance == :assumed
    @test HP.hermite_numerical_radius(v,.375) == 0.
    @test hcontains(HP.hermite_state_enclosure(v,.375)[1],.375)
    @test HP.verify_certificate(v)
    @test_throws ArgumentError HP.validate_hermite_trace(h,f;metric_changes=(1.,))
    @test_throws ArgumentError HP.validate_hermite_trace(h,f;resets=(1.,))
    @test_throws ArgumentError HP.validate_hermite_trace(h,f;subdivisions=0)
    @test_throws HP.VerificationError HP.validate_hermite_trace(h,f;metric=fill(-1.,1,1))

    zero_center = HP.HermiteTrace([0.,1.],zeros(1,2),zeros(1,2))
    stable = HP.DeclaredHermiteField((t,x)->[interval(1.)-x[1]],(t,x)->fill(interval(-1.),1,1);
        domain=[(-3.,3.)],provenance="affine stable nominal field")
    v = HP.validate_hermite_trace(zero_center,stable;lognorm_bound=-1.)
    @test v.status == :trusted
    @test v.cells[1].lognorm_bound == -1.
    @test v.cells[1].radius_end >= -expm1(-big(1.))
    @test v.cells[1].radius_end < .633
    @test v.cells[1].radius_whole <= v.cells[1].tube_radius
    @test HP.verify_certificate(v)
    subdivided = HP.validate_hermite_trace(zero_center,stable;
        lognorm_bound=-1.,subdivisions=8)
    @test subdivided.status == :trusted
    @test length(subdivided.cells) == 8
    @test HP.verify_certificate(subdivided)
    @test hcontains(HP.hermite_state_enclosure(subdivided,.625)[1],-expm1(-big(.625)))

    # End radius fits a domain, but the initial uncertainty / whole-cell tube does not.
    tiny_domain = HP.DeclaredHermiteField((t,x)->[-interval(10.)*x[1]],(t,x)->fill(interval(-10.),1,1);
        domain=[(-.1,.1)],provenance="small-domain stable field")
    v = HP.validate_hermite_trace(zero_center,tiny_domain;initial_radius=.2)
    @test v.status == :refused
    @test !HP.verify_certificate(v)
end

@testset "Nonnormal P-metric witness" begin
    a = [-1. 20.;0. -2.]
    ai = interval.(a)
    f = HP.DeclaredHermiteField((t,x)->ai*x,(t,x)->ai;
        domain=[(-1.,1.),(-1.,1.)],provenance="nonnormal linear nominal field")
    h = HP.HermiteTrace([0.,10.],zeros(2,2),zeros(2,2))
    v = HP.validate_hermite_trace(h,f;metric=Diagonal([1.,400.]),
        initial_radius=.01,lognorm_bound=-.25)
    @test v.status == :trusted
    @test v.cells[1].lognorm_bound < 0
    @test v.cells[1].radius_end < v.initial_radius
    @test v.cells[1].radius_whole >= v.initial_radius
    @test HP.verify_certificate(v)
    automatic = HP.validate_hermite_trace(h,f;metric=Diagonal([1.,400.]),
        initial_radius=.01)
    @test automatic.status == :trusted
    @test automatic.cells[1].lognorm_bound < 0
    @test HP.verify_certificate(automatic)
    @test HP.validate_hermite_trace(h,f;initial_radius=.01,
        lognorm_bound=-.25).status == :refused
    @test hcontains(HP.hermite_state_enclosure(v,5.)[1],0.)
    @test_throws ArgumentError HP.validate_hermite_trace(h,f;metric=[1. 1.;0. 1.])
end
