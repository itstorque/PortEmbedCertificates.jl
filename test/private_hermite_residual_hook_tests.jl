using Test, LinearAlgebra, IntervalArithmetic, PortEmbedCertificates
const RH = PortEmbedCertificates

const TOY_RESIDUAL_CALLS = Ref(0)
struct ToyLinearResidualField <: RH.AbstractHermiteField end
RH.hermite_field_domain(::ToyLinearResidualField) = (interval(-4.,4.),)
RH.hermite_field_provenance(::ToyLinearResidualField) = "owned toy F(t,x)=x+2t-t^2"
RH.hermite_field_assurance(::ToyLinearResidualField) = :audited
RH.hermite_field_value(::ToyLinearResidualField,T,X) = [X[1]+interval(2.)*T-T^2]
RH.hermite_field_jacobian(::ToyLinearResidualField,T,X) = fill(interval(1.),1,1)
function RH._hermite_residual_enclosure(::ToyLinearResidualField,h,cell,a,b,H,D)
    TOY_RESIDUAL_CALLS[] += 1
    c = RH._hermite_power_coefficients(h,cell,1;subinterval=(a,b))
    d = RH._hermite_power_coefficients(h,cell,1;subinterval=(a,b),derivative=true)
    width = b-a
    forcing = (2a-a^2,2width-2a*width,-width^2)
    coefficient(p,k) = k<=length(p) ? p[k] : zero(Rational{BigInt})
    r = ntuple(k->coefficient(c,k)+coefficient(forcing,k)-coefficient(d,k),4)
    value = RH._hermite_interval(r[end])
    for k in length(r)-1:-1:1
        value = value*interval(0.,1.)+RH._hermite_interval(r[k])
    end
    return [value]
end

struct InvalidToyResidualField <: RH.AbstractHermiteField end
RH.hermite_field_domain(::InvalidToyResidualField) = (interval(-4.,4.),)
RH.hermite_field_provenance(::InvalidToyResidualField) = "invalid scalar residual"
RH.hermite_field_value(::InvalidToyResidualField,T,X) = [interval(0.)]
RH.hermite_field_jacobian(::InvalidToyResidualField,T,X) = fill(interval(0.),1,1)
RH._hermite_residual_enclosure(::InvalidToyResidualField,h,cell,a,b,H,D) = [0.]

sameinterval(x,y) = inf(x)==inf(y) && sup(x)==sup(y) &&
    isguaranteed(x)==isguaranteed(y)
polyvalue(p,s) = sum(p[k]*s^(k-1) for k in eachindex(p))

@testset "Residual default preserves exact whole-box semantics" begin
    h = RH.HermiteTrace([0.,.5,1.],reshape([0.,.25,1.],1,:),reshape([0.,1.,2.],1,:))
    field = RH.DeclaredHermiteField((T,X)->[X[1]+interval(2.)*T-T^2],
        (T,X)->fill(interval(1.),1,1);domain=[(-4.,4.)],
        provenance="explicit toy callback assumptions")
    for cell in 1:2
        left,right = RH._hermite_cell(h,cell)
        for (a,b) in ((left,right),(left,(left+right)/2),
                ((left+right)/2,right),(left,left))
            H = RH._hermite_range(h,cell,a,b,false)
            D = RH._hermite_range(h,cell,a,b,true)
            expected = RH._hermite_field_vector(field,RH._hermite_time_interval(a,b),H)-D
            actual = RH._hermite_residual_enclosure(field,h,cell,a,b,H,D)
            checked = RH._hermite_checked_residual(field,h,cell,a,b,H,D)
            @test all(sameinterval(x,y) for (x,y) in zip(actual,expected))
            @test all(sameinterval(x,y) for (x,y) in zip(checked,expected))
            defect = RH._hermite_defect_cell(h,field,RH.hermite_field_domain(field),cell,a,b)
            @test all(sameinterval(x,-y) for (x,y) in zip(defect.defect,expected))
        end
    end
    default = RH.validate_reachable_trace(h,field;subdivisions=8)
    @test default.status===:trusted
    @test default.assurance===:assumed
    @test any(inf(r)<sup(r) for c in default.cells for r in c.residual)
    @test RH.verify_certificate(default)
end

@testset "Exact rational Hermite power coefficients" begin
    h = RH.HermiteTrace([0.,1.],reshape([1.,0.],1,:),reshape([-2.,1.],1,:))
    @test RH._hermite_power_coefficients(h,1,1)==(1//1,-2//1,0//1,1//1)
    @test RH._hermite_power_coefficients(h,1,1;derivative=true)==(-2//1,0//1,3//1)
    for (a,b) in ((0//1,1//1),(1//7,5//7),(1//3,1//3))
        c = RH._hermite_power_coefficients(h,1,1;subinterval=(a,b))
        d = RH._hermite_power_coefficients(h,1,1;subinterval=(a,b),derivative=true)
        @test all(x->x isa Rational{BigInt},c)
        @test all(x->x isa Rational{BigInt},d)
        for s in (0//1,1//4,1//2,1//1)
            t = a+(b-a)*s
            @test polyvalue(c,s)==1-2t+t^3
            @test polyvalue(d,s)==-2+3t^2
        end
        @test a!=b || length(c)==length(d)==1
    end
    @test_throws BoundsError RH._hermite_power_coefficients(h,1,2)
    @test_throws ArgumentError RH._hermite_power_coefficients(h,1,1;subinterval=(-1//1,1//1))
end

@testset "Specialized residual drives old and signed validation plus replay" begin
    h = RH.HermiteTrace([0.,1.],reshape([0.,1.],1,:),reshape([0.,2.],1,:))
    field = ToyLinearResidualField()
    TOY_RESIDUAL_CALLS[] = 0
    defect = RH.hermite_defect(h,field;subdivisions=4)
    @test TOY_RESIDUAL_CALLS[]==4
    @test all(RH._iv_exact_zero(r) for c in defect.cells for r in c.defect)
    before = TOY_RESIDUAL_CALLS[]
    @test RH.verify_certificate(defect)
    @test TOY_RESIDUAL_CALLS[]>before
    old = RH.validate_hermite_trace(h,field;subdivisions=4)
    @test old.status===:trusted
    @test old.assurance===:audited
    @test all(c.defect_bound==c.radius_end==0 for c in old.cells)
    before = TOY_RESIDUAL_CALLS[]
    @test RH.verify_certificate(old)
    @test TOY_RESIDUAL_CALLS[]>before
    tube = RH.validate_reachable_trace(h,field;subdivisions=4)
    @test tube.status===:trusted
    @test tube.assurance===:audited
    @test all(RH._iv_exact_zero(r) for c in tube.cells for r in c.residual)
    @test maximum(sup(x)-inf(x) for x in RH.state_enclosure(tube,.5))<1e-10
    for t in (0.,.25,.5,.75,1.)
        x = only(RH.state_enclosure(tube,t))
        @test inf(x)<=big(t)^2<=sup(x)
    end
    before = TOY_RESIDUAL_CALLS[]
    @test RH.verify_certificate(tube)
    @test TOY_RESIDUAL_CALLS[]>before
    invalid = InvalidToyResidualField()
    @test_throws RH.VerificationError RH.hermite_defect(h,invalid)
    @test RH.validate_hermite_trace(h,invalid).status===:refused
    @test RH.validate_reachable_trace(h,invalid).status===:refused
end
