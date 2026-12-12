if !isdefined(@__MODULE__,:ir_fixture)
    fixture_path = joinpath(@__DIR__,"native_ir_network_tests.jl")
    include_string(@__MODULE__,first(split(read(fixture_path,String),"@testset")),fixture_path)
end

struct RangeOnlyNativeField{F} <: P.AbstractHermiteField
    field::F
end
P.hermite_field_value(f::RangeOnlyNativeField,T,X) = P.hermite_field_value(f.field,T,X)
P.hermite_field_jacobian(f::RangeOnlyNativeField,T,X) = P.hermite_field_jacobian(f.field,T,X)
P.hermite_field_domain(f::RangeOnlyNativeField) = P.hermite_field_domain(f.field)
P.hermite_field_provenance(f::RangeOnlyNativeField) = P.hermite_field_provenance(f.field)
P.hermite_field_assurance(f::RangeOnlyNativeField) = P.hermite_field_assurance(f.field)
P.hermite_field_breakpoints(f::RangeOnlyNativeField) = P.hermite_field_breakpoints(f.field)

function ir_residual_boxes(h,field,a,b;cell=1)
    a,b = Rational{BigInt}(a),Rational{BigInt}(b)
    H = P._hermite_range(h,cell,a,b,false)
    D = P._hermite_range(h,cell,a,b,true)
    residual = P._hermite_residual_enclosure(field,h,cell,a,b,H,D)
    old = P.hermite_field_value(field,P._hermite_time_interval(a,b),H)-D
    (;residual,old,H,D)
end
ir_width(x) = sup(x)-inf(x)

@testset "exact shared-time native affine defect" begin
    device = constitutive_device("linear_storage",("p","n"),(y,p) -> begin
        v = y[1]-y[2]
        ((v,-v),(zero(v),zero(v)))
    end)
    network = ir_fixture(device)
    source = ScalarWaveform([0.,1.],[1.,3.])
    field = native_ir_field(network,[source])
    h = HermiteTrace([0.,1.],reshape([0.,1.],1,2),ones(1,2))
    boxes = ir_residual_boxes(h,field,1//8,5//8)
    @test all(P._iv_exact_zero,boxes.residual)
    @test ir_width(only(boxes.old))>=2.
    full_affine = XIR._ir_affine_defect(h,1,BigInt(0)//1,BigInt(1)//1,
        network.channels.A,network.channels.Bu,[interval(0.)],
        (;alpha=[1.],slope=[2.],error=[interval(0.)]))
    @test all(P._iv_exact_zero,full_affine)
    for (a,b) in ((1//8,5//8),(1//3,2//3),(1//7,2//7),(1//2,1//2))
        local_box = ir_residual_boxes(h,field,a,b)
        @test all(v -> inf(v)<=0<=sup(v),local_box.residual)
        @test maximum(sup.(abs.(local_box.residual)))<1e-14
        @test all(isguaranteed,local_box.residual)
        @test all(v -> decoration(v)==com,local_box.residual)
    end
    trimmed = HermiteTrace([.125,.625],reshape([.125,.625],1,2),ones(1,2))
    evidence = hermite_defect(trimmed,field)
    @test all(P._iv_exact_zero,first(evidence.cells).defect)
    tube = validate_reachable_trace(trimmed,field;subdivisions=4,initial_box=[interval(.125)])
    @test tube.status===:trusted
    @test all(P._iv_exact_zero,first(tube.cells).residual)
    @test all(v -> inf(v)<=0<=sup(v),first(tube.cells).error_whole)
    old_tube = validate_reachable_trace(trimmed,RangeOnlyNativeField(field);
        subdivisions=4,initial_box=[interval(.125)])
    @test old_tube.status===:trusted
    @test ir_width(first(tube.cells).error_whole[1])<
        ir_width(first(old_tube.cells).error_whole[1])*1e-10
    @test verify_certificate(tube)
    discontinuous = ScalarWaveform([0.,.5,1.],[0.,2.,0.],[1.,0.,0.])
    jump_field = native_ir_field(network,[discontinuous])
    jump_box = ir_residual_boxes(h,jump_field,0,1)
    @test all(inf(x)==inf(y) && sup(x)==sup(y) for (x,y) in zip(jump_box.residual,jump_box.old))
    continuous = ScalarWaveform([0.,.5,1.],[1.,2.,2.])
    continuous_field = native_ir_field(network,[continuous])
    @test XIR._ir_source_affine(continuous_field,interval(.25,.75),BigInt(1)//4,BigInt(3)//4)!==nothing
    continuous_box = ir_residual_boxes(h,continuous_field,1//4,3//4)
    for t in range(BigInt(1)//4,BigInt(3)//4;length=33)
        exact = t<=1//2 ? zero(t) : 1-2t
        @test inf(only(continuous_box.residual))<=exact<=sup(only(continuous_box.residual))
    end
    assumed = native_ir_field(network,[DeclaredIRSource(source)])
    assumed_box = ir_residual_boxes(h,assumed,1//8,5//8)
    @test P.hermite_field_assurance(assumed)===:assumed
    @test all(inf(x)==inf(y) && sup(x)==sup(y) for (x,y) in zip(assumed_box.residual,assumed_box.old))
    before = ir_residual_boxes(h,field,1//8,5//8)
    network.channels.A[1,1] += interval(1.)
    @test !verify_certificate(network)
    after = ir_residual_boxes(h,field,1//8,5//8)
    @test all(inf(x)==inf(y) && sup(x)==sup(y) for (x,y) in zip(before.residual,after.residual))
end

@testset "closed-IR nonlinear local remainder" begin
    device = constitutive_device("cubic_storage",("p","n"),(y,p) -> begin
        v = y[1]-y[2]
        ((v,-v),(.25*v+.125*v^3,-.25*v-.125*v^3))
    end)
    network = ir_fixture(device)
    source = ScalarWaveform([0.,1.],[1.,3.25])
    field = native_ir_field(network,[source])
    h = HermiteTrace([0.,1.],reshape([0.,1.],1,2),ones(1,2))
    for (a,b) in ((1//8,7//8),(1//4,1//2),(1//3,2//3))
        boxes = ir_residual_boxes(h,field,a,b)
        @test ir_width(only(boxes.residual))<ir_width(only(boxes.old))*.4
        for t in range(a,b;length=33)
            exact = -t^3/8
            @test inf(only(boxes.residual))<=exact<=sup(only(boxes.residual))
        end
        @test all(isguaranteed,boxes.residual)
        @test all(v -> decoration(v)==com,boxes.residual)
    end
    # An unused graph node remains an obligation of the fully lifted box.
    hidden = constitutive_device("hidden_domain",("p","n"),(y,p) -> begin
        v = y[1]-y[2]
        sqrt(v+1)
        ((v,-v),(v,-v))
    end;linear=false)
    hidden_field = native_ir_field(ir_fixture(hidden),[source])
    invalid = HermiteTrace([0.,1.],reshape([0.,-2.],1,2),fill(-2.,1,2))
    @test_throws VerificationError ir_residual_boxes(invalid,hidden_field,0,1)
end

@testset "parameter, source-delay and residual forcing retained" begin
    device = ir_electrothermal()
    network = ir_fixture(device;parameter_bounds=(;xdevice=(;alpha=(.25,.75),beta=(.1,.2))))
    source = UncertainPWL([0.,1.],[1.,3.25];delay=(0.,.1),nominal_delay=.05)
    field = native_ir_field(network,[source];disturbance=(interval(-.01,.02),))
    h = HermiteTrace([0.,1.],[0. 1.;0. 1.],[1. 1.;0. 2.])
    boxes = ir_residual_boxes(h,field,1//4,3//4)
    @test ir_width(boxes.residual[1])<ir_width(boxes.old[1])*.7
    for t in range(BigInt(1)//4,BigInt(3)//4;length=33),
            alpha in (.25,.75),beta in (.1,.2),delay in (0.,.1),w in (-.01,.02)
        exact = [-Rational{BigInt}(2.25)*Rational{BigInt}(delay)-
            Rational{BigInt}(alpha)*t^3+2Rational{BigInt}(w),
            (Rational{BigInt}(beta)-1)*t^2-2t]
        @test all(inf(boxes.residual[i])<=exact[i]<=sup(boxes.residual[i]) for i in 1:2)
    end
    nominal = native_ir_field(network,[source];physical=false)
    nominal_box = ir_residual_boxes(h,nominal,1//4,3//4)
    @test ir_width(boxes.residual[1])>ir_width(nominal_box.residual[1])
    @test P.hermite_field_assurance(field)===:audited
    @test all(isguaranteed,boxes.residual)
    @test all(v -> decoration(v)==com,boxes.residual)
end
