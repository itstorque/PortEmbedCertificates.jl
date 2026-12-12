if !isdefined(@__MODULE__,:ir_fixture)
    fixture_path = joinpath(@__DIR__,"native_ir_network_tests.jl")
    include_string(@__MODULE__,first(split(read(fixture_path,String),"@testset")),fixture_path)
end

const IR_EVAL_SOURCE_CALLS = Ref(0)
const IR_EVAL_GRAPH_CALLS = Ref(0)

struct EvaluationCountedSource
    offset::Float64
    slope::Float64
end
function P.waveform_enclosure(source::EvaluationCountedSource,T)
    IR_EVAL_SOURCE_CALLS[] += 1
    interval(source.offset)+interval(source.slope)*T
end
P.waveform_nominal(source::EvaluationCountedSource,t) = source.offset+source.slope*t
P.waveform_nominal_enclosure(source::EvaluationCountedSource,T) = P.waveform_enclosure(source,T)
P.waveform_breakpoints(::EvaluationCountedSource) = ()

struct EvaluationNonguaranteedSource end
P.waveform_enclosure(::EvaluationNonguaranteedSource,T) = interval(0.)+1.
P.waveform_nominal_enclosure(source::EvaluationNonguaranteedSource,T) = P.waveform_enclosure(source,T)
P.waveform_nominal(::EvaluationNonguaranteedSource,t) = 1.
P.waveform_breakpoints(::EvaluationNonguaranteedSource) = ()

struct EvaluationCountedRecord{R}
    wrapped::R
end
function Base.getproperty(record::EvaluationCountedRecord,name::Symbol)
    name===:wrapped && return getfield(record,:wrapped)
    name===:ir && (IR_EVAL_GRAPH_CALLS[] += 1)
    getproperty(getfield(record,:wrapped),name)
end
Base.propertynames(record::EvaluationCountedRecord) = propertynames(getfield(record,:wrapped))

eval_same(a,b) = size(a)==size(b) && all(
    inf(a[i])==inf(b[i]) && sup(a[i])==sup(b[i]) &&
    isguaranteed(a[i])==isguaranteed(b[i]) && decoration(a[i])==decoration(b[i])
    for i in eachindex(a))

function eval_counted_field(network)
    original = native_ir_field(network,[EvaluationCountedSource(.5,.125)]).network
    model = P._NativeIRProofModel(original.channels,
        Tuple(EvaluationCountedRecord(record) for record in original.devices),
        original.source_names,original.residual_dimension,original.output_units,
        original.origin_snapshot,original.provenance)
    native_ir_field(model,[EvaluationCountedSource(.5,.125)];
        disturbance=ntuple(_ -> interval(-.01,.01),model.residual_dimension))
end

@testset "one owned lifting per paired incident evaluation" begin
    device = constitutive_device("evaluation_nonlinear",("p","n"),(y,p)->begin
        v,z = y[1]-y[2],y[3]
        i = p.g*v+p.alpha*tanh(z)
        ((zero(v),zero(v),z),(i,-i,z-v))
    end;states=("z",),parameters=(;g=.25,alpha=.5))
    network = ir_fixture(device)
    field = eval_counted_field(network)
    @test P.hermite_field_assurance(field)===:assumed
    @test P._native_ir_deeply_immutable(field)
    T,X = interval(.1,.2),[interval(.125,.25)]
    IR_EVAL_SOURCE_CALLS[] = IR_EVAL_GRAPH_CALLS[] = 0
    old_value = P.ir_incident(field,T,X)
    old_jacobian = P.ir_incident_jacobian_w(field,T,X)
    @test IR_EVAL_SOURCE_CALLS[]==2
    @test IR_EVAL_GRAPH_CALLS[]==4
    IR_EVAL_SOURCE_CALLS[] = IR_EVAL_GRAPH_CALLS[] = 0
    paired = P._ir_incident_evaluation(field,T,X)
    @test IR_EVAL_SOURCE_CALLS[]==1
    @test IR_EVAL_GRAPH_CALLS[]==2
    @test eval_same(paired.value,old_value)
    @test eval_same(paired.jacobian_w,old_jacobian)
    @test inf(only(paired.jacobian_w))<=-1//9<=sup(only(paired.jacobian_w))
    @test all(isguaranteed,paired.value) && all(isguaranteed,paired.jacobian_w)
    IR_EVAL_SOURCE_CALLS[] = IR_EVAL_GRAPH_CALLS[] = 0
    jacobian = P._ir_observable_state_jacobian(field,T,X)
    @test IR_EVAL_SOURCE_CALLS[]==1 && IR_EVAL_GRAPH_CALLS[]==2
    for z in (.125,.25)
        expected = -.5*(1-tanh(z)^2)/2.25
        @test all(inf(value)-1e-15<=expected<=sup(value)+1e-15 for value in jacobian)
    end
    original = deepcopy(X)
    X[1] = interval(.375,.5)
    changed = P._ir_incident_evaluation(field,T,X)
    @test !eval_same(paired.value,changed.value)
    @test eval_same(changed.value,P.ir_incident(field,T,X))
    @test eval_same(changed.jacobian_w,P.ir_incident_jacobian_w(field,T,X))
    later = P._ir_incident_evaluation(field,interval(.7,.8),original)
    @test !eval_same(paired.value,later.value)
    paired.value[1] = interval(999.)
    paired.jacobian_w[1] = interval(999.)
    @test eval_same(P._ir_incident_evaluation(field,T,original).value,old_value)
    snapshot_value = P._ir_incident_evaluation(field,T,X)
    network.channels.Daw[1] += interval(1.)
    @test !verify_certificate(network)
    @test eval_same(P._ir_incident_evaluation(field,T,X).value,snapshot_value.value)
    @test P.hermite_field_assurance(field)===:assumed
end

@testset "evaluation does not repair unguaranteed sources or inputs" begin
    network = ir_fixture(ir_electrothermal())
    for physical in (false,true)
        field = native_ir_field(network,[EvaluationNonguaranteedSource()];physical)
        @test P.hermite_field_assurance(field)===:assumed
        @test_throws VerificationError P._ir_incident_evaluation(field,interval(.2),
            interval.([.125,.25]))
        @test_throws VerificationError P._ir_observable_state_jacobian(field,interval(.2),
            interval.([.125,.25]))
    end
    field = native_ir_field(network,[ScalarWaveform([0.,1.],[0.,0.])])
    nonguaranteed = [interval(.125)+.1,interval(.25)]
    @test_throws ArgumentError P._ir_incident_evaluation(field,interval(.2),nonguaranteed)
    @test_throws ArgumentError P._ir_observable_state_jacobian(field,interval(.2),nonguaranteed)
end

@testset "all original graph value and derivative obligations remain" begin
    for operation in (sqrt,log)
        device = constitutive_device("unused_q_domain",("p","n"),(y,p)->begin
            v = y[1]-y[2]
            q = v+0*operation(v+1)
            ((q,-q),(v,-v))
        end)
        network = ir_fixture(device)
        field = native_ir_field(network,[ScalarWaveform([0.,1.],[0.,0.])])
        for evaluate in (P._ir_incident_evaluation,P._ir_observable_state_jacobian)
            @test_throws VerificationError evaluate(field,interval(.2),[interval(-2.)])
            if operation===sqrt
                @test all(isguaranteed,P.ir_incident(field,interval(.2),[interval(-1.)]))
                @test_throws VerificationError evaluate(field,interval(.2),[interval(-1.)])
            end
            result = evaluate(field,interval(.2),[interval(.125,.25)])
            @test result isa NamedTuple || all(isguaranteed,result)
        end
    end
    lifted = constitutive_device("full_lift_before_unused_checks",("p","n"),(y,p)->begin
        v,z = y[1]-y[2],y[3]
        sqrt(.21-v)
        i = .25*v+.5*tanh(z)
        ((zero(v),zero(v),z),(i,-i,z-v))
    end;states=("z",))
    field = native_ir_field(ir_fixture(lifted),[ScalarWaveform([0.,1.],[.5,.5])])
    @test all(isguaranteed,P._ir_incident_evaluation(field,interval(.2),
        [interval(.125)]).value)
    @test all(isguaranteed,P._ir_observable_state_jacobian(field,interval(.2),[interval(.125)]))
    @test_throws VerificationError P._ir_incident_evaluation(field,interval(.2),[interval(-.125)])
    @test_throws VerificationError P._ir_observable_state_jacobian(field,interval(.2),[interval(-.125)])
end

function eval_static_block(Z,m;t0=1.)
    model = RationalScattering(zeros(0,0),zeros(0,m),zeros(m,0),zeros(m,m);z0=fill(Z,m))
    frequency = collect(range(0.,2/t0;length=41))
    data = ScatteringData(frequency,zeros(ComplexF64,m,m,length(frequency));
        radius=1e-5,z0=fill(Z,m))
    assumptions = ScatteringAssumptions(;sigma=1/t0,shifted_bound=1.,
        feedthrough_radius=1e-5,tail=ResidualTail(0.,1.,1.;starts_at=0.),
        shifted_residual=ShiftedResidualBound(.25,0.;provenance="synthetic exact static evaluation"),
        provenance="private multiport evaluation fixture")
    certificate = certify_scattering(data,model,assumptions)
    @test certificate.status===:bounded
    ScatteringBlockBinding("xs",certificate;ports=[(name,"0") for name in ("a","b")[1:m]])
end

function eval_multiport_network(t0,Z)
    device = constitutive_device("nonlinear_multiport_evaluation",("a","b","g"),(y,p)->begin
        a,b,z = y[1]-y[3],y[2]-y[3],y[4]
        ia,ib = p.g*a+p.ka*z^3,p.g*b-p.kb*z^2
        ((zero(a),zero(a),zero(a),p.tau*z),(ia,ib,-ia-ib,z-.5a-.25b))
    end;states=("z",),parameters=(;g=.25/Z,ka=.125/Z,kb=.0625/Z,tau=t0))
    instance = device_instance(device,"xdevice";terminals=["a","b","0"],reservoir="private-evaluation")
    assembly = ModelAssembly(ModelRegistry(),
        parse_netlist("Ia 0 a 0\nIb 0 b 0\nRa a 0 $Z\nRb b 0 $Z\n");instances=[instance])
    circuitdynamics_ir_network(assembly;blocks=[eval_static_block(Z,2;t0)],
        outputs=[CircuitVoltage("a"),CircuitVoltage("b"),CircuitState("xdevice","z")],
        parameter_bounds=(;xdevice=(;ka=(.125/Z,.25/Z))),
        hardware_regime=IRREGIME,provenance="private physical-unit multiport evaluation")
end

@testset "multiport nonlinear analytic derivatives in normalized and SI units" begin
    for (t0,Z) in ((1.,1.),(1e-9,50.))
        network = eval_multiport_network(t0,Z)
        source = ScalarWaveform([0.,t0],[0.,.5/Z])
        field = native_ir_field(network,(source,source);
            disturbance=(interval(-.01,.02),interval(-.02,.01)))
        X,T = [interval(.125,.375)],interval(.1t0,.2t0)
        pair = P._ir_incident_evaluation(field,T,X)
        @test size(pair.value)==(2,) && size(pair.jacobian_w)==(2,2)
        @test eval_same(pair.value,P.ir_incident(field,T,X))
        @test eval_same(pair.jacobian_w,P.ir_incident_jacobian_w(field,T,X))
        jacobian = P._ir_observable_state_jacobian(field,T,X)
        @test size(jacobian)==(3,1)
        p = only(network.devices).parameters
        h = 2/Rational{BigInt}(Z)+Rational{BigInt}(p.g)
        for z in (1//8,1//4,3//8), ka in only(network.devices).parameter_bounds.ka
            expected = (-3Rational{BigInt}(ka)*z^2/h,2Rational{BigInt}(p.kb)*z/h,1//1)
            @test all(inf(jacobian[i,1])<=expected[i]<=sup(jacobian[i,1]) for i in 1:3)
        end
        for i in 1:2,j in 1:2
            exact = i==j ? 2/(Rational{BigInt}(Z)*h)-1 : 0//1
            @test inf(pair.jacobian_w[i,j])<=exact<=sup(pair.jacobian_w[i,j])
        end
        zero_source = P._ir_incident_evaluation(field,interval(0.),X)
        setprecision(BigFloat,256) do
            impedance,conductance = BigFloat(Z),BigFloat(h)
            for z in (1//8,3//8), ka in only(network.devices).parameter_bounds.ka
                za,k = BigFloat(z),BigFloat(ka)
                w = BigFloat(.01)
                diagonal = 2/(impedance*conductance)-1
                exact = (diagonal*w-k*za^3/(conductance*sqrt(impedance)),
                    diagonal*w+BigFloat(p.kb)*za^2/(conductance*sqrt(impedance)))
                @test all(inf(zero_source.value[i])<=exact[i]<=sup(zero_source.value[i]) for i in 1:2)
            end
        end
        @test all(isguaranteed,jacobian) && all(v -> decoration(v)==com,jacobian)
        @test P.hermite_field_assurance(field)===:audited
    end
end

@testset "charge voltage state Jacobian is the closed-law chain rule" begin
    device = constitutive_device("evaluation_charge",("p","n"),(y,p)->begin
        v,x = y[1]-y[2],y[3]
        q = p.C0*x
        ((q,-q,zero(x)),(zero(v),zero(v),v-x-p.beta*x^3))
    end;states=("charge",),parameters=(;C0=.5,beta=.5))
    instance = device_instance(device,"xcharge";terminals=["a","0"],reservoir="private-evaluation")
    assembly = ModelAssembly(ModelRegistry(),parse_netlist("Idrive 0 a 0\nRload a 0 3\n");
        instances=[instance])
    network = circuitdynamics_ir_network(assembly;blocks=[ir_static_block()],
        outputs=[CircuitVoltage("a"),CircuitVoltage("0","a"),CircuitState("xcharge","charge")],
        parameter_bounds=(;xcharge=(;beta=(.5,.5625))),hardware_regime=IRREGIME,
        provenance="private charge-coordinate derivative evaluation")
    field = native_ir_field(network,[ScalarWaveform([0.,1.],[0.,1.])];
        disturbance=(interval(-.1,.1),))
    jacobian = P._ir_observable_state_jacobian(field,interval(.1,.2),[interval(.125,.375)])
    for x in (1//8,1//4,3//8), beta in (1//2,9//16)
        derivative = 1+3beta*x^2
        @test inf(jacobian[1,1])<=derivative<=sup(jacobian[1,1])
        @test inf(jacobian[2,1])<=-derivative<=sup(jacobian[2,1])
        @test inf(jacobian[3,1])<=1<=sup(jacobian[3,1])
    end
    step,x = 1//1024,1//4
    for beta in (1//2,9//16)
        slope = ((x+step)+beta*(x+step)^3-(x-step)-beta*(x-step)^3)/(2step)
        @test inf(jacobian[1,1])<=slope<=sup(jacobian[1,1])
    end
end

function eval_microprofile(f;iterations=200,samples=5)
    f()
    f()
    results = map(1:samples) do _
        GC.gc()
        timed = @timed for _ in 1:iterations
            f()
        end
        (;seconds=timed.time/iterations,bytes=timed.bytes/iterations)
    end
    ordered = sort(results;by=r -> r.seconds)
    middle = ordered[cld(samples,2)]
    (;microseconds=1e6middle.seconds,bytes=middle.bytes)
end

evaluation_profile_network = eval_multiport_network(1.,1.)
evaluation_profile_source = ScalarWaveform([0.,1.],[0.,.5])
evaluation_profile_field = native_ir_field(evaluation_profile_network,
    (evaluation_profile_source,evaluation_profile_source);
    disturbance=(interval(-.01,.01),interval(-.01,.01)))
evaluation_profile_T,evaluation_profile_X = interval(.1,.2),[interval(.125,.375)]
evaluation_separate = eval_microprofile(() -> (
    P.ir_incident(evaluation_profile_field,evaluation_profile_T,evaluation_profile_X),
    P.ir_incident_jacobian_w(evaluation_profile_field,evaluation_profile_T,evaluation_profile_X)))
evaluation_combined = eval_microprofile(() -> P._ir_incident_evaluation(
    evaluation_profile_field,evaluation_profile_T,evaluation_profile_X))
println((;phase=:native_incident_call_scoped_reuse,separate=evaluation_separate,
    combined=evaluation_combined,time_ratio=evaluation_separate.microseconds/evaluation_combined.microseconds,
    allocation_ratio=evaluation_separate.bytes/evaluation_combined.bytes))
