using Test, LinearAlgebra, IntervalArithmetic, CircuitDynamics, PortEmbedCertificates
const P = PortEmbedCertificates
const XIR = Base.get_extension(P,:PortEmbedCertificatesCircuitDynamicsExt)
if !isdefined(P,:CircuitIRNetwork)
    Base.include(P,joinpath(@__DIR__,"../src/native_ir_network.jl"))
end
if !isdefined(P,:waveform_enclosure)
    @eval P begin
        waveform_enclosure(s::ScalarWaveform,T) = _nonlinear_source_range(s,T)
        waveform_nominal(s::ScalarWaveform,t) = source_value(s,t)
        waveform_breakpoints(s::ScalarWaveform) = s.knots
    end
end
if !isdefined(XIR,:_ir_analyze)
    Base.include(XIR,joinpath(@__DIR__,"../ext/native_ir_network.jl"))
end

function ir_static_block()
    model = RationalScattering(zeros(0,0),zeros(0,1),zeros(1,0),zeros(1,1);z0=[1.])
    f = collect(range(0.,2.;length=41))
    data = ScatteringData(f,zeros(ComplexF64,1,1,length(f));radius=1e-5,z0=[1.])
    assumptions = ScatteringAssumptions(;sigma=1.,shifted_bound=1.,
        feedthrough_radius=1e-5,tail=ResidualTail(0.,1.,1.;starts_at=0.),
        shifted_residual=ShiftedResidualBound(.25,0.;provenance="synthetic exact static model"),
        provenance="synthetic passive static one-port family")
    certificate = certify_scattering(data,model,assumptions)
    @test certificate.status==:bounded
    ScatteringBlockBinding("xs",certificate;ports=[("a","0")])
end

const IRREGIME = (;lti_power="synthetic linear",bias="synthetic fixed",
    temperature="synthetic fixed")
struct DeclaredIRSource
    nominal::ScalarWaveform
end
P.waveform_enclosure(source::DeclaredIRSource,T) = P.waveform_enclosure(source.nominal,T)
P.waveform_nominal_enclosure(source::DeclaredIRSource,T) =
    P.waveform_nominal_enclosure(source.nominal,T)
P.waveform_nominal(source::DeclaredIRSource,t) = P.waveform_nominal(source.nominal,t)
P.waveform_breakpoints(source::DeclaredIRSource) = P.waveform_breakpoints(source.nominal)

function ir_fixture(device;netlist="Idrive 0 a 0\nRload a 0 1\n",kwargs...)
    instance = device_instance(device,"xdevice";terminals=["a","0"],reservoir="ir-test")
    assembly = ModelAssembly(ModelRegistry(),parse_netlist(netlist);instances=[instance])
    P.circuitdynamics_ir_network(assembly;blocks=[ir_static_block()],
        outputs=[CircuitVoltage("a"),CircuitCurrent("rload")],
        hardware_regime=IRREGIME,provenance="private native IR fixture",kwargs...)
end

function ir_electrothermal(;C=1.,tau=1.)
    constitutive_device("normalized_thermal",("p","n"),(y,p) -> begin
        v,z = y[1]-y[2],y[3]
        q = p.C*v
        current = p.g*v+p.alpha*v*z
        ((q,-q,p.tau*z),(current,-current,z-p.beta*v^2))
    end;states=("z",),parameters=(;C,tau,g=.25,alpha=.5,beta=.125))
end

@testset "general native affine-storage IR" begin
    device = ir_electrothermal()
    @test constitutive_device_ir(device)===device.kernel
    @test device.kernel isa ConstitutiveIR
    ir = constitutive_device_ir(device)
    analysis = XIR._ir_analyze(ir,device.parameters,
        map(x -> (x,x),device.parameters))
    @test analysis.E==[1. -1. 0.;-1. 1. 0.;0. 0. 1.]
    @test analysis.K==[.25 -.25 0.;-.25 .25 0.;0. 0. 1.]
    @test analysis.active==(1,2,3)
    @test length(analysis.residuals)==3
    network = ir_fixture(device)
    @test P.verify_certificate(network)
    @test network.residual_dimension==1
    @test network.source_names==["idrive"]
    @test length(network.devices)==1
    @test network.devices[1].ir===device.kernel
    @test size(network.state_map,1)==2
    source = ScalarWaveform([0.,1.],[.5,.5])
    field = P.native_ir_field(network,[source];disturbance=(interval(-.01,.01),))
    @test P.hermite_field_assurance(field)==:audited
    @test P._tube_digest(field)==P._tube_digest(deepcopy(field))
    @test_throws Base.CanonicalIndexError setindex!(field.network.channels.Bu,interval(1.),1,1)
    @test field.network.origin_snapshot==network.snapshot
    # Native independent coordinates are terminal storage voltage, then z.
    @test network.state_map[:,[findfirst(==("v:a"),network.compiled.unknown_names),
        findfirst(==("xdevice.z"),network.compiled.unknown_names)]]==Matrix{Float64}(I,2,2)
    point = interval.([.25,.125])
    value = P.hermite_field_value(field,interval(.2),point)
    @test inf(value[1]) <= .5-2.25*.25-.5*.25*.125 <= sup(value[1])
    @test inf(value[2]) <= .125*.25^2-.125 <= sup(value[2])
    jac = P.hermite_field_jacobian(field,interval(.2),point)
    expected = [-2.25-.5*.125 -.5*.25;2*.125*.25 -1.]
    @test all(inf(jac[i])<=expected[i]<=sup(jac[i]) for i in eachindex(jac))
    @test all(isguaranteed,value) && all(x -> decoration(x)==com,jac)
    obs = P.ir_observables(field,interval(.2),point)
    @test all(inf(v)<=.25<=sup(v) for v in obs)
    waves = P.ir_incident(field,interval(.2),point)
    # For z0=1, b=w and v=a+b, so a=v-w.
    @test inf(only(waves))<=.24<=sup(only(waves))
    @test inf(only(waves))<=.26<=sup(only(waves))
    dw = only(P.ir_incident_jacobian_w(field,interval(.2),point))
    @test inf(dw)<=-1<=sup(dw)
    simulation = P.circuitdynamics_ir_transient(network,collect(0.:.05:.3);
        sources=[source],solver_options=(;method=:trapezoidal))
    @test simulation.backend==:CircuitDynamics
    @test size(simulation.states)==(2,7)
    @test simulation.reconstruction isa HermiteTrace
    @test maximum(abs,simulation.states[:,1])<1e-12
    @test P.verify_certificate(network)
    @test maximum(abs,simulation.values[1,:]-simulation.states[1,:])<1e-12
    @test maximum(abs,simulation.values[2,:]-simulation.states[1,:])<1e-12
    delayed_source = UncertainPWL([0.,1.],[0.,.5];delay=(0.,.1),nominal_delay=.05)
    delayed_physical = P.native_ir_field(network,[delayed_source])
    delayed_nominal = P.native_ir_field(network,[delayed_source];physical=false)
    delayed_value = P.hermite_field_value(delayed_physical,interval(.04,.06),interval.([0.,0.]))
    delayed_center = P.hermite_field_value(delayed_nominal,interval(.04,.06),interval.([0.,0.]))
    @test inf(delayed_value[1])<=0<=sup(delayed_value[1])
    @test inf(delayed_value[1])<=.03<=sup(delayed_value[1])
    @test sup(delayed_center[1])<=.00500000000000001
    @test .05 in P.hermite_field_breakpoints(delayed_physical)
    delayed_simulation = P.circuitdynamics_ir_transient(network,[0.,.1,.2];
        sources=[delayed_source])
    @test .05 in delayed_simulation.times
    @test delayed_simulation.backend==:CircuitDynamics
    callback_field = P.native_ir_field(network,[t -> .5])
    @test P.hermite_field_assurance(callback_field)===:assumed
    declared_source = DeclaredIRSource(source)
    declared_physical = P.native_ir_field(network,[declared_source])
    declared_nominal = P.native_ir_field(network,[declared_source];physical=false)
    @test P.hermite_field_assurance(declared_physical)===:assumed
    @test P.hermite_field_assurance(declared_nominal)===:assumed
    @test all(isguaranteed,P.hermite_field_value(declared_physical,interval(.2),point))
    @test P.hermite_field_value(declared_physical,interval(.2),point)==
        P.hermite_field_value(declared_nominal,interval(.2),point)
    downward = ScalarWaveform([0.,1.,2.],[0.,1.,0.],[0.,0.,0.])
    downward_field = P.native_ir_field(network,[downward])
    source_box = P.hermite_field_value(downward_field,interval(.5,1.5),interval.([0.,0.]))
    @test sup(source_box[1])>=1.
    @test inf(source_box[1])<=0.
    # Parameter boxes are circuit data, not inferred from parameter specs.
    bounded = ir_fixture(device;parameter_bounds=(;xdevice=(;alpha=(.25,.75),beta=(.1,.2))))
    physical = P.native_ir_field(bounded,[source])
    nominal = P.native_ir_field(bounded,[source];physical=false)
    physical_value = P.hermite_field_value(physical,interval(.2),point)
    nominal_value = P.hermite_field_value(nominal,interval(.2),point)
    @test inf(physical_value[1])<=.5-2.25*.25-.75*.25*.125<=sup(physical_value[1])
    @test inf(physical_value[2])<=.2*.25^2-.125<=sup(physical_value[2])
    @test sup(physical_value[1])-inf(physical_value[1]) >
        sup(nominal_value[1])-inf(nominal_value[1])
    wide = [interval(.1,.3),interval(-.2,.4)]
    wide_value = P.hermite_field_value(physical,interval(.1,.4),wide)
    wide_jacobian = P.hermite_field_jacobian(physical,interval(.1,.4),wide)
    for v in (.1,.3), z in (-.2,.4), alpha in (.25,.75), beta in (.1,.2)
        exact = [.5-2.25*v-alpha*v*z,beta*v^2-z]
        derivative = [-2.25-alpha*z -alpha*v;2*beta*v -1.]
        @test all(inf(wide_value[i])<=exact[i]<=sup(wide_value[i]) for i in eachindex(exact))
        @test all(inf(wide_jacobian[i])<=derivative[i]<=sup(wide_jacobian[i])
            for i in eachindex(derivative))
    end

    @testset "guaranteed coupled dynamic descriptor coefficients" begin
        model = RationalScattering(reshape([-1.],1,1),reshape([.25],1,1),
            reshape([.125],1,1),zeros(1,1);z0=[2.])
        E,K,B,T,H,J = (ones(1,1),ones(1,1),ones(1,1),ones(1,1),ones(1,1),zeros(1,1))
        reduction = XIR._ir_coupled_descriptor(E,K,B,T,model,H,J;limits=(;))
        @test P.verify_certificate(reduction)
        @test all(isguaranteed,reduction.A)
        @test all(isguaranteed,reduction.B)
        @test all(x -> decoration(x)==com,reduction.A)
        @test inf(reduction.A[1,1])<=-1.5<=sup(reduction.A[1,1])
        @test inf(reduction.A[2,2])<=-1.03125<=sup(reduction.A[2,2])
        @test inf(reduction.A[1,2])<=big".25"/sqrt(big"2")<=sup(reduction.A[1,2])
        @test inf(reduction.A[2,1])<=big".25"/sqrt(big"2")<=sup(reduction.A[2,1])
        nonguaranteed = reshape([interval(1.)+1.],1,1)
        @test !isguaranteed(only(nonguaranteed))
        @test_throws VerificationError XIR._ir_coupled_descriptor(E,nonguaranteed,B,T,
            model,H,J;limits=(;))
    end
    family = CircuitModelFamily(ModelAssembly(ModelRegistry(),
        parse_netlist("Idrive 0 a 0\nRload a 0 1\n");
        instances=[device_instance(device,"xdevice";terminals=["a","0"],reservoir="ir-test")]);
        parameter_bounds=(;xdevice=(;alpha=(.25,.75),)))
    family_network = P.circuitdynamics_ir_network(family;blocks=[ir_static_block()],
        outputs=[CircuitVoltage("a")],hardware_regime=IRREGIME,provenance="explicit native family")
    @test P.verify_certificate(family_network)
    altered = deepcopy(network)
    altered.channels.A[1,1] += interval(1.)
    @test !P.verify_certificate(altered)
    @test_throws VerificationError P.native_ir_field(altered,field.sources)
    altered = deepcopy(network)
    altered.compiled.devices[end].cols[1]=0
    @test !P.verify_certificate(altered)
    altered = deepcopy(network)
    altered.devices[1].instance.terminals[1]="different"
    @test !P.verify_certificate(altered)
end

@testset "explicit storage and algebraic refusals" begin
    nonlinear = constitutive_device("nonlinear_q",("p","n"),(y,p) -> begin
        v = y[1]-y[2]
        ((v+v^3,-v-v^3),(v,-v))
    end)
    @test_throws VerificationError ir_fixture(nonlinear)
    @test_throws VerificationError ir_fixture(ir_electrothermal();
        parameter_bounds=(;xdevice=(;C=(.9,1.1),)))
    rational_q = constitutive_device("rational_q",("p","n"),(y,p) -> begin
        q = (y[1]-y[2])/3
        ((q,-q),(zero(q),zero(q)))
    end)
    @test_throws VerificationError ir_fixture(rational_q)
    algebraic = constitutive_device("algebraic",("p","n"),(y,p) -> begin
        v = y[1]-y[2]
        ((zero(v),zero(v)),(v^3,-v^3))
    end)
    @test_throws VerificationError ir_fixture(algebraic)
    singular = constitutive_device("singular",("p","n"),(y,p) ->
        ((zero(y[1]),zero(y[1]),zero(y[1])),
         (zero(y[1]),zero(y[1]),zero(y[1])));
        states=("floating",),linear=false)
    @test_throws VerificationError ir_fixture(singular)
    opaque = TerminalDevice("opaque",("p","n"),(y,p)->
        ((zero(y[1]),zero(y[1])),(y[1]-y[2],y[2]-y[1])))
    @test_throws ArgumentError ir_fixture(opaque)
    device = ir_electrothermal()
    instance = device_instance(device,"xdevice";terminals=["a","0"],reservoir="ir-test")
    assembly = ModelAssembly(ModelRegistry(),parse_netlist("Rload a 0 1\n");instances=[instance])
    @test_throws ArgumentError P.circuitdynamics_ir_network(assembly;blocks=[],
        outputs=[CircuitVoltage("a")],hardware_regime=IRREGIME,provenance="no evidence")
    hidden = constitutive_device("hidden_domain",("p","n"),(y,p) -> begin
        v = y[1]-y[2]
        sqrt(v+1)
        ((v,-v),(v,-v))
    end;linear=false)
    hidden_network = ir_fixture(hidden)
    hidden_field = P.native_ir_field(hidden_network,[ScalarWaveform([0.,1.],[0.,0.])])
    @test_throws VerificationError P.hermite_field_value(hidden_field,interval(0.,.1),
        [interval(-2.,-.5)])
end

@testset "active nonlinear dependencies and algebraic lifting" begin
    device = constitutive_device("internal_nonlinearity",("p","n"),(y,p) -> begin
        v,z = y[1]-y[2],y[3]
        i = p.g*v+p.alpha*tanh(z)
        ((zero(v),zero(v),z),(i,-i,z-v))
    end;states=("z",),parameters=(;g=.25,alpha=.5))
    network = ir_fixture(device)
    @test network.devices[1].analysis.active==(3,)
    @test all(P._iv_exact_zero,network.channels.Dzn[3,:])
    @test any(x -> !P._iv_exact_zero(x),network.channels.Dzn[1,:])
    field = P.native_ir_field(network,[ScalarWaveform([0.,1.],[.5,.5])])
    state = [interval(.125)]
    expected_v = (.5-.5*tanh(.125))/2.25
    derivative = only(P.hermite_field_value(field,interval(.2),state))
    @test inf(derivative)<=expected_v-.125<=sup(derivative)
    observable = first(P.ir_observables(field,interval(.2),state))
    @test inf(observable)<=expected_v<=sup(observable)
    jac = only(P.ir_incident_jacobian_w(field,interval(.2),state))
    @test inf(jac)<=BigInt(-1)//BigInt(9)<=sup(jac)
    @test P.verify_certificate(network)
    simulation = P.circuitdynamics_ir_transient(network,[0.,.05,.1];
        sources=[ScalarWaveform([0.,1.],[.5,.5])])
    @test size(simulation.states)==(1,3)
    @test simulation.values[1,1]≈.5/2.25 atol=1e-12
    lifted_domain = constitutive_device("lifted_unused_domain",("p","n"),(y,p) -> begin
        v,z = y[1]-y[2],y[3]
        sqrt(.21-v)
        i = .25*v+.5*tanh(z)
        ((zero(v),zero(v),z),(i,-i,z-v))
    end;states=("z",),linear=false)
    lifted_network = ir_fixture(lifted_domain)
    lifted_field = P.native_ir_field(lifted_network,[ScalarWaveform([0.,1.],[.5,.5])])
    # The unused sqrt is valid only after the actual nonlinear algebraic lift;
    # checking it on the zero-injection scaffold would incorrectly refuse.
    @test all(isguaranteed,P.hermite_field_value(lifted_field,interval(.2),state))
    @test_throws VerificationError P.hermite_field_value(lifted_field,interval(.2),
        [interval(-.125)])
    autonomous = ir_fixture(device;netlist="Rload a 0 1\n")
    autonomous_field = P.native_ir_field(autonomous,())
    @test all(P._iv_exact_zero,P.hermite_field_value(autonomous_field,interval(.2),[interval(0.)]))

    canonical = constitutive_conductance("canonical",(v,p)->p.g*v+p.a*v^3;
        parameters=(;g=.25,a=.125))
    canonical_network = ir_fixture(canonical;netlist="Idrive 0 a 0\nRload a 0 1\nCload a 0 1\n")
    @test P.verify_certificate(canonical_network)
    canonical_field = P.native_ir_field(canonical_network,[ScalarWaveform([0.,1.],[.5,.5])])
    value = only(P.hermite_field_value(canonical_field,interval(.2),[interval(.25)]))
    @test inf(value)<=.5-2.25*.25-.125*.25^3<=sup(value)
end

@testset "multiterminal nonreciprocal smooth coupling and phase" begin
    device = constitutive_device("active_coupling",("p","q","r"),(y,p) -> begin
        a,b,phase = y[1]-y[3],y[2]-y[3],y[4]
        ia = .25*a+.125*b+.5*tanh(b)*phase
        ib = -.5*a+.25*b+.125*sin(a+phase)
        ((a,b,-a-b,phase),(ia,ib,-ia-ib,-a+.5*phase))
    end;states=("phase",))
    instance = device_instance(device,"xdevice";terminals=["a","b","0"],reservoir="active-test")
    assembly = ModelAssembly(ModelRegistry(),
        parse_netlist("Idrive 0 a 0\nRa a 0 1\nRb b 0 1\n");instances=[instance])
    network = P.circuitdynamics_ir_network(assembly;blocks=[ir_static_block()],
        outputs=[CircuitVoltage("a"),CircuitVoltage("b")],hardware_regime=IRREGIME,
        provenance="private coupled nonreciprocal phase circuit")
    @test P.verify_certificate(network)
    @test size(network.state_map,1)==3
    source = ScalarWaveform([0.,1.],[.5,.5])
    field = P.native_ir_field(network,[source])
    a,b,phase = .125,.25,.375
    value = P.hermite_field_value(field,interval(.2),interval.([a,b,phase]))
    expected = [.5-2.25*a-.125*b-.5*tanh(b)*phase,
        .5*a-1.25*b-.125*sin(a+phase),a-.5*phase]
    @test all(inf(value[i])<=expected[i]<=sup(value[i]) for i in eachindex(value))
    jac = P.hermite_field_jacobian(field,interval(.2),interval.([a,b,phase]))
    expected_jac = [-2.25 -.125-.5*(1-tanh(b)^2)*phase -.5*tanh(b);
        .5-.125*cos(a+phase) -1.25 -.125*cos(a+phase);1. 0. -.5]
    @test all(inf(jac[i])-1e-15<=expected_jac[i]<=sup(jac[i])+1e-15 for i in eachindex(jac))
    simulation = P.circuitdynamics_ir_transient(network,[0.,.05,.1];sources=[source])
    @test simulation.backend==:CircuitDynamics
    @test size(simulation.states)==(3,3)
    @test P.verify_certificate(network)
end

@testset "native internal-state outputs retain original units" begin
    device = constitutive_device("current_state",("p","n"),(y,p) -> begin
        v,z = y[1]-y[2],y[3]
        i = .25*v+.5*tanh(z)
        ((zero(v),zero(v),z),(i,-i,z-v))
    end;states=(("thermal_current",:current),))
    instance = device_instance(device,"xdevice";terminals=["a","0"],reservoir="private-state")
    assembly = ModelAssembly(ModelRegistry(),
        parse_netlist("Idrive 0 a 0\nRload a 0 1\n");instances=[instance])
    network = P.circuitdynamics_ir_network(assembly;blocks=[ir_static_block()],
        outputs=[CircuitVoltage("a"),CircuitState("xdevice","thermal_current")],
        hardware_regime=IRREGIME,provenance="native current-state observable")
    @test network.linear.embedding.output_units[1:2]==["V","A"]
    @test network.linear.embedding.output_units[end]=="A"
    index = findfirst(==("xdevice.thermal_current"),network.compiled.unknown_names)
    @test network.compiled.unknown_units[index]===:ampere
    @test network.compiled.unknown_quantities[index]===:current
    source = ScalarWaveform([0.,1.],[.5,.5])
    simulation = P.circuitdynamics_ir_transient(network,[0.,.05,.1];sources=[source])
    @test simulation.values[2,:]==simulation.states[1,:]
    @test simulation.values[2,end]>0
    field = P.native_ir_field(network,[source])
    state_output = P.ir_observables(field,interval(.1),[interval(.125)])[2]
    @test inf(state_output)<=.125<=sup(state_output)
    @test P.verify_certificate(network)
    altered = deepcopy(network)
    altered.compiled.unknown_units[index]=:volt
    @test !P.verify_certificate(altered)
end
