if !isdefined(@__MODULE__,:ir_fixture)
    fixture_path = joinpath(@__DIR__,"native_ir_network_tests.jl")
    include_string(@__MODULE__,first(split(read(fixture_path,String),"@testset")),fixture_path)
end

function ir_charge_identity_fixture(;swapped=false,row_sign=1.,internal_mass=0.,
        extra=false,terminal_only=false,leakage=0.,constant=0.)
    device = if terminal_only
        constitutive_device("terminal_KCL_not_identity",("p","n"),(y,p)->begin
            v,x = y[1]-y[2],y[3]
            i = v-x-p.beta*x^3
            ((zero(v),zero(v),x),(i,-i,x))
        end;states=("charge",),parameters=(;beta=.5))
    elseif extra
        constitutive_device("additional_terminal_not_zero",("p","n","extra_p","extra_n"),(y,p)->begin
            v,x = y[1]-y[2],y[5]
            q = p.C0*x
            ((q,-q,zero(v),zero(v),zero(x)),
                (zero(v),zero(v),zero(v),zero(v),v+y[3]-y[4]-x-p.beta*x^3))
        end;states=("charge",),parameters=(;C0=.5,beta=.5))
    else
        constitutive_device("charge_identity",("p","n"),(y,p)->begin
            v,x = y[1]-y[2],y[3]
            q,i = p.C0*x,p.leakage*x^2
            ((q,-q,p.tau*x),(i,-i,p.s*(v-x-p.beta*x^3+p.offset)))
        end;states=("charge",),parameters=(;C0=.5,beta=.5,tau=internal_mass,s=row_sign,
            leakage,offset=constant))
    end
    node = extra ? "cap" : "a"
    terminals = extra ? ["cap","0","a","0"] : swapped ? ["0","a"] : ["a","0"]
    instance = device_instance(device,"xcharge";terminals,reservoir="private-identity-test")
    netlist = extra ? "Idrive 0 cap 0\nRlead a cap 1\nRload cap 0 3\n" :
        "Idrive 0 a 0\nRload a 0 3\n"
    assembly = ModelAssembly(ModelRegistry(),parse_netlist(netlist);instances=[instance])
    circuitdynamics_ir_network(assembly;blocks=[ir_static_block()],
        outputs=[CircuitVoltage(node),CircuitVoltage("0",node),
            CircuitState("xcharge","charge")],parameter_bounds=(;xcharge=(;beta=(.5,.5625))),
        hardware_regime=IRREGIME,provenance="private exact internal-row voltage identity")
end

@testset "output coefficient intersections preserve guaranteed evidence" begin
    coefficients = reshape([interval(-1.,1.)],1,1)
    XIR._ir_intersect_output!(coefficients,1,reshape([interval(0.)],1,1))
    @test P._iv_exact_zero(only(coefficients))
    @test isguaranteed(only(coefficients)) && decoration(only(coefficients))==com
    @test_throws VerificationError XIR._ir_intersect_output!(
        coefficients,1,reshape([interval(1.)],1,1))
    @test_throws VerificationError XIR._ir_intersect_output!(
        coefficients,1,reshape([interval(0.,1.,def)],1,1))
end

@testset "generic zero-storage internal-row voltage identities" begin
    for swapped in (false,true), row_sign in (-1.,1.)
        network = ir_charge_identity_fixture(;swapped,row_sign)
        @test verify_certificate(network)
        @test network.linear.embedding.output_units==["V","V","V","V","V","V"]
        @test all(P._iv_exact_zero,network.channels.Dyw[1:2,:])
        @test all(P._iv_exact_zero,network.channels.Dyu[1:2,:])
        @test all(P._iv_exact_zero,network.channels.Dzw[3:3,:])
        @test all(P._iv_exact_zero,network.channels.Dzn[3:3,:])
        source = ScalarWaveform([0.,1.],[.2,.2])
        field = native_ir_field(network,[source];disturbance=(interval(-.4,.4),))
        @test P._native_ir_deeply_immutable(field)
        for x in (0.,.125,.25), beta in (.5,.53125,.5625)
            observation = P.ir_observables(field,interval(.2),[interval(x)])
            expected = (swapped ? -1 : 1)*
                (Rational{BigInt}(x)+Rational{BigInt}(beta)*Rational{BigInt}(x)^3)
            @test inf(observation[1])<=expected<=sup(observation[1])
            @test inf(observation[2])<=-expected<=sup(observation[2])
            @test all(isguaranteed,observation) && all(v -> decoration(v)==com,observation)
        end
        sources = [ScalarWaveform([0.,.25,.5],[0.,.25,.25])]
        simulation = circuitdynamics_ir_transient(network,collect(0.:.025:.5);
            sources,solver_options=(;rtol=1e-10,atol=1e-12))
        voltage,charge = simulation.values[1,:],simulation.values[3,:]
        @test maximum(abs,voltage-(swapped ? -1 : 1)*(charge+.5charge.^3))<1e-9
        frozen = native_ir_field(network,sources)
        value = P.ir_observables(frozen,interval(.3),[interval(.2)])
        network.devices[1].analysis.K[3,3] += .125
        @test !verify_certificate(network)
        @test_throws VerificationError native_ir_field(network,sources)
        after = P.ir_observables(frozen,interval(.3),[interval(.2)])
        @test all(inf(value[i])==inf(after[i]) && sup(value[i])==sup(after[i])
            for i in eachindex(value))
    end
end

@testset "residual-channel offsets and affine constants are retained" begin
    first_network = ir_charge_identity_fixture(;leakage=.25,constant=.125)
    instance = only(first_network.devices).instance
    other = device_instance(instance.implementation,"xother";
        terminals=["b","0"],reservoir="private-identity-test")
    assembly = ModelAssembly(ModelRegistry(),
        parse_netlist("Idrive 0 a 0\nRload a 0 3\nIsecond 0 b 0\nRsecond b 0 3\n");
        instances=[instance,other])
    network = circuitdynamics_ir_network(assembly;blocks=[ir_static_block()],
        outputs=[CircuitVoltage("a"),CircuitVoltage("b"),CircuitVoltage("0","b")],
        parameter_bounds=(;xcharge=(;beta=(.5,.5625)),xother=(;beta=(.5,.5625))),
        hardware_regime=IRREGIME,provenance="private multiple internal-row identity offsets")
    @test verify_certificate(network)
    @test size(network.channels.Dyn)==(3,6)
    @test all(P._iv_exact_zero,network.channels.Dyw)
    @test all(P._iv_exact_zero,network.channels.Dyu)
    expected_dyn = [0. 0. -1. 0. 0. 0.;0. 0. 0. 0. 0. -1.;0. 0. 0. 0. 0. 1.]
    @test all(inf(network.channels.Dyn[i])==sup(network.channels.Dyn[i])==expected_dyn[i]
        for i in eachindex(expected_dyn))
    field = native_ir_field(network,ntuple(_ -> ScalarWaveform([0.,1.],[0.,0.]),2);
        disturbance=(interval(-.5,.5),))
    observed = P.ir_observables(field,interval(.2),interval.([.125,.25]))
    for beta in (.5,.5625)
        a = 1//8+Rational{BigInt}(beta)*(1//8)^3-1//8
        b = 1//4+Rational{BigInt}(beta)*(1//4)^3-1//8
        @test all(inf(observed[i])<=v<=sup(observed[i]) for (i,v) in enumerate((a,b,-b)))
    end
end

@testset "only standalone internal algebraic equations may refine" begin
    for options in ((;internal_mass=.25),(;terminal_only=true),(;row_sign=2.))
        network = ir_charge_identity_fixture(;options...)
        @test verify_certificate(network)
        original = XIR._ir_structural_channels(network.linear.embedding.reduction)
        nr = size(network.channels.Bn,2)
        expected = (;Cy=original.C[2:4,:],Dyu=original.D[2:4,1:1],
            Dyw=original.D[2:4,nr+2:nr+2],Dyn=original.D[2:4,2:nr+1])
        for name in keys(expected)
            a,b = getproperty(network.channels,name),getproperty(expected,name)
            @test all(inf(a[i])==inf(b[i]) && sup(a[i])==sup(b[i]) for i in eachindex(a))
        end
        if !haskey(options,:row_sign)
            @test any(x -> !P._iv_exact_zero(x),network.channels.Dyw[1,:])
        end
    end
    network = ir_charge_identity_fixture(;extra=true)
    @test verify_certificate(network)
    @test inf(network.channels.Dyw[1,1])<=-2//3<=sup(network.channels.Dyw[1,1])
    @test !P._iv_exact_zero(network.channels.Dyw[1,1])
    field = native_ir_field(network,[ScalarWaveform([0.,1.],[0.,0.])];
        disturbance=(interval(.125),))
    observation = P.ir_observables(field,interval(.2),[interval(.25)])
    for beta in (.5,.5625)
        expected = (1//4+Rational{BigInt}(beta)*(1//4)^3-1//8)/(3//2)
        @test inf(observation[1])<=expected<=sup(observation[1])
    end
end

isdefined(@__MODULE__,:_standard_fixture) ||
    include(joinpath(@__DIR__,"../examples/standard_circuit_fixtures.jl"))
charge_definition_path = joinpath(@__DIR__,"charge_coordinate_tests.jl")
include_string(@__MODULE__,first(split(read(charge_definition_path,String),"@testset")),
    charge_definition_path)

@testset "charge-coordinate physical voltage features on explicit 3t0 horizon" begin
    for (t0,Z) in ((1.,1.),(1e-9,50.))
        scattering = nonlinear_measured_rlc(;samples=4001,time_scale=t0,impedance_scale=Z)
        fixture = charge_coordinate_fixture(scattering;time_scale=t0,impedance_scale=Z)
        network = circuitdynamics_ir_network(fixture.family;blocks=fixture.blocks,
            outputs=fixture.outputs,hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
            provenance=fixture.description,allow_unstable_blocks=true)
        @test verify_certificate(network)
        @test all(P._iv_exact_zero,network.channels.Dyw[1,:])
        @test all(P._iv_exact_zero,network.channels.Dyu[1,:])
        @test network.linear.embedding.output_units[1:3]==["V","V","A"]
        times = filter(<=(3t0),fixture.times)
        result = certify_ir_transient(network,times;sources=fixture.sources,
            solver_options=fixture.solver_options,subdivisions=1,max_subdivisions=8)
        certificate = result.certificate
        println((;phase=:charge_voltage_identity,time_scale=t0,impedance_scale=Z,
            status=certificate.status,reason=certificate.reason))
        @test certificate.status===:trusted
        @test certificate.valid_until==3t0
        @test verify_certificate(certificate)
        observable = P._ir_observable(certificate,1)
        @test P.tube_observable_continuity(observable)
        @test !observable.linear_state
        @test observable.state_only
        crossing = certify_crossing(certificate;output=1,level=.4,direction=:rising)
        peak = certify_peak(certificate;output=1,reference=.8)
        @test crossing.feature.existence
        @test crossing.feature.status===:guaranteed_first_crossing
        @test crossing.feature.uniqueness
        @test peak.feature.status===:trusted
        @test verify_certificate(crossing)
        @test verify_certificate(peak)
        for beta in (.5,.5625)
            reference = cc_reference(fixture,times;beta)
            for j in unique(round.(Int,range(1,length(times);length=5)))
                bounds = waveform_bounds(certificate,times[j])
                @test all(bounds.lower.<=reference.values[:,j].<=bounds.upper)
            end
        end
        before = P.ir_observables(certificate.tube.field,interval(t0),
            fill(interval(.125),size(network.channels.A,1)))
        network.channels.Dyn[1,1] += interval(.125)
        @test !verify_certificate(network)
        @test !verify_certificate(certificate)
        @test_throws VerificationError waveform_bounds(certificate,t0)
        after = P.ir_observables(certificate.tube.field,interval(t0),
            fill(interval(.125),size(network.channels.A,1)))
        @test all(inf(before[i])==inf(after[i]) && sup(before[i])==sup(after[i])
            for i in eachindex(before))
        println((;phase=:charge_features,time_scale=t0,crossing=crossing.feature.status,
            crossing_window=crossing.feature.time_interval,unique=crossing.feature.uniqueness,
            peak=peak.feature.status,peak_interval=peak.feature.peak))
    end
end
