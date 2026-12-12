using Test, LinearAlgebra, IntervalArithmetic, CircuitDynamics, PortEmbedCertificates
const PEC = PortEmbedCertificates
const IREXT = Base.get_extension(PEC,:PortEmbedCertificatesCircuitDynamicsExt)
include(joinpath(@__DIR__,"../examples/nonlinear_certified_embeddings.jl"))

@testset "single-source native constitutive IR" begin
    @test isdefined(CircuitDynamics,:constitutive_ir)
    devices = (
        constitutive_conductance("custom_quintic",
            (v,p) -> p.g*v+p.c*v^5;parameters=(;g=.2,c=80.)),
        constitutive_conductance("custom_saturation",
            (v,p) -> p.g*v+p.k*tanh(v/p.s);parameters=(;g=.2,k=.02,s=.08)),
    )
    laws = map(circuitdynamics_conductance,devices)
    for (device,law) in zip(devices,laws)
        automatic = NonlinearConductanceBinding("xload",device;
            terminals=["output","0"])
        @test automatic.law.ir===law.ir
        @test law.voltage_domain===nothing
        @test law.parameters==device.parameters
        @test all(b==(v,v) for (b,v) in zip(law.parameter_bounds,law.parameters))
        @test IREXT._conductance_native_law(law)==(device.kernel,law.parameters)
        @test IREXT._conductance_native_energy(law)==:unverified
        domain = interval(-.15,.15)
        sector = verified_scalar_sector((law,),(domain,))
        @test sector.kind==:computed_scalar
        @test all(isguaranteed,sector.slopes)
        @test PEC._nl_require_slope(sector)
        for v in range(-.15,.15;length=21)
            q,f = device.kernel([v,0.],device.parameters)
            @test all(iszero,q)
            @test f[1]==-f[2]
            @test f[1]==PEC._conductance_value(law,v)
            @test inf(PEC._conductance_value(law,interval(v)))<=f[1]<=
                sup(PEC._conductance_value(law,interval(v)))
            @test PEC._conductance_mismatch(law,interval(v))==interval(0.)
        end
        altered = PEC.NonlinearSlopeEvidence(sector.kind,sector.dimension,
            (interval(0.),),sector.laws,sector.domains,sector.radius,
            sector.provenance,sector.snapshot)
        @test_throws VerificationError PEC._nl_require_slope(altered)
    end
    bounded = circuitdynamics_conductance(first(devices);
        parameter_bounds=(;g=(.1999,.2001),c=(79.9,80.1)),
        voltage_domain=(-.2,.2),provenance="synthetic uncertain quintic from one IR")
    for v in range(-.2,.2;length=17)
        bound = PEC._conductance_mismatch(bounded,interval(v))
        derivative = PEC._conductance_slope(bounded,interval(v))
        @test isguaranteed(bound) && isguaranteed(derivative)
        for g in (.1999,.2001), c in (79.9,80.1)
            exact = (Rational{BigInt}(g)-Rational{BigInt}(.2))*Rational{BigInt}(v)+
                (Rational{BigInt}(c)-Rational{BigInt}(80.))*Rational{BigInt}(v)^5
            @test inf(bound)<=exact<=sup(bound)
            slope = Rational{BigInt}(g)+5*Rational{BigInt}(c)*Rational{BigInt}(v)^4
            @test inf(derivative)<=slope<=sup(derivative)
        end
    end
    @test_throws ArgumentError circuitdynamics_conductance(first(devices);
        parameter_bounds=(;unknown=(0.,1.)))
    @test_throws ArgumentError circuitdynamics_conductance(first(devices);
        parameter_bounds=(;g=(.3,.4)))
    @test_throws ArgumentError circuitdynamics_conductance(first(devices);
        parameter_bounds=(;c=(0.,Inf)))
    opaque = TerminalDevice("opaque",("p","n"),(y,p) -> begin
        v=y[1]-y[2]
        ((zero(v),zero(v)),(v,-v))
    end;linear=false)
    @test_throws ArgumentError circuitdynamics_conductance(opaque)
    pole = constitutive_conductance("pole",(v,p)->v/(p.a-v);
        parameters=(;a=.1))
    @test_throws VerificationError circuitdynamics_conductance(pole;
        voltage_domain=(-.2,.2))
    hidden = constitutive_conductance("hidden_domain",(v,p)->begin
        sqrt(v)
        v
    end)
    @test_throws VerificationError circuitdynamics_conductance(hidden;
        voltage_domain=(-.2,.2))
    for bad in ((v,p)->v>0 ? v : -v, (v,p)->Float64(v),
            (v,p)->abs(v))
        @test_throws ArgumentError constitutive_conductance("unsupported",bad)
    end

    scattering = nonlinear_measured_rlc(;samples=501)
    instance = device_instance(first(devices),"xload";terminals=["output","0"],
        reservoir="synthetic_ir_load")
    assembly = ModelAssembly(ModelRegistry(),
        parse_netlist(NONLINEAR_EMBEDDING_NETLIST);instances=[instance])
    assembly_options = (;
        blocks=[ScatteringBlockBinding("xmeasured",scattering;
            ports=[("input","0"),("blockout","0")])],
        outputs=[CircuitVoltage("output"),CircuitCurrent("lload")],
        hardware_regime=NONLINEAR_SYNTHETIC_HARDWARE_REGIME,
        provenance="automatically extracted native IR conductance",
        allow_unstable_blocks=true)
    extracted = circuitdynamics_nonlinear_network(assembly;assembly_options...)
    @test verify_certificate(extracted)
    @test only(extracted.nonlinearities).law.ir===
        constitutive_conductance_ir(only(assembly.instances).implementation)
    @test_throws ArgumentError circuitdynamics_nonlinear_network(assembly;
        nonlinearities=[],assembly_options...)
    source = ScalarWaveform([0.,.25,1.,1.25,2.],[0.,.3,.3,0.,0.])
    times = collect(range(0.,2.;length=65))
    for (i,law) in enumerate((laws...,bounded))
        network = i==1 ? extracted : nonlinear_embedding_fixture(scattering,law)
        @test verify_certificate(network)
        run = certify_circuitdynamics_nonlinear_network(network,times;sources=[source],
            tolerances=[.05,.05],tube_radius=.1,hermite_subdivisions=8,gain_cells=8)
        trace = run.certificate
        @test trace.status==:trusted
        @test trace.numerical.status==:trusted
        @test trace.numerical.assurance==:audited
        @test trace.closure.gains.slope.kind==:computed_scalar
        @test only(trace.evidence.constitutive_models).representation==
            :native_closed_constitutive_ir
        @test verify_certificate(trace)
        if law.voltage_domain===nothing
            @test isequal_interval(only(trace.closure.gains.slope.domains),
                only(trace.evidence.nominal_z)+interval(-.1,.1))
        end
        check = nonlinear_hardware_consistency(run,source;stride=4)
        @test check.worst_discrepancy<=check.radius
        @test check.queries==33
        println("Generic IR ",typeof(law.kernel),": radius ",trace.radii,
            ", physical-reference discrepancy ",check.worst_discrepancy)
        tampered = deepcopy(trace)
        changed = constitutive_conductance("changed",(v,p)->p.g*v+p.c*v^5;
            parameters=(;g=.2,c=81.))
        tampered.network.nonlinearities[1] = NonlinearConductanceBinding("xload",
            circuitdynamics_conductance(changed);terminals=["output","0"])
        @test !verify_certificate(tampered)
        @test_throws VerificationError output_ball(tampered,1.)
        if i==1
            refused = PEC._native_nonlinear_trace(network,run.simulation.times,
                run.simulation.states,run.simulation.values,[source];
                tolerances=[0.,0.],tube_radius=.1,hermite_subdivisions=8,gain_cells=8)
            @test refused.status==:inconclusive
            @test refused.valid_until==0.
            @test_throws UntrustedTimeError output_ball(refused,1.)
        end
    end
end
