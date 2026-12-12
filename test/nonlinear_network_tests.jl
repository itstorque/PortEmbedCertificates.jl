using Test, CircuitDynamics, PortEmbedCertificates
const PEC = PortEmbedCertificates
isdefined(PEC,:NonlinearClosureModel) ||
    Base.include(PEC,joinpath(@__DIR__,"../src/nonlinear_closure.jl"))
isdefined(PEC,:HermiteTrace) ||
    Base.include(PEC,joinpath(@__DIR__,"../src/hermite.jl"))
isdefined(PEC,:CircuitNonlinearNetwork) ||
    Base.include(PEC,joinpath(@__DIR__,"../src/nonlinear_network.jl"))
const NLEXT = Base.get_extension(PEC,:PortEmbedCertificatesCircuitDynamicsExt)
isdefined(NLEXT,:_AuditedCubicKernel) ||
    Base.include(NLEXT,joinpath(@__DIR__,"../ext/nonlinear_network.jl"))

function synthetic_nonlinear_scattering(;noise=1e-8,fit=true)
    f = collect(range(0.,2.;length=501))
    measured = sample_rlc_scattering(f;R=1.,L=1.,C=1.,z0=1.)
    noisy = copy(measured.s)
    for k in eachindex(f)
        noisy[:,:,k] .+= noise*cos(k)*[1. 0.;0. 1.]
    end
    data = ScatteringData(f,noisy;radius=2noise,z0=1.)
    noisy_network = Network(measured.frequency,noisy;z0=1.)
    model = fit ? rational_scattering(vector_fit(noisy_network;poles=2,iterations=10,passivity=false)) :
        rlc_model(R=1.,L=1.,C=1.,z0=1.)
    priors = rlc_family_assumptions(model;R=(1.,1.),L=(1.,1.),C=(1.,1.),
        sigma=.1,uniform_sigma=.05,provenance="synthetic exact series-RL/shunt-C family")
    cert = certify_scattering(data,model,priors)
    @test cert.status==:bounded
    cert
end

include(joinpath(@__DIR__,"../examples/nonlinear_certified_embeddings.jl"))

@testset "synthetic physical RLC consistency and refusals" begin
    scattering = nonlinear_measured_rlc()
    source = ScalarWaveform([0.,.25,1.,1.25,2.],[0.,.3,.3,0.,0.])
    times = collect(range(0.,2.;length=65))
    laws = (
        PEC.AuditedCubicConductance(g1=.2,g3=5.,voltage_domain=(-.2,.2),
            g1_bounds=(.1999,.2001),g3_bounds=(4.999,5.001),
            provenance="synthetic cubic including a bounded parameter family"),
        PEC.AuditedShockleyDiode(saturation_current=.002,thermal_voltage=.08,
            voltage_domain=(-.2,.2),saturation_bounds=(.001999,.002001),
            provenance="synthetic charge-free isothermal Shockley family"),
    )
    retained = nothing
    for law in laws
        network = nonlinear_embedding_fixture(scattering,law)
        run = PEC.certify_circuitdynamics_nonlinear_network(network,times;sources=[source],
            tolerances=[.04,.04],tube_radius=.14,hermite_subdivisions=8,gain_cells=8)
        trace = run.certificate
        @test trace.status==:trusted
        @test trace.numerical.assurance==:audited
        @test trace.numerical.status==:trusted
        @test trace.closure.gains.centered
        @test trace.closure.forcing.history2==trace.closure.forcing.history_inf==0.
        @test trace.closure.forcing.discrepancy2>0
        @test verify_certificate(trace)
        check = nonlinear_hardware_consistency(run,source)
        @test check.queries==129
        @test check.worst_discrepancy<=check.radius
        @test all(isfinite,PEC.output_interval(trace,.9375))
        @test_throws UntrustedTimeError output_ball(trace,2.00001)
        @test_throws ArgumentError output_ball(trace,-.1)
        @test all(PEC._iv_exact_zero,network.channels.Dzn)
        @test !isempty(network.compiled.assembly.groups)
        @test all(value -> !isempty(value),values(network.hardware_regime))
        @test trace.evidence.incident_operating_regime.status==:external_lti_premise
        @test occursin("external premise",trace.reason)
        println(nameof(typeof(law))," physical reference: ",check.queries,
            " queries, discrepancy ",check.worst_discrepancy,", radius ",check.radius)
        retained = run
    end
    run = retained
    network,trace = run.certificate.network,run.certificate
    tampered = deepcopy(trace)
    tampered.native_states[1,end] += .01
    @test !verify_certificate(tampered)
    @test_throws VerificationError output_ball(tampered,1.)
    altered_field = deepcopy(trace)
    altered_field.numerical.field.channels.A[1,1] += PEC.interval(.1)
    @test !verify_certificate(altered_field)
    @test_throws VerificationError output_ball(altered_field,1.)
    tampered_network = deepcopy(network)
    group = first(tampered_network.compiled.assembly.groups)
    group.rows[1] = 0
    @test !verify_certificate(tampered_network)
    @test_throws VerificationError PEC.circuitdynamics_nonlinear_network_transient(
        tampered_network,times;sources=[source])
    bad_scattering = deepcopy(scattering)
    bad_scattering.data.s[1,1,1] += .1
    @test_throws VerificationError nonlinear_embedding_fixture(bad_scattering,first(laws))
    @test_throws ArgumentError PEC.circuitdynamics_nonlinear_network(
        NONLINEAR_EMBEDDING_NETLIST;blocks=network.linear.blocks,
        nonlinearities=network.nonlinearities,outputs=network.observables,
        hardware_regime=(;lti_power="",bias="zero",temperature="isothermal"),
        provenance="invalid missing LTI applicability evidence")
    @test_throws VerificationError PEC.circuitdynamics_nonlinear_network(
        replace(NONLINEAR_EMBEDDING_NETLIST,"Cload output 0 1\n"=>"");
        blocks=network.linear.blocks,nonlinearities=network.nonlinearities,
        outputs=network.observables,hardware_regime=network.hardware_regime,
        provenance="unsupported direct nonlinear algebraic loop",
        allow_unstable_blocks=true)
    inaccurate = PEC._native_nonlinear_trace(network,run.simulation.times,
        run.simulation.states,run.simulation.values,[source];tolerances=[0.,0.],
        tube_radius=.14,hermite_subdivisions=8,gain_cells=4)
    @test inaccurate.status==:inconclusive
    @test inaccurate.valid_until==0.
    @test_throws UntrustedTimeError output_ball(inaccurate,.5)
    budget = PEC._native_nonlinear_trace(network,run.simulation.times,
        run.simulation.states,run.simulation.values,[source];tolerances=[1.,1.],
        tube_radius=.14,hermite_subdivisions=2,gain_cells=4,
        numerical_options=(;tube_radius=0.,max_iterations=1))
    @test budget.status==:inconclusive
    @test budget.numerical.status in (:refused,:partial)
    large = PEC.certify_circuitdynamics_nonlinear_network(network,times;
        sources=[ScalarWaveform([0.,.25,1.,1.25,2.],[0.,10.,10.,0.,0.])],
        tolerances=[100.,100.],tube_radius=.14,hermite_subdivisions=4,gain_cells=4)
    @test large.certificate.status==:inconclusive
    @test_throws UntrustedTimeError output_ball(large.certificate,1.)
    jump = ScalarWaveform([0.,.25,2.],[0.,.3,0.],[.3,0.,0.])
    @test_throws ArgumentError PEC.circuitdynamics_nonlinear_network_transient(
        network,times;sources=[jump])
end

const NLCIRCUIT = """
Vdrive source 0 DC 0
Rsource source input 1
Lload blockout output 1
Cload output 0 1
Rload output 0 2
"""

function synthetic_nonlinear_network(cert,law)
    block = ScatteringBlockBinding("xfit",cert;ports=[("input","0"),("blockout","0")])
    binding = PEC.NonlinearConductanceBinding("xnl",law;terminals=["output","0"])
    PEC.circuitdynamics_nonlinear_network(NLCIRCUIT;blocks=[block],nonlinearities=[binding],
        outputs=[CircuitVoltage("output"),CircuitCurrent("lload")],
        hardware_regime=NONLINEAR_SYNTHETIC_HARDWARE_REGIME,
        provenance="synthetic nonlinear integration fixture",allow_unstable_blocks=true)
end

@testset "native nonlinear extraction and actual solve" begin
    cert = synthetic_nonlinear_scattering()
    law = PEC.AuditedCubicConductance(g1=.2,g3=.1,voltage_domain=(-1.,1.),
        provenance="audited synthetic monotone cubic")
    network = synthetic_nonlinear_network(cert,law)
    @test verify_certificate(network)
    @test all(PEC._iv_exact_zero,network.channels.Dzn)
    @test network.source_names==["vdrive"]
    t = collect(range(0.,.5;length=17))
    sources = [ScalarWaveform([0.,.5],[.2,.2])]
    sim = PEC.circuitdynamics_nonlinear_network_transient(network,t;sources)
    @test sim.backend==:CircuitDynamics
    @test size(sim.states,2)==length(t)
    @test sim.values[1,end]>0
    println("native endpoints: ",sim.values[:,end])
    run = PEC.certify_circuitdynamics_nonlinear_network(network,t;sources,
        tolerances=[.02,.02],hermite_subdivisions=4,gain_cells=4)
    trace = run.certificate
    println("physical nonlinear status: ",trace.status,"; ",trace.reason)
    trace.closure===nothing || println("closure: ",trace.closure.status," ",trace.closure.reason)
    @test trace.status==:trusted
    @test verify_certificate(trace)
    @test all(isfinite,output_ball(trace,.25).radius)
    blocks = [
        ScatteringBlockBinding("xfirst",cert;ports=[("input","0"),("middle","0")]),
        ScatteringBlockBinding("xsecond",cert;ports=[("middle","0"),("blockout","0")]),
    ]
    two = PEC.circuitdynamics_nonlinear_network(NLCIRCUIT;blocks,
        nonlinearities=network.nonlinearities,outputs=network.observables,
        hardware_regime=network.hardware_regime,
        provenance="two separately measured fitted blocks with nonlinear loading",
        allow_unstable_blocks=true)
    joint = PEC.certify_circuitdynamics_nonlinear_network(two,t;sources,
        tolerances=[.03,.03],hermite_subdivisions=4,gain_cells=4)
    @test joint.certificate.status==:trusted
    @test length(two.linear.blocks)==2
    @test verify_certificate(joint.certificate)
end

@testset "non-negligible nonlinearity and full nominal field" begin
    scattering = nonlinear_measured_rlc()
    law = AuditedCubicConductance(g1=.2,g3=50.,voltage_domain=(-.1,.1),
        provenance="strong cubic acceptance case; exact point parameters")
    network = nonlinear_embedding_fixture(scattering,law;incident_wave_limit=1.)
    source = ScalarWaveform([0.,.25,1.,1.25,2.],[0.,.5,.5,0.,0.])
    run = certify_circuitdynamics_nonlinear_network(network,
        collect(range(0.,2.;length=129));sources=[source],
        tolerances=[.04,.04],tube_radius=.03,hermite_subdivisions=16,gain_cells=8)
    @test run.certificate.status==:trusted
    @test verify_certificate(run.certificate)
    @test run.certificate.evidence.incident_operating_regime.status==:proved_incident_limit
    @test run.certificate.closure.values.ainf<=network.incident_wave_limit
    diagnostic = nonlinear_load_diagnostic(run,source)
    @test diagnostic.relative_current_departure>.8
    @test diagnostic.output_departure[1]>.001
    @test diagnostic.output_departure[1]>diagnostic.numerical_output_radius[1]
    @test diagnostic.numerical_defect_l2>0
    @test diagnostic.parameter_discrepancy_l2==0.
    field = run.certificate.numerical.field
    j = argmax(run.simulation.values[1,:])
    time = PEC.interval(run.simulation.times[j])
    state = PEC.interval.(run.simulation.states[:,j])
    c = field.channels
    u = PEC._nonlinear_source_values(field,time)
    z = c.Cz*state+c.Dzu*u
    full = c.A*state+c.Bu*u+c.Bn*[
        PEC.interval(law.g1)*only(z)+PEC.interval(law.g3)*only(z)^3]
    actual = PEC.hermite_field_value(field,time,state)
    @test PEC.inf.(actual)==PEC.inf.(full) && PEC.sup.(actual)==PEC.sup.(full)
    @test maximum(abs.(PEC.mid.(full-(c.A*state+c.Bu*u+c.Bn*[PEC.interval(law.g1)*only(z)]))))>1e-3
    nominal_peak = run.certificate.closure.forcing.ahat_inf
    physical_peak = run.certificate.closure.values.ainf
    @test physical_peak>nominal_peak
    limit = (nominal_peak+physical_peak)/2
    accepted = PEC._native_nonlinear_trace(network,run.simulation.times,
        run.simulation.states,run.simulation.values,[source];tolerances=[.04,.04],
        tube_radius=.03,hermite_subdivisions=16,gain_cells=8,
        incident_wave_limit=nextfloat(physical_peak))
    @test accepted.status==:trusted
    @test accepted.evidence.incident_operating_regime.declared_incident_wave_limit==nextfloat(physical_peak)
    @test verify_certificate(accepted)
    altered_options = merge(accepted.options,(;incident_wave_limit=limit))
    altered_values = map(name -> name===:options ? altered_options : getfield(accepted,name),
        fieldnames(typeof(accepted)))
    altered_limit = typeof(accepted)(altered_values...)
    @test !verify_certificate(altered_limit)
    @test_throws VerificationError output_ball(altered_limit,1.)
    rejected = PEC._native_nonlinear_trace(network,run.simulation.times,
        run.simulation.states,run.simulation.values,[source];tolerances=[.04,.04],
        tube_radius=.03,hermite_subdivisions=16,gain_cells=8,incident_wave_limit=limit)
    @test nominal_peak<limit<physical_peak
    @test rejected.status==:inconclusive
    @test rejected.evidence.incident_operating_regime.status==:incident_limit_exceeded
    @test occursin("incident-wave peak",rejected.reason)
    @test_throws UntrustedTimeError output_ball(rejected,1.)
    @test_throws ArgumentError PEC._native_nonlinear_trace(network,run.simulation.times,
        run.simulation.states,run.simulation.values,[source];tolerances=[.04,.04],
        incident_wave_limit=0.)
    println("strong cubic: tangent output departure=",diagnostic.output_departure,
        "; nonlinear/tangent current departure=",diagnostic.relative_current_departure,
        "; S budgets=",(diagnostic.scattering_gamma2,diagnostic.scattering_gamma21),
        "; numerical defect L2=",diagnostic.numerical_defect_l2,
        "; numerical P radius=",diagnostic.numerical_P_radius)
end
