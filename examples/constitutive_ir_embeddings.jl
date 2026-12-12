include("nonlinear_certified_embeddings.jl")

"""
Two previously unknown laws, defined once and executed by both CircuitDynamics
and the certificate's interval/derivative backend. Requires the CircuitDynamics
constitutive-proof-IR interface. These are synthetic mathematical-model tests,
not experimental calibration or device-validity evidence.
"""
function constitutive_ir_embeddings_main(;measurement_samples=4001)
    isdefined(CircuitDynamics,:constitutive_conductance) ||
        error("Use the CircuitDynamics constitutive-proof-IR branch for this example")
    devices = (
        CircuitDynamics.constitutive_conductance("custom_quintic",
            (v,p) -> p.g*v+p.c*v^5;parameters=(;g=.2,c=80.)),
        CircuitDynamics.constitutive_conductance("custom_saturation",
            (v,p) -> p.g*v+p.k*tanh(v/p.s);parameters=(;g=.2,k=.02,s=.08)),
    )
    laws = (
        circuitdynamics_conductance(devices[1];
            parameter_bounds=(;g=(.1999,.2001),c=(79.9,80.1)),
            provenance="synthetic quintic parameter family; same native law"),
        circuitdynamics_conductance(devices[2]),
    )
    scattering = nonlinear_measured_rlc(;samples=measurement_samples)
    source = ScalarWaveform([0.,.25,1.,1.25,2.],[0.,.3,.3,0.,0.])
    times = collect(range(0.,2.;length=129))
    cases = map(zip(("quintic","saturation"),devices,laws)) do (name,device,law)
        network = nonlinear_embedding_fixture(scattering,law)
        run = certify_circuitdynamics_nonlinear_network(network,times;
            sources=[source],tolerances=[.01,.01],tube_radius=.05,
            hermite_subdivisions=16,gain_cells=8)
        trace = run.certificate
        trace.status==:trusted || error("$name certificate: $(trace.reason)")
        verify_certificate(trace) || error("$name certificate replay failed")
        comparison = nonlinear_hardware_consistency(run,source;stride=4)
        println(name,": voltage radius ",trace.radii[1]," V; current radius ",
            trace.radii[2]," A; physical-reference discrepancy ",
            comparison.worst_discrepancy,"; derived voltage domain ",
            trace.closure.gains.slope.domains)
        (;name,device,law,run,comparison)
    end
    (;scattering,source,cases)
end

if abspath(PROGRAM_FILE)==@__FILE__
    constitutive_ir_embeddings_main()
end
