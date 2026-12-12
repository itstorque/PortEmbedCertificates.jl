using CircuitDynamics
using PortEmbedCertificates

# Slow SI values keep the state equations readable; these are synthetic
# measurements of known RLC topologies, not inferred hardware priors.
function measured_filter(reference; endpoint=2.0, samples=2001)
    frequencies = collect(range(0.0,endpoint;length=samples))
    measured = sample_rlc_scattering(frequencies;R=1.,L=1.,C=1.,z0=reference)
    fit = vector_fit(measured;poles=2,iterations=10,passivity=false)
    model = rational_scattering(fit)
    priors = rlc_family_assumptions(model;
        R=(1.,1.),L=(1.,1.),C=(1.,1.),sigma=.1,uniform_sigma=.05,
        provenance="independently specified exact series-RL/shunt-C topology")
    data = ScatteringData(frequencies,measured.s;radius=1e-8,z0=reference)
    certificate = certify_scattering(data,model,priors)
    certificate.status==:bounded || error(certificate.reason)
    certificate
end

function report_network(label,network;times=collect(range(0.,2.;length=257)))
    run = certify_circuitdynamics_network_step(network,times;
        source_amplitudes=[.2],tolerances=fill(.02,length(network.observables)),
        bound_method=:uniform)
    trace = run.certificate
    trace.status==:trusted || error("$label: $(trace.status): $(trace.reason)")
    verify_certificate(trace) || error("$label: proof replay failed")
    box = output_ball(trace,last(times))
    println("\n",label)
    println("  native backend: ",run.simulation.backend,
        "; joint unknowns: ",size(network.embedding.reduction.inputs.E,1),
        "; dynamic rank: ",network.embedding.reduction.rank)
    for (name,center,radius,unit) in zip(box.labels,box.center,box.radius,box.units)
        println("  ",name," = ",center," +/- ",radius," ",unit)
    end
    run
end

function main()
    left = measured_filter(1.)
    right = measured_filter(2.;endpoint=2.5,samples=2001)
    circuit = """
    Vdrive source 0 DC 0
    Rsource source input 2
    Lseries blockout output 1
    Cload output 0 0.5
    Rload output 0 3
    Ebuffer buffered 0 output 0 2
    Rbuffer buffered 0 10
    """
    outputs = [CircuitVoltage("output"),CircuitCurrent("lseries")]
    single = ScatteringBlockBinding("xfilter",left;
        ports=[("input","0"),("blockout","0")])
    network = circuitdynamics_linear_network(circuit;blocks=[single],outputs,
        allow_unstable_blocks=true,provenance="synthetic measured filter in a larger RLC/buffer circuit")
    report_network("1. Measured S-block with RLC loading and a VCVS",network)

    laplacian = [1. -1.;-1. 1.]
    rc = LinearStampComponent("parallel_rc",.5laplacian,(1/3)*laplacian;
        terminals=["p","n"],provenance="declared exact stored linear charge/conductance law")
    custom_circuit = replace(circuit,"Cload output 0 0.5\n"=>"","Rload output 0 3\n"=>"")
    custom = circuitdynamics_linear_network(custom_circuit;blocks=[single],outputs,
        components=[LinearComponentBinding("xload",rc;terminals=["output","0"])],
        allow_unstable_blocks=true,provenance="same topology with an audited custom linear RC")
    report_network("2. Audited custom linear component",custom)

    transformer = circuitdynamics_linear_network(circuit*"""
        Eprimary blockout 0 secondary 0 2
        Fsecondary secondary 0 Eprimary -2
        Rsecondary secondary 0 10
        """;blocks=[single],outputs,allow_unstable_blocks=true,
        provenance="declared ideal two-to-one transformer with explicit secondary load")
    report_network("3. Ideal transformer using native controlled-source constraints",transformer)

    blocks = [
        ScatteringBlockBinding("xleft",left;ports=[("input","0"),("middle","0")]),
        ScatteringBlockBinding("xright",right;ports=[("middle","0"),("blockout","0")]),
    ]
    coupled = circuitdynamics_linear_network(circuit;blocks,outputs,
        allow_unstable_blocks=true,provenance="two separately measured fitted RLC blocks and shared native wiring")
    report_network("4. Two dynamic fitted blocks, different references and data grids",coupled)

    scalar = circuitdynamics_linear_network(circuit;blocks=[single],
        outputs=[CircuitVoltage("output")],allow_unstable_blocks=true,
        provenance="finite pulses through the full linear circuit")
    source = ScalarWaveform([0.,.5,1.,1.5,2.],
        [0.,.2,0.,-.1,0.],[.2,0.,-.1,0.,0.])
    pulse = certify_circuitdynamics_network_waveform(scalar,source,
        collect(range(0.,2.;length=257));tolerance=.02)
    pulse.certificate.status==:trusted || error(pulse.certificate.reason)
    verify_certificate(pulse.certificate) || error("pulse proof replay failed")
    println("\n5. Finite pulse train: ",pulse.certificate.status,
        "; trusted through ",pulse.certificate.valid_until," s")
end

main()
