using Test, CircuitDynamics, PortEmbedCertificates, IntervalArithmetic
isdefined(@__MODULE__,:standard_circuit_fixtures) ||
    include(joinpath(@__DIR__,"../examples/standard_circuit_fixtures.jl"))

const MIP = PortEmbedCertificates
const MICD = CircuitDynamics

function mi_scattering()
    frequency=collect(range(0.,2.;length=257))
    truth=sample_rlc_scattering(frequency;R=1.,L=1.,C=1.,z0=1.)
    values=copy(truth.s)
    for k in eachindex(frequency)
        values[:,:,k].+=1e-10*cos(k)*[1. 0.;0. 1.]
    end
    fitted=vector_fit(Network(truth.frequency,values;z0=1.);
        poles=2,iterations=10,passivity=false)
    model=rational_scattering(fitted)
    assumptions=rlc_family_assumptions(model;R=(1.,1.),L=(1.,1.),C=(1.,1.),
        sigma=.1,provenance="synthetic exact RLC truth for matched IR binding tests")
    certificate=certify_scattering(
        ScatteringData(frequency,values;radius=2e-10,z0=1.),model,assumptions)
    @test certificate.status==:bounded
    certificate
end

function mi_probe(;terminal="output")
    device=constitutive_device("linear_current_memory",("p","n"),(y,p)->begin
        v,memory=y[1]-y[2],y[3]
        ((zero(v),zero(v),p.tau*memory),
            (zero(v),zero(v),memory-p.gain*v))
    end;states=(ConstitutiveQuantity("memory",:current,:ampere),),
        parameters=(;tau=.5,gain=.25))
    device_instance(device,"xprobe";terminals=[terminal,"0"],
        reservoir="synthetic-binding-probe")
end

function mi_reduction(fixture;probe=false,family=true)
    original=fixture.family.assembly
    source=UncertainPWL([0.,.25,6.],[0.,.75,.75];delay=(0.,.0625))
    elements=filter(element->!(element.name in ("vdrive","rsource")),
        original.base.elements)
    append!(elements,[
        NetlistElement("vdrive",:V,"source","0";dc=0.,waveform=source),
        NetlistElement("rsource",:R,"source","launch";value=1.),
        NetlistElement("tfeed",:T,"launch","0";control_positive="input",
            control_negative="0",value=1.,delay=.125),
    ])
    instances=copy(original.instances)
    probe && push!(instances,mi_probe())
    assembly=ModelAssembly(original.registry,Netlist(elements);instances)
    circuit=family ? CircuitModelFamily(assembly;
        parameter_bounds=fixture.family.parameter_bounds) : assembly
    matched_drive_reduction(circuit;line="tfeed",source="vdrive",
        delay_bounds=(.1,.15))
end

mi_assembly(circuit)=circuit isa CircuitModelFamily ? circuit.assembly : circuit
function mi_build(reduction,fixture;circuit=reduction.reduced,
        bounds=nothing,outputs=fixture.outputs,blocks=fixture.blocks)
    options=(;blocks,outputs,hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        provenance="synthetic matched-line generic-IR binding test",
        allow_unstable_blocks=true)
    bounds===nothing ? circuitdynamics_ir_network(circuit;options...) :
        circuitdynamics_ir_network(circuit;options...,parameter_bounds=bounds)
end
mi_sources(reduction,network)=Tuple(name==reduction.source_name ?
    reduction.delayed_source : error("unexpected test source $name")
    for name in network.source_names)
mi_guard(reduction,network)=MIP._require_matched_binding(
    reduction,network,mi_sources(reduction,network))

@testset "matched generic IR family binding" begin
    fixture=only(filter(f->f.name=="quintic_ringing",
        standard_circuit_fixtures(mi_scattering())))
    reduction=mi_reduction(fixture)
    @test verify_certificate(reduction)
    @test reduction.reduced isa CircuitModelFamily
    @test reduction.reduced.parameter_bounds==fixture.family.parameter_bounds
    @test reduction.original.parameter_bounds==reduction.reduced.parameter_bounds
    @test only(filter(e->e.name=="rsource",
        reduction.original.assembly.base.elements)).value==1.
    network=mi_build(reduction,fixture)
    @test verify_certificate(network)
    @test mi_guard(reduction,network)===nothing
    @test network.linear.embedding.output_units[1:2]==["V","A"]
    @test length(network.linear.zero_sources)==2
    @test all(name in [e.name for e in network.compiled.netlist.elements]
        for name in network.linear.zero_sources)
    @test only(network.devices).parameter_bounds.g==
        fixture.family.parameter_bounds.xload.g
    @test only(network.devices).parameter_bounds.c==
        fixture.family.parameter_bounds.xload.c
    println("matched IR record fields: ",propertynames(only(network.devices)))

    bounds=fixture.family.parameter_bounds.xload
    wrong_boxes=(
        (;xload=(;g=(bounds.g[1],bounds.g[1]),c=bounds.c)),
        (;xload=(;g=(0.,.0625),c=bounds.c)),
        (;xload=(;g=bounds.g,c=(bounds.c[1],bounds.c[1]))),
        (;xload=(;g=bounds.g,c=(.125,.5))),
        (;xload=(;g=bounds.g)),
        (;),
    )
    for wrong in wrong_boxes
        changed=mi_build(reduction,fixture;bounds=wrong)
        @test verify_certificate(changed)
        @test_throws VerificationError mi_guard(reduction,changed)
    end
    equivalent=(;xload=(;c=bounds.c,C=(.25,.25),g=bounds.g))
    @test mi_guard(reduction,mi_build(reduction,fixture;bounds=equivalent))===nothing

    original=only(reduction.reduced.assembly.instances)
    device=original.implementation
    changed_law=constitutive_device(device.name,device.terminals,(y,p)->begin
        v=y[1]-y[2]
        q=p.C*v
        i=p.g*v+p.c*v^3
        ((q,-q),(i,-i))
    end;parameters=device.parameters)
    changed_parameter=TerminalDevice(device.name,device.terminals,device.kernel;
        parameters=merge(device.parameters,(;g=.033203125)))
    for replacement in (changed_law,changed_parameter)
        instance=device_instance(replacement,original.name;
            terminals=original.terminals,reservoir=original.reservoir)
        assembly=ModelAssembly(reduction.reduced.assembly.registry,
            reduction.reduced.assembly.base;instances=[instance])
        changed=mi_build(reduction,fixture;circuit=assembly,bounds=(;xload=bounds))
        @test verify_certificate(changed)
        @test_throws VerificationError mi_guard(reduction,changed)
    end

    source=reduction.delayed_source
    overridden=UncertainPWL(source.times,source.values;
        delay=(0.,0.),nominal_delay=0.,prehistory=source.prehistory)
    @test_throws VerificationError MIP._require_matched_binding(
        reduction,network,(overridden,))
    @test_throws VerificationError MIP._require_matched_binding(reduction,network,())
    @test_throws VerificationError MIP._require_matched_binding(
        reduction,network,(source,source))

    for output in (CircuitVoltage("source"),CircuitCurrent("vdrive"),
            CircuitCurrent("rsource"))
        changed=mi_build(reduction,fixture;outputs=[output])
        @test_throws VerificationError mi_guard(reduction,changed)
    end
    upstream_block=ScatteringBlockBinding("xmeasured",only(fixture.blocks).certificate;
        ports=[("source","0"),("output","0")])
    @test_throws VerificationError mi_guard(
        reduction,mi_build(reduction,fixture;blocks=[upstream_block]))

    original_assembly=reduction.original.assembly
    extra=ModelAssembly(original_assembly.registry,original_assembly.base;
        instances=[original_assembly.instances;mi_probe(;terminal="source")])
    @test_throws VerificationError matched_drive_reduction(
        CircuitModelFamily(extra;parameter_bounds=reduction.original.parameter_bounds);
        line="tfeed",source="vdrive",delay_bounds=(.1,.15))
    reduced_assembly=reduction.reduced.assembly
    added=ModelAssembly(reduced_assembly.registry,reduced_assembly.base;
        instances=[reduced_assembly.instances;mi_probe(;terminal="source")])
    @test_throws VerificationError mi_guard(reduction,
        mi_build(reduction,fixture;circuit=added,bounds=(;xload=bounds)))

    mutated=deepcopy(network)
    push!(mutated.linear.zero_sources,"rload")
    @test_throws VerificationError mi_guard(reduction,mutated)
    mutated=deepcopy(network)
    mutated.channels.A[1,1]+=interval(.125)
    @test_throws VerificationError mi_guard(reduction,mutated)
    mutated=deepcopy(reduction)
    pop!(mutated.original.assembly.base.elements)
    @test !verify_certificate(mutated)
    @test_throws VerificationError mi_guard(mutated,network)
    @test mi_guard(reduction,network)===nothing

    point_reduction=mi_reduction(fixture;family=false)
    @test verify_certificate(point_reduction)
    @test mi_guard(point_reduction,mi_build(point_reduction,fixture))===nothing
    @test_throws VerificationError mi_guard(point_reduction,
        mi_build(point_reduction,fixture;bounds=(;xload=bounds)))

    with_probe=mi_reduction(fixture;probe=true)
    @test verify_certificate(with_probe)
    expected=with_probe.reduced.assembly
    reordered=ModelAssembly(expected.registry,expected.base;
        instances=reverse(expected.instances))
    outputs=[fixture.outputs;CircuitState("xprobe","memory")]
    changed=mi_build(with_probe,fixture;circuit=reordered,
        bounds=(;xload=bounds),outputs)
    @test getproperty.(changed.devices,:name)==("xprobe","xload")
    @test mi_guard(with_probe,changed)===nothing
    @test changed.linear.embedding.output_units[1:3]==["V","A","A"]
    added_box=(;xload=bounds,xprobe=(;gain=(.25,.375)))
    wider=mi_build(with_probe,fixture;bounds=added_box,outputs)
    @test verify_certificate(wider)
    @test_throws VerificationError mi_guard(with_probe,wider)
    point_defaults=(;xprobe=(;gain=(.25,.25),tau=(.5,.5)),
        xload=(;C=(.25,.25),c=bounds.c,g=bounds.g))
    @test mi_guard(with_probe,mi_build(with_probe,fixture;
        bounds=point_defaults,outputs))===nothing
end
