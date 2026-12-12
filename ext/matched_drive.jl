_matched_assembly(circuit::CircuitDynamics.ModelAssembly)=circuit
_matched_assembly(circuit::CircuitDynamics.CircuitModelFamily)=circuit.assembly
_matched_rebuild(original::CircuitDynamics.ModelAssembly,assembly)=assembly
_matched_rebuild(original::CircuitDynamics.CircuitModelFamily,assembly)=
    CircuitDynamics.CircuitModelFamily(assembly;parameter_bounds=original.parameter_bounds)

function _matched_source(source,dc)
    p=PortEmbedCertificates
    source===nothing && return CircuitDynamics.UncertainPWL([0.,1.],[dc,dc])
    source isa CircuitDynamics.UncertainPWL && return source
    if source isa p.ScalarWaveform
        all(source.left[i]==source.right[i] for i in 2:length(source.knots)) ||
            throw(p.VerificationError("matched drive reduction requires finite-rise PWL edges, not interior jumps"))
        return CircuitDynamics.UncertainPWL(source.knots,source.right)
    end
    throw(p.VerificationError("matched drive reduction needs an owned PWL source definition"))
end

function PortEmbedCertificates.matched_drive_reduction(circuit::Union{
        CircuitDynamics.ModelAssembly,CircuitDynamics.CircuitModelFamily};
        line,source,waveform=nothing,delay_bounds=nothing)
    p=PortEmbedCertificates
    assembly=_matched_assembly(circuit)
    base=assembly.base
    base isa CircuitDynamics.Netlist && isempty(assembly.linear_blocks) ||
        throw(p.VerificationError("matched drive reduction requires a flat explicit circuit"))
    isempty(base.ports) ||
        throw(p.VerificationError("supply measured port bindings separately from the drive-line netlist"))
    lname,sname=p._network_token(line,"line"),p._network_token(source,"source")
    lines=filter(e->e.name==lname,base.elements)
    drives=filter(e->e.name==sname,base.elements)
    length(lines)==length(drives)==1 ||
        throw(ArgumentError("selected line and source must each exist exactly once"))
    cable,drive=only(lines),only(drives)
    cable.kind===:T && cable.negative=="0" && cable.control_negative=="0" &&
        drive.kind===:V && drive.negative=="0" ||
        throw(p.VerificationError("only a grounded lossless line driven by an independent voltage source is admitted"))
    z=p._delay_exact_float(cable.value,"line impedance";positive=true)
    nominal=p._delay_exact_float(cable.delay,"line delay";nonnegative=true)
    bounds=delay_bounds===nothing ? (nominal,nominal) : delay_bounds
    bounds isa Tuple && length(bounds)==2 || throw(ArgumentError("delay_bounds needs two endpoints"))
    lo,hi=(p._delay_exact_float(t,"line delay bound";nonnegative=true) for t in bounds)
    lo<=nominal<=hi || throw(ArgumentError("native line delay must belong to its declared interval"))
    upstream=(drive.positive,cable.positive)
    length(unique((upstream...,cable.control_positive,"0")))==4 ||
        throw(p.VerificationError("drive and line endpoints must be distinct"))
    resistors=filter(e->e.kind===:R && Set((e.positive,e.negative))==Set(upstream),
        base.elements)
    length(resistors)==1 ||
        throw(p.VerificationError("the source needs exactly one series matching resistor"))
    resistor=only(resistors)
    resistor.value==z ||
        throw(p.VerificationError("source resistance is not exactly the declared line impedance"))
    removed=Set((sname,lname,resistor.name))
    for element in base.elements
        element.name in removed && continue
        isempty(intersect(Set(CircuitDynamics._element_nodes(element)),Set(upstream))) ||
            throw(p.VerificationError("an additional upstream connection prevents exact matched-source elimination"))
        element.control_source in removed &&
            throw(p.VerificationError("a controlled source observes an eliminated upstream current"))
    end
    for instance in assembly.instances
        isempty(intersect(Set(instance.terminals),Set(upstream))) ||
            throw(p.VerificationError("a device touches the eliminated upstream boundary"))
    end
    original=_matched_source(waveform===nothing ? drive.waveform : waveform,drive.dc)
    iszero(original.prehistory) ||
        throw(p.VerificationError("nonzero drive prehistory requires explicit line-history evidence"))
    combined=p.interval(original.delay...)+p.interval(lo,hi)
    p._finite_interval(combined) || throw(p.VerificationError("combined source delay overflows"))
    delayed=CircuitDynamics.UncertainPWL(original.times,original.values;
        delay=(p.inf(combined),p.sup(combined)),
        nominal_delay=original.nominal_delay+nominal,prehistory=0.)
    elements=copy(base.elements)
    filter!(e->e.name!=lname,elements)
    index=only(findall(e->e.name==resistor.name,elements))
    elements[index]=CircuitDynamics.NetlistElement(resistor.name,:R,drive.positive,
        cable.control_positive;value=z)
    reduced_base=CircuitDynamics.Netlist(elements;title=base.title*" [matched drive]")
    reduced_assembly=CircuitDynamics.ModelAssembly(assembly.registry,reduced_base;
        instances=assembly.instances)
    reduced=_matched_rebuild(circuit,reduced_assembly)
    args=(deepcopy(circuit),reduced,original,delayed,sname,lname,resistor.name,
        (lo,hi),upstream)
    temporary=p.MatchedDriveReduction(args...,"")
    p.MatchedDriveReduction(args...,p._tube_digest(p._matched_payload(temporary)))
end

function PortEmbedCertificates._require_matched_drive(r::PortEmbedCertificates.MatchedDriveReduction)
    p=PortEmbedCertificates
    p._tube_digest(p._matched_payload(r))==r.snapshot ||
        throw(p.VerificationError("matched drive data or declared delay was mutated"))
    fresh=p.matched_drive_reduction(r.original;line=r.line_name,source=r.source_name,
        waveform=r.source,delay_bounds=r.delay_bounds)
    fresh.snapshot==r.snapshot ||
        throw(p.VerificationError("matched drive topology replay differs"))
    nothing
end

function PortEmbedCertificates.verify_certificate(r::PortEmbedCertificates.MatchedDriveReduction)
    try
        PortEmbedCertificates._require_matched_drive(r)
        true
    catch error
        error isa Union{PortEmbedCertificates.VerificationError,ArgumentError,
            DimensionMismatch,DomainError,BoundsError} || rethrow()
        false
    end
end

function _matched_element_data(e)
    (e.name,e.kind,e.positive,e.negative,e.value,e.dc,e.ac,
        e.control_positive,e.control_negative,e.control_source,e.coupled,e.delay)
end

function PortEmbedCertificates._require_matched_binding(
        reduction::PortEmbedCertificates.MatchedDriveReduction,network,sources)
    p=PortEmbedCertificates
    p._tube_digest(p._matched_payload(reduction))==reduction.snapshot ||
        throw(p.VerificationError("matched-drive data or declared family was mutated"))
    p._require_native_ir_network(network)
    expected=_matched_assembly(reduction.reduced)
    actual=[e for e in network.compiled.netlist.elements
        if !(e.name in network.linear.zero_sources)]
    p._tube_digest(Tuple(_matched_element_data(e) for e in actual))==
        p._tube_digest(Tuple(_matched_element_data(e) for e in expected.base.elements)) ||
        throw(p.VerificationError("native circuit is not the retained matched-drive reduction"))
    expected_instances=sort!(copy(expected.instances);by=i->i.name)
    actual_instances=sort!([record.instance for record in network.devices];by=i->i.name)
    p._tube_digest(Tuple(expected_instances))==p._tube_digest(Tuple(actual_instances)) ||
        throw(p.VerificationError("downstream constitutive devices differ from the matched-drive circuit"))
    declared=reduction.original isa CircuitDynamics.CircuitModelFamily ?
        reduction.original.parameter_bounds : (;)
    all(name->String(name) in [i.name for i in expected_instances],keys(declared)) ||
        throw(p.VerificationError("matched-drive family refers to an unknown downstream device"))
    canonical_boxes(name,bounds) = (String(name),Tuple(
        (String(key),Rational{BigInt}(bounds[key][1]),Rational{BigInt}(bounds[key][2]))
        for key in sort!(collect(keys(bounds));by=string)))
    expected_boxes=Tuple(canonical_boxes(instance.name,
        _constitutive_parameter_bounds(instance.implementation.parameters,
            get(declared,Symbol(instance.name),(;)))) for instance in expected_instances)
    actual_boxes=Tuple(canonical_boxes(record.name,record.parameter_bounds)
        for record in sort!(collect(network.devices);by=record->record.name))
    expected_boxes==actual_boxes ||
        throw(p.VerificationError("downstream proof parameter boxes differ from the retained matched-drive family"))
    for binding in network.linear.blocks, port in binding.ports
        isempty(intersect(Set(port),Set(reduction.forbidden_nodes))) ||
            throw(p.VerificationError("a measured block touches the eliminated drive boundary"))
    end
    for binding in network.linear.components
        isempty(intersect(Set(binding.terminals),Set(reduction.forbidden_nodes))) ||
            throw(p.VerificationError("a component touches the eliminated drive boundary"))
    end
    for observable in network.observables
        invalid=if observable isa p.CircuitVoltage
            observable.positive in reduction.forbidden_nodes ||
                observable.negative in reduction.forbidden_nodes
        elseif observable isa p.CircuitCurrent
            observable.element in (reduction.source_name,reduction.line_name,reduction.resistance_name)
        else
            false
        end
        invalid && throw(p.VerificationError("upstream observations are not equivalent after drive-line elimination"))
    end
    index=findfirst(==(reduction.source_name),network.source_names)
    length(sources)==length(network.source_names) && index!==nothing &&
        sources[index]===reduction.delayed_source ||
        throw(p.VerificationError("the retained matched-drive source was overridden"))
    nothing
end
