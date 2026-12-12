function _network_native_digest(c)
    p = PortEmbedCertificates
    buffer = IOBuffer()
    io = p._identity_io(buffer)
    p._delay_write(io,"CircuitDynamics compiled linear network v1")
    for value in (c.E,c.K,c.unknown_names,c.nodes,c.branches,c.storage,c.storage_names)
        p._delay_write(io,value)
    end
    for name in sort!(collect(keys(c.source_stamps)))
        p._delay_write(io,name)
        p._delay_write(io,c.source_stamps[name])
    end
    for element in c.netlist.elements
        p._delay_write(io,(element.name,element.kind,element.positive,element.negative,
            element.value,element.control_positive,element.control_negative,
            element.control_source,element.coupled,element.delay))
    end
    bytes2hex(p.sha256(take!(buffer)))
end

function _network_digest(network::PortEmbedCertificates.CircuitLinearNetwork)
    p = PortEmbedCertificates
    buffer = IOBuffer()
    io = p._identity_io(buffer)
    p._delay_write(io,"PortEmbedCertificates native linear network v1")
    for value in (_network_native_digest(network.compiled),
            _network_native_digest(network.environment),network.blocks,network.components,
            p.scattering_digest(network.scattering),
            p._multi_embedding_digest(network.embedding),network.observables,
            network.source_names,network.zero_sources,network.provenance)
        p._delay_write(io,value)
    end
    bytes2hex(p.sha256(take!(buffer)))
end

function _require_network_identity(network)
    p = PortEmbedCertificates
    _network_digest(network)==network.snapshot ||
        throw(p.VerificationError("native network, evidence, component laws or coordinate maps changed"))
    p._require_multi_identity(network.embedding,network.scattering)
    for binding in network.blocks
        p._network_block_digest(binding)==binding.snapshot ||
            throw(p.VerificationError("scattering block binding changed"))
        p._require_scattering_identity(binding.certificate)
    end
    isempty(network.compiled.assembly.groups) &&
        isempty(network.environment.assembly.groups) ||
        throw(p.VerificationError("runtime device terms are outside the linear certificate"))
    nothing
end

function _network_voltage_row(c,positive,negative)
    row = zeros(Rational{BigInt},length(c.unknown_names))
    for (node,sign) in ((positive,1),(negative,-1))
        node=="0" && continue
        index = findfirst(==("v:$node"),c.unknown_names)
        index === nothing && throw(ArgumentError("unknown observable/port node $node"))
        row[index] += sign
    end
    row
end

function _network_current_selector(c,name)
    index = findfirst(==("i:$name"),c.unknown_names)
    index === nothing && throw(ArgumentError("no primitive current coordinate for $name"))
    row = zeros(Rational{BigInt},length(c.unknown_names))
    row[index] = 1
    row
end

function _network_observables(c,observables,sources)
    p = PortEmbedCertificates
    h = zeros(p.Interval{Float64},length(observables),length(c.unknown_names))
    j = zeros(p.Interval{Float64},length(observables),length(sources))
    labels,units = String[],String[]
    for (row,observable) in enumerate(observables)
        push!(labels,observable.label)
        if observable isa p.CircuitVoltage
            h[row,:] = p._ivreal.(_network_voltage_row(c,observable.positive,observable.negative))
            push!(units,"V")
            continue
        end
        if observable isa p.CircuitState
            index=findfirst(==(observable.coordinate),c.unknown_names)
            index===nothing &&
                throw(ArgumentError("unknown environment state $(observable.coordinate)"))
            any(block->index in block.states,c.devices) ||
                throw(ArgumentError("CircuitState must select a declared component internal state"))
            h[row,index]=p.interval(1.)
            unit=c.unknown_units[index]
            push!(units,get(Dict(:volt=>"V",:ampere=>"A",:radian=>"rad"),unit,string(unit)))
            continue
        end
        name = observable.element
        index = findfirst(e -> e.name==name,c.netlist.elements)
        index === nothing && throw(ArgumentError("current observable $name is not a primitive element"))
        element = c.netlist.elements[index]
        kind = element.kind
        if kind in (:V,:L,:E,:H)
            h[row,:] = p._ivreal.(_network_current_selector(c,name))
        elseif kind==:R
            h[row,:] = p._ivreal.(_network_voltage_row(c,element.positive,element.negative))/
                p.interval(element.value)
        elseif kind==:G
            h[row,:] = p.interval(element.value)*
                p._ivreal.(_network_voltage_row(c,element.control_positive,element.control_negative))
        elseif kind==:F
            h[row,:] = p.interval(element.value)*
                p._ivreal.(_network_current_selector(c,element.control_source))
        elseif kind==:I
            source = findfirst(==(name),sources)
            source === nothing && throw(ArgumentError("current source $name is not an external drive"))
            j[row,source] = p.interval(1.)
        else
            throw(ArgumentError("current observable $name ($kind) needs an unsupported derivative or device-current map"))
        end
        push!(units,"A")
    end
    h,j,labels,units
end

function _network_observable_values(result,observable)
    p=PortEmbedCertificates
    if observable isa p.CircuitVoltage
        positive=observable.positive=="0" ? zeros(length(result.time)) :
            CircuitDynamics.node_voltage(result,observable.positive)
        negative=observable.negative=="0" ? zeros(length(result.time)) :
            CircuitDynamics.node_voltage(result,observable.negative)
        return positive-negative
    elseif observable isa p.CircuitState
        return CircuitDynamics.model_state(result,observable.coordinate)
    end
    CircuitDynamics.branch_current(result,observable.element)
end

"""
    circuitdynamics_linear_network(netlist; blocks, components=[],
        outputs, provenance, allow_unstable_blocks=false, descriptor_options=(;))

Build one actual CircuitDynamics circuit and a verified joint nominal/residual
descriptor for a larger linear environment. `netlist` is native netlist text
or a `CircuitDynamics.Netlist`; `blocks` are explicit `ScatteringBlockBinding`
objects and `components` are audited `LinearComponentBinding` objects.
`outputs` contains `CircuitVoltage` / supported `CircuitCurrent` observables.

All independent native V/I sources become input coordinates in sorted
`source_names` order. Their source laws are supplied explicitly when simulating;
netlist DC/AC/waveform defaults are not hidden drives. Supported primitive
stamps are re-evaluated with validated/exact scalar arithmetic, rather than
declaring rounded native conductances exact physical values. The joint
index-one elimination must succeed; no rank threshold, pseudoinverse,
parasitic regularization or unsupported source derivative is substituted.
Delayed, nonlinear and unregistered custom kernels are outside this API.
"""
function PortEmbedCertificates.circuitdynamics_linear_network(netlist;
        blocks,components=PortEmbedCertificates.LinearComponentBinding[],
        outputs,provenance,allow_unstable_blocks=false,descriptor_options=(;))
    p = PortEmbedCertificates
    base = netlist isa AbstractString ? CircuitDynamics.parse_netlist(netlist) : netlist
    base isa CircuitDynamics.Netlist || throw(ArgumentError("netlist must be text or a native Netlist"))
    all(b -> b isa p.ScatteringBlockBinding,blocks) ||
        throw(ArgumentError("blocks must contain explicit ScatteringBlockBindings"))
    all(c -> c isa p.LinearComponentBinding,components) ||
        throw(ArgumentError("custom components need LinearComponentBindings, not arbitrary kernels"))
    all(o -> o isa p.CircuitObservable,outputs) ||
        throw(ArgumentError("outputs must contain CircuitVoltage or CircuitCurrent observables"))
    bindings = p.ScatteringBlockBinding[deepcopy(b) for b in blocks]
    !isempty(bindings) || throw(ArgumentError("at least one scattering block binding is required"))
    custom = p.LinearComponentBinding[deepcopy(c) for c in components]
    observed = p.CircuitObservable[deepcopy(o) for o in outputs]
    !isempty(observed) || throw(ArgumentError("at least one circuit observable is required"))
    allow_unstable_blocks isa Bool || throw(ArgumentError("allow_unstable_blocks must be Boolean"))
    descriptor_options isa NamedTuple || throw(ArgumentError("descriptor_options must be a named tuple"))
    text = p._delay_provenance(provenance,"network provenance")
    primitive_names = [e.name for e in base.elements]
    names = [primitive_names;[b.name for b in bindings];[_linear_component_native_name(c) for c in custom]]
    length(unique(names))==length(names) ||
        throw(ArgumentError("primitive and instance names must be distinct"))
    all(e -> e.kind in (:R,:L,:C,:V,:I,:E,:F,:G,:H),base.elements) ||
        throw(ArgumentError("only audited R/L/C/V/I/E/F/G/H primitives are supported; K/T/nonlinear elements refuse"))
    any(startswith("i__pec_"),primitive_names) &&
        throw(ArgumentError("the i__pec_ source prefix is reserved for zero port probes"))
    for b in bindings
        p._network_block_digest(b)==b.snapshot ||
            throw(p.VerificationError("scattering block binding changed before construction"))
    end
    evidence = length(bindings)==1 ? deepcopy(only(bindings).certificate) :
        p.compose_scattering([b.certificate for b in bindings];labels=[b.name for b in bindings])
    p._require_scattering_identity(evidence)
    sources = sort!([e.name for e in base.elements if e.kind in (:V,:I)])
    zero_sources = String[]
    elements = copy(base.elements)
    for binding in bindings, (positive,negative) in binding.ports
        name = "i__pec_port$(length(zero_sources)+1)"
        push!(elements,CircuitDynamics.NetlistElement(name,:I,positive,negative;dc=0.))
        push!(zero_sources,name)
    end
    augmented = CircuitDynamics.Netlist(elements;ports=base.ports,title=base.title)
    instances = CircuitDynamics.ModelInstance[_linear_component_instance(c) for c in custom]
    environment = CircuitDynamics.compile_nonlinear(CircuitDynamics.ModelAssembly(
        CircuitDynamics.ModelRegistry(),augmented;instances))
    isempty(environment.assembly.groups) && isempty(environment.linear_blocks) ||
        throw(p.VerificationError("environment has runtime or frequency-only device terms"))
    stamps = _verified_environment_stamps(environment,augmented,custom)
    b = isempty(sources) ? zeros(p.Interval{Float64},length(environment.unknown_names),0) :
        hcat((stamps.source_stamps[name] for name in sources)...)
    ports = [pair for binding in bindings for pair in binding.ports]
    t = reduce(vcat,(reshape(_network_voltage_row(environment,port...),1,:) for port in ports))
    h,j,output_labels,output_units = _network_observables(environment,observed,sources)
    reduction = p._coupled_network_descriptor(stamps.E,stamps.K,b,t,evidence.model,h,j;
        limits=descriptor_options)
    source_kinds = Dict(e.name=>e.kind for e in base.elements if e.kind in (:V,:I))
    source_units = [source_kinds[name]==:V ? "V" : "A" for name in sources]
    embedding = p._descriptor_embedding(evidence.model,reduction,sources,source_units,
        output_labels,output_units,text)
    for binding in bindings
        push!(instances,CircuitDynamics.state_space_instance(binding.name,
            _multiport_block(binding.certificate.model);ports=collect(binding.ports),
            allow_unstable=allow_unstable_blocks))
    end
    compiled = CircuitDynamics.compile_nonlinear(CircuitDynamics.ModelAssembly(
        CircuitDynamics.ModelRegistry(),augmented;instances))
    isempty(compiled.assembly.groups) && isempty(compiled.linear_blocks) ||
        throw(p.VerificationError("nominal circuit has runtime or frequency-only device terms"))
    args = (compiled,environment,bindings,custom,evidence,embedding,observed,
        sources,zero_sources,text)
    provisional = p.CircuitLinearNetwork(args...,"")
    p.CircuitLinearNetwork(args...,_network_digest(provisional))
end

function _network_samples(network,times,laws,corners,solver_options)
    p = PortEmbedCertificates
    _require_network_identity(network)
    t = [p._delay_exact_float(x,"sample time";nonnegative=true) for x in times]
    length(t)>=2 && first(t)==0 && all(>(0),diff(t)) ||
        throw(ArgumentError("times must increase strictly from zero"))
    solver_options isa NamedTuple || throw(ArgumentError("solver_options must be a named tuple"))
    isempty(intersect(keys(solver_options),(:initial,:waveforms,:breakpoints))) ||
        throw(ArgumentError("source laws, breakpoints and initialization are controlled by the network adapter"))
    waveforms = Dict{String,Function}(name=>law for (name,law) in zip(network.source_names,laws))
    for name in network.zero_sources
        waveforms[name] = _ -> 0.
    end
    c = network.compiled
    initial = isempty(c.storage_names) ? nothing : Dict(name=>0. for name in c.storage_names)
    state_outputs=any(o->o isa p.CircuitState,network.observables)
    state_outputs && !isempty(intersect(keys(solver_options),(:save,:optimize,:projection))) &&
        throw(ArgumentError("internal-state outputs require retained full native coordinates"))
    retention=state_outputs ? (;save=:all,optimize=:none,projection=:all) : (;)
    options = merge((;reltol=1e-6,vntol=1e-9,trtol=1,energy=false),retention,solver_options)
    result = CircuitDynamics.solve_transient(c,t;initial,waveforms,breakpoints=corners,options...)
    indices = [searchsortedfirst(result.time,time) for time in t]
    all(j -> indices[j]<=length(result.time) && result.time[indices[j]]==t[j],eachindex(t)) ||
        throw(p.VerificationError("native network did not retain the requested sample times"))
    values = reduce(vcat,map(network.observables) do observable
        column = _network_observable_values(result,observable)
        reshape(column[indices],1,:)
    end)
    _require_network_identity(network)
    (;times=copy(t),values,result,backend=:CircuitDynamics,
        source_names=copy(network.source_names),network_snapshot=network.snapshot)
end

"""
    circuitdynamics_network_step(network, times; source_amplitudes, solver_options=(;))

Run all independent constant V/I drives together in the network's native MNA
circuit. Amplitudes follow `network.source_names`; output rows follow its
observables. This returns actual native samples and does not issue a physical
certificate. Dynamic storage is initialized to zero, not a DC operating point.
"""
function PortEmbedCertificates.circuitdynamics_network_step(
        network::PortEmbedCertificates.CircuitLinearNetwork,times;
        source_amplitudes,solver_options=(;))
    p = PortEmbedCertificates
    amplitudes = p._multi_values(source_amplitudes,length(network.source_names),"source_amplitudes")
    laws = [let value=value; _ -> value end for value in amplitudes]
    _network_samples(network,times,laws,Float64[],solver_options)
end

"""
    certify_circuitdynamics_network_step(network, times;
        source_amplitudes, tolerances, output_limits, bound_method=:auto,
        solver_options=(;))

Simulate one coupled native linear circuit and certify componentwise physical
output boxes on a common continuous-time prefix. Larger RLC/controlled-source
networks, audited custom linear stamps and separately measured S-blocks share
the same descriptor reduction and residual feedback proof.
"""
function PortEmbedCertificates.certify_circuitdynamics_network_step(
        network::PortEmbedCertificates.CircuitLinearNetwork,times;
        source_amplitudes,tolerances,
        output_limits=fill(Inf,length(network.observables)),bound_method=:auto,
        solver_options=(;))
    p = PortEmbedCertificates
    simulation = p.circuitdynamics_network_step(network,times;source_amplitudes,solver_options)
    trace = p.certify_multi_step(network.embedding,network.scattering,simulation.times;
        source_amplitudes,tolerances,centers=simulation.values,output_limits,bound_method)
    (;simulation,certificate=trace)
end

function PortEmbedCertificates.verify_certificate(network::PortEmbedCertificates.CircuitLinearNetwork)
    p = PortEmbedCertificates
    try
        _require_network_identity(network)
        p.verify_certificate(network.scattering) && p.verify_certificate(network.embedding.reduction)
    catch error
        error isa Union{p.VerificationError,ArgumentError,DimensionMismatch} || rethrow()
        false
    end
end

"""
    certify_circuitdynamics_network_waveform(network, source::ScalarWaveform, times;
        tolerance=0.02, output_limit=Inf, solver_options=(;))

Run and certify a finite scalar pulse/PWL schedule in the same verified linear
network, including composed measured blocks. This method requires exactly one
independent source and one observable. All source corners are merged into the
requested grid; separate native left/reconstructed right centers are charged
against the verified nominal trajectory. Source units follow the native V/I
source, and the tolerance follows the observable's units.
"""
function PortEmbedCertificates.certify_circuitdynamics_network_waveform(
        network::PortEmbedCertificates.CircuitLinearNetwork,
        source::PortEmbedCertificates.ScalarWaveform,times;
        tolerance=.02,output_limit=Inf,solver_options=(;))
    p = PortEmbedCertificates
    length(network.source_names)==length(network.observables)==1 ||
        throw(ArgumentError("network waveform certification needs one source and one observable"))
    (;merged,corners,options) = _native_waveform_grid(source,times,solver_options)
    simulation = _network_samples(network,merged,
        [t -> p.source_value(source,t)],corners,options)
    embedding = p._multi_projection(network.embedding,[1.],1)
    left,right,flags = _native_waveform_sides(embedding,source,merged,vec(simulation.values))
    trace = p.certify_waveform(embedding,network.scattering,source,merged;
        left_centers=left,right_centers=right,tolerance,output_limit,
        center_provenance="CircuitDynamics verified linear network $(network.snapshot); "*
            "native positive-corner left limits, nominal-Jy reconstructed right limits",
        right_reconstructed=flags)
    _require_network_identity(network)
    (;simulation,certificate=trace)
end

function PortEmbedCertificates.certify_circuitdynamics_network_waveform(
        network::PortEmbedCertificates.CircuitLinearNetwork,source,times;kwargs...)
    throw(ArgumentError("network waveform certification requires immutable ScalarWaveform evidence"))
end
