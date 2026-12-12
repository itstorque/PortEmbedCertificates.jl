struct _AuditedCubicKernel end
function (::_AuditedCubicKernel)(y,p)
    v = y[1]-y[2]
    i = p.g1*v+p.g3*v^3
    z = zero(i)
    ((z,z),(i,-i))
end

struct _AuditedShockleyKernel end
function (::_AuditedShockleyKernel)(y,p)
    v = y[1]-y[2]
    i = p.saturation_current*expm1(v/p.thermal_voltage)
    z = zero(i)
    ((z,z),(i,-i))
end

_conductance_native_law(law::PortEmbedCertificates.AuditedCubicConductance) =
    (_AuditedCubicKernel(),(;g1=law.g1,g3=law.g3))
_conductance_native_law(law::PortEmbedCertificates.AuditedShockleyDiode) =
    (_AuditedShockleyKernel(),(;saturation_current=law.saturation_current,
        thermal_voltage=law.thermal_voltage))
_conductance_native_name(binding) =
    startswith(binding.name,"x") ? binding.name : "x_"*binding.name
_admitted_conductance_law(law) = law isa Union{
    PortEmbedCertificates.AuditedCubicConductance,PortEmbedCertificates.AuditedShockleyDiode}
_conductance_native_energy(law) = :passive

function _nonlinear_linear_device_evidence(block)
    device = block.instance.implementation
    device isa CircuitDynamics.TerminalDevice &&
        (device.kernel isa CircuitDynamics._StateSpaceKernel ||
         device.kernel isa _LinearStampKernel) ||
        throw(PortEmbedCertificates.VerificationError("unregistered native linear kernel"))
    io = IOBuffer()
    for value in (block.instance.name,block.instance.terminals,block.rows,block.cols,
            block.states,device.terminals,device.states,device.parameters,device.kernel,
            device.storage,device.charge_range)
        PortEmbedCertificates._delay_write(io,value)
    end
    bytes2hex(PortEmbedCertificates.sha256(take!(io)))
end

function _conductance_instance(binding)
    kernel,parameters = _conductance_native_law(binding.law)
    energy = _conductance_native_energy(binding.law)
    device = CircuitDynamics.TerminalDevice("pec_audited_conductance",("p","n"),kernel;
        parameters,linear=false,energy)
    CircuitDynamics.device_instance(device,_conductance_native_name(binding);
        terminals=collect(binding.terminals),
        reservoir=energy in (:unverified,:external) ? "pec_ir:"*binding.name : nothing)
end

function _nonlinear_native_binding_check(network)
    p = PortEmbedCertificates
    c,linear = network.compiled,network.linear.compiled
    c.unknown_names==linear.unknown_names && c.E==linear.E && c.K==linear.K &&
        c.source_stamps==linear.source_stamps ||
        throw(p.VerificationError("native nonlinear circuit no longer has the audited linear skeleton"))
    expected = Dict(_conductance_native_name(b)=>b for b in network.nonlinearities)
    length(c.devices)==length(linear.devices)+length(expected) ||
        throw(p.VerificationError("unregistered native nonlinear instances"))
    found = Set{String}()
    linear_devices = Dict(b.instance.name=>b for b in linear.devices)
    for block in c.devices
        instance = block.instance
        if haskey(expected,instance.name)
            binding = expected[instance.name]
            kernel,parameters = _conductance_native_law(binding.law)
            device = instance.implementation
            device isa CircuitDynamics.TerminalDevice &&
                typeof(device.kernel)===typeof(kernel) && device.kernel==kernel &&
                device.parameters==parameters &&
                device.terminals==("p","n") && isempty(device.states) &&
                size(device.storage,1)==0 && device.jacobian===nothing &&
                device.limiter===nothing && device.linear===nothing &&
                device.stored_energy===nothing &&
                instance.terminals==collect(binding.terminals) ||
                throw(p.VerificationError("native nonlinear law, parameters or instance binding changed"))
            expected_cols = [node=="0" ? 0 :
                findfirst(==("v:$node"),c.unknown_names) for node in binding.terminals]
            block.cols==block.rows==expected_cols && isempty(block.states) ||
                throw(p.VerificationError("native nonlinear terminal map changed"))
            push!(found,instance.name)
        else
            haskey(linear_devices,instance.name) ||
                throw(p.VerificationError("unregistered native device"))
            old = linear_devices[instance.name]
            _nonlinear_linear_device_evidence(block)==_nonlinear_linear_device_evidence(old) ||
                throw(p.VerificationError("native linear instance identity changed"))
        end
    end
    found==Set(keys(expected)) ||
        throw(p.VerificationError("native nonlinear instance disappeared"))
    nothing
end

function _nonlinear_network_digest(network)
    p = PortEmbedCertificates
    io = IOBuffer()
    p._delay_write(io,"PortEmbedCertificates native semilinear network v1")
    for value in (_network_digest(network.linear),_network_native_digest(network.compiled),
            network.nonlinearities,network.source_indices,network.nonlinear_indices,
            network.state_map,network.channels,network.observables,network.source_names,
            network.hardware_regime,network.incident_wave_limit,network.provenance)
        p._delay_write(io,value)
    end
    for block in network.compiled.devices
        haskey(Dict(_conductance_native_name(b)=>b for b in network.nonlinearities),
            block.instance.name) && continue
        p._delay_write(io,_nonlinear_linear_device_evidence(block))
    end
    assembly = network.compiled.assembly
    for value in (assembly.pattern,assembly.dq0,assembly.df0,assembly.limiting,
            assembly.index_check,string(assembly.scalar_type))
        p._delay_write(io,value)
    end
    for group in assembly.groups
        group isa CircuitDynamics._TerminalGroup ||
            throw(p.VerificationError("unregistered native runtime group"))
        for value in (group.blocks,group.rows,group.cols,group.stamp,group.charged,
                group.sptr,group.sk,group.ss,group.rptr,group.rk,group.rr)
            p._delay_write(io,value)
        end
        for model in group.models
            any(network.nonlinearities) do binding
                kernel,parameters = _conductance_native_law(binding.law)
                typeof(model.kernel)===typeof(kernel) &&
                    model.kernel==kernel && model.parameters==parameters
            end ||
                throw(p.VerificationError("unregistered native runtime kernel"))
            p._delay_write(io,(model.kernel,model.parameters,model.terminals,
                model.states,model.storage,model.charge_range,model.linear))
        end
    end
    bytes2hex(p.sha256(take!(io)))
end

function _require_nonlinear_network_identity(network)
    p = PortEmbedCertificates
    _require_network_identity(network.linear)
    _nonlinear_native_binding_check(network)
    _nonlinear_network_digest(network)==network.snapshot ||
        throw(p.VerificationError("native nonlinear network evidence or coordinate maps changed"))
    nothing
end

function _nonlinear_state_map(linear,compiled)
    p = PortEmbedCertificates
    reduction = linear.embedding.reduction
    ne = length(linear.environment.unknown_names)
    ns = size(linear.scattering.model.A,1)
    limits = reduction.limits
    budget = p._DescriptorBudget(limits.max_rational_bits,limits.max_exact_operations,
        limits.max_exact_work_bits)
    inverse = p._descriptor_exact_product(reduction.L,reduction.inputs.E,budget)[1:reduction.rank,:]
    all(iszero,inverse[:,ne+ns+1:end]) ||
        throw(p.VerificationError("independent state extraction depends on algebraic wave coordinates"))
    lift = zeros(Float64,ne+ns,length(compiled.unknown_names))
    for (row,name) in enumerate(linear.environment.unknown_names)
        column = findfirst(==(name),compiled.unknown_names)
        column===nothing && throw(p.VerificationError("native environment state is missing"))
        lift[row,column] = 1.
    end
    offset = ne
    for binding in linear.blocks
        n = size(binding.certificate.model.A,1)
        block = only(filter(b -> b.instance.name==binding.name,compiled.devices))
        device = block.instance.implementation
        device.kernel isa CircuitDynamics._StateSpaceKernel ||
            throw(p.VerificationError("unsupported native fitted-block coordinate kernel"))
        transform = device.kernel.transform
        size(transform,1)>=n && size(transform,2)==length(block.states) ||
            throw(p.VerificationError("native fitted-block state transform has changed shape"))
        lift[offset+1:offset+n,block.states] = transform[1:n,:]
        offset += n
    end
    offset==ne+ns || throw(p.VerificationError("composed scattering state order mismatch"))
    # This floating map chooses endpoint candidates only. Its rounding, native
    # block rescaling and all native integration error are charged by the defect.
    Float64.(inverse[:,1:ne+ns])*lift
end

"""
    circuitdynamics_nonlinear_network(netlist; blocks, nonlinearities,
        components=[], outputs, hardware_regime, incident_wave_limit=nothing,
        provenance, descriptor_options=(;),
        allow_unstable_blocks=false)

Build an actual native semilinear circuit using the existing audited linear
stamps, measured-S bindings and verified joint descriptor elimination. Admit
owned `AuditedCubicConductance`/charge-free `AuditedShockleyDiode` laws, or
canonical closed-IR conductances through the native constitutive-proof-IR
interface. A native `ModelAssembly` can supply supported IR conductance
instances directly; their laws, parameters and terminals are extracted without
a separate `nonlinearities` list. Measured blocks still use explicit scattering
certificate bindings. Every nonlinear port voltage must have verified `Dzn=0`;
algebraic nonlinear loops, nonlinear storage, arbitrary callbacks, delays,
kinetic/thermal/Josephson devices and higher-index reductions refuse.
`hardware_regime=(;lti_power,bias,temperature)` contains mandatory nonempty
physical-assumption descriptions for the measured linear blocks. These are
retained assertions, not properties inferred from S samples or a fitted model;
unmeasured-tail evidence remains in each scattering certificate.
An optional finite `incident_wave_limit` bounds the aggregate Euclidean
incident power-wave amplitude in `sqrt(W)`, over every measured port. Physical
certification gates this limit using the core's proved total incident peak,
including reflected feedback and nonlinear effects, not sampled source voltage.
Without it, LTI operating applicability is explicitly an external premise.
Neither option independently detects heating or measured-block nonlinearity.
"""
function PortEmbedCertificates.circuitdynamics_nonlinear_network(netlist;
        blocks,nonlinearities,components=PortEmbedCertificates.LinearComponentBinding[],
        outputs,hardware_regime,incident_wave_limit=nothing,provenance,
        descriptor_options=(;),allow_unstable_blocks=false)
    p = PortEmbedCertificates
    hardware_regime isa NamedTuple &&
        Set(keys(hardware_regime))==Set((:lti_power,:bias,:temperature)) ||
        throw(ArgumentError("hardware_regime must declare lti_power, bias and temperature"))
    regime = (;lti_power=p._delay_provenance(hardware_regime.lti_power,"LTI power regime"),
        bias=p._delay_provenance(hardware_regime.bias,"LTI bias regime"),
        temperature=p._delay_provenance(hardware_regime.temperature,"LTI temperature regime"))
    incident_limit = incident_wave_limit===nothing ? nothing :
        p._delay_exact_float(incident_wave_limit,"incident wave limit";positive=true)
    laws = p.NonlinearConductanceBinding[deepcopy(b) for b in nonlinearities]
    !isempty(laws) || throw(ArgumentError("at least one audited nonlinear conductance is required"))
    all(b -> _admitted_conductance_law(b.law),laws) ||
        throw(ArgumentError("nonlinear laws need an admitted owned law or native closed constitutive IR"))
    base = netlist isa AbstractString ? CircuitDynamics.parse_netlist(netlist) : netlist
    base isa CircuitDynamics.Netlist || throw(ArgumentError("netlist must be text or a native Netlist"))
    allunique(_conductance_native_name.(laws)) ||
        throw(ArgumentError("nonlinear instance names must be distinct"))
    names = [e.name for e in base.elements]
    any(startswith("ipecnl"),names) &&
        throw(ArgumentError("ipecnl source names are reserved for nonlinear current channels"))
    nonlinear_names = ["ipecnl$j" for j in eachindex(laws)]
    elements = copy(base.elements)
    for (name,binding) in zip(nonlinear_names,laws)
        push!(elements,CircuitDynamics.NetlistElement(name,:I,binding.terminals...;dc=0.))
    end
    observed = p.CircuitObservable[deepcopy(o) for o in outputs]
    !isempty(observed) || throw(ArgumentError("at least one physical output is required"))
    augmented = CircuitDynamics.Netlist(elements;ports=base.ports,title=base.title)
    alloutputs = [observed;p.CircuitObservable[p.CircuitVoltage(b.terminals...;
        label="nonlinear voltage $(b.name)") for b in laws]]
    linear = p.circuitdynamics_linear_network(augmented;blocks,components,
        outputs=alloutputs,provenance,descriptor_options,allow_unstable_blocks)
    intersection = intersect(_conductance_native_name.(laws),
        [instance.name for instance in linear.compiled.instances])
    isempty(intersection) || throw(ArgumentError("linear and nonlinear instance names collide"))
    ni = Int[findfirst(==(name),linear.source_names) for name in nonlinear_names]
    si = setdiff(collect(eachindex(linear.source_names)),ni)
    e = linear.embedding
    ny,nz = length(observed),length(laws)
    iy,iz = 1:ny,ny+1:ny+nz
    all(p._iv_exact_zero,e.Jy[iz,ni]) ||
        throw(p.VerificationError("unsupported nonlinear algebraic feedback: verified Dzn=0 is required"))
    channels = (;A=copy(e.A),Bu=e.B_u[:,si],Bw=copy(e.Bw),Bn=e.B_u[:,ni],
        Ca=copy(e.Ca),Dau=e.Dau[:,si],Daw=copy(e.Daw),Dan=e.Dau[:,ni],
        Cz=e.L_y[iz,:],Dzu=e.Jy[iz,si],Dzw=e.Ky[iz,:],Dzn=e.Jy[iz,ni],
        Cy=e.L_y[iy,:],Dyu=e.Jy[iy,si],Dyw=e.Ky[iy,:],Dyn=e.Jy[iy,ni])
    instances = copy(linear.compiled.instances)
    append!(instances,_conductance_instance.(laws))
    native_netlist = CircuitDynamics.Netlist(copy(linear.compiled.netlist.elements);
        ports=augmented.ports,title=augmented.title)
    compiled = CircuitDynamics.compile_nonlinear(CircuitDynamics.ModelAssembly(
        CircuitDynamics.ModelRegistry(),native_netlist;instances))
    mapping = _nonlinear_state_map(linear,compiled)
    text = p._delay_provenance(provenance,"nonlinear network provenance")
    args = (compiled,linear,laws,si,ni,mapping,channels,observed,
        linear.source_names[si],regime,incident_limit,text)
    provisional = p.CircuitNonlinearNetwork(args...,"")
    _nonlinear_native_binding_check(provisional)
    p.CircuitNonlinearNetwork(args...,_nonlinear_network_digest(provisional))
end

function _nonlinear_sources(network,sources,times)
    p = PortEmbedCertificates
    length(sources)==length(network.source_names) ||
        throw(DimensionMismatch("one ScalarWaveform is required per independent source"))
    all(s -> s isa p.ScalarWaveform,sources) ||
        throw(ArgumentError("sources must be immutable ScalarWaveforms, not callbacks"))
    all(s -> all(j -> s.left[j]==s.right[j],2:length(s.knots)),sources) ||
        throw(ArgumentError("the first native nonlinear path admits continuous PWL sources after time zero"))
    t = [p._delay_exact_float(x,"sample time";nonnegative=true) for x in times]
    length(t)>=2 && first(t)==0 && all(>(0),diff(t)) ||
        throw(ArgumentError("times must increase strictly from zero"))
    corners = sort!(unique!([x for s in sources for x in s.knots if 0<x<last(t)]))
    sort!(unique!([t;corners])),corners
end

"""
    circuitdynamics_nonlinear_network_transient(network, times;
        sources, solver_options=(;))

Run the fully coupled native CircuitDynamics nominal (never a PEC ODE solve),
with explicit zero storage/residual history and immutable continuous PWL
source evidence. Native endpoint state snapshots are mapped into the verified
independent coordinates. Numerical certification is a separate operation.
"""
function PortEmbedCertificates.circuitdynamics_nonlinear_network_transient(
        network::PortEmbedCertificates.CircuitNonlinearNetwork,times;
        sources,solver_options=(;))
    p = PortEmbedCertificates
    _require_nonlinear_network_identity(network)
    t,corners = _nonlinear_sources(network,sources,times)
    solver_options isa NamedTuple || throw(ArgumentError("solver_options must be a named tuple"))
    isempty(intersect(keys(solver_options),(:initial,:waveforms,:breakpoints,:save,
        :optimize,:projection))) ||
        throw(ArgumentError("initialization, sources, corners and endpoint storage are controlled by the adapter"))
    waveforms = Dict{String,Function}(name=>(let source=source
        time -> p.source_value(source,time)
    end) for (name,source) in zip(network.source_names,sources))
    for name in [network.linear.zero_sources;network.linear.source_names[network.nonlinear_indices]]
        waveforms[name] = _ -> 0.
    end
    c = network.compiled
    initial = isempty(c.storage_names) ? nothing : Dict(name=>0. for name in c.storage_names)
    options = merge((;reltol=1e-7,vntol=1e-10,trtol=1,energy=false),solver_options)
    result = CircuitDynamics.solve_transient(c,t;initial,waveforms,breakpoints=corners,
        save=:all,optimize=:none,projection=:all,options...)
    indices = [searchsortedfirst(result.time,time) for time in t]
    all(j -> indices[j]<=length(result.time) && result.time[indices[j]]==t[j],eachindex(t)) ||
        throw(p.VerificationError("native nonlinear solve did not retain requested endpoints"))
    values = reduce(vcat,map(network.observables) do observable
        column = _network_observable_values(result,observable)
        reshape(column[indices],1,:)
    end)
    states = network.state_map*result.state[:,indices]
    all(isfinite,states) && all(isfinite,values) ||
        throw(p.VerificationError("native endpoint snapshots are nonfinite"))
    _require_nonlinear_network_identity(network)
    (;times=t,states,values,result,backend=:CircuitDynamics,
        source_names=copy(network.source_names),network_snapshot=network.snapshot)
end

function PortEmbedCertificates.verify_certificate(network::PortEmbedCertificates.CircuitNonlinearNetwork)
    p = PortEmbedCertificates
    try
        _require_nonlinear_network_identity(network)
        p.verify_certificate(network.linear)
    catch error
        error isa Union{p.VerificationError,ArgumentError,DimensionMismatch} || rethrow()
        false
    end
end

PortEmbedCertificates._require_native_nonlinear_network(
    network::PortEmbedCertificates.CircuitNonlinearNetwork) =
    _require_nonlinear_network_identity(network)

"""
    certify_circuitdynamics_nonlinear_network(network, times;
        sources, tolerances, tube_radius=.1, center=true,
        hermite_subdivisions=4, gain_cells=16,
        incident_wave_limit=network.incident_wave_limit,
        solver_options=(;), kwargs...)

Run the fully nonlinear coupled native nominal, then validate endpoint Hermite
reconstruction and close the measured-S/nonlinear uncertainty feedback with
whole-domain scalar sector-centering by default. Sources are explicit
continuous PWL `ScalarWaveform`s; all storage and residual prehistory are zero.
This first path issues a full closed-horizon certificate or refuses; it does
not infer hardware validity or silently shorten a failed physical claim.
An optional positive finite `incident_wave_limit` is checked against the core's
proved total `closure.values.ainf`, in aggregate real power-wave `sqrt(W)`
coordinates, never sampled source amplitude. A certification limit can tighten
but cannot disable or relax a limit retained in the network. With neither limit,
the result explicitly retains an external LTI-applicability premise; passing a
limit does not independently prove calibration validity or absence of heating.
"""
function PortEmbedCertificates.certify_circuitdynamics_nonlinear_network(
        network::PortEmbedCertificates.CircuitNonlinearNetwork,times;
        sources,tolerances,solver_options=(;),kwargs...)
    p = PortEmbedCertificates
    simulation = p.circuitdynamics_nonlinear_network_transient(network,times;
        sources,solver_options)
    trace = p._native_nonlinear_trace(network,simulation.times,simulation.states,
        simulation.values,sources;tolerances,kwargs...)
    (;simulation,certificate=trace)
end
