"""
    circuitdynamics_multi_step(model, times; source_voltages,
        source_ports=1:length(source_voltages), output_ports=1:nports,
        resistances=model.z0, capacitances=zeros(nports),
        delays=zeros(nports), breakpoints=[], solver_options=(;),
        allow_unstable_block=false)

Run one actual CircuitDynamics MNA solve with simultaneous independent
constant Thevenin voltage sources and vector external-port voltages.
`model` is a `RationalScattering` or supported proper CircuitDynamics
`RationalModel`. `values[output,time]` is in volts. Return
`(; times, values, result, backend, clock_offset, environment, source_voltages,
source_ports, output_ports)`, where `result` is the native transient result.

Each driven port has one series resistance and no extra source-port shunt.
Undriven ports are resistively terminated; capacitors may shunt every port.
Dynamic storage is initialized to zero, with consistent algebraic states at
the applied step. Sample times start at zero and are retained exactly.
This first vector adapter rejects positive T-line delays and nonzero source
breakpoints (independent schedules/PWL sources are deferred).

`solver_options` are forwarded, not discarded; initialization, waveforms and
breakpoints are controlled by this adapter. Native solver failures propagate.
`allow_unstable_block=true` permits an unstable isolated nominal admittance
descriptor; it asserts neither passivity nor closed-loop stability.
"""
function PortEmbedCertificates.circuitdynamics_multi_step(
        model::Union{CircuitDynamics.RationalModel,RationalScattering},times;
        source_voltages,source_ports=collect(1:length(source_voltages)),
        output_ports=collect(1:length(model.z0)),resistances=model.z0,
        capacitances=zeros(length(model.z0)),delays=zeros(length(model.z0)),
        breakpoints=Float64[],solver_options=(;),allow_unstable_block=false)
    p = PortEmbedCertificates
    nominal = model isa RationalScattering ? model : rational_scattering(model)
    m = length(nominal.z0)
    sources = p._multi_ports(source_ports,m,"source_ports")
    outputs = p._multi_ports(output_ports,m,"output_ports")
    voltages = p._multi_values(source_voltages,length(sources),"source_voltages")
    environment = p.multi_terminal_environment(nominal;source_ports=sources,
        output_ports=outputs,resistances,capacitances)
    r,c = Float64.(resistances),Float64.(capacitances)
    length(delays)==m || throw(DimensionMismatch("one arm delay is required per port"))
    arms = [p._delay_exact_float(x,"arm delay";nonnegative=true) for x in delays]
    all(iszero,arms) ||
        throw(ArgumentError("multi-source step simulation does not yet support T-line delays"))
    t = [p._delay_exact_float(x,"sample time";nonnegative=true) for x in times]
    length(t)>=2 && first(t)==0 && all(>(0),diff(t)) ||
        throw(ArgumentError("times must increase strictly from zero"))
    corners = [p._delay_exact_float(x,"source breakpoint";nonnegative=true) for x in breakpoints]
    all(iszero,corners) ||
        throw(ArgumentError("independent source schedules/PWL drives are deferred; only steps at zero are supported"))
    solver_options isa NamedTuple || throw(ArgumentError("solver_options must be a named tuple"))
    isempty(intersect(keys(solver_options),(:initial,:waveforms,:breakpoints))) ||
        throw(ArgumentError("initial, waveforms and breakpoints are controlled by the adapter"))
    allow_unstable_block isa Bool ||
        throw(ArgumentError("allow_unstable_block must be Boolean"))
    io = IOBuffer()
    for (j,port) in enumerate(sources)
        println(io,"Vdrive$j source$j 0 DC 0")
        println(io,"Rsource$j source$j p$port $(r[port])")
    end
    for port in 1:m
        port in sources || println(io,"Rload$port p$port 0 $(r[port])")
        c[port]>0 && println(io,"Cload$port p$port 0 $(c[port])")
    end
    netlist = CircuitDynamics.parse_netlist(String(take!(io)))
    ports = [("p$port","0") for port in 1:m]
    instance = CircuitDynamics.state_space_instance("xfit",_multiport_block(nominal);
        ports,allow_unstable=allow_unstable_block)
    compiled = CircuitDynamics.compile_nonlinear(CircuitDynamics.ModelAssembly(
        CircuitDynamics.ModelRegistry(),netlist;instances=[instance]))
    initial = isempty(compiled.storage_names) ? nothing :
        Dict(name=>0. for name in compiled.storage_names)
    waveforms = Dict("vdrive$j" => let voltage=voltage
        _ -> voltage
    end for (j,voltage) in enumerate(voltages))
    options = merge((;reltol=1e-6,vntol=1e-9,trtol=1,energy=false),solver_options)
    result = CircuitDynamics.solve_transient(compiled,t;initial,waveforms,
        breakpoints=sort!(unique!(corners)),options...)
    indices = [searchsortedfirst(result.time,time) for time in t]
    all(j -> indices[j]<=length(result.time) && result.time[indices[j]]==t[j],eachindex(t)) ||
        throw(p.VerificationError("CircuitDynamics did not retain the requested sample times"))
    values = reduce(vcat,(reshape(CircuitDynamics.node_voltage(result,"p$port")[indices],1,:)
        for port in outputs))
    (;times=copy(t),values,result,backend=:CircuitDynamics,clock_offset=0.,
        environment,source_voltages=copy(voltages),source_ports=sources,output_ports=outputs)
end

"""
    certify_circuitdynamics_multi_step(certificate, times; source_voltages,
        tolerances, source_ports=1:length(source_voltages), output_ports=1:nports,
        resistances=certificate.model.z0, capacitances=zeros(nports),
        output_limits=fill(Inf,noutputs), bound_method=:auto,
        delays=zeros(nports), breakpoints=[], solver_options=(;),
        allow_unstable_block=false)

Simulate all constant sources together in one native CircuitDynamics solve,
then certify its output-by-time samples with `certify_multi_step`.
The return value is `(; simulation, certificate)`; the latter has one common
trusted prefix and separate voltage tolerances. No simulation curve is
fabricated by superposition or by centering it on a proof result.
Only rational zero-history circuits without T-line delays are supported.
"""
function PortEmbedCertificates.certify_circuitdynamics_multi_step(
        certificate::PortEmbedCertificates.AbstractScatteringCertificate,times;
        source_voltages,source_ports=collect(1:length(source_voltages)),
        output_ports=collect(1:length(certificate.model.z0)),
        resistances=certificate.model.z0,capacitances=zeros(length(certificate.model.z0)),
        tolerances,output_limits=fill(Inf,length(output_ports)),bound_method=:auto,
        delays=zeros(length(certificate.model.z0)),breakpoints=Float64[],
        solver_options=(;),allow_unstable_block=false)
    p = PortEmbedCertificates
    p._require_scattering_identity(certificate)
    simulation = p.circuitdynamics_multi_step(certificate.model,times;source_voltages,
        source_ports,output_ports,resistances,capacitances,delays,breakpoints,
        solver_options,allow_unstable_block)
    embedding = p.embed_multi_environment(certificate.model;simulation.environment...)
    trace = p.certify_multi_step(embedding,certificate,simulation.times;
        source_amplitudes=simulation.source_voltages,tolerances,centers=simulation.values,
        output_limits,bound_method)
    (;simulation,certificate=trace)
end
