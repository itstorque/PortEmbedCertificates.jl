module PortEmbedCertificatesCircuitDynamicsExt

using LinearAlgebra: I
import CircuitDynamics
import PortEmbedCertificates
import PortEmbedCertificates: RationalScattering, rational_scattering,
    circuitdynamics_step, circuitdynamics_transient, certify_circuitdynamics_step,
    sample_rlc_scattering

function _positive_real(value, name)
    value isa Real && !(value isa Bool) && isfinite(value) && value > 0 ||
        throw(ArgumentError("$name must be finite, real and positive"))
    converted = Float64(value)
    isfinite(converted) && converted > 0 ||
        throw(ArgumentError("$name must be representable as a positive Float64"))
    return converted
end

function _scattering_reference(model::CircuitDynamics.RationalModel)
    model.parameter === :s ||
        throw(ArgumentError("rational_scattering requires a scattering (:s) model"))
    all(iszero, model.E) ||
        throw(ArgumentError("improper models with a nonzero s·E term are unsupported"))
    model.s_def in (:power, :pseudo, :traveling) ||
        throw(ArgumentError("unsupported scattering-wave definition $(model.s_def)"))
    p = size(model.D, 1)
    p > 0 && length(model.z0) == p ||
        throw(ArgumentError("one reference impedance is required per scattering port"))
    return [_positive_real(value, "z0[$port]")
        for (port, value) in enumerate(model.z0)]
end

"""
    rational_scattering(model::CircuitDynamics.RationalModel)

Copy CircuitDynamics' proper S-model realization into `RationalScattering`.
Port references must be constant, finite, positive and real, and may differ by
port. Power, pseudo and traveling waves coincide on these references; each
port's reference is copied without renormalizing the scattering realization.
CircuitDynamics frequencies are in Hz; the certificate package's `response`
takes angular frequency in rad/s.
"""
function rational_scattering(model::CircuitDynamics.RationalModel)
    reference = _scattering_reference(model)
    ss = CircuitDynamics.state_space(model)
    return RationalScattering(ss.A, ss.B, ss.C, ss.D; z0=reference)
end

"""
    sample_rlc_scattering(frequencies; R=5.0, L=1e-6, C=1e-9, z0=50.0)

Measure a series R–L, shunt-C two-port through CircuitDynamics' netlist RF
extraction. `frequencies` is a vector in Hz or a CircuitDynamics `Frequency`;
the returned `Network` stores `s[output_port, input_port, frequency]`.
"""
function sample_rlc_scattering(frequencies; R=5.0, L=1e-6, C=1e-9, z0=50.0)
    resistance = _positive_real(R, "R")
    inductance = _positive_real(L, "L")
    capacitance = _positive_real(C, "C")
    reference = _positive_real(z0, "z0")
    grid = frequencies isa CircuitDynamics.Frequency ? frequencies :
        CircuitDynamics.Frequency(collect(frequencies))
    netlist = CircuitDynamics.parse_netlist("""
    .title Series RL with shunt C
    Rseries p1 middle $resistance
    Lseries middle p2 $inductance
    Cshunt p2 0 $capacitance
    .port port1 p1 0 $reference
    .port port2 p2 0 $reference
    """)
    return CircuitDynamics.netlist_network(netlist, grid)
end

function _step_block(model::CircuitDynamics.RationalModel, reference)
    all(==(reference), _scattering_reference(model)) ||
        throw(ArgumentError("circuitdynamics_step requires every port reference to match scalar z0"))
    size(model.D) == (2, 2) ||
        throw(ArgumentError("circuitdynamics_step requires exactly two ports"))
    return CircuitDynamics.LinearStateSpaceBlock(model; name="certified_s")
end

function _step_block(model::RationalScattering, reference)
    all(==(reference), model.z0) ||
        throw(ArgumentError("circuitdynamics_step requires every port reference to match scalar z0"))
    size(model.D) == (2, 2) ||
        throw(ArgumentError("circuitdynamics_step requires exactly two ports"))
    n = size(model.A, 1)
    multiport = CircuitDynamics.RealMultiport(Matrix{Float64}(I, n, n),
        model.A, model.B, model.C, model.D, fill(reference, 2))
    return CircuitDynamics.LinearStateSpaceBlock(multiport; name="certified_s")
end

"""
    circuitdynamics_step(model, times; source_voltage=0.2,
        source_resistance=50.0, load_resistance=50.0, z0=50.0)

Embed a two-port `RationalModel` or `RationalScattering` in CircuitDynamics'
nonlinear MNA engine using a `LinearStateSpaceBlock` terminal device. A voltage
step at zero drives port 1 through the source resistor; port 2 has the load
resistor. All dynamic storage starts at zero, while algebraic variables are
initialized consistently with the applied step, not at DC equilibrium.

`times` must start at zero and increase strictly (seconds). Return
`(; times, values, result)`, where `values` is the port-2 voltage in volts and
`result` is the actual CircuitDynamics transient result.
This legacy method requires both port references to equal scalar `z0`; use
`circuitdynamics_transient` for unequal positive real port references.
"""
function circuitdynamics_step(model::Union{CircuitDynamics.RationalModel,RationalScattering},
        times; source_voltage=0.2, source_resistance=50.0,
        load_resistance=50.0, z0=50.0)
    source_voltage isa Real && !(source_voltage isa Bool) && isfinite(source_voltage) ||
        throw(ArgumentError("source_voltage must be finite and real"))
    voltage = Float64(source_voltage)
    isfinite(voltage) || throw(ArgumentError("source_voltage must be representable as Float64"))
    rs = _positive_real(source_resistance, "source_resistance")
    rl = _positive_real(load_resistance, "load_resistance")
    reference = _positive_real(z0, "z0")
    samples = collect(times)
    all(t -> t isa Real && !(t isa Bool) && isfinite(t), samples) ||
        throw(ArgumentError("times must be finite real seconds"))
    t = Float64.(samples)
    length(t) >= 2 && first(t) == 0.0 && all(isfinite, t) && all(>(0), diff(t)) ||
        throw(ArgumentError("times must start at zero and increase strictly"))
    block = _step_block(model, reference)
    instance = CircuitDynamics.state_space_instance("xfit", block;
        ports=[("p1", "0"), ("p2", "0")])
    netlist = CircuitDynamics.parse_netlist("""
    Vdrive source 0 DC 0
    Rsource source p1 $rs
    Rload p2 0 $rl
    """)
    assembly = CircuitDynamics.ModelAssembly(CircuitDynamics.ModelRegistry(), netlist;
        instances=[instance])
    compiled = CircuitDynamics.compile_nonlinear(assembly)
    # A storage dictionary fixes only dynamics; the solver determines algebraic
    # states (including descriptor-block port currents) from the step boundary.
    initial = isempty(compiled.storage_names) ? nothing :
        Dict(name => 0.0 for name in compiled.storage_names)
    result = CircuitDynamics.solve_transient(compiled, t; initial,
        waveforms=Dict("vdrive" => (_ -> voltage)), reltol=1e-6, trtol=1,
        vntol=1e-9, energy=false)
    return (; times=copy(result.time),
        values=CircuitDynamics.node_voltage(result, "p2"), result)
end

function _multiport_block(model::RationalScattering)
    n = size(model.A,1)
    multiport = CircuitDynamics.RealMultiport(Matrix{Float64}(I,n,n),
        model.A,model.B,model.C,model.D,copy(model.z0))
    CircuitDynamics.LinearStateSpaceBlock(multiport;name="certified_s")
end

_multiport_block(model::CircuitDynamics.RationalModel) = _multiport_block(rational_scattering(model))

"""
    circuitdynamics_transient(model, times; source=0.2, source_port=1,
        output_port=nports, resistances=model.z0, capacitances=zeros(nports),
        delays=zeros(nports), breakpoints=[], solver_options=(;),
        allow_unstable_block=false)

Run the nominal multiport circuit in CircuitDynamics' MNA transient engine.
`resistances[source_port]` is the Thevenin source resistance; other resistors
terminate their ports to ground. Capacitances shunt external ports. Positive
`delays` insert actual lossless matched T-line arms with those one-way delays.
`source` is a voltage step or a callable voltage waveform; specify every
waveform corner in `breakpoints`. Return the actual CircuitDynamics result,
sampled external voltage, backend tag, and any solver clock offset.

Delayed circuits are initialized with zero drive and zero storage before the
requested origin, avoiding CircuitDynamics' DC-prehistory convention.
The offset changes the solver clock only; physical delay is not approximated.
This method simulates; it does not certify the circuit.

On the pinned CircuitDynamics version, positive arms default to fixed stepping
with L-stable TR-BDF2 at one 128th of the shortest arm delay. Adaptive ideal-jump
handling can fail at the minimum step, while trapezoidal stepping can ring in
algebraic port variables. Override explicitly through `solver_options`; solver
failures propagate. Samples at source breakpoints follow the native solver's
left-limit convention. Numerical error is enclosed only by the certificate.
`allow_unstable_block=true` explicitly permits an unstable isolated nominal
admittance descriptor; it asserts neither passivity nor closed-loop stability.
"""
function circuitdynamics_transient(model::Union{CircuitDynamics.RationalModel,RationalScattering},
        times;source=.2,source_port=1,output_port=length(model.z0),
        resistances=model.z0,capacitances=zeros(length(model.z0)),
        delays=zeros(length(model.z0)),breakpoints=Float64[],solver_options=(;),
        allow_unstable_block=false)
    p = PortEmbedCertificates
    nominal = model isa RationalScattering ? model : rational_scattering(model)
    m = length(nominal.z0)
    environment = p.terminal_environment(nominal;resistances,capacitances,source_port,output_port)
    r,c = Float64.(resistances),Float64.(capacitances)
    length(delays)==m || throw(DimensionMismatch("one arm delay is required per port"))
    arms = [p._delay_exact_float(x,"arm delay";nonnegative=true) for x in delays]
    t = [p._delay_exact_float(x,"sample time";nonnegative=true) for x in times]
    length(t)>=2 && first(t)==0 && all(>(0),diff(t)) ||
        throw(ArgumentError("times must increase strictly from zero"))
    source isa Real || applicable(source,0.) ||
        throw(ArgumentError("source must be a finite real voltage or a callable"))
    law = source isa Real ? (_ -> p._delay_exact_float(source,"source voltage")) :
        (time -> p._delay_exact_float(source(time),"source waveform voltage"))
    law(0.)
    corners = [p._delay_exact_float(x,"source breakpoint";nonnegative=true) for x in breakpoints]
    all(<=(last(t)),corners) || throw(ArgumentError("source breakpoints must lie within the time grid"))
    solver_options isa NamedTuple || throw(ArgumentError("solver_options must be a named tuple"))
    forbidden = intersect(keys(solver_options),(:initial,:waveforms,:breakpoints))
    isempty(forbidden) || throw(ArgumentError("initial, waveforms and breakpoints are controlled by the adapter"))
    io = IOBuffer()
    println(io,"Vdrive source 0 DC 0")
    println(io,"Rsource source p$source_port $(r[source_port])")
    for port in 1:m
        port==source_port || println(io,"Rload$port p$port 0 $(r[port])")
        c[port]>0 && println(io,"Cload$port p$port 0 $(c[port])")
    end
    base = CircuitDynamics.parse_netlist(String(take!(io)))
    elements = copy(base.elements)
    for port in 1:m
        arms[port]>0 || continue
        push!(elements,CircuitDynamics.NetlistElement("Tarm$port",:T,"p$port","0";
            value=nominal.z0[port],delay=arms[port],
            control_positive="q$port",control_negative="0"))
    end
    netlist = CircuitDynamics.Netlist(elements;title="Certified multiport nominal circuit")
    ports = [(arms[k]>0 ? "q$k" : "p$k","0") for k in 1:m]
    allow_unstable_block isa Bool || throw(ArgumentError("allow_unstable_block must be Boolean"))
    instance = CircuitDynamics.state_space_instance("xfit",_multiport_block(nominal);ports,
        allow_unstable=allow_unstable_block)
    compiled = CircuitDynamics.compile_nonlinear(CircuitDynamics.ModelAssembly(
        CircuitDynamics.ModelRegistry(),netlist;instances=[instance]))
    initial = isempty(compiled.storage_names) ? nothing : Dict(name=>0. for name in compiled.storage_names)
    offset = maximum(arms)
    offset = offset>0 ? max(offset,last(t)/16) : 0.
    shifted = t .+ offset
    all(isfinite,shifted) && all(>(0),diff(shifted)) ||
        throw(ArgumentError("solver clock offset cannot resolve this output grid"))
    sample_times = offset>0 ? [0.;shifted] : shifted
    source_law = time -> time < offset ? 0. : law(time-offset)
    points = sort!(unique!(vcat(corners .+ offset,offset>0 ? [offset] : Float64[])))
    defaults = (;reltol=1e-6,vntol=1e-9,trtol=1,energy=false)
    if offset>0
        defaults = merge(defaults,(;adaptive=false,method=:trbdf2,
            maxstep=minimum(filter(>(0),arms))/128))
    end
    options = merge(defaults,solver_options)
    result = CircuitDynamics.solve_transient(compiled,sample_times;initial,
        waveforms=Dict("vdrive"=>source_law),breakpoints=points,options...)
    voltage = CircuitDynamics.node_voltage(result,"p$output_port")
    indices = [searchsortedfirst(result.time,time) for time in shifted]
    all(j -> indices[j]<=length(result.time) && result.time[indices[j]]==shifted[j],
        eachindex(shifted)) ||
        throw(p.VerificationError("CircuitDynamics did not retain the requested sample times"))
    values = voltage[indices]
    (;times=t,values,result,backend=:CircuitDynamics,clock_offset=offset,environment)
end

"""
    certify_circuitdynamics_step(certificate, times; topology..., tolerance=0.02,
                                bound_method=:auto, solver_options=(;))
    certify_circuitdynamics_step(delay_data, certificate, times;
        environment_provenance, topology..., tolerance=0.02, solver_options=(;))

Run CircuitDynamics, then certify its scalar samples in the matching verified
terminal environment. The delayed form inserts equal native T-line arms of
one-way delay `delay_data.delay/2` and uses the finite-echo proof. Return
`(; simulation, certificate)`; a successful solver is not a trusted certificate
unless the returned certificate status and prefix permit the requested query.
"""
function certify_circuitdynamics_step(certificate::PortEmbedCertificates.AbstractScatteringCertificate,
        times;source_voltage=.2,resistances=certificate.model.z0,
        capacitances=zeros(length(certificate.model.z0)),source_port=1,
        output_port=length(certificate.model.z0),tolerance=.02,bound_method=:auto,
        solver_options=(;),allow_unstable_block=false)
    p = PortEmbedCertificates
    simulation = circuitdynamics_transient(certificate.model,times;source=source_voltage,
        resistances,capacitances,source_port,output_port,solver_options,allow_unstable_block)
    embedding = p.embed_environment(certificate.model;simulation.environment...)
    trace = p.certify_step(embedding,certificate,simulation.times;source_voltage,tolerance,
        centers=simulation.values,bound_method)
    (;simulation,certificate=trace)
end

function certify_circuitdynamics_step(data::PortEmbedCertificates.ExactDelayData,
        certificate::PortEmbedCertificates.ScatteringCertificate,times;
        environment_provenance,source_voltage=.2,resistances=certificate.model.z0,
        capacitances=zeros(length(certificate.model.z0)),source_port=1,
        output_port=length(certificate.model.z0),tolerance=.02,solver_options=(;),
        allow_unstable_block=false)
    p = PortEmbedCertificates
    arm = data.delay/2
    arm>0 && 2arm==data.delay ||
        throw(ArgumentError("common delay must have an exactly representable positive half-delay"))
    simulation = circuitdynamics_transient(certificate.model,times;source=source_voltage,
        resistances,capacitances,source_port,output_port,
        delays=fill(arm,length(certificate.model.z0)),solver_options,allow_unstable_block)
    trace = p.certify_delayed_feedback_step(data,certificate,simulation.times;
        environment_provenance,source_voltage,tolerance,centers=simulation.values,
        simulation.environment...)
    (;simulation,certificate=trace)
end

include("multiport.jl")
include("waveforms.jl")
include("linear_stamps.jl")
include("linear_network.jl")
include("nonlinear_network.jl")
if isdefined(CircuitDynamics,:constitutive_conductance_ir)
    include("constitutive_ir.jl")
end
if isdefined(CircuitDynamics,:UncertainPWL)
    include("source_families.jl")
end
if isdefined(CircuitDynamics,:constitutive_device_ir) &&
        isdefined(CircuitDynamics,:CircuitModelFamily)
    include("native_ir_network.jl")
    if isdefined(CircuitDynamics,:UncertainPWL)
        include("matched_drive.jl")
    end
end

end
