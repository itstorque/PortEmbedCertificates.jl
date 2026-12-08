module PortEmbedCertificatesCircuitDynamicsExt

using LinearAlgebra: I
import CircuitDynamics
import PortEmbedCertificates
import PortEmbedCertificates: RationalScattering, rational_scattering,
    circuitdynamics_step, sample_rlc_scattering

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
    reference = _positive_real(first(model.z0), "z0")
    all(==(reference), model.z0) ||
        throw(ArgumentError("all scattering ports must share the same real reference impedance"))
    return reference
end

"""
    rational_scattering(model::CircuitDynamics.RationalModel)

Copy CircuitDynamics' proper S-model realization into `RationalScattering`.
Port references must be equal, finite and positive. Power, pseudo and traveling
waves coincide on these real references. CircuitDynamics frequencies are in Hz;
the certificate package's `response` takes angular frequency in rad/s.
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
    _scattering_reference(model) == reference ||
        throw(ArgumentError("z0 must match the rational model's reference impedance"))
    size(model.D) == (2, 2) ||
        throw(ArgumentError("circuitdynamics_step requires exactly two ports"))
    return CircuitDynamics.LinearStateSpaceBlock(model; name="certified_s")
end

function _step_block(model::RationalScattering, reference)
    all(==(reference), model.z0) ||
        throw(ArgumentError("z0 must match the rational model's reference impedance"))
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

end
