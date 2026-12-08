# Run in an environment containing CircuitDynamics:
# julia --project=<your-environment> examples/nonlinear_rlc.jl
using CircuitDynamics
using Printf

@device RLCThresholdCapacitor(p, n; C=0.5e-12, threshold=0.15, strength=100.0) energy=:passive linear=false begin
    v = V(p, n)
    excess = max(abs(v) - threshold, zero(v))
    Q(p, n) <= C * v + C * strength * sign(v) * excess^3 / threshold^2
end

function _nonlinear_rlc_parameter(value, name; allow_zero=false)
    value isa Real && !(value isa Bool) && isfinite(value) ||
        throw(ArgumentError("$name must be finite and real"))
    converted = Float64(value)
    isfinite(converted) && (allow_zero ? converted >= 0 : converted > 0) ||
        throw(ArgumentError("$name must be $(allow_zero ? "nonnegative" : "positive")"))
    return converted
end

function _nonlinear_rlc_times(times)
    samples = collect(times)
    all(t -> t isa Real && !(t isa Bool) && isfinite(t), samples) ||
        throw(ArgumentError("times must be finite real seconds"))
    t = Float64.(samples)
    length(t) >= 2 && first(t) == 0.0 && all(isfinite, t) && all(>(0), diff(t)) ||
        throw(ArgumentError("times must start at zero and increase strictly"))
    return t
end

function _nonlinear_rlc_drive_netlist(R, L, source_resistance, load_resistance)
    return parse_netlist("""
    Vdrive source 0 DC 0
    Rsource source p1 $source_resistance
    Rseries p1 middle $R
    Lseries middle p2 $L
    Rload p2 0 $load_resistance
    """)
end

function _nonlinear_rlc_solve(compiled, times, source_voltage)
    initial = Dict(name => 0.0 for name in compiled.storage_names)
    result = solve_transient(compiled, times; initial,
        waveforms=Dict("vdrive" => (_ -> source_voltage)), reltol=1e-6,
        trtol=1, vntol=1e-9, chgtol=1e-18, energy=false)
    return (; times=copy(result.time), values=node_voltage(result, "p2"), result)
end

"""
    nonlinear_rlc_step(times; R=5.0, L=2e-9, C=0.5e-12,
        source_voltage=0.2, source_resistance=50.0, load_resistance=50.0,
        threshold=0.15, strength=100.0)

Drive a primitive series-RL two-port with a nonlinear shunt capacitor:

`q(v) = C*v + C*strength*sign(v)*max(abs(v)-threshold,0)^3/threshold^2`.

Within `abs(v) <= threshold` this is exactly the linear capacitance `C`.
Outside it, the differential capacitance is
`C*(1 + 3*strength*max(abs(v)-threshold,0)^2/threshold^2)`, always at least `C`.
The law models a departure from the linear model, not its continued validity.
A linear certificate with an output-domain guard applies only to its safe
prefix; this nonlinear simulation does not itself establish a certificate.

All dynamic storage is explicitly initialized to zero. Return
`(; times, values, result)`: seconds, port-2 volts, and the actual
CircuitDynamics `NonlinearTransientResult`.
"""
function nonlinear_rlc_step(times; R=5.0, L=2e-9, C=0.5e-12,
        source_voltage=0.2, source_resistance=50.0, load_resistance=50.0,
        threshold=0.15, strength=100.0)
    resistance = _nonlinear_rlc_parameter(R, "R")
    inductance = _nonlinear_rlc_parameter(L, "L")
    capacitance = _nonlinear_rlc_parameter(C, "C")
    rs = _nonlinear_rlc_parameter(source_resistance, "source_resistance")
    rl = _nonlinear_rlc_parameter(load_resistance, "load_resistance")
    limit = _nonlinear_rlc_parameter(threshold, "threshold")
    nonlinearity = _nonlinear_rlc_parameter(strength, "strength"; allow_zero=true)
    source_voltage isa Real && !(source_voltage isa Bool) && isfinite(source_voltage) ||
        throw(ArgumentError("source_voltage must be finite and real"))
    voltage = Float64(source_voltage)
    isfinite(voltage) || throw(ArgumentError("source_voltage must be representable as Float64"))
    t = _nonlinear_rlc_times(times)
    capacitor = RLCThresholdCapacitor(; C=capacitance, threshold=limit, strength=nonlinearity)
    instance = device_instance(capacitor, "xcap"; terminals=["p2", "0"])
    netlist = _nonlinear_rlc_drive_netlist(resistance, inductance, rs, rl)
    compiled = compile_nonlinear(ModelAssembly(ModelRegistry(), netlist; instances=[instance]))
    return _nonlinear_rlc_solve(compiled, t, voltage)
end

"""
    primitive_rlc_step(times; R=5.0, L=2e-9, C=0.5e-12,
        source_voltage=0.2, source_resistance=50.0, load_resistance=50.0)

Independent primitive linear RLC reference with identical loading and explicit
zero-storage initialization. Return the same `(; times, values, result)` fields.
"""
function primitive_rlc_step(times; R=5.0, L=2e-9, C=0.5e-12,
        source_voltage=0.2, source_resistance=50.0, load_resistance=50.0)
    resistance = _nonlinear_rlc_parameter(R, "R")
    inductance = _nonlinear_rlc_parameter(L, "L")
    capacitance = _nonlinear_rlc_parameter(C, "C")
    rs = _nonlinear_rlc_parameter(source_resistance, "source_resistance")
    rl = _nonlinear_rlc_parameter(load_resistance, "load_resistance")
    source_voltage isa Real && !(source_voltage isa Bool) && isfinite(source_voltage) ||
        throw(ArgumentError("source_voltage must be finite and real"))
    voltage = Float64(source_voltage)
    isfinite(voltage) || throw(ArgumentError("source_voltage must be representable as Float64"))
    t = _nonlinear_rlc_times(times)
    drive = _nonlinear_rlc_drive_netlist(resistance, inductance, rs, rl)
    capacitor = parse_netlist("Cshunt p2 0 $capacitance")
    netlist = Netlist(vcat(drive.elements, capacitor.elements))
    compiled = compile_nonlinear(ModelAssembly(ModelRegistry(), netlist))
    return _nonlinear_rlc_solve(compiled, t, voltage)
end

function nonlinear_rlc_example()
    times = collect(range(0.0, 2e-9; length=1001))
    threshold = 0.15
    low = nonlinear_rlc_step(times; threshold)
    low_linear = primitive_rlc_step(times)
    high = nonlinear_rlc_step(times; source_voltage=2.0, threshold)
    high_linear = primitive_rlc_step(times; source_voltage=2.0)
    low_error = maximum(abs, low.values - low_linear.values)
    high_error = maximum(abs, high.values - high_linear.values)
    low_peak = maximum(abs, low.values)
    high_peak = maximum(abs, high.values)
    exit_index = findfirst(v -> abs(v) > threshold, high.values)
    domain_exit_time = exit_index === nothing ? nothing : high.times[exit_index]
    @assert low_peak < threshold
    @assert low_error < 1e-6
    @assert domain_exit_time !== nothing
    @assert high_error > 0.1
    @printf("Low 0.2 V drive: peak %.8f V, linear discrepancy %.3e V\n", low_peak, low_error)
    @printf("High 2 V drive: peak %.8f V, linear discrepancy %.3e V\n", high_peak, high_error)
    @printf("First sampled nonlinear-domain exit: %.3e s (threshold %.3f V)\n",
        domain_exit_time, threshold)
    println("Linear-model validity must stop at the output-domain guard; later nonlinear samples are not certified.")
    return (; low, low_linear, high, high_linear, low_error, high_error,
        low_peak, high_peak, domain_exit_time, threshold)
end

if abspath(PROGRAM_FILE) == @__FILE__
    nonlinear_rlc_example()
end
