import IntervalArithmetic

const _StampRational = Rational{BigInt}
const _STAMP_MAX_UNKNOWNS = 512
const _STAMP_MAX_ELEMENTS = 4096
const _STAMP_MAX_RATIONAL_BITS = 65536

_stamp_refuse(message) = throw(PortEmbedCertificates.VerificationError(message))

function _stamp_bounded_rational(value::_StampRational)
    max(ndigits(numerator(value); base=2), ndigits(denominator(value); base=2)) <=
        _STAMP_MAX_RATIONAL_BITS ||
        _stamp_refuse("native exact stamping exceeded its rational-complexity bound")
    return value
end

# Native incidence constants are Float64. A bare Rational would promote their
# quotients to BigFloat; this closed arithmetic type forbids that escape.
struct _ExactStamp <: Real
    value::_StampRational
    _ExactStamp(value::_StampRational) = new(_stamp_bounded_rational(value))
end
_ExactStamp(value::_ExactStamp) = value
function _ExactStamp(value::Real)
    value isa Union{Integer,AbstractFloat,Rational} && isfinite(value) ||
        _stamp_refuse("unsupported scalar in native exact stamping")
    return _ExactStamp(_StampRational(value))
end
Base.convert(::Type{_ExactStamp}, value::_ExactStamp) = value
Base.convert(::Type{_ExactStamp}, value::Real) = _ExactStamp(value)
Base.promote_rule(::Type{_ExactStamp}, ::Type{T}) where {T<:Real} = _ExactStamp
Base.promote_rule(::Type{T}, ::Type{_ExactStamp}) where {T<:Real} = _ExactStamp
Base.promote_rule(::Type{_ExactStamp}, ::Type{_ExactStamp}) = _ExactStamp
Base.zero(::Type{_ExactStamp}) = _ExactStamp(zero(_StampRational))
Base.one(::Type{_ExactStamp}) = _ExactStamp(one(_StampRational))
Base.zero(::_ExactStamp) = zero(_ExactStamp)
Base.one(::_ExactStamp) = one(_ExactStamp)
Base.float(::Type{_ExactStamp}) = _ExactStamp
Base.float(value::_ExactStamp) = value
Base.isfinite(::_ExactStamp) = true
Base.isnan(::_ExactStamp) = false
Base.isinf(::_ExactStamp) = false
Base.iszero(value::_ExactStamp) = iszero(value.value)
Base.isone(value::_ExactStamp) = isone(value.value)
Base.real(value::_ExactStamp) = value
Base.imag(::_ExactStamp) = zero(_ExactStamp)
Base.conj(value::_ExactStamp) = value
Base.:+(value::_ExactStamp) = value
Base.:-(value::_ExactStamp) = _ExactStamp(-value.value)
Base.:+(a::_ExactStamp, b::_ExactStamp) = _ExactStamp(a.value + b.value)
Base.:-(a::_ExactStamp, b::_ExactStamp) = _ExactStamp(a.value - b.value)
Base.:*(a::_ExactStamp, b::_ExactStamp) = _ExactStamp(a.value * b.value)
Base.:/(a::_ExactStamp, b::_ExactStamp) = _ExactStamp(a.value / b.value)
Base.:(==)(a::_ExactStamp, b::_ExactStamp) = a.value == b.value
Base.isless(a::_ExactStamp, b::_ExactStamp) = isless(a.value, b.value)
Base.:<(a::_ExactStamp, b::_ExactStamp) = a.value < b.value
Base.:<=(a::_ExactStamp, b::_ExactStamp) = a.value <= b.value
Base.abs(value::_ExactStamp) = _ExactStamp(abs(value.value))
Base.abs2(value::_ExactStamp) = value * value
Base.sign(value::_ExactStamp) = _ExactStamp(sign(value.value))
Base.hash(value::_ExactStamp, seed::UInt) = hash(value.value, seed)
function Base.sqrt(value::_ExactStamp)
    value.value >= 0 || _stamp_refuse("negative square root in native exact stamping")
    p, q = isqrt(numerator(value.value)), isqrt(denominator(value.value))
    p*p == numerator(value.value) && q*q == denominator(value.value) ||
        _stamp_refuse("native exact stamping needs a nonrepresentable square root")
    return _ExactStamp(p//q)
end
Base.convert(::Type{T}, ::_ExactStamp) where {T<:AbstractFloat} =
    _stamp_refuse("native exact stamping attempted an inexact floating conversion")

struct _LinearStampKernel{N,ET<:Tuple,KT<:Tuple}
    E::ET
    K::KT
end

function (kernel::_LinearStampKernel{N})(z, parameters) where N
    # Multiplication preserves the native dual/affine-tracer scalar type.
    q = map(i -> sum(kernel.E[i + (j-1)*N] * z[j] for j in 1:N), 1:N)
    f = map(i -> sum(kernel.K[i + (j-1)*N] * z[j] for j in 1:N), 1:N)
    return q, f
end

_linear_component_native_name(binding::PortEmbedCertificates.LinearComponentBinding) =
    startswith(binding.name, "x") ? binding.name : "x_" * binding.name

"""
Construct only our own homogeneous tuple-backed native kernel, requesting
complete native linear folding. No caller-supplied Julia kernel is accepted.
"""
function _linear_component_instance(binding::PortEmbedCertificates.LinearComponentBinding)
    component = binding.component
    n = length(component.terminals) + length(component.states)
    e, k = getfield(component, :_E), getfield(component, :_K)
    kernel = _LinearStampKernel{n,typeof(e),typeof(k)}(e, k)
    device = CircuitDynamics.TerminalDevice(component.name, component.terminals, kernel;
        states=component.states, linear=true, energy=:unverified)
    return CircuitDynamics.device_instance(device, _linear_component_native_name(binding);
        terminals=collect(binding.terminals), reservoir="linear_stamp:" * binding.name)
end

function _stamp_primitive_snapshot(netlist::CircuitDynamics.Netlist)
    length(netlist.elements) <= _STAMP_MAX_ELEMENTS ||
        _stamp_refuse("native verified stamping supports at most $_STAMP_MAX_ELEMENTS primitives")
    supported = (:R, :L, :C, :V, :I, :E, :F, :G, :H)
    for element in netlist.elements
        element.kind in supported || _stamp_refuse(
            "unsupported primitive $(element.kind): verified stamping permits R/L/C/V/I/E/F/G/H only; K mutual coupling and T delays are unsupported")
        for value in (element.value, element.dc, real(element.ac), imag(element.ac), element.delay)
            try
                PortEmbedCertificates._linear_stamp_float(value)
            catch error
                error isa ArgumentError || rethrow()
                _stamp_refuse("native primitive coefficients must be finite and exactly Float64-representable")
            end
        end
    end
    elements = CircuitDynamics.NetlistElement{_ExactStamp}.(netlist.elements)
    return CircuitDynamics.Netlist(elements; ports=copy(netlist.ports), title=netlist.title)
end

function _stamp_native_compile(netlist)
    CircuitDynamics.compile_netlist(netlist)
end

function _stamp_environment_structure(compiled, netlist, bindings)
    compiled isa CircuitDynamics.CompiledNonlinearCircuit ||
        _stamp_refuse("verified stamps require a native CompiledNonlinearCircuit")
    n = length(compiled.unknown_names)
    0 < n <= _STAMP_MAX_UNKNOWNS ||
        _stamp_refuse("verified stamping needs 1:$_STAMP_MAX_UNKNOWNS native unknowns")
    nodes = Set{String}()
    for element in netlist.elements, node in CircuitDynamics._element_nodes(element)
        node == "0" || push!(nodes, node)
    end
    for binding in bindings, node in binding.terminals
        node == "0" || push!(nodes, node)
    end
    expected_size = length(nodes) + count(CircuitDynamics._has_branch, netlist.elements) +
        sum(length(binding.component.states) for binding in bindings; init=0)
    expected_size <= _STAMP_MAX_UNKNOWNS ||
        _stamp_refuse("supplied topology exceeds the verified native unknown bound")
    allunique(compiled.unknown_names) ||
        _stamp_refuse("native unknown names must be unique")
    isempty(compiled.assembly.groups) ||
        _stamp_refuse("native environment contains runtime device groups; complete linear folding is required")
    isempty(compiled.linear_blocks) && isempty(compiled.multiports) && isempty(compiled.blocks) ||
        _stamp_refuse("native environment contains unsupported blocks or multiports")
    length(compiled.devices) == length(bindings) == length(compiled.instances) ||
        _stamp_refuse("all additional native instances must be supplied LinearComponentBindings")
    names = [_linear_component_native_name(binding) for binding in bindings]
    allunique(names) || _stamp_refuse("linear component binding names collide after native normalization")
    devices = Dict(block.instance.name => block for block in compiled.devices)
    Set(keys(devices)) == Set(names) ||
        _stamp_refuse("native devices do not match the supplied linear component bindings")
    lookup = Dict(name => i for (i, name) in enumerate(compiled.unknown_names))
    for binding in bindings
        name = _linear_component_native_name(binding)
        block = devices[name]
        device = block.instance.implementation
        component = binding.component
        width = length(component.terminals) + length(component.states)
        e, k = getfield(component, :_E), getfield(component, :_K)
        device isa CircuitDynamics.TerminalDevice &&
            typeof(device.kernel) === _LinearStampKernel{width,typeof(e),typeof(k)} &&
            device.kernel.E === e && device.kernel.K === k &&
            device.terminals == component.terminals &&
            Tuple(s.name for s in device.states) == component.states &&
            isempty(device.parameters) && device.jacobian === nothing &&
            device.limiter === nothing &&
            Tuple(block.instance.terminals) == binding.terminals ||
            _stamp_refuse("native instance $name is not the supplied immutable linear component")
        CircuitDynamics.device_linearity(device) === :linear ||
            _stamp_refuse("native linear component $name was not completely folded")
        columns = [node == "0" ? 0 : get(lookup, "v:" * node, -1) for node in binding.terminals]
        states = [get(lookup, "$name.$state", -1) for state in component.states]
        expected = vcat(columns, states)
        all(>=(0), expected) && block.cols == block.rows == expected &&
            block.states == states ||
            _stamp_refuse("native local/global coordinates for $name do not match its explicit binding")
    end
    # Replay native numerical compilation for mutation detection only, never as
    # evidence for ideal physical coefficients or rounded reciprocal stamps.
    instances = [_linear_component_instance(binding) for binding in bindings]
    expected = CircuitDynamics.compile_nonlinear(CircuitDynamics.ModelAssembly(
        CircuitDynamics.ModelRegistry(), netlist; instances))
    compiled.unknown_names == expected.unknown_names &&
        compiled.row_names == expected.row_names &&
        compiled.nodes == expected.nodes && compiled.branches == expected.branches &&
        compiled.E == expected.E && compiled.K == expected.K &&
        compiled.source_stamps == expected.source_stamps ||
        _stamp_refuse("native environment operators/order differ from the supplied netlist and bindings")
    return lookup, devices
end

"""
    _verified_environment_stamps(compiled_env, base_netlist, component_bindings)

Export the ideal physical descriptor in `compiled_env.unknown_names` order.
Native generic-scalar `compile_netlist` supplies all primitive stamps; our
closed exact rational scalar prevents Float64 incidence constants from
silently converting reciprocal arithmetic to BigFloat. Custom components are
stamped from immutable laws using validated native local/global coordinates.

Return `(; E::Matrix{Rational{BigInt}}, K::Matrix{Interval{Float64}},
source_stamps, diagnostics)`. Source vectors are exact rational directions.
Numeric enclosure flags are diagnostic only: a native rounded operator is
not the proof definition of a physical component.
"""
function _verified_environment_stamps(compiled_env, base_netlist, component_bindings)
    base_netlist isa CircuitDynamics.Netlist ||
        _stamp_refuse("native verified stamping requires a flat primitive Netlist")
    bindings = collect(component_bindings)
    all(binding -> binding isa PortEmbedCertificates.LinearComponentBinding, bindings) ||
        _stamp_refuse("additional instances must be LinearComponentBindings, not arbitrary TerminalDevices")
    length(bindings) <= _STAMP_MAX_UNKNOWNS ||
        _stamp_refuse("too many linear component bindings")
    exact_netlist = _stamp_primitive_snapshot(base_netlist)
    lookup, devices = _stamp_environment_structure(compiled_env, base_netlist, bindings)
    primitive = _stamp_native_compile(exact_netlist)
    names = vcat("v:" .* primitive.nodes, "i:" .* primitive.branches)
    indices = [get(lookup, name, 0) for name in names]
    all(>(0), indices) || _stamp_refuse("primitive unknowns are missing from the native environment")
    n = length(compiled_env.unknown_names)
    e = zeros(_StampRational, n, n)
    k = zeros(_StampRational, n, n)
    for j in eachindex(indices), i in eachindex(indices)
        e[indices[i], indices[j]] = primitive.E[i, j].value
        k[indices[i], indices[j]] = primitive.K[i, j].value
    end
    sources = Dict{String,Vector{_StampRational}}()
    for (name, direction) in primitive.source_stamps
        all(x -> x in (-1.0, 0.0, 1.0), direction) ||
            _stamp_refuse("native source direction is not an exact signed incidence")
        stamp = zeros(_StampRational, n)
        stamp[indices] = _StampRational.(direction)
        sources[name] = stamp
    end
    for binding in bindings
        block = devices[_linear_component_native_name(binding)]
        component = binding.component
        local_e, local_k = getfield(component, :_E), getfield(component, :_K)
        width = length(block.cols)
        for j in 1:width, i in 1:width
            row, col = block.rows[i], block.cols[j]
            (row == 0 || col == 0) && continue
            e[row, col] = _stamp_bounded_rational(e[row, col] +
                _StampRational(local_e[i + (j-1)*width]))
            k[row, col] = _stamp_bounded_rational(k[row, col] +
                _StampRational(local_k[i + (j-1)*width]))
        end
    end
    interval_k = IntervalArithmetic.interval.(Float64, k)
    interval_e = IntervalArithmetic.interval.(Float64, e)
    all(PortEmbedCertificates._finite_interval, interval_k) &&
        all(PortEmbedCertificates._finite_interval, interval_e) ||
        _stamp_refuse("ideal native stamps exceed the finite Float64 interval range")
    contains(interval, value) = IntervalArithmetic.inf(interval) <= value <= IntervalArithmetic.sup(interval)
    diagnostics = (;
        numeric_E_enclosed=all(contains(interval_e[i], compiled_env.E[i]) for i in eachindex(e)),
        numeric_K_enclosed=all(contains(interval_k[i], compiled_env.K[i]) for i in eachindex(k)),
        primitive_kinds=Tuple(sort!(unique(element.kind for element in base_netlist.elements))),
        unknown_names=Tuple(compiled_env.unknown_names),
        coefficient_semantics=:ideal_stored_component_laws)
    return (; E=e, K=interval_k, source_stamps=sources, diagnostics)
end
