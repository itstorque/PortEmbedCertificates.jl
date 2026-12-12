"""
    ExactDelayData

Raw measurements and their verified de-rotation by one exact common output
delay. `core` is suitable for `certify_scattering` with independently justified
core priors. The physical causal-support assertion remains conditional on
`provenance`; it is not inferred from phase samples.
"""
struct ExactDelayData
    raw::ScatteringData
    core::ScatteringData
    delay::Float64
    provenance::String
    snapshot::String
end

"""
    ExactDelayTrace

Jump-aware, right-continuous time shift of a certified matched two-port core
step response. This is not a delayed-feedback or uncertain-delay certificate.
Only a core with a nonzero certified continuation produces a trusted wrapper;
prearrival-only certification after a failed core proof is deliberately refused.
"""
struct ExactDelayTrace
    status::Symbol
    reason::String
    delay_data::ExactDelayData
    inner::CertifiedTrace
    delay::Float64
    delay_provenance::String
    delay_radius::Float64
    source_resistance::Float64
    load_resistance::Float64
    output_port::Int
    source_direct::Interval{Float64}
    valid_until::Float64
    tolerance::Float64
    output_limit::Float64
    source_voltage::Float64
    certificate_scope::String
    snapshot::String
end

function _delay_exact_float(value, name; nonnegative=false, positive=false)
    value isa Real && !(value isa Union{Bool,Interval}) && isfinite(value) ||
        throw(ArgumentError("$name must be finite and real"))
    result = Float64(value)
    isfinite(result) && result == value ||
        throw(ArgumentError("$name must be exactly representable as Float64"))
    (!nonnegative || result >= 0) && (!positive || result > 0) ||
        throw(ArgumentError("$name has an invalid sign"))
    return result
end

function _delay_provenance(value, name)
    value isa AbstractString && !isempty(strip(value)) ||
        throw(ArgumentError("$name must be a nonempty physical-prior provenance"))
    return String(value)
end

# Memoize only type names for one digest; always traverse the current values.
_identity_io(io::IO) = IOContext(io, :pec_type_names => IdDict{Any,String}())

function _identity_type_name(io::IO, @nospecialize(T))
    names = get(io, :pec_type_names, nothing)::Union{Nothing,IdDict{Any,String}}
    names === nothing && return string(T)::String
    return _identity_type_name(names, T)
end

function _identity_type_name(names::IdDict{Any,String}, @nospecialize(T))
    name = get(names, T, nothing)
    name === nothing || return name
    name = string(T)::String
    names[T] = name
    return name
end

function _delay_write(io, value::AbstractString)
    write(io, UInt8(1), Int64(ncodeunits(value)), value)
end
_delay_write(io, value::Symbol) = _delay_write(io, string(value))
_delay_write(io, ::Nothing) = write(io, UInt8(2))
_delay_write(io, value::Bool) = write(io, UInt8(3), value)
function _delay_write(io, value::Interval)
    write(io, UInt8(4))
    write_numeric(io, value)
end
function _delay_write(io, value::Real)
    write(io, UInt8(5))
    _delay_write(io, _identity_type_name(io, typeof(value)))
    write(io, value)
end
function _delay_write(io, value::Complex)
    write(io, UInt8(6))
    _delay_write(io, real(value))
    _delay_write(io, imag(value))
end
function _delay_write(io, value::AbstractArray)
    write(io, UInt8(7), Int64(ndims(value)))
    _delay_write(io, _identity_type_name(io, eltype(value)))
    for dimension in size(value)
        write(io, Int64(dimension))
    end
    for entry in value
        _delay_write(io, entry)
    end
end
function _stable_dictionary_keys(io,value,writer)
    sort!(collect(keys(value));by=key->begin
        buffer=IOBuffer()
        key_io=IOContext(buffer, :pec_type_names => get(io, :pec_type_names, nothing))
        _delay_write(key_io,_identity_type_name(key_io,typeof(key)))
        writer(key_io,key)
        bytes2hex(take!(buffer))
    end)
end
function _delay_write(io,value::AbstractDict)
    _delay_write(io,("dictionary",_identity_type_name(io,typeof(value)),length(value)))
    for key in _stable_dictionary_keys(io,value,_delay_write)
        _delay_write(io,_identity_type_name(io,typeof(key)))
        _delay_write(io,key)
        _delay_write(io,value[key])
    end
end
function _delay_write(io, value)
    write(io, UInt8(8))
    _delay_write(io, _identity_type_name(io, typeof(value)))
    for name in fieldnames(typeof(value))
        _delay_write(io, name)
        _delay_write(io, getfield(value, name))
    end
end

function _delay_data_digest(raw, core, delay, provenance)
    buffer = IOBuffer()
    io = _identity_io(buffer)
    _delay_write(io, "PortEmbedCertificates exact common delay data v1")
    for value in (raw, core, delay, provenance)
        _delay_write(io, value)
    end
    return bytes2hex(sha256(take!(buffer)))
end

function _delay_trace_digest(trace::ExactDelayTrace)
    buffer = IOBuffer()
    io = _identity_io(buffer)
    _delay_write(io, "PortEmbedCertificates matched exact common delay trace v1")
    for name in fieldnames(ExactDelayTrace)
        name === :snapshot && continue
        _delay_write(io, name)
        _delay_write(io, getfield(trace, name))
    end
    return bytes2hex(sha256(take!(buffer)))
end

function _deembed_exact_delay_core(data::ScatteringData, delay::Float64)
    values = similar(data.s)
    radii = similar(data.radius)
    for k in eachindex(data.frequency_hz)
        phase = 2 * interval(pi) * interval(data.frequency_hz[k]) * interval(delay)
        _finite_interval(phase) ||
            throw(VerificationError("exact-delay phase enclosure overflowed"))
        rotation = complex(cos(phase), sin(phase))
        sample = complex.(interval.(real.(data.s[:, :, k])),
                          interval.(imag.(data.s[:, :, k])))
        rotated = rotation .* sample
        values[:, :, k] = complex.(mid.(real.(rotated)), mid.(imag.(rotated)))
        stored = complex.(interval.(real.(values[:, :, k])),
                          interval.(imag.(values[:, :, k])))
        rounding = norm_upper(rotated - stored)
        radii[k] = sup(interval(data.radius[k]) + interval(rounding))
        isfinite(radii[k]) ||
            throw(VerificationError("exact-delay measurement enclosure overflowed"))
    end
    return ScatteringData(data.frequency_hz, values; radius=radii, z0=data.z0)
end

"""
    deembed_exact_common_delay(data, delay; provenance)

Enclose `exp(+im*2π*f*delay)*S_meas` in new deterministic spectral-norm tubes.
Interval phase/rotation arithmetic and outward-rounded radius inflation include
all de-rotation rounding. Retain the raw/core relationship for identity checks
and replay. `delay` must be a nonnegative, exactly representable Float64 number
of seconds. Independently justify the physical causal core and its own priors.
"""
function deembed_exact_common_delay(data::ScatteringData, delay; provenance)
    tau = _delay_exact_float(delay, "delay"; nonnegative=true)
    origin = _delay_provenance(provenance, "provenance")
    core = _deembed_exact_delay_core(data, tau)
    snapshot = _delay_data_digest(data, core, tau, origin)
    return ExactDelayData(data, core, tau, origin, snapshot)
end

function verify_certificate(data::ExactDelayData)
    try
        _delay_data_digest(data.raw, data.core, data.delay, data.provenance) ==
            data.snapshot || return false
        fresh = deembed_exact_common_delay(data.raw, data.delay;
                                          provenance=data.provenance)
        return fresh.snapshot == data.snapshot
    catch error
        error isa Union{VerificationError,ArgumentError,DimensionMismatch} || rethrow()
        return false
    end
end

function _delay_same_data(a::ScatteringData, b::ScatteringData)
    return a.frequency_hz == b.frequency_hz && a.s == b.s &&
           a.radius == b.radius && a.z0 == b.z0
end

function _delay_trace_with_snapshot(status, reason, data, inner, origin, rs, rl,
                                    port, direct, horizon, tol, limit, voltage)
    scope = "conditional exact common output delay; matched resistive two-port; " *
            "zero-history constant step; right-continuous arrival; no delayed feedback"
    trace = ExactDelayTrace(status, reason, data, inner, data.delay, origin, 0.0,
        rs, rl, port, direct, horizon, tol, limit, voltage, scope, "")
    return ExactDelayTrace(status, reason, data, inner, data.delay, origin, 0.0,
        rs, rl, port, direct, horizon, tol, limit, voltage, scope,
        _delay_trace_digest(trace))
end

"""
    certify_matched_delay_step(delay_data, core_certificate, core_times;
        delay_provenance, delay_radius=0, source_voltage=0.2, output_port=2,
        source_resistance=core_certificate.model.z0[1],
        load_resistance=core_certificate.model.z0[2],
        tolerance=0.02, output_limit=Inf, centers=nothing, bound_method=:auto)

Certify an exact common output delay around a causal core with explicit core
priors. Recompute the scattering bounds and build the matched embedding here;
an arbitrary feedback embedding is not accepted. Reject nonzero delay
uncertainty and unmatched terminations.

`core_times` starts at zero and describes the undelayed continuation. Optional
`centers` are undelayed matched-core samples, not samples interpolated through
the delayed jump. For port 1 the prearrival voltage is `source_voltage/2`;
for port 2 it is zero. At arrival the inner trace is used right-continuously.
The advertised closed horizon is rounded down from `delay + inner.valid_until`.
A failed core proof yields no trusted wrapper, even before arrival.
`bound_method` is forwarded to `certify_step` and retained during replay.
"""
function certify_matched_delay_step(data::ExactDelayData,
        certificate::ScatteringCertificate, core_times;
        delay_provenance, delay_radius=0.0, source_voltage=0.2, output_port=2,
        source_resistance=nothing, load_resistance=nothing, tolerance=0.02,
        output_limit=Inf, centers=nothing, bound_method=:auto)
    _delay_exact_float(delay_radius, "delay_radius"; nonnegative=true) == 0 ||
        throw(ArgumentError("nonzero delay uncertainty is unsupported"))
    origin = _delay_provenance(delay_provenance, "delay_provenance")
    verify_certificate(data) ||
        throw(VerificationError("raw/core delay relationship was modified or failed replay"))
    size(certificate.model.D) == (2, 2) ||
        throw(ArgumentError("exact-delay stepping requires exactly two ports"))
    _delay_same_data(data.core, certificate.data) ||
        throw(ArgumentError("core certificate measurements differ from deembedded data"))
    output_port isa Integer && !(output_port isa Bool) && output_port in (1, 2) ||
        throw(ArgumentError("output_port must be 1 or 2"))
    port = Int(output_port)
    rs = _delay_exact_float(source_resistance === nothing ? certificate.model.z0[1] :
                            source_resistance, "source_resistance"; positive=true)
    rl = _delay_exact_float(load_resistance === nothing ? certificate.model.z0[2] :
                            load_resistance, "load_resistance"; positive=true)
    rs == certificate.model.z0[1] && rl == certificate.model.z0[2] ||
        throw(ArgumentError("only exactly matched terminations are supported; feedback is unsupported"))
    voltage = _delay_exact_float(source_voltage, "source_voltage")
    tol = _delay_exact_float(tolerance, "tolerance"; nonnegative=true)
    limit = output_limit === Inf ? Inf :
        _delay_exact_float(output_limit, "output_limit"; positive=true)
    _require_scattering_identity(certificate)
    fresh = certify_scattering(data.core, certificate.model, certificate.assumptions)
    embedding = resistive_embedding(certificate.model;
        source_resistance=rs, load_resistance=rl, output_port=port)
    inner = certify_step(embedding, fresh, core_times; source_voltage=voltage,
                         tolerance=tol, output_limit=limit, centers, bound_method)
    direct = port == 1 ? interval(voltage) / 2 : interval(0.0)
    status, reason, horizon = inner.status, inner.reason, 0.0
    if inner.status in (:trusted, :partial)
        prearrival = _delay_ball(direct)
        if data.delay > 0 && !_delay_ball_within(prearrival, tol, limit)
            status = :inconclusive
            reason = "prearrival source-direct ball exceeds tolerance or output validity domain"
        else
            shifted_horizon = interval(data.delay) + interval(inner.valid_until)
            _finite_interval(shifted_horizon) ||
                throw(VerificationError("delayed certificate horizon overflowed"))
            horizon = inf(shifted_horizon)
            reason = inner.status == :trusted ?
                "matched core continuation and prearrival interval certified; arrival is right-continuous" :
                "only the shifted certified core prefix is trusted; arrival is right-continuous"
        end
    else
        reason = "no delayed trace: core proof failed; prearrival-only domains are not issued: " *
                 inner.reason
    end
    return _delay_trace_with_snapshot(status, reason, data, inner, origin, rs, rl,
                                     port, direct, horizon, tol, limit, voltage)
end

function certify_matched_delay_step(data::ExactDelayData, model::RationalScattering,
        assumptions::ScatteringAssumptions, core_times; kwargs...)
    certificate = certify_scattering(data.core, model, assumptions)
    return certify_matched_delay_step(data, certificate, core_times; kwargs...)
end

function _delay_ball(enclosure::Interval)
    center = mid(enclosure)
    radius = sup(abs(enclosure - interval(center)))
    isfinite(center) && isfinite(radius) ||
        throw(VerificationError("delayed output enclosure overflowed"))
    return OutputBall(center, radius)
end

function _delay_ball_within(ball::OutputBall, tolerance, limit)
    return ball.radius <= tolerance &&
           sup(abs(interval(ball.center)) + interval(ball.radius)) <= limit
end

function _delay_shifted_enclosure(trace::CertifiedTrace, shifted::Interval)
    lo, hi = max(0.0, inf(shifted)), min(trace.valid_until, sup(shifted))
    lo <= hi || throw(UntrustedTimeError("shifted query misses the core certified prefix"))
    prefix = searchsortedlast(trace.times, trace.valid_until) - 1
    first_segment = clamp(searchsortedlast(trace.times, lo), 1, prefix)
    lower, upper = Inf, -Inf
    for j in first_segment:prefix
        trace.times[j] > hi && break
        left, right = max(lo, trace.times[j]), min(hi, trace.times[j+1])
        left <= right || continue
        alpha = (interval(left, right) - interval(trace.times[j])) /
                (interval(trace.times[j+1]) - interval(trace.times[j]))
        center = interval(trace.centers[j]) +
                 alpha * (interval(trace.centers[j+1]) - interval(trace.centers[j]))
        radius = trace.segment_radii[j]
        enclosure = center + interval(-radius, radius)
        lower, upper = min(lower, inf(enclosure)), max(upper, sup(enclosure))
    end
    isfinite(lower) && isfinite(upper) ||
        throw(VerificationError("could not enclose shifted core query"))
    return interval(lower, upper)
end

"""
    output_ball(trace::ExactDelayTrace, t)

Query the right-continuous, jump-aware delayed output. Query times must be
exactly representable Float64 reals. Subtraction is enclosed, with knot splitting
in the trusted core prefix; no rounded shifted-time point is treated as exact.
"""
function output_ball(trace::ExactDelayTrace, t::Real)
    time = _delay_exact_float(t, "query time")
    trace.status in (:trusted, :partial) && 0 <= time <= trace.valid_until ||
        throw(UntrustedTimeError("no trusted delayed output at t=$t: $(trace.reason)"))
    _delay_trace_digest(trace) == trace.snapshot &&
        trace_digest(trace.inner) == trace.inner.snapshot ||
        throw(UntrustedTimeError("delayed certificate inputs or output enclosures were modified"))
    enclosure = time < trace.delay ? trace.source_direct :
        _delay_shifted_enclosure(trace.inner, interval(time) - interval(trace.delay))
    ball = _delay_ball(enclosure)
    _delay_ball_within(ball, trace.tolerance, trace.output_limit) ||
        throw(UntrustedTimeError("shifted query rounding exceeds accuracy or output validity margin"))
    return ball
end

function output_interval(trace::ExactDelayTrace, t::Real)
    ball = output_ball(trace, t)
    return interval(ball.center) + interval(-ball.radius, ball.radius)
end

function verify_certificate(trace::ExactDelayTrace)
    try
        trace.status in (:trusted, :partial) || return false
        _delay_trace_digest(trace) == trace.snapshot || return false
        verify_certificate(trace.delay_data) && verify_certificate(trace.inner) || return false
        fresh = certify_matched_delay_step(trace.delay_data, trace.inner.scattering,
            trace.inner.times; delay_provenance=trace.delay_provenance,
            delay_radius=trace.delay_radius, source_voltage=trace.source_voltage,
            output_port=trace.output_port, source_resistance=trace.source_resistance,
            load_resistance=trace.load_resistance, tolerance=trace.tolerance,
            output_limit=trace.output_limit, centers=trace.inner.centers,
            bound_method=trace.inner.bound_method)
        return fresh.status in (:trusted, :partial) && fresh.snapshot == trace.snapshot
    catch error
        error isa Union{VerificationError,ArgumentError,DimensionMismatch} || rethrow()
        return false
    end
end
