"""
    ScalarWaveform(knots, left, right)
    ScalarWaveform(knots, values)

Immutable evidence for a causal scalar source waveform. Units follow its
embedding (volts in the terminal adapter; volts or amperes in a native network).
Knots are finite,
strictly increasing, exactly representable Float64 seconds, starting at zero.
On `(knots[j], knots[j+1])` the mathematical source is the affine interpolant
from `right[j]` to `left[j+1]`. At a knot its default value is `right[j]`;
`left[j]` specifies its left limit. Zero prehistory requires `left[1] == 0`.
After the final knot the source holds its final right value.

The two-argument form is continuous at positive knots and permits a step at
zero. The three-argument form also represents actual discontinuous pulses.
All values must be finite, real, exactly representable Float64 numbers.
Input arrays are copied into immutable tuples, not retained as evidence.
"""
struct ScalarWaveform{N}
    knots::NTuple{N,Float64}
    left::NTuple{N,Float64}
    right::NTuple{N,Float64}
    function ScalarWaveform(knots, left, right)
        t = Tuple(_delay_exact_float(x,"source knot";nonnegative=true) for x in knots)
        l = Tuple(_delay_exact_float(x,"left source value") for x in left)
        r = Tuple(_delay_exact_float(x,"right source value") for x in right)
        length(t) >= 2 && first(t) == 0 && all(>(0),diff(collect(t))) ||
            throw(ArgumentError("source knots must increase strictly from zero"))
        length(l) == length(r) == length(t) ||
            throw(DimensionMismatch("one left and right value is required per source knot"))
        first(l) == 0 ||
            throw(ArgumentError("the left source value at zero must be zero (zero prehistory)"))
        new{length(t)}(t,l,r)
    end
end

function ScalarWaveform(knots, values)
    v = [_delay_exact_float(x,"source value") for x in values]
    isempty(v) && throw(ArgumentError("source values must not be empty"))
    left = copy(v)
    left[1] = 0.
    ScalarWaveform(knots,left,v)
end

function _waveform_value(source::ScalarWaveform,t::Float64,side::Symbol=:right)
    t < 0 && return interval(0.)
    j = findlast(k -> k <= t,source.knots)
    if source.knots[j] == t
        return interval(side === :left ? source.left[j] : source.right[j])
    end
    j == length(source.knots) && return interval(source.right[end])
    alpha = (interval(t)-interval(source.knots[j]))/
            (interval(source.knots[j+1])-interval(source.knots[j]))
    u = interval(source.right[j])
    u+alpha*(interval(source.left[j+1])-u)
end

"""
    source_value(source::ScalarWaveform, t; side=:right)

Evaluate the source, with `side=:left` selecting the left limit at a knot.
The default is right-continuous, including at zero and the final knot.
Negative times return zero. Off-knot affine evaluation is rounded to Float64;
certification uses an interval enclosure of the exact affine law instead.
Nonfinite or inexactly representable query times and other sides are rejected.
"""
function source_value(source::ScalarWaveform,t::Real;side=:right)
    side in (:left,:right) || throw(ArgumentError("side must be :left or :right"))
    time = _delay_exact_float(t,"source query time")
    mid(_waveform_value(source,time,side))
end

"""
    CertifiedWaveformTrace

Finite-horizon, zero-history scalar waveform certificate returned by
[`certify_waveform`](@ref). At knots, `left_centers` and `right_centers` have
separate balls. Open cells interpolate `right_centers[j]` to
`left_centers[j+1]`, with `segment_radii` covering the entire cell.
`valid_until` is the longest **closed, grid-aligned** trusted prefix; both
sides of its endpoint must pass accuracy and output-domain guards.

`source_energy` bounds the cumulative integral of the source coordinate squared,
`source_peak` the cumulative absolute peak, and `source_slopes` the absolute
cell slopes. `numerical_left/right` enclose discrepancy from validated nominal
values, including simulator and right-limit reconstruction error.
`right_reconstructed` identifies algebraically reconstructed native samples.
All inputs, enclosures and provenance are identity-checked on query and replay.
Only `:trusted` or `:partial` traces permit queries.
"""
struct CertifiedWaveformTrace
    status::Symbol
    reason::String
    source::ScalarWaveform
    times::Vector{Float64}
    left_centers::Vector{Float64}
    right_centers::Vector{Float64}
    left_radii::Vector{Float64}
    right_radii::Vector{Float64}
    segment_radii::Vector{Float64}
    numerical_left::Vector{Float64}
    numerical_right::Vector{Float64}
    interpolation_radii::Vector{Float64}
    model_radii::Vector{Float64}
    source_energy::Vector{Float64}
    source_peak::Vector{Float64}
    source_slopes::Vector{Float64}
    valid_until::Float64
    tolerance::Float64
    output_limit::Float64
    beta::Float64
    beta_u::Float64
    loop_margin::Float64
    scattering::AbstractScatteringCertificate
    embedding::Embedding
    center_provenance::String
    right_reconstructed::Vector{Bool}
    snapshot::String
end

function _waveform_digest(trace::CertifiedWaveformTrace)
    io = IOBuffer()
    _delay_write(io,"PortEmbedCertificates scalar waveform trace v1")
    for name in fieldnames(CertifiedWaveformTrace)
        name === :snapshot && continue
        _delay_write(io,getfield(trace,name))
    end
    bytes2hex(sha256(take!(io)))
end

function _waveform_seal(args...)
    trace = CertifiedWaveformTrace(args...,"")
    CertifiedWaveformTrace(args...,_waveform_digest(trace))
end

function _waveform_failure(status,reason,source,t,l,r,tol,limit,sc,e,origin,reconstructed)
    _waveform_seal(status,reason,source,copy(t),copy(l),copy(r),
        Float64[],Float64[],Float64[],Float64[],Float64[],Float64[],Float64[],
        Float64[],Float64[],Float64[],0.,tol,limit,Inf,Inf,Inf,sc,e,origin,
        copy(reconstructed))
end

function _waveform_times(source::ScalarWaveform,times)
    t = [_delay_exact_float(x,"sample time";nonnegative=true) for x in times]
    length(t) >= 2 && first(t) == 0 && all(>(0),diff(t)) ||
        throw(ArgumentError("times must increase strictly from zero and include two points"))
    all(k -> k > last(t) || k in t,source.knots) ||
        throw(ArgumentError("every source knot within the horizon must be a center time"))
    t
end

function _waveform_centers(values,n,name)
    values === nothing && throw(ArgumentError("$name are required; nominal centers must be supplied"))
    v = [_delay_exact_float(x,name) for x in values]
    length(v) == n || throw(DimensionMismatch("$name must match the time grid"))
    v
end

function _waveform_source_bounds(source,t)
    energy,peak = interval(0.),interval(0.)
    energies,peaks,slopes = Float64[0.],Float64[],Float64[]
    peak = max(abs(_waveform_value(source,0.,:left)),
               abs(_waveform_value(source,0.,:right)))
    push!(peaks,sup(peak))
    for j in 1:length(t)-1
        h = interval(t[j+1])-interval(t[j])
        u,v = _waveform_value(source,t[j],:right),_waveform_value(source,t[j+1],:left)
        # Integral of the square of the exact affine source on this cell.
        cell_energy = h*(u^2+u*v+v^2)/3
        energy += interval(0.,max(0.,sup(cell_energy)))
        peak = interval(max(sup(peak),sup(abs(u)),sup(abs(v)),
            sup(abs(_waveform_value(source,t[j+1],:right)))))
        push!(energies,sup(energy))
        push!(peaks,sup(peak))
        push!(slopes,sup(abs((v-u)/h)))
    end
    all(isfinite,energies) && all(isfinite,peaks) && all(isfinite,slopes) ||
        throw(VerificationError("source energy, peak or slope enclosure overflowed"))
    energies,peaks,slopes
end

function _waveform_nominal(e,source,t)
    n = size(e.A,1)
    flow = zeros(Interval{Float64},n+2,n+2)
    flow[1:n,1:n] = e.A
    flow[1:n,n+1] = vec(e.Bu)
    flow[n+1,n+2] = interval(1.)
    state = zeros(Interval{Float64},n)
    left,right = Interval{Float64}[],Interval{Float64}[]
    for j in eachindex(t)
        push!(left,(e.Ly*state)[1]+e.Jy[1]*_waveform_value(source,t[j],:left))
        push!(right,(e.Ly*state)[1]+e.Jy[1]*_waveform_value(source,t[j],:right))
        j == length(t) && break
        h = interval(t[j+1])-interval(t[j])
        u = _waveform_value(source,t[j],:right)
        slope = (_waveform_value(source,t[j+1],:left)-u)/h
        state = (verified_exp(flow,h)*[state;u;slope])[1:n]
    end
    all(_finite_interval,left) && all(_finite_interval,right) ||
        throw(VerificationError("validated affine-input propagation overflowed"))
    left,right
end

function _waveform_model_bounds(e,sc,witness,gu,forcing,energy,peak)
    root = sqrt(interval(0.,energy))
    a_energy = interval(forcing.beta)*root/(1-witness.margin)
    w_energy = interval(sc.gamma2)*a_energy
    wave_dynamic = sqrt(interval(0.,max(0.,sup(trace_upper(e.Ca*witness.gw*e.Ca')))))
    nominal_dynamic = sqrt(interval(0.,max(0.,sup(trace_upper(e.Ca*gu*e.Ca')))))
    nominal_peak = nominal_dynamic*root+interval(norm_upper(e.Dau))*interval(peak)
    a_peak = (nominal_peak+wave_dynamic*w_energy+
        interval(norm_upper(e.Daw))*interval(sc.gamma21)*a_energy)/(1-witness.algebraic)
    w_peak = interval(sc.eta)*a_peak+interval(sc.gamma21)*a_energy
    interval(quadratic_upper(e.Ly,witness.gw))*w_energy+interval(norm_upper(e.Ky))*w_peak
end

_waveform_within(center,radius,tolerance,limit) =
    radius <= tolerance && sup(abs(interval(center))+interval(radius)) <= limit

function _waveform_proof(e,sc,source,t,l,r,tol,limit,origin,reconstructed)
    witness = _step_witness(e,sc)
    witness.success || return _waveform_failure(:inconclusive,witness.reason,
        source,t,l,r,tol,limit,sc,e,origin,reconstructed)
    forcing = gain_witness(e.A,e.Bu,e.Ca,e.Dau)
    forcing === nothing && return _waveform_failure(:inconclusive,
        "known source channel has no verified bounded-real witness",
        source,t,l,r,tol,limit,sc,e,origin,reconstructed)
    gu = gramian_witness(e.A,e.Bu)
    gu === nothing && return _waveform_failure(:inconclusive,
        "known source channel has no verified state Gramian",
        source,t,l,r,tol,limit,sc,e,origin,reconstructed)
    energies,peaks,slopes = _waveform_source_bounds(source,t)
    yl,yr = _waveform_nominal(e,source,t)
    nl = [sup(abs(yl[j]-interval(l[j]))) for j in eachindex(t)]
    nr = [sup(abs(yr[j]-interval(r[j]))) for j in eachindex(t)]
    model = [sup(_waveform_model_bounds(e,sc,witness,gu,forcing,energies[j],peaks[j]))
             for j in eachindex(t)]
    lr = [sup(interval(model[j])+interval(nl[j])) for j in eachindex(t)]
    rr = [sup(interval(model[j])+interval(nr[j])) for j in eachindex(t)]
    lr[1] = nl[1] # Zero prehistory is exact, even when the source jumps at zero.
    interpolation,segments = Float64[],Float64[]
    state_factor = sqrt(interval(0.,max(0.,sup(trace_upper(gu)))))
    for j in 1:length(t)-1
        h = interval(t[j+1])-interval(t[j])
        state_bound = state_factor*sqrt(interval(0.,energies[j+1]))
        source_peak = max(sup(abs(_waveform_value(source,t[j],:right))),
                          sup(abs(_waveform_value(source,t[j+1],:left))))
        second = interval(norm_upper(e.Ly*e.A*e.A))*state_bound+
                 interval(norm_upper(e.Ly*e.A*e.Bu))*interval(source_peak)+
                 interval(norm_upper(e.Ly*e.Bu))*interval(slopes[j])
        chord = h^2*second/8
        push!(interpolation,sup(chord))
        push!(segments,sup(interval(model[j+1])+chord+interval(max(nr[j],nl[j+1]))))
    end
    all(isfinite,[lr;rr;segments;model]) ||
        throw(VerificationError("waveform output enclosure overflowed"))
    prefix = 0
    if _waveform_within(l[1],lr[1],tol,limit) && _waveform_within(r[1],rr[1],tol,limit)
        for j in eachindex(segments)
            _waveform_within(max(abs(r[j]),abs(l[j+1])),segments[j],tol,limit) &&
                _waveform_within(l[j+1],lr[j+1],tol,limit) &&
                _waveform_within(r[j+1],rr[j+1],tol,limit) || break
            prefix = j
        end
    end
    status = prefix == length(segments) ? :trusted : prefix > 0 ? :partial : :inconclusive
    reason = status === :trusted ?
        "all cells and both sides of every endpoint meet accuracy and output-domain guards" :
        status === :partial ? "only the stated closed grid-aligned prefix meets both guards" :
        "no nonzero closed grid-aligned prefix meets accuracy and output-domain guards"
    _waveform_seal(status,reason,source,copy(t),copy(l),copy(r),lr,rr,segments,nl,nr,
        interpolation,model,energies,peaks,slopes,t[prefix+1],tol,limit,
        witness.gain.beta,forcing.beta,sup(witness.margin),sc,e,origin,copy(reconstructed))
end

"""
    certify_waveform(embedding, certificate, source::ScalarWaveform, times;
        left_centers, right_centers, tolerance=0.02, output_limit=Inf,
        center_provenance="supplied nominal samples", right_reconstructed=nothing)

Certify a finite-horizon, zero-history scalar response in a bound rational
`Embedding`. Supply finite nominal center values for **both** sides of every
time, and include every source knot within the horizon in `times`. No simulator
or arbitrary callable is silently treated as source evidence. The native
[`certify_circuitdynamics_waveform`](@ref) adapter produces CircuitDynamics
centers and merges source corners automatically.

The proof revalidates scattering evidence and uses verified residual/source
L2 gains, Gramians, affine-input exponentials and smooth-cell chord errors.
It never adds independent persistent step error balls. Numerical discrepancy
is included, not assumed small. Both sides of a jump, including an endpoint
jump, must pass the guards before its closed prefix is trusted.

`right_reconstructed` is optional Boolean audit metadata, not trusted evidence.
Exact delays, multiple sources/outputs, arbitrary callables and all-time
nonconstant-input bounds are unsupported here. Failed sufficient witnesses
return an inconclusive trace; invalid inputs or changed identities throw.
"""
function certify_waveform(e::Embedding,certificate::AbstractScatteringCertificate,
        source::ScalarWaveform,times;left_centers=nothing,right_centers=nothing,
        tolerance=.02,output_limit=Inf,center_provenance="supplied nominal samples",
        right_reconstructed=nothing)
    t = _waveform_times(source,times)
    l = _waveform_centers(left_centers,length(t),"left centers")
    r = _waveform_centers(right_centers,length(t),"right centers")
    tol = _delay_exact_float(tolerance,"tolerance";nonnegative=true)
    limit = output_limit === Inf ? Inf :
        _delay_exact_float(output_limit,"output_limit";positive=true)
    origin = _delay_provenance(center_provenance,"center provenance")
    reconstructed = right_reconstructed === nothing ? fill(false,length(t)) :
        collect(right_reconstructed)
    length(reconstructed) == length(t) && all(x -> x isa Bool,reconstructed) ||
        throw(ArgumentError("right_reconstructed must contain one Boolean per time"))
    flags = Vector{Bool}(reconstructed)
    _require_scattering_identity(certificate)
    _require_embedding_identity(e,certificate)
    sc = _replay_scattering(certificate)
    sc.status === :bounded || return _waveform_failure(sc.status,sc.reason,
        source,t,l,r,tol,limit,sc,e,origin,flags)
    trace = try
        _waveform_proof(e,sc,source,t,l,r,tol,limit,origin,flags)
    catch error
        error isa VerificationError || rethrow()
        _waveform_failure(:inconclusive,error.message,source,t,l,r,tol,limit,sc,e,origin,flags)
    end
    _require_scattering_identity(certificate)
    _require_embedding_identity(e,certificate)
    trace
end

function certify_waveform(e::Embedding,certificate::AbstractScatteringCertificate,source,times;kwargs...)
    throw(ArgumentError("certification requires immutable ScalarWaveform source evidence, not a callable"))
end

function _require_waveform_identity(trace)
    try
        _waveform_digest(trace) == trace.snapshot ||
            throw(VerificationError("waveform proof inputs, centers, radii or metadata changed"))
        _require_scattering_identity(trace.scattering)
        _require_embedding_identity(trace.embedding,trace.scattering)
    catch error
        error isa Union{VerificationError,ArgumentError,DimensionMismatch} || rethrow()
        throw(UntrustedTimeError("waveform certificate identity failed: $(sprint(showerror,error))"))
    end
end

"""
    output_ball(trace::CertifiedWaveformTrace, t; side=:right)

Return a rigorous scalar `OutputBall` on the closed trusted prefix. At a knot
`:left` and `:right` select separate one-sided balls; at zero `:left` is the
zero-prehistory value. Off knots, both sides use the same smooth-cell chord.
No chord crosses a source discontinuity. Query rounding is enclosed and may
cause an additional fail-closed refusal at an exact accuracy/domain margin.
"""
function output_ball(trace::CertifiedWaveformTrace,t::Real;side=:right)
    side in (:left,:right) || throw(ArgumentError("side must be :left or :right"))
    time = _delay_exact_float(t,"query time")
    _require_waveform_identity(trace)
    trace.status in (:trusted,:partial) && 0 <= time <= trace.valid_until ||
        throw(UntrustedTimeError("no trusted waveform output at t=$time: $(trace.reason)"))
    j = searchsortedlast(trace.times,time)
    if trace.times[j] == time
        center = side === :left ? trace.left_centers[j] : trace.right_centers[j]
        radius = side === :left ? trace.left_radii[j] : trace.right_radii[j]
    else
        alpha = (interval(time)-interval(trace.times[j]))/
                (interval(trace.times[j+1])-interval(trace.times[j]))
        enclosure = (1-alpha)*interval(trace.right_centers[j])+
                    alpha*interval(trace.left_centers[j+1])
        center = mid(enclosure)
        radius = sup(interval(trace.segment_radii[j])+abs(enclosure-interval(center)))
    end
    _waveform_within(center,radius,trace.tolerance,trace.output_limit) ||
        throw(UntrustedTimeError("query rounding exceeds accuracy or output-domain margin"))
    OutputBall(center,radius)
end

"""
    output_interval(trace::CertifiedWaveformTrace, t; side=:right)

Return the interval corresponding to [`output_ball`](@ref), with identical
one-sided, identity and trusted-prefix semantics.
"""
function output_interval(trace::CertifiedWaveformTrace,t::Real;side=:right)
    ball = output_ball(trace,t;side)
    interval(ball.center)+interval(-ball.radius,ball.radius)
end

"""
    verify_certificate(trace::CertifiedWaveformTrace) -> Bool

Check all stored identities, recertify scattering evidence and independently
replay the finite-horizon proof using the immutable source schedule and stored
nominal centers. Return false on mutation, failed witnesses or changed bounds.
This is in-memory replay, not executable-object serialization.
"""
function verify_certificate(trace::CertifiedWaveformTrace)
    try
        trace.status in (:trusted,:partial) || return false
        _require_waveform_identity(trace)
        fresh = certify_waveform(trace.embedding,trace.scattering,trace.source,trace.times;
            left_centers=trace.left_centers,right_centers=trace.right_centers,
            tolerance=trace.tolerance,output_limit=trace.output_limit,
            center_provenance=trace.center_provenance,right_reconstructed=trace.right_reconstructed)
        fresh.status in (:trusted,:partial) && fresh.snapshot == trace.snapshot
    catch error
        error isa Union{VerificationError,UntrustedTimeError,ArgumentError,DimensionMismatch} || rethrow()
        false
    end
end
