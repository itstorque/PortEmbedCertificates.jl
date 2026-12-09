"""
Finite-horizon, zero-history common-delay feedback certificate. The scalar
center is piecewise linear; each closed cell includes physical-model,
validated numerical, interpolation and arrival-jump errors. Only the longest
prefix meeting `tolerance` is queryable. No all-time stability is asserted.
"""
struct DelayedFeedbackTrace{E<:NamedTuple}
    status::Symbol
    reason::String
    times::Vector{Float64}
    centers::Vector{Float64}
    segment_radii::Vector{Float64}
    model_radii::Vector{Float64}
    numeric_radii::Vector{Float64}
    chord_radii::Vector{Float64}
    valid_until::Float64
    tolerance::Float64
    delay_data::ExactDelayData
    scattering::ScatteringCertificate
    environment::E
    environment_provenance::String
    source_voltage::Float64
    max_echoes::Int
    max_states::Int
    snapshot::String
end

function _feedback_digest(trace::DelayedFeedbackTrace)
    io = IOBuffer()
    _delay_write(io,"PortEmbedCertificates finite-echo feedback certificate v1")
    for name in fieldnames(typeof(trace))
        name == :snapshot && continue
        _delay_write(io,name)
        _delay_write(io,getfield(trace,name))
    end
    bytes2hex(sha256(take!(io)))
end

_feedback_system(A,B,C,D) = NamedTuple{(:A,:B,:C,:D)}(_state_space_intervals(A,B,C,D))

function _feedback_series(left,right)
    nr,nl = size(right.A,1),size(left.A,1)
    _feedback_system([right.A zeros(nr,nl);left.B*right.C left.A],
        [right.B;left.B*right.D],[left.D*right.C left.C],left.D*right.D)
end

function _feedback_environment(m;A_le,B_b,B_u,C_a,D_b,D_u,L_y,J_y,K_a,K_b)
    nl = size(A_le,1)
    size(A_le)==(nl,nl) && size(B_b)==(nl,m) && size(B_u)==(nl,1) &&
        size(C_a)==(m,nl) && size(D_b)==(m,m) && size(D_u)==(m,1) &&
        size(L_y)==(1,nl) && size(J_y)==(1,1) &&
        size(K_a)==(1,m) && size(K_b)==(1,m) ||
        throw(DimensionMismatch("invalid delayed-feedback environment shapes"))
    (;A_le=ivmatrix(A_le),B_b=ivmatrix(B_b),B_u=ivmatrix(B_u),
        C_a=ivmatrix(C_a),D_b=ivmatrix(D_b),D_u=ivmatrix(D_u),
        L_y=ivmatrix(L_y),J_y=ivmatrix(J_y),K_a=ivmatrix(K_a),K_b=ivmatrix(K_b))
end

function _feedback_channels(e)
    c = e.L_y+e.K_a*e.C_a
    (_feedback_system(e.A_le,e.B_b,e.C_a,e.D_b),
     _feedback_system(e.A_le,e.B_u,e.C_a,e.D_u),
     _feedback_system(e.A_le,e.B_b,c,e.K_b+e.K_a*e.D_b),
     _feedback_system(e.A_le,e.B_u,c,e.J_y+e.K_a*e.D_u))
end

# g: L2 gain; d: feedthrough norm; h: strictly proper L2-to-L-infinity gain.
_feedback_product(a,b) = (g=a.g*b.g,d=a.d*b.d,h=a.h*b.g+a.d*b.h)
_feedback_sum(a,b) = (g=a.g+b.g,d=a.d+b.d,h=a.h+b.h)

function _feedback_norms(system)
    a,b,c,d = system
    gain = gain_witness(a,b,c,d)
    gain === nothing && return nothing
    gramian = gramian_witness(a,b)
    gramian === nothing && return nothing
    m,p = size(d)
    direct = gain_witness(zeros(0,0),zeros(0,p),zeros(m,0),d)
    direct === nothing && return nothing
    (;g=interval(gain.beta),d=interval(direct.beta),
        h=sqrt(interval(0.,max(0.,sup(trace_upper(c*gramian*transpose(c)))))))
end

function _feedback_balance(system)
    n = size(system.A,1)
    reachable = [any(x -> !_iv_exact_zero(x),system.B[i,:]) for i in 1:n]
    observable = [any(x -> !_iv_exact_zero(x),system.C[:,i]) for i in 1:n]
    for mask in (reachable,observable)
        changed = true
        while changed
            changed = false
            for i in 1:n
                mask[i] && continue
                linked = mask === reachable ? system.A[i,:] : system.A[:,i]
                if any(j -> mask[j] && !_iv_exact_zero(linked[j]),1:n)
                    mask[i] = true
                    changed = true
                end
            end
        end
    end
    kept = findall(reachable .& observable)
    system = _feedback_system(system.A[kept,kept],system.B[kept,:],
        system.C[:,kept],system.D)
    n = size(system.A,1)
    n == 0 && return system
    a,b = mid.(system.A),mid.(system.B)
    candidate = _lyap_candidate(a,b*transpose(b))
    candidate === nothing && return system
    gramian = mid.(candidate)
    scales = [isfinite(gramian[i,i]) && gramian[i,i] > 0 ?
        2.0^clamp(round(Int,log2(gramian[i,i])/2),-400,400) : 1. for i in 1:n]
    s = interval.(scales)
    _feedback_system(system.A.*transpose(s)./s,system.B./s,
        system.C.*transpose(s),system.D)
end

function _feedback_width(width)
    hi = sup(width)
    hi == 0 && return width
    quantum = 2.0^max(-1074,exponent(hi)-32)
    quantum == 0 && return width
    bucket = floor(hi/quantum)
    lo,up = max(0.,(bucket-1)*quantum),(bucket+2)*quantum
    inf(width) >= lo && isfinite(up) ? interval(lo,up) : width
end

function _feedback_nominal(system,times,arrival,voltage)
    system = _feedback_balance(system)
    a,b,c,d = system
    n = size(a,1)
    values = fill(interval(0.),length(times))
    chords = fill(interval(0.),length(times)-1)
    active = findall(t -> Rational{BigInt}(t) >= arrival,times)
    isempty(active) && return (;values,chords)
    if n == 0
        values[active] .= (d*interval(voltage))[1]
        for j in eachindex(chords)
            Rational{BigInt}(times[j]) < arrival <= Rational{BigInt}(times[j+1]) &&
                (chords[j]=abs((d*interval(voltage))[1]))
        end
        return (;values,chords)
    end
    p = stability_witness(a)
    p === nothing && return nothing
    pinv = verified_inverse(p)
    output_factor = _uniform_output_factor(c,pinv)
    forcing = b*interval(voltage)
    forcing_norm = _uniform_matrix_energy(forcing,p)
    second_factor = _uniform_output_factor(c*a*a,pinv)
    second_forcing = abs((c*a*forcing)[1])
    flow = [a b;zeros(1,n+1)]
    center,radius,previous = zeros(n,1),interval(0.),Rational{BigInt}(0)
    state_norms = zeros(length(times))
    transitions = Dict{Tuple{Float64,Float64},Matrix{Interval{Float64}}}()
    for j in active
        age = Rational{BigInt}(times[j])-arrival
        width = _ivreal(age-previous)
        scaled_width = sup(width*interval(inf_norm_upper(a)))/2
        scaled_width <= 4096 ||
            throw(ArgumentError("nominal cell needs more than 4096 validated substeps"))
        steps = max(1,ceil(Int,scaled_width))
        if sup(width) > 0
            step = _feedback_width(width/steps)
            key = (inf(step),sup(step))
            transition = get!(transitions,key) do
                verified_exp(flow,step)
            end
            for _ in 1:steps
                next = mid.(transition)*[center;voltage]
                candidate = reshape(next[1:n],n,1)
                defect = (transition*[ivmatrix(center);interval(voltage)])[1:n,:]-ivmatrix(candidate)
                radius += _uniform_matrix_energy(defect,p)
                center = candidate
            end
        end
        spread = sup(output_factor*radius)
        values[j] = (c*ivmatrix(center)+d*interval(voltage))[1]+interval(-spread,spread)
        state_norms[j] = sup(_uniform_matrix_energy(ivmatrix(center),p)+radius)
        previous = age
    end
    for j in eachindex(chords)
        left,right = Rational{BigInt}(times[j]),Rational{BigInt}(times[j+1])
        right < arrival && continue
        width = _ivreal(right-left)
        if left < arrival
            age = _ivreal(right-arrival)
            range_state = (verified_exp(flow,interval(0.,sup(age)))*
                [zeros(Interval{Float64},n,1);interval(voltage)])[1:n,:]
            dynamic_range = interval(min(sup(output_factor*age*forcing_norm),
                sup(abs((c*range_state)[1]))))
            chords[j] = abs((d*interval(voltage))[1])+2dynamic_range
        else
            state_peak = interval(state_norms[j])+width*forcing_norm
            chords[j] = width^2*(second_factor*state_peak+second_forcing)/8
        end
    end
    (;values,chords)
end

function _feedback_result(status,reason,t,centers,segments,models,numerical,chords,
        horizon,tol,data,certificate,environment,origin,voltage,max_echoes,max_states)
    trace = DelayedFeedbackTrace(status,reason,t,centers,segments,models,numerical,chords,
        horizon,tol,data,certificate,environment,origin,voltage,max_echoes,max_states,"")
    DelayedFeedbackTrace(status,reason,t,centers,segments,models,numerical,chords,
        horizon,tol,data,certificate,environment,origin,voltage,max_echoes,max_states,
        _feedback_digest(trace))
end

"""
    certify_delayed_feedback_step(delay_data, core_certificate, times;
        environment_provenance, source_voltage=0.2, tolerance=0.02,
        centers=nothing, delay_radius=0, max_echoes=128, max_states=256,
        A_le, B_b, B_u, C_a, D_b, D_u, L_y, J_y, K_a, K_b)

Certify a scalar step response of any supported real multiport core behind
one exact positive common output delay and a rational wave environment.
The equations and matrix shapes match `delayed_feedback_step`. Environment
coefficients may be real intervals; the verified witnesses must cover them.
All states and delay histories start at zero. No reciprocity, matched-load
or feedback-contraction assumption is imposed. The rational factors must have
verified stable gain/energy witnesses; only finitely many echoes are used.

The core certificate must use `delay_data.core`. Measurements, raw/core delay
binding and operator bounds are replayed. Optional simulator `centers` are
validated, not trusted as exact. Full finite cell radii remain available even
when the accuracy request only permits a prefix. Unsupported uncertain delays,
failed witnesses and exceeded resource limits are never silently approximated.
"""
function certify_delayed_feedback_step(data::ExactDelayData,
        certificate::ScatteringCertificate,times;
        environment_provenance,source_voltage=.2,tolerance=.02,centers=nothing,
        delay_radius=0.,max_echoes=128,max_states=256,environment...)
    _delay_exact_float(delay_radius,"delay_radius";nonnegative=true) == 0 ||
        throw(ArgumentError("uncertain delays are unsupported"))
    data.delay > 0 || throw(ArgumentError("feedback certificate requires a positive common delay"))
    origin = _delay_provenance(environment_provenance,"environment_provenance")
    voltage = _delay_exact_float(source_voltage,"source_voltage")
    tol = _delay_exact_float(tolerance,"tolerance";nonnegative=true)
    all(x -> x isa Integer && !(x isa Bool) && 1 <= x <= typemax(Int),(max_echoes,max_states)) ||
        throw(ArgumentError("resource limits must be positive bounded integers"))
    t = [_delay_exact_float(time,"time";nonnegative=true) for time in times]
    length(t)>=2 && first(t)==0 && all(>(0),diff(t)) ||
        throw(ArgumentError("times must increase strictly from zero with at least two points"))
    supplied = centers === nothing ? nothing :
        [_delay_exact_float(value,"center") for value in centers]
    supplied === nothing || length(supplied)==length(t) ||
        throw(ArgumentError("centers must match the time grid"))
    verify_certificate(data) ||
        throw(VerificationError("raw/core delay relationship failed replay"))
    _delay_same_data(data.core,certificate.data) ||
        throw(ArgumentError("core certificate measurements differ from deembedded data"))
    e = _feedback_environment(size(certificate.model.D,1);environment...)
    _require_scattering_identity(certificate)
    fresh = certify_scattering(data.core,certificate.model,certificate.assumptions)
    failure(reason;status=:inconclusive) = _feedback_result(status,reason,t,
        supplied === nothing ? Float64[] : supplied,Float64[],Float64[],Float64[],Float64[],
        0.,tol,data,fresh,e,origin,voltage,Int(max_echoes),Int(max_states))
    fresh.status == :bounded || return failure("core scattering proof failed: "*fresh.reason;status=fresh.status)
    delay = Rational{BigInt}(data.delay)
    count = fld(Rational{BigInt}(last(t)),delay)
    count <= max_echoes || throw(ArgumentError("finite horizon exceeds max_echoes"))
    model = fresh.model
    largest = count*(size(model.A,1)+size(e.A_le,1))+size(e.A_le,1)
    largest <= max_states || throw(ArgumentError("finite echo realization exceeds max_states"))
    core = _feedback_system(model.A,model.B,model.C,model.D)
    reflection,drive,output,direct = _feedback_channels(e)
    norms = map(_feedback_norms,(core,reflection,drive,output))
    any(isnothing,norms) && return failure("rational factor gain/energy witness failed")
    nominal_norm,reflection_norm,drive_norm,output_norm = norms
    gamma,eta,energy = interval.((fresh.gamma2,fresh.eta,fresh.gamma21))
    shifted = fresh.assumptions.shifted_residual
    if shifted !== nothing
        energy = interval(min(sup(energy),sup(interval(shifted.l2_frobenius)/sqrt(2interval(pi)))))
        peak = interval(shifted.l2_frobenius)/(2sqrt(interval(pi)*interval(shifted.sigma1)))
        gamma = interval(min(sup(gamma),sup(eta+peak)))
    end
    physical_norm = (g=min(sup(nominal_norm.g+gamma),
            fresh.assumptions.passive ? 1. : Inf),
        d=min(sup(nominal_norm.d+eta),fresh.assumptions.passive ? 1. : Inf),
        h=sup(nominal_norm.h+energy))
    physical_norm = map(interval,physical_norm)
    nominal_norm = merge(nominal_norm,(;g=interval(min(sup(nominal_norm.g),
        sup(physical_norm.g+gamma)))))
    residual_norm = (g=gamma,d=eta,h=energy)
    nominal_pair = _feedback_product(nominal_norm,drive_norm)
    error_pair = _feedback_product(residual_norm,drive_norm)
    nominal = _feedback_nominal(direct,t,Rational{BigInt}(0),voltage)
    nominal === nothing && return failure("direct environment nominal stability witness failed")
    nominal_values,chord_bounds = nominal.values,nominal.chords
    model_bounds = fill(interval(0.),length(t)-1)
    response = _feedback_series(core,drive)
    loop = _feedback_series(core,reflection)
    for k in 1:Int(count)
        arrival = k*delay
        evaluated = _feedback_nominal(_feedback_series(output,response),t,arrival,voltage)
        evaluated === nothing && return failure("echo $k nominal stability witness failed")
        nominal_values .+= evaluated.values
        chord_bounds .+= evaluated.chords
        error = _feedback_product(output_norm,error_pair)
        for j in eachindex(model_bounds)
            age = Rational{BigInt}(t[j+1])-arrival
            age < 0 && continue
            model_bounds[j] += abs(interval(voltage))*(error.d+error.h*sqrt(_ivreal(age)))
        end
        error_pair = _feedback_sum(
            _feedback_product(_feedback_product(physical_norm,reflection_norm),error_pair),
            _feedback_product(_feedback_product(residual_norm,reflection_norm),nominal_pair))
        nominal_pair = _feedback_product(_feedback_product(nominal_norm,reflection_norm),nominal_pair)
        k < count && (response=_feedback_series(loop,response))
    end
    c = supplied === nothing ? mid.(nominal_values) : supplied
    numerical = [sup(abs(value-interval(center))) for (value,center) in zip(nominal_values,c)]
    models,chords = sup.(model_bounds),sup.(chord_bounds)
    segments = [sup(model_bounds[j]+chord_bounds[j]+interval(max(numerical[j],numerical[j+1])))
        for j in eachindex(model_bounds)]
    all(isfinite,segments) || throw(VerificationError("delayed-feedback enclosure overflowed"))
    prefix = 0
    for radius in segments
        radius <= tol || break
        prefix += 1
    end
    status = prefix==length(segments) ? :trusted : prefix>0 ? :partial : :inconclusive
    reason = status==:trusted ? "all finite-echo continuous cells meet the accuracy request" :
        "finite enclosure computed; requested accuracy holds only on the recorded prefix"
    _feedback_result(status,reason,t,c,segments,models,numerical,chords,t[prefix+1],
        tol,data,fresh,e,origin,voltage,Int(max_echoes),Int(max_states))
end

function output_ball(trace::DelayedFeedbackTrace,time::Real)
    t = _delay_exact_float(time,"query time";nonnegative=true)
    trace.status in (:trusted,:partial) && 0 <= t <= trace.valid_until ||
        throw(UntrustedTimeError("no trusted delayed-feedback output at this time"))
    _feedback_digest(trace)==trace.snapshot ||
        throw(UntrustedTimeError("delayed-feedback certificate inputs or bounds were modified"))
    j = min(clamp(searchsortedlast(trace.times,t),1,length(trace.times)-1),
        searchsortedlast(trace.times,trace.valid_until)-1)
    weight = (interval(t)-interval(trace.times[j]))/
        (interval(trace.times[j+1])-interval(trace.times[j]))
    value = (1-weight)*interval(trace.centers[j])+weight*interval(trace.centers[j+1])
    center = mid(value)
    radius = sup(interval(trace.segment_radii[j])+abs(value-interval(center)))
    radius <= trace.tolerance ||
        throw(UntrustedTimeError("query rounding exhausted delayed-feedback accuracy budget"))
    OutputBall(center,radius)
end

output_interval(trace::DelayedFeedbackTrace,time::Real) = output_ball(trace,time)

function verify_certificate(trace::DelayedFeedbackTrace)
    trace.status in (:trusted,:partial) && _feedback_digest(trace)==trace.snapshot || return false
    verify_certificate(trace.delay_data) || return false
    fresh = certify_delayed_feedback_step(trace.delay_data,trace.scattering,trace.times;
        environment_provenance=trace.environment_provenance,source_voltage=trace.source_voltage,
        tolerance=trace.tolerance,centers=trace.centers,max_echoes=trace.max_echoes,
        max_states=trace.max_states,trace.environment...)
    fresh.status==trace.status && fresh.snapshot==trace.snapshot
end
