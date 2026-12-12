"""
    waveform_enclosure(source, time_interval)

Outward source range for every time and declared source-family parameter in
the requested closed interval. Native nominal callbacks alone are not evidence.
"""
function waveform_enclosure end

"""Evaluate the nominal member of an owned source family."""
function waveform_nominal end

"""Outward whole-time enclosure of the single nominal source member."""
function waveform_nominal_enclosure end

"""Retained source knots, including declared timing-envelope boundaries."""
function waveform_breakpoints end

waveform_enclosure(source::ScalarWaveform,time) = _nonlinear_source_range(source,time)
waveform_nominal(source::ScalarWaveform,time) = source_value(source,time)
function waveform_nominal_enclosure(source::ScalarWaveform,time)
    point=_waveform_exact_point_enclosure(source,time)
    point===nothing ? waveform_enclosure(source,time) : point
end
waveform_breakpoints(source::ScalarWaveform) = source.knots
_waveform_assurance(::Any) = :assumed
_waveform_continuous(::Any) = false
_waveform_zero_history(::Any) = false
_waveform_assurance(::ScalarWaveform) = :audited
_waveform_continuous(source::ScalarWaveform) =
    all(source.left[i]==source.right[i] for i in 2:length(source.knots))
_waveform_zero_history(::ScalarWaveform) = true
_waveform_difference(source,time) =
    waveform_enclosure(source,time)-waveform_nominal_enclosure(source,time)
_waveform_difference(::ScalarWaveform,time) = interval(0.)
_waveform_exact_nominal(::Any,time) = nothing

function _pwl_exact_nominal(knots,left,right,history,time)
    Q=Rational{BigInt}
    t=Q(time)
    t<Q(first(knots)) && return Q(history)
    j=findlast(k->Q(k)<=t,knots)
    (t==Q(knots[j]) || j==length(knots)) && return Q(right[j])
    Q(right[j])+(Q(left[j+1])-Q(right[j]))*
        (t-Q(knots[j]))/(Q(knots[j+1])-Q(knots[j]))
end

_waveform_exact_nominal(source::ScalarWaveform,time) =
    _pwl_exact_nominal(source.knots,source.left,source.right,0.,time)

function _waveform_exact_point_enclosure(source,time)
    T=_nl_guaranteed_real(time,"nominal source time")
    inf(T)==sup(T) || return nothing
    value=_waveform_exact_nominal(source,inf(T))
    value===nothing ? nothing : _hermite_interval(value)
end
_waveform_nominal_slope_enclosure(::Any,time) = nothing

function _pwl_slope_enclosure(knots,left,right,time)
    T=_nl_guaranteed_real(time,"source slope time range")
    lo,hi=inf(T),sup(T)
    for j in eachindex(knots)
        lo<knots[j]<=hi && left[j]!=right[j] && return nothing
    end
    slopes=Interval{Float64}[]
    (lo<first(knots) || hi>last(knots) || lo==hi==last(knots)) &&
        push!(slopes,interval(0.))
    for j in 1:length(knots)-1
        (hi<knots[j] || (lo<hi && hi==knots[j])) && continue
        lo>=knots[j+1] && continue
        push!(slopes,(interval(left[j+1])-interval(right[j]))/
            (interval(knots[j+1])-interval(knots[j])))
    end
    isempty(slopes) && throw(VerificationError("source slope partition is empty"))
    interval(minimum(inf,slopes),maximum(sup,slopes))
end

_waveform_nominal_slope_enclosure(source::ScalarWaveform,time) =
    _pwl_slope_enclosure(source.knots,source.left,source.right,time)

function _pwl_data_slope_enclosure(data,time)
    left=(data.prehistory,Base.tail(data.values)...)
    _pwl_slope_enclosure(data.times,left,data.values,time)
end

function _pwl_point_range(times,values,history,time)
    t=interval(time)
    time<first(times) && return interval(history)
    time>=last(times) && return interval(last(values))
    j=findlast(x->x<=time,times)
    a,b=interval(times[j]),interval(times[j+1])
    interval(values[j])+(interval(values[j+1])-interval(values[j]))*(t-a)/(b-a)
end

function _pwl_family_range(data,time)
    T=_nl_guaranteed_real(time,"source time range")
    shifted=T-interval(data.delay...)
    lo,hi=inf(shifted),sup(shifted)
    candidates=[_pwl_point_range(data.times,data.values,data.prehistory,lo),
        _pwl_point_range(data.times,data.values,data.prehistory,hi)]
    for (t,v) in zip(data.times,data.values)
        lo<=t<=hi && push!(candidates,interval(v))
    end
    lo<first(data.times)<=hi && push!(candidates,interval(data.prehistory))
    result=interval(minimum(inf,candidates),maximum(sup,candidates))
    _finite_interval(result) && isguaranteed(result) && decoration(result)==com ||
        throw(VerificationError("source-family range is not a finite guaranteed whole-domain interval"))
    result
end

"""
Owned finite-horizon evidence for a native, finite-rise repeating PULSE card.
Parameters retain their exact binary values; real corners and interpolation
are evaluated rationally, not by replacing their sums with rounded PWL knots.
The low level must be zero: automatic inference does not invent zero history.
"""
struct _NativePulseEvidence
    parameters::NTuple{7,Float64}
    horizon::Float64
    knots::Tuple{Vararg{Float64}}
    function _NativePulseEvidence(parameters,horizon)
        p=Tuple(_delay_exact_float(x,"native PULSE parameter") for x in parameters)
        length(p)==7 || throw(ArgumentError("native PULSE requires seven parameters"))
        low,high,delay,rise,fall,width,period=Rational{BigInt}.(p)
        iszero(low) ||
            throw(VerificationError("native PULSE has nonzero low/prehistory; supply explicit owned evidence and a zero-history policy"))
        delay>=0 && min(rise,fall,width,period)>0 ||
            throw(VerificationError("automatic native PULSE evidence requires positive finite rise, fall, width and period"))
        rise+width+fall<=period ||
            throw(VerificationError("exact native PULSE rise + width + fall exceeds period"))
        h=_delay_exact_float(horizon,"native PULSE horizon";positive=true)
        exact=_native_pulse_exact_knots(p,big(0)//big(1),Rational{BigInt}(h))
        knots=Tuple(sort!(unique!(Float64.(exact))))
        source=new(p,h,knots)
        waveform_enclosure(source,interval(0.,h))
        _waveform_nominal_slope_enclosure(source,interval(0.,h))
        source
    end
end

const _NATIVE_PULSE_MAX_CYCLES = 1024

function _native_pulse_exact_knots(parameters,lo,hi)
    _,_,delay,rise,fall,width,period=Rational{BigInt}.(parameters)
    hi<delay && return Rational{BigInt}[]
    first_cycle=max(big(0),fld(lo-delay,period))
    last_cycle=fld(hi-delay,period)
    last_cycle-first_cycle<_NATIVE_PULSE_MAX_CYCLES ||
        throw(VerificationError("native PULSE evidence exceeds its 1024-cycle resource budget; supply a shorter horizon"))
    points=Rational{BigInt}[]
    for cycle in first_cycle:last_cycle
        base=delay+cycle*period
        for offset in (zero(rise),rise,rise+width,rise+width+fall)
            point=base+offset
            lo<=point<=hi && push!(points,point)
        end
    end
    sort!(unique!(points))
end

_native_pulse_evidence(parameters,horizon) = _NativePulseEvidence(parameters,horizon)

function _native_pulse_value(parameters,time;derivative=false)
    low,high,delay,rise,fall,width,period=Rational{BigInt}.(parameters)
    time<delay && return derivative ? zero(low) : low
    phase=mod(time-delay,period)
    if phase<rise
        return derivative ? (high-low)/rise : low+(high-low)*phase/rise
    elseif phase<rise+width
        return derivative ? zero(low) : high
    elseif phase<rise+width+fall
        return derivative ? (low-high)/fall :
            high+(low-high)*(phase-rise-width)/fall
    end
    derivative ? zero(low) : low
end

function _native_pulse_partition(source,time)
    T=_nl_guaranteed_real(time,"native PULSE time range")
    sup(T)<=source.horizon ||
        throw(VerificationError("native PULSE query exceeds its retained inference horizon"))
    lo,hi=Rational{BigInt}(inf(T)),Rational{BigInt}(sup(T))
    sort!(unique!([lo;_native_pulse_exact_knots(source.parameters,lo,hi);hi]))
end

function _native_pulse_hull(values)
    result=interval(Float64,minimum(values),maximum(values))
    _finite_interval(result) && isguaranteed(result) && decoration(result)==com ||
        throw(VerificationError("native PULSE range or slope is not a finite guaranteed enclosure"))
    result
end

function waveform_enclosure(source::_NativePulseEvidence,time)
    points=_native_pulse_partition(source,time)
    _native_pulse_hull([_native_pulse_value(source.parameters,t) for t in points])
end
waveform_nominal_enclosure(source::_NativePulseEvidence,time) =
    waveform_enclosure(source,time)
_waveform_exact_nominal(source::_NativePulseEvidence,time) =
    _native_pulse_value(source.parameters,Rational{BigInt}(time))
function waveform_nominal(source::_NativePulseEvidence,time)
    t=_delay_exact_float(time,"native PULSE nominal time")
    t<=source.horizon ||
        throw(VerificationError("native PULSE nominal query exceeds its retained inference horizon"))
    Float64(_native_pulse_value(source.parameters,Rational{BigInt}(t)))
end
waveform_breakpoints(source::_NativePulseEvidence) = source.knots
_waveform_assurance(::_NativePulseEvidence) = :audited
_waveform_continuous(::_NativePulseEvidence) = true
_waveform_zero_history(::_NativePulseEvidence) = true
_waveform_difference(::_NativePulseEvidence,time) = interval(0.)
function _waveform_nominal_slope_enclosure(source::_NativePulseEvidence,time)
    points=_native_pulse_partition(source,time)
    rates=[_native_pulse_value(source.parameters,t;derivative=true) for t in points]
    append!(rates,(_native_pulse_value(source.parameters,(a+b)/2;derivative=true)
        for (a,b) in zip(points[1:end-1],points[2:end])))
    _native_pulse_hull(rates)
end
