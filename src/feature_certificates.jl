"""
Interval observation contract on physical time/state boxes. `tube_observe`
must return guaranteed, finite vector intervals enclosing *all* values.
The default assurance is `:assumed`; a callback identity/digest is not an
audit. Override `tube_observable_continuity` only with a contract that every
admitted trajectory's observation is continuous on the requested horizon.
An optional `tube_observe_rate(o,T,X,F)` encloses its total time derivative
along the physical differential inclusion; default `nothing` proves no rate.
"""
abstract type AbstractTubeObservable end

function tube_observe end
tube_observable_assurance(::AbstractTubeObservable) = :assumed
tube_observable_continuity(::AbstractTubeObservable) = false
tube_observe_rate(::AbstractTubeObservable,T,X,F) = nothing

"""
    LinearTubeObservable(C; offset=zeros(size(C,1)), labels=..., units=...)

Owned, time-independent affine observation `C*x+offset`, with exact declared
real/interval coefficients. It encloses every admitted coefficient/offset,
retains signs, and records optional labels and physical units without unit
conversion. This built-in mathematical observation is audited and continuous;
it makes no physical-validity claim about the supplied coefficients.
"""
struct LinearTubeObservable <: AbstractTubeObservable
    dimension::Int
    outputs::Int
    coefficients::Tuple{Vararg{Interval{Float64}}}
    offset::Tuple{Vararg{Interval{Float64}}}
    labels::Tuple{Vararg{String}}
    units::Tuple{Vararg{String}}
    function LinearTubeObservable(C::AbstractMatrix;
            offset=fill(0,size(C,1)),labels=["output_$i" for i in 1:size(C,1)],
            units=fill("",size(C,1)))
        m,n = size(C)
        m>0 && n>0 || throw(ArgumentError("observation matrix must be nonempty"))
        length(offset)==length(labels)==length(units)==m ||
            throw(DimensionMismatch("observation offsets, labels and units must match rows"))
        matrix = ivmatrix(C)
        all(IntervalArithmetic.isguaranteed,matrix) ||
            throw(ArgumentError("observation coefficients must be outward-guaranteed"))
        d = Tuple(_ivreal(x) for x in offset)
        all(IntervalArithmetic.isguaranteed,d) ||
            throw(ArgumentError("observation offset must be outward-guaranteed"))
        new(n,m,Tuple(matrix),d,Tuple(String.(labels)),Tuple(String.(units)))
    end
end

LinearTubeObservable(C::AbstractVector;kwargs...) =
    LinearTubeObservable(reshape(C,1,:);kwargs...)
tube_observable_assurance(::LinearTubeObservable) = :audited
tube_observable_continuity(::LinearTubeObservable) = true
function tube_observe(o::LinearTubeObservable,T,X)
    length(X)==o.dimension || throw(DimensionMismatch("observable state dimension differs"))
    return _tube_add(reshape(collect(o.coefficients),o.outputs,o.dimension)*collect(X),o.offset)
end
function tube_observe_rate(o::LinearTubeObservable,T,X,F)
    return reshape(collect(o.coefficients),o.outputs,o.dimension)*collect(F)
end

function _tube_observe_checked(o,T,X,component)
    Y = tube_observe(o,T,copy(X))
    Y isa AbstractVector && 1<=component<=length(Y) ||
        throw(DimensionMismatch("observable must return a vector containing the selected component"))
    return [begin
        y isa Interval && _finite_interval(y) && IntervalArithmetic.isguaranteed(y) ||
            throw(VerificationError("observable must return finite outward-guaranteed intervals"))
        _ivreal(y)
    end for y in Y]
end

function _tube_feature_assurance(v,o)
    assurance = tube_observable_assurance(o)
    assurance in (:assumed,:audited) ||
        throw(ArgumentError("observable assurance must be :assumed or :audited"))
    return v.assurance===:audited && assurance===:audited ? :audited : :assumed
end

function _tube_level(value,description)
    x = value isa Union{Tuple,Pair} ? _hermite_box((value,))[1] : _ivreal(value)
    IntervalArithmetic.isguaranteed(x) ||
        throw(ArgumentError("$description must be outward-guaranteed"))
    return x
end

function _tube_feature_cells(v,o,component,l,r)
    result = []
    for i in _tube_first_cell(v.cells,l;exclude_touching=true):length(v.cells)
        c = v.cells[i]
        a,b = c.segment
        a>=r && break
        p,q = max(a,l),min(b,r)
        X = _tube_cell_state(v,c,p,q)
        Y = _tube_observe_checked(o,_hermite_time_interval(p,q),X,component)[component]
        push!(result,(segment=(p,q),state=X,value=Y))
    end
    return result
end

function _tube_feature_point(v,o,component,t)
    X = _tube_state_enclosure(v,t,t)
    return _tube_observe_checked(o,_hermite_interval(t),X,component)[component]
end

function _tube_merge_times(times)
    result = Tuple{_HermiteRational,_HermiteRational}[]
    for (a,b) in times
        if !isempty(result) && a<=last(result)[2]
            p,q = pop!(result)
            push!(result,(p,max(q,b)))
        else
            push!(result,(a,b))
        end
    end
    return Tuple(result)
end

struct TubeCrossingCertificate{V,O}
    status::Symbol
    reason::String
    tube::V
    observable::O
    component::Int
    level::Interval{Float64}
    direction::Symbol
    window::Tuple{_HermiteRational,_HermiteRational}
    time_interval::Union{Nothing,Tuple{_HermiteRational,_HermiteRational}}
    existence::Bool
    uniqueness::Bool
    possible_times::Tuple
    assurance::Symbol
    snapshot::String
end

function _tube_feature_payload(c::TubeCrossingCertificate)
    return (c.status,c.reason,c.tube.snapshot,c.observable,c.component,c.level,
        c.direction,c.window,c.time_interval,c.existence,c.uniqueness,c.possible_times,c.assurance)
end

function _tube_crossing_result(status,reason,v,o,component,level,direction,window,
        timing,existence,uniqueness,possible)
    assurance = _tube_feature_assurance(v,o)
    args = (status,reason,v,o,component,level,direction,window,timing,existence,
        uniqueness,possible,assurance)
    c = TubeCrossingCertificate(args...,"")
    return TubeCrossingCertificate(args...,_tube_digest(_tube_feature_payload(c)))
end

function _tube_rate_sign(v,o,component,c,direction)
    T = _hermite_time_interval(c.segment...)
    F = _hermite_field_vector(v.field,T,c.state)
    rates = tube_observe_rate(o,T,copy(c.state),F)
    rates===nothing && return false
    rates isa AbstractVector && 1<=component<=length(rates) ||
        throw(DimensionMismatch("observable rate must contain the selected component"))
    y = rates[component]
    y isa Interval && _finite_interval(y) && IntervalArithmetic.isguaranteed(y) ||
        throw(VerificationError("observable rate must be a finite guaranteed interval"))
    return direction===:rising ? inf(y)>0 : sup(y)<0
end

"""
    certify_crossing(tube, observable; component=1, level,
        direction=:rising, window=(tube.trace.times[1],tube.trace.times[end]))

Finite-window continuous-observation threshold theorem, never a hybrid reset.
`:no_crossing` requires complete whole-cell exclusions. A
`:guaranteed_first_crossing` brackets the first directed crossing for every
admitted member by strict endpoint signs and excludes all earlier cells.
Existence is separate from uniqueness; the latter requires a strict verified
total derivative sign throughout the entire bracket. `:possible` means only
not excluded, not existence. Grazing can remain `:inconclusive`. Closed exact
rational times preserve subcell boundaries. No event-count claim is implicit.
The field-identity/public-scope guard runs once per analysis; subsequent
endpoint queries use the already-guarded binary-search path.
"""
function certify_crossing(v::ValidatedTubeTrace,o::AbstractTubeObservable;
        component=1,level,direction=:rising,
        window=(first(v.trace.times),last(v.trace.times)))
    component isa Integer && !(component isa Bool) && component>0 ||
        throw(ArgumentError("component must be a positive integer"))
    direction in (:rising,:falling) || throw(ArgumentError("direction must be :rising or :falling"))
    l,r = _tube_query_bounds(v,window)
    l<r || throw(ArgumentError("crossing window must have positive duration"))
    observable = deepcopy(o)
    threshold = _tube_level(level,"threshold")
    result(status,reason,timing=nothing,existence=false,unique=false,possible=()) =
        _tube_crossing_result(status,reason,v,observable,Int(component),threshold,
            direction,(l,r),timing,existence,unique,possible)
    tube_observable_continuity(observable)===true ||
        return result(:inconclusive,"observable continuity is not established by its contract")
    cells = _tube_feature_cells(v,observable,component,l,r)
    intersects(y) = inf(y)<=sup(threshold) && inf(threshold)<=sup(y)
    indices = findall(c->intersects(c.value),cells)
    isempty(indices) && return result(:no_crossing,
        "every whole subcell excludes every declared threshold; no equality or directed crossing occurs")
    possible = _tube_merge_times(cells[i].segment for i in indices)
    before(y) = direction===:rising ? sup(y)<inf(threshold) : inf(y)>sup(threshold)
    after(y) = direction===:rising ? inf(y)>sup(threshold) : sup(y)<inf(threshold)
    first_possible = first(indices)
    start = cells[first_possible].segment[1]
    start_value = _tube_feature_point(v,observable,component,start)
    if before(start_value)
        for j in first_possible:length(cells)
            endpoint = cells[j].segment[2]
            y = _tube_feature_point(v,observable,component,endpoint)
            if after(y)
                unique = all(_tube_rate_sign(v,observable,component,cells[k],direction)
                    for k in first_possible:j)
                return result(:guaranteed_first_crossing,
                    "strict all-family endpoint bracket plus complete earlier-cell exclusion; uniqueness requires the separately verified rate sign",
                    (start,endpoint),true,unique,possible)
            end
        end
    end
    uncertain = any(begin
        y = _tube_feature_point(v,observable,component,t)
        intersects(y) && inf(y)<sup(y)
    end for t in (l,r))
    return result(uncertain ? :possible : :inconclusive,
        "threshold contact is not excluded, but all-family directed crossing existence is unproved; grazing and absent crossings are not ruled out",
        (first(possible)[1],last(possible)[2]),false,false,possible)
end

struct TubePeakCertificate{V,O}
    status::Symbol
    reason::String
    tube::V
    observable::O
    component::Int
    window::Tuple{_HermiteRational,_HermiteRational}
    peak::Union{Nothing,Interval{Float64}}
    reference::Interval{Float64}
    overshoot::Union{Nothing,Interval{Float64}}
    possible_peak_times::Tuple
    assurance::Symbol
    correlation_caveat::String
    snapshot::String
end

function _tube_feature_payload(c::TubePeakCertificate)
    return (c.status,c.reason,c.tube.snapshot,c.observable,c.component,c.window,c.peak,
        c.reference,c.overshoot,c.possible_peak_times,c.assurance,c.correlation_caveat)
end

function _tube_peak_result(status,reason,v,o,component,window,peak,reference,overshoot,times)
    assurance = _tube_feature_assurance(v,o)
    caveat = "Boxes need not preserve parameter, state, time, or reference correlations; the reference is declared, not a proved steady state."
    args = (status,reason,v,o,component,window,peak,reference,overshoot,times,assurance,caveat)
    c = TubePeakCertificate(args...,"")
    return TubePeakCertificate(args...,_tube_digest(_tube_feature_payload(c)))
end

"""
    certify_peak(tube, observable; component=1, reference=0, window=...)

Enclose each admitted member's maximum on a finite closed window. The upper
bound covers every whole subcell; the lower bound is the maximum of certified
pointwise lower bounds at subcell endpoints and midpoints. Sampling is used
only for this valid lower bound, never for upper/exclusion proofs.
`possible_peak_times` is a conservative union, not one claimed peak time.
`overshoot=max(0,peak-reference)` is relative to the explicit scalar/interval
reference, never to an unproved end-value steady state. Correlations can be
lost conservatively. Observation continuity is required for attained maxima.
The field-identity/public-scope guard runs once per analysis, not once per
pointwise lower bound; point queries binary-search the immutable cell tuple.
"""
function certify_peak(v::ValidatedTubeTrace,o::AbstractTubeObservable;
        component=1,reference=0,window=(first(v.trace.times),last(v.trace.times)))
    component isa Integer && !(component isa Bool) && component>0 ||
        throw(ArgumentError("component must be a positive integer"))
    l,r = _tube_query_bounds(v,window)
    observable = deepcopy(o)
    ref = _tube_level(reference,"peak reference")
    result(status,reason,peak=nothing,overshoot=nothing,times=()) =
        _tube_peak_result(status,reason,v,observable,Int(component),(l,r),peak,ref,overshoot,times)
    tube_observable_continuity(observable)===true ||
        return result(:refused,"observable continuity is not established by its contract")
    cells = _tube_feature_cells(v,observable,component,l,r)
    points = l==r ? (l,) : unique([l;r;[t for c in cells for t in
        (c.segment[1],sum(c.segment)/2,c.segment[2])]])
    lower = maximum(inf(_tube_feature_point(v,observable,component,t)) for t in points)
    upper = isempty(cells) ? sup(_tube_feature_point(v,observable,component,l)) :
        maximum(sup(c.value) for c in cells)
    lower<=upper || throw(VerificationError("peak upper bound contradicts certified pointwise lows"))
    peak = interval(lower,upper)
    excess = peak-ref
    overshoot = interval(max(0.,inf(excess)),max(0.,sup(excess)))
    times = isempty(cells) ? ((l,r),) :
        _tube_merge_times(c.segment for c in cells if sup(c.value)>=lower)
    return result(:trusted,"finite-window maximum enclosed; no steady-state or unique-peak assertion",
        peak,overshoot,times)
end

function verify_certificate(c::Union{TubeCrossingCertificate,TubePeakCertificate})
    try
        _tube_digest(_tube_feature_payload(c))==c.snapshot || return false
        verify_certificate(c.tube) || return false
        fresh = if c isa TubeCrossingCertificate
            certify_crossing(c.tube,c.observable;component=c.component,level=c.level,
                direction=c.direction,window=c.window)
        else
            certify_peak(c.tube,c.observable;component=c.component,reference=c.reference,
                window=c.window)
        end
        return fresh.snapshot==c.snapshot
    catch error
        error isa _TubeExpectedError || rethrow()
        return false
    end
end
