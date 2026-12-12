const _HermiteRational = Rational{BigInt}

function _hermite_rational(x, description)
    x isa Union{Integer,AbstractFloat,Rational} && !(x isa Bool) && isfinite(x) ||
        throw(ArgumentError("$description must be a finite real scalar"))
    return _HermiteRational(x)
end

function _hermite_snapshot(x, description)
    q = _hermite_rational(x, description)
    f = Float64(x)
    isfinite(f) && _HermiteRational(f) == q ||
        throw(ArgumentError("$description must be exactly Float64-representable"))
    return f
end

"""
    HermiteTrace(times, states, rates; left_rates=rates, right_rates=rates,
                 provenance="endpoint snapshots", resets=())
    HermiteTrace(times, states; left_rates, right_rates, kwargs...)

Owned piecewise cubic reconstruction of independent differential coordinates.
Columns of `states`, `left_rates` and `right_rates` correspond to `times`.
Cell `j` uses `states[:,j:j+1]`, `right_rates[:,j]` and
`left_rates[:,j+1]`. Thus state is continuous but its rate may jump at a knot.
The unused exterior rates do not describe an extension outside the horizon.

Snapshots are finite, exactly binary-representable real numbers. They define
an exact mathematical polynomial, not a polynomial formed with rounded
floating-point coefficient arithmetic. Rational Bernstein coefficients avoid
loss of endpoint identities and division by a rounded tiny cell width.
Rates are arbitrary *candidates*: no solver derivative or exact-solution rate
assumption is made. The reconstruction is globally absolutely continuous on
its finite horizon. State jumps, resets and non-differential coordinates are
unsupported; no local radius update is substituted for a global jump term.
"""
struct HermiteTrace
    times::Tuple{Vararg{Float64}}
    dimension::Int
    _states::Tuple{Vararg{Float64}}
    _left_rates::Tuple{Vararg{Float64}}
    _right_rates::Tuple{Vararg{Float64}}
    _controls::Tuple{Vararg{_HermiteRational}}
    provenance::String
    function HermiteTrace(times, states::AbstractMatrix, rates::AbstractMatrix;
            left_rates=rates, right_rates=rates, provenance="endpoint snapshots",
            resets=(), coordinates=:independent_differential)
        isempty(resets) || throw(ArgumentError("Hermite state resets are unsupported"))
        coordinates === :independent_differential ||
            throw(ArgumentError("Hermite coordinates must be independent differential states"))
        t = Tuple(_hermite_snapshot(x, "Hermite time") for x in times)
        length(t) >= 2 && all(t[j] < t[j+1] for j in 1:length(t)-1) ||
            throw(ArgumentError("Hermite times must be finite and strictly increasing"))
        n, m = size(states)
        n > 0 && m == length(t) ||
            throw(DimensionMismatch("states must have one column per time and at least one row"))
        size(rates) == size(left_rates) == size(right_rates) == size(states) ||
            throw(DimensionMismatch("state and sided rate snapshot shapes must agree"))
        provenance isa AbstractString && !isempty(strip(provenance)) ||
            throw(ArgumentError("Hermite provenance must be explicit"))
        x = Tuple(_hermite_snapshot(v, "Hermite state") for v in states)
        l = Tuple(_hermite_snapshot(v, "Hermite left rate") for v in left_rates)
        r = Tuple(_hermite_snapshot(v, "Hermite right rate") for v in right_rates)
        b = _HermiteRational[]
        for j in 1:m-1
            h = _HermiteRational(t[j+1]) - _HermiteRational(t[j])
            for i in 1:n
                a, z = _HermiteRational(x[i+(j-1)*n]), _HermiteRational(x[i+j*n])
                d, e = _HermiteRational(r[i+(j-1)*n]), _HermiteRational(l[i+j*n])
                append!(b, (a, a+h*d/3, z-h*e/3, z))
            end
        end
        new(t, n, x, l, r, Tuple(b), String(provenance))
    end
end

HermiteTrace(times, states::AbstractMatrix; left_rates, right_rates, kwargs...) =
    HermiteTrace(times, states, right_rates; left_rates, right_rates, kwargs...)

function Base.getproperty(h::HermiteTrace, name::Symbol)
    if name in (:states, :left_rates, :right_rates)
        field = name === :states ? :_states : name === :left_rates ? :_left_rates : :_right_rates
        return reshape(collect(getfield(h, field)), h.dimension, length(h.times))
    end
    return getfield(h, name)
end

Base.propertynames(::HermiteTrace, private::Bool=false) = private ?
    fieldnames(HermiteTrace) : (:times, :dimension, :states, :left_rates, :right_rates, :provenance)

function _hermite_interval(q::_HermiteRational)
    x = interval(Float64, q)
    _finite_interval(x) || throw(VerificationError("Hermite enclosure exceeds finite interval range"))
    return x
end

function _hermite_cell(h::HermiteTrace, cell::Integer)
    1 <= cell < length(h.times) || throw(BoundsError(h.times, cell))
    a, b = _HermiteRational(h.times[cell]), _HermiteRational(h.times[cell+1])
    return a, b
end

function _hermite_segment(h, cell, subinterval)
    a, b = _hermite_cell(h, cell)
    subinterval === nothing && return a, b
    if subinterval isa Interval
        l, r = inf(subinterval), sup(subinterval)
    elseif subinterval isa Union{Tuple,AbstractVector} && length(subinterval) == 2
        l, r = subinterval
    else
        throw(ArgumentError("subinterval must be an interval or a pair of physical times"))
    end
    l, r = _hermite_rational(l, "subinterval time"), _hermite_rational(r, "subinterval time")
    a <= l <= r <= b || throw(ArgumentError("subinterval must lie inside its Hermite cell"))
    return l, r
end

function _hermite_controls(h, cell, row, derivative)
    k = ((cell-1)*h.dimension+row-1)*4
    b = ntuple(j -> h._controls[k+j], 4)
    derivative || return b
    a, z = _hermite_cell(h, cell)
    return ntuple(j -> 3*(b[j+1]-b[j])/(z-a), 3)
end

# Exact de Casteljau restriction. No floating cancellation is used to establish
# an endpoint value, a rate, or a zero defect.
function _hermite_split(b, s)
    work = collect(b)
    left, right = [first(work)], [last(work)]
    while length(work) > 1
        work = [(1-s)*work[j]+s*work[j+1] for j in 1:length(work)-1]
        push!(left, first(work))
        pushfirst!(right, last(work))
    end
    return Tuple(left), Tuple(right)
end

function _hermite_restrict(b, l, r)
    l == r && return (last(first(_hermite_split(b, l))),)
    r == 1 || (b = first(_hermite_split(b, r)))
    l == 0 && return b
    return last(_hermite_split(b, l/r))
end

"""
    _hermite_power_coefficients(h, cell, row; subinterval=nothing, derivative=false)

Exact `Rational{BigInt}` power coefficients in ascending degree for one
Hermite coordinate, on the full cell or its exact restricted `[a,b]`.
The variable is `s=(t-a)/(b-a)` on a nondegenerate interval. With
`derivative=true`, the polynomial is the actual physical-time derivative
`h'(t)`, not the derivative with respect to `s`. A point restriction returns
the single exact point value (or physical derivative). No floating-point
coefficient construction or sampled polynomial fitting is used.
"""
function _hermite_power_coefficients(h::HermiteTrace,cell::Integer,row::Integer;
        subinterval=nothing,derivative::Bool=false)
    1<=row<=h.dimension || throw(BoundsError(1:h.dimension,row))
    a,b = _hermite_segment(h,cell,subinterval)
    l,r = _hermite_cell(h,cell)
    controls = _hermite_restrict(_hermite_controls(h,cell,row,derivative),
        (a-l)/(r-l),(b-l)/(r-l))
    degree = length(controls)-1
    return ntuple(degree+1) do index
        k = index-1
        binomial(degree,k)*sum((-1)^(k-j)*binomial(k,j)*controls[j+1] for j in 0:k)
    end
end

function _hermite_range(h, cell, a, b, derivative)
    l, r = _hermite_cell(h, cell)
    u, v = (a-l)/(r-l), (b-l)/(r-l)
    return [begin
        controls = _hermite_restrict(_hermite_controls(h, cell, i, derivative), u, v)
        lo, hi = _hermite_interval(minimum(controls)), _hermite_interval(maximum(controls))
        interval(inf(lo), sup(hi))
    end for i in 1:h.dimension]
end

"""
    hermite_range(trace, cell; subinterval=nothing)
    hermite_derivative_range(trace, cell; subinterval=nothing)

Outward value / true polynomial derivative enclosure over an entire closed
cell, or the specified physical-time subinterval. Bernstein convex-hull bounds
are used, with exact rational restriction before outward conversion.
"""
function hermite_range(h::HermiteTrace, cell::Integer; subinterval=nothing)
    a, b = _hermite_segment(h, cell, subinterval)
    return _hermite_range(h, cell, a, b, false)
end

"""
    hermite_derivative_range(trace, cell; subinterval=nothing)

Outward enclosure of the true polynomial derivative on a closed cell or
physical-time subinterval, using exact rational Bernstein restriction.
"""
function hermite_derivative_range(h::HermiteTrace, cell::Integer; subinterval=nothing)
    a, b = _hermite_segment(h, cell, subinterval)
    return _hermite_range(h, cell, a, b, true)
end

function _hermite_query_cell(h, t, side)
    side in (:left, :right) || throw(ArgumentError("side must be :left or :right"))
    q = _hermite_rational(t, "Hermite query time")
    h.times[1] <= q <= h.times[end] || throw(ArgumentError("query lies outside Hermite horizon"))
    j = findlast(t -> t <= q, h.times)
    side === :left && j > 1 && q == h.times[j] && (j -= 1)
    return min(j, length(h.times)-1), q
end

"""Enclose the exact reconstructed state at a physical time."""
function hermite_value(h::HermiteTrace, t::Real; side=:right)
    cell, q = _hermite_query_cell(h, t, side)
    return _hermite_range(h, cell, q, q, false)
end

"""
Enclose the true derivative of the reconstruction. At an interior knot,
`side` selects the adjacent cell. Horizon endpoints use the interior limit.
"""
function hermite_derivative(h::HermiteTrace, t::Real; side=:right)
    cell, q = _hermite_query_cell(h, t, side)
    return _hermite_range(h, cell, q, q, true)
end

"""
Extension contract for enclosing *nominal reduced ODE* fields. An audited
adapter implements `hermite_field_value(field,T,X)`,
`hermite_field_jacobian(field,T,X)`, `hermite_field_domain(field)`,
`hermite_field_provenance(field)` and `hermite_field_assurance(field)`.
The value/Jacobian must enclose all times/states in the supplied boxes;
the law must be continuous in state and locally Lipschitz on a neighborhood
of its declared domain, piecewise continuous in time. No resets are covered.
This contract contains no physical scattering/model-uncertainty bound.
"""
abstract type AbstractHermiteField end

hermite_field_assurance(::AbstractHermiteField) = :assumed
hermite_field_breakpoints(::AbstractHermiteField) = ()

function _hermite_box(domain)
    return Tuple(begin
        entry isa Tuple && length(entry) != 2 &&
            throw(ArgumentError("each field-domain pair must have exactly two endpoints"))
        x = entry isa Union{Tuple,Pair} ? interval(first(entry), last(entry)) : _ivreal(entry)
        _finite_interval(x) || throw(ArgumentError("field domain must be a finite nonempty box"))
        x
    end for entry in domain)
end

"""
    DeclaredHermiteField(value_bound, jacobian_bound; domain, provenance,
                        trusted_bounds=false)

Explicitly trusted assumptions, **not audited built-in evidence**: callbacks
must give outward enclosures and the law must satisfy `AbstractHermiteField`'s
regularity contract. In particular, callback purity, hidden global state and
the correctness of user-authored Jacobians cannot be established by executing
callbacks or by AD. Returned certificates retain `assurance == :assumed`.
Native audited adapters should use their own `AbstractHermiteField` subtype.

By default both callbacks must return finite, outward-guaranteed interval
entries. Ordinary floating-point results are not silently wrapped as exact
field values. `trusted_bounds=true` explicitly assumes that returned real
scalars or non-guaranteed intervals already enclose *all* rounding,
truncation and domain errors; this is a trusted bound route, not a computed
roundoff proof. It can never upgrade assurance to `:audited`.
"""
struct DeclaredHermiteField{F,J} <: AbstractHermiteField
    value_bound::F
    jacobian_bound::J
    domain::Tuple{Vararg{Interval{Float64}}}
    provenance::String
    trusted_bounds::Bool
    function DeclaredHermiteField(f, j; domain, provenance, trusted_bounds::Bool=false)
        provenance isa AbstractString && !isempty(strip(provenance)) ||
            throw(ArgumentError("field assumption provenance must be explicit"))
        d = _hermite_box(domain)
        isempty(d) && throw(ArgumentError("field domain must have at least one coordinate"))
        new{typeof(f),typeof(j)}(f, j, d, String(provenance), trusted_bounds)
    end
end

hermite_field_value(f::DeclaredHermiteField, t, x) = f.value_bound(t, x)
hermite_field_jacobian(f::DeclaredHermiteField, t, x) = f.jacobian_bound(t, x)
hermite_field_domain(f::DeclaredHermiteField) = f.domain
hermite_field_provenance(f::DeclaredHermiteField) = f.provenance

_hermite_trusted_bounds(::AbstractHermiteField) = false
_hermite_trusted_bounds(f::DeclaredHermiteField) = f.trusted_bounds

function _hermite_field_entry(field, value, description)
    trusted = _hermite_trusted_bounds(field)
    if value isa Interval
        _finite_interval(value) ||
            throw(VerificationError("$description returned a nonfinite or empty interval"))
        (trusted || IntervalArithmetic.isguaranteed(value)) ||
            throw(VerificationError("$description returned a non-guaranteed interval; use outward interval arithmetic or an explicit trusted bound contract"))
    elseif !trusted
        throw(VerificationError("$description returned an ordinary scalar; finite outward intervals or an explicit trusted bound contract are required"))
    end
    return _ivreal(value)
end

function _hermite_inside(x, d)
    length(x) == length(d) || throw(DimensionMismatch("field domain dimension differs from trace"))
    return all(inf(d[i]) <= inf(x[i]) && sup(x[i]) <= sup(d[i]) for i in eachindex(x))
end

function _hermite_field_vector(field, t, x)
    y = hermite_field_value(field, t, copy(x))
    y isa AbstractVector && length(y) == length(x) ||
        throw(DimensionMismatch("nominal field enclosure must be a vector of state dimension"))
    return [_hermite_field_entry(field,v,"nominal field") for v in y]
end

function _hermite_field_matrix(field, t, x)
    j = hermite_field_jacobian(field, t, copy(x))
    j isa AbstractMatrix && size(j) == (length(x), length(x)) ||
        throw(DimensionMismatch("nominal Jacobian enclosure must be square with state dimension"))
    return [_hermite_field_entry(field,v,"nominal Jacobian") for v in j]
end

function _hermite_time_interval(a, b)
    return interval(inf(_hermite_interval(a)), sup(_hermite_interval(b)))
end

"""
    _hermite_residual_enclosure(field,h,cell,a,b,H,D)

Enclose `F(t,h(t))-h'(t)` on the entire exact subcell `[a,b]`. `H` and `D`
already enclose the reconstruction and its physical-time derivative there.
The default is exactly the ordinary whole-box field enclosure minus `D`.
Owned field adapters may specialize this hook to preserve exact polynomial
cancellation; a specialization must enclose the same whole physical family
and cannot upgrade the field's assurance or replace its domain contract.
"""
function _hermite_residual_enclosure(field::AbstractHermiteField,h,cell,a,b,H,D)
    return _hermite_field_vector(field,_hermite_time_interval(a,b),H)-D
end

function _hermite_checked_residual(field,h,cell,a,b,H,D)
    residual = _hermite_residual_enclosure(field,h,cell,a,b,H,D)
    residual isa AbstractVector && length(residual)==h.dimension ||
        throw(DimensionMismatch("Hermite residual enclosure must be a vector of state dimension"))
    return [_hermite_field_entry(field,value,"Hermite residual") for value in residual]
end

struct HermiteDefectCell
    cell::Int
    segment::Tuple{_HermiteRational,_HermiteRational}
    state::Tuple{Vararg{Interval{Float64}}}
    derivative::Tuple{Vararg{Interval{Float64}}}
    defect::Tuple{Vararg{Interval{Float64}}}
end

"""
Owned whole-horizon nominal reconstruction-defect evidence, independent of
whether a numerical contraction/tube proof succeeds. Replay checks all cells.
This is not itself an IVP solution enclosure or physical-model certificate.
"""
struct HermiteDefectEvidence{F}
    trace::HermiteTrace
    field::F
    cells::Tuple{Vararg{HermiteDefectCell}}
    assurance::Symbol
    provenance::String
    subdivisions::Int
end

function _hermite_defect_cell(h, field, domain, cell, a, b)
    x, dx = _hermite_range(h, cell, a, b, false), _hermite_range(h, cell, a, b, true)
    _hermite_inside(x, domain) ||
        throw(VerificationError("whole-cell Hermite reconstruction is outside the nominal field domain"))
    residual = _hermite_checked_residual(field,h,cell,a,b,x,dx)
    return HermiteDefectCell(cell, (a,b), Tuple(x), Tuple(dx), Tuple(-residual))
end

function _hermite_subdivisions(subdivisions)
    subdivisions isa Integer && !(subdivisions isa Bool) && 1 <= subdivisions <= 1_000_000 ||
        throw(ArgumentError("subdivisions must be an integer in 1:1000000"))
    return Int(subdivisions)
end

function _hermite_field_contract(h, field)
    assurance = hermite_field_assurance(field)
    assurance in (:assumed, :audited) ||
        throw(ArgumentError("field assurance must be :assumed or :audited"))
    domain = _hermite_box(hermite_field_domain(field))
    length(domain) == h.dimension || throw(DimensionMismatch("field and trace dimensions differ"))
    provenance = hermite_field_provenance(field)
    provenance isa AbstractString && !isempty(strip(provenance)) ||
        throw(ArgumentError("field provenance must be explicit"))
    for t in hermite_field_breakpoints(field)
        q = _hermite_rational(t, "field breakpoint")
        if h.times[1] < q < h.times[end] && !(q in h.times)
            throw(ArgumentError("every interior field breakpoint must be a Hermite knot"))
        end
    end
    return domain, assurance, String(provenance)
end

"""
    hermite_defect(trace, field::AbstractHermiteField; subdivisions=1)

Enclose `h'(t)-f(t,h(t))` on every entire (sub)cell, not only at samples.
This is a continuous nominal defect, not an integration LTE estimate and not
physical S uncertainty. Subdivision can reduce dependency overestimation.
"""
function hermite_defect(h::HermiteTrace, field::AbstractHermiteField; subdivisions=1)
    count = _hermite_subdivisions(subdivisions)
    domain, assurance, provenance = _hermite_field_contract(h, field)
    cells = HermiteDefectCell[]
    for cell in 1:length(h.times)-1
        a, b = _hermite_cell(h, cell)
        for k in 0:count-1
            push!(cells, _hermite_defect_cell(h, field, domain, cell,
                a+(b-a)*k/count, a+(b-a)*(k+1)/count))
        end
    end
    return HermiteDefectEvidence(h,field,Tuple(cells),assurance,provenance,count)
end

function _hermite_metric(metric, n)
    p = metric isa UniformScaling ? Matrix{Float64}(metric, n, n) : metric
    p isa AbstractMatrix && size(p) == (n,n) ||
        throw(DimensionMismatch("metric must be one constant n by n SPD matrix"))
    q = [_hermite_rational(v, "metric entry") for v in p]
    q = reshape(q, n, n)
    q == transpose(q) || throw(ArgumentError("Hermite metric must be exactly symmetric"))
    pi = ivmatrix(q)
    verified_spd(pi) || throw(VerificationError("Hermite metric positive definiteness was not verified"))
    inverse = verified_inverse(pi)
    extents = Tuple(begin
        sup(inverse[i,i]) >= 0 || throw(VerificationError("invalid inverse-metric diagonal"))
        sup(sqrt(interval(0.,max(0.,sup(inverse[i,i])))))
    end for i in 1:n)
    return q, pi, extents
end

function _hermite_pnorm(p, x)
    v = collect(x)
    q = (transpose(v)*p*v)
    upper = sup(q)
    isfinite(upper) && upper >= 0 ||
        throw(VerificationError("nonfinite P-metric defect bound"))
    return sup(sqrt(interval(0.,upper)))
end

function _hermite_psd(a)
    s = _symmetric_hull(a)
    verified_spd(s) && return true
    # Weak diagonal dominance also proves PSD, including an exactly zero slack.
    return all(begin
        margin = s[i,i]
        for j in axes(s,2)
            i == j || (margin -= abs(s[i,j]))
        end
        inf(margin) >= 0
    end for i in axes(s,1))
end

function _hermite_log_norm(p, j; candidate=nothing)
    s = p*j + transpose(j)*p
    if candidate !== nothing
        mu = _hermite_snapshot(candidate, "logarithmic norm bound")
        _hermite_psd(2*interval(mu)*p-s) ||
            throw(VerificationError("declared logarithmic norm bound was not verified on the whole tube"))
        return mu
    end
    pm, sm = _midpoint_matrix(p), _midpoint_matrix(s)
    mu = try
        maximum(eigen(Symmetric(sm/2), Symmetric(pm)).values)
    catch error
        error isa Union{LinearAlgebra.LAPACKException,LinearAlgebra.PosDefException} || rethrow()
        0.0
    end
    isfinite(mu) || throw(VerificationError("nonfinite logarithmic norm candidate"))
    step = max(8eps(max(1.,abs(mu))), 1e-12*max(1.,abs(mu)))
    for attempt in 1:64
        _hermite_psd(2*interval(mu)*p-s) && return mu
        mu = sup(interval(mu)+interval(step))
        step *= 2
        isfinite(mu) && isfinite(step) || break
    end
    throw(VerificationError("whole-tube logarithmic norm inequality could not be verified"))
end

function _hermite_radius(r, delta, mu, duration)
    iszero(r) && iszero(delta) && return 0.
    h = _hermite_interval(duration)
    a = interval(mu)*h
    growth = exp(a)
    integral = iszero(mu) ? h : expm1(a)/interval(mu)
    answer = sup(growth*interval(r)+interval(delta)*integral)
    isfinite(answer) && answer >= 0 ||
        throw(VerificationError("continuous numerical-radius propagation overflowed"))
    return answer
end

function _hermite_inflate(x, extents, radius)
    return [x[i] + interval(-1.,1.)*interval(extents[i])*interval(radius) for i in eachindex(x)]
end

function _hermite_domain_radius(x, d, extents)
    return minimum(begin
        l = (interval(inf(x[i]))-interval(inf(d[i])))/interval(extents[i])
        r = (interval(sup(d[i]))-interval(sup(x[i])))/interval(extents[i])
        max(0., min(inf(l),inf(r)))
    end for i in eachindex(x))
end

struct HermiteCellWitness
    reconstruction::HermiteDefectCell
    tube::Tuple{Vararg{Interval{Float64}}}
    jacobian::Tuple{Vararg{Interval{Float64}}}
    lognorm_bound::Float64
    defect_bound::Float64
    radius_start::Float64
    radius_end::Float64
    radius_whole::Float64
    tube_radius::Float64
    attempts::Int
end

"""
Numerical validation of one nominal initial-value problem, conditional on its
declared field contract and initial P-radius. `:trusted` covers the requested
horizon; `:partial` only the closed prefix `valid_until_exact`; `:refused`
covers no nontrivial time interval. No physical-model/S uncertainty is included.
All witnesses and snapshot arrays are owned immutable tuples.
"""
struct HermiteValidation{F}
    status::Symbol
    reason::String
    trace::HermiteTrace
    field::F
    assurance::Symbol
    provenance::String
    metric::Tuple{Vararg{_HermiteRational}}
    coordinate_extents::Tuple{Vararg{Float64}}
    initial_radius::Float64
    cells::Tuple{Vararg{HermiteCellWitness}}
    valid_until_exact::_HermiteRational
    subdivisions::Int
    tube_radius::Union{Nothing,Float64}
    lognorm_bound::Union{Nothing,Float64}
    max_iterations::Int
end

function _hermite_validate_cell(h, field, domain, p, extents, cell, a, b, r0,
        fixed_radius, lognorm_bound, max_iterations)
    defect = _hermite_defect_cell(h, field, domain, cell, a, b)
    delta = _hermite_pnorm(p, defect.defect)
    center = collect(defect.state)
    capacity = _hermite_domain_radius(center, domain, extents)
    seed = sup(interval(r0)+_hermite_interval(b-a)*interval(delta))
    isfinite(seed) || throw(VerificationError("numerical-radius initial candidate overflowed"))
    radius = if fixed_radius === nothing
        iszero(seed) ? 0. : min(nextfloat(2seed), capacity)
    else
        fixed_radius
    end
    for attempt in 1:max_iterations
        tube = _hermite_inflate(center, extents, radius)
        _hermite_inside(tube, domain) ||
            throw(VerificationError("whole-cell numerical tube exceeds the declared field domain"))
        j = _hermite_field_matrix(field, _hermite_time_interval(a,b), tube)
        mu = _hermite_log_norm(p,j;candidate=lognorm_bound)
        endpoint = _hermite_radius(r0,delta,mu,b-a)
        whole = max(r0,endpoint)
        # The scalar comparison solution is monotone for constant mu and delta.
        # A strict whole-cell inclusion closes the continuation argument.
        if whole < radius || (iszero(radius) && iszero(r0) && iszero(delta))
            return HermiteCellWitness(defect,Tuple(tube),Tuple(j),mu,delta,
                r0,endpoint,whole,radius,attempt)
        end
        fixed_radius === nothing ||
            throw(VerificationError(
                "whole-cell numerical-radius self-consistency failed: required $whole < candidate $radius"))
        target = nextfloat(2whole)
        isfinite(target) ||
            throw(VerificationError("numerical tube radius overflowed"))
        next = min(target,capacity)
        next > radius ||
            throw(VerificationError(
                "domain margin is insufficient for whole-cell numerical self-consistency: required $whole, available $capacity"))
        radius = next
    end
    throw(VerificationError("whole-cell numerical self-consistency iteration budget exhausted"))
end

"""
    validate_hermite_trace(trace, field; metric=I, initial_radius=0,
        subdivisions=1, tube_radius=nothing, lognorm_bound=nothing,
        max_iterations=16, metric_changes=(), resets=())

A-posteriori *continuous-time* nominal validation. It verifies SPD `P` and
`J'P+PJ <= 2mu*P` on an entire candidate tube, bounds the continuous Hermite
defect in the P norm, and integrates `r' = mu*r + delta` with outward
arithmetic. The entire cell, not merely its endpoints, must fit a
self-consistent tube contained in the field domain. A nonidentity metric can
certify nonnormal stable dynamics without a Euclidean Lipschitz blowup.

`initial_radius` is explicit evidence about the nominal initial state.
The field's regularity/enclosure contract remains an explicit assumption for
`DeclaredHermiteField`; numerical success cannot upgrade it to audited
evidence. Only one constant metric and continuous states are supported.
Refusals return a reason and already verified prefix, never extrapolated
success. Change the nominal solver or subdivision settings explicitly.
"""
function validate_hermite_trace(h::HermiteTrace, field::AbstractHermiteField;
        metric=I, initial_radius=0., subdivisions=1, tube_radius=nothing,
        lognorm_bound=nothing, max_iterations=16, metric_changes=(), resets=())
    isempty(metric_changes) || throw(ArgumentError("Hermite metric changes are not supported"))
    isempty(resets) || throw(ArgumentError("Hermite reset validation is not supported"))
    count = _hermite_subdivisions(subdivisions)
    max_iterations isa Integer && !(max_iterations isa Bool) && 1 <= max_iterations <= 1024 ||
        throw(ArgumentError("max_iterations must lie in 1:1024"))
    r0 = _hermite_snapshot(initial_radius,"initial P-radius")
    r0 >= 0 || throw(ArgumentError("initial P-radius must be nonnegative"))
    radius = tube_radius === nothing ? nothing : _hermite_snapshot(tube_radius,"tube P-radius")
    radius === nothing || radius >= 0 || throw(ArgumentError("tube P-radius must be nonnegative"))
    mu = lognorm_bound === nothing ? nothing : _hermite_snapshot(lognorm_bound,"lognorm bound")
    domain, assurance, provenance = _hermite_field_contract(h,field)
    q, p, extents = _hermite_metric(metric,h.dimension)
    cells = HermiteCellWitness[]
    valid = _HermiteRational(first(h.times))
    reason = "continuous nominal Hermite validation succeeded"
    status = :trusted
    for cell in 1:length(h.times)-1
        a,b = _hermite_cell(h,cell)
        for k in 0:count-1
            l,r = a+(b-a)*k/count, a+(b-a)*(k+1)/count
            witness = try
                _hermite_validate_cell(h,field,domain,p,extents,cell,l,r,r0,
                    radius,mu,Int(max_iterations))
            catch error
                error isa Union{VerificationError,DomainError,DimensionMismatch,ArgumentError} ||
                    rethrow()
                reason = "cell $cell, subdivision $(k+1): $(sprint(showerror,error))"
                status = isempty(cells) ? :refused : :partial
                nothing
            end
            if witness === nothing
                return HermiteValidation(status,reason,h,field,assurance,provenance,
                    Tuple(q),extents,_hermite_snapshot(initial_radius,"initial P-radius"),
                    Tuple(cells),valid,count,radius,mu,Int(max_iterations))
            end
            push!(cells,witness)
            r0,valid = witness.radius_end,r
        end
    end
    return HermiteValidation(status,reason,h,field,assurance,provenance,Tuple(q),
        extents,_hermite_snapshot(initial_radius,"initial P-radius"),Tuple(cells),
        valid,count,radius,mu,Int(max_iterations))
end

"""Verified nominal P-error radius at a time in the proved prefix."""
function hermite_numerical_radius(v::HermiteValidation, t::Real)
    q = _hermite_rational(t,"numerical-radius query time")
    v.status in (:trusted,:partial) && first(v.trace.times) <= q <= v.valid_until_exact ||
        throw(UntrustedTimeError("query is outside the validated Hermite prefix"))
    q == first(v.trace.times) && return v.initial_radius
    for c in v.cells
        a,b = c.reconstruction.segment
        if a <= q <= b
            return _hermite_radius(c.radius_start,c.defect_bound,c.lognorm_bound,q-a)
        end
    end
    throw(UntrustedTimeError("no validated Hermite cell covers the query"))
end

"""Coordinate box enclosing the nominal IVP solution, not physical S uncertainty."""
function hermite_state_enclosure(v::HermiteValidation, t::Real)
    return _hermite_inflate(hermite_value(v.trace,t), v.coordinate_extents,
        hermite_numerical_radius(v,t))
end

function _hermite_encloses(outer, inner)
    length(outer) == length(inner) || return false
    return all(_finite_interval(a) && inf(a) <= inf(b) && sup(b) <= sup(a)
        for (a,b) in zip(outer,inner))
end

function verify_certificate(d::HermiteDefectEvidence)
    try
        fresh = hermite_defect(d.trace,d.field;subdivisions=d.subdivisions)
        d.assurance == fresh.assurance && d.provenance == fresh.provenance &&
            length(d.cells) == length(fresh.cells) || return false
        return all(a.cell == b.cell && a.segment == b.segment &&
            _hermite_encloses(a.state,b.state) &&
            _hermite_encloses(a.derivative,b.derivative) &&
            _hermite_encloses(a.defect,b.defect) for (a,b) in zip(d.cells,fresh.cells))
    catch error
        error isa Union{VerificationError,DomainError,ArgumentError,DimensionMismatch,BoundsError} ||
            rethrow()
        return false
    end
end

"""
Replay stored enclosure/inequality witnesses under the same declared field
contract, without repeating eigenvalue candidate searches or tube iteration.
This does not turn an assumed callback contract into audited physical evidence.
"""
function verify_certificate(v::HermiteValidation)
    try
        v.status in (:trusted,:partial) && !isempty(v.cells) || return false
        domain,assurance,provenance = _hermite_field_contract(v.trace,v.field)
        assurance == v.assurance && provenance == v.provenance || return false
        n = v.trace.dimension
        _,p,extents = _hermite_metric(reshape(collect(v.metric),n,n),n)
        length(v.coordinate_extents) == n &&
            all(isfinite(x) && x >= y for (x,y) in zip(v.coordinate_extents,extents)) ||
            return false
        isfinite(v.initial_radius) && v.initial_radius >= 0 || return false
        valid,r0 = _HermiteRational(first(v.trace.times)),v.initial_radius
        for c in v.cells
            a,b = c.reconstruction.segment
            a == valid && a < b || return false
            l,r = _hermite_cell(v.trace,c.reconstruction.cell)
            l <= a < b <= r || return false
            fresh = _hermite_defect_cell(v.trace,v.field,domain,c.reconstruction.cell,a,b)
            _hermite_encloses(c.reconstruction.state,fresh.state) &&
                _hermite_encloses(c.reconstruction.derivative,fresh.derivative) &&
                _hermite_encloses(c.reconstruction.defect,fresh.defect) || return false
            all(isfinite(x) && x >= 0 for x in
                (c.defect_bound,c.radius_start,c.radius_end,c.radius_whole,c.tube_radius)) ||
                return false
            c.radius_start == r0 && isfinite(c.lognorm_bound) || return false
            tube = _hermite_inflate(collect(fresh.state),v.coordinate_extents,c.tube_radius)
            _hermite_encloses(c.tube,tube) && _hermite_inside(c.tube,domain) || return false
            j = reshape(collect(c.jacobian),n,n)
            evaluated = _hermite_field_matrix(v.field,_hermite_time_interval(a,b),collect(c.tube))
            _hermite_encloses(j,evaluated) || return false
            _hermite_log_norm(p,j;candidate=c.lognorm_bound)
            c.defect_bound >= _hermite_pnorm(p,c.reconstruction.defect) || return false
            c.radius_end >= _hermite_radius(r0,c.defect_bound,c.lognorm_bound,b-a) || return false
            c.radius_whole >= max(r0,c.radius_end) || return false
            (c.radius_whole < c.tube_radius ||
                (iszero(c.tube_radius) && iszero(r0) && iszero(c.defect_bound))) || return false
            valid,r0 = b,c.radius_end
        end
        valid == v.valid_until_exact || return false
        return v.status === :trusted ? valid == last(v.trace.times) : valid < last(v.trace.times)
    catch error
        error isa Union{VerificationError,DomainError,ArgumentError,DimensionMismatch,BoundsError} ||
            rethrow()
        return false
    end
end
