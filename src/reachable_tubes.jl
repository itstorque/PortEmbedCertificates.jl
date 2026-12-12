"""
One verified closed-subcell witness for the signed error `e=x-h`. The candidate
box is used in the strict continuation inclusion; `error_whole` and `error_end` are
the accepted, generally asymmetric solution enclosures. `proof=:equilibrium`
instead records an exact constant solution and a finite Jacobian enclosure on
the positive-width candidate neighborhood; uniqueness uses the field's local
Lipschitz contract, not a waived Picard inclusion.
For `proof=:history`, `forcing` is the accepted fixed-backbone remainder box;
equilibrium cells retain an exact zero remainder. Step-mode cells leave it empty.
`facets` and `facet_values` retain co-validated nonnegative physical-coordinate
barriers and their whole-facet field ranges, under the same field assurance.
"""
struct TubeCellWitness
    cell::Int
    segment::Tuple{_HermiteRational,_HermiteRational}
    reconstruction::Tuple{Vararg{Interval{Float64}}}
    derivative::Tuple{Vararg{Interval{Float64}}}
    residual::Tuple{Vararg{Interval{Float64}}}
    jacobian::Tuple{Vararg{Interval{Float64}}}
    error_rate::Tuple{Vararg{Interval{Float64}}}
    error_start::Tuple{Vararg{Interval{Float64}}}
    candidate::Tuple{Vararg{Interval{Float64}}}
    error_whole::Tuple{Vararg{Interval{Float64}}}
    error_end::Tuple{Vararg{Interval{Float64}}}
    state_whole::Tuple{Vararg{Interval{Float64}}}
    attempts::Int
    proof::Symbol
    forcing::Tuple{Vararg{Interval{Float64}}}
    facets::Tuple{Vararg{Int}}
    facet_values::Tuple{Vararg{Interval{Float64}}}
end

const _TubeExpectedError = Union{VerificationError,UntrustedTimeError,DomainError,
    ArgumentError,DimensionMismatch,BoundsError,LinearAlgebra.SingularException,
    LinearAlgebra.PosDefException,LinearAlgebra.LAPACKException,
    LinearAlgebra.ZeroPivotException,LinearAlgebra.RankDeficientException}

"""
Owned a-posteriori physical-state tube about an arbitrary retained Hermite
reconstruction. `:trusted` covers the requested horizon, `:partial` the closed
prefix ending at `valid_until_exact`, and `:refused` no positive-time prefix.
The field may enclose parameter uncertainty and external bounded forcing.
Its `:assumed`/`:audited` assurance is preserved, never inferred from a hash.
No new nominal trajectory, hybrid reset, or steady-state claim is produced.
`backbone` stores the one exact real matrix (column-major entries) used by
history transport; it is empty for legacy step transport.
"""
struct ValidatedTubeTrace{F}
    status::Symbol
    reason::String
    trace::HermiteTrace
    field::F
    assurance::Symbol
    provenance::String
    initial_box::Tuple{Vararg{Interval{Float64}}}
    cells::Tuple{Vararg{TubeCellWitness}}
    valid_until_exact::_HermiteRational
    options::NamedTuple
    backbone::Tuple{Vararg{Float64}}
    field_snapshot::String
    snapshot::String
end

function _tube_digest(value)
    buffer = IOBuffer()
    io = _identity_io(buffer)
    _nonlinear_write(io, value)
    return bytes2hex(sha256(take!(buffer)))
end

function _tube_trace_payload(v)
    return (v.status,v.reason,v.trace,v.field,v.assurance,v.provenance,
        v.initial_box,v.cells,v.valid_until_exact,v.options,v.backbone,v.field_snapshot)
end

_tube_hull(x, y) = [interval(min(inf(a),inf(b)),max(sup(a),sup(b))) for (a,b) in zip(x,y)]
_tube_add(x,y) = [a+b for (a,b) in zip(x,y)]
_tube_sub(x,y) = [a-b for (a,b) in zip(x,y)]
_tube_scale(t,x) = [t*a for a in x]

function _tube_intersect(x,y)
    length(x)==length(y) || throw(DimensionMismatch("tube intersection dimensions differ"))
    return [begin
        lo,hi = max(inf(a),inf(b)),min(sup(a),sup(b))
        lo <= hi || throw(VerificationError("independent tube enclosures have empty intersection"))
        interval(lo,hi)
    end for (a,b) in zip(x,y)]
end

function _tube_finite(x, description)
    all(_finite_interval,x) || throw(VerificationError("$description is nonfinite"))
    return x
end

function _tube_inflate(x)
    return [begin
        # A nonzero padding also handles invariant, zero-width coordinates:
        # strict inclusion is verified on the padded candidate, never waived.
        scale = max(abs(inf(a)),abs(sup(a)),sup(a)-inf(a),1e-12)
        pad = max(0.125scale,1e-24)
        lo = inf(a-interval(pad))
        hi = sup(a+interval(pad))
        interval(prevfloat(lo),nextfloat(hi))
    end for a in x]
end

function _tube_strict_inside(x,y)
    return length(x)==length(y) && all(
        inf(b)<inf(a) && sup(a)<sup(b) for (a,b) in zip(x,y))
end

function _tube_enlarge_failed(candidate,image)
    return [begin
        if inf(outer)<inf(inner) && sup(inner)<sup(outer)
            outer
        else
            hull=interval(min(inf(outer),inf(inner)),max(sup(outer),sup(inner)))
            only(_tube_inflate((hull,)))
        end
    end for (outer,inner) in zip(candidate,image)]
end

function _tube_initial_box(h, initial_box)
    box = initial_box === nothing ? ntuple(_->_ivzero(),h.dimension) :
        _hermite_box(initial_box)
    length(box)==h.dimension || throw(DimensionMismatch("initial physical box dimension differs"))
    all(IntervalArithmetic.isguaranteed,box) ||
        throw(ArgumentError("initial physical box must contain outward-guaranteed intervals"))
    return Tuple(box)
end

function _tube_operator(field,domain,a,b,candidate,H,D,R;physical_state=nothing)
    X = physical_state===nothing ? _tube_add(H,candidate) : physical_state
    # Mean-value linearization requires the full segment from H to H+E,
    # including H itself even when the error has only one sign.
    operator_domain = _tube_hull(H,X)
    _hermite_inside(operator_domain,domain) ||
        throw(VerificationError("full centered-error operator domain exceeds the declared field domain"))
    T = _hermite_time_interval(a,b)
    J = _hermite_field_matrix(field,T,operator_domain)
    return H,D,_tube_finite(R,"centered residual"),J
end

function _tube_operator(h,field,domain,cell,a,b,candidate;physical_state=nothing)
    H = _hermite_range(h,cell,a,b,false)
    D = _hermite_range(h,cell,a,b,true)
    R = _hermite_checked_residual(field,h,cell,a,b,H,D)
    _tube_operator(field,domain,a,b,candidate,H,D,R;physical_state)
end

function _tube_nonnegative_box(X,facets)
    result=collect(X)
    for i in facets
        sup(result[i])>=0 ||
            throw(VerificationError("nonnegative facet contradicts the candidate physical box"))
        result[i]=interval(max(0.,inf(result[i])),sup(result[i]))
    end
    return result
end

function _tube_facet_error(error,H,facets)
    result=collect(error)
    for i in facets
        lower=max(inf(result[i]),-sup(H[i]))
        lower<=sup(result[i]) ||
            throw(VerificationError("nonnegative facet contradicts the error enclosure"))
        result[i]=interval(lower,sup(result[i]))
    end
    return result
end

function _tube_zero_facets(field,domain,T,H,candidate,start_state,enabled)
    raw=_tube_add(H,candidate)
    enabled || return raw,(),()
    facets=[i for i in eachindex(raw) if inf(start_state[i])>=0 && inf(raw[i])<0]
    while !isempty(facets)
        X=_tube_nonnegative_box(raw,facets)
        values=Interval{Float64}[]
        keep=Int[]
        for i in facets
            face=copy(X)
            face[i]=_ivzero()
            _hermite_inside(face,domain) ||
                throw(VerificationError("zero-facet operator domain exceeds the declared field domain"))
            ranges=_hermite_field_vector(field,T,face)
            all(x->IntervalArithmetic.isguaranteed(x) &&
                IntervalArithmetic.decoration(x)==IntervalArithmetic.com,ranges) ||
                throw(VerificationError("zero-facet field lacks a guaranteed whole-domain COM enclosure"))
            value=ranges[i]
            if inf(value)>=0
                push!(keep,i)
                push!(values,value)
            end
        end
        # A retained facet may have relied on another proposed facet. After
        # dropping one, re-evaluate every survivor on the enlarged box.
        length(keep)==length(facets) && return X,Tuple(keep),Tuple(values)
        facets=keep
    end
    return raw,(),()
end

function _tube_exponential_data(J,dt,order)
    n = size(J,1)
    A = ivmatrix(_midpoint_matrix(J))
    block = fill(_ivzero(),2n,2n)
    block[1:n,1:n] = A
    block[1:n,n+1:2n] = _ividentity(n)
    exponential = verified_exp(block,dt;order)
    kernel = verified_exp(A,interval(0.,sup(dt));order)
    return A,exponential[1:n,1:n],exponential[1:n,n+1:2n],kernel
end

function _tube_endpoint(E0,E,J,R,dt,method,order;
        slope=_tube_add(J*collect(E),R))
    euler = _tube_add(E0,_tube_scale(dt,slope))
    method === :picard && return _tube_finite(euler,"Picard endpoint")
    A,P,Q,kernel = _tube_exponential_data(J,dt,order)
    G = _tube_add((J-A)*collect(E),R)
    # G(t) need not be constant. An integrated matrix times a box is valid
    # entrywise only for a kernel of fixed sign. Otherwise integrate a
    # whole-lag kernel enclosure instead (no time-correlation assumption).
    forcing = [sum((inf(kernel[i,j])>=0 || sup(kernel[i,j])<=0) ?
        Q[i,j]*G[j] : dt*kernel[i,j]*G[j] for j in eachindex(G))
        for i in eachindex(G)]
    exponential = _tube_add(P*collect(E0),forcing)
    return _tube_finite(_tube_intersect(euler,exponential),"exponential endpoint")
end

function _tube_history_backbone(h,field,domain)
    a,b = _HermiteRational(first(h.times)),_HermiteRational(last(h.times))
    hull = nothing
    candidates = Matrix{Float64}[]
    for k in 0:4
        t = a+(b-a)*k/4
        cell,_ = _hermite_query_cell(h,t,:right)
        H = _hermite_range(h,cell,t,t,false)
        _hermite_inside(H,domain) ||
            throw(VerificationError("backbone candidate sample is outside the declared field domain"))
        J = _hermite_field_matrix(field,_hermite_interval(t),H)
        push!(candidates,_midpoint_matrix(J))
        hull = hull===nothing ? J : reshape(_tube_hull(hull,J),size(J))
    end
    push!(candidates,_midpoint_matrix(hull))
    # These samples only select an arbitrary constant real matrix. They
    # establish no bound: every accepted cell still evaluates its full J.
    scores = [maximum(real.(LinearAlgebra.eigvals(A))) for A in candidates]
    all(isfinite,scores) || throw(VerificationError("backbone candidate score is nonfinite"))
    return Tuple(candidates[argmin(scores)])
end

function _tube_history_context(backbone,initial,origin,n,order)
    return (;backbone,initial=Tuple(initial),origin,order,
        A=ivmatrix(reshape(collect(backbone),n,n)),
        points=Dict{_HermiteRational,Matrix{Interval{Float64}}}(),
        widths=Dict{_HermiteRational,Matrix{Interval{Float64}}}(),
        ranges=Dict{Tuple{_HermiteRational,_HermiteRational},Matrix{Interval{Float64}}}())
end

function _tube_history_point(context,t)
    t>=0 || throw(ArgumentError("history exponential lag must be nonnegative"))
    return get!(context.points,t) do
        verified_exp(context.A,_hermite_interval(t);order=context.order)
    end
end

function _tube_history_kernel(context,a,b)
    0<=a<=b || throw(ArgumentError("history kernel needs ordered nonnegative lags"))
    a==b && return _tube_history_point(context,a)
    return get!(context.ranges,(a,b)) do
        width = b-a
        local_range = get!(context.widths,width) do
            verified_exp(context.A,interval(0.,sup(_hermite_interval(width)));
                order=context.order)
        end
        # A is one exact constant backbone throughout this validation.
        # exp(A*s)=exp(A*a)*exp(A*(s-a)) for every s in [a,b].
        _tube_history_point(context,a)*local_range
    end
end

function _tube_history_base(context,cells,a,b)
    value = all(_iv_exact_zero,context.initial) ?
        fill(_ivzero(),length(context.initial)) :
        _tube_history_kernel(context,a-context.origin,b-context.origin)*collect(context.initial)
    for c in cells
        all(_iv_exact_zero,c.forcing) && continue
        l,r = c.segment
        r<=a || throw(VerificationError("history cell overlaps the current transport interval"))
        kernel = _tube_history_kernel(context,a-r,b-l)
        term = _tube_scale(_hermite_interval(r-l),kernel*collect(c.forcing))
        value = _tube_add(value,term)
    end
    return _tube_finite(value,"accumulated fixed-backbone history")
end

function _tube_history_forcing(h,field,domain,cell,a,b,H,candidate,R,J,A;
        operator_domain=nothing)
    raw = _tube_add((J-A)*candidate,R)
    # F(h+e)-F(h) = integral_0^1 J(h+theta*e) dtheta * e.
    # Spatial subdivision tightens this exact identity, without replacing
    # the stored full-domain Jacobian or introducing a device-specific law.
    average = fill(_ivzero(),size(J))
    T = _hermite_time_interval(a,b)
    for k in 0:3
        theta = interval(k/4,(k+1)/4)
        X = _tube_add(H,_tube_scale(theta,candidate))
        operator_domain===nothing || (X=_tube_intersect(X,operator_domain))
        _hermite_inside(X,domain) ||
            throw(VerificationError("spatial remainder domain exceeds the declared field domain"))
        local_jacobian=_hermite_field_matrix(field,T,X)
        if operator_domain!==nothing
            all(x->IntervalArithmetic.isguaranteed(x) &&
                IntervalArithmetic.decoration(x)==IntervalArithmetic.com,local_jacobian) ||
                throw(VerificationError("facet spatial Jacobian lacks a guaranteed whole-domain COM enclosure"))
        end
        average += local_jacobian.*interval(.25)
    end
    return _tube_finite(_tube_intersect(raw,_tube_add((average-A)*candidate,R)),
        "history forcing")
end

function _tube_validate_history_cell(h,field,domain,cell,a,b,E0,options,
        H,D,R,history,cells,start_state)
    dt = _hermite_interval(b-a)
    tau = interval(0.,sup(dt))
    base = _tube_history_base(history,cells,a,b)
    endpoint_base = _tube_history_base(history,cells,b,b)
    kernel = _tube_history_kernel(history,zero(a),b-a)
    seed = _tube_add(base,_tube_scale(tau,kernel*R))
    candidate = _tube_inflate(_tube_hull(E0,seed))
    for attempt in 1:options.max_iterations
        _tube_finite(candidate,"history continuation candidate")
        X,facets,facet_values=_tube_zero_facets(field,domain,
            _hermite_time_interval(a,b),H,candidate,start_state,options.nonnegative===:auto)
        H,D,R,J = _tube_operator(field,domain,a,b,candidate,H,D,R;physical_state=X)
        if !isempty(facets)
            all(x->IntervalArithmetic.isguaranteed(x) &&
                IntervalArithmetic.decoration(x)==IntervalArithmetic.com,R) &&
                all(x->IntervalArithmetic.isguaranteed(x) &&
                    IntervalArithmetic.decoration(x)==IntervalArithmetic.com,J) ||
                throw(VerificationError("facet continuation operator lacks guaranteed whole-domain COM enclosures"))
        end
        constrained=isempty(facets) ? candidate :
            _tube_intersect(candidate,_tube_sub(X,H))
        Q = _tube_history_forcing(h,field,domain,cell,a,b,H,constrained,R,J,history.A;
            operator_domain=isempty(facets) ? nothing : _tube_hull(H,X))
        image = _tube_finite(_tube_add(base,_tube_scale(tau,kernel*Q)),
            "whole-subcell history image")
        image = _tube_facet_error(image,H,facets)
        # Joint first exit: strict history inclusion prevents error-box exit
        # while inside the proposed orthant. On its zero facets F_i>=0;
        # local state Lipschitz continuity and negative-part Gronwall prevent
        # orthant exit while inside that box. Neither premise is waived.
        if _tube_strict_inside(image,candidate)
            endpoint = _tube_add(endpoint_base,_tube_scale(dt,kernel*Q))
            endpoint = _tube_intersect(_tube_finite(endpoint,"history endpoint"),image)
            endpoint = _tube_facet_error(endpoint,_hermite_range(h,cell,b,b,false),facets)
            slope = _tube_finite(_tube_add(J*constrained,R),"history local error rate")
            whole_state=_tube_intersect(_tube_add(H,image),X)
            return TubeCellWitness(cell,(a,b),Tuple(H),Tuple(D),Tuple(R),Tuple(J),
                Tuple(slope),Tuple(E0),Tuple(candidate),Tuple(image),Tuple(endpoint),
                Tuple(whole_state),attempt,:history,Tuple(Q),facets,facet_values)
        end
        # Do not inflate already self-contained coordinates: doing so can
        # increase a quadratic heating term faster than its missing
        # coordinate margin is enlarged, even for arbitrarily small steps.
        candidate = _tube_enlarge_failed(candidate,image)
    end
    throw(VerificationError("strict whole-subcell history inclusion iteration budget exhausted; increase subdivisions explicitly"))
end

function _tube_validate_cell(h,field,domain,cell,a,b,E0,options,
        history=nothing,cells=(),start_state=nothing)
    H = _hermite_range(h,cell,a,b,false)
    _hermite_inside(H,domain) ||
        throw(VerificationError("Hermite reconstruction exceeds the declared field domain"))
    D = _hermite_range(h,cell,a,b,true)
    R = _hermite_checked_residual(field,h,cell,a,b,H,D)
    if all(_iv_exact_zero,E0) && all(_iv_exact_zero,D) &&
            all(x->inf(x)==sup(x),H) && all(_iv_exact_zero,R)
        # A constant polynomial satisfying F(T,x0)={0} is an exact solution
        # for every admitted member. A positive-width neighborhood with a
        # finite Jacobian supplies the local uniqueness domain.
        neighborhood = _tube_inflate(E0)
        if history===nothing || options.nonnegative===:off ||
                _hermite_inside(_tube_hull(H,_tube_add(H,neighborhood)),domain)
            _,_,_,J = _tube_operator(field,domain,a,b,neighborhood,H,D,R)
            zero = Tuple(_ivzero() for _ in E0)
            return TubeCellWitness(cell,(a,b),Tuple(H),Tuple(D),Tuple(R),Tuple(J),zero,
                Tuple(E0),Tuple(neighborhood),zero,zero,Tuple(H),1,:equilibrium,
                history===nothing ? () : zero,(),())
        end
    end
    start_state===nothing &&
        (start_state=_tube_add(_hermite_range(h,cell,a,a,false),E0))
    history===nothing || return _tube_validate_history_cell(h,field,domain,cell,a,b,E0,
        options,H,D,R,history,cells,start_state)
    dt = _hermite_interval(b-a)
    tau = interval(0.,sup(dt))
    candidate = _tube_inflate(_tube_hull(E0,_tube_add(E0,_tube_scale(tau,R))))
    for attempt in 1:options.max_iterations
        _tube_finite(candidate,"Picard candidate")
        H,D,R,J = _tube_operator(field,domain,a,b,candidate,H,D,R)
        direct = _tube_sub(_hermite_field_vector(field,_hermite_time_interval(a,b),
            _tube_add(H,candidate)),D)
        slope = _tube_intersect(_tube_add(J*candidate,R),direct)
        image = _tube_finite(_tube_add(E0,_tube_scale(tau,slope)),"Picard image")
        if _tube_strict_inside(image,candidate)
            endpoint = _tube_endpoint(E0,candidate,J,R,dt,
                options.endpoint_method,options.exponential_order;slope)
            endpoint = _tube_intersect(endpoint,image)
            return TubeCellWitness(cell,(a,b),Tuple(H),Tuple(D),Tuple(R),Tuple(J),Tuple(slope),
                Tuple(E0),Tuple(candidate),Tuple(image),Tuple(endpoint),
                Tuple(_tube_add(H,image)),attempt,:picard,(),(),())
        end
        candidate = _tube_inflate(_tube_hull(candidate,image))
    end
    throw(VerificationError("strict whole-subcell Picard inclusion iteration budget exhausted; increase subdivisions explicitly"))
end

"""
    validate_reachable_trace(h, field; initial_box=nothing, subdivisions=1,
        max_iterations=16, max_cells=100000, endpoint_method=:exponential,
        exponential_order=20, transport=:step, nonnegative=:auto, resets=())

Prove a signed, time-dependent enclosure of the physical IVP family already
enclosed by `field`, about the supplied reconstruction (not another solver).
`initial_box` is a physical coordinate box; its default is exact zero, **not**
the first Hermite state. Enclosure/regularity assumptions are those of
`AbstractHermiteField`, including local state Lipschitz continuity on a
neighborhood of the declared domain. Time breakpoints must be Hermite knots.

On every exact rational subcell, verify strict continuation self-inclusion for
`e'=J(T,H+E)e + F(T,H)-H'`, on the complete convex linearization domain.
The mean-value `J` may vary with time/state/physical parameters. An optional
frozen-midpoint-J exponential propagates endpoints using a verified augmented
matrix exponential and a bounded variation-of-constants forcing; it never
replaces the whole-subcell inclusion. Failed candidates are never retained.
Refusal reports the already proved prefix. Resources are explicitly bounded.
An exact constant reconstruction matching the physical initial point may use
the separately recorded `:equilibrium` proof: the whole-family field must be
exactly zero there, and a finite Jacobian must cover a positive-width in-domain
neighborhood. This is a constant-solution/uniqueness theorem, not an accepted
failed Picard iteration.

`transport=:step` preserves the legacy boxed-endpoint propagation.
`transport=:history` chooses one fixed real backbone `A0` among five nominal
Jacobian midpoints and their hull midpoint, using a floating spectral score
(candidate selection only, not proof/stability bounds). Every accepted
whole-cell Jacobian still bounds the complete linearization domain. Immutable
forcing boxes enclosing `Rj+(Jmean-A0)*e`, with `e` in `Ej` and `Jmean` the
spatial mean-value Jacobian, retain the
variation-of-constants history. The full-domain bound `Rj+(Jj-A0)*Ej` is
intersected with a rigorous spatially averaged Jacobian remainder.
Initial error and every past forcing contribution are transported from their
original times, never by repeatedly wrapping previous endpoint boxes.
Strict self-inclusion of this whole-subcell history map proves continuation.
Whole-lag exponential ranges allow time-varying forcing and kernel sign
changes. Verified kernels are memoized only in private validation-local
caches; the backbone and forcing witnesses, not the caches, enter replay.

In history mode, `nonnegative=:auto` co-validates zero-facet barriers only for
coordinates whose physical cell-start enclosure is nonnegative and whose
candidate needs the facet. Each retained whole-facet field range must have
nonnegative lower bound. Joint first exit plus local Lipschitz uniqueness
combines these inward conditions with the strict error inclusion. Failed
facet inequalities are not clipped; invalid operator/domain evaluations
refuse. Jacobians still cover the convex hull of H and the constrained
physical box, including any negative reconstruction values. Accepted error,
endpoint and physical boxes retain the barriers. Their assurance is exactly
the field's assurance, never upgraded. `nonnegative=:off` disables this
additional proof; legacy step mode is unchanged.
"""
function validate_reachable_trace(h::HermiteTrace,field::AbstractHermiteField;
        initial_box=nothing,subdivisions=1,max_iterations=16,max_cells=100000,
        endpoint_method=:exponential,exponential_order=20,transport=:step,
        nonnegative=:auto,resets=())
    isempty(resets) || throw(ArgumentError("reachable tubes do not support hybrid resets"))
    count = _hermite_subdivisions(subdivisions)
    max_iterations isa Integer && !(max_iterations isa Bool) && 1<=max_iterations<=1024 ||
        throw(ArgumentError("max_iterations must lie in 1:1024"))
    max_cells isa Integer && !(max_cells isa Bool) && 1<=max_cells<=1_000_000 ||
        throw(ArgumentError("max_cells must lie in 1:1000000"))
    exponential_order isa Integer && !(exponential_order isa Bool) && 1<=exponential_order<=128 ||
        throw(ArgumentError("exponential_order must lie in 1:128"))
    endpoint_method in (:picard,:exponential) ||
        throw(ArgumentError("endpoint_method must be :picard or :exponential"))
    transport in (:step,:history) ||
        throw(ArgumentError("transport must be :step or :history"))
    nonnegative in (:auto,:off) ||
        throw(ArgumentError("nonnegative must be :auto or :off"))
    owned = deepcopy(field)
    domain,assurance,provenance = _hermite_field_contract(h,owned)
    initial = _tube_initial_box(h,initial_box)
    options = (;subdivisions=count,max_iterations=Int(max_iterations),
        max_cells=Int(max_cells),endpoint_method,exponential_order=Int(exponential_order),
        transport,nonnegative)
    cells = TubeCellWitness[]
    valid = _HermiteRational(first(h.times))
    status,reason = :trusted,"signed physical-state tube verified on the requested finite horizon"
    E0 = _tube_sub(initial,hermite_value(h,first(h.times)))
    initial_error = Tuple(E0)
    start_state=collect(initial)
    backbone = ()
    history = nothing
    stop = false
    for cell in 1:length(h.times)-1
        a,b = _hermite_cell(h,cell)
        for k in 0:count-1
            l,r = a+(b-a)*k/count,a+(b-a)*(k+1)/count
            witness = try
                length(cells)<max_cells || throw(VerificationError("max_cells resource policy exhausted"))
                _hermite_inside(initial,domain) ||
                    throw(VerificationError("initial physical box is outside the declared field domain"))
                if transport===:history && history===nothing
                    backbone = _tube_history_backbone(h,owned,domain)
                    history = _tube_history_context(backbone,initial_error,valid,
                        h.dimension,Int(exponential_order))
                end
                _tube_validate_cell(h,owned,domain,cell,l,r,E0,options,history,cells,start_state)
            catch error
                error isa _TubeExpectedError || rethrow()
                reason = "cell $cell, subdivision $(k+1): $(sprint(showerror,error))"
                status = isempty(cells) ? :refused : :partial
                nothing
            end
            if witness === nothing
                stop = true
                break
            end
            push!(cells,witness)
            E0,valid = collect(witness.error_end),r
            if history!==nothing
                start_state=_tube_intersect(
                    _tube_add(_hermite_range(h,cell,r,r,false),E0),witness.state_whole)
            end
        end
        stop && break
    end
    field_snapshot = _tube_digest(owned)
    args = (status,reason,h,owned,assurance,provenance,initial,Tuple(cells),valid,
        options,backbone,field_snapshot)
    provisional = ValidatedTubeTrace(args...,"")
    return ValidatedTubeTrace(args...,_tube_digest(_tube_trace_payload(provisional)))
end

function _tube_query_guard(v)
    v.status in (:trusted,:partial) && !isempty(v.cells) ||
        throw(UntrustedTimeError("no nontrivial reachable prefix is trusted: $(v.reason)"))
    _tube_digest(_tube_trace_payload(v))==v.snapshot ||
        throw(VerificationError("owned reachable field, trace or proof witnesses changed; replay the certificate"))
    return nothing
end

function _tube_query_bounds(v,query)
    _tube_query_guard(v)
    _tube_query_bounds_unchecked(v,query)
end

function _tube_query_bounds_unchecked(v,query)
    if query isa Interval
        a,b = inf(query),sup(query)
    elseif query isa Union{Tuple,AbstractVector} && length(query)==2
        a,b = query
    elseif query isa Real
        a=b=query
    else
        throw(ArgumentError("state query must be a physical time or a closed time pair"))
    end
    l,r = _hermite_rational(a,"tube query time"),_hermite_rational(b,"tube query time")
    first(v.trace.times)<=l<=r<=v.valid_until_exact ||
        throw(UntrustedTimeError("query is outside the verified closed reachable prefix"))
    return l,r
end

function _tube_cell_error(v,c,l,r)
    c.proof===:equilibrium && return collect(c.error_whole)
    a,b = c.segment
    l==r==a && return collect(c.error_start)
    l==r==b && return collect(c.error_end)
    J = reshape(collect(c.jacobian),v.trace.dimension,v.trace.dimension)
    tau = _hermite_time_interval(l-a,r-a)
    slope = collect(c.error_rate)
    error = _tube_add(c.error_start,_tube_scale(tau,slope))
    error = _tube_intersect(error,c.error_whole)
    if v.options.endpoint_method===:exponential && v.options.transport===:step
        refined = _tube_endpoint(c.error_start,c.candidate,J,c.residual,tau,
            :exponential,v.options.exponential_order;slope)
        error = _tube_intersect(error,refined)
    end
    return error
end

function _tube_first_cell(cells,t;exclude_touching=false)
    lo,hi = 1,length(cells)+1
    while lo<hi
        middle = lo+(hi-lo)÷2
        endpoint = cells[middle].segment[2]
        if endpoint<t || (exclude_touching && endpoint==t)
            lo = middle+1
        else
            hi = middle
        end
    end
    return lo
end

function _tube_state_enclosure(v,l,r)
    l==r==first(v.trace.times) && return collect(v.initial_box)
    result = nothing
    for i in _tube_first_cell(v.cells,l):length(v.cells)
        c = v.cells[i]
        a,b = c.segment
        a>r && break
        x = _tube_cell_state(v,c,max(a,l),min(b,r))
        result = result===nothing ? x : _tube_hull(result,x)
    end
    result===nothing && throw(UntrustedTimeError("no accepted cell covers the query"))
    return result
end

function _tube_cell_state(v,c,l,r)
    H = _hermite_range(v.trace,c.cell,l,r,false)
    return _tube_intersect(_tube_add(H,_tube_cell_error(v,c,l,r)),c.state_whole)
end

"""
    state_enclosure(v::ValidatedTubeTrace, t)
    state_enclosure(v::ValidatedTubeTrace, (a,b))

Guaranteed physical state boxes at an exact stored/rational time or over an
entire closed requested time interval. No sampling or extrapolation is used.
Queries outside a trusted prefix refuse. Querying does not rerun integration;
binary search locates the first overlapping immutable cell, without scanning
the preceding prefix. Call `verify_certificate` for complete decisive-evidence
replay.
"""
function state_enclosure(v::ValidatedTubeTrace,query)
    l,r = _tube_query_bounds(v,query)
    return _tube_state_enclosure(v,l,r)
end

"""
Replay all decisive inclusion/invariance, domain and propagation evidence.
Expected proof/domain failures return `false`; programming errors propagate.
"""
function verify_certificate(v::ValidatedTubeTrace)
    try
        _tube_digest(_tube_trace_payload(v))==v.snapshot || return false
        _tube_query_guard(v)
        fresh = validate_reachable_trace(v.trace,v.field;
            initial_box=v.initial_box,v.options...)
        return fresh.snapshot==v.snapshot
    catch error
        error isa _TubeExpectedError || rethrow()
        return false
    end
end
