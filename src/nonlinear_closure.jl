"""
    NonlinearClosureModel(A,Bw,Bn,Ca,Daw,Dan,Cz,Dzw,Dzn; nominal, ...)

Exact reduced error interconnection `e'=A*e+Bw*w+Bn*n+Bf*f`,
`a=ahat+Ca*e+Daw*w+Dan*n+Daf*f`, and
`q=Cz*e+Dzw*w+Dzn*n+Dzf*f`. The optional physical output has the
same form with `Cy,Dyw,Dyn,Dyf`. By default `Bf=-I`, so `f` is the
vector reconstruction defect. Association with `nominal` is recorded, not
proof that a caller-derived physical reduction is correct.
"""
struct NonlinearClosureModel
    matrices::NamedTuple
    nominal_snapshot::String
    snapshot::String
end

function _nl_digest(values...)
    io = IOBuffer()
    _delay_write(io, "PortEmbedCertificates nonlinear closure v1")
    for value in values
        _delay_write(io, value)
    end
    bytes2hex(sha256(take!(io)))
end

function NonlinearClosureModel(A,Bw,Bn,Ca,Daw,Dan,Cz,Dzw,Dzn;
        nominal::RationalScattering, Cy=zeros(0,size(A,1)),
        Dyw=zeros(size(Cy,1),size(Bw,2)), Dyn=zeros(size(Cy,1),size(Bn,2)),
        Bf=-Matrix{Float64}(I,size(A,1),size(A,1)),
        Daf=zeros(size(Ca,1),size(Bf,2)), Dzf=zeros(size(Cz,1),size(Bf,2)),
        Dyf=zeros(size(Cy,1),size(Bf,2)))
    names = (:A,:Bw,:Bn,:Ca,:Daw,:Dan,:Cz,:Dzw,:Dzn,
             :Cy,:Dyw,:Dyn,:Bf,:Daf,:Dzf,:Dyf)
    matrices = NamedTuple{names}(map(ivmatrix,
        (A,Bw,Bn,Ca,Daw,Dan,Cz,Dzw,Dzn,Cy,Dyw,Dyn,Bf,Daf,Dzf,Dyf)))
    n,m,k,p,y,j = size(A,1),size(Bw,2),size(Bn,2),size(Cz,1),size(Cy,1),size(Bf,2)
    expected = ((n,n),(n,m),(n,k),(m,n),(m,m),(m,k),(p,n),(p,m),(p,k),
                (y,n),(y,m),(y,k),(n,j),(m,j),(p,j),(y,j))
    all(size(getfield(matrices,name))==shape for (name,shape) in zip(names,expected)) ||
        throw(DimensionMismatch("invalid nonlinear interconnection matrix shapes"))
    size(nominal.D)==(m,m) ||
        throw(DimensionMismatch("nonlinear uncertainty ports differ from nominal scattering"))
    binding = nominal_digest(nominal)
    NonlinearClosureModel(matrices,binding,_nl_digest(matrices,binding))
end

function _nl_require_model(model::NonlinearClosureModel)
    _nl_digest(model.matrices,model.nominal_snapshot)==model.snapshot ||
        throw(VerificationError("nonlinear model matrices changed after construction"))
end

function _nl_guaranteed_real(x,what)
    enclosure=_ivreal(x)
    isguaranteed(enclosure) ||
        throw(ArgumentError("$what must be a guaranteed interval or an exact stored real"))
    enclosure
end

"""Audited scalar law `i(v)=g*v+c*v^3`, with exact stored real coefficients."""
struct CubicConductance
    g::Interval{Float64}
    c::Interval{Float64}
    CubicConductance(g,c) = new(_nl_guaranteed_real(g,"cubic coefficient"),
                                _nl_guaranteed_real(c,"cubic coefficient"))
end

"""Audited scalar law `i(v)=Is*(exp(v/Vt)-1)`, requiring `Is>=0,Vt>0`."""
struct DiodeConductance
    Is::Interval{Float64}
    Vt::Interval{Float64}
    function DiodeConductance(Is,Vt)
        i,t = _nl_guaranteed_real(Is,"diode coefficient"),_nl_guaranteed_real(Vt,"diode coefficient")
        inf(i)>=0 && inf(t)>0 || throw(ArgumentError("diode requires Is>=0,Vt>0"))
        new(i,t)
    end
end

_nl_law_data(law::CubicConductance) = (:cubic,law.g,law.c)
_nl_law_data(law::DiodeConductance) = (:diode,law.Is,law.Vt)
_nl_derivative(law::CubicConductance,x) = law.g + _ivreal(3)*law.c*x^2
_nl_derivative(law::DiodeConductance,x) = law.Is/law.Vt*exp(x/law.Vt)
_nl_computed_scalar_law(::Any) = false
_nl_computed_scalar_law(::Union{CubicConductance,DiodeConductance}) = true

"""
Slope evidence is either replayed from the admitted scalar laws, or explicitly
labeled physical assumptions. A symmetric-Jacobian sector means
`m*I <= J(q)=J(q)' <= M*I` throughout the tube; monotonicity alone is not enough.
"""
struct NonlinearSlopeEvidence
    kind::Symbol
    dimension::Int
    slopes::Tuple
    laws::Tuple
    domains::Tuple
    radius::Float64
    provenance::String
    snapshot::String
end

function _nl_slope(kind,dim,slopes,laws,domains,radius,provenance)
    dim isa Integer && dim>0 || throw(ArgumentError("slope dimension must be positive"))
    r = radius==Inf ? Inf :
        _delay_exact_float(radius,"slope domain radius";positive=true)
    text = _delay_provenance(provenance,"nonlinear slope provenance")
    data = (kind,Int(dim),Tuple(slopes),Tuple(_nl_law_data(law) for law in laws),
            Tuple(domains),r,text)
    NonlinearSlopeEvidence(kind,Int(dim),Tuple(slopes),Tuple(laws),Tuple(domains),
                           r,text,_nl_digest(data))
end

function _nl_slope_digest(s::NonlinearSlopeEvidence)
    _nl_digest((s.kind,s.dimension,s.slopes,
        Tuple(_nl_law_data(law) for law in s.laws),s.domains,s.radius,s.provenance))
end

"""
    verified_scalar_sector(laws, domains)

Compute outward derivative sectors for admitted independent scalar laws on
absolute physical input intervals. The closure must also supply `nominal_z`
to verify that the entire incremental tube lies in these intervals.
"""
function verified_scalar_sector(laws,domains)
    ls, ds = Tuple(laws), Tuple(_nl_guaranteed_real(x,"scalar domain") for x in domains)
    !isempty(ls) && length(ls)==length(ds) ||
        throw(DimensionMismatch("one nonempty scalar law per domain is required"))
    all(_nl_computed_scalar_law,ls) ||
        throw(ArgumentError("scalar laws require an admitted replayable derivative evaluator"))
    slopes = Tuple(_nl_derivative(law,x) for (law,x) in zip(ls,ds))
    all(_finite_interval,slopes) || throw(VerificationError("scalar derivative enclosure overflowed"))
    _nl_slope(:computed_scalar,length(ls),slopes,ls,ds,Inf,
              "interval derivative replay of admitted scalar laws")
end

"""Explicit, uncomputed independent-scalar derivative-sector assumption."""
function ScalarSectorAssumption(lower,upper;radius,provenance)
    lo = lower isa Real ? (lower,) : Tuple(lower)
    hi = upper isa Real ? (upper,) : Tuple(upper)
    length(lo)==length(hi)>0 || throw(DimensionMismatch("sector endpoints differ"))
    slopes = Tuple(begin
        a,b = _ivreal(l),_ivreal(u)
        sup(a)<=inf(b) || throw(ArgumentError("sector lower endpoint exceeds upper"))
        interval(inf(a),sup(b))
    end for (l,u) in zip(lo,hi))
    _nl_slope(:assumed_scalar,length(lo),slopes,(),(),radius,provenance)
end

"""Explicit symmetric-Jacobian sector assumption, not mere vector monotonicity."""
function SymmetricJacobianSectorAssumption(lower,upper,dimension;radius,provenance)
    a,b = _ivreal(lower),_ivreal(upper)
    sup(a)<=inf(b) || throw(ArgumentError("invalid symmetric Jacobian sector"))
    _nl_slope(:assumed_symmetric,dimension,(interval(inf(a),sup(b)),),
              (),(),radius,provenance)
end

"""Explicit uncomputed Euclidean incremental Lipschitz assumption."""
function LipschitzAssumption(L,dimension;radius,provenance)
    l = _ivreal(L)
    inf(l)>=0 || throw(ArgumentError("Lipschitz bound must be nonnegative"))
    _nl_slope(:assumed_lipschitz,dimension,(interval(0,sup(l)),),
              (),(),radius,provenance)
end

function _nl_require_slope(s::NonlinearSlopeEvidence)
    _nl_slope_digest(s)==s.snapshot ||
        throw(VerificationError("nonlinear slope evidence changed"))
    s.dimension>0 && s.radius>0 && !isnan(s.radius) &&
        !isempty(strip(s.provenance)) && all(_finite_interval,s.slopes) ||
        throw(VerificationError("invalid nonlinear slope evidence fields"))
    if s.kind==:computed_scalar
        fresh = verified_scalar_sector(s.laws,s.domains)
        fresh.snapshot==s.snapshot || throw(VerificationError("scalar slope replay differs"))
    elseif !(s.kind in (:assumed_scalar,:assumed_symmetric,:assumed_lipschitz))
        throw(VerificationError("unsupported nonlinear slope evidence"))
    else
        expected=s.kind==:assumed_scalar ? s.dimension : 1
        length(s.slopes)==expected && isempty(s.laws) && isempty(s.domains) ||
            throw(VerificationError("malformed slope assumption"))
        s.kind!=:assumed_lipschitz || inf(only(s.slopes))==0 ||
            throw(VerificationError("Lipschitz assumption must have nonnegative norm bound"))
    end
end

function _nl_center(s::NonlinearSlopeEvidence,center)
    K = zeros(Float64,s.dimension,s.dimension)
    residual = 0.0
    for i in 1:s.dimension
        slope = s.slopes[s.kind in (:assumed_symmetric,:assumed_lipschitz) ? 1 : i]
        # A stored binary center is exact; its rounding error remains in slope-K.
        k = center && s.kind!=:assumed_lipschitz ?
            Float64(mid(slope)) : 0.0
        K[i,i] = k
        residual = max(residual,sup(abs(slope-_ivreal(k))))
    end
    return ivmatrix(K),residual
end

"""
Replayable verified loop transformation. With `n=K*q+v`,
`F=(I-K*Dzn)^-1` transforms every state, residual, free-input and output path.
The residual slope bound is outward-rounded about the actual stored center.
"""
struct NonlinearLoopTransform
    K::Matrix{Interval{Float64}}
    inverse::Matrix{Interval{Float64}}
    matrices::NamedTuple
    residual_lipschitz::Float64
end

function _nl_transform(model,slope,center)
    X = model.matrices
    size(X.Cz,1)==slope.dimension ||
        throw(DimensionMismatch("slope dimension differs from constitutive input"))
    if slope.kind==:assumed_lipschitz
        K=ivmatrix(zeros(size(X.Bn,2),size(X.Cz,1)))
        _,L=_nl_center(slope,false)
    else
        size(X.Bn,2)==slope.dimension ||
            throw(DimensionMismatch("sector centering requires square constitutive channels"))
        K,L=_nl_center(slope,center)
    end
    F = verified_inverse(_ividentity(size(X.Bn,2))-K*X.Dzn)
    V = F*K
    A = X.A+X.Bn*V*X.Cz
    Bw = X.Bw+X.Bn*V*X.Dzw
    Bn = X.Bn*F
    Bf = X.Bf+X.Bn*V*X.Dzf
    transform(C,Dw,Dn,Df) =
        (C+Dn*V*X.Cz,Dw+Dn*V*X.Dzw,Dn*F,Df+Dn*V*X.Dzf)
    Ca,Daw,Dan,Daf = transform(X.Ca,X.Daw,X.Dan,X.Daf)
    Cz,Dzw,Dzn,Dzf = transform(X.Cz,X.Dzw,X.Dzn,X.Dzf)
    Cy,Dyw,Dyn,Dyf = transform(X.Cy,X.Dyw,X.Dyn,X.Dyf)
    matrices = (;A,Bw,Bn,Ca,Daw,Dan,Cz,Dzw,Dzn,Cy,Dyw,Dyn,Bf,Daf,Dzf,Dyf)
    all(_proof_finite,values(matrices)) ||
        throw(VerificationError("nonlinear loop transformation overflowed"))
    NonlinearLoopTransform(K,F,matrices,L)
end

_nl_up(x) = sup(x)
_nl_add(x,y) = _nl_up(_ivreal(x)+_ivreal(y))
_nl_mul(x,y) = _nl_up(_ivreal(x)*_ivreal(y))

function _nl_quadrature(A,B,C,T,cells)
    l1,l2 = _ivzero(),_ivzero()
    maximum_kernel = 0.0
    for j in 1:cells
        left = _ivreal(T)*_ivreal(j-1)/_ivreal(cells)
        right = _ivreal(T)*_ivreal(j)/_ivreal(cells)
        time = interval(inf(left),sup(right))
        kernel = norm_upper(C*verified_exp(A,time)*B)
        isfinite(kernel) || throw(VerificationError("finite-horizon kernel bound overflowed"))
        width = right-left
        l1 += width*_ivreal(kernel)
        l2 += width*_ivreal(kernel)^2
        maximum_kernel=max(maximum_kernel,kernel)
    end
    (;l1=sup(l1),l2=sup(sqrt(l2)),peak=maximum_kernel)
end

function _nl_channel(A,B,C,D,T,cells)
    if all(_iv_exact_zero,B) || all(_iv_exact_zero,C)
        return (;g=norm_upper(D),k=0.0,d=norm_upper(D),
                 finite_l1=0.0,finite_l2=0.0,finite_reason=nothing,
                 kyp=nothing,gramian=nothing)
    end
    direct = norm_upper(D)
    kyp = gain_witness(A,B,C,D)
    gramian=gramian_witness(A,B)
    g=kyp===nothing ? Inf : kyp.beta
    k=Inf
    if gramian!==nothing
        energy=C*gramian*transpose(C)
        trace_bound=sum((energy[i,i] for i in axes(energy,1));init=_ivzero())
        inf(trace_bound)>=0 && (k=sup(sqrt(trace_bound)))
    end
    finite,finite_reason=nothing,nothing
    try
        finite=_nl_quadrature(A,B,C,T,cells)
        g=min(g,_nl_add(direct,finite.l1))
        k=min(k,finite.l2)
    catch error
        error isa VerificationError || rethrow()
        finite_reason=error.message
    end
    all(isfinite,(g,k,direct)) ||
        throw(VerificationError("no finite channel witness: $(something(finite_reason,"gain test failed"))"))
    (;g,k,d=direct,finite_l1=finite===nothing ? nothing : finite.l1,
      finite_l2=finite===nothing ? nothing : finite.l2,finite_reason,kyp,gramian)
end

function _nl_initial(A,C,T,cells)
    l2,peak=Inf,Inf
    lyapunov=stability_witness(A)
    observability=gramian_witness(transpose(A),transpose(C))
    observability===nothing || (l2=sup(sqrt(_ivreal(norm_upper(observability)))))
    stable_peak_reason=nothing
    if lyapunov!==nothing
        try
            inverse=verified_inverse(lyapunov)
            output=C*inverse*transpose(C)
            trace_bound=sum((output[i,i] for i in axes(output,1));init=_ivzero())
            inf(trace_bound)>=0 &&
                (peak=sup(sqrt(trace_bound*_ivreal(norm_upper(lyapunov)))))
        catch error
            error isa VerificationError || rethrow()
            stable_peak_reason=error.message
        end
    end
    finite,finite_reason=nothing,nothing
    try
        finite=_nl_quadrature(A,_ividentity(size(A,1)),C,T,cells)
        l2,peak=min(l2,finite.l2),min(peak,finite.peak)
    catch error
        error isa VerificationError || rethrow()
        finite_reason=error.message
    end
    isfinite(l2) && isfinite(peak) ||
        throw(VerificationError("no finite initial-state witness: $(something(finite_reason,"Lyapunov test failed"))"))
    (;l2,peak,lyapunov,observability,finite_l2=finite===nothing ? nothing : finite.l2,
      finite_peak=finite===nothing ? nothing : finite.peak,finite_reason,stable_peak_reason)
end

struct NonlinearGainWitness
    status::Symbol
    reason::String
    model::NonlinearClosureModel
    slope::NonlinearSlopeEvidence
    horizon::Float64
    cells::Int
    centered::Bool
    transform::Union{Nothing,NonlinearLoopTransform}
    channels::Union{Nothing,NamedTuple}
    initial::Union{Nothing,NamedTuple}
    snapshot::String
end

function _nl_gain_digest(g::NonlinearGainWitness)
    transform = g.transform===nothing ? nothing :
        (g.transform.K,g.transform.inverse,g.transform.matrices,g.transform.residual_lipschitz)
    _nl_digest(g.status,g.reason,g.model.snapshot,g.slope.snapshot,g.horizon,g.cells,
               g.centered,transform,g.channels,g.initial)
end

"""
    verify_nonlinear_gains(model,slope;horizon,center=true,cells=32)

Compute finite-horizon convolution witnesses using interval exponentials.
Young/Cauchy--Schwarz give L2 and strictly-proper peak gains; replayed KYP and
Gramian witnesses may tighten them. No user-supplied gain is accepted as computed.
"""
function verify_nonlinear_gains(model::NonlinearClosureModel,slope::NonlinearSlopeEvidence;
        horizon,center::Bool=true,cells::Integer=32)
    _nl_require_model(model)
    _nl_require_slope(slope)
    T=_delay_exact_float(horizon,"nonlinear horizon";positive=true)
    !(cells isa Bool) && 1<=cells<=4096 ||
        throw(ArgumentError("cells must lie in 1:4096"))
    transform,channels,initial=nothing,nothing,nothing
    status,reason=:bounded,"verified finite-horizon nonlinear channel witnesses"
    try
        transform=_nl_transform(model,slope,center)
        X=transform.matrices
        names=(:aw,:an,:zw,:zn,:yw,:yn,:ef,:af,:zf,:yf,:ew,:en)
        outputs=(X.Ca,X.Ca,X.Cz,X.Cz,X.Cy,X.Cy,
                 _ividentity(size(X.A,1)),X.Ca,X.Cz,X.Cy,
                 _ividentity(size(X.A,1)),_ividentity(size(X.A,1)))
        inputs=(X.Bw,X.Bn,X.Bw,X.Bn,X.Bw,X.Bn,
                X.Bf,X.Bf,X.Bf,X.Bf,X.Bw,X.Bn)
        direct=(X.Daw,X.Dan,X.Dzw,X.Dzn,X.Dyw,X.Dyn,
                zeros(size(X.A,1),size(X.Bf,2)),X.Daf,X.Dzf,X.Dyf,
                zeros(size(X.A,1),size(X.Bw,2)),zeros(size(X.A,1),size(X.Bn,2)))
        channels=NamedTuple{names}(Tuple(_nl_channel(X.A,B,C,ivmatrix(D),T,Int(cells))
            for (B,C,D) in zip(inputs,outputs,direct)))
        initial_names=(:e,:a,:z,:y)
        initial=NamedTuple{initial_names}(Tuple(_nl_initial(X.A,C,T,Int(cells))
            for C in (_ividentity(size(X.A,1)),X.Ca,X.Cz,X.Cy)))
    catch error
        error isa VerificationError || rethrow()
        status,reason=:inconclusive,error.message
    end
    provisional=NonlinearGainWitness(status,reason,deepcopy(model),deepcopy(slope),
        T,Int(cells),center,transform,channels,initial,"")
    NonlinearGainWitness(status,reason,provisional.model,provisional.slope,T,
        Int(cells),center,transform,channels,initial,_nl_gain_digest(provisional))
end

function verify_certificate(g::NonlinearGainWitness)
    _nl_require_model(g.model)
    _nl_require_slope(g.slope)
    _nl_gain_digest(g)==g.snapshot || return false
    fresh=verify_nonlinear_gains(g.model,g.slope;
        horizon=g.horizon,center=g.centered,cells=g.cells)
    fresh.status==:bounded && fresh.snapshot==g.snapshot
end

"""
Explicit forcing assumptions, not computed reconstruction evidence. `forcing2`
and `forcing_inf` bound the actual vector input f of the model, not a local
solver tolerance. Scalar initial_error bounds the full initial state error.
History and constitutive discrepancy are independent physical budgets.
"""
struct NonlinearForcingAssumptions
    ahat2::Float64
    ahat_inf::Float64
    initial_error::Float64
    forcing2::Float64
    forcing_inf::Float64
    discrepancy2::Float64
    discrepancy_inf::Float64
    history2::Float64
    history_inf::Float64
    output_offset_inf::Float64
    provenance::String
end

function NonlinearForcingAssumptions(;ahat2,ahat_inf,initial_error=0,forcing2=0,
        forcing_inf=0,discrepancy2=0,discrepancy_inf=0,history2=0,history_inf=0,
        output_offset_inf=0,provenance)
    vals=Tuple(begin
        v=_ivreal(x)
        inf(v)>=0 || throw(ArgumentError("forcing norm budgets must be nonnegative"))
        sup(v)
    end for x in (ahat2,ahat_inf,initial_error,forcing2,forcing_inf,discrepancy2,
                   discrepancy_inf,history2,history_inf,output_offset_inf))
    NonlinearForcingAssumptions(vals...,_delay_provenance(provenance,"forcing provenance"))
end

_nl_forcing_data(f::NonlinearForcingAssumptions) =
    Tuple(getfield(f,name) for name in fieldnames(NonlinearForcingAssumptions))

function _nl_require_forcing(f::NonlinearForcingAssumptions)
    all(x->isfinite(x) && x>=0,_nl_forcing_data(f)[1:end-1]) &&
        !isempty(strip(f.provenance)) ||
        throw(VerificationError("forcing assumptions contain invalid norm budgets"))
end

function _nl_supersolution(M,b;details=false)
    any(x->inf(x)<0,M) && throw(VerificationError("negative closure matrix"))
    all(x->_finite_interval(x) && inf(x)>=0,b) ||
        throw(VerificationError("invalid closure forcing"))
    inverse=verified_inverse(_ividentity(2)-M)
    candidate=_midpoint_matrix(inverse)*reshape(Float64.(sup.(b)),2,1)
    # Positive weights prove rho(M)<1 independently of inverse signs/rounding.
    weight=verified_inverse(_ividentity(2)-M)*fill(_ivone(),2,1)
    all(x->inf(x)>0,weight) ||
        throw(VerificationError("positive small-gain weight could not be verified"))
    vector=Float64.(sup.(weight[:,1]))
    product=M*ivmatrix(reshape(vector,2,1))
    margin=minimum(inf(_ivreal(vector[i])-product[i]) for i in 1:2)
    margin>0 ||
        throw(VerificationError("strict positive small-gain margin failed"))
    finish(value)=details ? (;bound=value,weight=vector,margin) : value
    value=max.(candidate[:,1],0.0)
    for attempt in 1:64
        rhs=M*reshape(_ivreal.(value),2,1)+reshape(b,2,1)
        all(i->sup(rhs[i])<=value[i],1:2) && return finish(value)
        for i in 1:2
            value[i]=nextfloat(max(value[i],sup(rhs[i])))
        end
        all(isfinite,value) || throw(VerificationError("closure supersolution overflowed"))
    end
    # Inflate in a proved contracting direction rather than silently accepting
    # a rounded inverse as a supersolution.
    for attempt in 1:64
        value=Float64.(sup.(_ivreal.(value)+_ivreal(2.0^attempt*eps(maximum(value;init=1.0))).*_ivreal.(vector)))
        rhs=M*reshape(_ivreal.(value),2,1)+reshape(b,2,1)
        all(i->sup(rhs[i])<=value[i],1:2) && return finish(value)
    end
    throw(VerificationError("positive closure supersolution could not be verified"))
end

struct NonlinearClosureResult
    status::Symbol
    reason::String
    scattering::AbstractScatteringCertificate
    gains::NonlinearGainWitness
    forcing::NonlinearForcingAssumptions
    tube_radius::Float64
    state_radius::Float64
    nominal_z::Union{Nothing,Tuple}
    values::Union{Nothing,NamedTuple}
    snapshot::String
end

function _nl_result_digest(r::NonlinearClosureResult)
    _nl_digest(r.status,r.reason,scattering_digest(r.scattering),r.gains.snapshot,
        _nl_forcing_data(r.forcing),r.tube_radius,r.state_radius,r.nominal_z,r.values)
end

function _nl_free(g,f,name)
    channel=getfield(g.channels,Symbol(name,:f))
    initial=getfield(g.initial,name)
    b2=_nl_add(_nl_mul(initial.l2,f.initial_error),_nl_mul(channel.g,f.forcing2))
    peak=_nl_add(_nl_mul(initial.peak,f.initial_error),
        _nl_add(_nl_mul(channel.k,f.forcing2),_nl_mul(channel.d,f.forcing_inf)))
    (;l2=b2,peak)
end

"""
    certify_nonlinear_closure(model,scattering,slope,forcing;
        horizon,tube_radius,state_radius=Inf,center=true,cells=32,nominal_z=nothing)

Replay scattering evidence; compute gains; prove positive energy and peak
supersolutions and domain containment. The result is conditional on explicitly
retained forcing/slope assumptions and the caller's exact physical reduction.
`n2,ninf` bound the original constitutive difference; `v2,vinf` bound its
sector-centered remainder (including discrepancy). Centering changes every
path and does not promise a final error radius reduction, let alone halving.
`ainf` bounds the total incident-wave Euclidean peak in the model's recorded
port coordinates, not its error and not an implicitly renormalized power.
Physical LTI operating-amplitude validity remains an external premise unless
an adapter verifies this bound against an explicitly supplied operating limit.

The proof uses a nonexpansive projection of the centered constitutive remainder
onto the closed incremental ball. Positive weights make the energy map a
contraction in a weighted product L2 norm. Picard iterates satisfy both
supersolution inequalities; their L2 limit inherits the essential peak bound.
The strict domain check makes the artificial projection inactive. Physical
algebraic initialization/branch equivalence and pointwise traces remain caller
obligations; bounded state-dependent discrepancies do not establish uniqueness.
"""
function certify_nonlinear_closure(model::NonlinearClosureModel,
        scattering::AbstractScatteringCertificate,slope::NonlinearSlopeEvidence,
        forcing::NonlinearForcingAssumptions;horizon,tube_radius,state_radius=Inf,
        center::Bool=true,cells::Integer=32,nominal_z=nothing)
    _nl_require_model(model)
    _nl_require_slope(slope)
    _nl_require_forcing(forcing)
    retained=_replay_scattering(scattering)
    model.nominal_snapshot==nominal_digest(retained.model) ||
        throw(VerificationError("nonlinear model and scattering nominal identities differ"))
    R=_delay_exact_float(tube_radius,"nonlinear tube radius";positive=true)
    ER=state_radius==Inf ? Inf :
        _delay_exact_float(state_radius,"nonlinear state radius";positive=true)
    nz=nominal_z===nothing ? nothing : Tuple(_ivreal(x) for x in nominal_z)
    gains=verify_nonlinear_gains(model,slope;horizon,center,cells)
    status,reason,values=gains.status,gains.reason,nothing
    try
        retained.status==:bounded ||
            throw(VerificationError("retained scattering evidence is not bounded"))
        gains.status==:bounded || throw(VerificationError(gains.reason))
        R<=slope.radius || throw(VerificationError("requested tube exceeds slope assumption domain"))
        if slope.kind==:computed_scalar
            nz!==nothing && length(nz)==slope.dimension ||
                throw(VerificationError("computed scalar sectors require nominal_z enclosures"))
            for (nominal,domain) in zip(nz,slope.domains)
                tube=nominal+interval(-R,R)
                inf(tube)>=inf(domain) && sup(tube)<=sup(domain) ||
                    throw(VerificationError("nominal_z plus tube leaves scalar derivative domain"))
            end
        end
        C=gains.channels
        f=forcing
        freea,freez,freee,freey=(_nl_free(gains,f,name) for name in (:a,:z,:e,:y))
        A02=_nl_add(f.ahat2,freea.l2)
        A0inf=_nl_add(f.ahat_inf,freea.peak)
        L=gains.transform.residual_lipschitz
        gamma2,gamma21,eta=retained.gamma2,retained.gamma21,retained.eta
        M2=[_ivreal(gamma2)*_ivreal(C.aw.g) _ivreal(gamma2)*_ivreal(C.an.g);
            _ivreal(L)*_ivreal(C.zw.g) _ivreal(L)*_ivreal(C.zn.g)]
        b2=[_ivreal(gamma2)*_ivreal(A02)+_ivreal(f.history2),
            _ivreal(L)*_ivreal(freez.l2)+_ivreal(f.discrepancy2)]
        energy_witness=_nl_supersolution(M2,b2;details=true)
        W2,V2=energy_witness.bound
        A2=_nl_up(_ivreal(A02)+_ivreal(C.aw.g)*W2+_ivreal(C.an.g)*V2)
        Q2=_nl_up(_ivreal(freez.l2)+_ivreal(C.zw.g)*W2+_ivreal(C.zn.g)*V2)
        pa=_nl_up(_ivreal(A0inf)+_ivreal(C.aw.k)*W2+_ivreal(C.an.k)*V2)
        pz=_nl_up(_ivreal(freez.peak)+_ivreal(C.zw.k)*W2+_ivreal(C.zn.k)*V2)
        Mi=[_ivreal(eta)*_ivreal(C.aw.d) _ivreal(eta)*_ivreal(C.an.d);
            _ivreal(L)*_ivreal(C.zw.d) _ivreal(L)*_ivreal(C.zn.d)]
        bi=[_ivreal(eta)*pa+_ivreal(gamma21)*A2+_ivreal(f.history_inf),
            _ivreal(L)*pz+_ivreal(f.discrepancy_inf)]
        peak_witness=_nl_supersolution(Mi,bi;details=true)
        Wi,Vi=peak_witness.bound
        Ai=_nl_up(_ivreal(pa)+_ivreal(C.aw.d)*Wi+_ivreal(C.an.d)*Vi)
        Qi=_nl_up(_ivreal(pz)+_ivreal(C.zw.d)*Wi+_ivreal(C.zn.d)*Vi)
        Ei=_nl_up(_ivreal(freee.peak)+_ivreal(C.ew.k)*W2+_ivreal(C.en.k)*V2)
        Yi=_nl_up(_ivreal(f.output_offset_inf)+_ivreal(freey.peak)+
            _ivreal(C.yw.k)*W2+_ivreal(C.yn.k)*V2+
            _ivreal(C.yw.d)*Wi+_ivreal(C.yn.d)*Vi)
        Qi<R || throw(VerificationError("nonlinear tube self-consistency failed"))
        Ei<ER || throw(VerificationError("state-domain self-consistency failed"))
        knorm=norm_upper(gains.transform.K)
        N2=_nl_up(_ivreal(knorm)*Q2+V2)
        Ni=_nl_up(_ivreal(knorm)*Qi+Vi)
        values=(;w2=W2,v2=V2,n2=N2,a2=A2,q2=Q2,winf=Wi,vinf=Vi,ninf=Ni,
            ainf=Ai,qinf=Qi,einf=Ei,yinf=Yi,M2,M_infinity=Mi,b2,b_infinity=bi,
            energy_witness,peak_witness,
            numerical_forcing2=f.forcing2,initial_error=f.initial_error,
            physical_history2=f.history2,physical_discrepancy2=f.discrepancy2)
        status,reason=:bounded,
            "conditional finite-horizon nonlinear tube; essential peaks; no settling or global claim"
    catch error
        error isa VerificationError || rethrow()
        status,reason,values=:inconclusive,error.message,nothing
    end
    provisional=NonlinearClosureResult(status,reason,deepcopy(retained),gains,forcing,
        R,ER,nz,values,"")
    NonlinearClosureResult(status,reason,provisional.scattering,gains,forcing,
        R,ER,nz,values,_nl_result_digest(provisional))
end

function verify_certificate(r::NonlinearClosureResult)
    _nl_result_digest(r)==r.snapshot || return false
    verify_certificate(r.gains) || return false
    fresh=certify_nonlinear_closure(r.gains.model,r.scattering,r.gains.slope,r.forcing;
        horizon=r.gains.horizon,tube_radius=r.tube_radius,state_radius=r.state_radius,
        center=r.gains.centered,cells=r.gains.cells,nominal_z=r.nominal_z)
    fresh.status==:bounded && fresh.snapshot==r.snapshot
end
