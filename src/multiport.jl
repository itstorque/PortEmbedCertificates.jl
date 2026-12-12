"""
    AbstractMultiEmbedding

Interface for model-bound multi-source, multi-output uncertainty embeddings.
Implementations expose `B_u`, `L_y`, `source_labels`, `source_units`,
`output_labels` and `output_units`, and dispatch `_require_multi_identity`,
`_multi_embedding_digest` and `_multi_projection`.

The projection combines the full source-amplitude vector before returning
one model-bound scalar `Embedding`. A joint descriptor reduction may supply
these coupled matrices directly; a separate wave-environment elimination is
not part of this interface.
"""
abstract type AbstractMultiEmbedding end

"""
    MultiEmbedding

A model-bound rational wave environment with several independent source
coordinates and several physical output coordinates. Construct with
[`embed_multi_environment`](@ref). Matrices and metadata are copied and
snapshotted; modifying stored inputs invalidates certification and queries.
This is deliberately distinct from the scalar `Embedding`.
"""
struct MultiEmbedding <: AbstractMultiEmbedding
    model::RationalScattering
    model_snapshot::String
    A_le::Matrix{Interval{Float64}}
    B_b::Matrix{Interval{Float64}}
    B_u::Matrix{Interval{Float64}}
    C_a::Matrix{Interval{Float64}}
    D_b::Matrix{Interval{Float64}}
    D_u::Matrix{Interval{Float64}}
    L_y::Matrix{Interval{Float64}}
    J_y::Matrix{Interval{Float64}}
    K_a::Matrix{Interval{Float64}}
    K_b::Matrix{Interval{Float64}}
    source_labels::Vector{String}
    source_units::Vector{String}
    output_labels::Vector{String}
    output_units::Vector{String}
    snapshot::String
end

const _MULTI_ENV_FIELDS = (:A_le,:B_b,:B_u,:C_a,:D_b,:D_u,:L_y,:J_y,:K_a,:K_b)

function _multi_strings(values, n, name; unique_values=false)
    values isa AbstractVector || throw(ArgumentError("$name must be a vector of strings"))
    length(values)==n || throw(DimensionMismatch("$name must have $n entries"))
    all(x -> x isa AbstractString && !isempty(strip(x)),values) ||
        throw(ArgumentError("$name entries must be nonempty strings"))
    strings = String.(values)
    unique_values && length(unique(strings))!=n &&
        throw(ArgumentError("$name entries must be distinct"))
    strings
end

function _multi_embedding_digest(e::MultiEmbedding)
    io = IOBuffer()
    _delay_write(io,nominal_digest(e.model))
    _delay_write(io,e.model_snapshot)
    for field in _MULTI_ENV_FIELDS
        write_numeric(io,getfield(e,field))
    end
    for metadata in (e.source_labels,e.source_units,e.output_labels,e.output_units)
        write(io,Int64(length(metadata)))
        for text in metadata
            _delay_write(io,text)
        end
    end
    bytes2hex(sha256(take!(io)))
end

function _require_multi_identity(e::MultiEmbedding, certificate=nothing)
    nominal_digest(e.model)==e.model_snapshot &&
        _multi_embedding_digest(e)==e.snapshot ||
        throw(VerificationError("multi-environment model, matrices or metadata were modified"))
    if certificate !== nothing
        _require_scattering_identity(certificate)
        nominal_digest(certificate.model)==e.model_snapshot ||
            throw(VerificationError("multi-environment belongs to a different nominal model or port reference"))
    end
    nothing
end

"""
    embed_multi_environment(model; A_le, B_b, B_u, C_a, D_b, D_u,
        L_y, J_y, K_a, K_b, source_units, output_units,
        source_labels, output_labels)

Copy a finite real exact/interval environment
`x_le'=A_le*x_le+B_b*b+B_u*u`, `a=C_a*x_le+D_b*b+D_u*u`,
`y=L_y*x_le+J_y*u+K_a*a+K_b*b`. For `p` sources and `q` outputs,
`B_u,D_u` have `p` columns and `L_y,J_y,K_a,K_b` have `q` rows;
`J_y` is `q×p`. The caller supplies a correct index-1 reduction and explicit
units for every coordinate. Labels default to `u1,…` and `y1,…`.

The original rational realization, including every port reference, is bound
to the environment. No uncertainty is split into independent source errors.
Only simultaneous constant steps are currently certified.
"""
function embed_multi_environment(model::RationalScattering;
        A_le,B_b,B_u,C_a,D_b,D_u,L_y,J_y,K_a,K_b,source_units,output_units,
        source_labels=["u$j" for j in axes(B_u,2)],
        output_labels=["y$j" for j in axes(L_y,1)])
    matrices = map(ivmatrix,(A_le,B_b,B_u,C_a,D_b,D_u,L_y,J_y,K_a,K_b))
    a,b,u,c,d,w,l,j,k,h = matrices
    nl,m,p,q = size(a,1),length(model.z0),size(u,2),size(l,1)
    p>0 && q>0 || throw(ArgumentError("at least one source and output are required"))
    size(a)==(nl,nl) && size(b)==(nl,m) && size(u)==(nl,p) &&
        size(c)==(m,nl) && size(d)==(m,m) && size(w)==(m,p) &&
        size(l)==(q,nl) && size(j)==(q,p) && size(k)==(q,m) &&
        size(h)==(q,m) || throw(DimensionMismatch("invalid multi-environment matrix shapes"))
    sl = _multi_strings(source_labels,p,"source_labels";unique_values=true)
    su = _multi_strings(source_units,p,"source_units")
    ol = _multi_strings(output_labels,q,"output_labels";unique_values=true)
    ou = _multi_strings(output_units,q,"output_units")
    copied_model = RationalScattering(model.A,model.B,model.C,model.D;z0=model.z0)
    identity = nominal_digest(copied_model)
    provisional = MultiEmbedding(copied_model,identity,matrices...,sl,su,ol,ou,"")
    MultiEmbedding(copied_model,identity,matrices...,sl,su,ol,ou,
        _multi_embedding_digest(provisional))
end

function _multi_ports(ports, m, name)
    values = collect(ports)
    !isempty(values) &&
        all(p -> p isa Integer && !(p isa Bool) && 1<=p<=m,values) ||
        throw(ArgumentError("$name must contain valid port indices"))
    length(unique(values))==length(values) ||
        throw(ArgumentError("$name must not repeat a port"))
    Int.(values)
end

"""
    multi_terminal_environment(model; source_ports=[1], output_ports=1:nports,
        resistances=model.z0, capacitances=zeros(nports))

Return keyword matrices and voltage-coordinate metadata for
`embed_multi_environment`. Each source is an independent Thevenin voltage
source through `resistances[port]`; it is not accompanied by an extra shunt
resistor. Undriven ports have that resistance to ground. All ports may have
parallel capacitance. Storage starts at zero.

The verified scalar `terminal_environment` reduction is reused for every
source/output pair, with the *same* external conductance at every port.
Source and output ports must each be distinct, nonempty lists.
"""
function multi_terminal_environment(model::RationalScattering;
        source_ports=[1],output_ports=collect(1:length(model.z0)),
        resistances=model.z0,capacitances=zeros(length(model.z0)))
    m = length(model.z0)
    sources = _multi_ports(source_ports,m,"source_ports")
    outputs = _multi_ports(output_ports,m,"output_ports")
    environments = [terminal_environment(model;resistances,capacitances,
        source_port=s,output_port=o) for o in outputs, s in sources]
    base = first(environments)
    (;A_le=base.A_le,B_b=base.B_b,
        B_u=hcat((environments[1,s].B_u for s in eachindex(sources))...),
        C_a=base.C_a,D_b=base.D_b,
        D_u=hcat((environments[1,s].D_u for s in eachindex(sources))...),
        L_y=vcat((environments[o,1].L_y for o in eachindex(outputs))...),
        J_y=[environments[o,s].J_y[1,1] for o in eachindex(outputs),s in eachindex(sources)],
        K_a=vcat((environments[o,1].K_a for o in eachindex(outputs))...),
        K_b=vcat((environments[o,1].K_b for o in eachindex(outputs))...),
        source_labels=["Vsource(p$s)" for s in sources],source_units=fill("V",length(sources)),
        output_labels=["V(p$o)" for o in outputs],output_units=fill("V",length(outputs)))
end

function _multi_projection(e::MultiEmbedding, amplitudes, row)
    v = reshape(interval.(amplitudes),:,1)
    # Combine the forcing before applying the one shared residual operator.
    embed_environment(e.model;A_le=e.A_le,B_b=e.B_b,B_u=e.B_u*v,
        C_a=e.C_a,D_b=e.D_b,D_u=e.D_u*v,L_y=e.L_y[row:row,:],
        J_y=e.J_y[row:row,:]*v,K_a=e.K_a[row:row,:],K_b=e.K_b[row:row,:])
end

"""
    VectorOutputBall

A componentwise physical-output box. `center[i] ± radius[i]` has
`units[i]` and label `labels[i]`. This object asserts neither independent
errors nor a correlation model, and does not define a mixed-unit vector norm.
Obtain it with `output_ball(::MultiCertifiedTrace,t)`.
"""
struct VectorOutputBall
    center::Vector{Float64}
    radius::Vector{Float64}
    labels::Vector{String}
    units::Vector{String}
end

"""
    MultiCertifiedTrace

Simultaneous constant-step component traces sharing one scattering residual
and one trusted time prefix. `centers`, `radii` and `segment_radii` are
output-by-time (or output-by-segment) matrices. `tolerances` and `output_limits`
are per-coordinate values in `embedding.output_units`. `components` retain
the scalar proof witnesses; they are not independent per-drive error balls.
"""
struct MultiCertifiedTrace
    status::Symbol
    reason::String
    times::Vector{Float64}
    source_amplitudes::Vector{Float64}
    tolerances::Vector{Float64}
    output_limits::Vector{Float64}
    centers::Matrix{Float64}
    radii::Matrix{Float64}
    segment_radii::Matrix{Float64}
    valid_until::Float64
    scattering::AbstractScatteringCertificate
    embedding::AbstractMultiEmbedding
    components::Vector{CertifiedTrace}
    bound_method::Symbol
    snapshot::String
end

function _multi_trace_digest(t::MultiCertifiedTrace)
    io = IOBuffer()
    for text in (string(t.status),t.reason,_multi_embedding_digest(t.embedding),
                 scattering_digest(t.scattering),string(t.bound_method))
        _delay_write(io,text)
    end
    for values in (t.times,t.source_amplitudes,t.tolerances,t.output_limits,
                   t.centers,t.radii,t.segment_radii)
        write_numeric(io,values)
    end
    write_numeric(io,t.valid_until)
    write(io,Int64(length(t.components)))
    for component in t.components
        _delay_write(io,component.snapshot)
        _delay_write(io,trace_digest(component))
        _delay_write(io,component.scattering.snapshot)
        _delay_write(io,scattering_digest(component.scattering))
        _delay_write(io,string(component.status))
        _delay_write(io,component.reason)
        _delay_write(io,component.certificate_scope)
        write_numeric(io,component.numeric_radii)
    end
    bytes2hex(sha256(take!(io)))
end

function _multi_values(values, n, name; nonnegative=false, positive=false, allow_inf=false)
    values isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    length(values)==n || throw(DimensionMismatch("$name must have $n entries"))
    map(values) do value
        if allow_inf && value isa Real && !(value isa Union{Bool,Interval}) && value==Inf
            return Inf
        end
        _delay_exact_float(value,name;nonnegative,positive)
    end
end

"""
    certify_multi_step(embedding, certificate, times; source_amplitudes,
        tolerances, centers=nothing, output_limits=fill(Inf,noutputs),
        bound_method=:auto)

Certify a finite-horizon, zero-history *simultaneous constant vector step*.
Amplitudes are in the declared source units; each tolerance and output limit
is in its own output's units. Supplied `centers` must be a finite
`noutputs×length(times)` matrix. All scalar proof inputs are copied.

For each output, `_multi_projection` combines the actual drives first and
returns a model-bound scalar `Embedding`; `certify_step` then certifies the
result against the same full matrix residual. `MultiEmbedding` projects its
wave environment with `embed_environment`; other `AbstractMultiEmbedding`
implementations may project already-coupled descriptor reductions directly.
There is no superposition of independent error estimates. Boxes give
simultaneous componentwise guarantees, not independence or correlations.
The common prefix is the minimum component prefix; a failed component makes
the vector inconclusive. `:uniform` requires the existing shifted evidence.
Delays and independent scheduled/PWL drives are not supported by this API.
"""
function certify_multi_step(e::AbstractMultiEmbedding, certificate::AbstractScatteringCertificate, times;
        source_amplitudes,tolerances,centers=nothing,
        output_limits=fill(Inf,size(e.L_y,1)),bound_method=:auto)
    _require_multi_identity(e,certificate)
    certificate = _replay_scattering(certificate)
    p,q = size(e.B_u,2),size(e.L_y,1)
    v = _multi_values(source_amplitudes,p,"source_amplitudes")
    tol = _multi_values(tolerances,q,"tolerances";nonnegative=true)
    limits = _multi_values(output_limits,q,"output_limits";positive=true,allow_inf=true)
    t = [_delay_exact_float(x,"sample time";nonnegative=true) for x in times]
    length(t)>=2 && first(t)==0 && all(>(0),diff(t)) ||
        throw(ArgumentError("times must increase strictly from zero"))
    if centers !== nothing
        centers isa AbstractMatrix && size(centers)==(q,length(t)) ||
            throw(DimensionMismatch("centers must be output-by-time"))
        centers = [_delay_exact_float(centers[i,j],"center") for i in 1:q,j in eachindex(t)]
    end
    components = [certify_step(_multi_projection(e,v,row),certificate,t;
        source_voltage=1.,tolerance=tol[row],
        centers=centers===nothing ? nothing : vec(centers[row,:]),
        output_limit=limits[row],bound_method) for row in 1:q]
    valid_until = minimum(c.valid_until for c in components)
    status = all(c -> c.status==:trusted,components) ? :trusted :
        valid_until>0 && all(c -> c.status in (:trusted,:partial),components) ? :partial : :inconclusive
    failed = findall(c -> c.status ∉ (:trusted,:partial),components)
    reason = status==:trusted ? "all output components meet their own tolerances on the full horizon" :
        status==:partial ? "only the common component prefix meets every output tolerance" :
        "no common nonzero trusted prefix; component statuses: "*
            join(["$(e.output_labels[i])=$(components[i].status): $(components[i].reason)"
                for i in (isempty(failed) ? eachindex(components) : failed)],"; ")
    cc = [length(c.centers)==length(t) ? c.centers[j] : NaN for c in components,j in eachindex(t)]
    # A failed scalar witness has no radii; preserve that absence as NaN rather
    # than inventing finite enclosures for the failed output.
    rr = [length(c.radii)==length(t) ? c.radii[j] : NaN for c in components,j in eachindex(t)]
    ss = [length(c.segment_radii)==length(t)-1 ? c.segment_radii[j] : NaN
        for c in components,j in 1:length(t)-1]
    trace = MultiCertifiedTrace(status,reason,t,v,tol,limits,cc,rr,ss,valid_until,
        certificate,e,components,bound_method,"")
    MultiCertifiedTrace(status,reason,t,v,tol,limits,cc,rr,ss,valid_until,
        certificate,e,components,bound_method,_multi_trace_digest(trace))
end

function _require_multi_trace(t::MultiCertifiedTrace)
    _require_multi_identity(t.embedding,t.scattering)
    _multi_trace_digest(t)==t.snapshot ||
        throw(VerificationError("vector certificate inputs, component proofs or enclosures were modified"))
    for component in t.components
        _require_scattering_identity(component.scattering)
        _require_embedding_identity(component.embedding,t.scattering)
    end
    nothing
end

"""
    output_ball(trace::MultiCertifiedTrace, t)

Return a `VectorOutputBall` only inside the common trusted continuous-time
prefix. All model, environment, amplitude, metadata and component snapshots
are checked. A component having a longer private prefix does not extend the
vector query horizon.
"""
function output_ball(trace::MultiCertifiedTrace,t::Real)
    time = _delay_exact_float(t,"query time")
    trace.status in (:trusted,:partial) && 0<=time<=trace.valid_until ||
        throw(UntrustedTimeError("no common trusted vector output at t=$time: $(trace.reason)"))
    try
        _require_multi_trace(trace)
    catch error
        error isa VerificationError || rethrow()
        throw(UntrustedTimeError(error.message))
    end
    balls = [output_ball(c,time) for c in trace.components]
    VectorOutputBall([b.center for b in balls],[b.radius for b in balls],
        copy(trace.embedding.output_labels),copy(trace.embedding.output_units))
end

"""
    output_interval(trace::MultiCertifiedTrace, t)

Return one directed interval per output in the declared output units. This
is a componentwise enclosure, not an independence or correlation assertion.
"""
function output_interval(trace::MultiCertifiedTrace,t::Real)
    box = output_ball(trace,t)
    [interval(c)+interval(-r,r) for (c,r) in zip(box.center,box.radius)]
end

"""
    verify_certificate(trace::MultiCertifiedTrace) -> Bool

Check all snapshots and nominal identities, replay scattering evidence, then
rebuild every scalar projection from the original multi-environment and
amplitude vector. Modified components or inputs cannot reuse an old result.
Replay is an in-memory proof check, not an object serialization format.
"""
function verify_certificate(trace::MultiCertifiedTrace)
    trace.status in (:trusted,:partial) || return false
    try
        _require_multi_trace(trace)
        verify_certificate(trace.scattering) || return false
        fresh = certify_multi_step(trace.embedding,trace.scattering,trace.times;
            source_amplitudes=trace.source_amplitudes,tolerances=trace.tolerances,
            centers=trace.centers,output_limits=trace.output_limits,bound_method=trace.bound_method)
        fresh.status in (:trusted,:partial) && fresh.valid_until>=trace.valid_until &&
            all(trace.segment_radii .>= fresh.segment_radii)
    catch error
        error isa Union{VerificationError,ArgumentError,DimensionMismatch} || rethrow()
        false
    end
end
