"""
    CompositeScatteringCertificate <: AbstractScatteringCertificate

Exact ordered direct sum of independently replayed scattering evidence.
`certificates` retains copied constituents, including their original measurement
grids, deterministic tubes, nominal realizations, references and physical priors.
`model` is their block-diagonal nominal realization; the residual is the same
ordered block diagonal. This is structural separation, not a statistical
independence claim.

`port_ranges` and `state_ranges` map each immediate constituent into `model`.
Labels, ranges, ordered references, all constituents and aggregate bounds are
identity-guarded. Use [`compose_scattering`](@ref), not the raw field constructor.
"""
struct CompositeScatteringCertificate <: AbstractScatteringCertificate
    status::Symbol
    reason::String
    gamma2::Float64
    gamma21::Float64
    eta::Float64
    sigma::Float64
    shifted_residual::Union{Nothing,ShiftedResidualBound}
    dc_residual_bound::Float64
    certificates::Vector{AbstractScatteringCertificate}
    labels::Vector{String}
    port_labels::Vector{String}
    state_labels::Vector{String}
    port_ranges::Vector{UnitRange{Int}}
    state_ranges::Vector{UnitRange{Int}}
    model::RationalScattering
    snapshot::String
end

function _composition_labels(values,n,name)
    values isa Union{AbstractVector,Tuple} ||
        throw(ArgumentError("$name must be a vector or tuple of strings"))
    length(values) == n || throw(DimensionMismatch("$name must have $n entries"))
    all(x -> x isa AbstractString && !isempty(strip(x)),values) ||
        throw(ArgumentError("$name entries must be nonempty strings"))
    result = String.(collect(values))
    length(unique(result)) == n || throw(ArgumentError("$name entries must be distinct"))
    result
end

function _composition_ranges(counts)
    offset = 0
    map(counts) do count
        range = offset+1:offset+count
        offset += count
        range
    end
end

function _composition_model(certificates,ports,states)
    m = sum(c -> size(c.model.D,1),certificates)
    n = sum(c -> size(c.model.A,1),certificates)
    a,b,c,d = zeros(n,n),zeros(n,m),zeros(m,n),zeros(m,m)
    refs = Float64[]
    for (certificate,pr,sr) in zip(certificates,ports,states)
        model = certificate.model
        a[sr,sr],b[sr,pr],c[pr,sr],d[pr,pr] = model.A,model.B,model.C,model.D
        append!(refs,model.z0)
    end
    RationalScattering(a,b,c,d;z0=refs)
end

function _composition_shifted(certificates)
    evidence = _shifted_residual.(certificates)
    any(isnothing,evidence) && return nothing
    shift = minimum(e -> e.sigma1,evidence)
    # Causal Plancherel makes shifted H2 energy monotone in the exponential
    # weight. Moving each line inward to the minimum shift cannot increase it.
    energy = sum(e -> interval(e.l2_frobenius)^2,evidence;init=interval(0.))
    norm_bound = sup(sqrt(energy))
    isfinite(norm_bound) || throw(VerificationError("composite shifted energy overflowed"))
    ShiftedResidualBound(shift,norm_bound;
        provenance="ordered direct sum of constituent shifted residual evidence; "*
            "common inward shift by causal Plancherel; Frobenius energies summed")
end

"""
    compose_scattering(certificates; labels, port_labels=nothing, state_labels=nothing)

Replay and copy a nonempty ordered collection of bounded measured-block
certificates (possibly themselves composites), without resampling any data.
Block labels default to `"block1"`, …; optional flat port/state labels follow
the concatenated coordinate order. Labels must be nonblank strings, distinct
within their own kind. Zero-state static blocks are supported.

The direct-sum residual bounds are the maxima of constituent `gamma2`,
`gamma21` and `eta`. Uniform step evidence is available only if every
constituent has shifted residual L2 evidence: the common shift is the minimum
shift and the Frobenius line-norm bound is `sqrt(sum(E_i^2))`, rounded outward.
The DC residual bound is the maximum constituent DC bound. No common data
grid, composite measurement, statistical independence or new physical prior
is asserted. Exact-delay APIs deliberately remain single-block APIs.
"""
function compose_scattering(certificates;labels=nothing,port_labels=nothing,state_labels=nothing)
    inputs = collect(certificates)
    isempty(inputs) && throw(ArgumentError("at least one scattering certificate is required"))
    all(c -> c isa AbstractScatteringCertificate,inputs) ||
        throw(ArgumentError("constituents must be scattering certificates"))
    names = _composition_labels(labels === nothing ?
        ["block$i" for i in eachindex(inputs)] : labels,length(inputs),"labels")
    children = AbstractScatteringCertificate[]
    for (name,certificate) in zip(names,inputs)
        fresh = _replay_scattering(certificate)
        fresh.status == :bounded ||
            throw(VerificationError("constituent $name is not bounded: $(fresh.reason)"))
        push!(children,deepcopy(fresh))
    end
    ports = _composition_ranges([size(c.model.D,1) for c in children])
    states = _composition_ranges([size(c.model.A,1) for c in children])
    model = _composition_model(children,ports,states)
    pl = _composition_labels(port_labels === nothing ?
        ["$(names[i]):p$j" for i in eachindex(children)
            for j in axes(children[i].model.D,1)] : port_labels,
        size(model.D,1),"port_labels")
    sl = _composition_labels(state_labels === nothing ?
        ["$(names[i]):x$j" for i in eachindex(children)
            for j in axes(children[i].model.A,1)] : state_labels,
        size(model.A,1),"state_labels")
    values = (:bounded,
        "conditional exact direct-sum residual bounds; each measured block retains its own evidence",
        maximum(c -> c.gamma2,children),maximum(c -> c.gamma21,children),
        maximum(c -> c.eta,children),minimum(_scattering_sigma,children),
        _composition_shifted(children),maximum(_dc_residual_bound,children),
        children,names,pl,sl,ports,states,model)
    provisional = CompositeScatteringCertificate(values...,"")
    CompositeScatteringCertificate(values...,scattering_digest(provisional))
end

_shifted_residual(certificate::CompositeScatteringCertificate) = certificate.shifted_residual
_scattering_sigma(certificate::CompositeScatteringCertificate) = certificate.sigma
_dc_residual_bound(certificate::CompositeScatteringCertificate) = certificate.dc_residual_bound

function _write_scattering_identity(io,certificate::CompositeScatteringCertificate)
    _delay_write(io,"PortEmbedCertificates ordered direct-sum scattering evidence v1")
    _delay_write(io,certificate.status)
    _delay_write(io,certificate.reason)
    for metadata in (certificate.labels,certificate.port_labels,certificate.state_labels)
        _delay_write(io,metadata)
    end
    for mappings in (certificate.port_ranges,certificate.state_ranges)
        _delay_write(io,length(mappings))
        for range in mappings
            _delay_write(io,first(range))
            _delay_write(io,last(range))
        end
    end
    for array in (certificate.model.A,certificate.model.B,certificate.model.C,
                  certificate.model.D,certificate.model.z0)
        write_numeric(io,array)
    end
    for value in (certificate.gamma2,certificate.gamma21,certificate.eta,
                  certificate.sigma,certificate.shifted_residual,certificate.dc_residual_bound)
        _delay_write(io,value)
    end
    _delay_write(io,length(certificate.certificates))
    for child in certificate.certificates
        _delay_write(io,string(typeof(child)))
        _write_scattering_identity(io,child)
        for metadata in (child.status,child.reason,child.snapshot)
            _delay_write(io,metadata)
        end
    end
end

function _replay_scattering(certificate::CompositeScatteringCertificate)
    _require_scattering_identity(certificate)
    fresh = compose_scattering(certificate.certificates;labels=certificate.labels,
        port_labels=certificate.port_labels,state_labels=certificate.state_labels)
    fresh.snapshot == certificate.snapshot ||
        throw(VerificationError("composite model, mappings or bounds do not match replayed constituents"))
    fresh
end

function verify_certificate(certificate::CompositeScatteringCertificate)
    certificate.status == :bounded &&
        scattering_digest(certificate) == certificate.snapshot || return false
    all(verify_certificate,certificate.certificates) || return false
    fresh = compose_scattering(certificate.certificates;labels=certificate.labels,
        port_labels=certificate.port_labels,state_labels=certificate.state_labels)
    fresh.snapshot == certificate.snapshot
end
