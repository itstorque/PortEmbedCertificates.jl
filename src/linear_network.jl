function _network_token(value, what)
    value isa AbstractString && !isempty(strip(value)) &&
        !any(isspace,value) || throw(ArgumentError("$what must be a nonempty token"))
    lowercase(String(value))
end

_network_node(value) = (node = _network_token(value,"node"); node == "gnd" ? "0" : node)

"""
    ScatteringBlockBinding(name, certificate; ports)

Bind one measured rational scattering certificate to oriented native circuit
ports, for example `ports=[("in","0"),("out","0")]`. The instance name and
port order are part of the proof identity. Evidence is copied; separate blocks
retain separate measurement grids and physical assumptions.
"""
struct ScatteringBlockBinding{C<:AbstractScatteringCertificate,N}
    name::String
    certificate::C
    ports::NTuple{N,Tuple{String,String}}
    snapshot::String
end

function _network_block_digest(binding::ScatteringBlockBinding)
    io = IOBuffer()
    _delay_write(io,"PortEmbedCertificates native scattering block binding v1")
    _delay_write(io,binding.name)
    _delay_write(io,binding.ports)
    _delay_write(io,scattering_digest(binding.certificate))
    bytes2hex(sha256(take!(io)))
end

function ScatteringBlockBinding(name,certificate::AbstractScatteringCertificate;ports)
    _require_scattering_identity(certificate)
    entries = Tuple(begin
        port isa Tuple && length(port)==2 ||
            throw(ArgumentError("each scattering port must be a (positive,negative) tuple"))
        p,n = _network_node(port[1]),_network_node(port[2])
        p != n || throw(ArgumentError("a scattering port cannot short its own terminals"))
        (p,n)
    end for port in ports)
    length(entries)==length(certificate.model.z0) ||
        throw(DimensionMismatch("one oriented terminal pair is required per scattering port"))
    copied = deepcopy(certificate)
    provisional = ScatteringBlockBinding(_network_token(name,"block name"),copied,entries,"")
    ScatteringBlockBinding(provisional.name,copied,entries,_network_block_digest(provisional))
end

"""A physical linear circuit observable used by the native network builder."""
abstract type CircuitObservable end

"""
    CircuitVoltage(positive, negative="0"; label)

Observe a node-to-node voltage, in volts. Both node names must exist in the
assembled circuit; `"0"` and `"gnd"` denote ground.
"""
struct CircuitVoltage <: CircuitObservable
    positive::String
    negative::String
    label::String
    function CircuitVoltage(positive,negative="0";label=nothing)
        p,n = _network_node(positive),_network_node(negative)
        text = label === nothing ? "V($p,$n)" : _delay_provenance(label,"output label")
        new(p,n,text)
    end
end

"""
    CircuitCurrent(element; label)

Observe the oriented current of a supported primitive element, in amperes.
Inductor and voltage-source branch currents, resistors, independent current
sources and linear controlled sources are supported. Capacitor-current
derivative observables and arbitrary custom-device currents are not silently
substituted by finite differences.
"""
struct CircuitCurrent <: CircuitObservable
    element::String
    label::String
    function CircuitCurrent(element;label=nothing)
        name = _network_token(element,"current element")
        text = label === nothing ? "I($name)" : _delay_provenance(label,"output label")
        new(name,text)
    end
end

"""
    CircuitState(instance, state; label)
    CircuitState(qualified_coordinate; label)

Observe a declared environment component's internal coordinate. The verified
map uses the native unknown name and unit, not a sampled derivative. This does
not expose an unmeasured hardware S-block's fitted internal realization as a
physical observable.
"""
struct CircuitState <: CircuitObservable
    coordinate::String
    label::String
    function CircuitState(coordinate;label=nothing)
        name=_network_token(coordinate,"internal coordinate")
        text=label===nothing ? name : _delay_provenance(label,"output label")
        new(name,text)
    end
end
CircuitState(instance,state;kwargs...) = CircuitState(
    _network_token(instance,"instance")*"."*_network_token(state,"state");kwargs...)

"""
    DescriptorEmbedding

Model-bound coupled nominal/residual environment obtained by verified joint
descriptor elimination. Unlike `MultiEmbedding`, its states may already mix
the native environment and the nominal scattering states. Construct through
`circuitdynamics_linear_network`, not by treating its matrices as a second
uncoupled S-block.
"""
struct DescriptorEmbedding <: AbstractMultiEmbedding
    model::RationalScattering
    model_snapshot::String
    reduction::VerifiedDescriptorReduction
    A::Matrix{Interval{Float64}}
    B_u::Matrix{Interval{Float64}}
    Bw::Matrix{Interval{Float64}}
    Ca::Matrix{Interval{Float64}}
    Dau::Matrix{Interval{Float64}}
    Daw::Matrix{Interval{Float64}}
    L_y::Matrix{Interval{Float64}}
    Jy::Matrix{Interval{Float64}}
    Ky::Matrix{Interval{Float64}}
    source_labels::Vector{String}
    source_units::Vector{String}
    output_labels::Vector{String}
    output_units::Vector{String}
    provenance::String
    snapshot::String
end

function _multi_embedding_digest(e::DescriptorEmbedding)
    io = IOBuffer()
    _delay_write(io,"PortEmbedCertificates coupled descriptor embedding v1")
    for value in (nominal_digest(e.model),e.model_snapshot,
            _descriptor_digest(e.reduction),e.reduction.snapshot,e.A,e.B_u,e.Bw,
            e.Ca,e.Dau,e.Daw,e.L_y,e.Jy,e.Ky,e.source_labels,e.source_units,
            e.output_labels,e.output_units,e.provenance)
        _delay_write(io,value)
    end
    bytes2hex(sha256(take!(io)))
end

function _require_multi_identity(e::DescriptorEmbedding,certificate=nothing)
    nominal_digest(e.model)==e.model_snapshot &&
        _descriptor_digest(e.reduction)==e.reduction.snapshot &&
        _multi_embedding_digest(e)==e.snapshot ||
        throw(VerificationError("descriptor embedding inputs, reduction or metadata changed"))
    if certificate !== nothing
        _require_scattering_identity(certificate)
        nominal_digest(certificate.model)==e.model_snapshot ||
            throw(VerificationError("descriptor embedding belongs to a different scattering nominal"))
    end
    nothing
end

function _descriptor_embedding(model,reduction,source_labels,source_units,
        output_labels,output_units,provenance)
    p,m,q = length(source_labels),length(model.z0),length(output_labels)
    size(reduction.B,2)==p+m && size(reduction.C,1)==m+q ||
        throw(DimensionMismatch("descriptor channels must be [sources; residuals] and [incident waves; outputs]"))
    labels = _multi_strings(source_labels,p,"source_labels";unique_values=true)
    units = _multi_strings(source_units,p,"source_units")
    outputs = _multi_strings(output_labels,q,"output_labels";unique_values=true)
    outunits = _multi_strings(output_units,q,"output_units")
    copied = RationalScattering(model.A,model.B,model.C,model.D;z0=model.z0)
    r = deepcopy(reduction)
    args = (copied,nominal_digest(copied),r,copy(r.A),r.B[:,1:p],r.B[:,p+1:p+m],
        r.C[1:m,:],r.D[1:m,1:p],r.D[1:m,p+1:p+m],
        r.C[m+1:m+q,:],r.D[m+1:m+q,1:p],r.D[m+1:m+q,p+1:p+m],
        labels,units,outputs,outunits,_delay_provenance(provenance,"network provenance"))
    provisional = DescriptorEmbedding(args...,"")
    DescriptorEmbedding(args...,_multi_embedding_digest(provisional))
end

function _multi_projection(e::DescriptorEmbedding,amplitudes,row)
    v = reshape(interval.(amplitudes),:,1)
    Embedding(e.A,e.B_u*v,e.Bw,e.Ca,e.Dau*v,e.Daw,
        e.L_y[row:row,:],e.Jy[row:row,:]*v,e.Ky[row:row,:];nominal=e.model)
end

"""
    CircuitLinearNetwork

A native CircuitDynamics circuit plus its verified index-one linear
reduction, explicit measured-block bindings, observables and source ordering.
Construct with `circuitdynamics_linear_network`. The production solve and
physical proof are separate: successful construction or simulation does not
guarantee that residual-loop witnesses or an accuracy request will pass.
"""
struct CircuitLinearNetwork{C}
    compiled::C
    environment::C
    blocks::Vector{ScatteringBlockBinding}
    components::Vector{LinearComponentBinding}
    scattering::AbstractScatteringCertificate
    embedding::DescriptorEmbedding
    observables::Vector{CircuitObservable}
    source_names::Vector{String}
    zero_sources::Vector{String}
    provenance::String
    snapshot::String
end

function _coupled_network_descriptor(E,K,B,T,model,H,J;limits=(;))
    ne,ns,m,p,q = size(E,1),size(model.A,1),length(model.z0),size(B,2),size(H,1)
    nr = ne+ns+m
    mass = zeros(Rational{BigInt},nr,nr)
    mass[1:ne,1:ne] = E
    for j in 1:ns
        mass[ne+j,ne+j] = 1
    end
    f = zeros(Interval{Float64},nr,nr)
    b = zeros(Interval{Float64},nr,p+m)
    c = zeros(Interval{Float64},m+q,nr)
    d = zeros(Interval{Float64},m+q,p+m)
    a0,b0,c0,d0 = map(ivmatrix,(model.A,model.B,model.C,model.D))
    v = ivmatrix(T)
    z = Diagonal(sqrt.(interval.(model.z0)))
    g = Diagonal(1 ./ sqrt.(interval.(model.z0)))
    ix,is,ia = 1:ne,ne+1:ne+ns,ne+ns+1:nr
    f[ix,ix] = -ivmatrix(K)
    f[ix,is] = transpose(v)*g*c0
    f[ix,ia] = -transpose(v)*g*(_ividentity(m)-d0)
    f[is,is],f[is,ia] = a0,b0
    f[ia,ix],f[ia,is],f[ia,ia] = v,-z*c0,-z*(_ividentity(m)+d0)
    b[ix,1:p],b[ix,p+1:p+m] = ivmatrix(B),transpose(v)*g
    b[ia,p+1:p+m] = -z
    c[1:m,ia] = _ividentity(m)
    c[m+1:m+q,ix],d[m+1:m+q,1:p] = ivmatrix(H),ivmatrix(J)
    reduce_linear_descriptor(mass,f,b,c,d;limits...)
end
