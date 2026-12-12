"""
An owned native closed-IR circuit and its verified regular explicit reduction.
Construct with [`circuitdynamics_ir_network`](@ref). Storage is exactly affine
with constant coefficients; nonlinear algebraic feedback is explicitly refused.
Construction is admission evidence, not a physical scattering-loop certificate.
"""
struct CircuitIRNetwork{C,D}
    compiled::C
    linear::CircuitLinearNetwork
    devices::D
    scattering::AbstractScatteringCertificate
    state_map::Matrix{Float64}
    channels::NamedTuple
    observables::Vector{CircuitObservable}
    source_names::Vector{String}
    residual_dimension::Int
    hardware_regime::NamedTuple{(:lti_power,:bias,:temperature),Tuple{String,String,String}}
    provenance::String
    snapshot::String
end

"""
    circuitdynamics_ir_network(assembly_or_family; blocks, outputs,
        hardware_regime, provenance, parameter_bounds=(;), components=[], ...)

Extract all extra closed-IR native terminal devices, including multi-terminal
couplings and internal states, without a second constitutive equation.
Parameter boxes are immutable named tuples indexed by native instance name.
Exact graph analysis must prove constant affine storage. A verified descriptor
reduction and zero instantaneous feedback into active nonlinear coordinates
are required. Arbitrary nonlinear storage/algebraic loops are not admitted.
Voltage maps may be sharpened using exact zero-storage internal constitutive
rows, retaining every other local coordinate and its native units. Terminal
KCL contributions are never treated as standalone algebraic identities.
"""
function circuitdynamics_ir_network end

"""
    circuitdynamics_ir_transient(network, times; sources, solver_options=(;))

Run the retained original native kernels from zero storage. Return independent
state snapshots, physical output snapshots and a `HermiteTrace` candidate.
Sources use `waveform_nominal`, with explicit `waveform_breakpoints`; no bounds
are inferred from callbacks or solver samples.
"""
function circuitdynamics_ir_transient end

struct _IRFrozenMatrix{T,N} <: AbstractMatrix{T}
    entries::NTuple{N,T}
    dimensions::Tuple{Int,Int}
    function _IRFrozenMatrix(::Type{T},entries::NTuple{N,T},dimensions::Tuple{Int,Int}) where {T,N}
        isbitstype(T) && all(>=(0),dimensions) &&
            (dimensions[2]==0 || dimensions[1]<=typemax(Int)÷dimensions[2]) &&
            prod(dimensions)==N ||
            throw(ArgumentError("frozen native matrices need immutable scalar entries and valid dimensions"))
        new{T,N}(entries,dimensions)
    end
end
Base.size(matrix::_IRFrozenMatrix) = matrix.dimensions
Base.IndexStyle(::Type{<:_IRFrozenMatrix}) = IndexLinear()
Base.getindex(matrix::_IRFrozenMatrix,i::Int) = matrix.entries[i]
function Base.getindex(matrix::_IRFrozenMatrix,i::Int,j::Int)
    @boundscheck checkbounds(matrix,i,j)
    matrix.entries[i+(j-1)*size(matrix,1)]
end
Base.similar(::_IRFrozenMatrix,::Type{T},dimensions::Dims) where T =
    Array{T}(undef,dimensions)

function _native_ir_deeply_immutable(value;allow_functions=false)
    value isa Union{String,Symbol,Nothing} && return true
    value isa Union{Type,Ptr} && return false
    value isa Function && !allow_functions && return false
    ismutabletype(typeof(value)) && return false
    value isa AbstractArray && !(value isa _IRFrozenMatrix) && return false
    all(name -> _native_ir_deeply_immutable(getfield(value,name);allow_functions),
        fieldnames(typeof(value)))
end

function _native_ir_proof_digest end

struct _NativeIRProofModel{C<:NamedTuple,D<:Tuple}
    channels::C
    devices::D
    source_names::Tuple{Vararg{String}}
    residual_dimension::Int
    output_units::Tuple{Vararg{String}}
    origin_snapshot::String
    provenance::String
    snapshot::String
    function _NativeIRProofModel(channels::C,devices::D,source_names,
            residual_dimension,output_units,origin_snapshot,provenance) where {C<:NamedTuple,D<:Tuple}
        payload = (channels,devices,source_names,residual_dimension,output_units,
            origin_snapshot,provenance)
        _native_ir_deeply_immutable(payload) ||
            throw(ArgumentError("native proof models cannot retain mutable storage, compiler objects or callbacks"))
        digest = _native_ir_proof_digest(payload)
        new{C,D}(channels,devices,source_names,residual_dimension,output_units,
            origin_snapshot,provenance,digest)
    end
end

"""
A whole-box field derived from the same closed graphs and verified descriptor
maps as the native production circuit. Source-family assurance is preserved:
an assumed source can never produce an audited field. Construct with `native_ir_field`.

`.network` is a fully immutable mathematical proof snapshot, not the mutable
production `CircuitIRNetwork`. Its `origin_snapshot` records the native network
identity checked when freezing. Subsequent native mutations cannot change this
field's values; associated physical certificates separately retain and validate
their original native circuit at construction, query and replay.
"""
struct NativeIRField{N<:_NativeIRProofModel,S<:Tuple,D<:Tuple} <: AbstractHermiteField
    network::N
    sources::S
    disturbance::D
    physical::Bool
    domain::Tuple{Vararg{Interval{Float64}}}
    provenance::String
    function NativeIRField(network::N,sources::S,disturbance::D,physical::Bool,
            domain::Tuple{Vararg{Interval{Float64}}},provenance::String) where
            {N<:_NativeIRProofModel,S<:Tuple,D<:Tuple}
        _native_ir_deeply_immutable(sources;allow_functions=true) ||
            throw(ArgumentError("native field sources must have immutable owned data; opaque source assurance remains assumed"))
        all(x -> x isa Interval{Float64} && _finite_interval(x) &&
            isguaranteed(x) && decoration(x)==com,(disturbance...,domain...)) ||
            throw(ArgumentError("native field disturbance/domain need finite guaranteed COM intervals"))
        length(sources)==length(network.source_names) &&
            length(disturbance)==network.residual_dimension &&
            length(domain)==size(network.channels.A,1) ||
            throw(DimensionMismatch("native immutable field dimensions"))
        new{N,S,D}(network,sources,disturbance,physical,domain,provenance)
    end
end

"""
    native_ir_field(network, sources; disturbance, physical=true, domain=nothing)

`disturbance` encloses the measured S-block residual in actual power-wave
coordinates. Physical fields use declared parameter/source ranges; nominal
fields use point parameters and nominal source laws over whole time boxes.
Every original IR node (including unused nodes) is checked on each lifted box.
The mutable circuit is validated once and frozen into tuple-backed proof data;
no mutable network, parameter, matrix or source backing is retained by the field.
"""
function native_ir_field end
function ir_incident end
function ir_observables end
function ir_incident_jacobian_w end
"""
    _ir_incident_evaluation(field, T, X) -> (; value, jacobian_w)

Private call-scoped incident-wave evaluation. Both guaranteed interval results
share one derivative-enabled, all-node-checked lifting; no inputs are cached.
"""
function _ir_incident_evaluation end

"""
    _ir_observable_state_jacobian(field, T, X)

Private whole-box output Jacobian with respect to the independent states.
Sources, S-residual inputs and each member's parameters are held fixed. This
does not include time derivatives of sources, residuals or parameters.
"""
function _ir_observable_state_jacobian end
function _require_native_ir_network end
