const _LINEAR_COMPONENT_MAX_COORDINATES = 29

function _linear_stamp_name(value, description)
    value isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("$description must be a name"))
    name = lowercase(String(value))
    !isempty(name) && !any(isspace, name) &&
        !occursin(r"[#{}()=;,:/\\]", name) ||
        throw(ArgumentError("$description must be a nonempty ordinary name token"))
    return name
end

function _linear_stamp_names(values, description)
    values isa Union{Tuple,AbstractVector} ||
        throw(ArgumentError("$description must be an ordered list"))
    names = Tuple(_linear_stamp_name(value, description) for value in values)
    allunique(names) || throw(ArgumentError("$description must be unique ignoring case"))
    return names
end

function _linear_stamp_float(value)
    value isa Union{Integer,AbstractFloat,Rational} && !(value isa Bool) &&
        isfinite(value) ||
        throw(ArgumentError("linear stamp entries must be finite real scalars"))
    converted = Float64(value)
    isfinite(converted) && Rational{BigInt}(converted) == Rational{BigInt}(value) ||
        throw(ArgumentError("linear stamp entries must be exactly Float64-representable"))
    return converted
end

"""
    LinearStampComponent(name, E, K; terminals, states=String[], provenance)

An immutable snapshot of the homogeneous local law `q = E*z`, `f = K*z`,
`d(q)/dt + f = 0`. Coordinates and equation rows are terminal voltages/KCL
contributions first, then the named internal states/state equations.

Entries must be finite, exactly Float64-representable real numbers. Both
matrices obey exact terminal-current/charge conservation (terminal rows sum
to zero) and gauge invariance (terminal-voltage columns sum to zero).
Internal state rows need not be conservative. These algebraic requirements do
not assert passivity, stability, or descriptor regularity.

Names are normalized to lowercase. Matrix properties return fresh copies;
terminal/state names and the backing coefficient snapshots are immutable tuples.
The native CircuitDynamics backend currently supports at most 29 coordinates.
"""
struct LinearStampComponent
    name::String
    terminals::Tuple{Vararg{String}}
    states::Tuple{Vararg{String}}
    provenance::String
    _E::Tuple{Vararg{Float64}}
    _K::Tuple{Vararg{Float64}}
    function LinearStampComponent(name, E::AbstractMatrix, K::AbstractMatrix;
            terminals, states=String[], provenance)
        label = _linear_stamp_name(name, "component name")
        terms = _linear_stamp_names(terminals, "component terminals")
        internal = _linear_stamp_names(states, "component states")
        isempty(terms) && throw(ArgumentError("a component needs at least one terminal"))
        allunique((terms..., internal...)) ||
            throw(ArgumentError("terminal and state names must be distinct"))
        any(t -> t in ("0", "gnd", "time"), terms) &&
            throw(ArgumentError("local terminal names must not be ground or time; bind ground explicitly"))
        any(s -> s in ("0", "gnd", "time") || occursin('.', s), internal) &&
            throw(ArgumentError("internal states need ordinary non-ground names without dots"))
        n = length(terms) + length(internal)
        n <= _LINEAR_COMPONENT_MAX_COORDINATES ||
            throw(ArgumentError("linear components support at most $_LINEAR_COMPONENT_MAX_COORDINATES coordinates"))
        size(E) == size(K) == (n, n) ||
            throw(DimensionMismatch("E and K must be square with one row/column per terminal and state"))
        provenance isa AbstractString && !isempty(strip(provenance)) ||
            throw(ArgumentError("component provenance is required"))
        e, k = Tuple(_linear_stamp_float(x) for x in E), Tuple(_linear_stamp_float(x) for x in K)
        nt = length(terms)
        for (description, entries) in (("E", e), ("K", k))
            coefficient(i, j) = Rational{BigInt}(entries[i + (j-1)*n])
            all(j -> iszero(sum(coefficient(i, j) for i in 1:nt)), 1:n) ||
                throw(ArgumentError("$description must conserve terminal current/charge exactly"))
            all(i -> iszero(sum(coefficient(i, j) for j in 1:nt)), 1:n) ||
                throw(ArgumentError("$description must be exactly invariant under a common terminal voltage"))
        end
        new(label, terms, internal, String(provenance), e, k)
    end
end

function Base.getproperty(component::LinearStampComponent, key::Symbol)
    if key === :E || key === :K
        n = length(getfield(component, :terminals)) + length(getfield(component, :states))
        return reshape(collect(getfield(component, key === :E ? :_E : :_K)), n, n)
    end
    return getfield(component, key)
end

Base.propertynames(::LinearStampComponent, private::Bool=false) =
    private ? (:name, :E, :K, :terminals, :states, :provenance, :_E, :_K) :
              (:name, :E, :K, :terminals, :states, :provenance)

"""
    LinearComponentBinding(name, component; terminals)

Bind every terminal of a `LinearStampComponent`, in declared order, to an
external node. Ground is explicit (`"0"` or `"gnd"`). Repeated node bindings
are allowed; omitted terminals and reserved native time/current probes are not.
Names and node names are lowercase immutable snapshots.
"""
struct LinearComponentBinding
    name::String
    component::LinearStampComponent
    terminals::Tuple{Vararg{String}}
    function LinearComponentBinding(name, component::LinearStampComponent; terminals)
        label = _linear_stamp_name(name, "component binding name")
        terminals isa Union{Tuple,AbstractVector} ||
            throw(ArgumentError("component bindings need an ordered terminal list"))
        nodes = Tuple(let node = _linear_stamp_name(t, "external node")
            node == "gnd" ? "0" : node
        end for t in terminals)
        length(nodes) == length(component.terminals) ||
            throw(DimensionMismatch("bind every component terminal, including ground"))
        new(label, component, nodes)
    end
end
