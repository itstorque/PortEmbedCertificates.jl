const _DescriptorRational = Rational{BigInt}
const _DescriptorScalar = Union{_DescriptorRational,Interval{Float64}}

"""
    VerifiedDescriptorReduction

Replayable, simulation-independent reduction of `E*x' = F*x + B*u`,
`y = C*x + D*u`. `inputs` contains private copies of the supplied matrices:
rational-valued scalar entries are stored as `Rational{BigInt}`; intervals
and other exact reals in `F,B,C,D` are outward-enclosed in `Interval{Float64}`.
`rank` is the exact rank of `E`;
the exact, invertible transformations satisfy
`L * inputs.E * T == normalized_E == diag(I_rank, 0)`.

`A`, `B`, `C`, `D` enclose the reduced state-space matrices. Physical states
are reconstructed by `x = R_x*z_d + R_u*u`. `algebraic_inverse` encloses the
inverse of the transformed algebraic block (empty for an ordinary ODE).
All interval statements cover every member of the input enclosures.

The struct is immutable but its arrays are not. `verify_certificate` checks
the snapshot and replays both exact elimination and interval reduction;
changing an input, transformation, enclosure, or resource limit invalidates it.
"""
struct VerifiedDescriptorReduction
    inputs::NamedTuple{(:E,:F,:B,:C,:D),
        Tuple{Matrix{_DescriptorRational},Matrix{_DescriptorScalar},
              Matrix{_DescriptorScalar},Matrix{_DescriptorScalar},Matrix{_DescriptorScalar}}}
    rank::Int
    L::Matrix{_DescriptorRational}
    T::Matrix{_DescriptorRational}
    normalized_E::Matrix{_DescriptorRational}
    algebraic_inverse::Matrix{Interval{Float64}}
    A::Matrix{Interval{Float64}}
    B::Matrix{Interval{Float64}}
    C::Matrix{Interval{Float64}}
    D::Matrix{Interval{Float64}}
    R_x::Matrix{Interval{Float64}}
    R_u::Matrix{Interval{Float64}}
    limits::NamedTuple{(:max_unknowns,:max_rational_bits,:max_exact_operations,
                        :max_exact_work_bits),NTuple{4,Int}}
    snapshot::String
end

mutable struct _DescriptorBudget
    max_bits::Int
    operations_left::Int
    work_bits_left::Int
end

_descriptor_bits(x::Integer) = ndigits(x; base=2)

function _descriptor_charge!(budget::_DescriptorBudget, x::_DescriptorRational)
    bits_n, bits_d = _descriptor_bits(numerator(x)), _descriptor_bits(denominator(x))
    max(bits_n,bits_d) <= budget.max_bits ||
        throw(ArgumentError("descriptor exact arithmetic exceeded max_rational_bits"))
    budget.operations_left > 0 ||
        throw(ArgumentError("descriptor exact arithmetic exceeded max_exact_operations"))
    bits_n + bits_d <= budget.work_bits_left ||
        throw(ArgumentError("descriptor exact arithmetic exceeded max_exact_work_bits"))
    budget.operations_left -= 1
    budget.work_bits_left -= bits_n + bits_d
    return x
end

function _descriptor_exact(x, budget::_DescriptorBudget)
    x isa Union{Integer,Rational,AbstractFloat} && !(x isa Interval) ||
        throw(ArgumentError("descriptor exact entries must be integers, rationals, or binary floats; E cannot contain intervals"))
    isfinite(x) || throw(ArgumentError("descriptor entries must be finite"))
    if x isa Rational
        max(_descriptor_bits(numerator(x)),_descriptor_bits(denominator(x))) <= budget.max_bits ||
            throw(ArgumentError("descriptor input exceeded max_rational_bits"))
    elseif x isa Integer
        _descriptor_bits(x) <= budget.max_bits ||
            throw(ArgumentError("descriptor input exceeded max_rational_bits"))
    elseif !iszero(x)
        # Bound conversion before allocating a possibly enormous dyadic integer.
        max(abs(BigInt(exponent(x))),BigInt(precision(x))) <= budget.max_bits ||
            throw(ArgumentError("descriptor float conversion exceeded max_rational_bits"))
    end
    return _descriptor_charge!(budget,deepcopy(_DescriptorRational(x)))
end

function _descriptor_exact_matrix(A,budget)
    result = Matrix{_DescriptorRational}(undef,size(A))
    for (i,x) in enumerate(A)
        result[i] = _descriptor_exact(x,budget)
    end
    return result
end

function _descriptor_input_matrix(A,budget)
    result = Matrix{_DescriptorScalar}(undef,size(A))
    for (i,x) in enumerate(A)
        result[i] = x isa Union{Integer,Rational,AbstractFloat} ?
            _descriptor_exact(x,budget) : _ivreal(x)
    end
    return result
end

function _descriptor_limits(max_unknowns,max_rational_bits,max_exact_operations,
                            max_exact_work_bits)
    values = (max_unknowns,max_rational_bits,max_exact_operations,max_exact_work_bits)
    caps = (128,16384,50_000_000,1_000_000_000)
    names = (:max_unknowns,:max_rational_bits,:max_exact_operations,:max_exact_work_bits)
    for (value,cap,name) in zip(values,caps,names)
        value isa Integer && !(value isa Bool) && 1 <= value <= cap ||
            throw(ArgumentError("$name must be a positive integer no greater than $cap"))
    end
    return NamedTuple{names}(Int.(values))
end

function _descriptor_identity(n)
    result = zeros(_DescriptorRational,n,n)
    for i in 1:n
        result[i,i] = 1
    end
    return result
end

function _descriptor_exact_product(A,B,budget)
    size(A,2) == size(B,1) || throw(DimensionMismatch("invalid exact descriptor product"))
    result = zeros(_DescriptorRational,size(A,1),size(B,2))
    for j in axes(B,2), k in axes(A,2)
        iszero(B[k,j]) && continue
        for i in axes(A,1)
            iszero(A[i,k]) && continue
            term = _descriptor_charge!(budget,A[i,k]*B[k,j])
            result[i,j] = _descriptor_charge!(budget,result[i,j]+term)
        end
    end
    return result
end

function _descriptor_row_subtract!(A,i,k,factor,budget)
    for j in axes(A,2)
        iszero(A[k,j]) && continue
        term = _descriptor_charge!(budget,factor*A[k,j])
        A[i,j] = _descriptor_charge!(budget,A[i,j]-term)
    end
end

function _descriptor_column_subtract!(A,j,k,factor,budget)
    for i in axes(A,1)
        iszero(A[i,k]) && continue
        term = _descriptor_charge!(budget,factor*A[i,k])
        A[i,j] = _descriptor_charge!(budget,A[i,j]-term)
    end
end

function _descriptor_rank_form(E,budget)
    n = size(E,1)
    W,L,T = deepcopy(E),_descriptor_identity(n),_descriptor_identity(n)
    rank = 0
    for k in 1:n
        pivot = nothing
        for i in k:n
            for j in k:n
                if !iszero(W[i,j])
                    pivot = (i,j)
                    break
                end
            end
            pivot === nothing || break
        end
        pivot === nothing && break
        i,j = pivot
        if i != k
            W[[k,i],:] = W[[i,k],:]
            L[[k,i],:] = L[[i,k],:]
        end
        if j != k
            W[:,[k,j]] = W[:,[j,k]]
            T[:,[k,j]] = T[:,[j,k]]
        end
        scale = W[k,k]
        for column in 1:n
            W[k,column] = _descriptor_charge!(budget,W[k,column]/scale)
            L[k,column] = _descriptor_charge!(budget,L[k,column]/scale)
        end
        for row in 1:n
            row == k && continue
            factor = W[row,k]
            iszero(factor) && continue
            _descriptor_row_subtract!(W,row,k,factor,budget)
            _descriptor_row_subtract!(L,row,k,factor,budget)
        end
        rank = k
    end
    for j in (rank+1):n, k in 1:rank
        factor = W[k,j]
        iszero(factor) && continue
        _descriptor_column_subtract!(W,j,k,factor,budget)
        _descriptor_column_subtract!(T,j,k,factor,budget)
    end
    normal = zeros(_DescriptorRational,n,n)
    for k in 1:rank
        normal[k,k] = 1
    end
    W == normal &&
        _descriptor_exact_product(_descriptor_exact_product(L,E,budget),T,budget) == normal ||
        throw(VerificationError("exact descriptor rank identity failed"))
    return rank,L,T,normal
end

# Do not send rationals through floating-point or interval serialization.
function _descriptor_write(io,x::Rational)
    _delay_write(io,"exact rational")
    _delay_write(io,string(numerator(x);base=16))
    _delay_write(io,string(denominator(x);base=16))
end

function _descriptor_write(io,A::AbstractArray)
    _delay_write(io,"descriptor array")
    _delay_write(io,ndims(A))
    for dimension in size(A)
        _delay_write(io,dimension)
    end
    for x in A
        _descriptor_write(io,x)
    end
end

function _descriptor_write(io,x::NamedTuple)
    for name in keys(x)
        _delay_write(io,name)
        _descriptor_write(io,getfield(x,name))
    end
end

_descriptor_write(io,x) = _delay_write(io,x)

function _descriptor_digest(reduction::VerifiedDescriptorReduction)
    io = IOBuffer()
    _delay_write(io,"PortEmbedCertificates exact-rank index-one descriptor reduction v1")
    for name in fieldnames(VerifiedDescriptorReduction)
        name === :snapshot && continue
        _delay_write(io,name)
        _descriptor_write(io,getfield(reduction,name))
    end
    return bytes2hex(sha256(take!(io)))
end

function _descriptor_finite(A,name)
    _proof_finite(A) ||
        throw(VerificationError("descriptor $name enclosure is nonfinite"))
    return A
end

"""
    reduce_linear_descriptor(E,F,B,C,D; max_unknowns=128,
        max_rational_bits=4096, max_exact_operations=10_000_000,
        max_exact_work_bits=100_000_000)

Construct a verified, exact-rank index-at-most-one descriptor reduction, without
simulation or a numerical rank tolerance. `E` must be a square finite matrix of
known integers, rationals, or binary floating-point scalars (stored floats are
exact dyadics, including arbitrarily small nonzero pivots). Even singleton
intervals in `E` are rejected. `F`, `B`, `C`, `D` may also contain finite real
intervals. Dimensions are `E,F: n×n`, `B: n×m`, `C: p×n`, `D: p×m`;
zero-dimensional blocks are supported.

Exact full-pivot elimination constructs invertible `L,T` and checks
`L*E*T == diag(I_r,0)` in `Rational{BigInt}` arithmetic. The transformed
`Faa` must have a verified interval inverse: singular, higher-index, or
insufficiently resolved algebraic blocks throw `VerificationError`. No
pseudoinverse, regularization, constraint differentiation, or source derivative
is used. Initial physical states must satisfy the reconstructed algebraic
constraint; arbitrary inconsistent initial data are not certified.

For transformed blocks the Schur complements are
`A=Fdd-Fda*inv(Faa)*Fad`, `B=Bd-Fda*inv(Faa)*Ba`,
`C=Cd-Ca*inv(Faa)*Fad`, `D=D-Ca*inv(Faa)*Ba`.
Reconstruction is `R_x=Td-Ta*inv(Faa)*Fad`, `R_u=-Ta*inv(Faa)*Ba`.
All transformed/reduced matrices are computed with outward Float64 intervals;
failure to obtain finite enclosures is refused.

All of `n,m,p` are bounded by `max_unknowns` (hard cap 128). Each exact
numerator/denominator is bounded by `max_rational_bits` (hard cap 16384);
charged scalar conversions/arithmetic are bounded by `max_exact_operations`
(hard cap 50 million) and cumulative result numerator-plus-denominator bit
length by `max_exact_work_bits` (hard cap one billion). Guard failures throw
`ArgumentError`; limits are retained for deterministic certificate replay.
"""
function reduce_linear_descriptor(E,F,B,C,D; max_unknowns=128,
        max_rational_bits=4096,max_exact_operations=10_000_000,
        max_exact_work_bits=100_000_000)
    limits = _descriptor_limits(max_unknowns,max_rational_bits,max_exact_operations,
                                max_exact_work_bits)
    all(x -> x isa AbstractMatrix,(E,F,B,C,D)) ||
        throw(ArgumentError("descriptor inputs must be matrices"))
    n,m,p = size(E,1),size(B,2),size(C,1)
    max(n,m,p) <= limits.max_unknowns ||
        throw(ArgumentError("descriptor state/input/output dimension exceeds max_unknowns"))
    size(E) == (n,n) && size(F) == (n,n) && size(B) == (n,m) &&
        size(C) == (p,n) && size(D) == (p,m) ||
        throw(DimensionMismatch("invalid descriptor matrix dimensions"))
    budget = _DescriptorBudget(limits.max_rational_bits,limits.max_exact_operations,
                               limits.max_exact_work_bits)
    inputs = (;E=_descriptor_exact_matrix(E,budget),
        F=_descriptor_input_matrix(F,budget),B=_descriptor_input_matrix(B,budget),
        C=_descriptor_input_matrix(C,budget),D=_descriptor_input_matrix(D,budget))
    rank,L,T,normal = _descriptor_rank_form(inputs.E,budget)
    Li,Ti = ivmatrix(L),ivmatrix(T)
    transformed_F = _descriptor_finite(Li*ivmatrix(inputs.F)*Ti,"transformed F")
    transformed_B = _descriptor_finite(Li*ivmatrix(inputs.B),"transformed B")
    transformed_C = _descriptor_finite(ivmatrix(inputs.C)*Ti,"transformed C")
    dd,aa = 1:rank,(rank+1):n
    inverse_aa = try
        verified_inverse(transformed_F[aa,aa])
    catch error
        error isa VerificationError || rethrow()
        throw(VerificationError("descriptor algebraic block is singular, higher-index, or not verifiably invertible: $(error.message)"))
    end
    constraint_x = _descriptor_finite(inverse_aa*transformed_F[aa,dd],"algebraic state constraint")
    constraint_u = _descriptor_finite(inverse_aa*transformed_B[aa,:],"algebraic input constraint")
    A = transformed_F[dd,dd]-transformed_F[dd,aa]*constraint_x
    Br = transformed_B[dd,:]-transformed_F[dd,aa]*constraint_u
    Cr = transformed_C[:,dd]-transformed_C[:,aa]*constraint_x
    Dr = ivmatrix(inputs.D)-transformed_C[:,aa]*constraint_u
    R_x = Ti[:,dd]-Ti[:,aa]*constraint_x
    R_u = -Ti[:,aa]*constraint_u
    for (matrix,name) in ((A,"A"),(Br,"B"),(Cr,"C"),(Dr,"D"),(R_x,"R_x"),(R_u,"R_u"))
        _descriptor_finite(matrix,name)
    end
    fields = (inputs,rank,L,T,normal,inverse_aa,A,Br,Cr,Dr,R_x,R_u,limits)
    provisional = VerifiedDescriptorReduction(fields...,"")
    return VerifiedDescriptorReduction(fields...,_descriptor_digest(provisional))
end

function verify_certificate(reduction::VerifiedDescriptorReduction)
    try
        _descriptor_digest(reduction) == reduction.snapshot || return false
        source = reduction.inputs
        fresh = reduce_linear_descriptor(source.E,source.F,source.B,source.C,source.D;
                                         reduction.limits...)
        return fresh.snapshot == reduction.snapshot
    catch error
        error isa Union{VerificationError,ArgumentError,DimensionMismatch} || rethrow()
        false
    end
end
