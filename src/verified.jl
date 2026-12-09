# Floating-point calculations below choose candidates only. All acceptance
# tests and all returned enclosures are computed with interval arithmetic.

_ivzero() = IntervalArithmetic.interval(0.0)
_ivone() = IntervalArithmetic.interval(1.0)
_iv_exact_zero(x::Interval) = inf(x) == 0 && sup(x) == 0

function _finite_interval(x::IntervalArithmetic.Interval)
    lo, hi = IntervalArithmetic.inf(x), IntervalArithmetic.sup(x)
    return isfinite(lo) && isfinite(hi) && lo <= hi
end

function _ivreal(x)
    x isa Real || throw(ArgumentError("expected a real number or real interval"))
    if x isa IntervalArithmetic.Interval
        _finite_interval(x) || throw(ArgumentError("interval entries must be nonempty and finite"))
    else
        isfinite(x) || throw(ArgumentError("matrix entries must be finite"))
    end
    y = IntervalArithmetic.interval(Float64, x)
    _finite_interval(y) ||
        throw(ArgumentError("entries must admit finite Float64 interval bounds"))
    return y
end

"""
    ivmatrix(A::AbstractMatrix)

Enclose the exact stored real entries of `A` in Float64 intervals. Existing
interval entries retain their enclosures (with outward-rounded conversion).
Nonreal, empty-interval, and nonfinite entries are rejected.
"""
function ivmatrix(A::AbstractMatrix)
    eltype(A) <: Complex && throw(ArgumentError("expected a real matrix"))
    result = fill(_ivzero(), size(A))
    for (k, x) in enumerate(A)
        result[k] = _ivreal(x)
    end
    return result
end

function _square_matrix(A::AbstractMatrix, name::AbstractString = "A")
    size(A, 1) == size(A, 2) ||
        throw(DimensionMismatch("$name must be square"))
    return ivmatrix(A)
end

function _ividentity(n::Integer)
    result = fill(_ivzero(), n, n)
    for i in 1:n
        result[i, i] = _ivone()
    end
    return result
end

_proof_finite(A::AbstractMatrix) = all(_finite_interval, A)

function _abs2_interval(x)
    if x isa Complex
        return _ivreal(real(x))^2 + _ivreal(imag(x))^2
    end
    return _ivreal(x)^2
end

function _abs_interval(x)
    return x isa Complex ? sqrt(_abs2_interval(x)) : abs(_ivreal(x))
end

"""
    norm_upper(A::AbstractMatrix)

Directed-rounded Frobenius norm upper bound, including for matrices of complex
intervals. The result is `Inf` if the bound overflows.
"""
function norm_upper(A::AbstractMatrix)
    total = _ivzero()
    for x in A
        total += _abs2_interval(x)
    end
    return IntervalArithmetic.sup(sqrt(total))
end

"""
    inf_norm_upper(A::AbstractMatrix)

Directed-rounded maximum absolute row-sum bound (the induced infinity norm).
"""
function inf_norm_upper(A::AbstractMatrix)
    bound = 0.0
    for i in axes(A, 1)
        rowsum = _ivzero()
        for j in axes(A, 2)
            rowsum += _abs_interval(A[i, j])
        end
        bound = max(bound, IntervalArithmetic.sup(rowsum))
    end
    return bound
end

function _symmetric_hull(A::AbstractMatrix)
    result = copy(A)
    for j in axes(A, 2), i in (j + 1):size(A, 1)
        lo = min(IntervalArithmetic.inf(A[i, j]), IntervalArithmetic.inf(A[j, i]))
        hi = max(IntervalArithmetic.sup(A[i, j]), IntervalArithmetic.sup(A[j, i]))
        result[i, j] = result[j, i] = IntervalArithmetic.interval(lo, hi)
    end
    return result
end

"""
    verified_spd(A::AbstractMatrix) -> Bool

Prove positive definiteness by outward-rounded interval Cholesky. `A` must be
a square, finite, real symmetric enclosure, with identical endpoint bounds on
mirrored entries. This proves every symmetric matrix in that enclosure SPD;
failure to prove a positive pivot returns `false`, not an eigenvalue guess.
The empty matrix is vacuously positive definite.
"""
function verified_spd(A::AbstractMatrix)
    X = _square_matrix(A)
    n = size(X, 1)
    for j in 1:n, i in (j + 1):n
        if IntervalArithmetic.inf(X[i, j]) != IntervalArithmetic.inf(X[j, i]) ||
           IntervalArithmetic.sup(X[i, j]) != IntervalArithmetic.sup(X[j, i])
            throw(ArgumentError("A must be a symmetric interval enclosure"))
        end
    end
    L = fill(_ivzero(), n, n)
    for j in 1:n
        pivot = X[j, j]
        for k in 1:(j - 1)
            pivot -= L[j, k]^2
        end
        (_finite_interval(pivot) && IntervalArithmetic.inf(pivot) > 0) || return false
        L[j, j] = sqrt(pivot)
        for i in (j + 1):n
            entry = X[i, j]
            for k in 1:(j - 1)
                entry -= L[i, k] * L[j, k]
            end
            L[i, j] = entry / L[j, j]
            _finite_interval(L[i, j]) || return false
        end
    end
    return true
end

function _prove_symmetric_spd(A::AbstractMatrix)
    _proof_finite(A) || return false
    return verified_spd(_symmetric_hull(A))
end

function _midpoint_matrix(A::AbstractMatrix)
    result = Matrix{Float64}(undef, size(A))
    for k in eachindex(A)
        result[k] = Float64(IntervalArithmetic.mid(A[k]))
    end
    return result
end

"""
    verified_inverse(A::AbstractMatrix)

Enclose every inverse entry using `R = inv(mid.(A))` and the verified residual
`E = I - R*A`. The sufficient test is `rho = ||E||∞ < 1`; column `j` has
error at most `rho/(1-rho) * maximum(abs.(R[:,j]))`. Throws `VerificationError`
when a candidate or its Neumann proof cannot be obtained.
"""
function verified_inverse(A::AbstractMatrix)
    X = _square_matrix(A)
    n = size(X, 1)
    n == 0 && return X
    R = try
        LinearAlgebra.inv(_midpoint_matrix(X))
    catch error
        if error isa LinearAlgebra.SingularException ||
           error isa LinearAlgebra.LAPACKException
            throw(VerificationError("could not compute an inverse candidate"))
        end
        rethrow()
    end
    all(isfinite, R) || throw(VerificationError("inverse candidate is nonfinite"))
    RI = ivmatrix(R)
    E = _ividentity(n) - RI * X
    _proof_finite(E) || throw(VerificationError("inverse residual is nonfinite"))
    rho = inf_norm_upper(E)
    rho < 1 || throw(VerificationError("inverse Neumann test failed: residual norm is $rho"))
    r = _ivreal(rho)
    factor = r / (_ivone() - r)
    result = copy(RI)
    for j in 1:n
        column_bound = maximum(abs.(R[:, j]))
        radius = IntervalArithmetic.sup(factor * _ivreal(column_bound))
        isfinite(radius) || throw(VerificationError("inverse enclosure overflowed"))
        error = IntervalArithmetic.interval(-radius, radius)
        for i in 1:n
            result[i, j] = RI[i, j] + error
        end
    end
    _proof_finite(result) || throw(VerificationError("inverse enclosure overflowed"))
    return result
end

"""
    verified_exp(A::AbstractMatrix, t; order::Integer=20)

Enclose `exp(A*t)` for a square real interval matrix and finite nonnegative
real/interval time. Scaling and squaring uses an interval Taylor polynomial.
For `a = ||A*t/2^s||∞ ≤ 1/2`, the tail is bounded by
`a^(order+1)/(order+1)! / (1-a/(order+2))` in the induced infinity norm.
Every entry receives this bound before squaring. A stored Float64 time is
treated as exact; a time interval encloses every time in its range.
"""
function verified_exp(A::AbstractMatrix, t; order::Integer = 20)
    order >= 0 || throw(ArgumentError("Taylor order must be nonnegative"))
    order < typemax(Int) - 2 || throw(ArgumentError("Taylor order is too large"))
    X = _square_matrix(A)
    time = _ivreal(t)
    IntervalArithmetic.inf(time) >= 0 ||
        throw(ArgumentError("time must be nonnegative"))
    n = size(X, 1)
    (n == 0 || _iv_exact_zero(time)) && return _ividentity(n)
    X = X .* time
    _proof_finite(X) || throw(VerificationError("exponential argument overflowed"))
    a = inf_norm_upper(X)
    isfinite(a) || throw(VerificationError("exponential norm bound overflowed"))
    squarings = 0
    two = _ivreal(2)
    while a > 0.5
        X = X ./ two
        a = inf_norm_upper(X)
        squarings += 1
    end
    term, result = _ividentity(n), _ividentity(n)
    for k in 1:order
        term = (term * X) ./ _ivreal(k)
        result += term
    end
    alpha = _ivreal(a)
    first_omitted = _ivone()
    for k in 1:(order + 1)
        first_omitted = first_omitted * alpha / _ivreal(k)
    end
    ratio = alpha / _ivreal(order + 2)
    IntervalArithmetic.sup(ratio) < 1 ||
        throw(VerificationError("Taylor remainder ratio is not below one"))
    tail = first_omitted / (_ivone() - ratio)
    radius = IntervalArithmetic.sup(tail)
    isfinite(radius) || throw(VerificationError("Taylor remainder overflowed"))
    error = IntervalArithmetic.interval(-radius, radius)
    result = result .+ error
    _proof_finite(result) || throw(VerificationError("Taylor enclosure overflowed"))
    for _ in 1:squarings
        result = result * result
        _proof_finite(result) || throw(VerificationError("exponential enclosure overflowed"))
    end
    return result
end

function _lyap_candidate(A::Matrix{Float64}, Q::Matrix{Float64})
    (all(isfinite, A) && all(isfinite, Q)) || return nothing
    candidate = try
        LinearAlgebra.lyap(A, Q)
    catch error
        if error isa LinearAlgebra.SingularException ||
           error isa LinearAlgebra.LAPACKException
            return nothing
        end
        rethrow()
    end
    all(isfinite, candidate) || return nothing
    # Symmetrization is safe here: this merely selects an exact stored
    # candidate, whose definiteness and residual are subsequently verified.
    for j in axes(candidate, 2), i in (j + 1):size(candidate, 1)
        entry = candidate[i, j] / 2 + candidate[j, i] / 2
        candidate[i, j] = candidate[j, i] = entry
    end
    return ivmatrix(candidate)
end

function _forcing_scale(Q::Matrix{Float64})
    all(isfinite, Q) || return nothing
    scale = maximum(abs, Q; init = 0.0)
    return iszero(scale) ? 1.0 : scale
end

"""
    stability_witness(A::AbstractMatrix)

Return an interval-enclosed Lyapunov candidate `P` only after verifying both
`P > 0` and `-(A'P + PA) > 0`. Return `nothing` if this sufficient proof fails;
invalid inputs still throw. The empty state matrix has an empty witness.
"""
function stability_witness(A::AbstractMatrix)
    X = _square_matrix(A)
    n = size(X, 1)
    n == 0 && return X
    candidate = _lyap_candidate(Matrix(transpose(_midpoint_matrix(X))),
                               Matrix{Float64}(LinearAlgebra.I, n, n))
    candidate === nothing && return nothing
    verified_spd(candidate) || return nothing
    _prove_symmetric_spd(-(transpose(X) * candidate + candidate * X)) || return nothing
    return candidate
end

function _state_space_intervals(A::AbstractMatrix, B::AbstractMatrix,
                                C::AbstractMatrix, D::AbstractMatrix)
    n = size(A, 1)
    size(A, 2) == n || throw(DimensionMismatch("A must be square"))
    size(B, 1) == n || throw(DimensionMismatch("B must have $n rows"))
    size(C, 2) == n || throw(DimensionMismatch("C must have $n columns"))
    size(D) == (size(C, 1), size(B, 2)) ||
        throw(DimensionMismatch("D must have size (size(C,1), size(B,2))"))
    return ivmatrix(A), ivmatrix(B), ivmatrix(C), ivmatrix(D)
end

function _gain_test(H::AbstractMatrix, F::AbstractMatrix, J::AbstractMatrix, beta::Float64)
    n, m = size(H, 1), size(J, 1)
    beta_interval = _ivreal(beta)
    beta2 = beta_interval^2
    _finite_interval(beta2) || return false
    K = fill(_ivzero(), n + m, n + m)
    K[1:n, 1:n] = H
    K[1:n, (n + 1):(n + m)] = -F
    K[(n + 1):(n + m), 1:n] = -transpose(F)
    K[(n + 1):(n + m), (n + 1):(n + m)] = -J
    for i in 1:m
        K[n + i, n + i] += beta2
    end
    return _prove_symmetric_spd(K)
end

function _search_gain(H::AbstractMatrix, F::AbstractMatrix, J::AbstractMatrix,
                      initial::Float64)
    (_proof_finite(H) && _proof_finite(F) && _proof_finite(J) &&
     isfinite(initial)) || return nothing
    lower, upper = 0.0, max(1.0, initial)
    while !_gain_test(H, F, J, upper)
        lower = upper
        upper *= 2
        (isfinite(upper) && upper <= sqrt(floatmax(Float64))) || return nothing
    end
    for _ in 1:40
        trial = lower + (upper - lower) / 2
        (lower < trial < upper) || break
        if _gain_test(H, F, J, trial)
            upper = trial
        else
            lower = trial
        end
    end
    return upper
end

"""
    gain_witness(A::AbstractMatrix, B::AbstractMatrix,
                 C::AbstractMatrix, D::AbstractMatrix)

Return `(; P, beta)` with a verified strict induced-L2 gain bound `beta`
(not its square), or `nothing` if no sufficient witness is found. Candidates
solve midpoint Lyapunov equations with `Q = C'C + qI`, where `q` is scaled
relative to the entries of the midpoint `C'C`; interval verification
proves `P > 0` and the negative bounded-real KYP matrix
`[A'P+PA+C'C  PB+C'D; B'P+D'C  D'D-beta^2*I]` negative definite.
An identically zero channel has gain zero, but state stability is still
verified. Static systems (`n == 0`) and empty input/output spaces are allowed.
"""
function gain_witness(A::AbstractMatrix, B::AbstractMatrix,
                      C::AbstractMatrix, D::AbstractMatrix)
    X, U, V, W = _state_space_intervals(A, B, C, D)
    n = size(X, 1)
    if all(_iv_exact_zero, W) && (all(_iv_exact_zero, U) || all(_iv_exact_zero, V))
        P = stability_witness(X)
        return P === nothing ? nothing : (; P, beta = 0.0)
    end
    J = transpose(W) * W
    initial = norm_upper(W)
    if n == 0
        P = fill(_ivzero(), 0, 0)
        beta = _search_gain(P, fill(_ivzero(), 0, size(U, 2)), J, initial)
        return beta === nothing ? nothing : (; P, beta)
    end
    Ac, Cc = _midpoint_matrix(X), _midpoint_matrix(V)
    identity = Matrix{Float64}(LinearAlgebra.I, n, n)
    midpoint_forcing = transpose(Cc) * Cc
    scale = _forcing_scale(midpoint_forcing)
    scale === nothing && return nothing
    best = nothing
    for q in (1.0e-4, 1.0e-2, 1.0, 1.0e2, 1.0e4)
        # Absolute q would be lost against physical output energies of order
        # 1e10, leaving no strict margin for interval parameter uncertainty.
        Q = midpoint_forcing + (q * scale) * identity
        P = _lyap_candidate(Matrix(transpose(Ac)), Q)
        P === nothing && continue
        verified_spd(P) || continue
        H = -(transpose(X) * P + P * X + transpose(V) * V)
        _prove_symmetric_spd(H) || continue
        F = P * U + transpose(V) * W
        beta = _search_gain(H, F, J, initial)
        beta === nothing && continue
        if best === nothing || beta < best.beta
            best = (; P, beta)
        end
    end
    return best
end

"""
    gramian_witness(A::AbstractMatrix, B::AbstractMatrix)

Return an interval-enclosed positive-definite Lyapunov supersolution `G`
with `A*G + G*A' + B*B' < 0`, or `nothing` if not verifiable. Candidates add
a positive `qI`, scaled relative to the midpoint `B*B'`, to the Lyapunov
forcing; the final inequality uses
only the original interval data. Exact zero `B` admits `G = 0` after a
separate stability proof, including for the empty state space.
"""
function gramian_witness(A::AbstractMatrix, B::AbstractMatrix)
    X = _square_matrix(A)
    n = size(X, 1)
    size(B, 1) == n || throw(DimensionMismatch("B must have $n rows"))
    U = ivmatrix(B)
    if all(_iv_exact_zero, U)
        stability_witness(X) === nothing && return nothing
        return fill(_ivzero(), n, n)
    end
    Ac, Bc = _midpoint_matrix(X), _midpoint_matrix(U)
    identity = Matrix{Float64}(LinearAlgebra.I, n, n)
    forcing = U * transpose(U)
    midpoint_forcing = Bc * transpose(Bc)
    scale = _forcing_scale(midpoint_forcing)
    scale === nothing && return nothing
    for q in (1.0e-8, 1.0e-6, 1.0e-4, 1.0e-2, 1.0, 1.0e2)
        G = _lyap_candidate(Ac, midpoint_forcing + (q * scale) * identity)
        G === nothing && continue
        verified_spd(G) || continue
        residual = -(X * G + G * transpose(X) + forcing)
        _prove_symmetric_spd(residual) && return G
    end
    return nothing
end
