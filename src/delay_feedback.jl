struct _StepSystem
    A::Matrix{Float64}
    B::Matrix{Float64}
    C::Matrix{Float64}
    D::Matrix{Float64}
    function _StepSystem(A, B, C, D)
        all(matrix -> all(x -> x isa Real && !(x isa Interval) && isfinite(x), matrix),
            (A, B, C, D)) ||
            throw(ArgumentError("nominal step matrices must have finite real, noninterval entries"))
        a, b, c, d = map(matrix -> Matrix{Float64}(matrix), (A, B, C, D))
        n = size(a, 1)
        size(a) == (n, n) && size(b, 1) == n && size(c, 2) == n &&
            size(d) == (size(c, 1), size(b, 2)) ||
            throw(DimensionMismatch("invalid nominal step realization"))
        all(matrix -> all(isfinite, matrix), (a, b, c, d)) ||
            throw(ArgumentError("nominal coefficients overflow Float64"))
        new(a, b, c, d)
    end
end

function _step_series(left::_StepSystem, right::_StepSystem)
    size(left.B, 2) == size(right.C, 1) ||
        throw(DimensionMismatch("cascade input/output sizes differ"))
    nr, nl = size(right.A, 1), size(left.A, 1)
    _StepSystem([right.A zeros(nr, nl); left.B * right.C left.A],
        [right.B; left.B * right.D], [left.D * right.C left.C], left.D * right.D)
end

function _step_values(system::_StepSystem, times, voltage)
    size(system.B, 2) == size(system.C, 1) == 1 ||
        throw(DimensionMismatch("step evaluation requires scalar input and output"))
    n = size(system.A, 1)
    flow = [system.A system.B; zeros(1, n + 1)]
    state = [zeros(n); voltage]
    values = Vector{Float64}(undef, length(times))
    transitions = Dict{Float64,Matrix{Float64}}()
    previous = 0.0
    for (j, time) in enumerate(times)
        h = time - previous
        h >= 0 || throw(ArgumentError("step query times must not decrease"))
        if h > 0
            transition = get(transitions, h, nothing)
            if transition === nothing
                transition = exp(flow * h)
                length(transitions) < 16 && (transitions[h] = transition)
            end
            state = transition * state
        end
        values[j] = dot(vec(system.C), @view(state[1:n])) + system.D[1] * voltage
        previous = time
    end
    all(isfinite, values) || throw(VerificationError("nominal step evaluation overflowed"))
    values
end

"""
Numerical common-delay feedback response, **not a physical error certificate**.
`contributions[1,:]` is the environment's direct response; subsequent rows are
successive delayed echoes. Floating matrix-exponential roundoff is not bounded.
"""
struct DelayedFeedbackResult
    status::Symbol
    certifying::Bool
    reason::String
    method::Symbol
    times::Vector{Float64}
    values::Vector{Float64}
    contributions::Matrix{Float64}
    delay::Float64
    source_voltage::Float64
    echo_count::Int
end

"""
    delayed_feedback_step(model, times; delay, source_voltage=0.2,
        max_echoes=128, max_states=1024,
        A_le, B_b, B_u, C_a, D_b, D_u, L_y, J_y, K_a, K_b)

Interpolation-free numerical method of steps for a proper rational core with
one common **positive** output delay and a rational wave-domain environment.
Environment equations are the same as `embed_environment`. Zero state/history
and a constant scalar source step are required.

Writing `a=R*b+U*u`, `y=Y*b+V*u`, the exact finite-horizon transfer expansion is
`y=V*u + sum(delay(k*delay)*Y*(model*R)^(k-1)*model*U*u, k>=1)`.
Only `floor(T/delay)` echoes can arrive by `T`. Each is integrated by augmented
matrix exponentials, without interpolating historical forcing or omitting
delayed feedthrough. Echo arrival decisions use exact rational time comparisons.

The analytic expansion is exact; its Float64 evaluation is a **nominal
reference**, not a machine-verified error ball or stability claim. Resource
limits throw rather than truncating an echo that can affect the requested time.
For delay zero, first obtain a valid rational/descriptor reduction instead.
"""
function delayed_feedback_step(model::RationalScattering, times;
        delay, source_voltage=0.2, max_echoes=128, max_states=1024,
        A_le, B_b, B_u, C_a, D_b, D_u, L_y, J_y, K_a, K_b)
    tau = _delay_exact_float(delay, "delay"; positive=true)
    voltage = _delay_exact_float(source_voltage, "source_voltage")
    all(x -> x isa Integer && !(x isa Bool) && 1 <= x <= typemax(Int),
        (max_echoes, max_states)) ||
        throw(ArgumentError("max_echoes and max_states must be positive bounded integers"))
    t = [_delay_exact_float(x, "time"; nonnegative=true) for x in times]
    !isempty(t) && all(>(0), diff(t)) ||
        throw(ArgumentError("times must be nonempty and strictly increasing"))
    nl, m = size(A_le, 1), size(model.D, 1)
    size(A_le) == (nl, nl) && size(B_b) == (nl, m) && size(B_u) == (nl, 1) &&
        size(C_a) == (m, nl) && size(D_b) == (m, m) && size(D_u) == (m, 1) &&
        size(L_y) == (1, nl) && size(J_y) == (1, 1) &&
        size(K_a) == (1, m) && size(K_b) == (1, m) ||
        throw(DimensionMismatch("invalid delayed wave environment shapes"))
    core = _StepSystem(model.A, model.B, model.C, model.D)
    reflection = _StepSystem(A_le, B_b, C_a, D_b)
    drive = _StepSystem(A_le, B_u, C_a, D_u)
    output = _StepSystem(A_le, B_b, L_y + K_a * C_a, K_b + K_a * D_b)
    direct = _StepSystem(A_le, B_u, L_y + K_a * C_a, J_y + K_a * D_u)
    exact_delay = Rational{BigInt}(tau)
    count = fld(Rational{BigInt}(last(t)), exact_delay)
    count <= max_echoes ||
        throw(ArgumentError("requested horizon needs $count echoes, exceeding max_echoes=$max_echoes"))
    largest = count * (size(core.A, 1) + nl) + nl
    max(largest, nl) <= max_states ||
        throw(ArgumentError("echo realization needs $largest states, exceeding max_states=$max_states"))
    echoes = Int(count)
    contributions = zeros(echoes + 1, length(t))
    contributions[1, :] = _step_values(direct, t, voltage)
    if echoes > 0
        loop = _step_series(core, reflection)
        response = _step_series(core, drive)
        exact_times = Rational{BigInt}.(t)
        for k in 1:echoes
            indices = findall(time -> time >= k * exact_delay, exact_times)
            shifted = [Float64(exact_times[j] - k * exact_delay) for j in indices]
            contributions[k + 1, indices] =
                _step_values(_step_series(output, response), shifted, voltage)
            k < echoes && (response = _step_series(loop, response))
        end
    end
    values = vec(sum(contributions; dims=1))
    all(isfinite, values) || throw(VerificationError("delayed echo sum overflowed"))
    DelayedFeedbackResult(:uncertified, false,
        "nominal finite-echo matrix-exponential response; no physical error certificate issued",
        :finite_echo_matrix_exponential, t, values, contributions, tau, voltage, echoes)
end

function output_ball(result::DelayedFeedbackResult, t::Real)
    throw(UntrustedTimeError("delayed-feedback reference is not a trusted waveform certificate"))
end
output_interval(result::DelayedFeedbackResult, t::Real) = output_ball(result, t)
verify_certificate(::DelayedFeedbackResult) = false
