module CirculatorBenchmark

using PortEmbedCertificates, LinearAlgebra, Random, IntervalArithmetic

export CirculatorParams, default_circulator, circulator_components,
       circulator_state_space, sample_true_circulator, acquire_noisy_vna,
       circulator_environment, oracle_port2_voltage, rk4_delayed_reference,
       fixture_core_priors

const PEC = PortEmbedCertificates

struct CirculatorParams
    Z0::Float64
    f0::Float64
    bw_3db::Float64
    Rc::Float64
    tau_arm::Float64
    RL_p2::Float64
    CL_p2::Float64
    R3_p3::Float64
    function CirculatorParams(; Z0=50.0, f0=6e9, bw_3db=1.5e9, Rc=2500.0,
            tau_arm=0.0, RL_p2=150.0, CL_p2=1e-12, R3_p3=150.0)
        values = (Z0, f0, bw_3db, Rc, tau_arm, RL_p2, CL_p2, R3_p3)
        all(x -> x isa Real && !(x isa Bool), values) ||
            throw(ArgumentError("circulator parameters must be real"))
        all(x -> isfinite(x) && x > 0, (Z0, f0, bw_3db, RL_p2, R3_p3)) &&
            Rc > 0 && !isnan(Rc) && isfinite(tau_arm) && tau_arm >= 0 &&
            isfinite(CL_p2) && CL_p2 >= 0 ||
            throw(ArgumentError("invalid circulator component, load or delay"))
        converted = Float64.(values)
        all(j -> j == 4 || isfinite(converted[j]), eachindex(converted)) ||
            throw(ArgumentError("circulator parameters overflow Float64"))
        new(converted...)
    end
end

default_circulator(; kwargs...) = CirculatorParams(; kwargs...)

function circulator_components(p::CirculatorParams)
    G0, Gc = 1 / p.Z0, 1 / p.Rc
    Cc = sqrt(3) * G0 / (2pi * p.bw_3db)
    Lc = 1 / ((2pi * p.f0)^2 * Cc)
    Yg = G0 .* [0.0 1 -1; -1 0 1; 1 -1 0]
    (; G0, Gc, Cc, Lc, Yg)
end

"""Energy coordinates x=[sqrt(Cc)*v; sqrt(Lc)*iL], avoiding voltage/current scaling."""
function circulator_state_space(p::CirculatorParams)
    q = circulator_components(p)
    eye = Matrix{Float64}(I, 3, 3)
    coupling = eye / sqrt(q.Lc * q.Cc)
    A = [-((q.G0 + q.Gc) * eye + q.Yg) / q.Cc -coupling;
         coupling zeros(3,3)]
    B = [2sqrt(q.G0 / q.Cc) * eye; zeros(3,3)]
    C = [sqrt(q.G0 / q.Cc) * eye zeros(3,3)]
    RationalScattering(A, B, C, -eye; z0=p.Z0)
end

"""Sample the exact stored core/delay with interval-enclosed frequency arithmetic."""
function sample_true_circulator(frequencies, p::CirculatorParams)
    f = Float64.(collect(frequencies))
    core = circulator_state_space(p)
    values = Array{ComplexF64}(undef, 3, 3, length(f))
    radii = Vector{Float64}(undef, length(f))
    for (j, frequency) in enumerate(f)
        omega = 2interval(pi) * interval(frequency)
        rotation = complex(cos(omega * interval(2p.tau_arm)),
                           -sin(omega * interval(2p.tau_arm)))
        truth = rotation .* PEC.interval_response(core, omega)
        values[:,:,j] = complex.(mid.(real.(truth)), mid.(imag.(truth)))
        radii[j] = PEC.norm_upper(truth - PEC._complex_enclosure(values[:,:,j]))
    end
    ScatteringData(f, values; radius=radii, z0=p.Z0)
end

"""
Add coherent real-direction calibration ripple, drift and bounded receiver noise.
The advertised tube is fixed, not shrunk using the realized errors. Interval
checks include sampling/storage roundoff and reject an insufficient radius.
"""
function acquire_noisy_vna(truth::ScatteringData; seed=42, radius=2.5e-3,
        calibration=1.2e-3, drift=6e-4, receiver=5e-4)
    all(x -> x isa Real && isfinite(x) && x >= 0,
        (radius, calibration, drift, receiver)) ||
        throw(ArgumentError("VNA error bounds must be finite and nonnegative"))
    rng = MersenneTwister(seed)
    cal = randn(rng, 3, 3)
    drf = randn(rng, 3, 3)
    cal /= PEC.norm_upper(cal)
    drf /= PEC.norm_upper(drf)
    values = similar(truth.s)
    fmax = last(truth.frequency_hz)
    fmax > 0 || throw(ArgumentError("VNA sweep must extend above DC"))
    bounds = Float64[]
    for (j, frequency) in enumerate(truth.frequency_hz)
        noise = frequency == 0 ? complex.(randn(rng, 3, 3)) :
            randn(rng, ComplexF64, 3, 3)
        noise *= receiver / PEC.norm_upper(noise)
        phase = 2pi * frequency * .35e-9
        error = calibration * cis(-phase) * cal +
            drift * (frequency / fmax) * cis(.4) * drf + noise
        values[:,:,j] = truth.s[:,:,j] + error
        difference = PEC._complex_enclosure(values[:,:,j]) -
                     PEC._complex_enclosure(truth.s[:,:,j])
        bound = sup(interval(truth.radius[j]) + interval(PEC.norm_upper(difference)))
        bound <= radius ||
            throw(ArgumentError("VNA radius does not cover the generated error at sample $j"))
        push!(bounds, bound)
    end
    data = ScatteringData(truth.frequency_hz, values; radius, z0=truth.z0)
    (; data, generated_error_bound=maximum(bounds))
end

"""Actual external loads: matched source, RL||CL at port 2, R3 at port 3."""
function circulator_environment(p::CirculatorParams)
    g = 1 / p.Z0
    gamma3 = (p.R3_p3 - p.Z0) / (p.R3_p3 + p.Z0)
    drive = reshape([1 / (2sqrt(p.Z0)), 0.0, 0.0], 3, 1)
    if p.CL_p2 == 0
        voltage = reshape([0.0, sqrt(p.Z0), 0.0], 1, 3)
        gamma2 = (p.RL_p2 - p.Z0) / (p.RL_p2 + p.Z0)
        return (; A_le=zeros(0,0), B_b=zeros(0,3), B_u=zeros(0,1),
            C_a=zeros(3,0), D_b=Matrix(Diagonal([0.0,gamma2,gamma3])), D_u=drive,
            L_y=zeros(1,0), J_y=zeros(1,1), K_a=voltage, K_b=voltage)
    end
    gain = sqrt(g / p.CL_p2)
    (; A_le=fill(-(g + 1 / p.RL_p2) / p.CL_p2, 1, 1),
        B_b=reshape([0.0, 2gain, 0.0], 1, 3), B_u=zeros(1,1),
        C_a=reshape([0.0, gain, 0.0], 3, 1),
        D_b=Matrix(Diagonal([0.0,-1.0,gamma3])), D_u=drive,
        L_y=fill(1 / sqrt(p.CL_p2), 1, 1), J_y=zeros(1,1),
        K_a=zeros(1,3), K_b=zeros(1,3))
end

function _lumped_oracle(times, p, voltage)
    q = circulator_components(p)
    capacitance = [q.Cc, q.Cc + p.CL_p2, q.Cc]
    scale = Diagonal(1 ./ sqrt.(capacitance))
    conductance = Diagonal([q.G0, 1 / p.RL_p2, 1 / p.R3_p3])
    coupling = Diagonal(1 ./ sqrt.(q.Lc .* capacitance))
    A = [-scale * (conductance + q.Gc * I + q.Yg) * scale -coupling;
         coupling zeros(3,3)]
    B = reshape([q.G0 / sqrt(capacitance[1]); zeros(5)], 6, 1)
    C = reshape([0.0, 1 / sqrt(capacitance[2]), 0, 0, 0, 0], 1, 6)
    PEC._step_values(PEC._StepSystem(A, B, C, zeros(1,1)), times, voltage)
end

"""
Analytic finite-echo/matrix-exponential oracle evaluated in Float64. At delay
zero, merge the parallel port/tank capacitances in a six-state KCL reduction.
Positive delays use the same physical environment without algebraic inversion.
This is a numerical reference, not a physical certificate or roundoff enclosure.
"""
function oracle_port2_voltage(times, p::CirculatorParams; V0=0.2,
        max_echoes=128, max_states=1024)
    t = Float64.(collect(times))
    !isempty(t) && all(isfinite, t) && first(t) >= 0 && all(>(0), diff(t)) ||
        throw(ArgumentError("oracle times must be finite, nonnegative and increasing"))
    isfinite(V0) || throw(ArgumentError("source voltage must be finite"))
    if p.tau_arm == 0
        return (; times=t, values=_lumped_oracle(t, p, V0), certifying=false,
            method=:shared_capacitance_matrix_exponential)
    end
    delayed_feedback_step(circulator_state_space(p), t; delay=2p.tau_arm,
        source_voltage=V0, max_echoes, max_states, circulator_environment(p)...)
end

"""
Independent, second-order history-interpolated RK4 cross-check. Its error is
assessed by step refinement; it is deliberately not called an exact oracle.
The step must divide the common delay, and CL must be positive.
"""
function rk4_delayed_reference(p::CirculatorParams; duration=3e-9,
        subdivisions=1000, V0=.2)
    p.tau_arm > 0 && p.CL_p2 > 0 ||
        throw(ArgumentError("RK4 cross-check requires positive arm delay and load capacitance"))
    subdivisions isa Integer && subdivisions >= 2 ||
        throw(ArgumentError("subdivisions must be an integer >= 2"))
    delay, n = 2p.tau_arm, subdivisions
    h = delay / n
    steps = ceil(Int, duration / h)
    core = circulator_state_space(p)
    environment = circulator_environment(p)
    x = zeros(7)
    history = zeros(3, steps + 1)
    values = zeros(steps + 1)
    history[:,1] = -vec(environment.D_u) * V0
    function rhs(state, history_position)
        past = if history_position < 0
            zeros(3)
        else
            left = floor(Int, history_position)
            weight = history_position - left
            weight == 0 ? history[:,left+1] :
                (1-weight) * history[:,left+1] + weight * history[:,left+2]
        end
        a = vec(environment.C_a) * state[7] + environment.D_b * past +
            vec(environment.D_u) * V0
        derivative = [core.A * state[1:6] + core.B * a;
            environment.A_le[1] * state[7] + dot(vec(environment.B_b), past)]
        derivative
    end
    for j in 0:steps-1
        k1 = rhs(x, j-n)
        k2 = rhs(x + h*k1/2, j-n+.5)
        k3 = rhs(x + h*k2/2, j-n+.5)
        k4 = rhs(x + h*k3, j-n+1)
        x += h/6 * (k1 + 2k2 + 2k3 + k4)
        index = j+1-n
        past = index < 0 ? zeros(3) : history[:,index+1]
        a = vec(environment.C_a) * x[7] + environment.D_b * past +
            vec(environment.D_u) * V0
        history[:,j+2] = core.C*x[1:6] + core.D*a
        values[j+2] = x[7] / sqrt(p.CL_p2)
    end
    (; times=collect(0:steps) .* h, values, step=h, certifying=false)
end

"""
Offline, oracle-assisted priors for this synthetic fixture's undelayed core.
This is not an inference from passivity, package delay, Cp_min or the samples.
The certificate receives only the resulting ordinary ScatteringAssumptions.
"""
function fixture_core_priors(nominal, p; sigma=2pi*150e6,uniform_sigma=nothing)
    physical = circulator_state_space(p)
    rational_family_assumptions(nominal, physical.A, physical.B, physical.C, physical.D;
        sigma, uniform_sigma, passive=true, reciprocal=false,
        provenance="offline verified analytic synthetic circulator core; not a blind black-box inference")
end

end
