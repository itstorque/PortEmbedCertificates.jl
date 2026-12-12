using Test
using LinearAlgebra
using IntervalArithmetic
using CircuitDynamics
using PortEmbedCertificates

const MPC = PortEmbedCertificates

mp_static(D; z0=50.0) = RationalScattering(zeros(0, 0), zeros(0, size(D, 1)),
    zeros(size(D, 1), 0), D; z0)

function mp_embedding_values(model, times; source=0.2, kwargs...)
    environment = terminal_environment(model; kwargs...)
    embedding = embed_environment(model; environment...)
    A, B, C, D = mid.(embedding.A), mid.(embedding.Bu),
        mid.(embedding.Ly), mid.(embedding.Jy)
    n = size(A, 1)
    flow = [A B; zeros(1, n + 1)]
    initial = [zeros(n); source]
    return [(C * (exp(flow * time) * initial)[1:n])[1] + D[1] * source
        for time in times]
end

# Independent voltage/current boundary calculation, not terminal_environment.
function mp_static_loaded_voltage(model, resistances; source=0.2, source_port=1)
    z = model.z0
    reflection = Diagonal((resistances - z) ./ (resistances + z))
    drive = zeros(length(z))
    drive[source_port] = sqrt(z[source_port]) /
        (resistances[source_port] + z[source_port]) * source
    incident = (I - reflection * model.D) \ drive
    return sqrt.(z) .* (incident + model.D * incident)
end

# Independent nodal ODE/Schur reduction for a static scattering core with
# arbitrary subsets of shunt capacitors, including the source node.
function mp_rc_voltage(model, resistances, capacitances, times;
        source=0.2, source_port=1, output_port=length(model.z0))
    inverse_roots = Diagonal(1 ./ sqrt.(model.z0))
    Y = inverse_roots * ((I - model.D) / (I + model.D)) * inverse_roots
    G = Y + Diagonal(1 ./ resistances)
    forcing = zeros(length(model.z0))
    forcing[source_port] = source / resistances[source_port]
    dynamic = findall(>(0), capacitances)
    algebraic = findall(iszero, capacitances)
    isempty(dynamic) && return fill((G \ forcing)[output_port], length(times))
    reduced = G[dynamic, dynamic] -
        G[dynamic, algebraic] * (G[algebraic, algebraic] \ G[algebraic, dynamic])
    rhs = forcing[dynamic] -
        G[dynamic, algebraic] * (G[algebraic, algebraic] \ forcing[algebraic])
    A = -Diagonal(1 ./ capacitances[dynamic]) * reduced
    steady = reduced \ rhs
    return map(times) do time
        voltage = zeros(length(model.z0))
        voltage[dynamic] = steady - exp(A * time) * steady
        voltage[algebraic] = G[algebraic, algebraic] \
            (forcing[algebraic] - G[algebraic, dynamic] * voltage[dynamic])
        voltage[output_port]
    end
end

function mp_primitive_rlc(times; source=0.2, source_port=1, output_port=2,
        resistances=[25.0, 75.0], capacitances=[0.0, 0.0])
    io = IOBuffer()
    println(io, "Vdrive source 0 DC 0")
    println(io, "Rsource source p$source_port $(resistances[source_port])")
    for port in 1:2
        port == source_port || println(io, "Rload$port p$port 0 $(resistances[port])")
        capacitances[port] > 0 &&
            println(io, "Cload$port p$port 0 $(capacitances[port])")
    end
    println(io, "Rseries p1 middle 5")
    println(io, "Lseries middle p2 1e-6")
    println(io, "Cshunt p2 0 1e-9")
    compiled = compile_nonlinear(ModelAssembly(ModelRegistry(),
        parse_netlist(String(take!(io)))))
    initial = Dict(name => 0.0 for name in compiled.storage_names)
    result = solve_transient(compiled, times; initial,
        waveforms=Dict("vdrive" => (_ -> source)), reltol=1e-8, vntol=1e-11,
        abstol=1e-14, chgtol=1e-18, trtol=1, energy=false)
    return node_voltage(result, "p$output_port")
end

function mp_exact_fixture(model; delay=nothing)
    frequencies = [0.0, 1e-4, 2e-4]
    samples = cat((response(model, 2pi * f) *
        (delay === nothing ? 1.0 : cis(-2pi * f * delay)) for f in frequencies)...; dims=3)
    raw = ScatteringData(frequencies, samples; radius=1e-13, z0=model.z0)
    data = delay === nothing ? raw : deembed_exact_common_delay(raw, delay;
        provenance="independently specified exact common propagation delay")
    # These synthetic physical cores equal the nominal realization by
    # construction; the zero residual tail is an independent fixture premise.
    # Every fixture has ||S(s-.25)|| < 1 and is passive on the imaginary axis.
    assumptions = ScatteringAssumptions(; sigma=0.25, shifted_bound=1.0,
        feedthrough_radius=0.0, tail=ResidualTail(0.0, 1.0, 1.0; starts_at=0.0),
        provenance="exact synthetic physical realization, residual identically zero")
    evidence = delay === nothing ? data : data.core
    certificate = certify_scattering(evidence, model, assumptions)
    return (; data, certificate)
end

@testset "Generalized native CircuitDynamics multiport integration" begin
    @test Base.get_extension(MPC, :PortEmbedCertificatesCircuitDynamicsExt) !== nothing
    times = collect(range(0.0, 1e-6; length=65))
    one = mp_static(fill(0.2, 1, 1))
    two = mp_static([0.1 0.3; 0.2 -0.1]; z0=[25.0, 75.0])
    rotation = [0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
    three = mp_static(0.25rotation; z0=[25.0, 50.0, 100.0])

    @testset "Static 1/2/3-port topology, source/output and actual result ownership" begin
        for model in (one, two, three)
            m = length(model.z0)
            resistances = [25.0 + 25port for port in 1:m]
            for source_port in 1:m, output_port in 1:m
                expected = mp_static_loaded_voltage(model, resistances; source_port)[output_port]
                run = circuitdynamics_transient(model, times;
                    resistances, source_port, output_port)
                environment_values = mp_embedding_values(model, times;
                    resistances, source_port, output_port)
                @test run.backend === :CircuitDynamics
                @test run.clock_offset == 0.0
                @test run.result isa NonlinearTransientResult
                @test run.times == times
                @test run.values == node_voltage(run.result, "p$output_port")
                @test run.result.time == times
                @test maximum(abs, run.values .- expected) < 2e-11
                @test maximum(abs, environment_values .- expected) < 2e-12
                @test length(run.result.circuit.devices) == 1
                @test only(run.result.circuit.devices).instance.name == "xfit"
                @test only(run.result.circuit.devices).instance.implementation isa TerminalDevice
                elements = run.result.circuit.netlist.elements
                @test count(e -> e.kind === :R, elements) == m
                @test !any(e -> e.name == "rload$source_port", elements)
                @test only(filter(e -> e.name == "rsource", elements)).negative == "p$source_port"
            end
        end
        port2 = circuitdynamics_transient(three, times; output_port=2)
        default = circuitdynamics_transient(three, times)
        @test maximum(abs, port2.values) > 0.03
        @test maximum(abs, default.values) < 1e-12
        @test port2.values ≈ fill(0.025sqrt(2), length(times)) atol=2e-12
        @test default.values == node_voltage(default.result, "p3")
        one_loaded = circuitdynamics_transient(one, times; resistances=[25.0])
        @test one_loaded.values ≈ fill(0.15, length(times)) atol=2e-12
    end

    @testset "Reactive shunts agree with independent nodal ODEs" begin
        rc_times = collect(range(0.0, 2e-6; length=101))
        for model in (one, two, three)
            m = length(model.z0)
            resistances = [25.0 + 25port for port in 1:m]
            for source_port in 1:m
                for capacitances in ([1e-9port for port in 1:m],
                        [port == m ? 2e-9 : 0.0 for port in 1:m])
                    for output_port in unique([source_port, m])
                        native = circuitdynamics_transient(model, rc_times;
                            resistances, capacitances, source_port, output_port)
                        expected = mp_rc_voltage(model, resistances, capacitances, rc_times;
                            source_port, output_port)
                        environment_values = mp_embedding_values(model, rc_times;
                            resistances, capacitances, source_port, output_port)
                        @test maximum(abs, native.values - expected) < 3e-6
                        @test maximum(abs, environment_values - expected) < 2e-11
                        @test norm(native.result.circuit.storage *
                            native.result.state[:, 1], Inf) < 1e-10
                        @test native.values == node_voltage(native.result, "p$output_port")
                    end
                end
            end
        end
        analytic = circuitdynamics_transient(one, rc_times;
            resistances=[25.0], capacitances=[1e-9])
        @test maximum(abs,
            analytic.values - 0.15 .* (1 .- exp.(-rc_times ./ (18.75e-9)))) < 3e-6
    end

    @testset "Dynamic 2-port block equals primitive RLC with reversed drive and shunts" begin
        model = rlc_model(; R=5.0, L=1e-6, C=1e-9)
        for source_port in 1:2, output_port in 1:2
            resistances, capacitances = [25.0, 75.0], [0.5e-9, 0.0]
            actual = circuitdynamics_transient(model, times;
                resistances, capacitances, source_port, output_port,
                solver_options=(; reltol=1e-8, vntol=1e-11, abstol=1e-14, chgtol=1e-18))
            primitive = mp_primitive_rlc(times;
                resistances, capacitances, source_port, output_port)
            environment_values = mp_embedding_values(model, times;
                resistances, capacitances, source_port, output_port)
            @test maximum(abs, actual.values - primitive) < 1e-6
            @test maximum(abs, environment_values - primitive) < 1e-6
        end
    end

    @testset "Callable pulse and solver options belong to the native result" begin
        pulse_times = collect(0.0:1 / 128:1.0)
        pulse(t) = 0.25 <= t < 0.5 ? 0.2 : 0.0
        run = circuitdynamics_transient(three, pulse_times; source=pulse, output_port=2,
            breakpoints=[0.25, 0.5],
            solver_options=(; adaptive=false, maxstep=1 / 1024, method=:backward_euler))
        expected = 0.125sqrt(2) .* pulse.(pulse_times)
        for edge in (.25,.5)
            expected[findfirst(==(edge),pulse_times)] = .125sqrt(2)*pulse(prevfloat(edge))
        end
        @test run.values ≈ expected atol=2e-12
        @test run.result.sources["vdrive"] == pulse.(pulse_times)
        @test run.result.method === :backward_euler
        @test !run.result.adaptive
        @test run.backend === :CircuitDynamics
        @test run.clock_offset == 0.0
        @test run.values == node_voltage(run.result, "p2")
        @test keys(run) == (:times, :values, :result, :backend, :clock_offset, :environment)
    end

    @testset "Native T-lines preserve zero prehistory and physical arrivals" begin
        delayed_times = collect(0.0:1 / 128:1.0)
        forward = mp_static([0.0 0.0; 0.5 0.0]; z0=1.0)
        for arms in ([0.125, 0.125], [0.125, 0.25])
            run = circuitdynamics_transient(forward, delayed_times; delays=arms)
            arrival = sum(arms)
            prearrival = findall(<(arrival - 1 / 128), run.times)
            settled = findall(>(arrival + 1 / 128), run.times)
            @test maximum(abs, run.values[prearrival]) < 1e-12
            @test maximum(abs, run.values[settled] .- 0.05) < 1e-10
            @test run.clock_offset == max(maximum(arms), last(delayed_times) / 16)
            @test !run.result.adaptive
            @test first(run.result.time) == 0.0
            @test first(run.result.sources["vdrive"]) == 0.0
            @test last(run.result.sources["vdrive"]) == 0.2
            @test first(run.result.time) < run.clock_offset
            @test run.result.steps >= last(delayed_times) / (minimum(arms) / 128)
            @test run.backend === :CircuitDynamics
            lines = filter(e -> e.kind === :T, run.result.circuit.netlist.elements)
            @test length(lines) == 2
            @test sort(getfield.(lines, :delay)) == sort(arms)
            all_voltages = node_voltage(run.result, "p2")
            for (time, value) in zip(run.times, run.values)
                index = findfirst(==(time + run.clock_offset), run.result.time)
                @test index !== nothing
                @test all_voltages[index] == value
            end
        end
        one_run = circuitdynamics_transient(one, delayed_times; delays=[0.125])
        @test one_run.values[1] == 0.0
        @test one_run.values[2:16] ≈ fill(0.1, 15) atol=2e-12
        @test one_run.values[40:end] ≈ fill(0.12, length(delayed_times) - 39) atol=2e-10
        delayed_pulse(t) = 0.25 <= t < 0.5 ? 0.2 : 0.0
        pulse_run = circuitdynamics_transient(forward, delayed_times; delays=[0.125, 0.125],
            source=delayed_pulse, breakpoints=[0.25, 0.5])
        for (t, value) in zip(pulse_run.times, pulse_run.values)
            min(abs(t - 0.5), abs(t - 0.75)) <= 1 / 128 && continue
            @test value ≈ 0.25delayed_pulse(t - 0.25) atol=2e-10
        end
    end

    @testset "High-level rational and exact-common-delay certification" begin
        dynamic = RationalScattering(fill(-2.0, 1, 1), [1.0 0.0],
            reshape([0.0, 0.5], 2, 1), zeros(2, 2); z0=1.0)
        proof_times = collect(0.0:1 / 32:0.75)
        for (model, source_port, output_port) in ((one, 1, 1), (dynamic, 1, 2), (three, 2, 3))
            fixture = mp_exact_fixture(model)
            @test fixture.certificate.status === :bounded
            run = certify_circuitdynamics_step(fixture.certificate, proof_times;
                source_port, output_port, tolerance=0.01, bound_method=:energy)
            @test run.simulation.backend === :CircuitDynamics
            @test run.certificate.status === :trusted
            @test run.certificate.valid_until == last(proof_times)
            @test run.certificate.centers == run.simulation.values
            @test verify_certificate(run.certificate)
            environment = mp_embedding_values(model, proof_times; source_port, output_port)
            for (t, expected) in zip(proof_times, environment)
                ball = output_ball(run.certificate, t)
                @test ball.center == run.simulation.values[findfirst(==(t), proof_times)]
                @test abs(ball.center - expected) <= ball.radius
            end
        end
        fixture = mp_exact_fixture(dynamic; delay=0.25)
        @test fixture.certificate.status === :bounded
        run = certify_circuitdynamics_step(fixture.data, fixture.certificate, proof_times;
            environment_provenance="matched unit resistors and exact lossless quarter-second delay",
            tolerance=0.01)
        @test run.certificate isa DelayedFeedbackTrace
        @test run.certificate.status === :trusted
        @test run.certificate.centers == run.simulation.values
        @test run.simulation.backend === :CircuitDynamics
        @test !run.simulation.result.adaptive
        @test run.simulation.clock_offset == 0.125
        @test verify_certificate(run.certificate)
        @test maximum(abs, run.simulation.values[proof_times .< 0.25]) < 1e-12
        for t in (0.0, 0.125, 0.25, 0.375, 0.5, 0.75)
            expected = 0.025 * (1 - exp(-2max(t - 0.25, 0.0)))
            ball = output_ball(run.certificate, t)
            @test abs(ball.center - expected) <= ball.radius
            @test ball.radius <= 0.01
        end
        reflected = mp_exact_fixture(one; delay=0.25)
        refused = certify_circuitdynamics_step(reflected.data,reflected.certificate,proof_times;
            environment_provenance="matched source observes its own instantaneous feedthrough",
            tolerance=.01)
        @test refused.simulation.values[1] == 0.
        @test refused.certificate.status === :inconclusive
        @test maximum(refused.certificate.numeric_radii) >= .099
        @test_throws UntrustedTimeError output_ball(refused.certificate,0.)
    end

    @testset "Invalid topology, waveform, clock and solver inputs refuse" begin
        short_times = [0.0, 0.125, 0.25]
        for kwargs in ((; source_port=0), (; source_port=2), (; output_port=2),
                (; output_port=true), (; source_port=1.0),
                (; resistances=[0.0]), (; resistances=[Inf]), (; resistances=[1 // 3]),
                (; capacitances=[-1.0]), (; capacitances=[NaN]),
                (; source=NaN), (; source=Inf), (; source=true), (; source="step"),
                (; source=(_ -> NaN)), (; source=(_ -> true)),
                (; delays=[-0.125]), (; delays=[Inf]), (; delays=[1 // 3]),
                (; breakpoints=[-0.125]), (; breakpoints=[0.5]),
                (; solver_options=Dict(:adaptive => false)),
                (; solver_options=(; initial=nothing)),
                (; solver_options=(; waveforms=Dict())),
                (; solver_options=(; breakpoints=[])), (; allow_unstable_block=1))
            @test_throws ArgumentError circuitdynamics_transient(one, short_times; kwargs...)
        end
        for bad in ([0.0], [0.0, 0.0], [0.125, 0.25], [0.0, -0.125],
                [0.0, Inf], [0 // 1, 1 // 3])
            @test_throws ArgumentError circuitdynamics_transient(one, bad)
        end
        @test_throws DimensionMismatch circuitdynamics_transient(one, short_times; delays=[])
        @test_throws DimensionMismatch circuitdynamics_transient(one, short_times; resistances=[])
        @test_throws DimensionMismatch circuitdynamics_transient(one, short_times; capacitances=[])
        @test_throws ArgumentError terminal_environment(three; source_port=4)
        @test_throws ArgumentError terminal_environment(three; output_port=false)
        @test_throws DimensionMismatch terminal_environment(three; resistances=[50.0])
    end

    @testset "Saving native internal steps preserves requested output samples" begin
        for delays in ([0.0, 0.0], [0.125, 0.125])
            sample_times = collect(0.0:1 / 32:0.75)
            forward = mp_static([0.0 0.0; 0.5 0.0]; z0=1.0)
            run = circuitdynamics_transient(forward, sample_times; delays,
                solver_options=(; save_steps=true, adaptive=false, maxstep=1 / 1024))
            @test length(run.result.time) > length(sample_times)
            @test length(run.values) == length(sample_times)
            @test run.times == sample_times
            native = node_voltage(run.result, "p2")
            requested = [only(findall(==(t + run.clock_offset), run.result.time))
                for t in sample_times]
            @test run.values == native[requested]
        end
    end
end
