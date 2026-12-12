using Test
using LinearAlgebra
using IntervalArithmetic
using CircuitDynamics
using PortEmbedCertificates

function unequal_reference_model(; z0=[25.0, 100.0], s_def=:power,
        parameter=:s, E=zeros(2, 2), D=[0.05 0.12; -0.08 -0.03])
    residues = reshape(ComplexF64[0.1 0.3; -0.2 0.05], 2, 2, 1)
    RationalModel(ComplexF64[-2.0], residues, D, E, parameter, z0,
        s_def, 0.0, nothing, 0.0)
end

function unequal_reference_explicit(; z0=[25.0, 100.0])
    RationalScattering(-2.0 * Matrix{Float64}(I, 2, 2),
        Matrix{Float64}(I, 2, 2), [0.1 0.3; -0.2 0.05],
        [0.05 0.12; -0.08 -0.03]; z0)
end

function unequal_reference_native(model, times; resistances, source_port, source=0.2)
    block = LinearStateSpaceBlock(RealMultiport(model); name="native_unequal")
    instance = state_space_instance("xnative", block; ports=[("p1", "0"), ("p2", "0")])
    other_port = 3 - source_port
    netlist = parse_netlist("""
    Vdrive source 0 DC 0
    Rsource source p$source_port $(resistances[source_port])
    Rload p$other_port 0 $(resistances[other_port])
    """)
    compiled = compile_nonlinear(ModelAssembly(ModelRegistry(), netlist;
        instances=[instance]))
    initial = Dict(name => 0.0 for name in compiled.storage_names)
    solve_transient(compiled, times; initial,
        waveforms=Dict("vdrive" => (_ -> source)), reltol=1e-8, vntol=1e-11,
        abstol=1e-13, chgtol=1e-16, trtol=1, energy=false)
end

# Independent scattering boundary equations, retaining the noncommuting
# per-port reference and termination diagonals.
function unequal_reference_voltages(model, times; resistances=model.z0,
        source_port=1, source=0.2)
    roots = Diagonal(sqrt.(model.z0))
    reflection = Diagonal((resistances - model.z0) ./ (resistances + model.z0))
    drive = zeros(length(model.z0), 1)
    drive[source_port] = sqrt(model.z0[source_port]) /
        (resistances[source_port] + model.z0[source_port])
    incoming_state = (I - reflection * model.D) \ (reflection * model.C)
    incoming_drive = (I - reflection * model.D) \ drive
    a = model.A + model.B * incoming_state
    b = model.B * incoming_drive
    c = roots * (model.C + (I + model.D) * incoming_state)
    d = roots * (I + model.D) * incoming_drive
    n = size(a, 1)
    flow = [a b; zeros(1, n + 1)]
    initial = [zeros(n); source]
    hcat((c * (exp(flow * time) * initial)[1:n] + vec(d) * source
        for time in times)...)
end

@testset "Unequal constant real CircuitDynamics references" begin
    model = unequal_reference_model()
    explicit = unequal_reference_explicit()
    extension = Base.get_extension(PortEmbedCertificates,
        :PortEmbedCertificatesCircuitDynamicsExt)
    @test extension !== nothing

    @testset "Port normalization is copied, never renormalized" begin
        for definition in (:power, :pseudo, :traveling)
            fitted = unequal_reference_model(; s_def=definition)
            converted = rational_scattering(fitted)
            @test converted.z0 == [25.0, 100.0]
            @test converted.z0 !== fitted.z0
            @test converted.A == explicit.A
            @test converted.B == explicit.B
            @test converted.C == explicit.C
            @test converted.D == explicit.D
            for f in (0.0, 0.01, 0.3, 2.0, 100.0)
                @test response(converted, 2pi * f) ≈
                    rational_response(fitted, f) atol=2e-16 rtol=2e-15
                @test response(converted, 2pi * f) ≈
                    response(explicit, 2pi * f) atol=2e-16 rtol=2e-15
            end
            @test abs(response(converted, 0.0)[1, 2] -
                response(converted, 0.0)[2, 1]) > 0.4
            fitted.z0[1] = 60.0
            fitted.D[1, 1] = 0.9
            @test converted.z0 == [25.0, 100.0]
            @test converted.D == explicit.D
            converted.z0[2] = 120.0
            @test fitted.z0 == [60.0, 100.0]
        end
        native = RealMultiport(model)
        @test native.references == explicit.z0
        @test native.A == explicit.A
        @test native.B == explicit.B
        @test native.C == explicit.C
        @test native.D == explicit.D
        other_references = rational_scattering(unequal_reference_model(; z0=[50.0, 50.0]))
        @test response(other_references, 1.0) == response(explicit, 1.0)
        @test norm(unequal_reference_voltages(other_references, [0.0, 0.5]) -
            unequal_reference_voltages(explicit, [0.0, 0.5])) > 0.005
    end

    @testset "Reject malformed and unsupported reference contracts" begin
        for references in (Float64[], [25.0], [25.0, 100.0, 50.0],
                [0.0, 100.0], [25.0, 0.0], [-1.0, 100.0], [25.0, -1.0],
                [NaN, 100.0], [25.0, NaN], [Inf, 100.0], [25.0, Inf])
            @test_throws ArgumentError rational_scattering(
                unequal_reference_model(; z0=references))
        end
        for definition in (:unknown, :voltage, :Power)
            @test_throws ArgumentError rational_scattering(
                unequal_reference_model(; s_def=definition))
        end
        @test_throws ArgumentError rational_scattering(unequal_reference_model(; parameter=:y))
        @test_throws ArgumentError rational_scattering(unequal_reference_model(; E=ones(2, 2)))
        @test_throws ArgumentError rational_scattering(
            unequal_reference_model(; E=[0.0 0.0; 0.0 eps()]))
        @test_throws DimensionMismatch rational_scattering(
            unequal_reference_model(; D=zeros(2, 1)))
        # RationalModel stores Float64 references, so genuinely complex input
        # is rejected by its native constructor before conversion is possible.
        @test_throws InexactError unequal_reference_model(; z0=[25.0 + im, 100.0])
        for value in (25.0 + 0im, 25.0 + im, true, false)
            @test_throws ArgumentError extension._positive_real(value, "z0[1]")
        end
    end

    @testset "Native MNA matches explicit physical terminal voltages" begin
        times = collect(0.0:1 / 32:0.5)
        resistances = [40.0, 70.0]
        options = (; reltol=1e-8, vntol=1e-11, abstol=1e-13, chgtol=1e-16)
        for source_port in 1:2
            native = unequal_reference_native(model, times; resistances, source_port)
            expected = unequal_reference_voltages(explicit, times; resistances, source_port)
            @test native isa NonlinearTransientResult
            @test native.steps > 0
            for output_port in 1:2
                simulation = circuitdynamics_transient(model, times;
                    resistances, source_port, output_port, solver_options=options)
                core = circuitdynamics_transient(explicit, times;
                    resistances, source_port, output_port, solver_options=options)
                terminal = node_voltage(native, "p$output_port")
                @test simulation.backend === :CircuitDynamics
                @test simulation.result isa NonlinearTransientResult
                @test simulation.times == times
                @test simulation.values == node_voltage(simulation.result, "p$output_port")
                @test maximum(abs, simulation.values - terminal) < 2e-10
                @test maximum(abs, simulation.values - core.values) < 2e-10
                @test maximum(abs, simulation.values - expected[output_port, :]) < 2e-7
            end
        end
        expected = unequal_reference_voltages(explicit, times; resistances)[2, :]
        for definition in (:pseudo, :traveling)
            simulation = circuitdynamics_transient(
                unequal_reference_model(; s_def=definition), times;
                resistances, solver_options=options)
            @test maximum(abs, simulation.values - expected) < 2e-7
        end
        matched = circuitdynamics_transient(model, times; solver_options=options)
        expected_matched = unequal_reference_voltages(explicit, times)[2, :]
        @test maximum(abs, matched.values - expected_matched) < 2e-7
    end

    @testset "Legacy scalar-z0 step retains its equal-reference contract" begin
        times = [0.0, 0.1, 0.2]
        for fitted in (model, explicit), reference in (25.0, 50.0, 100.0)
            @test_throws ArgumentError circuitdynamics_step(fitted, times; z0=reference)
        end
        @test_throws ArgumentError circuitdynamics_step(model, times; z0=[25.0, 100.0])
        equal = unequal_reference_model(; z0=[50.0, 50.0])
        legacy = circuitdynamics_step(equal, times)
        generalized = circuitdynamics_transient(equal, times)
        @test maximum(abs, legacy.values - generalized.values) < 2e-10
    end

    @testset "Unequal-reference fitted data obtain a trusted terminal certificate" begin
        converted = rational_scattering(model)
        frequencies = [0.0, 1e-4, 2e-4]
        samples = cat((rational_response(model, f) for f in frequencies)...; dims=3)
        data = ScatteringData(frequencies, samples; radius=1e-13, z0=model.z0)
        assumptions = ScatteringAssumptions(; sigma=0.25, shifted_bound=1.0,
            feedthrough_radius=0.0,
            tail=ResidualTail(0.0, 1.0, 1.0; starts_at=0.0),
            provenance="exact synthetic nonreciprocal realization; zero physical residual")
        certificate = certify_scattering(data, converted, assumptions)
        @test certificate.status === :bounded
        times = collect(0.0:1 / 32:0.5)
        run = certify_circuitdynamics_step(certificate, times;
            tolerance=0.01, bound_method=:energy)
        @test run.simulation.backend === :CircuitDynamics
        @test run.certificate.status === :trusted
        @test run.certificate.valid_until == last(times)
        @test run.certificate.centers == run.simulation.values
        @test verify_certificate(run.certificate)
        expected = unequal_reference_voltages(explicit, times)[2, :]
        for (time, value) in zip(times, expected)
            ball = output_ball(run.certificate, time)
            @test abs(ball.center - value) <= ball.radius
        end
    end
end
