using Test
using LinearAlgebra
using PortEmbedCertificates
using CircuitDynamics

function pec_rlc_oracle(; R=5.0, L=1e-6, C=1e-9, z0=50.0)
    A = [-(z0 + R) / L -1 / sqrt(L * C);
         1 / sqrt(L * C) -1 / (z0 * C)]
    B = [2sqrt(z0 / L) 0.0; 0.0 2 / sqrt(z0 * C)]
    Cmatrix = [-sqrt(z0 / L) 0.0; 0.0 1 / sqrt(z0 * C)]
    return RationalScattering(A, B, Cmatrix, [1.0 0.0; 0.0 -1.0]; z0)
end

function pec_original_rlc_step(times; R=5.0, L=1e-6, C=1e-9,
        source_voltage=0.2, source_resistance=50.0, load_resistance=50.0)
    netlist = parse_netlist("""
    Vdrive source 0 DC 0
    Rsource source p1 $source_resistance
    Rseries p1 middle $R
    Lseries middle p2 $L
    Cshunt p2 0 $C
    Rload p2 0 $load_resistance
    """)
    compiled = compile_nonlinear(ModelAssembly(ModelRegistry(), netlist))
    initial = Dict(name => 0.0 for name in compiled.storage_names)
    return solve_transient(compiled, times; initial,
        waveforms=Dict("vdrive" => (_ -> source_voltage)), reltol=1e-6,
        trtol=1, vntol=1e-9, energy=false)
end

function pec_replace_model(model; parameter=model.parameter, z0=model.z0,
        E=model.E, s_def=model.s_def)
    return RationalModel(copy(model.poles), copy(model.residues), copy(model.D),
        copy(E), parameter, copy(z0), s_def, model.rms_error,
        model.passive, model.perturbation)
end

@testset "CircuitDynamics measured RLC and actual S-block embedding" begin
    @test Base.get_extension(PortEmbedCertificates,
        :PortEmbedCertificatesCircuitDynamicsExt) !== nothing
    parameters = (; R=5.0, L=1e-6, C=1e-9, z0=50.0)
    grid = Frequency(collect(range(0.0, 100e6; length=201)))
    measured = sample_rlc_scattering(grid; parameters...)
    oracle = pec_rlc_oracle(; parameters...)
    expected = cat((response(oracle, 2pi * f) for f in grid.hz)...; dims=3)

    @testset "RF extraction uses the real circuit" begin
        @test measured isa Network
        @test measured.frequency == grid
        @test size(measured.s) == (2, 2, 201)
        @test measured.z0 == fill(50.0 + 0im, 2, 201)
        @test maximum(abs, measured.s - expected) < 2e-12
        @test measured.s[2, 1, :] ≈ measured.s[1, 2, :] atol=2e-12
        @test measured.s[:, :, 1] ≈ [5 / 105 100 / 105; 100 / 105 5 / 105] atol=2e-12
        alternate = (; R=8.0, L=2e-6, C=0.5e-9, z0=75.0)
        other = sample_rlc_scattering(grid.hz; alternate...)
        other_oracle = pec_rlc_oracle(; alternate...)
        @test maximum(k -> norm(other.s[:, :, k] -
            response(other_oracle, 2pi * grid.hz[k])), eachindex(grid.hz)) < 2e-12
        @test_throws ArgumentError sample_rlc_scattering(grid; L=0.0)
        @test_throws ArgumentError sample_rlc_scattering(grid; C=-1e-9)
        @test_throws ArgumentError sample_rlc_scattering(grid; R=NaN)
        @test_throws ArgumentError sample_rlc_scattering(grid; z0=true)
    end

    fit = vector_fit(measured; poles=2, iterations=10, passivity=false)
    converted = rational_scattering(fit)
    @testset "Noiseless and deterministic noisy fitting" begin
        @test fit.rms_error < 1e-10
        @test converted.z0 == [50.0, 50.0]
        for f in (0.0, 1.25e6, 7.3e6, 39e6, 120e6)
            @test response(converted, 2pi * f) ≈
                rational_response(fit, f) atol=1e-12 rtol=1e-11
            @test response(converted, 2pi * f) ≈
                response(oracle, 2pi * f) atol=2e-9 rtol=2e-9
        end
        noise = reshape([1e-6 * complex(sin(0.37k), cos(0.61k))
            for k in eachindex(measured.s)], size(measured.s))
        noisy_network = Network(grid, measured.s + noise; z0=50.0)
        noisy_fit = vector_fit(noisy_network; poles=2, iterations=10, passivity=false)
        @test 0 < noisy_fit.rms_error < 2e-6
        noisy = rational_scattering(noisy_fit)
        @test maximum(k -> norm(response(noisy, 2pi * grid.hz[k]) -
            expected[:, :, k]), eachindex(grid.hz)) < 1e-5
    end

    @testset "Reject unsupported models and references" begin
        @test_throws ArgumentError rational_scattering(pec_replace_model(fit; parameter=:y))
        @test_throws ArgumentError rational_scattering(pec_replace_model(fit; E=ones(2, 2)))
        @test rational_scattering(pec_replace_model(fit; z0=[50.0, 75.0])).z0 == [50.0, 75.0]
        @test_throws ArgumentError rational_scattering(pec_replace_model(fit; z0=[50.0]))
        @test_throws ArgumentError rational_scattering(pec_replace_model(fit; z0=[0.0, 0.0]))
        @test_throws ArgumentError rational_scattering(pec_replace_model(fit; z0=[Inf, Inf]))
        @test_throws ArgumentError rational_scattering(pec_replace_model(fit; s_def=:unknown))
        @test rational_scattering(pec_replace_model(fit; s_def=:pseudo)).z0 == [50.0, 50.0]
    end

    @testset "Step is compiled and starts from zero dynamic storage" begin
        times = collect(range(0.0, 1e-6; length=201))
        original = pec_original_rlc_step(times)
        actual = circuitdynamics_step(fit, times)
        core_actual = circuitdynamics_step(converted, times)
        analytic_actual = circuitdynamics_step(oracle, times)
        @test actual.times == times
        @test actual.values == node_voltage(actual.result, "p2")
        @test actual.result isa CircuitDynamics.NonlinearTransientResult
        @test actual.result.steps > 0
        @test only(actual.result.circuit.devices).instance.implementation isa TerminalDevice
        @test only(actual.result.circuit.devices).instance.name == "xfit"
        @test norm(actual.result.circuit.storage * actual.result.state[:, 1], Inf) < 1e-10
        @test abs(first(actual.values)) < 1e-10
        @test abs(first(node_voltage(original, "p2"))) < 1e-12
        @test maximum(abs, actual.values - node_voltage(original, "p2")) < 2e-5
        @test maximum(abs, core_actual.values - actual.values) < 2e-5
        @test maximum(abs, analytic_actual.values - node_voltage(original, "p2")) < 2e-5
        @test last(actual.values) ≈ 0.2 * 50 / 105 atol=2e-6
        mismatched = (; source_voltage=0.3, source_resistance=25.0, load_resistance=75.0)
        loaded = circuitdynamics_step(fit, times; mismatched...)
        loaded_original = pec_original_rlc_step(times; mismatched...)
        @test maximum(abs, loaded.values - node_voltage(loaded_original, "p2")) < 2e-5
        @test_throws ArgumentError circuitdynamics_step(fit, times; z0=75.0)
        @test_throws ArgumentError circuitdynamics_step(fit, times; source_resistance=0.0)
        @test_throws ArgumentError circuitdynamics_step(fit, times; load_resistance=Inf)
        @test_throws ArgumentError circuitdynamics_step(fit, times; source_voltage=NaN)
        @test_throws ArgumentError circuitdynamics_step(fit, [0.0])
        @test_throws ArgumentError circuitdynamics_step(fit, [0.0, 0.0])
        @test_throws ArgumentError circuitdynamics_step(fit, [1e-9, 2e-9])
        @test_throws ArgumentError circuitdynamics_step(fit, [0.0, NaN])
        @test_throws ArgumentError circuitdynamics_step(pec_replace_model(fit; parameter=:y), times)
        oneport = RationalScattering(reshape([-1.0], 1, 1), ones(1, 1),
            ones(1, 1), zeros(1, 1); z0=50.0)
        @test_throws ArgumentError circuitdynamics_step(oneport, times)
    end
end
