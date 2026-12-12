# Local-only validation; intentionally not included in the package test runner.
using Test
using LinearAlgebra
include(joinpath(@__DIR__, "..", "examples", "nonlinear_rlc.jl"))

@testset "Nonlinear RLC physical-domain departure" begin
    capacitance, threshold, strength = 0.5e-12, 0.15, 100.0
    capacitor = RLCThresholdCapacitor(; C=capacitance, threshold, strength)
    @test capacitor isa TerminalDevice
    @test device_linearity(capacitor) == :nonlinear
    for voltage in (-0.5, -0.151, -0.15, -0.1, 0.0, 0.1, 0.15, 0.151, 0.5)
        excess = max(abs(voltage) - threshold, 0.0)
        charge = capacitance * voltage +
            capacitance * strength * sign(voltage) * excess^3 / threshold^2
        differential = capacitance * (1 + 3 * strength * excess^2 / threshold^2)
        values = device_values(capacitor, [voltage, 0.0])
        @test values.q ≈ [charge, -charge] atol=1e-27 rtol=1e-12
        @test values.dq ≈ differential * [1.0 -1.0; -1.0 1.0] atol=1e-27 rtol=1e-12
        @test values.f == zeros(2)
        @test differential >= capacitance
        if abs(voltage) <= threshold
            @test values.q[1] == capacitance * voltage
            @test values.dq[1, 1] == capacitance
        end
    end

    times = collect(range(0.0, 2e-9; length=1001))
    low = nonlinear_rlc_step(times)
    reference = primitive_rlc_step(times)
    high = nonlinear_rlc_step(times; source_voltage=2.0)
    high_reference = primitive_rlc_step(times; source_voltage=2.0)
    @test keys(low) == (:times, :values, :result)
    @test low.times == times
    @test low.values == node_voltage(low.result, "p2")
    @test low.result isa NonlinearTransientResult
    @test low.result.steps > 0
    @test only(low.result.circuit.devices).instance.name == "xcap"
    @test norm(low.result.circuit.storage * low.result.state[:, 1], Inf) < 1e-12
    @test first(low.values) == 0.0
    @test maximum(abs, low.values) < threshold
    @test maximum(abs, low.values - reference.values) < 1e-6
    @test maximum(abs, high.values) > threshold
    @test maximum(abs, high.values - high_reference.values) > 0.1
    @test last(high.values) < last(high_reference.values)
    @test_throws ArgumentError nonlinear_rlc_step(times; threshold=0.0)
    @test_throws ArgumentError nonlinear_rlc_step(times; strength=-1.0)
    @test_throws ArgumentError nonlinear_rlc_step(times; C=NaN)
    @test_throws ArgumentError nonlinear_rlc_step(times; source_voltage=Inf)
    @test_throws ArgumentError nonlinear_rlc_step(times; source_resistance=true)
    @test_throws ArgumentError nonlinear_rlc_step([0.0])
    @test_throws ArgumentError nonlinear_rlc_step([0.0, 0.0])
    @test_throws ArgumentError nonlinear_rlc_step([1e-12, 2e-12])
end
