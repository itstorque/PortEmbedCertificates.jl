using Test, CircuitDynamics, PortEmbedCertificates, IntervalArithmetic

include(joinpath(@__DIR__,"..","examples","rlc_fit_diagnostics.jl"))

@testset "Actual noisy RLC fit, independent truth and solver error attribution" begin
    result = RLCFitDiagnostics.main()
    @test result.parameters == (;R=5.004,L=2.001e-9,C=.5002e-12)
    @test length(result.data.frequency_hz) == 2001
    @test length(result.rf.frequencies) == 4001
    @test result.rf.frequencies[2] ∉ result.data.frequency_hz
    @test size(result.rf.estimate) == (2,2,4001)
    @test 4e-5 < result.fit.rms_error < 4.2e-5
    @test result.rf.fitted_rms ≈ result.fit.rms_error rtol=1e-8
    @test result.noiseless_fit.rms_error < 1e-12
    @test result.rf.max_noiseless_error < 1e-12
    @test 1e-6 < result.rf.max_s21_error < 2e-6
    @test 2e-6 < result.rf.max_fit_error < 3e-6
    @test maximum(abs,result.model_error) > 1e4result.nominal_radius
    @test result.nominal_radius < 1e-10
    @test maximum(abs,result.model_error) < 2e-7
    @test 2e-6 < maximum(abs,result.numerical_error) < 3e-6
    @test 2e-6 < maximum(abs,result.total_error) < 3e-6
    @test maximum(abs,result.tight_numerical_error) < 1e-8
    @test maximum(abs,result.tight_total_error) < 2e-7
    @test maximum(abs.(result.fine_numerical_error-result.numerical_error)) < 1e-9
    @test maximum(abs.(result.total_error-result.model_error-result.numerical_error)) < 1e-15
    @test maximum(abs.(result.tight_total_error-result.model_error-result.tight_numerical_error)) < 1e-15
    @test all(abs.(result.numerical_error) .<= result.trace.numeric_radii)
    @test result.shared_solver_difference < maximum(abs,result.total_error)/10
    @test abs(last(result.model_error)-result.dc_error) < 1e-10
    @test RLCFitDiagnostics.kcl_voltage(0.,result.parameters) == 0
    @test last(result.truth) ≈ .2*50/(100+result.parameters.R) atol=1e-14
    @test result.trace.status == :trusted
    @test verify_certificate(result.trace)
    @test .01 < maximum(result.trace.segment_radii) < .011
    svg = read(joinpath(@__DIR__,"..","docs","assets","rlc-fit-diagnostics.svg"),String)
    @test length(collect(eachmatch(r"Truth baseline \(0\)",svg))) == 2
    @test length(collect(eachmatch(r"DIAGNOSTIC ZOOM",svg))) == 2
    @test occursin("FINITE certified RF band",svg)
    @test occursin("FINITE certified time band",svg)
    @test !occursin(r"(?<![A-Za-z])(?:NaN|Inf)(?![A-Za-z])",svg)
end
