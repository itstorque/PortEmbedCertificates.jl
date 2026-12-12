using Test, PortEmbedCertificates, IntervalArithmetic

include(joinpath(@__DIR__,"..","examples","run_circulator.jl"))

@testset "Circulator uniform rerun, finite bands and mesh attribution" begin
    result = CirculatorDemo.run_circulator_benchmark()
    control = result.control
    @test result.band_certificate.status == :inconclusive
    @test result.delayed_fit.backend == :CircuitDynamics
    @test result.target_run.simulation.backend == :CircuitDynamics
    @test result.target_trace.centers == result.target_run.simulation.values
    target = result.target_trace
    @test target.status == :trusted
    @test target.valid_until == 3e-9
    @test target.tolerance == .025
    @test maximum(target.segment_radii) < .025
    @test maximum(target.model_radii) < .008
    @test maximum(target.numeric_radii) < 2e-4
    @test maximum(target.numeric_radii) > 1e-6
    @test verify_certificate(target)
    @test result.target_incomplete.status == :inconclusive
    @test isempty(result.target_incomplete.segment_radii)
    @test_throws UntrustedTimeError output_ball(result.target_incomplete,0.)
    @test_throws UntrustedTimeError output_ball(target,nextfloat(3e-9))
    for time in (0.,.333e-9,1.001e-9,2.127e-9,3e-9)
        actual = CirculatorDemo.CirculatorBenchmark.oracle_port2_voltage([time],
            CirculatorDemo.CirculatorBenchmark.default_circulator(tau_arm=.25e-9)).values[1]
        ball = output_ball(target,time)
        @test abs(actual-ball.center) <= ball.radius
    end
    @test size(result.fitted.model.A,1) == 18
    @test size(result.core.A,1) == 6
    @test result.assumptions.shifted_residual.l2_frobenius < 50.
    @test control.trace.bound_method == control.full_trace.bound_method == :energy
    @test control.uniform_trace.bound_method == :uniform
    @test control.trace.status == :partial
    @test control.trace.valid_until ≈ .248e-9
    @test control.uniform_trace.status == control.refined_trace.status == :trusted
    @test control.uniform_trace.valid_until == 2e-9
    @test .06 < maximum(control.full_trace.segment_radii) < .07
    @test maximum(control.uniform_trace.segment_radii) < .002
    @test maximum(control.uniform_trace.segment_radii) < maximum(control.full_trace.segment_radii)/50
    @test control.simulation.backend == :CircuitDynamics
    @test control.uniform_trace.centers == control.simulation.values
    @test maximum(control.uniform_trace.numeric_radii) < 2e-5
    @test maximum(control.uniform_trace.numeric_radii) > 1e-6
    coarse,fine = control.mesh_budgets
    @test coarse.model == fine.model == control.uniform_bound.values.model_error
    @test coarse.chord/fine.chord ≈ 16 rtol=1e-12
    @test fine.model < fine.total < coarse.total
    @test fine.total < .0011
    for budget in control.mesh_budgets
        @test budget.total <= sup(interval(budget.model)+interval(budget.chord)+interval(budget.numeric))
    end
    @test maximum(abs.(control.nominal-control.truth)) < 2e-5
    for (name,legends) in (("circulator-benchmark.svg",4),("circulator-uniform.svg",2))
        svg = read(joinpath(@__DIR__,"..","docs","assets",name),String)
        @test length(collect(eachmatch(r"True response",svg))) == legends
        @test length(collect(eachmatch(r"Estimated response",svg))) == legends
        @test !occursin(r"(?<![A-Za-z])(?:NaN|Inf)(?![A-Za-z])",svg)
    end
end
