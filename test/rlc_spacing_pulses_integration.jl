using Test, PortEmbedCertificates

include(joinpath(@__DIR__,"..","examples","rlc_spacing_pulses.jl"))
const RSP = RLCSpacingPulses
const SpacingCommon = RSP.RLCBandwidthPulses

@testset "Fixed-band RLC frequency spacing and continuous pulse bounds" begin
    result = RSP.main()
    @test result.comparison == :spacing
    @test map(row -> row.spacing,result.rows) == (160e6,80e6,20e6)
    @test map(row -> length(row.data.frequency_hz),result.rows) == (251,501,2001)
    @test result.parameters == (;R=5.004,L=2.001e-9,C=.5002e-12)
    for (row,stride) in zip(result.rows,(8,4,1))
        @test row.step_simulation.backend == row.pulse_simulation.backend == :CircuitDynamics
        @test row.step.centers == row.step_simulation.values
        @test row.pulse.centers == row.pulse_simulation.values
        indices = 1:stride:length(result.frequencies)
        @test first(row.data.frequency_hz) == 0.
        @test last(row.data.frequency_hz) == row.bandwidth == 40e9
        @test all(==(row.spacing),diff(row.data.frequency_hz))
        @test row.data.frequency_hz == result.data.frequency_hz[indices]
        @test row.data.s == result.data.s[:,:,indices]
        @test row.data.radius == result.data.radius[indices]
        @test all(==(2e-4),row.data.radius)
        @test row.fit.rms_error < 5e-5
        @test row.certificate.status == :bounded
        @test row.step.status == row.pulse.status == :trusted
        @test row.step.tolerance == row.pulse.tolerance == .05
        @test row.step.valid_until == 2e-9
        @test row.pulse.valid_until == 100e-9
        @test maximum(row.step.segment_radii) < .05
        @test maximum(row.pulse.segment_radii) < .05
        @test verify_certificate(row.step)
        @test SpacingCommon.verify_pulse(row.pulse)
    end
    @test result.rows[1].data.s == result.rows[2].data.s[:,:,1:2:end]
    @test result.rows[2].data.s == result.rows[3].data.s[:,:,1:4:end]
    @test all(<(0),diff([row.certificate.gamma2 for row in result.rows]))
    @test all(<(0),diff([row.certificate.gamma21 for row in result.rows]))
    pulse_radii = [maximum(row.pulse.segment_radii) for row in result.rows]
    @test pulse_radii[1] > 6pulse_radii[end]
    @test pulse_radii[2] > 1.8pulse_radii[end]
    step_radii = [maximum(row.step.segment_radii) for row in result.rows]
    @test maximum(step_radii)/minimum(step_radii) < 1.001
    @test length(result.schedule) == 5
    @test [p.on for p in result.schedule] ≈ collect(0:4).*20e-9
    @test [p.off-p.on for p in result.schedule] ≈ fill(2e-9,5)
    svg = read(joinpath(@__DIR__,"..","docs","assets","rlc-spacing-pulses.svg"),String)
    @test length(collect(eachmatch(r"<clipPath id=",svg))) == 9
    @test length(collect(eachmatch(r"\([abc][123]\)",svg))) == 9
    @test length(collect(eachmatch(r"Raw acquisition grid: 0-1 GHz",svg))) == 3
    @test length(collect(eachmatch(r"FINITE RF band;",svg))) == 3
    @test length(collect(eachmatch(r"FINITE uniform band;",svg))) == 3
    @test length(collect(eachmatch(r"FINITE pulse band;",svg))) == 3
    @test !occursin("NO FINITE CERTIFIED BAND",svg)
    @test all(df -> occursin("df=$df MHz",svg),(160,80,20))
    @test occursin("independent shifted-residual evidence dominates",svg)
    @test !occursin(r"(?<![A-Za-z])(?:NaN|Inf)(?![A-Za-z])",svg)
    @test_throws ArgumentError SpacingCommon.experiment(comparison=:unknown)
end
