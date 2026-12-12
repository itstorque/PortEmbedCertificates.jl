using Test
using PortEmbedCertificates

include("../examples/nonlinear_certified_embeddings.jl")

@testset "Refined noisy nonlinear hardware-family example" begin
    result = nonlinear_certified_embeddings_main()
    @test result.scattering.status==:bounded
    @test result.scattering.gamma2<.001
    @test length(result.cases)==2
    @test result.scattering.data.radius[1]>0
    for case in result.cases
        trace = case.run.certificate
        @test trace.status==:trusted
        @test trace.valid_until==2.
        @test trace.reconstruction isa HermiteTrace
        @test trace.numerical.status==:trusted
        @test trace.numerical.assurance==:audited
        @test maximum(trace.radii)<.005
        @test case.check.queries==129
        @test all(case.check.peak_discrepancy .< collect(trace.radii))
        @test .07<maximum(abs,case.run.simulation.values[1,:])<.09
        @test case.diagnostic.relative_output_departure[1]>.02
        @test trace.evidence.incident_operating_regime.status==:proved_incident_limit
        @test trace.closure.values.ainf<=trace.network.incident_wave_limit==.4
        @test length(trace.reconstruction.times)==257
    end
    svg = read(result.path,String)
    @test occursin("viewBox=\"0 0 1440 1160\"",svg)
    @test length(collect(eachmatch(r"<polygon ",svg)))==2
    @test occursin("Frozen-load control",svg)
    @test !occursin(r"NaN|Inf",svg)
    @test_throws ArgumentError nonlinear_measured_rlc(relative_uncertainty=-.01)
    @test_throws ArgumentError nonlinear_hardware_consistency(first(result.cases).run,
        result.source;stride=0)
end
