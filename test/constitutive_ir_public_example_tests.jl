using Test
include(joinpath(@__DIR__,"../examples/constitutive_ir_embeddings.jl"))

@testset "generic IR public example" begin
    result = constitutive_ir_embeddings_main()
    @test length(result.cases)==2
    for case in result.cases
        trace = case.run.certificate
        @test trace.status==:trusted
        @test verify_certificate(trace)
        @test all(<=(.01),trace.radii)
        @test trace.valid_until==2.
        @test trace.numerical.assurance==:audited
        @test case.comparison.queries==65
        @test case.comparison.worst_discrepancy<=case.comparison.radius
        @test case.law.kernel===case.device.kernel
        @test only(trace.evidence.constitutive_models).representation==
            :native_closed_constitutive_ir
    end
end
