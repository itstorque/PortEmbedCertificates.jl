using Test

@testset "Certificate performance regressions" begin
    for file in ("serialization_performance_tests.jl", "proof_snapshot_reuse_tests.jl",
            "prepared_defect_tests.jl")
        name = gensym(:CertificatePerformanceRegression)
        path = joinpath(@__DIR__, file)
        Core.eval(@__MODULE__, :(module $name
            include($path)
        end))
    end
end
