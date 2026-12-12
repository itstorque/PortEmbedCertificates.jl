using Test
using CircuitDynamics
using PortEmbedCertificates

include(joinpath(pkgdir(PortEmbedCertificates), "examples", "nonlinear_certified_embeddings.jl"))

@testset "Synthetic calibration example compatibility" begin
    baseline = nonlinear_measured_rlc()
    explicit = nonlinear_measured_rlc(; bandwidth_factor=2., noise_radius_factor=2.)
    @test baseline.status === :bounded
    @test explicit.snapshot == baseline.snapshot
    for property in (:A, :B, :C, :D, :z0)
        @test getproperty(explicit.model, property) == getproperty(baseline.model, property)
    end
    mktempdir() do directory
        path = joinpath(directory, "synthetic.s2p")
        imported = nonlinear_measured_rlc(; touchstone_path=path)
        @test imported.snapshot == baseline.snapshot
        network = read_touchstone(path)
        @test length(network.frequency.hz) == 1001
        @test first(network.frequency.hz) == 0.
        @test last(network.frequency.hz) == 2.
        @test network.s == baseline.data.s
    end
    for bandwidth in (0., -1., Inf, NaN)
        @test_throws ArgumentError nonlinear_measured_rlc(; bandwidth_factor=bandwidth)
    end
    for radius in (0., .9, Inf, NaN)
        @test_throws ArgumentError nonlinear_measured_rlc(; noise_radius_factor=radius)
    end
end
