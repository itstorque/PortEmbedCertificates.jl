using Test, LinearAlgebra, Random, IntervalArithmetic, PortEmbedCertificates

function reference_transform(s, old, new)
    g = Diagonal((new .- old) ./ (new .+ old))
    d = Diagonal(sqrt.(1 .- diag(g).^2))
    inv(d) * (s-g) * inv(I-g*s) * d
end

@testset "Normalized multiport reference transform and full tube transport" begin
    swap = [0.0 1; 1 0]
    data = ScatteringData([0.0, 1.0], cat(swap, swap; dims=3); radius=0, z0=[1.,1.])
    transformed = renormalize_scattering(data, [4.0, 1.0])
    expected = [-.6 .8; .8 .6]
    @test transformed.z0 == [4.,1.]
    @test norm(transformed.s[:,:,1] - expected) < 1e-14
    @test opnorm(transformed.s[:,:,1]) ≈ 1 atol=1e-14
    @test norm(transformed.s[:,:,1] - transpose(transformed.s[:,:,1])) < 1e-14
    wrong = [-.6 .64; 1 .6]
    @test opnorm(wrong) > 1.05
    @test norm(transformed.s[:,:,1] - wrong) > .1
    @test all(>=(0), transformed.radius)
    setprecision(256) do
        exact = BigFloat.([-3 4; 4 3]) ./ 5
        @test norm(exact - transformed.s[:,:,1]) <= transformed.radius[1]
    end
    @test data.s[:,:,1] == swap && data.radius == [0.,0.]
    restored = renormalize_scattering(transformed, [1.,1.])
    @test norm(restored.s[:,:,1] - swap) <= restored.radius[1]
    same = renormalize_scattering(data, [1.,1.])
    @test same.s == data.s && same.radius == data.radius
    same.s[1] = 8
    @test data.s[1] == 0

    rng = MersenneTwister(71)
    center = [.1+.02im .7-.04im; -.2+.03im .15+.08im]
    original = ScatteringData([0.,1.], cat(center, center; dims=3);
        radius=.002, z0=[50.,75.])
    converted = renormalize_scattering(original, [100.,25.])
    @test all(isfinite, converted.radius)
    for _ in 1:50
        perturbation = randn(rng, ComplexF64, 2, 2)
        perturbation *= .002 * rand(rng) / opnorm(perturbation)
        actual = reference_transform(center + perturbation, [50.,75.], [100.,25.])
        @test opnorm(actual - converted.s[:,:,1]) <= converted.radius[1]
    end
    # Check center rounding against a higher-precision exact-reference calculation.
    setprecision(256) do
        actual = reference_transform(Complex{BigFloat}.(center), BigFloat.([50.,75.]),
            BigFloat.([100.,25.]))
        @test norm(actual - Complex{BigFloat}.(converted.s[:,:,1])) <= converted.radius[1]
    end
    @test_throws ArgumentError renormalize_scattering(data, [1.])
    @test_throws ArgumentError renormalize_scattering(data, [0.,1.])
    @test_throws ArgumentError renormalize_scattering(data, [NaN,1.])
    @test_throws ArgumentError renormalize_scattering(data, [true,true])
    @test_throws VerificationError renormalize_scattering(data, [1e300,1.])
    singular = ScatteringData([0.], fill(2.0+0im,1,1,1); radius=0,z0=1.)
    @test_throws VerificationError renormalize_scattering(singular, 3.)
    wide = ScatteringData([0.], zeros(ComplexF64,1,1,1);radius=3.,z0=1.)
    @test_throws VerificationError renormalize_scattering(wide, 3.)
end
