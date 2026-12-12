@testset "Scattering identity is enforced before consuming stored bounds" begin
    fixture = uniform_fixture()
    @test verify_certificate(fixture.certificate)
    for mutate in (
            c -> (c.model.D[1,1] += .1),
            c -> (c.model.C[1,1] += .1),
            c -> (c.data.s[1,1,1] += .1),
            c -> (c.data.radius[1] += .1),
            c -> (c.envelope[1] += .1))
        changed = deepcopy(fixture.certificate)
        mutate(changed)
        @test !verify_certificate(changed)
        @test_throws VerificationError certify_step(fixture.embedding,changed,[0.,.1,1.];
            tolerance=1.,bound_method=:energy)
        @test_throws VerificationError uniform_step_bound(fixture.embedding,changed)
    end
end

@testset "Rational trace queries never round an arbitrary-precision time silently" begin
    fixture = uniform_fixture()
    trace = certify_step(fixture.embedding,fixture.certificate,[0.,.1,1.];tolerance=1.)
    @test trace.status == :trusted
    @test output_ball(trace,BigFloat(.5)).center == output_ball(trace,.5).center
    @test output_ball(trace,BigFloat(.5)).radius == output_ball(trace,.5).radius
    @test_throws ArgumentError output_ball(trace,big"0.1")
    @test_throws ArgumentError output_interval(trace,big"0.1")
end
