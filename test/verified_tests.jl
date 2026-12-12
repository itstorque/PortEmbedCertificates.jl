const PEC = PortEmbedCertificates

@testset "Directed-rounded numerical kernels" begin
    @test PEC.verified_spd([2.0 0.1;0.1 1.0])
    @test !PEC.verified_spd([1.0 2.0;2.0 1.0])
    @test !PEC.verified_spd(zeros(2,2))
    inverse = PEC.verified_inverse([2.0 0.1;0.1 1.0])
    expected = inv([2.0 0.1;0.1 1.0])
    @test all((inf.(inverse).<=expected).&(expected.<=sup.(inverse)))
    for time in (0.0,0.01,1.0,20.0)
        a = [-0.2 -2.0;2.0 -0.2]
        validated = PEC.verified_exp(a,time)
        oracle = setprecision(256) do
            angle = BigFloat(2.0)*BigFloat(time)
            scale = exp(BigFloat(-0.2)*BigFloat(time))
            scale.*[cos(angle) -sin(angle);sin(angle) cos(angle)]
        end
        @test all((inf.(validated).<=oracle).&(oracle.<=sup.(validated)))
    end
    a = [-2.0 0.0;0.0 -3.0]
    b = reshape([1.0,0.0],2,1)
    c = reshape([1.0,0.0],1,2)
    gain = PEC.gain_witness(a,b,c,zeros(1,1))
    @test gain !== nothing
    @test gain.beta>=0.5
    @test PEC.gramian_witness(a,b) !== nothing
    @test PEC.stability_witness([0.0 -1.0;1.0 0.0]) === nothing
    uncertain_zero = fill(interval(-1e-16, 1e-16), 1, 1)
    @test PEC.gain_witness(fill(-1.0,1,1), ones(1,1), ones(1,1), uncertain_zero) !== nothing
    @test PEC.gramian_witness(fill(-1.0,1,1), uncertain_zero) !== nothing
    whole_step = PEC.verified_exp(fill(-1.0,1,1), interval(0.0,.01))[1]
    @test inf(whole_step) <= exp(-.01) && sup(whole_step) >= 1
end
