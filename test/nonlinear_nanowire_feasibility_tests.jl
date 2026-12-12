using Test, CircuitDynamics, IntervalArithmetic
include(joinpath(@__DIR__,"..","examples","nonlinear_nanowire_feasibility.jl"))
const NWF = NonlinearNanowireFeasibility

@testset "Kinetic-inductance constitutive remainder enclosures" begin
    wire = KineticInductor(geometric_inductance=NWF.LG,kinetic_inductance=NWF.LK,
        current_scale=NWF.ISTAR)
    setprecision(BigFloat,256) do
        lg,lk,star = BigFloat.((NWF.LG,NWF.LK,NWF.ISTAR))
        phi(i) = (lg+lk)*i+lk*i^3/(3star^2)
        ld(i) = lg+lk+lk*(i/star)^2
        for bias_ratio in (0.,.2,-.3),radius_ratio in (.1,.3,.5)
            bias,radius = bias_ratio*NWF.ISTAR,radius_ratio*NWF.ISTAR
            bounds = NWF.kinetic_remainder(bias,radius)
            b = BigFloat(bias)
            for fraction in range(-1.,1.;length=41)
                delta = BigFloat(radius*fraction)
                i = b+delta
                @test abs(phi(i)-phi(b)-ld(b)*delta)<=BigFloat(bounds.flux_upper)
                @test abs(ld(i)-ld(b))<=BigFloat(bounds.inductance_variation_upper)
                native = constitutive_values(wire,[0.,Float64(i)])
                @test isapprox(only(native.q),Float64(phi(BigFloat(Float64(i))));rtol=1e-14)
                @test isapprox(native.dq[1,2],Float64(ld(BigFloat(Float64(i))));rtol=1e-14)
            end
        end
    end
    @test_throws ArgumentError NWF.kinetic_remainder(0.,-1.)
    @test_throws ArgumentError NWF.kinetic_remainder(Inf,1.)
end

@testset "Native fitted S-block with a nonlinear kinetic wire" begin
    cases = NWF.main()
    @test length(cases)==3
    @test 0<cases[1].relative_output_error<.002
    @test .003<cases[2].relative_output_error<.015
    @test .015<cases[3].relative_output_error<.06
    for c in cases
        @test c.refinement_change<.02c.linearization_error
        @test c.peak_current>0
        @test c.nonlinear.result.circuit isa CircuitDynamics.CompiledNonlinearCircuit
        @test all(isfinite,c.nonlinear.values)
        @test c.nonlinear.times==c.truth.times==c.linearized.times
    end
end
