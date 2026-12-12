using Test, LinearAlgebra, IntervalArithmetic, PortEmbedCertificates

function static_echo_environment(reflection=.5)
    (; A_le=zeros(0,0),B_b=zeros(0,1),B_u=zeros(0,1),C_a=zeros(1,0),
        D_b=fill(reflection,1,1),D_u=ones(1,1),L_y=zeros(1,0),
        J_y=zeros(1,1),K_a=zeros(1,1),K_b=ones(1,1))
end

@testset "Finite echo expansion is jump-aware, complete and explicitly uncertified" begin
    core = RationalScattering(zeros(0,0),zeros(0,1),zeros(1,0),fill(.8,1,1))
    times = [0.,prevfloat(1.),1.,nextfloat(1.),2.,3.,5.]
    result = delayed_feedback_step(core,times;delay=1.,source_voltage=.2,
        static_echo_environment()...)
    expected = [.2*.8*sum(.4^j for j in 0:floor(Int,t)-1;init=0.) for t in times]
    @test result.values ≈ expected atol=1e-16
    @test result.echo_count == 5
    @test result.contributions[2,end] ≈ .16
    @test result.values ≈ vec(sum(result.contributions;dims=1))
    @test !result.certifying && result.status == :uncertified
    @test !verify_certificate(result)
    @test_throws UntrustedTimeError output_ball(result,1.)
    @test_throws UntrustedTimeError output_interval(result,1.)
    @test_throws ArgumentError delayed_feedback_step(core,times;delay=0.,
        static_echo_environment()...)
    @test_throws ArgumentError delayed_feedback_step(core,times;delay=1.,max_echoes=4,
        static_echo_environment()...)
    @test_throws ArgumentError delayed_feedback_step(core,[0.,NaN];delay=1.,
        static_echo_environment()...)
    @test_throws ArgumentError delayed_feedback_step(core,[1.,0.];delay=1.,
        static_echo_environment()...)
    @test_throws ArgumentError delayed_feedback_step(core,times;delay=1.,max_echoes=true,
        static_echo_environment()...)
    dynamic = RationalScattering(fill(-1.,1,1),ones(1,1),ones(1,1),zeros(1,1))
    @test_throws ArgumentError delayed_feedback_step(dynamic,times;delay=1.,max_states=2,
        static_echo_environment()...)
    for (time,value) in zip(times,delayed_feedback_step(dynamic,times;delay=1.,
            source_voltage=1.,static_echo_environment(0.)...).values)
        @test value ≈ (time < 1 ? 0. : -expm1(-(time-1))) atol=1e-14
    end
    negative = delayed_feedback_step(core,times;delay=1.,source_voltage=-.2,
        static_echo_environment()...)
    @test negative.values ≈ -result.values
    erlang = delayed_feedback_step(dynamic,[1.,2.,3.,5.];delay=1.,
        source_voltage=1.,static_echo_environment()...)
    for (time,value) in zip(erlang.times,erlang.values)
        analytic = 0.
        for k in 1:floor(Int,time)
            r = time-k
            analytic += .5^(k-1)*(1-exp(-r)*sum(r^j/factorial(j) for j in 0:k-1))
        end
        @test value ≈ analytic atol=1e-14
    end
    permutation = [0. 0 1;1 0 0;0 1 0]
    three = RationalScattering(zeros(0,0),zeros(0,3),zeros(3,0),permutation)
    gamma = Matrix(Diagonal([.1,.2,.3]))
    env3 = (; A_le=zeros(0,0),B_b=zeros(0,3),B_u=zeros(0,1),C_a=zeros(3,0),
        D_b=gamma,D_u=reshape([1.,0,0],3,1),L_y=zeros(1,0),
        J_y=zeros(1,1),K_a=zeros(1,3),K_b=reshape([0.,1,0],1,3))
    triple = delayed_feedback_step(three,[0.,1.,2.,3.,4.,5.];delay=1.,
        source_voltage=1.,env3...)
    for k in 1:5
        expected = ((permutation*gamma)^(k-1)*permutation)[2,1]
        @test triple.contributions[k+1,end] ≈ expected atol=1e-16
    end
    env_direct = merge(static_echo_environment(),(; A_le=fill(-2.,1,1),
        B_b=zeros(1,1),B_u=ones(1,1),C_a=zeros(1,1),D_u=zeros(1,1),
        L_y=ones(1,1),J_y=fill(3.,1,1),K_b=zeros(1,1)))
    feed = delayed_feedback_step(core,[0.,.2,1.,2.];delay=1.,
        source_voltage=1.,env_direct...)
    @test feed.values ≈ 3 .+ .5 .* (1 .- exp.(-2 .* feed.times)) atol=1e-14
    # Exact time comparisons must not move an arrival across a rounded k*delay.
    d = .1
    event = Rational{BigInt}(d)*3
    near = Float64(event)
    ts = [prevfloat(near),near,nextfloat(near)]
    for (t,v) in zip(ts,delayed_feedback_step(core,ts;delay=d,source_voltage=.2,
            static_echo_environment()...).values)
        k = Int(fld(Rational{BigInt}(t),Rational{BigInt}(d)))
        @test v ≈ .16*sum(.4^j for j in 0:k-1;init=0.) atol=1e-16
    end
end

include(joinpath(@__DIR__,"..","examples","circulator_model.jl"))
using .CirculatorBenchmark

@testset "Circulator physics, bounded coherent VNA errors and reactive-load reduction" begin
    p = default_circulator()
    core = circulator_state_space(p)
    q = circulator_components(p)
    @test size(core.A) == (6,6)
    @test 3.67e-12 < q.Cc < 3.68e-12
    @test .191e-9 < q.Lc < .192e-9
    lossless = circulator_state_space(default_circulator(Rc=Inf))
    @test response(lossless,2pi*p.f0) ≈ [0 0 1;1 0 0;0 1 0] atol=2e-14
    resonant = response(core,2pi*p.f0)
    @test .980 < abs(resonant[2,1]) < .981
    @test .989 < opnorm(resonant) < .991
    @test .009 < abs(resonant[1,2]) < .011
    @test norm(resonant-transpose(resonant)) > 1
    omega_max = 2pi*15e9
    proposed_tail_edge = (2q.G0/(2e-12*omega_max))/2
    @test opnorm(response(core,omega_max)+I) > proposed_tail_edge
    shifted = RationalScattering(core.A+2pi*150e6*I,core.B,core.C,core.D)
    @test opnorm(response(shifted,2pi*p.f0)) > 1.2
    for f in (0.,1e9,6e9,10e9,15e9,1e15)
        s = response(core,2pi*f)
        @test opnorm(s) <= 1+2e-14
        if f > 0
            admittance = ((q.G0+q.Gc)+im*(2pi*f*q.Cc-1/(2pi*f*q.Lc)))*I + q.Yg
            @test s ≈ 2q.G0*inv(admittance)-I atol=2e-14
        end
    end
    truth = sample_true_circulator(range(0.,15e9;length=51),p)
    noisy = acquire_noisy_vna(truth)
    @test noisy.generated_error_bound < 2.5e-3
    @test all(==(2.5e-3),noisy.data.radius)
    @test all(iszero,imag.(noisy.data.s[:,:,1]))
    @test_throws ArgumentError acquire_noisy_vna(truth;radius=1e-6)
    for j in eachindex(truth.frequency_hz)
        @test opnorm(noisy.data.s[:,:,j]-truth.s[:,:,j]) <= noisy.data.radius[j]
    end
    @test_throws VerificationError embed_environment(core;circulator_environment(p)...)
    @test all(isfinite,oracle_port2_voltage([0.,.1e-9,.3e-9],p).values)
    resistor = default_circulator(CL_p2=0.)
    embedded = embed_environment(core;circulator_environment(resistor)...)
    grid = collect(range(0.,.3e-9;length=31))
    numerical = PortEmbedCertificates._StepSystem(mid.(embedded.A),mid.(embedded.Bu),
        mid.(embedded.Ly),mid.(embedded.Jy))
    @test PortEmbedCertificates._step_values(numerical,grid,.2) ≈
        oracle_port2_voltage(grid,resistor).values atol=1e-12
    for kwargs in ((;CL_p2=-1.),(;tau_arm=-1.),(;RL_p2=0.),(;Z0=true))
        @test_throws ArgumentError default_circulator(;kwargs...)
    end
end

@testset "Delayed reactive three-port agrees with independently refined histories" begin
    p = default_circulator(tau_arm=.25e-9)
    t = collect(range(0.,3e-9;length=301))
    result = oracle_port2_voltage(t,p)
    @test all(iszero,result.values[t .< 2p.tau_arm])
    @test maximum(abs,result.values) > .005
    coarse = rk4_delayed_reference(p;subdivisions=500)
    fine = rk4_delayed_reference(p;subdivisions=1000)
    error_coarse = maximum(abs(result.values[j]-coarse.values[round(Int,x/coarse.step)+1])
        for (j,x) in enumerate(t))
    error_fine = maximum(abs(result.values[j]-fine.values[round(Int,x/fine.step)+1])
        for (j,x) in enumerate(t))
    @test error_fine < error_coarse/3
    @test error_fine < 1e-6
    shift_indices = findall(>(2p.tau_arm),t)
    shifted = oracle_port2_voltage(t[shift_indices] .- 2p.tau_arm,
        default_circulator()).values
    @test maximum(abs.(shifted-result.values[shift_indices])) > 1e-4
    @test_throws ArgumentError oracle_port2_voltage([0.,3e-9],
        default_circulator(tau_arm=1e-15);max_echoes=10)
end
