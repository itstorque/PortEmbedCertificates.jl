using Test, LinearAlgebra, IntervalArithmetic, PortEmbedCertificates

function feedback_fixture(nominal,physical;delay=.25,shifted=true,passive=true)
    f = collect(range(0.,20.;length=81))
    samples = zeros(ComplexF64,size(physical.D)...,length(f))
    for (j,hz) in enumerate(f)
        samples[:,:,j] = exp(-2pi*im*hz*delay)*response(physical,2pi*hz)
    end

    raw = ScatteringData(f,samples;radius=1e-12,z0=physical.z0)
    data = deembed_exact_common_delay(raw,delay;provenance="independently specified exact fixture delay")
    assumptions = rational_family_assumptions(nominal,physical.A,physical.B,physical.C,physical.D;
        sigma=.05,uniform_sigma=shifted ? .025 : nothing,passive,
        provenance="independently specified synthetic physical scattering family")
    data,certify_scattering(data.core,nominal,assumptions)
end

function feedback_static_environment(m;reflection=.5)
    (;A_le=zeros(0,0),B_b=zeros(0,m),B_u=zeros(0,1),C_a=zeros(m,0),
        D_b=Matrix{Float64}(I,m,m).*reflection,D_u=reshape([1.;zeros(m-1)],m,1),
        L_y=zeros(1,0),J_y=zeros(1,1),K_a=zeros(1,m),
        K_b=reshape([zeros(m-1);1.],1,m))
end

@testset "Active cores, interval loads, supplied centers and missing evidence" begin
    nominal = RationalScattering(zeros(0,0),zeros(0,1),zeros(1,0),fill(1.1,1,1))
    physical = RationalScattering(zeros(0,0),zeros(0,1),zeros(1,0),fill(1.11,1,1))
    data,certificate = feedback_fixture(nominal,physical;passive=false)
    environment = feedback_static_environment(1;reflection=1.5)
    times = collect(range(0.,1.;length=41))
    reference = delayed_feedback_step(nominal,times;delay=.25,environment...)
    trace = certify_delayed_feedback_step(data,certificate,times;centers=reference.values,
        environment_provenance="active core and noncontractive feedback",tolerance=100.,environment...)
    @test trace.status == :trusted
    @test verify_certificate(trace)
    exact = BigFloat(.2)*sum(BigFloat(1.5)^(k-1)*
        (BigFloat(1.11)^k-BigFloat(1.1)^k) for k in 1:4)
    @test maximum(trace.model_radii) >= exact
    wrong = certify_delayed_feedback_step(data,certificate,times;centers=fill(1000.,length(times)),
        environment_provenance="bad simulator values must not be trusted",tolerance=.01,environment...)
    @test wrong.status == :inconclusive
    @test maximum(wrong.numeric_radii) > 999.
    @test_throws UntrustedTimeError output_ball(wrong,0.)
    a = certificate.assumptions
    missing = ScatteringAssumptions(sigma=a.sigma,shifted_bound=a.shifted_bound,
        feedthrough_radius=a.feedthrough_radius,passive=false,
        provenance="deliberately missing complete tail evidence")
    forged = ScatteringCertificate(:bounded,"untrusted supplied scalar bounds",0.,0.,0.,Float64[],
        missing,data.core,nominal)
    refused = certify_delayed_feedback_step(data,forged,times;
        environment_provenance="missing core evidence",tolerance=100.,environment...)
    @test refused.status == :inconclusive
    @test isempty(refused.segment_radii)
    @test_throws UntrustedTimeError output_ball(refused,0.)
    interval_environment = merge(feedback_static_environment(1;reflection=.1),
        (;A_le=fill(interval(-2.1,-1.9),1,1),B_b=fill(.2,1,1),B_u=fill(.1,1,1),
            C_a=fill(.3,1,1),L_y=fill(.4,1,1),J_y=fill(.1,1,1)))
    uncertain = certify_delayed_feedback_step(data,certificate,times;
        environment_provenance="independently bounded stable load coefficients",
        source_voltage=-.2,tolerance=10.,interval_environment...)
    @test uncertain.status == :trusted
    @test verify_certificate(uncertain)
    for pole in (-2.1,-2.,-1.9)
        point_environment = merge(interval_environment,(;A_le=fill(pole,1,1)))
        ts = [.123,.413,.789,1.]
        actual = delayed_feedback_step(physical,ts;delay=.25,source_voltage=-.2,point_environment...)
        for (t,y) in zip(ts,actual.values)
            ball = output_ball(uncertain,t)
            @test abs(y-ball.center) <= ball.radius
        end
    end
end

@testset "General finite-delay feedback: multiport, jumps, active loops, replay" begin
    for m in (1,3,4)
        permutation = circshift(Matrix{Float64}(I,m,m),(1,0))
        nominal = RationalScattering(zeros(0,0),zeros(0,m),zeros(m,0),.8permutation)
        physical = RationalScattering(zeros(0,0),zeros(0,m),zeros(m,0),.81permutation)
        data,certificate = feedback_fixture(nominal,physical;delay=.1)
        environment = feedback_static_environment(m;reflection=1.5)
        times = collect(range(0.,.55;length=56))
        trace = certify_delayed_feedback_step(data,certificate,times;
            environment_provenance="known source and deliberately noncontractive feedback",
            tolerance=100.,environment...)
        @test trace.status == :trusted
        @test trace.valid_until == last(times)
        @test verify_certificate(trace)
        for t in (0.,.05,.1,nextfloat(.1),.213,.3,.497,.55)
            n = Int(fld(Rational{BigInt}(t),Rational{BigInt}(.1)))
            actual = BigFloat(0.)
            d,r,u,y = BigFloat.(physical.D),BigFloat.(environment.D_b),
                BigFloat.(environment.D_u),BigFloat.(environment.K_b)
            for k in 1:n
                actual += (y*(d*r)^(k-1)*d*u)[1]*BigFloat(.2)
            end
            ball = output_ball(trace,t)
            @test abs(actual-BigFloat(ball.center)) <= BigFloat(ball.radius)
        end
        @test_throws UntrustedTimeError output_ball(trace,nextfloat(last(times)))
        @test_throws ArgumentError output_ball(trace,Inf)
        changed = deepcopy(trace)
        changed.environment.D_b[1] += interval(.1)
        @test !verify_certificate(changed)
        @test_throws UntrustedTimeError output_ball(changed,0.)
        changed_center = deepcopy(trace)
        changed_center.centers[2] += 1.
        @test !verify_certificate(changed_center)
        @test_throws UntrustedTimeError output_ball(changed_center,0.)
        @test_throws ArgumentError certify_delayed_feedback_step(data,certificate,times;
            environment_provenance="known",delay_radius=.01,environment...)
        @test_throws ArgumentError certify_delayed_feedback_step(data,certificate,times;
            environment_provenance="known",max_echoes=1,environment...)
    end
end

@testset "Dynamic core: analytic Erlang echoes and finite accuracy prefixes" begin
    nominal = RationalScattering(fill(-2.,1,1),ones(1,1),ones(1,1),zeros(1,1))
    physical = RationalScattering(fill(-2.2,1,1),fill(1.1,1,1),ones(1,1),zeros(1,1))
    data,certificate = feedback_fixture(nominal,physical)
    environment = feedback_static_environment(1;reflection=.3)
    times = collect(range(0.,1.;length=101))
    trace = certify_delayed_feedback_step(data,certificate,times;
        environment_provenance="known scalar reflection",tolerance=10.,environment...)
    @test trace.status == :trusted
    @test verify_certificate(trace)
    @test maximum(trace.numeric_radii) < 1e-6
    for t in range(0.,1.;length=201)
        actual = BigFloat(0.)
        for k in 1:floor(Int,t/.25)
            age = BigFloat(t)-k*BigFloat(.25)
            a,b = BigFloat(2.2),BigFloat(1.1)
            actual += BigFloat(.2)*BigFloat(.3)^(k-1)*(b/a)^k*
                (1-exp(-a*age)*sum((a*age)^j/factorial(big(j)) for j in 0:k-1))
        end
        ball = output_interval(trace,t)
        @test abs(actual-BigFloat(ball.center)) <= BigFloat(ball.radius)
    end
    partial = certify_delayed_feedback_step(data,certificate,times;
        environment_provenance="known scalar reflection",tolerance=1e-10,environment...)
    @test partial.status == :partial
    @test 0 < partial.valid_until < 1.
    @test verify_certificate(partial)
    @test_throws UntrustedTimeError output_ball(partial,nextfloat(partial.valid_until))
    @test_throws ArgumentError certify_delayed_feedback_step(data,certificate,times;
        environment_provenance="known",max_states=2,environment...)
    @test_throws ArgumentError certify_delayed_feedback_step(data,certificate,times;
        environment_provenance="",environment...)
    @test_throws ArgumentError certify_delayed_feedback_step(data,certificate,[0.,0.];
        environment_provenance="known",environment...)
    @test_throws ArgumentError certify_delayed_feedback_step(data,certificate,times;
        environment_provenance="known",centers=zeros(2),environment...)
    bad = merge(environment,(;A_le=ones(1,1),B_b=ones(1,1),B_u=zeros(1,1),
        C_a=ones(1,1),L_y=ones(1,1)))
    refused = certify_delayed_feedback_step(data,certificate,times;
        environment_provenance="unstable environment witness must fail",bad...)
    @test refused.status == :inconclusive
    @test isempty(refused.segment_radii)
    @test !verify_certificate(refused)
    @test_throws UntrustedTimeError output_ball(refused,0.)
    unshifted_data,unshifted_certificate = feedback_fixture(nominal,physical;shifted=false)
    unshifted = certify_delayed_feedback_step(unshifted_data,unshifted_certificate,times;
        environment_provenance="no optional shifted residual evidence",tolerance=100.,environment...)
    @test unshifted.status == :trusted
    @test verify_certificate(unshifted)
    exact_data,exact_certificate = feedback_fixture(nominal,nominal)
    exact_trace = certify_delayed_feedback_step(exact_data,exact_certificate,times;
        environment_provenance="identical physical and nominal cores",tolerance=1.,environment...)
    @test exact_trace.status == :trusted
    @test all(iszero,exact_trace.model_radii)
    @test maximum(exact_trace.segment_radii) < .001
    @test verify_certificate(exact_trace)
end
