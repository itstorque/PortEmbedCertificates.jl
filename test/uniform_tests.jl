function uniform_fixture(; evidence=true, gain_box=(.509,.511))
    model = RationalScattering(fill(-1.,1,1),ones(1,1),fill(.5,1,1),zeros(1,1))
    assumptions = rational_family_assumptions(model,model.A,model.B,
        fill(interval(gain_box...),1,1),model.D;sigma=.5,
        uniform_sigma=evidence ? .25 : nothing,
        provenance="independently specified first-order passive device family")
    f = collect(range(0.,2.;length=2001))
    measured = [.51/(1+2pi*im*x)+1e-4*cis(7x) for x in f]
    data = ScatteringData(f,reshape(measured,1,1,:);radius=.0002)
    certificate = certify_scattering(data,model,assumptions)
    embedding = embed_environment(model;
        A_le=zeros(0,0),B_b=zeros(0,1),B_u=zeros(0,1),C_a=zeros(1,0),
        D_b=fill(.5,1,1),D_u=ones(1,1),L_y=zeros(1,0),J_y=zeros(1,1),
        K_a=zeros(1,1),K_b=ones(1,1))
    (; model,assumptions,data,certificate,embedding)
end

function uniform_replace(object; kwargs...)
    typeof(object)((get(kwargs,name,getfield(object,name))
        for name in fieldnames(typeof(object)))...)
end

function uniform_assumptions(a,evidence)
    ScatteringAssumptions(;sigma=a.sigma,shifted_bound=a.shifted_bound,
        feedthrough_radius=a.feedthrough_radius,tail=a.tail,passive=a.passive,
        reciprocal=a.reciprocal,provenance=a.provenance,shifted_residual=evidence)
end

@testset "Shifted residual evidence is explicit, outward rounded and normalized" begin
    for (shift,bound) in ((0.,1.),(-1.,1.),(Inf,1.),(.1,-1.),(.1,Inf),
                          (true,1.),(.1,NaN),(interval(.1,.2),1.))
        @test_throws ArgumentError ShiftedResidualBound(shift,bound;provenance="test")
    end
    @test_throws ArgumentError ShiftedResidualBound(.1,1.;provenance=" ")
    @test_throws ArgumentError ShiftedResidualBound(.1,-big"1e-1000";provenance="negative")
    rounded = ShiftedResidualBound(1//3,2//3;provenance="exact rational bounds")
    @test BigFloat(rounded.sigma1) <= BigFloat(1)/3
    @test BigFloat(rounded.l2_frobenius) >= BigFloat(2)/3
    @test_throws ArgumentError ScatteringAssumptions(;sigma=.1,shifted_bound=1.,
        shifted_residual=ShiftedResidualBound(.1,0.;provenance="test"),provenance="test")
    fixture = uniform_fixture()
    @test fixture.certificate.status == :bounded
    expected = (BigFloat(.511)-BigFloat(.5))*sqrt(big(pi)/BigFloat(.75))
    energy = fixture.assumptions.shifted_residual.l2_frobenius
    @test expected <= energy <= 1.02expected
    bound = uniform_step_bound(fixture.embedding,fixture.certificate)
    @test bound.status == :bounded
    expected_l1 = BigFloat(energy)/(2sqrt(big(pi)*BigFloat(.25)))
    @test expected_l1 <= bound.values.gamma_infinity <= 1.00001expected_l1
    @test verify_certificate(bound)
    @test_throws UntrustedTimeError output_ball(bound,1.)
    @test_throws UntrustedTimeError output_interval(bound,1.)
    for shift in (0.,.5,.6,Inf,true)
        @test_throws ArgumentError rational_family_assumptions(fixture.model,
            fixture.model.A,fixture.model.B,fixture.model.C,fixture.model.D;
            sigma=.5,uniform_sigma=shift,provenance="invalid shift")
    end
end

@testset "Uniform feedback enclosure covers independent analytic truth at all scales" begin
    fixture = uniform_fixture()
    e,c = fixture.embedding,fixture.certificate
    times = collect(0.:.05:100.)
    trace = certify_step(e,c,times;tolerance=.03)
    @test trace.status == :trusted
    @test trace.bound_method == :uniform
    @test verify_certificate(trace)
    @test maximum(trace.segment_radii) < .011
    old = certify_step(e,c,times;tolerance=.03,bound_method=:energy)
    @test old.bound_method == :energy
    @test old.status == :partial
    @test old.valid_until < trace.valid_until
    setprecision(BigFloat,256) do
        k,u = BigFloat(.51),BigFloat(.2)
        for t in (0.,.013,.51,1.23,7.77,45.125,99.999,100.)
            exact = k*u/(1-k/2)*(1-exp(-(1-k/2)*BigFloat(t)))
            ball = output_ball(trace,t)
            @test abs(exact-BigFloat(ball.center)) <= BigFloat(ball.radius)
        end
    end
    longer = certify_step(e,c,collect(0.:.05:1000.);tolerance=.03)
    @test longer.status == :trusted
    @test maximum(longer.segment_radii) <= 1.00001maximum(trace.segment_radii)
    sparse = certify_step(e,c,[collect(0.:.05:30.);1e3;1e6;1e300];tolerance=.03)
    @test sparse.status == :trusted
    @test sparse.valid_until == 1e300
    @test all(isfinite,sparse.segment_radii)
    @test verify_certificate(sparse)
    @test abs(.51*.2/(1-.51/2)-output_ball(sparse,1e200).center) <=
        output_ball(sparse,1e200).radius
    @test_throws UntrustedTimeError output_ball(sparse,nextfloat(1e300))
    @test_throws ArgumentError output_ball(sparse,Inf)
    coarse = certify_step(e,c,[0.,1e300];tolerance=1.)
    @test coarse.status == :trusted
    @test maximum(coarse.segment_radii) < .3
    @test abs(.51*.2/(1-.51/2)*(1-exp(-(1-.51/2)))-output_ball(coarse,1.).center) <=
        output_ball(coarse,1.).radius
    tight = certify_step(e,c,times;tolerance=1e-4)
    @test tight.status == :inconclusive
    @test_throws UntrustedTimeError output_ball(tight,.5)
    bad_centers = trace.centers .+ 1.
    @test certify_step(e,c,times;tolerance=.03,centers=bad_centers).status == :inconclusive
    domain = certify_step(e,c,times;tolerance=.03,output_limit=.1)
    @test domain.status == :partial
    @test 0 < domain.valid_until < 100
end

@testset "Memoryless DC feedback need not have finite total energy" begin
    model = RationalScattering(zeros(0,0),zeros(0,1),zeros(1,0),fill(.2,1,1))
    assumptions = rational_family_assumptions(model,model.A,model.B,model.C,fill(.21,1,1);
        sigma=.5,uniform_sigma=.25,provenance="independently known static attenuation")
    @test assumptions.shifted_residual.l2_frobenius == 0.
    data = ScatteringData([0.,1.],fill(complex(.21),1,1,2);radius=1e-14)
    certificate = certify_scattering(data,model,assumptions)
    embedding = embed_environment(model;
        A_le=zeros(0,0),B_b=zeros(0,1),B_u=zeros(0,1),C_a=zeros(1,0),
        D_b=fill(.5,1,1),D_u=ones(1,1),L_y=zeros(1,0),J_y=zeros(1,1),
        K_a=zeros(1,1),K_b=ones(1,1))
    bound = uniform_step_bound(embedding,certificate)
    @test bound.status == :bounded
    @test bound.values.residual_transient_energy == 0.
    @test bound.values.residual_transient_peak == 0.
    actual_a = .2/(1-.5*.21)
    nominal_a = .2/(1-.5*.2)
    @test actual_a != nominal_a
    actual_y,nominal_y = .21*actual_a,.2*nominal_a
    @test abs(actual_y-nominal_y) <= bound.values.model_error
    @test bound.values.model_error <= 1.0001abs(actual_y-nominal_y)
    trace = certify_step(embedding,certificate,[0.,1.,1e300];tolerance=.003)
    @test trace.status == :trusted
    @test verify_certificate(trace)
    @test abs(actual_y-output_ball(trace,1e200).center) <= output_ball(trace,1e200).radius
end

@testset "Nonnormal transient energy survives zero projected initial output" begin
    model = RationalScattering(zeros(0,0),zeros(0,1),zeros(1,0),zeros(1,1))
    assumptions = rational_family_assumptions(model,fill(-1.,1,1),ones(1,1),
        fill(.01,1,1),zeros(1,1);sigma=.5,uniform_sigma=.25,
        provenance="independent dynamic family, different state dimension")
    f = collect(range(0.,2.;length=1001))
    data = ScatteringData(f,reshape([.01/(1+2pi*im*x) for x in f],1,1,:);radius=1e-12)
    certificate = certify_scattering(data,model,assumptions)
    embedding = embed_environment(model;A_le=[-1. 10.;0. -2.],
        B_b=zeros(2,1),B_u=reshape([-10.,2.],2,1),C_a=[1. 0.],
        D_b=zeros(1,1),D_u=zeros(1,1),L_y=zeros(1,2),J_y=zeros(1,1),
        K_a=zeros(1,1),K_b=ones(1,1))
    bound = uniform_step_bound(embedding,certificate;source_voltage=1.)
    @test bound.status == :bounded
    @test all(PEC._iv_exact_zero,embedding.Ca*bound.values.x_dc)
    @test bound.values.nominal_transient_energy >= 10/sqrt(12.)
    @test bound.values.nominal_transient_energy < 1.01*10/sqrt(12.)
    @test assumptions.shifted_residual.l2_frobenius >= .01sqrt(pi/.75)
    @test verify_certificate(bound)
end

@testset "Coupled nonreciprocal multiport DC and transient closure" begin
    a,b,c,d = fill(-1.,1,1),[.5 .2],reshape([.6,.1],2,1),[.05 .02;-.03 .04]
    model = RationalScattering(a,b,c,d)
    cf,df = reshape([.61,.098],2,1),d+[.001 -.0005;.0002 .0003]
    assumptions = rational_family_assumptions(model,a,b,cf,df;
        sigma=.5,uniform_sigma=.25,provenance="independently specified passive nonreciprocal device",
        reciprocal=false)
    physical = RationalScattering(a,b,cf,df)
    f = collect(range(0.,2.;length=1001))
    data = ScatteringData(f,cat([response(physical,2pi*x) for x in f]...;dims=3);radius=1e-8)
    certificate = certify_scattering(data,model,assumptions)
    db,du,kb = [.2 .1;-.05 .3],reshape([1.,.5],2,1),[1. -.4]
    embedding = embed_environment(model;
        A_le=zeros(0,0),B_b=zeros(0,2),B_u=zeros(0,1),C_a=zeros(2,0),
        D_b=db,D_u=du,L_y=zeros(1,0),J_y=zeros(1,1),K_a=zeros(1,2),K_b=kb)
    bound = uniform_step_bound(embedding,certificate)
    @test bound.status == :bounded
    @test bound.values.gamma_infinity > certificate.eta > 0
    times = [collect(0.:.05:30.);1e100]
    trace = certify_step(embedding,certificate,times;tolerance=.05)
    @test trace.status == :trusted
    @test verify_certificate(trace)
    inverse_loop = inv(I-db*df)
    closed_a = only(a+b*inverse_loop*db*cf)
    closed_b = only(b*inverse_loop*du)
    output_c = only(kb*(cf+df*inverse_loop*db*cf))
    output_d = only(kb*df*inverse_loop*du)
    for t in (0.,.01,.5,2.1,10.05,29.3,1e50)
        exact = output_d*.2-output_c*closed_b*.2/closed_a*(-expm1(closed_a*t))
        ball = output_ball(trace,t)
        @test abs(exact-ball.center) <= ball.radius
    end
end

@testset "RLC component boxes can supply optional uniform evidence" begin
    model = rlc_model()
    assumptions = rlc_family_assumptions(model;
        R=(4.995,5.005),L=(1.998e-9,2.002e-9),C=(.4995e-12,.5005e-12),
        sigma=1e10,uniform_sigma=5e9,provenance="independent positive component box")
    @test assumptions.shifted_residual isa ShiftedResidualBound
    @test assumptions.shifted_residual.sigma1 == 5e9
    @test isfinite(assumptions.shifted_residual.l2_frobenius)
    certificate = certify_scattering(synthetic_data(model),model,assumptions)
    embedding = resistive_embedding(model)
    bound = uniform_step_bound(embedding,certificate)
    @test bound.status == :bounded
    @test verify_certificate(bound)
    trace = certify_step(embedding,certificate,[collect(0.:2e-12:2e-9);1e100];tolerance=10.)
    @test trace.status == :trusted
    @test verify_certificate(trace)
    @test abs(.2*50/105-output_ball(trace,1e50).center) <= output_ball(trace,1e50).radius
end

@testset "Aligned residual coordinates preserve the transfer and energy bound" begin
    physical = RationalScattering(fill(-1.,1,1),ones(1,1),fill(.5,1,1),zeros(1,1))
    nominal = RationalScattering([-1. 0.;0. -2.],ones(2,1),[.49 .0001],zeros(1,1))
    a,b,c,a0,b0,c0 = map(PEC.ivmatrix,
        (physical.A,physical.B,physical.C,nominal.A,nominal.B,nominal.C))
    aligned = PEC._aligned_residual_realization(a,b,c,a0,b0,c0)
    @test aligned !== nothing
    ar,br,cr = aligned
    for s in (.1,1.,5.)
        exact = only(BigFloat.(physical.C)*((BigFloat(s)*I-BigFloat.(physical.A))\
            BigFloat.(physical.B))-
            BigFloat.(nominal.C)*((BigFloat(s)*I-BigFloat.(nominal.A))\BigFloat.(nominal.B)))
        enclosed = only(cr*PEC.verified_inverse(interval(s)*PEC._ividentity(3)-ar)*br)
        @test inf(enclosed) <= exact <= sup(enclosed)
    end
    assumptions = rational_family_assumptions(nominal,physical.A,physical.B,physical.C,physical.D;
        sigma=.5,uniform_sigma=.25,provenance="independent lower-dimensional physical family")
    d1,d2 = BigFloat(.5)-BigFloat(.49),-BigFloat(.0001)
    exact_energy = sqrt(big(pi)*(d1^2/BigFloat(.75)+d2^2/BigFloat(1.75)+4d1*d2/BigFloat(2.5)))
    @test exact_energy <= assumptions.shifted_residual.l2_frobenius <= 1.05exact_energy
    @test PEC._aligned_residual_realization(a,b,c,a,b,c) === nothing
    @test PEC._aligned_residual_realization(zeros(40,40),zeros(40,1),zeros(1,40),
        zeros(41,41),zeros(41,1),zeros(1,41)) === nothing
end

@testset "Validated short-time propagation retains a nonnormal nominal trajectory" begin
    fixture = uniform_fixture()
    a,bu = [-1. 12.;0. -2.],reshape([-12.,2.],2,1)
    embedding = Embedding(a,bu,zeros(2,1),zeros(1,2),zeros(1,1),zeros(1,1),
        [1. 0.],zeros(1,1),zeros(1,1);nominal=fixture.model)
    bound = uniform_step_bound(embedding,fixture.certificate;source_voltage=1.)
    @test bound.status == :bounded
    for t in (3.1,7.3,100.)
        enclosed = PEC._uniform_nominal_output(embedding,bound.values,t,1.)
        exact = -12*(exp(-BigFloat(t))-exp(-2BigFloat(t)))
        @test inf(enclosed) <= exact <= sup(enclosed)
        @test sup(enclosed)-inf(enclosed) < 1e-10
    end
end

@testset "Uniform proof cannot silently fall back or evade mutation/replay checks" begin
    missing = uniform_fixture(;evidence=false)
    @test uniform_step_bound(missing.embedding,missing.certificate).status == :inconclusive
    @test certify_step(missing.embedding,missing.certificate,[0.,1.];
        bound_method=:uniform).status == :inconclusive
    @test certify_step(missing.embedding,missing.certificate,[0.,1.];
        tolerance=.1).bound_method == :energy
    @test_throws ArgumentError certify_step(missing.embedding,missing.certificate,[0.,1.];
        bound_method=:wrong)
    fixture = uniform_fixture()
    trace = certify_step(fixture.embedding,fixture.certificate,[0.,.01,.02];tolerance=.03)
    changed = uniform_replace(trace;bound_method=:energy)
    @test !verify_certificate(changed)
    @test_throws UntrustedTimeError output_ball(changed,.01)
    evidence = fixture.assumptions.shifted_residual
    different = ShiftedResidualBound(evidence.sigma1,evidence.l2_frobenius;
        provenance="modified physical provenance")
    modified_certificate = uniform_replace(fixture.certificate;
        assumptions=uniform_assumptions(fixture.assumptions,different))
    changed_evidence = uniform_replace(trace;scattering=modified_certificate)
    @test !verify_certificate(changed_evidence)
    @test_throws UntrustedTimeError output_ball(changed_evidence,.01)
    bound = uniform_step_bound(fixture.embedding,fixture.certificate)
    bound.values.P[1,1] += interval(1.)
    @test !verify_certificate(bound)
    trace.centers[2] += 1.
    @test !verify_certificate(trace)
    @test_throws UntrustedTimeError output_ball(trace,.01)
    unstable = deepcopy(fixture.embedding)
    unstable.A[1,1] = interval(1.)
    @test_throws VerificationError uniform_step_bound(unstable,fixture.certificate)
    declared = Embedding(unstable.A,unstable.Bu,unstable.Bw,unstable.Ca,unstable.Dau,
        unstable.Daw,unstable.Ly,unstable.Jy,unstable.Ky;nominal=fixture.model)
    @test uniform_step_bound(declared,fixture.certificate).status == :inconclusive
end

@testset "Exact common-delay wrapper preserves the uniform proof mode" begin
    fixture = delay_fixture()
    assumptions = uniform_assumptions(fixture.assumptions,
        ShiftedResidualBound(.1,0.;provenance="known identical strictly proper core"))
    trace = certify_matched_delay_step(fixture.data,fixture.model,assumptions,[0.,.1,10.];
        delay_provenance="independently specified exact delay",source_voltage=2.,
        tolerance=1e-9,bound_method=:uniform)
    @test trace.status == :trusted
    @test trace.inner.bound_method == :uniform
    @test verify_certificate(trace)
    @test abs(output_ball(trace,5.).center-1.) <= output_ball(trace,5.).radius
end
