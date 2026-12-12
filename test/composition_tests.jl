using Test
using LinearAlgebra
using IntervalArithmetic
using PortEmbedCertificates

const CPEC = PortEmbedCertificates
isdefined(CPEC,:compose_scattering) ||
    Base.include(CPEC,joinpath(@__DIR__,"..","src","composition.jl"))

composition_replace(object;kwargs...) = typeof(object)(
    (get(kwargs,name,getfield(object,name)) for name in fieldnames(typeof(object)))...)

composition_prior(prior;kwargs...) = ScatteringAssumptions(;
    (name=>get(kwargs,name,getfield(prior,name)) for name in fieldnames(typeof(prior)))...)

struct CompositionJointEmbedding <: CPEC.AbstractMultiEmbedding
    B_u::Matrix{Interval{Float64}}
    L_y::Matrix{Interval{Float64}}
    source_labels::Vector{String}
    source_units::Vector{String}
    output_labels::Vector{String}
    output_units::Vector{String}
    model::RationalScattering
    coupled::NamedTuple
    snapshot::String
end

function CPEC._multi_embedding_digest(e::CompositionJointEmbedding)
    io = IOBuffer()
    for name in fieldnames(typeof(e))
        name == :snapshot && continue
        CPEC._delay_write(io,getfield(e,name))
    end
    bytes2hex(CPEC.sha256(take!(io)))
end

function CPEC._require_multi_identity(e::CompositionJointEmbedding,certificate=nothing)
    CPEC._multi_embedding_digest(e) == e.snapshot ||
        throw(VerificationError("joint test embedding inputs changed"))
    if certificate !== nothing
        CPEC._require_scattering_identity(certificate)
        CPEC.nominal_digest(e.model) == CPEC.nominal_digest(certificate.model) ||
            throw(VerificationError("joint test embedding nominal model differs"))
    end
    nothing
end

function CPEC._multi_projection(e::CompositionJointEmbedding,amplitudes,row)
    v = reshape(interval.(amplitudes),:,1)
    r = e.coupled
    Embedding(r.A,e.B_u*v,r.Bw,r.Ca,r.Dau*v,r.Daw,e.L_y[row:row,:],
        r.Jy[row:row,:]*v,r.Ky[row:row,:];nominal=e.model)
end

function composition_joint_embedding(e::CPEC.MultiEmbedding)
    p,q = size(e.B_u,2),size(e.L_y,1)
    projections = [CPEC._multi_projection(e,[j == s ? 1. : 0. for j in 1:p],row)
        for row in 1:q,s in 1:p]
    r = first(projections)
    coupled = (;A=r.A,Bw=r.Bw,Ca=r.Ca,Daw=r.Daw,
        Dau=hcat((projections[1,s].Dau for s in 1:p)...),
        Jy=[projections[row,s].Jy[1] for row in 1:q,s in 1:p],
        Ky=vcat((projections[row,1].Ky for row in 1:q)...))
    args = (hcat((projections[1,s].Bu for s in 1:p)...),
        vcat((projections[row,1].Ly for row in 1:q)...),
        copy(e.source_labels),copy(e.source_units),copy(e.output_labels),copy(e.output_units),
        deepcopy(e.model),coupled)
    provisional = CompositionJointEmbedding(args...,"")
    CompositionJointEmbedding(args...,CPEC._multi_embedding_digest(provisional))
end

function composition_fixture(;uniform=true)
    static = RationalScattering(zeros(0,0),zeros(0,2),zeros(2,0),
        [.1 .2;.05 -.1];z0=[25.,75.])
    dynamic = RationalScattering(fill(-1.4,1,1),ones(1,1),fill(.3,1,1),
        fill(.05,1,1);z0=90.)
    actual_static = RationalScattering(static.A,static.B,static.C,
        static.D+.001I;z0=static.z0)
    actual_dynamic = RationalScattering(dynamic.A,dynamic.B,fill(.302,1,1),
        fill(.051,1,1);z0=dynamic.z0)
    f_static,f_dynamic = [0.,.0003,.0009,.002],collect(range(0.,.6;length=121))
    data_static = ScatteringData(f_static,
        cat((response(actual_static,2pi*f) for f in f_static)...;dims=3);
        radius=1e-10,z0=static.z0)
    data_dynamic = ScatteringData(f_dynamic,
        cat((response(actual_dynamic,2pi*f) for f in f_dynamic)...;dims=3);
        radius=1e-10,z0=dynamic.z0)
    es = ShiftedResidualBound(.1,0.;provenance="static error has no strictly proper part")
    ed = ShiftedResidualBound(.2,
        sup(interval(.0021)*sqrt(interval(pi)/(interval(1.4)-interval(.2))));
        provenance="explicit first-order residual .002/(s+1.4), bounded with .0021")
    as = ScatteringAssumptions(;sigma=.5,shifted_bound=1.,feedthrough_radius=.0011,
        tail=ResidualTail(0.,1.,1.;starts_at=0.),passive=true,reciprocal=false,
        shifted_residual=uniform ? es : nothing,
        provenance="specified passive nonreciprocal static block with feedthrough error")
    ad = ScatteringAssumptions(;sigma=.4,shifted_bound=1.,feedthrough_radius=.0011,
        tail=ResidualTail(.01,1.,1.;starts_at=0.),passive=true,reciprocal=true,
        shifted_residual=uniform ? ed : nothing,
        provenance="specified passive first-order family and analytic residual tail")
    cs,cd = certify_scattering(data_static,static,as),certify_scattering(data_dynamic,dynamic,ad)
    (;static,dynamic,actual_static,actual_dynamic,cs,cd)
end

function composition_environment(model)
    (;A_le=fill(-2.,1,1),B_b=reshape([.1,-.05,.08],1,3),B_u=fill(.3,1,1),
        C_a=reshape([.1,.2,-.05],3,1),
        D_b=[.15 .02 -.03;.04 -.1 .02;.07 -.02 .2],
        D_u=reshape([.6,-.4,.2],3,1),L_y=fill(.2,1,1),J_y=fill(.01,1,1),
        K_a=reshape([.1,-.05,.02],1,3),K_b=reshape([.3,.2,-.1],1,3))
end

# Independent ordinary-matrix wave elimination and analytic propagation provide
# test oracles only. No package embedding/verified exponential generates truth.
function composition_oracle_realization(fixture,env)
    models = (fixture.actual_static,fixture.actual_dynamic)
    a,b,c,d = (cat((getfield(m,name) for m in models)...;dims=(1,2))
        for name in (:A,:B,:C,:D))
    nl,nn,m = size(env.A_le,1),size(a,1),size(d,1)
    invloop = inv(Matrix{Float64}(I,m,m)-env.D_b*d)
    incident = invloop*[env.C_a env.D_b*c]
    drive = invloop*env.D_u
    coupling = [env.B_b*d;b]
    A = [env.A_le env.B_b*c;zeros(nn,nl) a]+coupling*incident
    B = [env.B_u;zeros(nn,size(env.B_u,2))]+coupling*drive
    C = [env.L_y zeros(size(env.L_y,1),nn)]+
        env.K_a*incident+env.K_b*([zeros(m,nl) c]+d*incident)
    D = env.J_y+env.K_a*drive+env.K_b*d*drive
    (;A,B,C,D)
end

function composition_step_value(r,time,voltage=.2)
    steady = -(r.A\r.B)*voltage
    r.C*(steady-exp(r.A*time)*steady)+r.D*voltage
end

function composition_wave_value(r,source,time;side=:right)
    n = size(r.A,1)
    state = zeros(n)
    flow = [r.A r.B zeros(n,1);zeros(1,n+1) ones(1,1);zeros(1,n+2)]
    for j in eachindex(source.knots)
        lo = source.knots[j]
        time <= lo && break
        hi = j == length(source.knots) ? time : min(time,source.knots[j+1])
        slope = j == length(source.knots) ? 0. :
            (source.left[j+1]-source.right[j])/(source.knots[j+1]-lo)
        state = (exp(flow*(hi-lo))*[state;source.right[j];slope])[1:n]
        hi == time && break
    end
    j = findlast(k -> k <= time,source.knots)
    u = if time == source.knots[j]
        side == :left ? source.left[j] : source.right[j]
    elseif j == length(source.knots)
        source.right[j]
    else
        source.right[j]+(source.left[j+1]-source.right[j])*
            (time-source.knots[j])/(source.knots[j+1]-source.knots[j])
    end
    (r.C*state+r.D*u)[1]
end

@testset "Exact direct sums retain measured evidence, coordinates and references" begin
    f = composition_fixture()
    @test f.cs.status == f.cd.status == :bounded
    names = ["static nonreciprocal","dynamic"]
    c = CPEC.compose_scattering((f.cs,f.cd);labels=names)
    @test c isa CPEC.AbstractScatteringCertificate
    @test c isa CPEC.CompositeScatteringCertificate
    @test !hasproperty(c,:data) && !hasproperty(c,:assumptions)
    @test c.labels == names
    @test c.port_ranges == [1:2,3:3]
    @test c.state_ranges == [1:0,1:1]
    @test c.port_labels == ["static nonreciprocal:p1","static nonreciprocal:p2","dynamic:p1"]
    @test c.state_labels == ["dynamic:x1"]
    @test c.model.z0 == [25.,75.,90.]
    @test c.model.A == f.dynamic.A
    @test c.model.B == [0. 0. 1.]
    @test c.model.C == [0.;0.;.3;;]
    @test c.model.D == cat(f.static.D,f.dynamic.D;dims=(1,2))
    @test c.model.D != transpose(c.model.D)
    for omega in (0.,.123,3.8,100.)
        @test response(c.model,omega) ≈
            cat(response(f.static,omega),response(f.dynamic,omega);dims=(1,2))
    end
    for (stored,input) in zip(c.certificates,(f.cs,f.cd))
        @test stored.data.frequency_hz == input.data.frequency_hz
        @test stored.data.s == input.data.s
        @test stored.data.radius == input.data.radius
        @test stored.data.z0 == input.data.z0
        @test stored.assumptions == input.assumptions
        @test stored.model.A !== input.model.A
        @test stored.data.s !== input.data.s
        @test stored.model.z0 !== input.model.z0
        @test verify_certificate(stored)
    end
    @test c.gamma2 == max(f.cs.gamma2,f.cd.gamma2)
    @test c.gamma21 == max(f.cs.gamma21,f.cd.gamma21)
    @test c.eta == max(f.cs.eta,f.cd.eta)
    @test CPEC._dc_residual_bound(c) ==
        max(CPEC._dc_residual_bound(f.cs),CPEC._dc_residual_bound(f.cd))
    @test c.sigma == .4
    @test c.shifted_residual.sigma1 == .1
    expected_energy = sqrt(sum(BigFloat(CPEC._shifted_residual(child).l2_frobenius)^2
        for child in c.certificates))
    @test expected_energy <= BigFloat(c.shifted_residual.l2_frobenius)
    @test c.shifted_residual.l2_frobenius <= 1.000001Float64(expected_energy)
    @test verify_certificate(c)
    @test CPEC._replay_scattering(c).snapshot == c.snapshot
    names[1] = "changed caller array"
    f.cs.data.s[1] += .1
    @test c.labels[1] == "static nonreciprocal"
    @test verify_certificate(c)
    @test !verify_certificate(f.cs)

    f = composition_fixture()
    nested = CPEC.compose_scattering([CPEC.compose_scattering([f.cs]),f.cd];
        labels=["nested static","dynamic"],port_labels=["a","b","c"],state_labels=["q"])
    @test verify_certificate(nested)
    @test nested.port_labels == ["a","b","c"]
    @test nested.model.z0 == [25.,75.,90.]
    @test nested.model.D == c.model.D
    @test CPEC._replay_scattering(nested).snapshot == nested.snapshot
    static = CPEC.compose_scattering([f.cs,f.cs])
    @test size(static.model.A) == (0,0)
    @test size(static.model.B) == (0,4)
    @test size(static.model.C) == (4,0)
    @test isempty(static.state_labels)
    @test verify_certificate(static)
end

@testset "Abstract multi-embedding consumes coupled projections without wave-environment fields" begin
    f = composition_fixture()
    c = CPEC.compose_scattering([f.cs,f.cd])
    env = merge(composition_environment(c.model),
        (;B_u=[.3 -.1],D_u=[.6 .1;-.4 .2;.2 -.2],
            L_y=[.2;-.1;;],J_y=[.01 .02;-.02 .01],
            K_a=[.1 -.05 .02;-.1 .03 .08],K_b=[.3 .2 -.1;.1 -.2 .05]))
    standard = CPEC.embed_multi_environment(c.model;env...,
        source_units=["V","A"],output_units=["V","A"])
    joint = composition_joint_embedding(standard)
    @test standard isa CPEC.AbstractMultiEmbedding
    @test joint isa CPEC.AbstractMultiEmbedding
    @test !hasproperty(joint,:D_b) && !hasproperty(joint,:D_u) && !hasproperty(joint,:A_le)
    oracle = composition_oracle_realization(f,env)
    times,amplitudes = collect(0.:.05:1.),[.2,-.1]
    for method in (:energy,:uniform)
        trace = CPEC.certify_multi_step(joint,c,times;
            source_amplitudes=amplitudes,tolerances=[.03,.03],bound_method=method)
        @test trace.status == :trusted
        @test trace.embedding === joint
        @test verify_certificate(trace)
        baseline = CPEC.certify_multi_step(standard,c,times;
            source_amplitudes=amplitudes,tolerances=[.03,.03],bound_method=method)
        @test trace.centers ≈ baseline.centers
        for time in (.013,.475,.99,1.)
            ball = output_ball(trace,time)
            @test ball.labels == joint.output_labels && ball.units == joint.output_units
            @test all(abs.(vec(composition_step_value(oracle,time,amplitudes))-ball.center) .<= ball.radius)
        end
        for field in (:B_u,:L_y,:source_labels,:source_units,:output_labels,:output_units)
            bad = deepcopy(trace)
            values = getfield(bad.embedding,field)
            values[1] = values[1] isa String ? "changed" : values[1]+interval(.01)
            @test !verify_certificate(bad)
            @test_throws UntrustedTimeError output_ball(bad,.025)
        end
    end
end

@testset "Shifted energy and pointwise bounds follow direct-sum rather than independence rules" begin
    f = composition_fixture()
    evidence = ShiftedResidualBound(.12,f.cd.assumptions.shifted_residual.l2_frobenius;
        provenance="same analytic residual, norm safely retained on an inward line")
    prior = composition_prior(f.cd.assumptions;feedthrough_radius=.0022,
        shifted_residual=evidence)
    other = certify_scattering(f.cd.data,f.cd.model,prior)
    @test other.status == :bounded
    c = CPEC.compose_scattering([f.cd,other])
    @test c.gamma2 == max(f.cd.gamma2,other.gamma2)
    @test c.gamma21 == max(f.cd.gamma21,other.gamma21)
    @test c.eta == .0022
    @test c.shifted_residual.sigma1 == .12
    energy = sqrt(BigFloat(f.cd.assumptions.shifted_residual.l2_frobenius)^2+
        BigFloat(evidence.l2_frobenius)^2)
    @test energy <= BigFloat(c.shifted_residual.l2_frobenius)
    @test c.shifted_residual.l2_frobenius <= 1.000001Float64(energy)
    @test c.shifted_residual.l2_frobenius > max(
        f.cd.assumptions.shifted_residual.l2_frobenius,evidence.l2_frobenius)
    @test verify_certificate(c)
    for omega in (0.,.5,2.,5.)
        actual = cat(response(f.actual_dynamic,omega),response(f.actual_dynamic,omega);
            dims=(1,2))
        @test opnorm(actual-response(c.model,omega)) <= c.gamma2
    end
    # Both channels can peak coherently. The input energies, not probabilities,
    # add; a Euclidean output bound still needs only the largest child gain.
    for a1 in (0.,.2,1.),a2 in (0.,-.7,2.)
        output_squared = (.7a1)^2+(.4a2)^2
        @test output_squared <= max(.7,.4)^2*(a1^2+a2^2)+eps()
    end
end

@testset "Composition refuses failed evidence instead of fabricating data" begin
    f = composition_fixture()
    @test_throws ArgumentError CPEC.compose_scattering([])
    @test_throws ArgumentError CPEC.compose_scattering([f.dynamic])
    @test_throws DimensionMismatch CPEC.compose_scattering([f.cs,f.cd];labels=["one"])
    for labels in (["same","same"],["ok"," "],["ok",3],"text")
        @test_throws ArgumentError CPEC.compose_scattering([f.cs,f.cd];labels)
    end
    @test_throws DimensionMismatch CPEC.compose_scattering([f.cs];port_labels=["one"])
    @test_throws ArgumentError CPEC.compose_scattering([f.cs];port_labels=["x","x"])
    @test_throws DimensionMismatch CPEC.compose_scattering([f.cd];state_labels=String[])
    missing = ScatteringAssumptions(;sigma=.4,shifted_bound=1.,provenance="no tail supplied")
    failed = certify_scattering(f.cd.data,f.cd.model,missing)
    @test failed.status == :inconclusive
    @test_throws VerificationError CPEC.compose_scattering([f.cs,failed])
    modified = deepcopy(f.cd)
    modified.data.s[1] += .01
    @test_throws VerificationError CPEC.compose_scattering([modified])
    forged = ScatteringCertificate(:bounded,f.cd.reason,0.,0.,0.,f.cd.envelope,
        f.cd.assumptions,f.cd.data,f.cd.model)
    @test !verify_certificate(forged)
    @test_throws VerificationError CPEC.compose_scattering([forged])
end

@testset "One shared reflected environment closes the whole composite residual" begin
    f = composition_fixture()
    c = CPEC.compose_scattering([f.cs,f.cd];labels=["S","H"])
    env = composition_environment(c.model)
    e = embed_environment(c.model;env...)
    oracle = composition_oracle_realization(f,env)
    times = collect(0.:.05:2.)
    for method in (:energy,:uniform,:auto)
        trace = certify_step(e,c,times;tolerance=.03,bound_method=method)
        @test trace.status == :trusted
        @test trace.bound_method == (method == :auto ? :uniform : method)
        @test trace.scattering isa CPEC.CompositeScatteringCertificate
        @test verify_certificate(trace)
        for t in (0.,.013,.475,1.725,2.)
            ball = output_ball(trace,t)
            @test abs(composition_step_value(oracle,t)[1]-ball.center) <= ball.radius
        end
    end
    uniform = uniform_step_bound(e,c)
    @test uniform.status == :bounded
    @test verify_certificate(uniform)
    @test uniform.values.dc_residual_bound <= c.dc_residual_bound
    @test_throws UntrustedTimeError output_ball(uniform,1.)
    long = certify_step(e,c,[0.,.05,.1,.2,1.,10.,1e6];tolerance=.1,bound_method=:uniform)
    @test long.status == :trusted
    @test verify_certificate(long)
    @test abs(composition_step_value(oracle,1e6)[1]-output_ball(long,1e6).center) <=
        output_ball(long,1e6).radius

    mixed = CPEC.compose_scattering([f.cs,composition_fixture(;uniform=false).cd])
    @test mixed.shifted_residual === nothing
    mixed_e = embed_environment(mixed.model;env...)
    auto = certify_step(mixed_e,mixed,times;tolerance=.03)
    @test auto.status == :trusted && auto.bound_method == :energy
    @test verify_certificate(auto)
    refused = certify_step(mixed_e,mixed,times;tolerance=.03,bound_method=:uniform)
    @test refused.status == :inconclusive && refused.bound_method == :uniform
    @test uniform_step_bound(mixed_e,mixed).status == :inconclusive

    static = CPEC.compose_scattering([f.cs,f.cs])
    m = size(static.model.D,1)
    reflection = fill(.03,m,m)
    drive = reshape([1.,-.5,.25,-.2],m,1)
    observation = reshape([1.,.2,-.3,.1],1,m)
    se = embed_environment(static.model;A_le=zeros(0,0),B_b=zeros(0,m),B_u=zeros(0,1),
        C_a=zeros(m,0),D_b=reflection,D_u=drive,L_y=zeros(1,0),J_y=zeros(1,1),
        K_a=zeros(1,m),K_b=observation)
    st = certify_step(se,static,[0.,1.,1e4];tolerance=.03,bound_method=:uniform)
    @test st.status == :trusted
    @test verify_certificate(st)
    actual_d = cat(f.actual_static.D,f.actual_static.D;dims=(1,2))
    actual_y = (observation*actual_d*((I-reflection*actual_d)\drive)*.2)[1]
    @test abs(actual_y-output_ball(st,500.).center) <= output_ball(st,500.).radius

    source = CPEC.ScalarWaveform([0.,.5,1.,1.5,2.],
        [0.,.15,-.1,.05,0.],[.05,-.05,.1,.05,0.])
    wave = CPEC.certify_waveform(e,c,source,times;
        left_centers=[composition_wave_value(oracle,source,t;side=:left) for t in times],
        right_centers=[composition_wave_value(oracle,source,t) for t in times],tolerance=.03)
    @test wave.status == :trusted
    @test verify_certificate(wave)
    for t in (0.,.013,.5,.725,1.,1.63,2.),side in (:left,:right)
        ball = output_ball(wave,t;side)
        @test abs(composition_wave_value(oracle,source,t;side)-ball.center) <= ball.radius
    end

    multi_env = merge(env,(;B_u=[.3 -.1],D_u=[.6 .1;-.4 .2;.2 -.2],
        L_y=[.2;-.1;;],J_y=[.01 .02;-.02 .01],
        K_a=[.1 -.05 .02;-.1 .03 .08],K_b=[.3 .2 -.1;.1 -.2 .05]))
    me = CPEC.embed_multi_environment(c.model;multi_env...,
        source_units=["V","A"],output_units=["V","A"])
    amplitudes = [.2,-.1]
    mr = composition_oracle_realization(f,multi_env)
    for method in (:energy,:uniform)
        vector = CPEC.certify_multi_step(me,c,times;
            source_amplitudes=amplitudes,tolerances=[.03,.03],bound_method=method)
        @test vector.status == :trusted
        @test verify_certificate(vector)
        for t in (.013,.475,1.73,2.)
            ball = output_ball(vector,t)
            @test all(abs.(vec(composition_step_value(mr,t,amplitudes))-ball.center) .<= ball.radius)
        end
        for target in (:root,:component)
            bad = deepcopy(vector)
            child = target == :root ? bad.scattering : bad.components[1].scattering
            child.certificates[2].data.s[1] += .01
            @test !verify_certificate(bad)
            @test_throws UntrustedTimeError output_ball(bad,.025)
        end
    end
end

@testset "Composite inputs, children, metadata and proof queries fail closed" begin
    f = composition_fixture()
    c = CPEC.compose_scattering([f.cs,f.cd])
    e = embed_environment(c.model;composition_environment(c.model)...)
    times = [0.,.05,.1]
    trace = certify_step(e,c,times;tolerance=.03,bound_method=:energy)
    @test trace.status == :trusted
    mutations = [
        x -> (x.certificates[1].data.s[1] += .01),
        x -> (x.certificates[2].data.frequency_hz[2] += .00001),
        x -> (x.certificates[2].data.radius[1] += .001),
        x -> (x.certificates[1].data.z0[1] += 1.),
        x -> (x.certificates[2].model.A[1] -= .1),
        x -> (x.certificates[2].model.B[1] += .1),
        x -> (x.certificates[2].model.C[1] += .1),
        x -> (x.certificates[1].model.D[1] += .01),
        x -> (x.certificates[1].model.z0[1] += 1.),
        x -> (x.certificates[2] = composition_replace(x.certificates[2];gamma2=.1)),
        x -> (x.certificates[2] = composition_replace(x.certificates[2];gamma21=.1)),
        x -> (x.certificates[2] = composition_replace(x.certificates[2];eta=.1)),
        x -> (x.certificates[2] = composition_replace(x.certificates[2];reason="changed")),
        x -> (x.certificates[2] = composition_replace(x.certificates[2];status=:inconclusive)),
        x -> (x.certificates[2] = composition_replace(x.certificates[2];snapshot="changed")),
        x -> (x.certificates[2].envelope[1] += .001),
        x -> (x.certificates[2] = composition_replace(x.certificates[2];
            assumptions=composition_prior(x.certificates[2].assumptions;provenance="changed"))),
        x -> (x.certificates[2] = composition_replace(x.certificates[2];
            assumptions=composition_prior(x.certificates[2].assumptions;sigma=.3))),
        x -> (x.certificates[2] = composition_replace(x.certificates[2];
            assumptions=composition_prior(x.certificates[2].assumptions;
                tail=ResidualTail(.02,1.,1.;starts_at=0.)))),
        x -> (x.certificates[2] = composition_replace(x.certificates[2];
            assumptions=composition_prior(x.certificates[2].assumptions;
                shifted_residual=ShiftedResidualBound(.15,.01;provenance="changed")))),
        x -> reverse!(x.certificates),
        x -> (x.labels[1] = "renamed"),
        x -> reverse!(x.port_labels),
        x -> (x.state_labels[1] = "new state name"),
        x -> (x.port_ranges[1] = 2:3),
        x -> (x.state_ranges[1] = 7:6),
        x -> reverse!(x.model.z0),
        x -> (x.model.D[1,3] = .01),
        x -> (x.model.A[1] -= .1),
    ]
    for mutate in mutations
        bad = deepcopy(trace)
        mutate(bad.scattering)
        @test !verify_certificate(bad.scattering)
        @test !verify_certificate(bad)
        @test_throws VerificationError CPEC._replay_scattering(bad.scattering)
        @test_throws VerificationError certify_step(e,bad.scattering,times;tolerance=.03)
        @test_throws UntrustedTimeError output_ball(bad,.025)
    end
    for field in (:gamma2,:gamma21,:eta,:sigma,:dc_residual_bound)
        changed = composition_replace(c;Dict(field=>getfield(c,field)+.01)...)
        forged = composition_replace(changed;snapshot=CPEC.scattering_digest(changed))
        @test !verify_certificate(forged)
        @test_throws VerificationError CPEC._replay_scattering(forged)
    end
    source = CPEC.ScalarWaveform([0.,.1],[.1,.1])
    wave = CPEC.certify_waveform(e,c,source,times;
        left_centers=[0.,0.,0.],right_centers=[0.,0.,0.],tolerance=.1)
    @test wave.status == :trusted
    badwave = deepcopy(wave)
    badwave.scattering.labels[1] = "changed"
    @test !verify_certificate(badwave)
    @test_throws UntrustedTimeError output_ball(badwave,.025)
    bound = uniform_step_bound(e,c)
    badbound = deepcopy(bound)
    badbound.scattering.certificates[1].data.s[1] += .01
    @test !verify_certificate(badbound)
end
