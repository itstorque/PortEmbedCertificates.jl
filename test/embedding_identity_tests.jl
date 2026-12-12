using Test
using IntervalArithmetic
using PortEmbedCertificates

const NBC = PortEmbedCertificates

function nb_static(d; z0=1.)
    m = size(d,1)
    RationalScattering(zeros(0,0),zeros(0,m),zeros(m,0),d;z0)
end

function nb_certificate(model)
    frequencies = [0.,1e-4,2e-4]
    samples = cat((response(model,2pi*f) for f in frequencies)...;dims=3)
    data = ScatteringData(frequencies,samples;radius=1e-13,z0=model.z0)
    priors = ScatteringAssumptions(;sigma=.25,shifted_bound=1.,
        feedthrough_radius=0.,tail=ResidualTail(0.,1.,1.;starts_at=0.),
        shifted_residual=ShiftedResidualBound(.125,0.;
            provenance="synthetic physical and nominal cores are identical"),
        provenance="independently specified exact static physical realization")
    certificate = certify_scattering(data,model,priors)
    @test certificate.status == :bounded
    certificate
end

function nb_reconstruct(record; kwargs...)
    typeof(record)((get(kwargs,name,getfield(record,name))
        for name in fieldnames(typeof(record)))...)
end

@testset "Embeddings bind exact nominal realizations and port coordinates" begin
    model = nb_static(fill(0.,1,1))
    certificate = nb_certificate(model)
    embedding = embed_environment(model;terminal_environment(model)...)
    @test embedding.nominal_snapshot == NBC.nominal_digest(model)
    @test NBC._embedding_identity_matches(embedding,certificate)
    same = nb_certificate(deepcopy(model))
    @test NBC._embedding_identity_matches(embedding,same)
    dynamic = RationalScattering(fill(-1.,1,1),ones(1,1),fill(.2,1,1),zeros(1,1);z0=1.)
    for field in (:A,:B,:C,:D,:z0)
        changed = deepcopy(dynamic)
        getfield(changed,field)[1] += .01
        @test NBC.nominal_digest(changed) != NBC.nominal_digest(dynamic)
    end

    wrong = nb_static(fill(.5,1,1))
    wrong_embedding = embed_environment(wrong;terminal_environment(wrong)...)
    for mode in (:energy,:uniform)
        @test_throws VerificationError certify_step(wrong_embedding,certificate,[0.,.125,.25];
            centers=fill(.15,3),tolerance=.001,bound_method=mode)
    end
    @test_throws VerificationError uniform_step_bound(wrong_embedding,certificate)

    stale = nb_static(fill(.5,1,1))
    stale_embedding = embed_environment(stale;terminal_environment(stale)...)
    stale.D[1] = 0.
    fresh = nb_certificate(stale)
    @test_throws VerificationError certify_step(stale_embedding,fresh,[0.,.125,.25])
    @test_throws VerificationError uniform_step_bound(stale_embedding,fresh)

    for mode in (:energy,:uniform)
        trace = certify_step(embedding,certificate,[0.,.125,.25];
            centers=fill(.1,3),tolerance=.001,bound_method=mode)
        @test trace.status == :trusted
        @test verify_certificate(trace)
        ball = output_ball(trace,.125)
        @test abs(ball.center-.1) <= ball.radius
        forged = nb_reconstruct(trace;embedding=wrong_embedding)
        forged = nb_reconstruct(forged;snapshot=NBC.trace_digest(forged))
        @test !verify_certificate(forged)
        @test_throws UntrustedTimeError output_ball(forged,.125)
    end

    referenced = nb_static([.1 .2;.3 .0];z0=[1.,2.])
    referenced_embedding = embed_environment(referenced;terminal_environment(referenced)...)
    reordered = nb_static(referenced.D;z0=[2.,1.])
    reordered_certificate = nb_certificate(reordered)
    @test_throws VerificationError certify_step(referenced_embedding,reordered_certificate,[0.,1.])
    permuted = nb_static(referenced.D[[2,1],[2,1]];z0=referenced.z0)
    @test NBC.nominal_digest(referenced) != NBC.nominal_digest(permuted)
end

@testset "Unbound and modified reductions cannot issue or replay proofs" begin
    model = nb_static(fill(0.,1,1))
    certificate = nb_certificate(model)
    embedding = embed_environment(model;terminal_environment(model)...)
    matrices = [getfield(embedding,name) for name in
        (:A,:Bu,:Bw,:Ca,:Dau,:Daw,:Ly,:Jy,:Ky)]
    unbound = Embedding(matrices...)
    @test_throws VerificationError certify_step(unbound,certificate,[0.,1.])
    @test_throws VerificationError uniform_step_bound(unbound,certificate)
    @test_throws ArgumentError Embedding(matrices...;nominal=true)
    @test_throws DimensionMismatch Embedding(matrices...;nominal=nb_static(zeros(2,2)))
    declared = Embedding(matrices...;nominal=model)
    @test verify_certificate(certify_step(declared,certificate,[0.,1.];tolerance=.01))
    changed = deepcopy(embedding)
    changed.Jy[1] += interval(.1)
    @test_throws VerificationError certify_step(changed,certificate,[0.,1.])
    @test_throws VerificationError uniform_step_bound(changed,certificate)
    trace = certify_step(embedding,certificate,[0.,1.];tolerance=.01)
    trace.embedding.Jy[1] += interval(.1)
    @test !verify_certificate(trace)
    @test_throws UntrustedTimeError output_ball(trace,.5)
end
