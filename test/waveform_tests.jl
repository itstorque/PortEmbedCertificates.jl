using Test
using LinearAlgebra
using IntervalArithmetic
using PortEmbedCertificates

const WPEC = PortEmbedCertificates

waveform_contains(enclosure,value) = BigFloat(inf(enclosure)) <= value <= BigFloat(sup(enclosure))

function waveform_fixture(;static=false,reflection=.5)
    model = static ?
        RationalScattering(zeros(0,0),zeros(0,1),zeros(1,0),fill(.2,1,1)) :
        RationalScattering(fill(-1.,1,1),ones(1,1),fill(.5,1,1),zeros(1,1))
    family_c = static ? model.C : fill(interval(.509,.511),1,1)
    family_d = static ? fill(interval(.209,.211),1,1) : model.D
    assumptions = rational_family_assumptions(model,model.A,model.B,family_c,family_d;
        sigma=.5,provenance="independently specified scalar attenuation family")
    f = static ? collect(range(0.,.2;length=201)) : collect(range(0.,2.;length=1001))
    measured = static ? fill(complex(.21),1,1,length(f)) :
        reshape([.51/(1+2pi*im*x) for x in f],1,1,:)
    data = ScatteringData(f,measured;radius=static ? 1e-12 : .0002)
    certificate = certify_scattering(data,model,assumptions)
    embedding = embed_environment(model;
        A_le=zeros(0,0),B_b=zeros(0,1),B_u=zeros(0,1),C_a=zeros(1,0),
        D_b=fill(reflection,1,1),D_u=ones(1,1),L_y=zeros(1,0),J_y=zeros(1,1),
        K_a=zeros(1,1),K_b=ones(1,1))
    (;model,data,assumptions,certificate,embedding)
end

# Independent closed-form scalar convolution; no package exponential, Gramian,
# source evaluator, or nominal propagation is used to generate these centers.
function waveform_scalar_oracle(source,time;gain=.5,reflection=.5,feedthrough=0.,
                                static=false,side=:right)
    setprecision(BigFloat,256) do
        t = BigFloat(time)
        r,d,k = BigFloat(reflection),BigFloat(feedthrough),BigFloat(gain)
        scale = inv(1-r*d)
        lambda = 1-scale*r*k
        x = BigFloat(0)
        for j in eachindex(source.knots)
            lo = BigFloat(source.knots[j])
            t <= lo && break
            hi = j == length(source.knots) ? t : min(t,BigFloat(source.knots[j+1]))
            h = hi-lo
            u = BigFloat(source.right[j])
            slope = j == length(source.knots) ? BigFloat(0) :
                (BigFloat(source.left[j+1])-u)/
                (BigFloat(source.knots[j+1])-lo)
            decay = exp(-lambda*h)
            area = -expm1(-lambda*h)/lambda
            x = decay*x+scale*(u*area+slope*(h/lambda-area/lambda))
            hi == t && break
        end
        index = findlast(knot -> knot <= time,source.knots)
        u = if source.knots[index] == time
            BigFloat(side === :left ? source.left[index] : source.right[index])
        elseif index == length(source.knots)
            BigFloat(source.right[end])
        else
            a = (t-BigFloat(source.knots[index]))/
                (BigFloat(source.knots[index+1])-BigFloat(source.knots[index]))
            (1-a)*BigFloat(source.right[index])+a*BigFloat(source.left[index+1])
        end
        static ? scale*d*u : scale*k*x+scale*d*u
    end
end

function waveform_centers(source,times;kwargs...)
    left = [Float64(waveform_scalar_oracle(source,t;side=:left,kwargs...)) for t in times]
    right = [Float64(waveform_scalar_oracle(source,t;side=:right,kwargs...)) for t in times]
    (;left_centers=left,right_centers=right)
end

@testset "Scalar waveform evidence is immutable and sides are explicit" begin
    knots,left,right = [0.,1.,2.],[0.,2.,-1.],[2.,-1.,0.]
    source = WPEC.ScalarWaveform(knots,left,right)
    knots[2],left[2],right[1] = .5,99.,99.
    @test source.knots == (0.,1.,2.)
    @test source.left == (0.,2.,-1.)
    @test source.right == (2.,-1.,0.)
    @test_throws MethodError setindex!(source.right,1.,1)
    @test WPEC.source_value(source,-1.) == 0.
    @test WPEC.source_value(source,0.;side=:left) == 0.
    @test WPEC.source_value(source,0.) == 2.
    @test WPEC.source_value(source,.5) == 2.
    @test WPEC.source_value(source,1.;side=:left) == 2.
    @test WPEC.source_value(source,1.) == -1.
    @test WPEC.source_value(source,2.;side=:left) == -1.
    @test WPEC.source_value(source,2.) == 0.
    @test WPEC.source_value(source,3.) == 0.
    ramp = WPEC.ScalarWaveform([0.,1.,2.],[0.,2.,0.])
    @test WPEC.source_value(ramp,.25) == .5
    @test WPEC.source_value(ramp,1.;side=:left) == WPEC.source_value(ramp,1.)
    for (t,l,r) in (([0.],[0.],[0.]),([1.,2.],[0.,0.],[0.,0.]),
                     ([0.,0.],[0.,0.],[0.,0.]),([0.,Inf],[0.,0.],[0.,0.]),
                     ([0.,1.],[1.,0.],[0.,0.]),([0.,1.],[0.,0.],[0.,NaN]))
        @test_throws ArgumentError WPEC.ScalarWaveform(t,l,r)
    end
    @test_throws DimensionMismatch WPEC.ScalarWaveform([0.,1.],[0.],[0.,0.])
    @test_throws ArgumentError WPEC.ScalarWaveform([0.,1.],["bad","values"])
    @test_throws ArgumentError WPEC.ScalarWaveform(Any[0.,1//3],[0.,0.])
    @test_throws ArgumentError WPEC.source_value(ramp,Inf)
    @test_throws ArgumentError WPEC.source_value(ramp,big"0.1")
    @test_throws ArgumentError WPEC.source_value(ramp,.5;side=:middle)
end

@testset "Reflected continuous ramps enclose independent analytical truth" begin
    fixture = waveform_fixture()
    @test fixture.certificate.status === :bounded
    source = WPEC.ScalarWaveform([0.,1.,2.,3.,4.],[0.,.3,-.2,.1,0.])
    times = collect(0.:.05:6.)
    centers = waveform_centers(source,times)
    trace = WPEC.certify_waveform(fixture.embedding,fixture.certificate,source,times;
        centers...,tolerance=.03)
    @test trace.status === :trusted
    @test trace.valid_until == 6.
    @test verify_certificate(trace)
    @test all(>=(0),trace.source_energy)
    @test trace.source_slopes[1] >= .3
    for time in (0.,.013,.55,.999,1.,1.125,2.,2.78,4.,5.99,6.)
        for side in (:left,:right)
            actual = waveform_scalar_oracle(source,time;gain=.51,side)
            ball = output_ball(trace,time;side)
            @test abs(actual-BigFloat(ball.center)) <= BigFloat(ball.radius)
            @test ball.radius <= trace.tolerance
            @test waveform_contains(output_interval(trace,time;side),actual)
        end
    end
    @test maximum(trace.numerical_left) < 1e-10
    @test maximum(trace.numerical_right) < 1e-10
    @test_throws UntrustedTimeError output_ball(trace,nextfloat(6.))
    @test_throws ArgumentError output_ball(trace,big"0.1")
    @test_throws ArgumentError output_ball(trace,.5;side=:middle)
    @test output_ball(trace,BigFloat(.5)).radius == output_ball(trace,.5).radius

    tight = WPEC.certify_waveform(fixture.embedding,fixture.certificate,source,times;
        centers...,tolerance=1e-8)
    @test tight.status === :inconclusive
    @test !verify_certificate(tight)
    @test_throws UntrustedTimeError output_ball(tight,.5)
    bad = WPEC.certify_waveform(fixture.embedding,fixture.certificate,source,times;
        left_centers=centers.left_centers .+ 1.,right_centers=centers.right_centers .+ 1.,
        tolerance=.03)
    @test bad.status === :inconclusive
end

@testset "Five signed pulses use finite source energy, not persistent step balls" begin
    fixture = waveform_fixture()
    source = WPEC.ScalarWaveform(collect(0.:1.:10.),
        [0.,.2,0.,-.3,0.,.4,0.,-.2,0.,.1,0.],
        [.2,0.,-.3,0.,.4,0.,-.2,0.,.1,0.,0.])
    times = collect(0.:.1:15.)
    trace = WPEC.certify_waveform(fixture.embedding,fixture.certificate,source,times;
        waveform_centers(source,times)...,tolerance=.03)
    @test trace.status === :trusted
    @test verify_certificate(trace)
    @test .34 <= trace.source_energy[end] < .34000000000001
    tail = searchsortedfirst(times,10.):length(times)
    @test all(==(trace.source_energy[first(tail)]),trace.source_energy[tail])
    @test all(==(trace.model_radii[first(tail)]),trace.model_radii[tail])
    for time in (.011,.99,1.,1.001,2.4,3.,4.01,5.,6.8,7.,8.4,9.,12.12,15.)
        for side in (:left,:right)
            ball = output_ball(trace,time;side)
            actual = waveform_scalar_oracle(source,time;gain=.51,side)
            @test abs(actual-BigFloat(ball.center)) <= BigFloat(ball.radius)
        end
    end
end

@testset "Static feedthrough jumps and CLOSED endpoint guards" begin
    fixture = waveform_fixture(;static=true)
    source = WPEC.ScalarWaveform([0.,1.,2.],[0.,-2.,3.],[-2.,3.,0.])
    times = collect(0.:.1:3.)
    centers = waveform_centers(source,times;static=true,feedthrough=.2)
    trace = WPEC.certify_waveform(fixture.embedding,fixture.certificate,source,times;
        centers...,tolerance=.15)
    @test trace.status === :trusted
    @test verify_certificate(trace)
    @test all(iszero,trace.interpolation_radii)
    @test output_ball(trace,0.;side=:left).center == 0.
    @test output_ball(trace,0.).center != 0.
    @test output_ball(trace,1.;side=:left).center < 0.
    @test output_ball(trace,1.).center > 0.
    @test output_ball(trace,2.;side=:left).center > 0.
    @test output_ball(trace,2.).center == 0.
    for time in (0.,.012,1.,1.001,2.,2.6,3.)
        for side in (:left,:right)
            actual = waveform_scalar_oracle(source,time;static=true,feedthrough=.21,side)
            ball = output_ball(trace,time;side)
            @test abs(actual-BigFloat(ball.center)) <= BigFloat(ball.radius)
        end
    end
    endpoint = WPEC.ScalarWaveform([0.,1.],[0.,.1],[.1,10.])
    short_times = [0.,.5,1.]
    closed = WPEC.certify_waveform(fixture.embedding,fixture.certificate,endpoint,short_times;
        waveform_centers(endpoint,short_times;static=true,feedthrough=.2)...,tolerance=.05)
    @test closed.status === :partial
    @test closed.valid_until == .5
    @test closed.right_radii[end] > closed.tolerance
    @test_throws UntrustedTimeError output_ball(closed,1.;side=:left)
    @test_throws UntrustedTimeError output_ball(closed,1.;side=:right)
    @test output_ball(closed,.5).radius <= closed.tolerance

    ramp = WPEC.ScalarWaveform([0.,1.],[0.,1.])
    ramp_times = collect(0.:.25:1.)
    limited = WPEC.certify_waveform(fixture.embedding,fixture.certificate,ramp,ramp_times;
        waveform_centers(ramp,ramp_times;static=true,feedthrough=.2)...,
        tolerance=1.,output_limit=.12)
    @test limited.status === :partial
    @test 0 < limited.valid_until < 1.
    @test sup(abs(output_interval(limited,limited.valid_until))) <= .12
end

@testset "Invalid waveform evidence and unverified witnesses fail closed" begin
    fixture = waveform_fixture()
    source = WPEC.ScalarWaveform([0.,1.,2.],[0.,.2,0.])
    times = [0.,1.,2.]
    centers = waveform_centers(source,times)
    @test_throws ArgumentError WPEC.certify_waveform(
        fixture.embedding,fixture.certificate,t -> t,times;centers...)
    @test_throws ArgumentError WPEC.certify_waveform(
        fixture.embedding,fixture.certificate,source,[0.,.5,2.];
        left_centers=zeros(3),right_centers=zeros(3))
    for invalid_times in ([0.],[.1,1.,2.],[0.,1.,1.,2.],[0.,NaN,2.],[0.,Inf])
        @test_throws ArgumentError WPEC.certify_waveform(
            fixture.embedding,fixture.certificate,source,invalid_times;centers...)
    end
    @test_throws ArgumentError WPEC.certify_waveform(
        fixture.embedding,fixture.certificate,source,times)
    @test_throws DimensionMismatch WPEC.certify_waveform(
        fixture.embedding,fixture.certificate,source,times;
        left_centers=zeros(2),right_centers=zeros(3))
    for invalid_tolerance in (-1.,NaN,Inf,true)
        @test_throws ArgumentError WPEC.certify_waveform(
            fixture.embedding,fixture.certificate,source,times;
            centers...,tolerance=invalid_tolerance)
    end
    @test_throws ArgumentError WPEC.certify_waveform(
        fixture.embedding,fixture.certificate,source,times;
        centers...,right_reconstructed=[0,0,0])
    @test_throws ArgumentError WPEC.certify_waveform(
        fixture.embedding,fixture.certificate,source,times;centers...,center_provenance=" ")

    no_tail = ScatteringAssumptions(;sigma=.5,shifted_bound=2.,
        provenance="explicitly absent out-of-band evidence")
    unsupported = certify_scattering(fixture.data,fixture.model,no_tail)
    refused = WPEC.certify_waveform(fixture.embedding,unsupported,source,times;centers...)
    @test refused.status === :inconclusive
    @test_throws UntrustedTimeError output_ball(refused,1.)

    # This correctly bound environment has an unstable nominal dynamic mode.
    unstable = embed_environment(fixture.model;
        A_le=ones(1,1),B_b=zeros(1,1),B_u=ones(1,1),C_a=zeros(1,1),
        D_b=zeros(1,1),D_u=ones(1,1),L_y=ones(1,1),J_y=zeros(1,1),
        K_a=zeros(1,1),K_b=ones(1,1))
    failed = WPEC.certify_waveform(unstable,fixture.certificate,source,times;
        left_centers=zeros(3),right_centers=zeros(3),tolerance=1.)
    @test failed.status === :inconclusive
    @test occursin("witness",failed.reason) || occursin("Gramian",failed.reason)
end

@testset "Waveform snapshots detect evidence, proof, center and metadata mutation" begin
    fixture = waveform_fixture()
    source = WPEC.ScalarWaveform([0.,1.,2.],[0.,.2,0.])
    times = collect(0.:.1:3.)
    centers = waveform_centers(source,times)
    trace = WPEC.certify_waveform(fixture.embedding,fixture.certificate,source,times;
        centers...,tolerance=.03)
    @test trace.status === :trusted
    centers.right_centers[2] += 5.
    times[2] = .05
    @test verify_certificate(trace) # Constructor copied the caller's mutable arrays.
    for mutate in (
            t -> (t.left_centers[2] += 1.),
            t -> (t.right_centers[2] += 1.),
            t -> (t.left_radii[2] += .01),
            t -> (t.right_radii[2] += .01),
            t -> (t.segment_radii[2] += .01),
            t -> (t.numerical_right[2] += .01),
            t -> (t.source_energy[2] += 1.),
            t -> (t.source_slopes[2] += 1.),
            t -> (t.right_reconstructed[2] = true),
            t -> (t.embedding.A[1] += interval(.01)),
            t -> (t.scattering.model.C[1] += .01),
            t -> (t.scattering.data.radius[1] += .01),
            t -> (t.scattering.envelope[1] += .01))
        changed = deepcopy(trace)
        mutate(changed)
        @test !verify_certificate(changed)
        @test_throws UntrustedTimeError output_ball(changed,.5)
    end
    changed = deepcopy(fixture.certificate)
    changed.model.C[1] += .1
    @test_throws VerificationError WPEC.certify_waveform(
        fixture.embedding,changed,source,trace.times;
        left_centers=trace.left_centers,right_centers=trace.right_centers)

    changed_embedding = deepcopy(fixture.embedding)
    changed_embedding.A[1] += interval(.01)
    @test_throws VerificationError WPEC.certify_waveform(
        changed_embedding,fixture.certificate,source,trace.times;
        left_centers=trace.left_centers,right_centers=trace.right_centers)
    unbound = Embedding((getfield(fixture.embedding,name) for name in
        (:A,:Bu,:Bw,:Ca,:Dau,:Daw,:Ly,:Jy,:Ky))...)
    @test_throws VerificationError WPEC.certify_waveform(
        unbound,fixture.certificate,source,trace.times;
        left_centers=trace.left_centers,right_centers=trace.right_centers)
    other_nominal = waveform_fixture(;static=true).certificate
    @test_throws VerificationError WPEC.certify_waveform(
        fixture.embedding,other_nominal,source,trace.times;
        left_centers=trace.left_centers,right_centers=trace.right_centers)
end

if isdefined(Main,:CircuitDynamics)
    @testset "Native waveform centers merge corners, reconstruct jumps and enclose RC truth" begin
        fixture = waveform_fixture(;static=true)
        source = WPEC.ScalarWaveform([0.,1.,2.],[0.,-.5,.75],[-.5,.75,0.])
        native = WPEC.certify_circuitdynamics_waveform(fixture.certificate,source,[0.,.5,1.5,3.];
            resistances=[150.],tolerance=.03)
        trace = native.certificate
        @test native.simulation.backend === :CircuitDynamics
        @test trace.times == [0.,.5,1.,1.5,2.,3.]
        @test trace.status === :trusted
        @test trace.right_reconstructed == [false,false,true,false,true,false]
        @test occursin("reconstructed",trace.center_provenance)
        @test verify_certificate(trace)
        gain_nominal = 50(1+.2)/(150(1-.2)+50(1+.2))
        gain_actual = 50(1+.21)/(150(1-.21)+50(1+.21))
        @test abs(trace.right_centers[1]-gain_nominal*(-.5)) < 1e-7
        for time in (0.,.1,1.,1.1,2.,2.5,3.)
            for side in (:left,:right)
                actual = gain_actual*WPEC.source_value(source,time;side)
                @test waveform_contains(output_interval(trace,time;side),actual)
            end
        end
        @test native.simulation.values[3] < 0.
        @test output_ball(trace,1.;side=:left).center < 0.
        @test output_ball(trace,1.).center > 0.
        close_grid = [0.,.5,prevfloat(1.),1.5,3.]
        nearby = WPEC.certify_circuitdynamics_waveform(
            fixture.certificate,source,close_grid;resistances=[150.],tolerance=.03)
        @test nearby.certificate.status in (:trusted,:partial)
        @test prevfloat(1.) in nearby.certificate.times
        @test 1. in nearby.certificate.times
        @test verify_certificate(nearby.certificate)
        @test output_ball(nearby.certificate,prevfloat(1.)).center < 0.
        for side in (:left,:right)
            if nearby.certificate.valid_until >= 1.
                actual = gain_actual*WPEC.source_value(source,1.;side)
                @test waveform_contains(output_interval(nearby.certificate,1.;side),actual)
            else
                @test_throws UntrustedTimeError output_ball(nearby.certificate,1.;side)
            end
        end
        final_jump = WPEC.certify_circuitdynamics_waveform(
            fixture.certificate,source,[0.,.5,1.5,2.];resistances=[150.],tolerance=.03)
        @test final_jump.certificate.status === :trusted
        @test final_jump.certificate.valid_until == 2.
        @test final_jump.certificate.right_reconstructed[end]
        @test output_ball(final_jump.certificate,2.;side=:left).center > 0.
        @test abs(output_ball(final_jump.certificate,2.).center) < 1e-12
        @test verify_certificate(final_jump.certificate)
        tight = WPEC.certify_circuitdynamics_waveform(
            fixture.certificate,source,[0.,.5,1.5,2.];resistances=[150.],tolerance=1e-10)
        @test tight.simulation.backend === :CircuitDynamics
        @test tight.certificate.status === :inconclusive
        @test_throws UntrustedTimeError output_ball(tight.certificate,.5)
        @test_throws ArgumentError WPEC.certify_circuitdynamics_waveform(
            fixture.certificate,t -> .2,[0.,1.])
        @test_throws ArgumentError WPEC.certify_circuitdynamics_waveform(
            fixture.certificate,source,[0.,1.];delays=[.1])

        five = WPEC.ScalarWaveform(collect(0.:1.:10.),
            [0.,.2,0.,-.3,0.,.4,0.,-.2,0.,.1,0.],
            [.2,0.,-.3,0.,.4,0.,-.2,0.,.1,0.,0.])
        train = WPEC.certify_circuitdynamics_waveform(
            fixture.certificate,five,collect(0.:.5:12.);resistances=[150.],tolerance=.03)
        @test train.certificate.status === :trusted
        @test verify_certificate(train.certificate)
        @test count(train.certificate.right_reconstructed) == 9
        @test train.certificate.source_energy[end] == train.certificate.source_energy[end-1]
        @test train.certificate.model_radii[end] == train.certificate.model_radii[end-1]
        for time in (.5,1.5,2.5,3.5,4.5,6.5,8.5,9.5,11.5)
            actual = gain_actual*WPEC.source_value(five,time)
            @test waveform_contains(output_interval(train.certificate,time),actual)
        end

        ramp = WPEC.ScalarWaveform([0.,1.,2.,3.],[0.,.2,-.1,0.])
        grid = collect(0.:.05:4.)
        cap = .02
        rc = WPEC.certify_circuitdynamics_waveform(fixture.certificate,ramp,grid;
            resistances=[150.],capacitances=[cap],tolerance=.03)
        @test rc.certificate.status === :trusted
        @test !any(rc.certificate.right_reconstructed)
        @test verify_certificate(rc.certificate)
        # A static one-port is exactly a resistor z*(1+d)/(1-d).
        # Its shunt-C terminal satisfies v'=-lambda*v+u/(Rs*C).
        d = BigFloat(.21)
        load = BigFloat(50)*(1+d)/(1-d)
        lambda = (inv(BigFloat(150))+inv(load))/BigFloat(cap)
        for time in (.013,.55,1.,1.234,2.,2.9,3.8,4.)
            actual = setprecision(BigFloat,256) do
                x = BigFloat(0)
                for j in eachindex(ramp.knots)
                    lo = BigFloat(ramp.knots[j])
                    time <= lo && break
                    hi = j == length(ramp.knots) ? BigFloat(time) :
                        min(BigFloat(time),BigFloat(ramp.knots[j+1]))
                    h = hi-lo
                    u = BigFloat(ramp.right[j])
                    slope = j == length(ramp.knots) ? BigFloat(0) :
                        (BigFloat(ramp.left[j+1])-u)/(BigFloat(ramp.knots[j+1])-lo)
                    area = -expm1(-lambda*h)/lambda
                    x = exp(-lambda*h)*x+
                        (u*area+slope*(h/lambda-area/lambda))/(BigFloat(150)*BigFloat(cap))
                    hi == time && break
                end
                x
            end
            @test waveform_contains(output_interval(rc.certificate,time),actual)
        end
    end
end
