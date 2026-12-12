using Test
using LinearAlgebra
using IntervalArithmetic
using PortEmbedCertificates

const PEC = PortEmbedCertificates
isdefined(PEC, :ExactDelayData) ||
    Base.include(PEC, joinpath(@__DIR__, "..", "src", "delays.jl"))
delay_contains(enclosure, value) = inf(enclosure) <= value <= sup(enclosure)

function delay_fixture(; tau=1.0, D=[0.0 1.0; 1.0 0.0], eta=0.0,
                         actual_D=D, times=[0.0, 0.1, 0.2], z0=1.0,
                         source_voltage=2.0, kwargs...)
    model = RationalScattering(zeros(0,0), zeros(0,2), zeros(2,0), D; z0)
    f = [0.0, 0.5, 1.0]
    samples = cat([cis(-2pi*frequency*tau) .* actual_D for frequency in f]...; dims=3)
    raw = ScatteringData(f, samples; radius=1e-13, z0=model.z0)
    data = PEC.deembed_exact_common_delay(raw, tau;
        provenance="exact common cable delay and causal core independently specified")
    assumptions = ScatteringAssumptions(; sigma=1e8, shifted_bound=2.0,
        feedthrough_radius=eta, tail=ResidualTail(0.0, 1.0, 1.0; starts_at=0.0),
        provenance="static passive physical core and independent residual feedthrough bound")
    certificate = certify_scattering(data.core, model, assumptions)
    trace = PEC.certify_matched_delay_step(data, certificate, times;
        delay_provenance="known exact common output delay; zero history",
        source_voltage, tolerance=1e-9, kwargs...)
    return (; model, raw, data, assumptions, certificate, trace)
end

function dynamic_delay_fixture(; tau=0.1, output_limit=Inf, times=[0.0,0.3,0.6,0.9,1.2])
    model = RationalScattering(reshape([-1.0],1,1), reshape([1.0,0.0],1,2),
        reshape([0.0,0.5],2,1), zeros(2,2); z0=1.0)
    f = [0.0, 5e-5, 1e-4]
    samples = cat([cis(-2pi*frequency*tau).*response(model,2pi*frequency)
                   for frequency in f]...; dims=3)
    raw = ScatteringData(f,samples;radius=1e-14,z0=1.0)
    data = PEC.deembed_exact_common_delay(raw,tau;provenance="known exact delay")
    assumptions = ScatteringAssumptions(;sigma=0.25,shifted_bound=1.0,
        tail=ResidualTail(0.0,1.0,1.0;starts_at=0.0),
        provenance="physical core equals stated stable passive rational model")
    trace = PEC.certify_matched_delay_step(data,model,assumptions,times;
        delay_provenance="known exact causal output shift",source_voltage=2.0,
        tolerance=0.02,output_limit)
    return (; model,raw,data,assumptions,trace)
end

@testset "Verified de-rotation and link replay" begin
    fixture = delay_fixture()
    @test fixture.data isa PEC.ExactDelayData
    @test verify_certificate(fixture.data)
    @test all(fixture.data.core.radius .>= fixture.raw.radius)
    setprecision(BigFloat,256) do
        for k in eachindex(fixture.raw.frequency_hz)
            phase = 2big(pi)*BigFloat(fixture.raw.frequency_hz[k])*BigFloat(fixture.data.delay)
            exact = exp(im*phase).*Complex{BigFloat}.(fixture.raw.s[:,:,k])
            error = norm(exact-Complex{BigFloat}.(fixture.data.core.s[:,:,k]))
            @test error + BigFloat(fixture.raw.radius[k]) <= BigFloat(fixture.data.core.radius[k])
        end
    end
    identity_data = PEC.deembed_exact_common_delay(fixture.raw,0.0;provenance="no delay")
    @test identity_data.core.s == fixture.raw.s
    @test identity_data.core.radius == fixture.raw.radius
    @test verify_certificate(identity_data)
    @test_throws ArgumentError PEC.deembed_exact_common_delay(fixture.raw,-1.0;provenance="bad")
    @test_throws ArgumentError PEC.deembed_exact_common_delay(fixture.raw,Inf;provenance="bad")
    @test_throws ArgumentError PEC.deembed_exact_common_delay(fixture.raw,NaN;provenance="bad")
    @test_throws ArgumentError PEC.deembed_exact_common_delay(fixture.raw,true;provenance="bad")
    @test_throws ArgumentError PEC.deembed_exact_common_delay(fixture.raw,interval(0.9,1.1);provenance="uncertain")
    @test_throws ArgumentError PEC.deembed_exact_common_delay(fixture.raw,1//3;provenance="inexact")
    @test_throws ArgumentError PEC.deembed_exact_common_delay(fixture.raw,1.0;provenance=" ")
end

@testset "Exact delayed step and right-continuous jump" begin
    trace = delay_fixture().trace
    @test trace.status == :trusted
    @test verify_certificate(trace)
    @test output_ball(trace,0.0) == OutputBall(0.0,0.0)
    @test output_ball(trace,prevfloat(1.0)) == OutputBall(0.0,0.0)
    arrival = output_ball(trace,1.0)
    @test abs(arrival.center-1.0) <= arrival.radius
    @test arrival.radius < 1e-9
    @test delay_contains(output_interval(trace,1.1),1.0)
    @test output_ball(trace,trace.valid_until).radius <= trace.tolerance
    @test_throws UntrustedTimeError output_ball(trace,nextfloat(trace.valid_until))
    @test_throws ArgumentError output_ball(trace,Inf)
    @test_throws ArgumentError output_ball(trace,1//3)
    @test_throws UntrustedTimeError output_ball(trace,-0.1)
    zero = delay_fixture(;tau=0.0).trace
    @test zero.status == :trusted
    @test delay_contains(output_interval(zero,0.0),1.0)
    @test verify_certificate(zero)
end

@testset "Source direct term, eta, and prearrival domain" begin
    port1 = delay_fixture(;D=[0.5 0.0;0.0 0.2],output_port=1).trace
    @test port1.status == :trusted
    @test output_ball(port1,0.0) == OutputBall(1.0,0.0)
    @test output_ball(port1,prevfloat(1.0)) == OutputBall(1.0,0.0)
    @test delay_contains(output_interval(port1,1.0),1.5)
    @test output_ball(port1,1.0).radius < 1e-9
    @test verify_certificate(port1)
    fixture = delay_fixture(;D=[0.0 0.8;0.8 0.0],actual_D=[0.0 0.9;0.9 0.0],
        eta=0.11,times=[0.0,0.001,0.01])
    uncertain = PEC.certify_matched_delay_step(fixture.data,fixture.certificate,
        [0.0,0.001,0.01];delay_provenance="exact delay, uncertain static core",
        source_voltage=2.0,tolerance=0.3)
    @test uncertain.status == :trusted
    @test uncertain.inner.scattering.eta > 0
    @test delay_contains(output_interval(uncertain,1.0),0.9)
    @test output_ball(uncertain,prevfloat(1.0)) == OutputBall(0.0,0.0)
    @test verify_certificate(uncertain)
    limited = delay_fixture(;D=[-0.9 0.0;0.0 0.2],output_port=1,output_limit=0.2).trace
    @test limited.inner.status == :trusted
    @test limited.status == :inconclusive
    @test limited.valid_until == 0.0
    @test !verify_certificate(limited)
    @test_throws UntrustedTimeError output_ball(limited,0.0)
end

@testset "Enclosed subtraction, knot splitting, and partial prefix" begin
    fixture = dynamic_delay_fixture()
    trace = fixture.trace
    @test trace.status == :trusted
    @test Rational{BigInt}(1.0)-Rational{BigInt}(0.1) != Rational{BigInt}(1.0-0.1)
    shifted = interval(1.0)-interval(0.1)
    @test inf(shifted) < 0.9 <= sup(shifted)
    ball = output_ball(trace,1.0)
    @test delay_contains(output_interval(trace,1.0),0.5*(-expm1(-0.9)))
    setprecision(BigFloat,256) do
        exact_shift = BigFloat(1.0)-BigFloat(0.1)
        exact_output = BigFloat(0.5)*(-expm1(-exact_shift))
        enclosure = output_interval(trace,1.0)
        @test BigFloat(inf(enclosure)) <= exact_output <= BigFloat(sup(enclosure))
    end
    @test ball.radius >= max(trace.inner.segment_radii[3],trace.inner.segment_radii[4])
    @test verify_certificate(trace)
    partial = dynamic_delay_fixture(;times=[0.0,0.1,0.2,0.3,0.4],output_limit=0.07).trace
    @test partial.inner.status == :partial
    @test partial.status == :partial
    @test partial.delay < partial.valid_until < partial.delay+last(partial.inner.times)
    @test output_ball(partial,partial.valid_until).radius <= partial.tolerance
    @test verify_certificate(partial)
    @test_throws UntrustedTimeError output_ball(partial,nextfloat(partial.valid_until))
end

@testset "Shared source/reference convention and reciprocal proof replay" begin
    unequal = delay_fixture(;z0=[25.0,100.0]).trace
    @test unequal.status == :trusted
    @test all(iszero,unequal.inner.embedding.Daw)
    @test output_ball(unequal,prevfloat(1.0)) == OutputBall(0.0,0.0)
    @test delay_contains(output_interval(unequal,1.0),2.0)
    @test verify_certificate(unequal)
    negative = delay_fixture(;D=[0.5 0.0;0.0 0.2],output_port=1,
        z0=[25.0,100.0],source_voltage=-2.0).trace
    @test negative.status == :trusted
    @test output_ball(negative,prevfloat(1.0)) == OutputBall(-1.0,0.0)
    @test delay_contains(output_interval(negative,1.0),-1.5)
    @test verify_certificate(negative)
    fixture = delay_fixture()
    a = fixture.assumptions
    reciprocal = ScatteringAssumptions(;sigma=a.sigma,shifted_bound=a.shifted_bound,
        feedthrough_radius=a.feedthrough_radius,tail=a.tail,passive=a.passive,
        reciprocal=true,provenance=a.provenance)
    trace = PEC.certify_matched_delay_step(fixture.data,fixture.model,reciprocal,
        fixture.trace.inner.times;delay_provenance=fixture.trace.delay_provenance,
        source_voltage=fixture.trace.source_voltage,tolerance=fixture.trace.tolerance)
    @test trace.status == :trusted
    @test trace.inner.scattering.assumptions.reciprocal
    @test verify_certificate(trace)
    @test trace.snapshot != fixture.trace.snapshot
end

@testset "Shifted query rounding cannot spend an exhausted tolerance" begin
    fixture = delay_fixture()
    tolerance = maximum(fixture.trace.inner.segment_radii)
    tight = PEC.certify_matched_delay_step(fixture.data,fixture.certificate,[0.0,0.1,0.2];
        delay_provenance="known exact delay",source_voltage=2.0,tolerance)
    @test tight.status == :trusted
    shifted = interval(tight.valid_until)-interval(tight.delay)
    candidate = PEC._delay_ball(PEC._delay_shifted_enclosure(tight.inner,shifted))
    @test candidate.radius > tolerance
    @test_throws UntrustedTimeError output_ball(tight,tight.valid_until)
    @test output_ball(tight,prevfloat(1.0)) == OutputBall(0.0,0.0)
end

@testset "Unsupported inputs and failed core cannot create a trusted prefix" begin
    fixture = delay_fixture()
    for radius in (0.01,-0.01,Inf,NaN,true)
        @test_throws ArgumentError PEC.certify_matched_delay_step(fixture.data,
            fixture.certificate,[0.0,0.1];delay_provenance="known",delay_radius=radius)
    end
    for parameters in ((;source_resistance=2.0),(;load_resistance=2.0),
                       (;output_port=3),(;output_port=true),(;output_limit=0.0),
                       (;tolerance=-1.0),(;source_voltage=Inf))
        @test_throws ArgumentError PEC.certify_matched_delay_step(fixture.data,
            fixture.certificate,[0.0,0.1];delay_provenance="known",parameters...)
    end
    @test_throws ArgumentError PEC.certify_matched_delay_step(fixture.data,
        fixture.certificate,[0.0,0.1];delay_provenance="")
    missing = ScatteringAssumptions(;sigma=1.0,shifted_bound=2.0,
        provenance="deliberately missing residual tail")
    failed = PEC.certify_matched_delay_step(fixture.data,fixture.model,missing,[0.0,0.1];
        delay_provenance="known")
    @test failed.status == :inconclusive
    @test failed.valid_until == 0.0
    @test !verify_certificate(failed)
    @test_throws UntrustedTimeError output_ball(failed,0.5)
    wrong_center = PEC.certify_matched_delay_step(fixture.data,fixture.certificate,[0.0,0.1];
        delay_provenance="known",centers=[10.0,10.0],tolerance=0.01)
    @test wrong_center.status == :inconclusive
    @test_throws UntrustedTimeError output_ball(wrong_center,0.5)
    other = deepcopy(fixture.certificate.data)
    other.radius[1] += 1
    mismatch = certify_scattering(other,fixture.model,fixture.assumptions)
    @test_throws ArgumentError PEC.certify_matched_delay_step(fixture.data,mismatch,[0.0,0.1];
        delay_provenance="known")
    one_model = RationalScattering(zeros(0,0),zeros(0,1),zeros(1,0),ones(1,1);z0=1.0)
    one_data = PEC.deembed_exact_common_delay(
        ScatteringData([0.0,1.0],ones(ComplexF64,1,1,2);radius=1e-14,z0=1.0),
        0.0;provenance="one port has no transport delay")
    one_cert = certify_scattering(one_data.core,one_model,fixture.assumptions)
    @test_throws ArgumentError PEC.certify_matched_delay_step(one_data,one_cert,[0.0,0.1];
        delay_provenance="known")
end

@testset "Every retained proof input and inner trace is mutation guarded" begin
    mutations = [
        t -> (t.delay_data.raw.s[1,1,1] += 0.01),
        t -> (t.delay_data.raw.frequency_hz[2] += 0.01),
        t -> (t.delay_data.core.radius[1] += 0.01),
        t -> (t.delay_data.core.z0[1] += 0.01),
        t -> (t.inner.centers[1] += 0.01),
        t -> (t.inner.segment_radii[1] += 0.01),
        t -> (t.inner.numeric_radii[1] += 0.01),
        t -> (t.inner.scattering.model.D[1,1] += 0.01),
        t -> (t.inner.scattering.envelope[1] += 0.01),
    ]
    for mutate in mutations
        trace = deepcopy(delay_fixture().trace)
        @test verify_certificate(trace)
        mutate(trace)
        @test !verify_certificate(trace)
        @test_throws UntrustedTimeError output_ball(trace,0.5)
        @test_throws UntrustedTimeError output_ball(trace,1.0)
    end
    data = delay_fixture().data
    data.raw.s[1,1,1] += 0.01
    @test !verify_certificate(data)
    @test_throws VerificationError PEC.certify_matched_delay_step(data,
        delay_fixture().certificate,[0.0,0.1];delay_provenance="known")
end
