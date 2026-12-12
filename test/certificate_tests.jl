function synthetic_data(model; fmax=40e9, points=2001, noise=1e-4, radius=2e-4, seed=31)
    frequencies = collect(range(0.0,fmax;length=points))
    rng = MersenneTwister(seed)
    values = Array{ComplexF64}(undef,2,2,points)
    for j in eachindex(frequencies)
        perturbation = noise .* (rand(rng,ComplexF64,2,2).-complex(0.5,0.5))
        values[:,:,j] = response(model,2pi*frequencies[j])+perturbation
    end
    ScatteringData(frequencies,values;radius,z0=model.z0)
end

@testset "Input and evidence failures are explicit" begin
    model = rlc_model()
    data = synthetic_data(model;points=101)
    missing_tail = ScatteringAssumptions(;sigma=1e9,shifted_bound=10.0,
        provenance="no out-of-band evidence")
    @test certify_scattering(data,model,missing_tail).status==:inconclusive
    bad_values = copy(data.s)
    bad_values[1,1,end] = 1.1
    bad = ScatteringData(data.frequency_hz,bad_values;radius=1e-3,z0=50.0)
    @test certify_scattering(bad,model,missing_tail).status==:inconsistent
    missing_dc = ScatteringData(data.frequency_hz[2:end],data.s[:,:,2:end];
        radius=1e-3,z0=50.0)
    @test certify_scattering(missing_dc,model,missing_tail).status==:unsupported
    @test_throws ArgumentError ScatteringData([0.0,0.0],zeros(ComplexF64,2,2,2);radius=0.01)
    @test_throws ArgumentError ResidualTail(1.0,0.5,1.0)
end

@testset "RLC physical-family evidence and output balls" begin
    model = rlc_model()
    assumptions = rlc_family_assumptions(model;
        R=(4.995,5.005),L=(1.998e-9,2.002e-9),C=(0.4995e-12,0.5005e-12),
        sigma=1e10,provenance="positive RLC component box, 0.1 percent tolerances")
    data = synthetic_data(model)
    certificate = certify_scattering(data,model,assumptions)
    @test certificate.status==:bounded
    embedding = resistive_embedding(model)
    times = collect(range(0.0,2e-9;length=501))
    trace = certify_step(embedding,certificate,times;tolerance=0.05)
    @test trace.status in (:trusted,:partial)
    @test trace.valid_until>0
    ball = output_ball(trace,trace.valid_until/2)
    @test ball.radius<=trace.tolerance
    @test ball.radius>=0
    @test verify_certificate(trace)
    @test_throws UntrustedTimeError output_ball(trace,last(times)+1e-9)
    trace.centers[2] += 1
    @test !verify_certificate(trace)
    @test_throws UntrustedTimeError output_ball(trace,trace.valid_until/2)
    coarse = synthetic_data(model;points=11,noise=0.002,radius=0.004)
    coarse_cert = certify_scattering(coarse,model,assumptions)
    coarse_trace = certify_step(embedding,coarse_cert,times;tolerance=1e-4)
    @test coarse_trace.status==:inconclusive
    @test_throws UntrustedTimeError output_interval(coarse_trace,1e-9)
end

@testset "Dynamic LE environment and validity prefix" begin
    model = rlc_model()
    assumptions = rlc_family_assumptions(model;
        R=(4.995,5.005),L=(1.998e-9,2.002e-9),C=(0.4995e-12,0.5005e-12),
        sigma=1e10,provenance="positive RLC component box")
    certificate = certify_scattering(synthetic_data(model),model,assumptions)
    load_l = 2e-9
    voltage = reshape([0.0,sqrt(50.0)],1,2)
    dynamic = embed_environment(model;A_le=reshape([-100/load_l],1,1),
        B_b=reshape([0.0,2sqrt(50/load_l)],1,2),B_u=zeros(1,1),
        C_a=reshape([0.0,-sqrt(50/load_l)],2,1),
        D_b=[0.0 0.0;0.0 1.0],D_u=reshape([1/(2sqrt(50.0)),0.0],2,1),
        L_y=zeros(1,1),J_y=zeros(1,1),K_a=voltage,K_b=voltage)
    times = collect(range(0.0,1e-9;length=501))
    trace = certify_step(dynamic,certificate,times;tolerance=0.08)
    @test trace.status in (:trusted,:partial)
    @test verify_certificate(trace)
    limited = certify_step(resistive_embedding(model),certificate,times;
        source_voltage=2.0,tolerance=0.3,output_limit=0.15)
    @test limited.status==:partial
    @test 0<limited.valid_until<last(times)
    @test sup(abs(output_interval(limited,limited.valid_until)))<=0.15
    @test_throws UntrustedTimeError output_ball(limited,limited.valid_until+1e-12)
end
