using CircuitDynamics
using PortEmbedCertificates
using IntervalArithmetic
using LinearAlgebra
using Random
using Printf

const PEC = PortEmbedCertificates
include(joinpath(@__DIR__,"nonlinear_rlc.jl"))

function measured_rlc(;noise=1e-4,radius=2e-4,points=2001,fmax=40e9,seed=71)
    parameters = (;R=5.004,L=2.001e-9,C=0.5002e-12)
    frequencies = collect(range(0.0,fmax;length=points))
    network = sample_rlc_scattering(frequencies;parameters...)
    values = copy(network.s)
    rng = MersenneTwister(seed)
    for j in eachindex(frequencies)
        values[:,:,j] .+= noise.*(rand(rng,ComplexF64,2,2).-complex(0.5,0.5))
    end
    ScatteringData(frequencies,values;radius,z0=50.0),parameters,network
end

function fitted_model(data)
    frequency = Frequency(data.frequency_hz)
    network = Network(frequency,data.s;z0=50.0)
    fitted = vector_fit(network;poles=2,parameter=:s,passivity=false)
    rational_scattering(fitted),fitted
end

function family_assumptions(model)
    rlc_family_assumptions(model;
        R=(4.98,5.02),L=(1.998e-9,2.002e-9),C=(0.4995e-12,0.5005e-12),
        sigma=1e10,provenance="positive series-RL/shunt-C component box, independent of realized noise")
end

function exact_output(embedding,voltage,time)
    n = size(embedding.A,1)
    flow = [embedding.A embedding.Bu;zeros(Interval{Float64},1,n+1)]
    state = (PEC.verified_exp(flow,time)*[zeros(Interval{Float64},n);interval(voltage)])[1:n]
    (embedding.Ly*state)[1]+embedding.Jy[1,1]*interval(voltage)
end

function run_case(name,data,model,assumptions,parameters;
                  source_resistance=50.0,load_resistance=50.0,
                  voltage=0.2,tolerance=0.025,output_limit=Inf)
    times = collect(range(0.0,2e-9;length=501))
    nominal = circuitdynamics_step(model,times;source_voltage=voltage,
        source_resistance,load_resistance)
    certificate = certify_scattering(data,model,assumptions)
    embedding = resistive_embedding(model;source_resistance,load_resistance)
    trace = certify_step(embedding,certificate,times;source_voltage=voltage,
        tolerance,centers=nominal.values,output_limit)
    true_model = rlc_model(;parameters...)
    oracle_embedding = resistive_embedding(true_model;source_resistance,load_resistance)
    oracle = circuitdynamics_step(true_model,times;source_voltage=voltage,
        source_resistance,load_resistance)
    observed = maximum(abs.(nominal.values-oracle.values))
    checks = 0
    if trace.status in (:trusted,:partial)
        for time in range(0.0,trace.valid_until;length=101)
            enclosure = output_interval(trace,time)
            truth = exact_output(oracle_embedding,voltage,time)
            inf(enclosure)<=inf(truth) && sup(truth)<=sup(enclosure) ||
                throw(VerificationError("independent RLC oracle escaped $name enclosure at $time"))
            checks += 1
        end
        verify_certificate(trace) ||
            throw(VerificationError("certificate replay failed for $name"))
    end
    radius = isempty(trace.segment_radii) ? Inf : maximum(trace.segment_radii)
    prefix = searchsortedlast(trace.times,trace.valid_until)-1
    prefix_radius = prefix>0 ? maximum(trace.segment_radii[1:prefix]) : Inf
    @printf("%-24s %-12s T=%7.4f ns radius=%10.4g V observed=%10.4g V gamma=%9.4g loop=%9.4g oracle=%d\n",
        name,string(trace.status),trace.valid_until*1e9,radius,observed,
        certificate.gamma2,trace.loop_margin,checks)
    (;name,trace,nominal,oracle,observed,checks,radius,prefix_radius)
end

function write_svg(case,path)
    trace, oracle = case.trace,case.oracle
    trace.status in (:trusted,:partial) || return
    selected = [j for j in eachindex(trace.times) if trace.times[j]<=trace.valid_until]
    times = trace.times[selected]
    balls = [output_ball(trace,t) for t in times]
    low = minimum(b.center-b.radius for b in balls)
    high = maximum(b.center+b.radius for b in balls)
    span = max(high-low,0.01)
    x(t) = 60+700*t/trace.valid_until
    y(v) = 300-240*(v-low)/span
    point(t,v) = @sprintf("%.3f,%.3f",x(t),y(v))
    upper = [point(t,b.center+b.radius) for (t,b) in zip(times,balls)]
    lower = [point(t,b.center-b.radius) for (t,b) in reverse(collect(zip(times,balls)))]
    center = [point(t,b.center) for (t,b) in zip(times,balls)]
    truth = [point(trace.times[j],oracle.values[j]) for j in selected]
    open(path,"w") do io
        print(io,"<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 800 350\">",
            "<rect width=\"800\" height=\"350\" fill=\"white\"/>",
            "<text x=\"60\" y=\"24\" font-family=\"sans-serif\">",case.name,
            ": nominal + certified error ball; RLC oracle</text>",
            "<polygon points=\"",join(vcat(upper,lower)," "),"\" fill=\"#c8e1ff\"/>",
            "<polyline points=\"",join(center," "),"\" fill=\"none\" stroke=\"#1261a0\" stroke-width=\"2\"/>",
            "<polyline points=\"",join(truth," "),"\" fill=\"none\" stroke=\"#d14a25\" stroke-width=\"1.4\"/>",
            "<path d=\"M60 40V310H770\" fill=\"none\" stroke=\"black\"/>",
            "<text x=\"340\" y=\"340\" font-family=\"sans-serif\">time (0 to ",
            @sprintf("%.3f",trace.valid_until*1e9)," ns)</text>",
            "<text x=\"8\" y=\"180\" font-family=\"sans-serif\">V</text></svg>")
    end
end

function run_experiments(;output_directory=nothing)
    data,parameters,_ = measured_rlc()
    model,_ = fitted_model(data)
    assumptions = family_assumptions(model)
    cases = Any[]
    push!(cases,run_case("noisy fitted RLC",data,model,assumptions,parameters))
    push!(cases,run_case("mismatched terminations",data,model,assumptions,parameters;
        source_resistance=25.0,load_resistance=100.0,tolerance=0.04))
    noisy,_,_ = measured_rlc(;noise=8e-4,radius=1.6e-3)
    noisy_model,_ = fitted_model(noisy)
    push!(cases,run_case("higher VNA noise",noisy,noisy_model,family_assumptions(noisy_model),
        parameters;tolerance=0.025))
    very_noisy,_,_ = measured_rlc(;noise=0.008,radius=0.016)
    very_noisy_model,_ = fitted_model(very_noisy)
    push!(cases,run_case("large VNA uncertainty",very_noisy,very_noisy_model,
        family_assumptions(very_noisy_model),parameters;tolerance=0.025))
    coarse,_,_ = measured_rlc(;points=21)
    push!(cases,run_case("coarse sampling",coarse,model,assumptions,parameters;tolerance=0.005))
    narrow,_,_ = measured_rlc(;points=101,fmax=1e9)
    push!(cases,run_case("insufficient bandwidth",narrow,model,assumptions,parameters))
    outliers = copy(data.s)
    outliers[1,1,end] = 1.05
    bad = ScatteringData(data.frequency_hz,outliers;radius=2e-4,z0=50.0)
    push!(cases,run_case("outlier beyond tolerance",bad,model,assumptions,parameters))
    wrong = rlc_model(;R=5.0,L=1.2e-9,C=0.35e-12)
    push!(cases,run_case("wrong macromodel",data,wrong,family_assumptions(wrong),parameters;
        tolerance=0.01))
    no_tail = ScatteringAssumptions(;sigma=1e10,shifted_bound=assumptions.shifted_bound,
        provenance="VNA data only; no high-frequency evidence")
    push!(cases,run_case("missing physical prior",data,model,no_tail,parameters))
    push!(cases,run_case("output-domain limit",data,model,assumptions,parameters;
        voltage=2.0,tolerance=0.3,output_limit=0.15))
    nonlinear_low = nonlinear_rlc_step(first(cases).trace.times;parameters...,source_voltage=0.2)
    low_guard = certify_step(first(cases).trace.embedding,first(cases).trace.scattering,
        first(cases).trace.times;source_voltage=0.2,tolerance=0.025,
        centers=first(cases).nominal.values,output_limit=0.15)
    low_guard.status==:trusted ||
        throw(VerificationError("low-drive nonlinear-domain guard did not certify the horizon"))
    for j in eachindex(nonlinear_low.times)
        enclosure = output_interval(low_guard,nonlinear_low.times[j])
        inf(enclosure)<=nonlinear_low.values[j]<=sup(enclosure) ||
            throw(VerificationError("low-drive nonlinear diagnostic escaped the certified ball"))
    end
    nonlinear_high = nonlinear_rlc_step(last(cases).trace.times;parameters...,source_voltage=2.0)
    nonlinear_difference = maximum(abs.(nonlinear_high.values-last(cases).oracle.values))
    exit_index = findfirst(x -> abs(x)>0.15,nonlinear_high.values)
    exit_time = exit_index===nothing ? Inf : nonlinear_high.times[exit_index]
    @printf("nonlinear low-drive: trusted T=%g ns, linear discrepancy=%g V\n",
        low_guard.valid_until*1e9,maximum(abs.(nonlinear_low.values-first(cases).oracle.values)))
    @printf("nonlinear high-drive: diagnostic difference=%g V, first sampled domain exit=%g ps; trusted prefix=%g ps\n",
        nonlinear_difference,exit_time*1e12,last(cases).trace.valid_until*1e12)
    if output_directory!==nothing
        mkpath(output_directory)
        write_svg(first(cases),joinpath(output_directory,"noisy-rlc.svg"))
        write_svg(cases[2],joinpath(output_directory,"mismatched-load.svg"))
    end
    cases
end

if abspath(PROGRAM_FILE)==@__FILE__
    run_experiments(;output_directory=joinpath(@__DIR__,"..","docs","assets"))
end
