module CirculatorDemo

using CircuitDynamics, PortEmbedCertificates, LinearAlgebra, Printf
using IntervalArithmetic
include("circulator_model.jl")
using .CirculatorBenchmark
include("svg_panels.jl")
using .SVGPanels: panel

function fit_measurements(data; poles=6)
    fit = vector_fit(Network(Frequency(data.frequency_hz), data.s; z0=data.z0[1]);
        poles, passivity=false)
    (; model=rational_scattering(fit), rms=fit.rms_error)
end

function frequency_bands(certificate, frequencies, truth)
    certificate.status == :bounded || throw(VerificationError(certificate.reason))
    bands = [(; estimate=Float64[],lower=Float64[],upper=Float64[]) for _ in 1:2]
    for (j,f) in enumerate(frequencies)
        evaluated = PortEmbedCertificates.interval_response(certificate.model,2interval(pi)*interval(f))
        for (index,(row,col)) in enumerate(((2,1),(1,2)))
            entry = evaluated[row,col]
            magnitude = sqrt(real(entry)^2+imag(entry)^2)
            lower = max(0.,inf(magnitude-interval(certificate.gamma2)))
            upper = min(1.,sup(magnitude+interval(certificate.gamma2)))
            all(isfinite,(lower,upper)) ||
                throw(VerificationError("no finite frequency band available at $f Hz"))
            lower <= abs(truth.s[row,col,j]) <= upper ||
                error("independent true frequency response escaped certified band")
            push!(bands[index].estimate,mid(magnitude))
            push!(bands[index].lower,lower)
            push!(bands[index].upper,upper)
        end
    end
    bands
end

function draw_control(chart,control,trace; legacy=false)
    for j in eachindex(trace.segment_radii)
        color = legacy && trace.times[j+1] > control.trace.valid_until ? "#fde68a" : "#bfdbfe"
        centers = trace.centers[j:j+1].*1e3
        radius = trace.segment_radii[j]*1e3
        chart.band(trace.times[j:j+1].*1e9,centers .- radius,centers .+ radius,color)
    end
    chart.line(control.times.*1e9,control.truth.*1e3,"#111827";stroke=2.6)
    chart.line(trace.times.*1e9,trace.centers.*1e3,"#2563eb";dash="6 4",stroke=1.8)
end

function write_plot(path, case)
    mkpath(dirname(path))
    f = case.data.frequency_hz
    open(path,"w") do io
        print(io, """<svg xmlns="http://www.w3.org/2000/svg" width="1400" height="1110" viewBox="0 0 1400 1110" role="img">
        <title>Circulator: true versus estimated response and certified bands</title>
        <desc>Each panel compares true and estimated responses with finite conditional bands. The actual delayed reactive target uses the general finite-echo certificate; the separate resistive control uses a uniform envelope. Both meet the 25 millivolt target.</desc>
        <style>text{font-family:system-ui,sans-serif;font-size:13px;fill:#334155}.title{font-size:17px;font-weight:650}.status{font-size:12px;font-weight:600}.caption{font-size:12px}.grid{stroke:#e2e8f0;stroke-width:1}</style>
        <rect width="1400" height="1110" fill="#fff"/>
        <text x="32" y="30" style="font-size:23px;font-weight:700">Circulator: true response vs measured-S-parameter estimate</text>
        <text x="32" y="55">Same convention in every panel: solid black = true, dashed blue = estimated. Shading = conditional certified uncertainty.</text>
        <text x="32" y="78">RF bands require the auxiliary 0-80 GHz sweep and offline verified fixture priors; the 0-15 GHz sweep alone is inconclusive.</text>
        """)
        for (index, entry, x, y, title, limits) in (
                (1,(2,1),10,100,"A. Forward transmission |S21|",(0.,15.)),
                (2,(1,2),710,100,"B. Reverse transmission |S12| near resonance",(5.,7.)))
            selection = findall(z -> limits[1] <= z/1e9 <= limits[2], f)
            band = case.rf_bands[index]
            ymax = index == 1 ? 1.05 : 1.15maximum(band.upper[selection])
            chart = panel(io,x,y,680,430; title, xlabel="Frequency (GHz)",
                ylabel="Scattering amplitude (linear)", xlim=limits, ylim=(0.,ymax),
                status="FINITE certified band (light blue); not an empirical fit-error band",
                caption="Linear amplitude avoids a fictitious finite dB floor when the band reaches zero.")
            chart.band(f[selection]./1e9,band.lower[selection],band.upper[selection],"#bfdbfe")
            chart.line(f[selection]./1e9,abs.(vec(case.truth.s[entry[1],entry[2],selection])),"#111827";stroke=2.6)
            chart.line(f[selection]./1e9,band.estimate[selection],"#2563eb";dash="6 4",stroke=1.8)
        end
        target = case.target_trace
        target_scale = 1.1e3*(maximum(abs,target.centers)+maximum(target.segment_radii))
        c = panel(io,10,550,680,430;title="C. Target: delayed circulator + reactive load",
            xlabel="Time (ns)",ylabel="Port-2 voltage (mV)",xlim=(0.,3.),ylim=(-target_scale,target_scale),
            status="FINITE delayed-feedback band: all 3 ns meet 25 mV",
            caption=@sprintf("Max radius %.3f mV; observed fit/oracle difference %.3f uV.",
                maximum(target.segment_radii)*1e3,maximum(abs,case.fit_error)*1e6))
        for j in eachindex(target.segment_radii)
            centers = target.centers[j:j+1].*1e3
            radius = target.segment_radii[j]*1e3
            c.band(target.times[j:j+1].*1e9,centers .- radius,centers .+ radius,"#bfdbfe")
        end
        c.line(case.times.*1e9,case.delayed.values.*1e3,"#111827";stroke=2.6)
        c.line(target.times.*1e9,target.centers.*1e3,"#2563eb";dash="6 4",stroke=1.8)
        control = case.control
        full = control.uniform_trace
        scale = 1.1e3 * maximum(abs.(full.centers) .+ maximum(full.segment_radii))
        d = panel(io,710,550,680,430;title="D. Control: resistive loads, no arm delay",
            xlabel="Time (ns)",ylabel="Port-2 voltage (mV)",xlim=(0.,2.),ylim=(-scale,scale),
            status="FINITE uniform band: all 2 ns meet the original 25 mV target",
            caption=@sprintf("Max finite radius %.1f mV; observed fit/oracle difference %.3f uV.",
                maximum(full.segment_radii)*1e3,maximum(abs.(control.nominal-control.truth))*1e6))
        draw_control(d,control,full)
        print(io, """<text x="32" y="1020" style="font-weight:650">Panel C now certifies the actual delayed, reactive circuit: finite echoes, model error, validated numerics and continuous interpolation.</text>
        <text x="32" y="1045">Panel D: the uniform proof uses extra verified shifted residual energy. The separate comparison plot retains the previous wider energy band.</text>
        <text x="32" y="1070">The control deliberately removes the 1 pF shunt load and arm delay. Its certified bands must not be transferred to the target circuit.</text></svg>""")
    end
end

function write_uniform_comparison(path,case)
    control = case.control
    open(path,"w") do io
        print(io,"""<svg xmlns="http://www.w3.org/2000/svg" width="1400" height="650" viewBox="0 0 1400 650" role="img">
        <title>Circulator control: previous energy bound versus uniform DC/transient bound</title>
        <desc>Both panels show the true physical response, measured-S-parameter estimate and finite certified bands for the same resistive, zero-delay circulator control. This is not a certificate for the delayed reactive target.</desc>
        <style>text{font-family:system-ui,sans-serif;font-size:13px;fill:#334155}.title{font-size:17px;font-weight:650}.status{font-size:12px;font-weight:600}.caption{font-size:12px}.grid{stroke:#e2e8f0;stroke-width:1}</style>
        <rect width="1400" height="650" fill="white"/>
        <text x="30" y="30" style="font-size:23px;font-weight:700">Circulator control: tighter proof, not a sampled-trajectory confidence band</text>
        <text x="30" y="55">Same measured data, fitted model, source, resistive loads and 4 ps grid. The uniform proof also uses verified shifted residual energy.</text>
        <text x="30" y="78">Voltage axes differ to show the waveform clearly; both maximum radii are printed. The delayed target has its own separate finite-echo proof.</text>
        """)
        for (index,trace,title) in ((1,control.full_trace,"A. Previous energy proof"),
                                   (2,control.uniform_trace,"B. Uniform DC/transient proof"))
            scale = 1.1e3*maximum(abs.(trace.centers).+maximum(trace.segment_radii))
            status = @sprintf("FINITE band; maximum radius %.3f mV",1e3maximum(trace.segment_radii))
            caption = index == 1 ?
                @sprintf("Blue meets 25 mV; amber needs a wider budget. Original prefix: %.3f ns.",
                    control.trace.valid_until*1e9) :
                @sprintf("All 2 ns meet 25 mV. All-time physical model-error bound: %.3f mV.",
                    control.uniform_bound.values.model_error*1e3)
            chart = panel(io,10+(index-1)*700,100,680,430;
                title,xlabel="Time (ns)",ylabel="Port-2 voltage (mV)",
                xlim=(0.,2.),ylim=(-scale,scale),status,caption)
            draw_control(chart,control,trace;legacy=index==1)
        end
        print(io,"<text x=\"30\" y=\"574\" style=\"font-weight:650\">Refining the same nominal time grid reduces interpolation error, not the mesh-independent model bound.</text>",
            "<text x=\"30\" y=\"600\">",
            @sprintf("4 ps: %.3f mV total; 1 ps: %.3f mV total; mesh-independent model bound: %.3f mV.",
                1e3maximum(control.uniform_trace.segment_radii),
                1e3maximum(control.refined_trace.segment_radii),
                1e3control.uniform_bound.values.model_error),
            "</text><text x=\"30\" y=\"626\">Random trajectory samples alone cannot safely shrink these certified worst-case bands.</text></svg>")
    end
end

function uniform_mesh_budget(trace,bound)
    chords = [sup(PortEmbedCertificates._uniform_chord_error(bound.values,
        interval(trace.times[j+1])-interval(trace.times[j]),trace.times[j]))
        for j in eachindex(trace.segment_radii)]
    (; step=maximum(diff(trace.times)),model=bound.values.model_error,
        chord=maximum(chords),numeric=maximum(trace.numeric_radii),
        total=maximum(trace.segment_radii))
end

function run_circulator_benchmark(; output_path=joinpath(@__DIR__,"..","docs","assets","circulator-benchmark.svg"))
    p = default_circulator()
    delayed_p = default_circulator(tau_arm=.25e-9)
    f = collect(range(0.,15e9;length=1501))
    truth = sample_true_circulator(f,p)
    acquired = acquire_noisy_vna(truth)
    core = circulator_state_space(p)
    delayed_truth = sample_true_circulator(f,delayed_p)
    delayed_acquired = acquire_noisy_vna(delayed_truth)
    deembedded = deembed_exact_common_delay(delayed_acquired.data,2delayed_p.tau_arm;
        provenance="independently specified exact equal arm delays in synthetic benchmark")
    fitted = fit_measurements(deembedded.core)
    raw_fit = fit_measurements(delayed_acquired.data)
    fitted_forward = [response(fitted.model,2pi*x)[2,1] for x in f]
    raw_fit_forward = [response(raw_fit.model,2pi*x)[2,1] for x in f]
    assumptions = fixture_core_priors(fitted.model,p;uniform_sigma=pi*150e6)
    band_certificate = certify_scattering(deembedded.core,fitted.model,assumptions)
    println("15 GHz core certificate: ",band_certificate.status," -- ",band_certificate.reason)
    println("Target reactive/delayed feedback: testing the general finite-echo physical certificate.")

    times = collect(range(0.,3e-9;length=601))
    lumped = oracle_port2_voltage(times,p)
    delayed = oracle_port2_voltage(times,delayed_p)
    delayed_fit = circuitdynamics_transient(fitted.model,times;
        output_port=2,
        resistances=[50.,150.,150.],capacitances=[0.,1e-12,0.],
        delays=fill(delayed_p.tau_arm,3),solver_options=(;adaptive=false,maxstep=1e-12),
        allow_unstable_block=true)
    fit_error = delayed_fit.values - delayed.values
    maximum(abs,fit_error) < 5e-4 ||
        error("fitted delayed S-block exceeds the example's 0.5 mV observed-error threshold")
    short = oracle_port2_voltage(collect(range(0.,.3e-9;length=301)),
        default_circulator(tau_arm=15e-12))
    shifted_times = [max(0.,x-2delayed_p.tau_arm) for x in times]
    naive_shift = zeros(length(times))
    positive = findall(>(2delayed_p.tau_arm),times)
    naive_shift[positive] = oracle_port2_voltage(shifted_times[positive],p).values
    coarse = rk4_delayed_reference(delayed_p;subdivisions=500)
    fine = rk4_delayed_reference(delayed_p;subdivisions=1000)
    coarse_error = [coarse.values[round(Int,t/coarse.step)+1] - delayed.values[j]
        for (j,t) in enumerate(times)]
    fine_error = [fine.values[round(Int,t/fine.step)+1] - delayed.values[j]
        for (j,t) in enumerate(times)]
    maximum(abs,fine_error) < maximum(abs,coarse_error)/3 ||
        error("independent method-of-steps cross-check did not converge as expected")

    wide = acquire_noisy_vna(sample_true_circulator(range(0.,80e9;length=8001),p))
    certificate = certify_scattering(wide.data,fitted.model,assumptions)
    certificate.status == :bounded || error(certificate.reason)
    target_wide = deembed_exact_common_delay(
        acquire_noisy_vna(sample_true_circulator(range(0.,80e9;length=8001),delayed_p)).data,
        2delayed_p.tau_arm;provenance="independently specified exact equal arm delays in synthetic benchmark")
    target_certificate = certify_scattering(target_wide.core,fitted.model,assumptions)
    target_environment = circulator_environment(delayed_p)
    target_times = collect(range(0.,3e-9;length=1201))
    target_run = certify_circuitdynamics_step(target_wide,target_certificate,target_times;
        output_port=2,
        environment_provenance="known matched source and 150 ohm / 1 pF benchmark loads",
        resistances=[50.,150.,150.],capacitances=[0.,1e-12,0.],
        tolerance=.025,solver_options=(;adaptive=false,maxstep=1e-12),allow_unstable_block=true)
    target_trace = target_run.certificate
    target_trace.status == :trusted ||
        error("actual delayed-feedback target did not meet 25 mV: $(target_trace.reason)")
    verify_certificate(target_trace) || error("delayed-feedback target proof did not replay")
    target_incomplete = certify_delayed_feedback_step(deembedded,band_certificate,target_times;
        environment_provenance="same loads, insufficient 15 GHz evidence",
        tolerance=.025,target_environment...)
    target_incomplete.status == :inconclusive && isempty(target_incomplete.segment_radii) ||
        error("incomplete core evidence must not produce a delayed certificate")
    for time in times
        ball = output_ball(target_trace,time)
        actual = delayed.values[searchsortedfirst(times,time)]
        abs(actual-ball.center) <= ball.radius ||
            error("independent physical circulator response escaped the delayed certificate")
    end
    control_p = default_circulator(CL_p2=0.)
    environment = circulator_environment(control_p)
    embedding = embed_environment(fitted.model;environment...)
    control_times = collect(range(0.,2e-9;length=501))
    nominal_system = PortEmbedCertificates._StepSystem(mid.(embedding.A),mid.(embedding.Bu),
        mid.(embedding.Ly),mid.(embedding.Jy))
    control_simulation = circuitdynamics_transient(fitted.model,control_times;
        output_port=2,resistances=[50.,150.,150.],allow_unstable_block=true)
    nominal = control_simulation.values
    trace = certify_step(embedding,certificate,control_times;
        centers=nominal,tolerance=.025,bound_method=:energy)
    trace.status in (:trusted,:partial) || error(trace.reason)
    verify_certificate(trace) || error("control certificate replay failed")
    full_trace = certify_step(embedding,certificate,control_times;
        centers=nominal,tolerance=.1,bound_method=:energy)
    full_trace.status == :trusted ||
        error("no finite full-horizon control band within the explicit 100 mV budget: $(full_trace.reason)")
    verify_certificate(full_trace) || error("full-horizon envelope replay failed")
    uniform_bound = uniform_step_bound(embedding,certificate)
    uniform_bound.status == :bounded || error(uniform_bound.reason)
    uniform_trace = certify_step(embedding,certificate,control_times;
        centers=nominal,tolerance=.025,bound_method=:uniform)
    refined_times = collect(range(0.,2e-9;length=2001))
    refined_simulation = circuitdynamics_transient(fitted.model,refined_times;
        output_port=2,resistances=[50.,150.,150.],allow_unstable_block=true)
    refined_centers = refined_simulation.values
    refined_trace = certify_step(embedding,certificate,refined_times;
        centers=refined_centers,tolerance=.025,bound_method=:uniform)
    uniform_trace.status == refined_trace.status == :trusted ||
        error("uniform circulator control did not meet the 25 mV requirement")
    all(verify_certificate,(uniform_bound,uniform_trace,refined_trace)) ||
        error("uniform control certificate replay failed")
    control_truth = oracle_port2_voltage(control_times,control_p).values
    for (j,time) in enumerate(control_times)
        for checked in (full_trace,uniform_trace)
            ball = output_ball(checked,time)
            abs(control_truth[j]-ball.center) <= ball.radius ||
                error("independent physical KCL oracle escaped certified control ball")
        end
    end
    off_grid = collect(range(.13e-12,1.999e-9;length=101))
    off_grid_truth = oracle_port2_voltage(off_grid,control_p).values
    for (time,truth_value) in zip(off_grid,off_grid_truth), checked in (uniform_trace,refined_trace)
        ball = output_ball(checked,time)
        abs(truth_value-ball.center) <= ball.radius ||
            error("independent off-grid KCL oracle escaped uniform control ball")
    end
    trace.valid_until < last(control_times) &&
        try
            output_ball(trace,nextfloat(trace.valid_until))
            error("untrusted suffix was incorrectly accepted")
        catch exception
            exception isa UntrustedTimeError || rethrow()
        end
    mesh_budgets = (uniform_mesh_budget(uniform_trace,uniform_bound),
                    uniform_mesh_budget(refined_trace,uniform_bound))
    control = (; trace,full_trace,uniform_trace,uniform_bound,refined_trace,mesh_budgets,
        simulation=control_simulation,
        times=control_times,nominal,truth=control_truth)
    rf_bands = frequency_bands(certificate,f,truth)
    case = (; data=acquired.data,truth,delayed_truth,core,fitted,raw_fit,
        fitted_forward,raw_fit_forward,times,lumped,delayed,delayed_fit,fit_error,short,naive_shift,
        coarse_error,fine_error,control,assumptions,band_certificate,rf_bands,
        target_trace,target_incomplete,target_run)
    write_plot(output_path,case)
    comparison_path = joinpath(dirname(output_path),"circulator-uniform.svg")
    write_uniform_comparison(comparison_path,case)
    s0 = response(core,2pi*p.f0)
    @printf("At f0: |S21|=%.8f, insertion loss=%.6f dB, |S12|=%.8f, sigma_max=%.8f\n",
        abs(s0[2,1]),-20log10(abs(s0[2,1])),abs(s0[1,2]),opnorm(s0))
    @printf("VNA generated error <= %.6g, advertised radius %.6g\n",
        delayed_acquired.generated_error_bound,first(delayed_acquired.data.radius))
    @printf("Raw delayed / de-delayed fit RMS: %.6g / %.6g\n",raw_fit.rms,fitted.rms)
    @printf("Verified core shifted bound %.6g; residual tail starts at %.6f GHz\n",
        assumptions.shifted_bound,assumptions.tail.starts_at/(2pi*1e9))
    @printf("Feedthrough-error bound eta=%.6g; delayed core fit order is 6 poles (%d stored states)\n",
        assumptions.feedthrough_radius,size(fitted.model.A,1))
    @printf("RK4 max discrepancies: h=1 ps %.6g V; h=.5 ps %.6g V\n",
        maximum(abs,coarse_error),maximum(abs,fine_error))
    @printf("Fitted delayed S-block observed max error %.6g V (not a certified radius)\n",
        maximum(abs,fit_error))
    @printf("Control certificate %s to %.6f ns; observed full-horizon error %.6g V\n",
        string(trace.status),trace.valid_until*1e9,maximum(abs.(nominal-control_truth)))
    @printf("Full control envelope: finite max radius %.6f mV, independently replayed with 100 mV budget\n",
        maximum(full_trace.segment_radii)*1e3)
    @printf("Uniform control: finite max radius %.6f mV; all 2 ns meet 25 mV\n",
        maximum(uniform_trace.segment_radii)*1e3)
    @printf("All-time physical model-error bound %.6f mV; shifted residual E=%.6g\n",
        uniform_bound.values.model_error*1e3,assumptions.shifted_residual.l2_frobenius)
    for budget in mesh_budgets
        @printf("Mesh %.3f ps: model %.6f mV + max chord %.6f mV + max numerical %.3g mV; max total %.6f mV\n",
            budget.step*1e12,budget.model*1e3,budget.chord*1e3,budget.numeric*1e3,budget.total*1e3)
    end
    @printf("Delayed/reactive target: trusted through %.3f ns; max radius %.6f mV (model %.6f, numeric %.6g, chord %.6f mV)\n",
        target_trace.valid_until*1e9,maximum(target_trace.segment_radii)*1e3,
        maximum(target_trace.model_radii)*1e3,maximum(target_trace.numeric_radii)*1e3,
        maximum(target_trace.chord_radii)*1e3)
    println("Plot: ",abspath(output_path))
    println("Comparison: ",abspath(comparison_path))
    case
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_circulator_benchmark()
end

end
