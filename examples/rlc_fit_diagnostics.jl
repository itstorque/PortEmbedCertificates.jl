module RLCFitDiagnostics

using CircuitDynamics, PortEmbedCertificates, IntervalArithmetic, LinearAlgebra, Printf
include("rlc_measurements.jl")
using .RLCMeasurements
include("svg_panels.jl")
using .SVGPanels: panel

const PEC = PortEmbedCertificates

function abcd_scattering(frequency,parameters;z0=50.)
    omega = 2interval(pi)*interval(frequency)
    series = interval(parameters.R)+im*omega*interval(parameters.L)
    shunt = im*omega*interval(parameters.C)
    den = 2+series*shunt+series/interval(z0)+shunt*interval(z0)
    forward = 2/den
    [(series*shunt+series/interval(z0)-shunt*interval(z0))/den forward;
     forward (-series*shunt+series/interval(z0)-shunt*interval(z0))/den]
end

function kcl_voltage(time,parameters;source_voltage=.2,source_resistance=50.,load_resistance=50.)
    setprecision(BigFloat,256) do
        r,l,c,vs,rs,rl = BigFloat.((parameters.R,parameters.L,parameters.C,
            source_voltage,source_resistance,load_resistance))
        alpha = ((rs+r)/l+1/(rl*c))/2
        omega2 = ((rs+r)/rl+1)/(l*c)
        omega2 > alpha^2 || throw(ArgumentError("this diagnostic uses an underdamped RLC fixture"))
        omega = sqrt(omega2-alpha^2)
        dc = vs*rl/(rs+r+rl)
        dc*(1-exp(-alpha*BigFloat(time))*
            (cos(omega*BigFloat(time))+alpha/omega*sin(omega*BigFloat(time))))
    end
end

function rf_diagnostics(data,parameters,model,noiseless_model,certificate)
    frequencies = collect(range(0.,last(data.frequency_hz);length=4001))
    truth = Array{ComplexF64}(undef,2,2,length(frequencies))
    estimate,noiseless = similar(truth),similar(truth)
    lower,upper = Float64[],Float64[]
    for (j,f) in enumerate(frequencies)
        true_interval = abcd_scattering(f,parameters)
        truth[:,:,j] = complex.(mid.(real.(true_interval)),mid.(imag.(true_interval)))
        estimate[:,:,j] = response(model,2pi*f)
        noiseless[:,:,j] = response(noiseless_model,2pi*f)
        nominal = PEC.interval_response(model,2interval(pi)*interval(f))[2,1]
        magnitude = sqrt(real(nominal)^2+imag(nominal)^2)
        lo = max(0.,inf(magnitude-interval(certificate.gamma2)))
        hi = min(1.,sup(magnitude+interval(certificate.gamma2)))
        true_magnitude = sqrt(real(true_interval[2,1])^2+imag(true_interval[2,1])^2)
        lo <= inf(true_magnitude) && sup(true_magnitude) <= hi ||
            error("independent ABCD response escaped the certified RF band")
        push!(lower,lo)
        push!(upper,hi)
    end
    residuals = similar(data.s)
    measurement_squared = 0.
    for (j,f) in enumerate(data.frequency_hz)
        true_interval = abcd_scattering(f,parameters)
        error_bound = PEC.norm_upper(PEC._complex_enclosure(data.s[:,:,j])-true_interval)
        error_bound <= data.radius[j] || error("measurement error exceeds the supplied deterministic tube")
        true_point = complex.(mid.(real.(true_interval)),mid.(imag.(true_interval)))
        measurement_squared += sum(abs2,data.s[:,:,j]-true_point)
        residuals[:,:,j] = response(model,2pi*f)-data.s[:,:,j]
    end
    (; frequencies,truth,estimate,noiseless,lower,upper,
        measured_rms=sqrt(measurement_squared/length(data.s)),
        fitted_rms=sqrt(sum(abs2,residuals)/length(residuals)),
        max_fit_error=maximum(abs,estimate-truth),
        max_s21_error=maximum(abs,estimate[2,1,:]-truth[2,1,:]),
        max_noiseless_error=maximum(abs,noiseless-truth))
end

function tighter_transient(compiled,times)
    circuit = compiled.result.circuit
    initial = Dict(name=>0. for name in circuit.storage_names)
    result = solve_transient(circuit,times;initial,
        waveforms=Dict("vdrive"=>(_ -> .2)),reltol=1e-10,vntol=1e-12,trtol=1,energy=false)
    (; times=copy(result.time),values=node_voltage(result,"p2"),result)
end

function experiment()
    data,parameters,network = measured_rlc()
    model,fit = fitted_model(data)
    noiseless_data = ScatteringData(data.frequency_hz,network.s;radius=0.,z0=50.)
    noiseless_model,noiseless_fit = fitted_model(noiseless_data)
    assumptions = family_assumptions(model)
    certificate = certify_scattering(data,model,assumptions)
    certificate.status == :bounded || throw(VerificationError(certificate.reason))
    rf = rf_diagnostics(data,parameters,model,noiseless_model,certificate)
    times = collect(range(0.,2e-9;length=501))
    embedding = resistive_embedding(model)
    compiled = circuitdynamics_step(model,times)
    fine_compiled = circuitdynamics_step(model,collect(range(0.,2e-9;length=2001)))
    tight_compiled = tighter_transient(compiled,times)
    fine_compiled.times[1:4:end] == times || error("fine and coarse validation times do not coincide")
    nominal_intervals = [exact_output(embedding,.2,t) for t in times]
    nominal = mid.(nominal_intervals)
    nominal_radius = maximum(sup(abs(value-interval(mid(value)))) for value in nominal_intervals)
    nominal_radius < 1e-10 || error("nominal reference enclosure is too wide to resolve the diagnostic")
    truth = Float64.(kcl_voltage.(times,Ref(parameters)))
    model_error = nominal-truth
    numerical_error = compiled.values-nominal
    total_error = compiled.values-truth
    fine_numerical_error = fine_compiled.values[1:4:end]-nominal
    fine_total_error = fine_compiled.values[1:4:end]-truth
    tight_numerical_error = tight_compiled.values-nominal
    tight_total_error = tight_compiled.values-truth
    maximum(abs.(total_error-model_error-numerical_error)) < 1e-15 ||
        error("fit/solver error decomposition failed")
    trace = certify_step(embedding,certificate,times;centers=compiled.values,
        tolerance=.025,bound_method=:energy)
    trace.status == :trusted && verify_certificate(trace) ||
        error("original RLC fit certificate did not replay")
    true_embedding = resistive_embedding(rlc_model(;parameters...))
    compiled_true = circuitdynamics_step(rlc_model(;parameters...),times)
    shared_solver_difference = maximum(abs.(compiled.values-compiled_true.values))
    for (t,exact,reference) in zip(times,kcl_voltage.(times,Ref(parameters)),
                                 [exact_output(true_embedding,.2,t) for t in times])
        # The independent KCL formula and rounded state-space realization need
        # not agree bit-for-bit; resolve their difference well below 1 nV.
        abs(exact-BigFloat(mid(reference))) <= BigFloat(sup(abs(reference-interval(mid(reference)))))+big"1e-13" ||
            error("independent KCL and state-space references disagree")
        ball = output_ball(trace,t)
        abs(exact-BigFloat(ball.center)) <= BigFloat(ball.radius) ||
            error("independent physical RLC solution escaped the certified time band")
    end
    for t in range(.37e-12,1.999e-9;length=101)
        ball = output_ball(trace,t)
        abs(kcl_voltage(t,parameters)-BigFloat(ball.center)) <= BigFloat(ball.radius) ||
            error("off-grid physical RLC solution escaped the certified band")
    end
    dc_truth = abcd_scattering(0.,parameters)[2,1]
    dc_error = .1*(real(response(model,0.)[2,1])-mid(real(dc_truth)))
    abs(last(model_error)-dc_error) < 1e-10 || error("DC fit bias does not explain the settled model error")
    (; data,parameters,model,fit,noiseless_model,noiseless_fit,certificate,rf,times,
        compiled,fine_compiled,tight_compiled,nominal,nominal_radius,truth,model_error,numerical_error,
        total_error,fine_numerical_error,fine_total_error,tight_numerical_error,tight_total_error,
        shared_solver_difference,dc_error,trace)
end

function write_plot(path,case)
    mkpath(dirname(path))
    open(path,"w") do io
        print(io,"""<svg xmlns="http://www.w3.org/2000/svg" width="1400" height="1170" viewBox="0 0 1400 1170" role="img">
        <title>Why a measured RLC rational fit has nonzero error</title>
        <desc>The true RLC response, noisy measurements and two-pole fit are compared in frequency and time. Enlarged residual panels separate fitting error from transient integration error. Finite certified bands appear in the full-response panels, not in the explicitly labeled residual zooms.</desc>
        <style>text{font-family:system-ui,sans-serif;font-size:13px;fill:#334155}.title{font-size:17px;font-weight:650}.status{font-size:12px;font-weight:600}.caption{font-size:12px}.grid{stroke:#e2e8f0;stroke-width:1}</style>
        <rect width="1400" height="1170" fill="white"/>
        <text x="30" y="30" style="font-size:23px;font-weight:700">Why the noisy RLC fit is not exactly the physical circuit</text>
        <text x="30" y="55">A real two-pole vector fit, not a deliberately biased model. Black = physical truth; blue dashed = estimate (or its error in zoom panels).</text>
        <text x="30" y="78">A/C show finite conditional certified bands. B/D enlarge observed errors; their omitted certified bands are NOT replaced by empirical envelopes.</text>
        """)
        rf = case.rf
        a = panel(io,10,100,680,430;title="A. Measured S21 and its rational fit",
            xlabel="Frequency (GHz)",ylabel="|S21| (linear)",xlim=(0.,40.),ylim=(0.,1.02),
            status=@sprintf("FINITE certified RF band; global residual bound %.3g",case.certificate.gamma2),
            caption="Orange dots: noisy VNA samples (every 20th shown). They nearly overlap at this scale.")
        a.band(rf.frequencies./1e9,rf.lower,rf.upper,"#bfdbfe")
        selected = 1:20:length(case.data.frequency_hz)
        a.dots(case.data.frequency_hz[selected]./1e9,abs.(case.data.s[2,1,selected]),"#d97706")
        a.line(rf.frequencies./1e9,abs.(rf.truth[2,1,:]),"#111827";stroke=2.6)
        a.line(rf.frequencies./1e9,abs.(rf.estimate[2,1,:]),"#2563eb";dash="6 4",stroke=1.8)
        error_rf = abs.(rf.estimate[2,1,:]-rf.truth[2,1,:]).*1e6
        clean_error_rf = abs.(rf.noiseless[2,1,:]-rf.truth[2,1,:]).*1e6
        b = panel(io,710,100,680,430;title="B. RF fitting error, magnified",
            xlabel="Frequency (GHz)",ylabel="Complex S21 error (ppm)",xlim=(0.,40.),
            ylim=(-.05maximum(error_rf),1.15maximum(error_rf)),
            status="DIAGNOSTIC ZOOM, not a confidence band; finite certified RF band is in A",
            caption="Error is |S21_fit - S21_true|, including phase. Gray dotted: noiseless fit, same order.",
            truth_label="Truth baseline (0)",estimate_label="Fit error")
        b.line(rf.frequencies./1e9,zeros(length(error_rf)),"#111827";stroke=2.6)
        b.line(rf.frequencies./1e9,clean_error_rf,"#64748b";dash="2 3",stroke=1.8)
        b.line(rf.frequencies./1e9,error_rf,"#2563eb";dash="6 4",stroke=1.8)
        indices = findall(<=(.252e-9),case.times)
        lower = minimum(minimum(case.trace.centers[j:j+1])-case.trace.segment_radii[j]
            for j in 1:last(indices)-1)*1e3
        upper = maximum(maximum(case.trace.centers[j:j+1])+case.trace.segment_radii[j]
            for j in 1:last(indices)-1)*1e3
        limits = (5floor((lower-2.5)/5),5ceil((upper+2.5)/5))
        c = panel(io,10,550,680,430;title="C. Physical step and compiled fitted S-block",
            xlabel="Time (ns)",ylabel="Port-2 voltage (mV)",xlim=(0.,.25),ylim=limits,
            status=@sprintf("FINITE certified time band; full 2 ns radius at most %.3f mV",
                1e3maximum(case.trace.segment_radii)),
            caption="0.2 V step; 50 ohm source/load. Black: independent KCL solution. Blue: compiled S-block.")
        for j in 1:last(indices)-1
            centers = case.trace.centers[j:j+1].*1e3
            radius = case.trace.segment_radii[j]*1e3
            c.band(case.times[j:j+1].*1e9,centers .- radius,centers .+ radius,"#bfdbfe")
        end
        c.line(case.times[indices].*1e9,case.truth[indices].*1e3,"#111827";stroke=2.6)
        c.line(case.times[indices].*1e9,case.compiled.values[indices].*1e3,"#2563eb";dash="6 4",stroke=1.8)
        error_scale = 1.15e6*maximum(abs,vcat(case.model_error,case.tight_numerical_error,case.tight_total_error))
        d = panel(io,710,550,680,430;title="D. Tighter TD integration isolates the fit error",
            xlabel="Time (ns)",ylabel="Error relative to true RLC (uV)",xlim=(0.,2.),
            ylim=(-error_scale,error_scale),
            status="DIAGNOSTIC ZOOM, SAME fit with tighter solver; this is not a certified band",
            caption="Orange: tighter TD solver error. Purple: tighter total = fit error + solver error.",
            truth_label="Truth baseline (0)",estimate_label="Fit-only error")
        d.line(case.times.*1e9,zeros(length(case.times)),"#111827";stroke=2.6)
        d.line(case.times.*1e9,case.tight_numerical_error.*1e6,"#d97706";stroke=1.8)
        d.line(case.times.*1e9,case.tight_total_error.*1e6,"#9333ea";stroke=1.8)
        d.line(case.times.*1e9,case.model_error.*1e6,"#2563eb";dash="6 4",stroke=2.)
        print(io,"<text x=\"30\" y=\"1020\" style=\"font-weight:650\">The RLC is exactly second order: the noiseless two-pole control is near roundoff. No truncation error is needed to explain this case.</text>",
            "<text x=\"30\" y=\"1045\">",
            @sprintf("Observed maxima at 4 ps samples: fit-only %.4f uV; TD solver %.4f uV; total %.4f uV. Maxima occur at different times.",
                1e6maximum(abs,case.model_error),1e6maximum(abs,case.numerical_error),1e6maximum(abs,case.total_error)),
            "</text><text x=\"30\" y=\"1070\">",
            @sprintf("Same fit, tighter internal tolerances (panel D): max solver %.4f uV; total %.4f uV at the same validation times.",
                1e6maximum(abs,case.tight_numerical_error),1e6maximum(abs,case.tight_total_error)),
            "</text><text x=\"30\" y=\"1095\">",
            @sprintf("Requesting 1 ps OUTPUT samples alone, with unchanged internal tolerances, leaves the solver error about %.4f uV.",
                1e6maximum(abs,case.fine_numerical_error)),
            "</text><text x=\"30\" y=\"1120\">A fit to noisy samples need not equal the true transfer; solving that fitted model numerically adds a separate error.</text>",
            "<text x=\"30\" y=\"1145\">Observed residuals are not the certificate: the finite band also covers every admissible response, evidence gaps and interpolation.</text></svg>")
    end
    path
end

function main()
    case = experiment()
    path = write_plot(joinpath(@__DIR__,"..","docs","assets","rlc-fit-diagnostics.svg"),case)
    @printf("Noisy fit RMS to measurements: %.9g; noiseless fit RMS: %.9g\n",
        case.fit.rms_error,case.noiseless_fit.rms_error)
    @printf("Dense RF max complex error: S21 %.9g; all entries %.9g; noiseless all entries %.9g\n",
        case.rf.max_s21_error,case.rf.max_fit_error,case.rf.max_noiseless_error)
    @printf("At 4 ps samples, max fit-only / solver / total errors: %.9f / %.9f / %.9f uV\n",
        1e6maximum(abs,case.model_error),1e6maximum(abs,case.numerical_error),1e6maximum(abs,case.total_error))
    @printf("At coincident validation times, 1 ps solver / total errors: %.9f / %.9f uV\n",
        1e6maximum(abs,case.fine_numerical_error),1e6maximum(abs,case.fine_total_error))
    @printf("Tighter integration solver / total errors: %.9f / %.9f uV\n",
        1e6maximum(abs,case.tight_numerical_error),1e6maximum(abs,case.tight_total_error))
    @printf("Legacy comparison of TWO compiled simulations: %.9f uV (not the full physical error)\n",
        1e6case.shared_solver_difference)
    @printf("Predicted settled fit bias from S21(0): %.9f uV\n",case.dc_error*1e6)
    @printf("Nominal reference enclosure radius <= %.3g V; max certified radius %.6f mV\n",
        case.nominal_radius,1e3maximum(case.trace.segment_radii))
    println("Plot: ",abspath(path))
    case
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()

end
