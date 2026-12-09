module RLCBandwidthPulses

using CircuitDynamics, PortEmbedCertificates, IntervalArithmetic, LinearAlgebra, Printf
include("rlc_fit_diagnostics.jl")
using .RLCFitDiagnostics: abcd_scattering,kcl_voltage
using .RLCFitDiagnostics.RLCMeasurements: measured_rlc,fitted_model
using .RLCFitDiagnostics.SVGPanels: panel

const PEC = PortEmbedCertificates

function pulse_schedule()
    [(on=k*20e-9,off=k*20e-9+2e-9) for k in 0:4]
end

function pulse_edges(schedule)
    sort([(time=t,sign=s) for pulse in schedule
        for (t,s) in ((pulse.on,1.),(pulse.off,-1.))];by=x->x.time)
end

function pulse_grid(schedule)
    times = collect(range(0.,100e-9;length=1001))
    for edge in pulse_edges(schedule)
        append!(times,edge.time .+ collect(range(0.,.5e-9;length=101)))
        edge.time > 0 && append!(times,(prevfloat(edge.time),edge.time,nextfloat(edge.time)))
    end
    sort!(unique!(filter(t -> 0 <= t <= 100e-9,times)))
end

function nominal_system(embedding)
    PEC._StepSystem(mid.(embedding.A),mid.(embedding.Bu),mid.(embedding.Ly),mid.(embedding.Jy))
end

function nominal_pulses(system,times,schedule;voltage=.2)
    values = zeros(length(times))
    for edge in pulse_edges(schedule)
        indices = findall(>=(edge.time),times)
        values[indices] .+= edge.sign.*PEC._step_values(system,times[indices].-edge.time,voltage)
    end
    values
end

function physical_pulse(time,parameters,schedule)
    sum(edge.sign*kcl_voltage(BigFloat(time)-BigFloat(edge.time),parameters)
        for edge in pulse_edges(schedule) if time >= edge.time;init=BigFloat(0.))
end

function elapsed_on(time,schedule)
    duration = interval(0.)
    for pulse in schedule
        time <= pulse.on && continue
        duration += interval(min(time,pulse.off))-interval(pulse.on)
    end
    duration
end

function nominal_age_enclosure(embedding,values,age)
    lo,hi = max(0.,inf(age)),max(0.,sup(age))
    if lo >= 2e-9
        radius = interval(values.nominal_transient_output)*exp(-interval(values.alpha)*interval(lo))
        return values.nominal_dc_output+interval(-sup(radius),sup(radius))
    end
    first = PEC._uniform_nominal_output(embedding,values,lo,.2)
    lo == hi && return first
    last = PEC._uniform_nominal_output(embedding,values,hi,.2)
    chord = PEC._uniform_chord_error(values,interval(hi)-interval(lo),lo)
    interval(min(inf(first),inf(last)),max(sup(first),sup(last)))+
        interval(-sup(chord),sup(chord))
end

function nominal_pulse_enclosure(embedding,values,time,schedule)
    result = interval(0.)
    for edge in pulse_edges(schedule)
        time < edge.time && continue
        result += edge.sign*nominal_age_enclosure(embedding,values,
            interval(time)-interval(edge.time))
    end
    result
end

function pulse_digest(pulse)
    io = IOBuffer()
    PEC._delay_write(io,"RLC bandwidth example: prescribed-wave pulse proof v1")
    for name in keys(pulse)
        name == :snapshot && continue
        PEC._delay_write(io,name)
        PEC._delay_write(io,getproperty(pulse,name))
    end
    bytes2hex(PEC.sha256(take!(io)))
end

function pulse_proof(bound,times,centers,schedule;tolerance=.05)
    embedding,certificate = bound.embedding,bound.scattering
    bound.source_voltage == .2 || throw(ArgumentError("this example uses a 0.2 V source"))
    length(times) >= 2 && first(times) == 0 && all(isfinite,times) && all(>(0),diff(times)) ||
        throw(ArgumentError("pulse grid must increase strictly from zero"))
    length(centers) == length(times) && all(isfinite,centers) ||
        throw(ArgumentError("pulse centers must be finite and match the grid"))
    !isempty(schedule) &&
        all(p -> isfinite(p.on) && isfinite(p.off) && 0 <= p.on < p.off <= last(times),schedule) &&
        all(j -> schedule[j].off <= schedule[j+1].on,1:length(schedule)-1) ||
        throw(ArgumentError("pulse schedule must be finite, ordered, nonoverlapping and within the grid"))
    isfinite(tolerance) && tolerance >= 0 || throw(ArgumentError("invalid pulse accuracy budget"))
    all(matrix -> all(PEC._iv_exact_zero,matrix),(embedding.Bw,embedding.Ca,embedding.Daw)) ||
        throw(ArgumentError("this pulse proof requires prescribed incident waves and no residual feedback"))
    certificate.status == :bounded && bound.status == :bounded ||
        throw(ArgumentError("pulse proof requires verified operator and nominal stability bounds"))
    edges = pulse_edges(schedule)
    all(edge -> edge.time in times,edges) || throw(ArgumentError("pulse edges must be grid boundaries"))
    values = bound.values
    numerical = [sup(abs(nominal_pulse_enclosure(embedding,values,t,schedule)-interval(c)))
        for (t,c) in zip(times,centers)]
    factor = interval(PEC.norm_upper(embedding.Ky))*interval(PEC.norm_upper(embedding.Dau))*interval(.2)
    jump = abs(embedding.Jy[1]*interval(.2))
    model_radii,chord_radii,radii = Float64[],Float64[],Float64[]
    for j in 1:length(times)-1
        left,right = times[j],times[j+1]
        width = interval(right)-interval(left)
        any_on = any(pulse -> right >= pulse.on && left < pulse.off,schedule)
        model = factor*(interval(certificate.eta)*Int(any_on)+
            interval(certificate.gamma21)*sqrt(elapsed_on(right,schedule)))
        chord = interval(0.)
        for edge in edges
            if edge.time <= left
                age = max(0.,inf(interval(left)-interval(edge.time)))
                chord += PEC._uniform_chord_error(values,width,age)
            elseif edge.time == right
                # The fitted feedthrough may jump at the right endpoint even
                # though the physical RLC output is continuous.
                chord += jump
            elseif edge.time < right
                throw(ArgumentError("a pulse edge lies inside an interpolation cell"))
            end
        end
        push!(model_radii,sup(model))
        push!(chord_radii,sup(chord))
        push!(radii,sup(model+chord+interval(max(numerical[j],numerical[j+1]))))
    end
    all(isfinite,radii) || throw(VerificationError("pulse enclosure overflowed"))
    prefix = 0
    for radius in radii
        radius <= tolerance || break
        prefix += 1
    end
    status = prefix == length(radii) ? :trusted : prefix > 0 ? :partial : :inconclusive
    proof = (;status,times,centers,segment_radii=radii,model_radii,chord_radii,numerical,
        valid_until=times[prefix+1],tolerance,bound,schedule)
    (;proof...,snapshot=pulse_digest(proof))
end

function verify_pulse(pulse)
    pulse.status in (:trusted,:partial) && pulse_digest(pulse) == pulse.snapshot || return false
    verify_certificate(pulse.bound) || return false
    fresh = pulse_proof(pulse.bound,pulse.times,pulse.centers,pulse.schedule;tolerance=pulse.tolerance)
    fresh.snapshot == pulse.snapshot
end

function pulse_ball(pulse,time)
    time = PEC._delay_exact_float(time,"pulse query time")
    pulse.status in (:trusted,:partial) && 0 <= time <= pulse.valid_until ||
        throw(UntrustedTimeError("no trusted pulse output at this time"))
    pulse_digest(pulse) == pulse.snapshot ||
        throw(UntrustedTimeError("pulse proof inputs or enclosures were modified"))
    j = clamp(searchsortedlast(pulse.times,time),1,length(pulse.times)-1)
    j = min(j,searchsortedlast(pulse.times,pulse.valid_until)-1)
    weight = (interval(time)-interval(pulse.times[j]))/
        (interval(pulse.times[j+1])-interval(pulse.times[j]))
    center_iv = (1-weight)*interval(pulse.centers[j])+weight*interval(pulse.centers[j+1])
    center = mid(center_iv)
    radius = sup(interval(pulse.segment_radii[j])+abs(center_iv-interval(center)))
    radius <= pulse.tolerance || throw(UntrustedTimeError("pulse query rounding exhausted its accuracy budget"))
    OutputBall(center,radius)
end

function experiment(;comparison=:bandwidth)
    comparison in (:bandwidth,:spacing) ||
        throw(ArgumentError("comparison must be :bandwidth or :spacing"))
    data,parameters,_ = measured_rlc()
    frequencies = copy(data.frequency_hz)
    truth_rf = map(frequencies) do f
        entry = abcd_scattering(f,parameters)[2,1]
        abs(complex(mid(real(entry)),mid(imag(entry))))
    end
    step_times = collect(range(0.,2e-9;length=501))
    step_truth = Float64.(kcl_voltage.(step_times,Ref(parameters)))
    schedule = pulse_schedule()
    train_times = pulse_grid(schedule)
    pulse_truth = Float64.([physical_pulse(t,parameters,schedule) for t in train_times])
    selections = comparison == :bandwidth ?
        map(bandwidth -> findall(<=(bandwidth),frequencies),(.5e9,5e9,40e9)) :
        map(stride -> collect(1:stride:length(frequencies)),(8,4,1))
    rows = map(selections) do selected
        measured = ScatteringData(data.frequency_hz[selected],data.s[:,:,selected];
            radius=data.radius[selected],z0=data.z0)
        bandwidth = last(measured.frequency_hz)
        spacing = maximum(diff(measured.frequency_hz))
        model,fit = fitted_model(measured)
        assumptions = rlc_family_assumptions(model;
            R=(4.98,5.02),L=(1.998e-9,2.002e-9),C=(.4995e-12,.5005e-12),
            sigma=1e10,uniform_sigma=5e9,
            provenance=comparison == :bandwidth ?
                "independent positive RLC component specifications, identical in every bandwidth row" :
                "independent positive RLC component specifications, identical in every spacing row")
        certificate = certify_scattering(measured,model,assumptions)
        embedding = resistive_embedding(model)
        system = nominal_system(embedding)
        step_simulation = circuitdynamics_transient(model,step_times;allow_unstable_block=true)
        step_centers = step_simulation.values
        step = certify_step(embedding,certificate,step_times;
            centers=step_centers,tolerance=.05,bound_method=:uniform)
        source = time -> any(p -> p.on <= time < p.off,schedule) ? .2 : 0.
        pulse_simulation = circuitdynamics_transient(model,train_times;        source,
        allow_unstable_block=true,
            breakpoints=[edge.time for edge in pulse_edges(schedule)],
            solver_options=(;adaptive=false,maxstep=.25e-12))
        pulse_centers = pulse_simulation.values
        bound = uniform_step_bound(embedding,certificate)
        pulse = certificate.status == :bounded && bound.status == :bounded ?
            pulse_proof(bound,train_times,pulse_centers,schedule) :
            (;status=:inconclusive,times=train_times,centers=pulse_centers,
                segment_radii=Float64[],valid_until=0.,tolerance=.05)
        rf = [abs(response(model,2pi*f)[2,1]) for f in frequencies]
        rf_lower,rf_upper = Float64[],Float64[]
        if certificate.status == :bounded
            step.status == :trusted || error("wide-band uniform step did not meet the 50 mV budget")
            verify_certificate(step) && verify_certificate(bound) ||
                error("wide-band step proof did not replay")
            for f in frequencies
                entry = PEC.interval_response(model,2interval(pi)*interval(f))[2,1]
                magnitude = sqrt(real(entry)^2+imag(entry)^2)
                push!(rf_lower,max(0.,inf(magnitude-interval(certificate.gamma2))))
                push!(rf_upper,min(1.,sup(magnitude+interval(certificate.gamma2))))
                actual = abcd_scattering(f,parameters)[2,1]
                actual_magnitude = sqrt(real(actual)^2+imag(actual)^2)
                last(rf_lower) <= inf(actual_magnitude) && sup(actual_magnitude) <= last(rf_upper) ||
                    error("independent physical RF response escaped the full-band certificate")
            end
            pulse.status == :trusted || error("pulse proof did not meet the explicit 50 mV budget")
            verify_pulse(pulse) || error("pulse enclosure did not replay")
            checks = sort!(unique!([collect(range(0.,100e-9;length=101));
                [t for edge in pulse_edges(schedule)
                    for t in (prevfloat(edge.time),edge.time,nextfloat(edge.time)) if 0 <= t <= 100e-9]]))
            for t in checks
                ball = pulse_ball(pulse,t)
                abs(physical_pulse(t,parameters,schedule)-BigFloat(ball.center)) <= BigFloat(ball.radius) ||
                    error("physical pulse truth escaped the continuous pulse enclosure")
            end
            for t in range(0.,2e-9;length=101)
                ball = output_ball(step,t)
                abs(kcl_voltage(t,parameters)-BigFloat(ball.center)) <= BigFloat(ball.radius) ||
                    error("physical step truth escaped the uniform enclosure")
            end
        end
        step_error = maximum(abs.(step_centers-step_truth))
        pulse_error = maximum(abs.(pulse_centers-pulse_truth))
        (;bandwidth,spacing,data=measured,model,fit,certificate,embedding,step,step_centers,
            bound,pulse,rf,rf_lower,rf_upper,step_error,pulse_error,step_simulation,pulse_simulation)
    end
    (;comparison,data,parameters,frequencies,truth_rf,step_times,step_truth,schedule,train_times,pulse_truth,rows)
end

function draw_band(chart,trace;scale=1e3)
    for j in eachindex(trace.segment_radii)
        trace.times[j+1] <= trace.valid_until || break
        c = trace.centers[j:j+1].*scale
        r = trace.segment_radii[j]*scale
        chart.band(trace.times[j:j+1].*1e9,c .- r,c .+ r,"#bfdbfe")
    end
end

function frequency_grid_detail(io,chart,data)
    x,y,w = chart.left+.54*chart.w,chart.top+12,.43*chart.w
    left,right,baseline = x+12,x+w-12,y+42
    print(io,"<rect x=\"$x\" y=\"$y\" width=\"$w\" height=\"68\" fill=\"white\" stroke=\"#cbd5e1\"/>",
        "<text x=\"$(x+10)\" y=\"$(y+17)\" style=\"font-size:11px\">Raw acquisition grid: 0-1 GHz</text>",
        "<path d=\"M$left $baseline H$right\" stroke=\"#94a3b8\"/>")
    for f in data.frequency_hz
        f > 1e9 && break
        position = left+(right-left)*f/1e9
        print(io,"<path d=\"M$position $baseline v-9\" stroke=\"#d97706\" stroke-width=\"1.3\"/>")
    end
    print(io,"<text x=\"$left\" y=\"$(y+59)\" style=\"font-size:10px\">0</text>",
        "<text x=\"$right\" y=\"$(y+59)\" text-anchor=\"end\" style=\"font-size:10px\">1 GHz</text>")
end

function write_plot(path,case)
    mkpath(dirname(path))
    spacing_comparison = case.comparison == :spacing
    step_radius = maximum(row -> maximum(row.step.segment_radii;init=0.),case.rows)*1e3
    pulse_radius = maximum(row -> maximum(row.pulse.segment_radii;init=0.),case.rows)*1e3
    step_peak = maximum(abs,vcat(case.step_truth,[row.step_centers for row in case.rows]...))*1e3
    pulse_values = vcat(case.pulse_truth,[row.pulse.centers for row in case.rows]...).*1e3
    step_limits = (-step_radius-5.,step_peak+step_radius+5.)
    pulse_limits = (minimum(pulse_values)-pulse_radius-5.,maximum(pulse_values)+pulse_radius+5.)
    rf_max = max(1.05,1.05maximum(vcat([row.rf for row in case.rows]...)))
    title = spacing_comparison ?
        "RLC frequency spacing: fixed bandwidth, uniform step and five-pulse response" :
        "RLC measurement bandwidth: S-parameter extrapolation, uniform step and five-pulse response"
    description = spacing_comparison ?
        "Nine panels: all rows use DC-40 GHz, with 160, 80 and 20 MHz spacing from one noisy sweep. Columns show S21 fitting, a uniform-certified step and five 2 ns pulses spaced 20 ns apart. All rows meet the same 50 mV budget; pulse bands tighten with denser frequency sampling." :
        "Nine panels: rows use nested DC-0.5, DC-5 and DC-40 GHz noisy measurements. Columns show full-band S21 fit/extrapolation, a step, and five 2 ns pulses spaced 20 ns apart. Missing certified bands are explicitly labeled. Only the complete-bandwidth row passes the conditional proof."
    heading = spacing_comparison ? "Same RLC, same DC-40 GHz bandwidth, different frequency spacing" :
        "Same RLC, less or more measured bandwidth"
    acquisition = spacing_comparison ?
        "Rows retain nested grids from ONE noisy sweep: 160, 80 and 20 MHz spacing. Shared samples have identical noise; each row is fitted independently." :
        "Rows retain nested prefixes of ONE noisy sweep; all use the same physical priors, source and model order. The independent physical truth is known only for validation."
    backgrounds = spacing_comparison ?
        "RF gray backgrounds: full physical truth and all three fits. Insets show actual sample positions over 0-1 GHz; every acquisition spans the full 40 GHz." :
        "RF gray backgrounds: full physical truth and all three full/extrapolated fits. Black highlights truth inside the measured band; blue is the current row's fit."
    open(path,"w") do io
        print(io,"""<svg xmlns="http://www.w3.org/2000/svg" width="1920" height="1490" viewBox="0 0 1920 1490" role="img">
        <title>$title</title>
        <desc>$description</desc>
        <style>text{font-family:system-ui,sans-serif;font-size:13px;fill:#334155}.title{font-size:17px;font-weight:650}.status{font-size:12px;font-weight:600}.caption{font-size:12px}.grid{stroke:#e2e8f0;stroke-width:1}</style>
        <rect width="1920" height="1490" fill="white"/>
        <text x="30" y="30" style="font-size:25px;font-weight:700">$heading</text>
        <text x="30" y="55">$acquisition</text>
        <text x="30" y="80">$backgrounds</text>
        <text x="30" y="105">R=5.004 ohm, L=2.001 nH, C=0.5002 pF; matched 50 ohm source/load; 0.2 V drive. Pulse train: 5 pulses, period 20 ns, ON 2 ns (10% duty).</text>
        """)
        for (i,row) in enumerate(case.rows)
            y = 130+(i-1)*420
            ghz = row.bandwidth/1e9
            measured = findall(<=(row.bandwidth),case.frequencies)
            extrapolated = last(measured):length(case.frequencies)
            available = row.certificate.status == :bounded
            row_label = spacing_comparison ? @sprintf("df=%.0f MHz",row.spacing/1e6) :
                @sprintf("DC-%.1f GHz",ghz)
            a = panel(io,10,y,620,400;title=@sprintf("(a%d) %s: %d samples",i,row_label,length(row.data.frequency_hz)),
                xlabel="Frequency (GHz)",ylabel="|S21| (linear)",xlim=(0.,40.),ylim=(0.,rf_max),
                status=available ? (spacing_comparison ?
                    @sprintf("FINITE RF band; residual gain gamma2 = %.5f",row.certificate.gamma2) :
                    "FINITE certified RF band (light blue)") : "NO FINITE CERTIFIED BAND: missing tail coverage",
                caption=spacing_comparison ? "Orange dots: display-thinned data. Inset: actual frequency grid." :
                    "Orange dots: data. Vertical mark: bandwidth limit. Long dashes: extrapolation.")
            print(io,"<rect x=\"$(a.left)\" y=\"$(a.top)\" width=\"$(a.xp(ghz)-a.left)\" height=\"$(a.h)\" fill=\"#ffedd5\" fill-opacity=\".35\"/>")
            if available
                a.band(case.frequencies./1e9,row.rf_lower,row.rf_upper,"#bfdbfe")
            end
            for background in case.rows
                a.line(case.frequencies./1e9,background.rf,"#cbd5e1";dash="5 4",stroke=1.5)
            end
            a.line(case.frequencies./1e9,case.truth_rf,"#9ca3af";stroke=2.4)
            a.line(case.frequencies[measured]./1e9,case.truth_rf[measured],"#111827";stroke=2.6)
            a.line(case.frequencies[measured]./1e9,row.rf[measured],"#2563eb";dash="6 4",stroke=1.8)
            a.line(case.frequencies[extrapolated]./1e9,row.rf[extrapolated],"#2563eb";dash="11 5",stroke=1.8)
            samples = 1:max(1,cld(length(row.data.frequency_hz),60)):length(row.data.frequency_hz)
            a.dots(row.data.frequency_hz[samples]./1e9,abs.(row.data.s[2,1,samples]),"#d97706";radius=1.5)
            x = a.xp(ghz)
            print(io,"<path d=\"M$x $(a.top) v$(a.h)\" stroke=\"#64748b\" stroke-dasharray=\"3 3\"/>")
            spacing_comparison && frequency_grid_detail(io,a,row.data)
            b = panel(io,650,y,620,400;title=@sprintf("(b%d) %s: step response",i,row_label),
                xlabel="Time (ns)",ylabel="Port-2 voltage (mV)",xlim=(0.,2.),ylim=step_limits,
                status=available ? @sprintf("FINITE uniform band; max radius %.2f mV",maximum(row.step.segment_radii)*1e3) :
                    "NO FINITE CERTIFIED BAND: bandwidth gap",
                caption=available ? "Conditional uniform step proof; complete frequency evidence." :
                    "Curves are display-only, not trusted output.")
            available && draw_band(b,row.step)
            b.line(case.step_times.*1e9,case.step_truth.*1e3,"#111827";stroke=2.6)
            b.line(case.step_times.*1e9,row.step_centers.*1e3,"#2563eb";dash="6 4",stroke=1.8)
            c = panel(io,1290,y,620,400;title=@sprintf("(c%d) %s: five pulses",i,row_label),
                xlabel="Time (ns)",ylabel="Port-2 voltage (mV)",xlim=(0.,100.),ylim=pulse_limits,
                status=available ? @sprintf("FINITE pulse band; max radius %.2f mV",maximum(row.pulse.segment_radii)*1e3) :
                    "NO FINITE CERTIFIED BAND: bandwidth gap",
                caption="Gray top bars: input ON. Pulse proof uses finite input energy.")
            for pulse in case.schedule
                print(io,"<rect x=\"$(c.xp(pulse.on*1e9))\" y=\"$(c.top)\" width=\"$(c.xp(pulse.off*1e9)-c.xp(pulse.on*1e9))\" height=\"5\" fill=\"#9ca3af\"/>")
            end
            available && draw_band(c,row.pulse)
            c.line(case.train_times.*1e9,case.pulse_truth.*1e3,"#111827";stroke=2.6)
            c.line(case.train_times.*1e9,row.pulse.centers.*1e3,"#2563eb";dash="6 4",stroke=1.8)
        end
        conclusion = spacing_comparison ?
            "Denser sampling tightens between-frequency uncertainty. Uniform step bands barely change here because independent shifted-residual evidence dominates." :
            "Good-looking extrapolation is not a certificate. No band is fabricated for the two insufficient-bandwidth rows."
        print(io,"<text x=\"30\" y=\"1430\" style=\"font-weight:650\">$conclusion</text>",
            "<text x=\"30\" y=\"1455\">Same axes down each column; explicit 50 mV accuracy budget. Pulse intervals cover all ten source edges, numerical error and continuous interpolation.</text></svg>")
    end
    path
end

function main()
    case = experiment()
    path = write_plot(joinpath(@__DIR__,"..","docs","assets","rlc-bandwidth-pulses.svg"),case)
    for row in case.rows
        @printf("DC-%g GHz, %d samples: fit RMS %.6g, scattering %s, step %s, pulse %s\n",
            row.bandwidth/1e9,length(row.data.frequency_hz),row.fit.rms_error,
            string(row.certificate.status),string(row.step.status),string(row.pulse.status))
        @printf("  observed step / pulse errors: %.6f / %.6f mV (diagnostics, not certificates)\n",
            1e3row.step_error,1e3row.pulse_error)
        if row.certificate.status == :bounded
            @printf("  step max %.6f mV; pulse max %.6f mV; physical tail starts %.6f GHz\n",
                1e3maximum(row.step.segment_radii),1e3maximum(row.pulse.segment_radii),
                row.certificate.assumptions.tail.starts_at/(2pi*1e9))
        end
    end
    println("Pulse source: five 0.2 V pulses, 20 ns period, 2 ns ON, horizon 100 ns.")
    println("Plot: ",abspath(path))
    case
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()

end
