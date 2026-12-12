module RaisedCosineRLC

using CircuitDynamics, PortEmbedCertificates, IntervalArithmetic
using LinearAlgebra, Random, Printf
include("svg_panels.jl")
using .SVGPanels: panel

const PEC = PortEmbedCertificates
const SECTIONS = [
    (;R=0.08,L=0.55,C=0.65),
    (;R=0.08,L=0.75,C=0.80),
    (;R=0.08,L=0.95,C=1.00),
    (;R=0.08,L=1.15,C=1.15),
    (;R=0.08,L=1.40,C=1.35),
    (;R=0.08,L=1.65,C=1.55),
]
const SOURCE_R = 0.3
const LOAD_R = 4.0
const AMPLITUDE = 0.2
const PULSE_DURATION = 2.0

function section_netlist(k, p)
    """
    R$k n$(k-1) m$k $(p.R)
    L$k m$k n$k $(p.L)
    C$k n$k 0 $(p.C)
    """
end

function measured_section(k;points=4097,noise=1e-5,bias=2e-4)
    p = SECTIONS[k]
    frequencies = collect(range(0.,2.;length=points))
    physical = sample_rlc_scattering(frequencies;p...,z0=1.)
    measured = copy(physical.s)
    rng = MersenneTwister(1900+k)
    for j in eachindex(measured)
        measured[j] *= 1+bias
        measured[j] += noise*complex(rand(rng)-.5,rand(rng)-.5)
    end
    data = ScatteringData(frequencies,measured;radius=2abs(bias)+2noise,z0=1.)
    fit = vector_fit(Network(Frequency(frequencies),measured;z0=1.);
        poles=2,iterations=10,passivity=false)
    model = rational_scattering(fit)
    priors = rlc_family_assumptions(model;
        R=(p.R*(1-1e-4),p.R*(1+1e-4)),
        L=(p.L*(1-1e-4),p.L*(1+1e-4)),
        C=(p.C*(1-1e-4),p.C*(1+1e-4)),sigma=.2,
        provenance="independently specified series-RL/shunt-C topology and 0.01% component boxes")
    certificate = certify_scattering(data,model,priors)
    certificate.status==:bounded || error("section $k: $(certificate.reason)")
    for j in eachindex(frequencies)
        norm(data.s[:,:,j]-physical.s[:,:,j]) <= data.radius[j] ||
            error("section $k: injected measurement error escaped its matrix tube")
    end
    (;data,fit,model,certificate)
end

function physical_system()
    n = length(SECTIONS)
    a,b,c = zeros(2n,2n),zeros(2n,1),zeros(1,2n)
    for (k,p) in enumerate(SECTIONS)
        i,v = 2k-1,2k
        a[i,i] = -(p.R+(k==1 ? SOURCE_R : 0.))/p.L
        a[i,v] = -1/p.L
        if k==1
            b[i,1] = 1/p.L
        else
            a[i,v-2] = 1/p.L
        end
        a[v,i] = 1/p.C
        if k==n
            a[v,v] = -1/(LOAD_R*p.C)
        else
            a[v,i+2] = -1/p.C
        end
    end
    c[1,end] = 1.
    (;A=a,B=b,C=c,D=zeros(1,1))
end

# Independent diagnostic only; production centers come from CircuitDynamics.
function affine_reference(system,source,times)
    all(k->k in times,source.knots) || error("reference grid must contain every source corner")
    n = size(system.A,1)
    flow = zeros(n+2,n+2)
    flow[1:n,1:n] = system.A
    flow[1:n,n+1] = vec(system.B)
    flow[n+1,n+2] = 1.
    transitions = Dict{Float64,Matrix{Float64}}()
    state = zeros(n)
    values = Float64[]
    for j in eachindex(times)
        u = PEC.source_value(source,times[j])
        push!(values,(system.C*state)[1]+system.D[1]*u)
        j==length(times) && break
        h = times[j+1]-times[j]
        slope = (PEC.source_value(source,times[j+1])-u)/h
        transition = get!(() -> exp(flow*h),transitions,h)
        state = (transition*[state;u;slope])[1:n]
    end
    values
end

function experiment(;points=4097,noise=1e-5,bias=2e-4,horizon=12.,tolerance=.003)
    isfinite(horizon) && horizon>=PULSE_DURATION && isinteger(256horizon) ||
        throw(ArgumentError("horizon must be at least two seconds and an exact multiple of 1/256 second"))
    base = """
    Vdrive source 0 DC 0
    Rsource source n0 $SOURCE_R
    Rload n6 0 $LOAD_R
    """
    measured = Dict(k=>measured_section(k;points,noise,bias) for k in (1,3,5))
    physical_netlist = base*join(section_netlist(k,p) for (k,p) in enumerate(SECTIONS))
    environment = base*join(section_netlist(k,SECTIONS[k]) for k in (2,4,6))
    bindings = [ScatteringBlockBinding("xsection$k",measured[k].certificate;
        ports=[("n$(k-1)","0"),("n$k","0")]) for k in (1,3,5)]
    network = circuitdynamics_linear_network(environment;
        blocks=bindings,outputs=[CircuitVoltage("n6")],allow_unstable_blocks=true,
        provenance="six-section, 20-passive-component RLC ladder; sections 1/3/5 independently measured and fitted")
    knots = collect((0:64)./32)
    source = ScalarWaveform(knots,
        AMPLITUDE/2 .* (1 .- cos.(2pi.*knots./PULSE_DURATION)))
    times = collect((0:Int(256horizon))./256)
    options = (;method=:trbdf2,adaptive=false,maxstep=1/2048,energy=false)
    println("certifying ",length(times)," points; ",size(network.embedding.A,1)," nominal states")
    run = certify_circuitdynamics_network_waveform(network,source,times;
        tolerance,solver_options=options)
    trace = run.certificate
    println("status: ",trace.status,"; valid until ",trace.valid_until,"; ",trace.reason)
    if !isempty(trace.segment_radii)
        println("maximum radii: model=",maximum(trace.model_radii),
            "; numerical=",maximum(trace.numerical_left),
            "; chord=",maximum(trace.interpolation_radii),
            "; total=",maximum(trace.segment_radii))
    end
    compiled = compile_nonlinear(ModelAssembly(ModelRegistry(),parse_netlist(physical_netlist)))
    initial = Dict(name=>0. for name in compiled.storage_names)
    truth = solve_transient(compiled,trace.times;initial,options...,
        waveforms=Dict("vdrive"=>(t->PEC.source_value(source,t))),breakpoints=source.knots)
    truth.time==trace.times || error("physical solver did not retain the requested grid")
    physical = node_voltage(truth,"n6")
    error_values = vec(run.simulation.values)-physical
    println("peak output=",maximum(abs,physical),"; peak observed error=",maximum(abs,error_values))
    system = physical_system()
    e = trace.embedding
    nominal_system = (;A=mid.(e.A),B=mid.(e.Bu),C=mid.(e.Ly),D=mid.(e.Jy))
    reference_times = collect((0:Int(512horizon))./512)
    reference_times[1:2:end]==trace.times || error("reference and native output grids differ")
    physical_reference = affine_reference(system,source,reference_times)
    fitted_reference = affine_reference(nominal_system,source,reference_times)
    model_error = fitted_reference[1:2:end]-physical_reference[1:2:end]
    differential_solver_error = error_values-model_error
    refined = solve_transient(compiled,trace.times;initial,options...,
        maxstep=1/4096,
        waveforms=Dict("vdrive"=>(t->PEC.source_value(source,t))),breakpoints=source.knots)
    refined.time==trace.times || error("refined physical solver did not retain the requested grid")
    solver_error = maximum(abs,physical-physical_reference[1:2:end])
    refined_solver_error = maximum(abs,node_voltage(refined,"n6")-physical_reference[1:2:end])
    frequencies = collect((0:4500)./10000)
    loaded_gain(s,f) = (s.C*((2pi*im*f*I-s.A)\s.B)+s.D)[1]
    frequency_truth = [abs(loaded_gain(system,f)) for f in frequencies]
    frequency_fit = [abs(loaded_gain(nominal_system,f)) for f in frequencies]
    peaks = [j for j in 2:length(frequencies)-1
        if frequency_truth[j]>frequency_truth[j-1] && frequency_truth[j]>frequency_truth[j+1]]
    eigenvalues = eigvals(system.A)
    modal_frequencies = sort([imag(v)/(2pi) for v in eigenvalues if imag(v)>0])
    (;measured,physical_netlist,network,source,run,trace,truth,physical,error_values,
        system,reference_times,physical_reference,fitted_reference,model_error,
        differential_solver_error,solver_error,refined_solver_error,frequencies,
        frequency_truth,frequency_fit,peaks,modal_frequencies,eigenvalues)
end

function validate(case)
    trace = case.trace
    trace.status==:trusted || error("default benchmark did not certify its full horizon: $(trace.reason)")
    verify_certificate(trace) || error("waveform certificate replay failed")
    verify_certificate(case.network) || error("native network/reduction replay failed")
    length(case.modal_frequencies)==6 || error("expected six oscillatory mode pairs")
    maximum(real,case.eigenvalues)<0 || error("physical reference is not strictly stable")
    length(case.peaks)>=3 || error("fewer than three resolved loaded-frequency peaks")
    first(case.source.right)==last(case.source.right)==0 ||
        error("raised-cosine PWL pulse must start and finish at zero")
    case.refined_solver_error < case.solver_error/2 ||
        error("native RLC step refinement did not reduce the independent KCL discrepancy")
    case.solver_error<1e-7 || error("native RLC solver discrepancy obscures the comparison")
    maximum(abs,case.error_values)>100case.solver_error ||
        error("observed model difference is not resolved above physical solver error")
    ratios = Float64[]
    for (j,t) in enumerate(case.reference_times)
        if isodd(j)
            k = (j+1)÷2
            center,radius = interval(trace.right_centers[k]),trace.right_radii[k]
            abs(case.physical[k]-trace.right_centers[k])<=radius ||
                error("native physical RLC sample escaped the output ball")
        else
            k = j÷2
            center = (interval(trace.right_centers[k])+interval(trace.left_centers[k+1]))/2
            radius = trace.segment_radii[k]
        end
        discrepancy = sup(abs(interval(case.physical_reference[j])-center))
        discrepancy<=radius || error("independent KCL check escaped the recorded enclosure at $t")
        if radius>0
            push!(ratios,discrepancy/radius)
        end
    end
    for k in unique(round.(Int,range(1,length(trace.segment_radii);length=17)))
        ball = output_ball(trace,case.reference_times[2k])
        abs(case.physical_reference[2k]-ball.center)<=ball.radius ||
            error("public midpoint query disagrees with the reference check")
    end
    maximum(ratios)
end

function write_plot(path,case)
    mkpath(dirname(path))
    trace,t = case.trace,case.trace.times
    max_radius = maximum(trace.segment_radii)
    limits = (1e3minimum(case.physical)-1e3max_radius-5,
              1e3maximum(case.physical)+1e3max_radius+5)
    residual_limit = 1.2e6maximum(abs,case.error_values)
    open(path,"w") do io
        print(io,"""<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="1220" viewBox="0 0 1440 1220" role="img">
        <title>PWL raised-cosine pulse through a multi-resonant RLC ladder</title>
        <desc>A six-section RLC ladder is compared with the same circuit in which three sections are noisy fitted S-parameter blocks. Panels show the pulse, four resolved loaded-frequency peaks, native physical and fitted responses with a rigorous conditional band, and a diagnostic error zoom.</desc>
        <rect width="1440" height="1220" fill="white"/>
        <text x="30" y="34" style="font:600 24px Helvetica,Arial,sans-serif;fill:#202a35">A raised-cosine pulse through a multi-resonant RLC network</text>
        <text x="30" y="60" style="font:14px Helvetica,Arial,sans-serif;fill:#53616e">20 passive components; 6 damped oscillatory modes; 3 independently fitted two-port blocks; 1 coupled certificate.</text>
        <text x="30" y="106" style="font:14px Helvetica,Arial,sans-serif;fill:#34404c">Source + R</text>""")
        for k in 1:6
            x = 155+175(k-1)
            fitted = isodd(k)
            print(io,"<path d=\"M$(x-22) 101 h22\" stroke=\"#82909d\"/>",
                "<rect x=\"$x\" y=\"80\" width=\"153\" height=\"42\" rx=\"4\" fill=\"",
                fitted ? "#d7e6f0" : "#f3f5f6","\" stroke=\"#82909d\"/>",
                "<text x=\"$(x+76.5)\" y=\"106\" text-anchor=\"middle\" style=\"font:14px Helvetica,Arial,sans-serif;fill:#34404c\">R$k - L$k / C$k</text>")
        end
        print(io,"""<path d="M1183 101 h25" stroke="#82909d"/>
        <text x="1220" y="106" style="font:14px Helvetica,Arial,sans-serif;fill:#34404c">R load</text>
        <text x="30" y="149" style="font:13px Helvetica,Arial,sans-serif;fill:#53616e">All six physical stages remain. In the approximation, shaded stages 1, 3 and 5 become fitted S-blocks; stages 2, 4 and 6 stay native RLC.</text>""")
        a = panel(io,10,165,700,430;title="A. The actual input is piecewise linear",
            xlabel="Time (s)",ylabel="Source voltage (V)",xlim=(0.,3.),ylim=(-.01,.22),
            status="65 knots, 64 affine pieces; zero before and after the 2 s pulse",
            caption="Dots mark every fourth knot. Smooth curve is a visual reference, not the certified source.",
            truth_label="Smooth reference",estimate_label="PWL source")
        input_times = collect((0:768)./256)
        smooth = [u<=PULSE_DURATION ? AMPLITUDE/2*(1-cos(2pi*u/PULSE_DURATION)) : 0.
            for u in input_times]
        a.line(input_times,smooth,"#111827";stroke=2.3)
        a.line(input_times,[PEC.source_value(case.source,u) for u in input_times],
            "#2563eb";stroke=1.8)
        knots = collect(case.source.knots)[1:4:end]
        a.dots(knots,[PEC.source_value(case.source,u) for u in knots],"#2563eb";radius=2.4)
        b = panel(io,730,165,700,430;title="B. Loaded response has multiple resonances",
            xlabel="Frequency (Hz)",ylabel="Voltage gain |Vout / Vsource|",xlim=(0.,.45),ylim=(0.,1.3),
            status="$(length(case.peaks)) resolved gain peaks; 6 damped modal frequencies",
            caption="Vertical guides: modal frequencies. Black dots: gain peaks. This is loaded voltage gain, not S21.",
            truth_label="Physical RLC",estimate_label="Fitted S-blocks")
        for f in case.modal_frequencies
            b.line([f,f],[0.,1.3],"#cbd5e1";dash="2 4",stroke=.9)
        end
        b.line(case.frequencies,case.frequency_truth,"#111827";stroke=2.5)
        b.line(case.frequencies,case.frequency_fit,"#2563eb";stroke=1.8)
        b.dots(case.frequencies[case.peaks],case.frequency_truth[case.peaks],"#111827";radius=2.4)
        c = panel(io,10,615,700,430;title="C. Native RLC and approximate circuit",
            xlabel="Time (s)",ylabel="Output voltage (mV)",xlim=(0.,last(t)),ylim=limits,
            status=@sprintf("TRUSTED through %.0f s; max radius %.3f mV, request %.1f mV",
                trace.valid_until,1e3max_radius,1e3trace.tolerance),
            caption="Shading covers the PWL-driven circuit continuously, not just at samples. Both curves use CircuitDynamics.",
            truth_label="Physical RLC",estimate_label="Fitted S-blocks")
        for j in eachindex(trace.segment_radii)
            radius = interval(-trace.segment_radii[j],trace.segment_radii[j])
            band = (interval.(trace.right_centers[j:j+1]).+radius).*interval(1e3)
            c.band(t[j:j+1],inf.(band),sup.(band),"#bfdbfe")
        end
        c.line(t,1e3case.physical,"#111827";stroke=2.5)
        c.line(t,1e3vec(case.run.simulation.values),"#2563eb";stroke=1.8)
        d = panel(io,730,615,700,430;title="D. Resolve the approximation error",
            xlabel="Time (s)",ylabel="Fitted minus physical output (uV)",
            xlim=(0.,last(t)),ylim=(-residual_limit,residual_limit),
            status="DIAGNOSTIC residual zoom; the certified band is shown in C",
            caption="Purple: native output difference. Orange: differential solver error. Independent KCL/exponential checks isolate model error.",
            truth_label="Exact agreement",estimate_label="Model-only error")
        d.line(t,zeros(length(t)),"#111827";stroke=1.5)
        d.line(t,1e6case.error_values,"#9333ea";stroke=2.6)
        d.line(t,1e6case.differential_solver_error,"#d97706";stroke=1.7)
        d.line(t,1e6case.model_error,"#2563eb";stroke=1.8)
        notes = [
            @sprintf("Observed native output difference: %.2f uV. Maximum certified radius: %.3f mV; it is a worst-case bound, not a statistical interval.",
                1e6maximum(abs,case.error_values),1e3max_radius),
            @sprintf("Independent physical KCL check: native discrepancy %.3f nV; halving the internal step reduces it to %.3f nV.",
                1e9case.solver_error,1e9case.refined_solver_error),
            "The RLC prior boxes and global residual evidence are specified independently of these waveform comparisons.",
            "This is a low-frequency SI benchmark: resistance in ohms, inductance in henries, capacitance in farads and time in seconds.",
            "The certificate is for the declared PWL pulse. The difference from an ideal smooth raised cosine is not included in its output band.",
        ]
        for (j,note) in enumerate(notes)
            print(io,"<text x=\"30\" y=\"$(1075+26(j-1))\" style=\"font:13px Helvetica,Arial,sans-serif;fill:#53616e\">",
                SVGPanels._xml(note),"</text>")
        end
        print(io,"</svg>")
    end
    path
end

function main()
    case = experiment()
    ratio = validate(case)
    path = write_plot(joinpath(@__DIR__,"..","docs","src","assets","raised-cosine-rlc.svg"),case)
    @printf("Independent reference checks: %d points, including %d off-grid midpoints; max observed error/radius %.5f\n",
        length(case.reference_times),length(case.trace.times)-1,ratio)
    println("Resolved gain peaks (Hz): ",case.frequencies[case.peaks])
    println("Damped modal frequencies (Hz): ",case.modal_frequencies)
    @printf("Independent physical solver discrepancy: %.6g V; refined: %.6g V\n",
        case.solver_error,case.refined_solver_error)
    println("Plot: ",abspath(path))
    case
end

end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    RaisedCosineRLC.main()
end
