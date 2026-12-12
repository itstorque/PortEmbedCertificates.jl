using CircuitDynamics
using PortEmbedCertificates
using IntervalArithmetic
using Printf

isdefined(@__MODULE__, :SVGPanels) || include("svg_panels.jl")

const PECNonlinear = PortEmbedCertificates

"""
Synthetic calibration fixture, not experimental hardware evidence. The declared
physical family is an independently known series-RL/shunt-C network. Both the
fit and the certificate use the deliberately perturbed measurement array.
With `touchstone_path`, that array is written and read as Touchstone before
fitting; the round trip is checked exactly. This does not make it laboratory data.
"""
function nonlinear_measured_rlc(;samples=1001,noise=1e-8,relative_uncertainty=0.,
        time_scale=1.,impedance_scale=1.,touchstone_path=nothing,
        bandwidth_factor=2.,noise_radius_factor=2.)
    t0,Z=Float64(time_scale),Float64(impedance_scale)
    all(x->isfinite(x) && x>0,(t0,Z,Z*t0,t0/Z)) ||
        throw(ArgumentError("time, impedance and derived RLC scales must be positive finite values"))
    isfinite(bandwidth_factor) && bandwidth_factor>0 &&
        isfinite(noise_radius_factor) && noise_radius_factor>=1 ||
        throw(ArgumentError("bandwidth must be positive and the measurement radius factor at least one"))
    width = interval(relative_uncertainty)
    0 <= inf(width) <= sup(width) < 1 ||
        throw(ArgumentError("relative component uncertainty must lie in [0,1)"))
    bounds = (inf(interval(1.)-width),sup(interval(1.)+width))
    component_bounds(value)=begin
        enclosure=interval(value)*interval(bounds...)
        (inf(enclosure),sup(enclosure))
    end
    frequency = collect(range(0.,bandwidth_factor/t0;length=samples))
    exact = sample_rlc_scattering(frequency;R=Z,L=Z*t0,C=t0/Z,z0=Z)
    measured = copy(exact.s)
    for k in eachindex(frequency)
        measured[:,:,k] .+= noise*cos(k)*[1. 0.;0. 1.]
    end
    network = Network(exact.frequency,measured;z0=Z,name="synthetic noisy RLC")
    if touchstone_path!==nothing
        write_touchstone(touchstone_path,network;unit=:Hz,format=:RI)
        imported=read_touchstone(touchstone_path)
        imported.frequency.hz==network.frequency.hz && imported.s==network.s &&
            imported.z0==network.z0 ||
            error("Touchstone round trip changed the calibration fixture")
        network=imported
        frequency,measured=network.frequency.hz,network.s
    end
    fit = vector_fit(network;poles=2,iterations=10,passivity=false)
    model = rational_scattering(fit)
    family_bounds=(;R=component_bounds(Z),L=component_bounds(Z*t0),C=component_bounds(t0/Z))
    family = rlc_family_assumptions(model;family_bounds...,
        sigma=.1/t0,uniform_sigma=.05/t0,
        provenance="independently specified synthetic series-RL/shunt-C topology; SI model component bounds $family_bounds")
    data = ScatteringData(frequency,measured;radius=noise_radius_factor*noise,z0=Z)
    certificate = certify_scattering(data,model,family)
    certificate.status==:bounded || error(certificate.reason)
    certificate
end

const NONLINEAR_EMBEDDING_NETLIST = """
Vdrive source 0 DC 0
Rsource source input 1
Lload blockout output 1
Cload output 0 1
Rload output 0 2
"""

const NONLINEAR_SYNTHETIC_HARDWARE_REGIME = (
    lti_power="synthetic exact linear RLC family at all finite amplitudes; no experimental compression claim",
    bias="zero prehistory and zero initial storage; fixed RLC coefficients independent of applied DC bias",
    temperature="fixed isothermal synthetic coefficients; no electrothermal or experimental temperature claim",
)

function nonlinear_embedding_fixture(scattering,law;incident_wave_limit=nothing)
    block = ScatteringBlockBinding("xmeasured",scattering;
        ports=[("input","0"),("blockout","0")])
    load = PECNonlinear.NonlinearConductanceBinding("xload",law;
        terminals=["output","0"])
    PECNonlinear.circuitdynamics_nonlinear_network(NONLINEAR_EMBEDDING_NETLIST;
        blocks=[block],nonlinearities=[load],
        outputs=[CircuitVoltage("output"),CircuitCurrent("lload")],
        hardware_regime=NONLINEAR_SYNTHETIC_HARDWARE_REGIME,
        incident_wave_limit,
        allow_unstable_blocks=true,
        provenance="synthetic measured S-block in a larger semilinear RLC circuit")
end

"""
Replace the fitted S-block by its known physical RLC ground truth and solve
that different native circuit. Query the certified balls at endpoints *and*
cell midpoints. This validates the fixture/software path, not family membership
of real experimental hardware.
"""
function nonlinear_physical_reference(network,source,times)
    reference = CircuitDynamics.parse_netlist(NONLINEAR_EMBEDDING_NETLIST*"""
    Rreference input middle 1
    Lreference middle blockout 1
    Creference blockout 0 1
    """)
    load = only(filter(instance -> instance.name=="xload",network.compiled.instances))
    compiled = CircuitDynamics.compile_nonlinear(CircuitDynamics.ModelAssembly(
        CircuitDynamics.ModelRegistry(),reference;instances=[load]))
    initial = Dict(name=>0. for name in compiled.storage_names)
    CircuitDynamics.solve_transient(compiled,times;initial,
        waveforms=Dict("vdrive"=>(t -> PECNonlinear.source_value(source,t))),
        breakpoints=collect(source.knots),reltol=1e-8,vntol=1e-12,
        trtol=1,energy=false,force_output_steps=true)
end

function nonlinear_hardware_consistency(run,source;stride=1)
    stride isa Integer && !(stride isa Bool) && stride > 0 ||
        throw(ArgumentError("reference-query stride must be a positive integer"))
    trace = run.certificate
    trace.status==:trusted || error(trace.reason)
    times = run.simulation.times
    selected = 1:stride:(length(times)-1)
    queries = sort!(unique!([times[selected];
        (times[selected]+times[selected.+1])/2;last(times)]))
    reference = nonlinear_physical_reference(trace.network,source,queries)
    physical = [reshape(CircuitDynamics.node_voltage(reference,"output"),1,:);
        reshape(CircuitDynamics.branch_current(reference,"lload"),1,:)]
    centers = similar(physical)
    lower,upper = similar(physical),similar(physical)
    peak_discrepancy = zeros(size(physical,1))
    for (j,time) in enumerate(queries)
        ball = output_ball(trace,time)
        discrepancy = abs.(physical[:,j]-ball.center)
        all(discrepancy .<= ball.radius) ||
            error("synthetic physical-reference trajectory escaped at $time")
        peak_discrepancy = max.(peak_discrepancy,discrepancy)
        centers[:,j] = ball.center
        lower[:,j] = inf.(interval.(ball.center)-interval.(ball.radius))
        upper[:,j] = sup.(interval.(ball.center)+interval.(ball.radius))
    end
    (;queries=length(queries),worst_discrepancy=maximum(peak_discrepancy),
        radius=maximum(trace.radii),reference,times=queries,physical,centers,lower,upper,
        peak_discrepancy)
end

"""
Diagnostic only: compare the full native nonlinear nominal with another native
solve using its zero-bias tangent conductance, on the same fitted S backbone.
The tangent is never substituted into the physical certificate or Hermite F0.
"""
function nonlinear_load_diagnostic(run,source)
    trace = run.certificate
    law = only(trace.network.nonlinearities).law
    g0 = law isa PECNonlinear.AuditedCubicConductance ? law.g1 :
        law.saturation_current/law.thermal_voltage
    tangent = PECNonlinear.AuditedCubicConductance(g1=g0,g3=0.,
        voltage_domain=law.voltage_domain,
        provenance="diagnostic zero-bias tangent only; not the certified nonlinear nominal")
    frozen = nonlinear_embedding_fixture(trace.network.linear.scattering,tangent)
    linear = PECNonlinear.circuitdynamics_nonlinear_network_transient(frozen,
        run.simulation.times;sources=[source],
        solver_options=(;reltol=1e-8,vntol=1e-12))
    voltage = run.simulation.values[1,:]
    departures = [abs(PECNonlinear._conductance_value(law,v)-g0*v) for v in voltage]
    linear_peak = maximum(abs.(g0*voltage))
    forcing = trace.closure.forcing
    c = trace.numerical.field.channels
    all(PECNonlinear._iv_exact_zero,c.Dyn) ||
        error("this diagnostic's numerical output budget requires state-linear observables")
    n = trace.reconstruction.dimension
    metric = reshape(collect(trace.numerical.metric),n,n)
    inverse_metric = PECNonlinear.verified_inverse(PECNonlinear.ivmatrix(metric))
    radius = maximum(cell.radius_whole for cell in trace.numerical.cells)
    numerical_output = [PECNonlinear.sup(PECNonlinear.interval(
        PECNonlinear.quadratic_upper(c.Cy[i:i,:],inverse_metric))*
        PECNonlinear.interval(radius)) for i in axes(c.Cy,1)]
    departure = vec(maximum(abs.(run.simulation.values-linear.values);dims=2))
    (;output_departure=departure,
        relative_output_departure=departure./vec(maximum(abs.(run.simulation.values);dims=2)),
        linear,
        nonlinear_current_departure=maximum(departures),
        relative_current_departure=maximum(departures)/linear_peak,
        numerical_defect_l2=forcing.forcing2,numerical_defect_peak=forcing.forcing_inf,
        numerical_P_radius=radius,numerical_output_radius=numerical_output,
        parameter_discrepancy_l2=forcing.discrepancy2,
        scattering_gamma2=trace.network.linear.scattering.gamma2,
        scattering_gamma21=trace.network.linear.scattering.gamma21,
        scattering_eta=trace.network.linear.scattering.eta)
end

function nonlinear_embedding_plot(path,cases)
    open(path,"w") do io
        print(io,"""<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="1160" viewBox="0 0 1440 1160" role="img" aria-labelledby="title description">
        <title id="title">Certified nonlinear loads behind a measured RLC S-block</title>
        <desc id="description">Native nonlinear and physical RLC responses with verified output bands, plus diagnostic frozen-load comparisons. This is a synthetic normalized SI fixture, not experimental hardware data.</desc>
        <rect width="1440" height="1160" fill="white"/>
        <text x="30" y="34" style="font:600 24px Helvetica,Arial,sans-serif;fill:#202a35">Nonlinear loads behind a measured RLC S-block</text>
        <text x="30" y="60" style="font:14px Helvetica,Arial,sans-serif;fill:#53616e">Full nonlinear CircuitDynamics nominal; independent primitive-RLC reference; conditional continuous-time certificates.</text>
        <text x="30" y="92" style="font:600 14px Helvetica,Arial,sans-serif;fill:#34404c">0.6 V PWL source + Rsource &#8594; measured RLC S-block &#8594; Lload &#8594; [ Cload || Rload || N(v) ]</text>
        <text x="30" y="116" style="font:13px Helvetica,Arial,sans-serif;fill:#53616e">Measured-network R/L/C and nonlinear-law parameters have +/-0.1% bounds. Surrounding RLC values are declared exact; initial storage is zero.</text>""")
        for (i,case) in enumerate(cases)
            x = 10+720(i-1)
            check,run,diagnostic = case.check,case.run,case.diagnostic
            trace = run.certificate
            radius = trace.radii[1]
            title = i==1 ? "A. Cubic conductance" : "B. Charge-free Shockley diode"
            p = SVGPanels.panel(io,x,140,700,430;title,
                xlabel="Time (s)",ylabel="Output voltage (mV)",
                xlim=(0.,2.),ylim=(-4.,90.),
                status=@sprintf("TRUSTED through 2 s; voltage radius %.3f mV; budget 5 mV",1e3radius),
                caption="Shading visualizes the continuous certificate. Orange: zero-bias tangent load, a different model.",
                truth_label="Physical RLC",estimate_label="Full nonlinear center")
            p.band(check.times,inf.(interval(1e3).*interval.(check.lower[1,:])),
                sup.(interval(1e3).*interval.(check.upper[1,:])),"#bfdbfe")
            p.line(check.times,1e3check.physical[1,:],"#111827";stroke=2.6)
            p.line(check.times,1e3check.centers[1,:],"#2563eb";stroke=1.8)
            p.line(diagnostic.linear.times,1e3diagnostic.linear.values[1,:],
                "#d97706";dash="3 4",stroke=1.7)
            print(io,"<path d=\"M$(p.left+14) $(p.top+16) h24\" fill=\"none\" stroke=\"#a56725\" stroke-width=\"1.7\" stroke-dasharray=\"3 4\"/>",
                "<text class=\"pec-legend\" x=\"$(p.left+46)\" y=\"$(p.top+20)\">Frozen-load control</text>")
            frozen = diagnostic.linear.values[1,:]-run.simulation.values[1,:]
            limit = 1e3max(1.2maximum(abs,frozen),1.25radius)
            q = SVGPanels.panel(io,x,590,700,430;
                title=i==1 ? "C. Cubic: why the nonlinearity matters" : "D. Diode: why the nonlinearity matters",
                xlabel="Time (s)",ylabel="Voltage difference (mV)",
                xlim=(0.,2.),ylim=(-limit,limit),
                status=@sprintf("DIAGNOSTIC: freezing changes output by %.2f%% of its peak",100diagnostic.relative_output_departure[1]),
                caption="Dotted guides: full nonlinear certificate radius, not a certificate for the frozen model.",
                truth_label="Full NL - physical",estimate_label="Frozen - full NL")
            q.line(check.times,1e3(check.centers[1,:]-check.physical[1,:]),"#111827";stroke=2.2)
            q.line(run.simulation.times,1e3frozen,"#2563eb";stroke=2.)
            for sign in (-1,1)
                q.line([0.,2.],fill(sign*1e3radius,2),"#9333ea";dash="2 4",stroke=1.4)
            end
        end
        notes = [
            "Synthetic calibration: 4001 frequencies over 0-2 Hz; complex perturbation <= 1e-5; declared measurement radius 2e-5.",
            "257 native state snapshots and 32 Hermite proof subcells per interval. Reference nodes/midpoints are diagnostics; retained proofs establish continuous coverage.",
            "SI-normalized low-frequency fixture: nominal R=L=C=1 in ohms, henries and farads. Time is seconds, not nanoseconds.",
            "Neither the shaded band nor the frozen control establishes experimental hardware membership, junction charge, heating or switching physics.",
        ]
        for (j,note) in enumerate(notes)
            print(io,"<text x=\"30\" y=\"$(1045+25(j-1))\" style=\"font:13px Helvetica,Arial,sans-serif;fill:#53616e\">",
                SVGPanels._xml(note),"</text>")
        end
        print(io,"</svg>")
    end
    path
end

function nonlinear_certified_embeddings_main()
    scattering = nonlinear_measured_rlc(samples=4001,noise=1e-5,relative_uncertainty=.001)
    laws = (
        PECNonlinear.AuditedCubicConductance(g1=.2,g3=20.,
            voltage_domain=(-.12,.12),g1_bounds=(.1998,.2002),g3_bounds=(19.98,20.02),
            provenance="synthetic monotone cubic; independently bounded coefficients"),
        PECNonlinear.AuditedShockleyDiode(saturation_current=.02,thermal_voltage=.08,
            voltage_domain=(-.12,.12),saturation_bounds=(.01998,.02002),
            thermal_bounds=(.07992,.08008),
            provenance="synthetic charge-free isothermal Shockley; bounded parameters; no junction charge or recovery"),
    )
    source = ScalarWaveform([0.,.25,1.,1.25,2.],[0.,.6,.6,0.,0.])
    results = NamedTuple[]
    for law in laws
        network = nonlinear_embedding_fixture(scattering,law;incident_wave_limit=.4)
        run = PECNonlinear.certify_circuitdynamics_nonlinear_network(network,
            collect(range(0.,2.;length=257));sources=[source],
            tolerances=[.005,.005],tube_radius=.03,
            hermite_subdivisions=32,gain_cells=8)
        run.certificate.status==:trusted || error(run.certificate.reason)
        verify_certificate(run.certificate) || error("physical evidence replay failed")
        check = nonlinear_hardware_consistency(run,source;stride=4)
        diagnostic = nonlinear_load_diagnostic(run,source)
        push!(results,(;run,check,diagnostic))
        println(nameof(typeof(law)),": ",run.certificate.status,
            "; native backend=",run.simulation.backend,
            "; physical-reference queries=",check.queries,
            "; peak reference discrepancies [V,A]=",check.peak_discrepancy,
            "; uniform output radii [V,A]=",run.certificate.radii)
        println("  zero-bias tangent diagnostic: max output departures [V,A]=",
            diagnostic.output_departure,
            "; nonlinear-current departure / tangent-current peak=",
            diagnostic.relative_current_departure)
        println("  measured-S operator budgets (L2,L2-to-peak,feedthrough)=",
            (diagnostic.scattering_gamma2,diagnostic.scattering_gamma21,diagnostic.scattering_eta),
            "; continuous numerical defect (L2,peak)=",
            (diagnostic.numerical_defect_l2,diagnostic.numerical_defect_peak),
            "; numerical P-radius=",diagnostic.numerical_P_radius,
            "; nominal numerical output bounds [V,A]=",diagnostic.numerical_output_radius,
            "; parameter-discrepancy L2=",diagnostic.parameter_discrepancy_l2)
        println("  incident-wave guard: ",run.certificate.evidence.incident_operating_regime.status,
            "; proved aggregate peak [sqrt(W)]=",run.certificate.closure.values.ainf,
            "; declared limit [sqrt(W)]=",network.incident_wave_limit)
    end
    path = nonlinear_embedding_plot(joinpath(@__DIR__,"..","docs","src","assets",
        "nonlinear-embeddings.svg"),results)
    println("Wrote ",path)
    println("Conditional family certificate only: synthetic RLC consistency is not proof of experimental hardware membership.")
    (;scattering,source,cases=results,path)
end

abspath(PROGRAM_FILE)==(@__FILE__) && nonlinear_certified_embeddings_main()
