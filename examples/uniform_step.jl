module UniformStepDemo

using CircuitDynamics, PortEmbedCertificates, IntervalArithmetic, Printf
include("svg_panels.jl")
using .SVGPanels: panel

function rc_voltage(t; gain=.51, pole=1e9, voltage=.2, source_resistance=150., z0=50.)
    setprecision(BigFloat,256) do
        k,p,vs,rs,z = BigFloat.((gain,pole,voltage,source_resistance,z0))
        rp = 2z*k/(1-k)
        cp = 1/(2z*k*p)
        tank_dc = vs*rp/(rs+z+rp)
        rate = (1/(rs+z)+1/rp)/cp
        Float64((z*vs+rs*tank_dc*(-expm1(-rate*BigFloat(t))))/(rs+z))
    end
end

function experiment()
    pole = 1e9
    model = RationalScattering(fill(-pole,1,1),fill(pole,1,1),fill(.5,1,1),zeros(1,1))
    assumptions = rational_family_assumptions(model,model.A,model.B,
        fill(interval(.509,.511),1,1),model.D;sigma=.5pole,uniform_sigma=.25pole,
        provenance="independently specified passive RC family: pole=1e9, gain in [0.509,0.511]")
    frequencies = collect(range(0.,2e9;length=2001))
    truth_rf = [.51/(1+2pi*im*f/pole) for f in frequencies]
    measured_S_params = reshape(truth_rf .+ [1e-4*cis(7f/pole) for f in frequencies],1,1,:)
    data = ScatteringData(frequencies,measured_S_params;radius=2e-4)
    maximum(abs,vec(data.s)-truth_rf) <= minimum(data.radius) ||
        error("generated measurement error exceeds the declared tube")
    certificate = certify_scattering(data,model,assumptions)
    certificate.status == :bounded || throw(VerificationError(certificate.reason))
    # S=k/(1+s/pole) is realized by Z0 in series with a parallel Rp,Cp branch.
    # The deliberately biased nominal k=0.5 leaves a nonzero physical DC error.
    z = interval(50.)
    source_wave = sqrt(z)/200
    embedding = embed_environment(model;
        A_le=zeros(0,0),B_b=zeros(0,1),B_u=zeros(0,1),C_a=zeros(1,0),
        D_b=fill(.5,1,1),D_u=fill(source_wave,1,1),
        L_y=zeros(1,0),J_y=zeros(1,1),K_a=fill(sqrt(z),1,1),K_b=fill(sqrt(z),1,1))
    times = collect(range(0.,100e-9;length=2001))
    simulation = circuitdynamics_transient(model,times;resistances=[150.],output_port=1)
    uniform = certify_step(embedding,certificate,times;centers=simulation.values,
        tolerance=.005,bound_method=:uniform)
    legacy = certify_step(embedding,certificate,times;centers=simulation.values,
        tolerance=.005,bound_method=:energy)
    legacy_full = certify_step(embedding,certificate,times;centers=simulation.values,
        tolerance=.02,bound_method=:energy)
    alltime = uniform_step_bound(embedding,certificate)
    long_times = [collect(range(0.,30e-9;length=601));1e-6;1.;1e6;1e100;1e300]
    long = certify_step(embedding,certificate,long_times;tolerance=.005)
    uniform.status == legacy_full.status == long.status == :trusted ||
        error("one of the requested finite trace proofs failed")
    legacy.status == :partial || error("legacy comparison no longer demonstrates prefix loss")
    all(verify_certificate,(uniform,legacy,legacy_full,alltime,long)) ||
        error("certificate replay failed")
    truth = rc_voltage.(times)
    for t in range(0.,100e-9;length=1001)
        exact = rc_voltage(t)
        for trace in (uniform,legacy_full)
            ball = output_ball(trace,t)
            abs(exact-ball.center) <= ball.radius ||
                error("independent physical KCL solution escaped the certified envelope")
        end
    end
    for t in (1e-6,1.,1e100,1e200,1e300)
        ball = output_ball(long,t)
        abs(rc_voltage(t)-ball.center) <= ball.radius ||
            error("independent long-time KCL solution escaped the certified envelope")
    end
    (; model,data,assumptions,embedding,certificate,times,truth,uniform,legacy,
        legacy_full,alltime,long,simulation)
end

function write_plot(path,case)
    open(path,"w") do io
        print(io,"""<svg xmlns="http://www.w3.org/2000/svg" width="1400" height="650" viewBox="0 0 1400 650" role="img">
        <title>Removing artificial long-time drift from a conditional step-response error bound</title>
        <desc>Both panels use the same true physical RC response and actual CircuitDynamics nominal samples. The energy band exceeds a five millivolt budget; the DC/transient band remains uniformly bounded. All plotted band endpoints are retained.</desc>
        <style>text{font-family:system-ui,sans-serif;font-size:13px;fill:#334155}.title{font-size:17px;font-weight:650}.status{font-size:12px;font-weight:600}.caption{font-size:12px}</style>
        <rect width="1400" height="650" fill="white"/>
        <text x="30" y="30" style="font-size:23px;font-weight:700">Same circuit and nominal model. No artificial long-time drift.</text>
        <text x="30" y="55">0.2 V step, 150 ohm source, passive measured one-port RC load. Shading is conditional certified uncertainty.</text>
        <text x="30" y="78">Dashed curves are CircuitDynamics outputs. Both proofs include their numerical discrepancy and continuous interpolation.</text>
        """)
        for (index,trace,title) in ((1,case.legacy_full,"A. Legacy energy bound"),
                                   (2,case.uniform,"B. Corrected DC/transient bound"))
            radius = maximum(trace.segment_radii)
            lower = 1e3min(minimum(case.truth),minimum(trace.centers)-radius)
            upper = 1e3max(maximum(case.truth),maximum(trace.centers)+radius)
            pad = .08(upper-lower)
            status = @sprintf("FINITE band; maximum radius %.3f mV",1e3radius)
            caption = index == 1 ?
                @sprintf("Blue meets 5 mV; amber needs a wider budget. Original prefix: %.2f ns.",
                    case.legacy.valid_until*1e9) :
                @sprintf("All 100 ns meet 5 mV. All-time physical model-error bound: %.3f mV.",
                    case.alltime.values.model_error*1e3)
            chart = panel(io,10+(index-1)*700,100,680,430;
                title,xlabel="Time (ns)",ylabel="Port voltage (mV)",
                xlim=(0.,100.),ylim=(lower-pad,upper+pad),status,caption)
            for j in eachindex(trace.segment_radii)
                color = index==1 && trace.times[j+1]>case.legacy.valid_until ? "#fde68a" : "#bfdbfe"
                centers = trace.centers[j:j+1].*1e3
                r = 1e3trace.segment_radii[j]
                chart.band(trace.times[j:j+1].*1e9,centers .- r,centers .+ r,color)
            end
            chart.line(case.times.*1e9,case.truth.*1e3,"#111827";stroke=2.6)
            chart.line(trace.times.*1e9,trace.centers.*1e3,"#2563eb";dash="6 4",stroke=1.8)
        end
        print(io,"<text x=\"30\" y=\"574\" style=\"font-weight:650\">A constant-input equilibrium split removes proof drift; it does not remove physical uncertainty.</text>",
            "<text x=\"30\" y=\"600\">Extra evidence: a verified shifted residual energy bound. This is not a fitted envelope, Monte Carlo band or probability interval.</text>",
            "<text x=\"30\" y=\"626\">Both finite bands are replayed. A separate sparse proof stress-test reaches 1e300 seconds; that is not a numerical simulation.</text></svg>")
    end
    path
end

function main()
    case = experiment()
    path = write_plot(joinpath(@__DIR__,"..","docs","assets","uniform-step.svg"),case)
    @printf("Uniform all-time model radius: %.9f mV\n",1e3case.alltime.values.model_error)
    @printf("Maximum uniform plotted radius: %.9f mV\n",1e3maximum(case.uniform.segment_radii))
    @printf("Legacy 5 mV prefix: %.9f ns\n",1e9case.legacy.valid_until)
    @printf("Maximum legacy plotted radius: %.9f mV\n",1e3maximum(case.legacy_full.segment_radii))
    @printf("Observed physical/nominal difference: %.9f mV\n",1e3maximum(abs.(case.truth-case.uniform.centers)))
    println("Sparse long-horizon replay: ",case.long.status," through ",case.long.valid_until," s")
    println("Plot: ",path)
    case
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()

end
