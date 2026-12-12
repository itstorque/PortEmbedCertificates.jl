module NonlinearNanowireFeasibility

using CircuitDynamics, PortEmbedCertificates, IntervalArithmetic, Printf
include("rlc_measurements.jl")
using .RLCMeasurements

const LG = 2e-9
const LK = 18e-9
const ISTAR = 100e-6
const LOAD = 50.

function kinetic_remainder(bias,radius)
    isfinite(bias) && isfinite(radius) && radius>=0 ||
        throw(ArgumentError("bias and nonnegative radius must be finite"))
    b,r = interval(bias),interval(radius)
    coefficient = interval(LK)/interval(ISTAR)^2
    inductance = interval(LG)+interval(LK)+coefficient*b^2
    flux = coefficient*(abs(b)*r^2+r^3/3)
    differential = coefficient*(2abs(b)*r+r^2)
    (;flux_upper=sup(flux),inductance_variation_upper=sup(differential),
        relative_inductance_upper=sup(differential/inductance))
end

function compiled_circuit(fit,parameters;fitted=true,nonlinear=true)
    registry = ModelRegistry()
    register_model!(registry,ModelDefinition("study.kinetic_wire",1,
        _->KineticInductor(geometric_inductance=LG,kinetic_inductance=LK,current_scale=ISTAR);
        description="Illustrative smooth kinetic-inductance wire, without heating or switching",
        ports=[ModelPort("branch","p","n")],capabilities=[:dc,:ac,:td],
        validity="specified cubic flux law; not an SNSPD switching model",energy=:lossless))
    netlist = """
    Vdrive source 0 DC 0
    Rsource source p1 50
    Rload output 0 $LOAD
    """
    instances = CircuitDynamics.ModelInstance[]
    if fitted
        push!(instances,state_space_instance("xfilter",LinearStateSpaceBlock(fit);
            ports=[("p1","0"),("p2","0")],allow_unstable=true))
    else
        netlist *= """
        Rfilter p1 middle $(parameters.R)
        Lfilter middle p2 $(parameters.L)
        Cfilter p2 0 $(parameters.C)
        """
    end
    if nonlinear
        push!(instances,instantiate_model(registry,"study.kinetic_wire","xwire";
            ports=Dict("branch"=>("p2","output"))))
    else
        netlist *= "Lwire p2 output $(LG+LK)\n"
    end
    compile_nonlinear(ModelAssembly(registry,parse_netlist(netlist);instances))
end

function simulate(circuit,amplitude;maxstep=1e-12)
    knots = collect((0:64).*2e-9./64)
    source = ScalarWaveform(knots,amplitude/2 .* (1 .- cos.(2pi.*knots./2e-9)))
    times = collect((0:2000).*2e-12)
    initial = Dict(name=>0. for name in circuit.storage_names)
    result = solve_transient(circuit,times;initial,
        waveforms=Dict("vdrive"=>(t->PortEmbedCertificates.source_value(source,t))),
        breakpoints=collect(source.knots),method=:trbdf2,adaptive=false,maxstep,
        reltol=1e-8,vntol=1e-12,abstol=1e-14,chgtol=1e-24,
        atol=1e-13,rtol=1e-10,energy=false)
    result.time==times || error("native solve did not retain the requested samples")
    values = node_voltage(result,"output")
    (;times,values,current=values./LOAD,result)
end

function experiment()
    data,parameters,_ = measured_rlc(;noise=1e-5,radius=2e-5)
    _,fit = fitted_model(data)
    physical = compiled_circuit(fit,parameters;fitted=false)
    nominal = compiled_circuit(fit,parameters)
    frozen = compiled_circuit(fit,parameters;nonlinear=false)
    cases = map((1e-3,3e-3,6e-3)) do amplitude
        truth = simulate(physical,amplitude)
        nonlinear = simulate(nominal,amplitude)
        linearized = simulate(frozen,amplitude)
        refined = simulate(nominal,amplitude;maxstep=.5e-12)
        refinement_change = maximum(abs,nonlinear.values-refined.values)
        peak_current = maximum(abs,nonlinear.current)
        remainder = kinetic_remainder(0.,peak_current)
        model_error = maximum(abs,nonlinear.values-truth.values)
        linearization_error = maximum(abs,linearized.values-nonlinear.values)
        refinement_change<min(1e-8,.02linearization_error) ||
            error("time-step refinement does not resolve the nonlinear comparison")
        (;amplitude,truth,nonlinear,linearized,peak_current,remainder,model_error,
            linearization_error,refinement_change,
            relative_output_error=linearization_error/maximum(abs,nonlinear.values))
    end
    all(c->c.linearization_error>10c.model_error,cases) ||
        error("filter-fit error obscures the intended linearization comparison")
    all(diff([c.relative_output_error for c in cases]).>0) ||
        error("relative linearization error did not increase with excitation")
    cases
end

function main()
    println("DIAGNOSTIC FEASIBILITY STUDY; no nonlinear waveform certificate is issued.")
    println("A fitted linear RLC S-block drives a smooth kinetic-inductance wire and a 50-ohm load.")
    println("Istar is a constitutive current scale, not a switching/critical-current claim.")
    cases = experiment()
    for c in cases
        @printf("Drive %.1f mV: sampled peak |I|/Istar %.4f; sampled-domain L variation <= %.3f%%; observed output linearization error %.4f%%; native refinement change %.4g nV; observed filter-fit difference %.4g uV\n",
            1e3c.amplitude,c.peak_current/ISTAR,100c.remainder.relative_inductance_upper,
            100c.relative_output_error,1e9c.refinement_change,1e6c.model_error)
    end
    println("The constitutive bounds above are conditional on current-domain bounds, not proofs that the trajectory stays in those domains.")
    cases
end

end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && NonlinearNanowireFeasibility.main()
