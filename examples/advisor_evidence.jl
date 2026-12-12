include("standard_certification.jl")
using Random

const ADVISOR_EVIDENCE_SEED = 541732

function _advisor_network(fixture; provenance)
    circuitdynamics_ir_network(fixture.family; blocks=fixture.blocks,
        outputs=[first(fixture.outputs)], hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        provenance, allow_unstable_blocks=true)
end

function _advisor_refused_query(c)
    try
        output_interval(c,0.)
    catch exception
        exception isa PortEmbedCertificates.UntrustedTimeError || rethrow()
        return true
    end
    error("an inconclusive certificate authorized a physical query")
end

function _advisor_noise_sweep(output)
    rows=NamedTuple[]
    levels=(1e-8,1e-6,1e-5,1e-4,5e-4,1e-3,1.25e-3,2e-3,1e-2,.05,.1)
    for noise in levels
        scattering=nonlinear_measured_rlc(;samples=8001,noise,time_scale=1e-9,
            impedance_scale=50.,noise_radius_factor=1.1,
            touchstone_path=joinpath(output,"synthetic_$(noise).s2p"))
        base=only(filter(f->f.name=="controlled_bridge",
            standard_circuit_fixtures(scattering;time_scale=1e-9,impedance_scale=50.)))
        fixture=merge(base,(;times=collect(range(0.,2e-9;length=97)),
            outputs=[first(base.outputs)]))
        network=_advisor_network(fixture;provenance="fixed 2 ns bridge noise-level study")
        elapsed=@elapsed run=certify_ir_transient(network,fixture.times;
            sources=fixture.sources,solver_options=fixture.solver_options,
            max_subdivisions=2)
        c=run.certificate
        trusted=c.status===:trusted
        bound=trusted ? only(c.error_bounds) : ""
        if trusted
            verify_certificate(c) || error("noise-level certificate failed verification")
            subdivisions=length(c.tube.cells)÷(length(c.reconstruction.times)-1)
            requested=certify_ir_reconstruction(network,c.reconstruction;
                sources=c.sources,tolerances=[.025],subdivisions,
                max_subdivisions=subdivisions)
            proved=requested.status===:trusted
            proved == (only(c.error_bounds)<=.025) ||
                error("accuracy decision disagrees with the verified bound")
            if proved
                verify_certificate(requested) || error("budgeted certificate failed verification")
            else
                _advisor_refused_query(requested)
            end
            verdict=requested.status
        else
            _advisor_refused_query(c)
            verdict=:inconclusive
        end
        push!(rows,(;noise,measurement_radius=1.1noise,horizon=2e-9,
            samples=8001,status=c.status,reason=c.reason,error_volts=bound,
            budget=.025,budget_status=verdict,physical_reverified=trusted,
            query_refused=!trusted || verdict!==:trusted,
            eta=scattering.eta,gamma21=scattering.gamma21,
            residual_bound=c.residual.bound,residual_required=c.residual.required,
            first_invocation_seconds=elapsed,certificate_snapshot=c.snapshot))
        _standard_csv(joinpath(output,"noise_sweep.csv"),rows)
        println(last(rows)); flush(stdout)
    end
end

function _advisor_conditional_ablations(c,scenario)
    rows=NamedTuple[]
    subdivisions=length(c.tube.cells)÷(length(c.reconstruction.times)-1)
    for parameters in (false,true), discrepancy in (false,true)
        forcing=discrepancy ? c.tube.field.disturbance :
            ntuple(_->interval(0.),length(c.tube.field.disturbance))
        field=native_ir_field(c.tube.field.network,c.sources;
            disturbance=forcing,physical=parameters,domain=c.tube.field.domain)
        trace=validate_reachable_trace(c.reconstruction,field;
            transport=:history,nonnegative=:off,subdivisions)
        bound=""
        if trace.status===:trusted
            verify_certificate(trace) || error("conditional ablation failed verification")
            bound=only(PortEmbedCertificates._ir_error_bounds(trace,c.nominal_field,1))
        end
        push!(rows,(;scenario,parameters,discrepancy,status=trace.status,
            reason=trace.reason,error_volts=bound,subdivisions,
            residual_radius=discrepancy ? c.residual.bound : 0.,
            scope="conditional same candidate/grid; fixed trial forcing; facets off; not additive error components"))
    end
    rows
end

function _advisor_tightness(output;draws=512)
    draws>=500 || throw(ArgumentError("at least 500 random draws are required"))
    rows=NamedTuple[]
    for (name,t0,Z,noise,samples,horizon) in (
            ("quintic_ringing",1.,1.,1e-8,4001,6.),
            ("controlled_bridge",1e-9,50.,1e-3,8001,2e-9))
        scattering=nonlinear_measured_rlc(;samples,noise,time_scale=t0,
            impedance_scale=Z,noise_radius_factor=name=="controlled_bridge" ? 1.1 : 2.)
        base=only(filter(f->f.name==name,
            standard_circuit_fixtures(scattering;time_scale=t0,impedance_scale=Z)))
        fixture=merge(base,(;times=collect(range(0.,horizon;length=97)),
            outputs=[first(base.outputs)]))
        network=_advisor_network(fixture;provenance="conditional error attribution and empirical tightness")
        run=certify_ir_transient(network,fixture.times;sources=fixture.sources,
            solver_options=fixture.solver_options,max_subdivisions=8)
        c=run.certificate
        c.status===:trusted || error("tightness baseline failed: $(c.reason)")
        verify_certificate(c) || error("tightness physical baseline failed verification")
        append!(rows,_advisor_conditional_ablations(c,name))
        _standard_csv(joinpath(output,"conditional_ablations.csv"),rows)
        bounds=waveform_bounds(c,fixture.times)
        nominal=[only(b.nominal) for b in bounds]
        lower=[only(b.lower) for b in bounds]
        upper=[only(b.upper) for b in bounds]
        minimums=fill(Inf,length(nominal))
        maximums=fill(-Inf,length(nominal))
        parameters=NamedTuple[]
        trajectories=NamedTuple[]
        reference=fixture.reference_builder()
        rng=MersenneTwister(ADVISOR_EVIDENCE_SEED)
        choices=name=="quintic_ringing" ?
            [(;g=.03125,c=.25,kind="nominal");
             [(;g,c,kind="corner") for g in (.03125,.03515625),c in (.25,.3125)][:];
             [(;g=.03125+rand(rng)*(.03515625-.03125),
                 c=.25+rand(rng)*(.3125-.25),kind="uniform draw") for _ in 1:draws]] :
            [(;g=0.,c=0.,kind="fixed physical RLC reference; no stochastic parameter box")]
        for (draw,choice) in enumerate(choices)
            assembly=if name=="quintic_ringing"
                boxes=(;xload=(;g=(choice.g,choice.g),c=(choice.c,choice.c)))
                _standard_parameter_corner(reference,boxes,false)
            else
                reference
            end
            sampled=_standard_reference(fixture;assembly)
            values=vec(sampled.values)
            all(lower .<= values .<= upper) ||
                error("empirical reference escaped the physical enclosure")
            minimums=min.(minimums,values)
            maximums=max.(maximums,values)
            push!(parameters,(;scenario=name,draw,kind=choice.kind,g=choice.g,c=choice.c,
                maximum_error=maximum(abs.(values-nominal)),peak=maximum(values)))
            for j in eachindex(values)
                push!(trajectories,(;scenario=name,draw,time=fixture.times[j],value=values[j]))
            end
            draw%32==0 && (println("$name: $draw empirical trajectories");flush(stdout))
        end
        _standard_csv(joinpath(output,"$(name)_samples.csv"),parameters)
        _standard_csv(joinpath(output,"$(name)_trajectories.csv"),trajectories)
        _standard_csv(joinpath(output,"$(name)_envelope.csv"),[
            (;time=fixture.times[j],nominal=nominal[j],lower=lower[j],upper=upper[j],
                empirical_lower=minimums[j],empirical_upper=maximums[j],
                empirical_error_lower=minimums[j]-nominal[j],
                empirical_error_upper=maximums[j]-nominal[j]) for j in eachindex(nominal)])
        _standard_csv(joinpath(output,"$(name)_summary.csv"),[(;scenario=name,
            random_draws=name=="quintic_ringing" ? draws : 0,
            reference_solves=length(choices),seed=ADVISOR_EVIDENCE_SEED,
            physical_error=only(c.error_bounds),
            empirical_maximum_error=maximum(r.maximum_error for r in parameters),
            maximum_empirical_spread=maximum(maximums-minimums),
            scope="native sampled references are diagnostics, not a coverage proof",
            certificate_snapshot=c.snapshot)])
        println("$name: physical and conditional checks complete");flush(stdout)
    end
end

function _advisor_multipole(output)
    Z,t0=50.,1e-10
    measured=NamedTuple[]
    for k in 1:10
        R,L,C=.08Z,(.7+.05k)*Z*t0,(.7+.04k)*t0/Z
        frequency=collect(range(0.,2/t0;length=8001))
        physical=sample_rlc_scattering(frequency;R,L,C,z0=Z)
        values=copy(physical.s)
        for j in eachindex(frequency)
            values[:,:,j].+=1e-8*cos(j+k)*[1. 0.;0. 1.]
        end
        path=joinpath(output,"synthetic_section_$k.s2p")
        write_touchstone(path,Network(physical.frequency,values;z0=Z);unit=:Hz,format=:RI)
        imported=read_touchstone(path)
        imported.s==values && imported.frequency.hz==frequency ||
            error("multipole Touchstone round trip changed its data")
        fit=rational_scattering(vector_fit(imported;poles=2,iterations=10,passivity=false))
        priors=rlc_family_assumptions(fit;R=(R,R),L=(L,L),C=(C,C),sigma=.5/t0,
            provenance="independently specified passive synthetic ladder section $k")
        certificate=certify_scattering(ScatteringData(frequency,values;radius=2e-8,z0=Z),
            fit,priors)
        certificate.status===:bounded || error(certificate.reason)
        push!(measured,(;R,L,C,certificate))
    end
    rows=NamedTuple[]
    for stages in (4,10)
        diode=constitutive_device("exponential_diode",("p","n"),
            (y,p)->begin
                v=y[1]-y[2]
                q=p.C*v
                i=p.Is*(exp(v/p.Vt)-1)
                ((q,-q),(i,-i))
            end;parameters=(;C=10e-12,Is=1e-5,Vt=.05))
        instance=device_instance(diode,"xdiode";terminals=["output","0"],
            reservoir="declared exponential diode model")
        netlist="""
        Vdrive source 0 DC 0
        Rsource source n0 $Z
        Llead n$stages output $(.1Z*t0)
        Rload output 0 1000
        """
        assembly=ModelAssembly(ModelRegistry(),parse_netlist(netlist);instances=[instance])
        blocks=[ScatteringBlockBinding("xsection$k",measured[k].certificate;
            ports=[("n$(k-1)","0"),("n$k","0")]) for k in 1:stages]
        sources=Dict("vdrive"=>ScalarWaveform([0.,.25e-9,2e-9],[0.,.75,.75]))
        times=collect(range(0.,2e-9;length=97))
        options=(;method=:trapezoidal,reltol=1e-7,vntol=1e-10,trtol=1,
            energy=false,force_output_steps=true)
        network=circuitdynamics_ir_network(assembly;blocks,outputs=[CircuitVoltage("output")],
            hardware_regime=(;lti_power="declared exact linear synthetic section family",
                bias="zero history and fixed coefficients",temperature="isothermal model premises"),
            allow_unstable_blocks=true,
            provenance="multi-resonant measured ladder and exponential diode, $stages sections")
        elapsed=@elapsed run=certify_ir_transient(network,times;sources,
            solver_options=options,max_subdivisions=4,max_residual_iterations=4)
        c=run.certificate
        trusted=c.status===:trusted
        error_bound=""
        if trusted
            verify_certificate(c) || error("multipole physical verification failed")
            truth=join(("""
                Rtruth$k n$(k-1) mid$k $(measured[k].R)
                Ltruth$k mid$k n$k $(measured[k].L)
                Ctruth$k n$k 0 $(measured[k].C)
                """ for k in 1:stages),"\n")
            reference=ModelAssembly(ModelRegistry(),parse_netlist(netlist*"\n"*truth);
                instances=[instance])
            fixture=(;times,outputs=[CircuitVoltage("output")],reference_sources=sources,
                reference_builder=()->reference,solver_options=options)
            native=_standard_reference(fixture)
            bounds=waveform_bounds(c,times)
            all(bounds[j].lower[1]<=native.values[1,j]<=bounds[j].upper[1]
                for j in eachindex(bounds)) || error("multipole reference escaped enclosure")
            error_bound=only(c.error_bounds)
            _standard_csv(joinpath(output,"$(stages)_sections.csv"),[
                (;time=times[j],nominal=bounds[j].nominal[1],lower=bounds[j].lower[1],
                    upper=bounds[j].upper[1],reference=native.values[1,j]) for j in eachindex(bounds)])
        else
            _advisor_refused_query(c)
        end
        fitted_states=sum(size(measured[k].certificate.model.A,1) for k in 1:stages)
        push!(rows,(;stages,total_fitted_states=fitted_states,status=c.status,reason=c.reason,
            horizon=2e-9,error_volts=error_bound,first_invocation_seconds=elapsed,
            physical_reverified=trusted,query_refused=!trusted,
            certificate_snapshot=c.snapshot,
            provenance="synthetic complexity stress test, not a measured channel"))
        _standard_csv(joinpath(output,"multipole.csv"),rows)
        println(last(rows));flush(stdout)
    end
end

function run_advisor_evidence(part,output)
    mkpath(output)
    manifest=joinpath(output,"source_manifest.csv")
    cp(@__FILE__,joinpath(output,"run_source.jl");force=true)
    snapshot=_standard_versions(manifest)
    _standard_csv(joinpath(output,"run_status.csv"),[(;status="running",part)])
    if part=="sweep"
        _advisor_noise_sweep(output)
    elseif part=="tightness"
        _advisor_tightness(output)
    elseif part=="multipole"
        _advisor_multipole(output)
    else
        throw(ArgumentError("part must be sweep, tightness or multipole"))
    end
    snapshot==_standard_versions() || error("source changed during the evidence run")
    _standard_csv(joinpath(output,"run_status.csv"),[(;status="complete",part,
        source_manifest_sha256=bytes2hex(sha256(read(manifest))))])
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==4 && ARGS[1]=="--part" && ARGS[3]=="--out" ||
        throw(ArgumentError("usage: advisor_evidence.jl --part sweep|tightness|multipole --out DIRECTORY"))
    run_advisor_evidence(ARGS[2],ARGS[4])
end
