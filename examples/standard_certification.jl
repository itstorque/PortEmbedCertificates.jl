using CircuitDynamics,PortEmbedCertificates,IntervalArithmetic,LinearAlgebra,Printf,SHA

include("nonlinear_certified_embeddings.jl")
include("standard_circuit_fixtures.jl")

function _standard_median(values)
    ordered=sort(values)
    n=length(ordered)
    isodd(n) ? ordered[(n+1)÷2] : (ordered[n÷2]+ordered[n÷2+1])/2
end

function _standard_timing(f,repetitions;warmup=true)
    warmup && f()
    elapsed=Float64[]
    result=nothing
    for _ in 1:repetitions
        push!(elapsed,@elapsed result=f())
    end
    (;seconds=_standard_median(elapsed),samples=elapsed,result)
end

function _standard_drives(fixture,network;sources=fixture.sources)
    ordered=[sources[name] for name in network.source_names]
    waveforms=Dict(name=>(let source=sources[name]
        t->waveform_nominal(source,t)
    end) for name in network.source_names)
    breakpoints=sort!(unique!([Float64(t) for source in ordered
        for t in waveform_breakpoints(source) if first(fixture.times)<t<last(fixture.times)]))
    (;ordered,waveforms,breakpoints)
end

function _standard_reference(fixture;assembly=fixture.reference_builder(),
        sources=fixture.reference_sources)
    circuit=compile_nonlinear(assembly)
    initial=Dict(name=>0. for name in circuit.storage_names)
    waveforms=Dict(name=>(let source=source
        t->waveform_nominal(source,t)
    end) for (name,source) in sources)
    breakpoints=sort!(unique!([Float64(t) for source in Base.values(sources)
        for t in waveform_breakpoints(source) if 0<t<last(fixture.times)]))
    result=solve_transient(circuit,fixture.times;initial,waveforms,breakpoints,
        save=:all,optimize=:none,projection=:all,fixture.solver_options...)
    indices=[searchsortedfirst(result.time,t) for t in fixture.times]
    result.time[indices]==fixture.times ||
        error("native reference did not retain the requested time grid")
    values=reduce(vcat,map(fixture.outputs) do output
        value=if output isa CircuitVoltage
            plus=output.positive=="0" ? zeros(length(result.time)) :
                node_voltage(result,output.positive)
            minus=output.negative=="0" ? zeros(length(result.time)) :
                node_voltage(result,output.negative)
            plus-minus
        elseif output isa CircuitState
            model_state(result,output.coordinate)
        else
            branch_current(result,output.element)
        end
        reshape(value[indices],1,:)
    end)
    (;result,values)
end

function _standard_parameter_corner(assembly,bounds,upper)
    instances=map(assembly.instances) do instance
        key=Symbol(instance.name)
        haskey(bounds,key) || return instance
        device=instance.implementation
        overrides=NamedTuple{keys(bounds[key])}(
            Tuple(upper ? last(box) : first(box) for box in values(bounds[key])))
        changed=TerminalDevice(device.name,device.terminals,device.kernel;
            states=device.states,parameters=merge(device.parameters,overrides),
            energy=device.energy)
        device_instance(changed,instance.name;terminals=instance.terminals,
            reservoir=instance.reservoir)
    end
    ModelAssembly(ModelRegistry(),assembly.base;instances)
end

function _standard_source_corner(sources,upper)
    Dict(name=>begin
        if source isa UncertainPWL
            delay=upper ? source.delay[2] : source.delay[1]
            UncertainPWL(source.times,source.values;delay,nominal_delay=delay,
                prehistory=source.prehistory)
        else
            source
        end
    end for (name,source) in sources)
end

function _standard_csv(path,rows)
    isempty(rows) && throw(ArgumentError("cannot write an empty results table"))
    quotevalue(value)="\""*replace(string(value),"\""=>"\"\"")*"\""
    open(path,"w") do io
        println(io,join(string.(keys(first(rows))),","))
        for row in rows
            println(io,join(quotevalue.(values(row)),","))
        end
    end
end

function _standard_trace_file(path,fixture,certificate,references)
    bounds=waveform_bounds(certificate,fixture.times)
    worst=0.
    for reference in references,j in eachindex(bounds),i in eachindex(fixture.outputs)
        value=reference.values[i,j]
        worst=max(worst,bounds[j].lower[i]-value,value-bounds[j].upper[i])
    end
    worst==0. || error("native diagnostic reference escaped the certified enclosure by $worst")
    open(path,"w") do io
        println(io,"time nominal lower upper reference_min reference_max")
        for (j,b) in enumerate(bounds)
            values=[r.values[1,j] for r in references]
            println(io,join((fixture.times[j],b.nominal[1],b.lower[1],b.upper[1],
                minimum(values),maximum(values))," "))
        end
    end
    component_rows=[(;time=fixture.times[j],component=i,label=b.labels[i],
        unit=b.units[i],nominal=b.nominal[i],lower=b.lower[i],upper=b.upper[i],
        error_lower=inf(b.error[i]),error_upper=sup(b.error[i]),
        reference_min=minimum(r.values[i,j] for r in references),
        reference_max=maximum(r.values[i,j] for r in references))
        for (j,b) in enumerate(bounds) for i in eachindex(b.nominal)]
    _standard_csv(first(splitext(path))*"_outputs.csv",component_rows)
    bounds
end

function _standard_versions(path=nothing)
    sources=NamedTuple[]
    roots=(("CircuitDynamics",pkgdir(CircuitDynamics)),
        ("PortEmbedCertificates",pkgdir(PortEmbedCertificates)))
    for (package,root) in roots,folder in ("src","ext","examples")
        directory=joinpath(root,folder)
        isdir(directory) || continue
        for (directory,_,files) in walkdir(directory),file in sort(files)
            endswith(file,".jl") || continue
            absolute=joinpath(directory,file)
            push!(sources,(;package,file=relpath(absolute,root),
                sha256=bytes2hex(sha256(read(absolute)))))
        end
    end
    sort!(sources;by=row->(row.package,row.file))
    path===nothing || _standard_csv(path,sources)
    sources
end

"""
    run_standard_certification(; output, repetitions=3, cases=nothing,
        samples=4001, subdivisions=1)

Run synthetic native circuit demonstrations and independent continuous-time
certification. Warmed median timings separate raw/default and full-state native
solves, adapter retention, proof-only work, features and replay. Native primitive
RLC reference trajectories at declared family endpoints are diagnostics, not
proofs or experimental hardware measurements. `source_manifest.csv` fingerprints
the actual development source, not merely its potentially dirty base commit.
"""
function run_standard_certification(;output=joinpath(@__DIR__,"..","docs","src",
        "assets","standard"),repetitions=3,cases=nothing,samples=4001,subdivisions=1,
        time_scale=1.,impedance_scale=1.)
    repetitions>=3 || throw(ArgumentError("use at least three timing repetitions"))
    mkpath(output)
    source_snapshot=_standard_versions(joinpath(output,"source_manifest.csv"))
    source_hash=bytes2hex(sha256(read(joinpath(output,"source_manifest.csv"))))
    _standard_csv(joinpath(output,"run_status.csv"),
        [(;status="running",repetitions,source_manifest_sha256=source_hash)])
    measured=()->nonlinear_measured_rlc(;samples,time_scale,impedance_scale)
    first_fit=@elapsed scattering=measured()
    fit=_standard_timing(measured,repetitions;warmup=false)
    fixtures=standard_circuit_fixtures(scattering;time_scale,impedance_scale)
    if cases!==nothing
        requested=Set(String.(cases))
        unknown=setdiff(requested,Set(f.name for f in fixtures))
        isempty(unknown) || throw(ArgumentError("unknown standard scenarios: $unknown"))
        fixtures=filter(f->f.name in requested,fixtures)
    end
    isempty(fixtures) && throw(ArgumentError("no scenarios selected"))
    rows=NamedTuple[]
    first_rows=NamedTuple[]
    setup_rows=NamedTuple[]
    feature_rows=NamedTuple[]
    sample_rows=NamedTuple[]
    record_samples(name,stage,timing)=append!(sample_rows,[
        (;scenario=name,stage,repetition=j,seconds=value)
        for (j,value) in enumerate(timing.samples)])
    record_samples("measurement","fitting_and_evidence",fit)
    for fixture in fixtures
        println("standard scenario: ",fixture.name)
        build=()->circuitdynamics_ir_network(fixture.family;
            blocks=fixture.blocks,outputs=fixture.outputs,
            hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
            provenance=fixture.description,allow_unstable_blocks=true)
        first_admission=@elapsed network=build()
        admission=_standard_timing(build,repetitions;warmup=false)
        network=admission.result
        drives=_standard_drives(fixture,network)
        initial=Dict(name=>0. for name in network.compiled.storage_names)
        raw=()->solve_transient(network.compiled,fixture.times;initial,
            drives.waveforms,drives.breakpoints,fixture.solver_options...)
        retained_native=()->solve_transient(network.compiled,fixture.times;initial,
            drives.waveforms,drives.breakpoints,save=:all,optimize=:none,projection=:all,
            fixture.solver_options...)
        retained=()->circuitdynamics_ir_transient(network,fixture.times;
            sources=drives.ordered,solver_options=fixture.solver_options)
        first_native=@elapsed simulation=retained()
        native=_standard_timing(raw,repetitions)
        full=_standard_timing(retained_native,repetitions)
        retention=_standard_timing(retained,repetitions;warmup=false)
        simulation=retention.result
        proof=()->certify_ir_reconstruction(network,simulation.reconstruction;
            sources=fixture.sources,subdivisions,max_subdivisions=16)
        first_proof=@elapsed certificate=proof()
        println((;scenario=fixture.name,status=certificate.status,reason=certificate.reason,
            first_proof_seconds=first_proof,errors=certificate.error_bounds))
        timing=_standard_timing(proof,repetitions;warmup=false)
        certificate=timing.result
        certificate.status===:trusted ||
            error("standard scenario $(fixture.name) not certified: $(certificate.reason)")
        features=()->begin
            crossing=fixture.crossing===nothing ? nothing :
                certify_crossing(certificate;fixture.crossing...)
            peak=certify_peak(certificate;output=1,reference=fixture.peak_reference)
            (;crossing,peak)
        end
        feature_timing=_standard_timing(features,repetitions)
        feature=feature_timing.result
        replay_timing=_standard_timing(()->begin
            verify_certificate(certificate) ||
                error("standard scenario physical-certificate replay failed")
            true
        end,repetitions)
        replay_seconds=replay_timing.seconds
        indices=unique(round.(Int,range(1,length(fixture.times);length=17)))
        query_times=fixture.times[indices]
        scalar_queries=_standard_timing(
            ()->[waveform_bounds(certificate,t) for t in query_times],repetitions)
        batch_queries=_standard_timing(
            ()->waveform_bounds(certificate,query_times),repetitions)
        all(zip(scalar_queries.result,batch_queries.result)) do pair
            a,b=pair
            a.time==b.time && a.nominal==b.nominal &&
                all(isequal_interval(x,y) for (x,y) in zip(a.interval,b.interval)) &&
                all(isequal_interval(x,y) for (x,y) in zip(a.error,b.error))
        end || error("scalar and batched certified queries disagree")
        for (stage,measurement) in (
                ("admission",admission),("native_default",native),
                ("native_full_state",full),("retained",retention),
                ("proof",timing),("features",feature_timing),
                ("replay",replay_timing),("scalar_queries",scalar_queries),
                ("batch_queries",batch_queries))
            record_samples(fixture.name,stage,measurement)
        end
        bounds=fixture.family isa CircuitModelFamily ? fixture.family.parameter_bounds : (;)
        references=[_standard_reference(fixture)]
        for upper in (false,true)
            reference_assembly=_standard_parameter_corner(fixture.reference_builder(),bounds,upper)
            reference_sources=_standard_source_corner(fixture.reference_sources,upper)
            push!(references,_standard_reference(fixture;
                assembly=reference_assembly,sources=reference_sources))
        end
        waveform=_standard_trace_file(joinpath(output,fixture.name*".dat"),
            fixture,certificate,references)
        nominal_peak=maximum(b.nominal[1] for b in waveform)
        peak=feature.peak.feature
        crossing=feature.crossing===nothing ? nothing : feature.crossing.feature
        crossing_bounds=crossing===nothing || crossing.time_interval===nothing ? nothing :
            Float64.(crossing.time_interval)
        push!(rows,(;scenario=fixture.name,status=certificate.status,
            states=size(network.channels.A,1),ports=network.residual_dimension,
            outputs=length(fixture.outputs),endpoints=length(simulation.times),
            horizon=last(fixture.times),
            cells=length(certificate.tube.cells),native_seconds=native.seconds,
            full_state_native_seconds=full.seconds,retained_seconds=retention.seconds,
            proof_seconds=timing.seconds,features_seconds=feature_timing.seconds,
            replay_seconds,proof_native_ratio=timing.seconds/native.seconds,
            query_points=length(query_times),scalar_query_seconds=scalar_queries.seconds,
            batch_query_seconds=batch_queries.seconds,
            query_batch_speedup=scalar_queries.seconds/batch_queries.seconds,
            total_native_ratio=(retention.seconds+timing.seconds)/native.seconds,
            output_1_error=certificate.error_bounds[1],nominal_peak,
            interval_center_offset=maximum(abs((b.lower[1]+b.upper[1])/2-b.nominal[1])
                for b in waveform),
            interval_width=maximum(b.upper[1]-b.lower[1] for b in waveform),
            residual_bound=certificate.residual.bound,
            residual_required=certificate.residual.required))
        push!(first_rows,(;scenario=fixture.name,admission_seconds=first_admission,
            retained_native_seconds=first_native,proof_seconds=first_proof,
            note="first invocation in this process, not fresh-process cold start"))
        push!(setup_rows,(;scenario=fixture.name,admission_seconds=admission.seconds))
        push!(feature_rows,(;scenario=fixture.name,crossing_status=crossing===nothing ?
                :not_requested : crossing.status,
            crossing_lower=crossing_bounds===nothing ? "" : crossing_bounds[1],
            crossing_upper=crossing_bounds===nothing ? "" : crossing_bounds[2],
            crossing_unique=crossing===nothing ? false : crossing.uniqueness,
            peak_status=peak.status,peak_lower=peak.peak===nothing ? "" : inf(peak.peak),
            peak_upper=peak.peak===nothing ? "" : sup(peak.peak),
            overshoot_lower=peak.overshoot===nothing ? "" : inf(peak.overshoot),
            overshoot_upper=peak.overshoot===nothing ? "" : sup(peak.overshoot),
            reference=fixture.peak_reference))
        _standard_csv(joinpath(output,"timings.csv"),rows)
        _standard_csv(joinpath(output,"first_invocations.csv"),first_rows)
        _standard_csv(joinpath(output,"preprocessing.csv"),setup_rows)
        _standard_csv(joinpath(output,"features.csv"),feature_rows)
        _standard_csv(joinpath(output,"timing_samples.csv"),sample_rows)
        println(last(rows))
    end
    _standard_csv(joinpath(output,"setup.csv"),[(;samples,time_scale,impedance_scale,
        first_fit_seconds=first_fit,median_fit_seconds=fit.seconds,
        julia_version=string(VERSION),threads=Threads.nthreads(),
        blas_threads=BLAS.get_num_threads(),cpu=first(Sys.cpu_info()).model,
        cpu_target=Sys.CPU_NAME,
        machine=Sys.MACHINE,repetitions)])
    source_snapshot==_standard_versions() ||
        error("development source changed during measurement; rerun before publishing results")
    _standard_csv(joinpath(output,"run_status.csv"),
        [(;status="complete",repetitions,source_manifest_sha256=source_hash)])
    (;scattering,rows,features=feature_rows,output=abspath(output))
end

if abspath(PROGRAM_FILE)==@__FILE__
    iseven(length(ARGS)) || throw(ArgumentError("options need --name value pairs"))
    options=Dict(ARGS[j]=>ARGS[j+1] for j in 1:2:length(ARGS))
    unknown=setdiff(Set(keys(options)),Set(("--out","--repetitions","--cases","--samples",
        "--subdivisions","--time-scale","--impedance-scale")))
    isempty(unknown) || throw(ArgumentError("unknown options: $unknown"))
    run_standard_certification(;
        output=get(options,"--out",joinpath(@__DIR__,"..","docs","src","assets","standard")),
        repetitions=parse(Int,get(options,"--repetitions","3")),
        cases=haskey(options,"--cases") ? split(options["--cases"],',') : nothing,
        samples=parse(Int,get(options,"--samples","4001")),
        subdivisions=parse(Int,get(options,"--subdivisions","1")),
        time_scale=parse(Float64,get(options,"--time-scale","1")),
        impedance_scale=parse(Float64,get(options,"--impedance-scale","1")))
end
