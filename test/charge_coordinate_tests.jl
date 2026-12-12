using Test, CircuitDynamics, PortEmbedCertificates, IntervalArithmetic
include(joinpath(@__DIR__,"../examples/charge_coordinate_fixture.jl"))
isdefined(@__MODULE__,:nonlinear_measured_rlc) ||
    include(joinpath(@__DIR__,"../examples/nonlinear_certified_embeddings.jl"))

const CCP = PortEmbedCertificates
const CCCD = CircuitDynamics

function cc_reference(fixture,times;beta=.5)
    original=fixture.reference_builder()
    instance=only(original.instances)
    device=instance.implementation
    member=TerminalDevice(device.name,device.terminals,device.kernel;
        states=device.states,parameters=merge(device.parameters,(;beta)))
    replacement=device_instance(member,instance.name;
        terminals=instance.terminals,reservoir=instance.reservoir)
    @test member.kernel===device.kernel
    assembly=ModelAssembly(original.registry,original.base;instances=[replacement])
    compiled=CCCD.compile_nonlinear(assembly)
    initial=Dict(name=>0. for name in compiled.storage_names)
    waveforms=Dict(name=>(let source=source
        t->CCP.waveform_nominal(source,t)
    end) for (name,source) in fixture.reference_sources)
    breakpoints=[Float64(t) for source in Base.values(fixture.reference_sources)
        for t in CCP.waveform_breakpoints(source) if 0<t<last(times)]
    result=CCCD.solve_transient(compiled,times;initial,waveforms,breakpoints,
        save=:all,optimize=:none,projection=:all,fixture.solver_options...)
    indices=[searchsortedfirst(result.time,t) for t in times]
    @test result.time[indices]==times
    values=permutedims(hcat(CCCD.node_voltage(result,"cap")[indices],
        CCCD.model_state(result,"xcap.charge")[indices],
        CCCD.branch_current(result,"rlead")[indices]))
    @test all(isfinite,values)
    (;values,result)
end

function cc_case(;t0=1.,Z=1.,proof=true)
    seconds=@elapsed scattering=nonlinear_measured_rlc(;
        samples=4001,time_scale=t0,impedance_scale=Z)
    println("charge fixture t0=",t0," Z=",Z," scattering_seconds=",round(seconds;digits=3))
    flush(stdout)
    fixture=charge_coordinate_fixture(scattering;time_scale=t0,impedance_scale=Z)
    @test fixture.name=="charge_coordinate_capacitor"
    @test fixture.family isa CircuitModelFamily
    @test fixture.family.parameter_bounds.xcap.beta==(.5,.5625)
    @test length(fixture.times)==97
    @test fixture.times[[1,end]]==[0.,3t0]
    @test fixture.crossing== (;output=1,level=.4,direction=:rising)
    @test fixture.peak_reference==.8
    @test all(x->x in fixture.tags,(:charge_controlled,:nonlinear_capacitance,:DAE,:synthetic))
    @test only(values(fixture.sources)) isa ScalarWaveform
    assembly=fixture.family.assembly
    device=only(assembly.instances).implementation
    @test device.kernel isa ConstitutiveIR
    @test device.parameters.C0==.5t0/Z
    @test only(device.states).unit===:volt
    @test only(filter(e->e.name=="rlead",assembly.base.elements)).value==Z
    @test only(filter(e->e.name=="rsource",assembly.base.elements)).value==.25Z
    @test only(fixture.reference_builder().instances).implementation===device
    network=circuitdynamics_ir_network(fixture.family;
        blocks=fixture.blocks,outputs=fixture.outputs,
        hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        provenance=fixture.description,allow_unstable_blocks=true)
    @test verify_certificate(network)
    record=only(network.devices)
    C0=device.parameters.C0
    @test record.analysis.E==[0. 0. C0;0. 0. -C0;0. 0. 0.]
    @test record.analysis.active==(3,)
    @test all(CCP._iv_exact_zero,network.channels.Dzn[
        collect(network.channels.active_coordinates),:])
    @test network.linear.embedding.output_units[1:3]==["V","V","A"]
    sources=[fixture.sources[name] for name in network.source_names]
    simulation=circuitdynamics_ir_transient(network,fixture.times;
        sources,solver_options=fixture.solver_options)
    @test simulation.backend===:CircuitDynamics
    @test all(isfinite,simulation.values)
    @test all(isfinite,simulation.states)
    voltage,charge=simulation.values[1,:],simulation.values[2,:]
    @test maximum(abs,voltage-charge-.5charge.^3)<2e-8
    @test maximum(voltage)>.4
    capacitance=C0./(1 .+ 1.5charge.^2)
    @test first(capacitance)==C0
    @test minimum(capacitance)<.8C0
    reference=cc_reference(fixture,simulation.times)
    normalized_error=maximum(abs,
        [1.,1.,Z].*(simulation.values-reference.values))
    @test normalized_error<3e-5
    println("charge native states=",size(simulation.states,1),
        " peak_voltage=",maximum(voltage)," min_C/C0=",minimum(capacitance)/C0,
        " reference_error=",normalized_error)
    flush(stdout)
    proof || return (;fixture,network,simulation,reference)

    elapsed=@elapsed full_run=certify_ir_transient(network,fixture.times;
        sources=fixture.sources,solver_options=fixture.solver_options,
        subdivisions=1,max_subdivisions=8)
    run=full_run
    certificate=run.certificate
    println("charge physical t0=",t0," status=",certificate.status,
        " reason=",certificate.reason," seconds=",round(elapsed;digits=3),
        " errors=",certificate.error_bounds," residual_W=",certificate.residual.bound,
        " attempts=",length(certificate.attempts),
        " final_subdivisions=",last(certificate.attempts).subdivisions)
    flush(stdout)
    if certificate.status!==:trusted
        @test certificate.status===:inconclusive
        @test !verify_certificate(certificate)
        @test_throws UntrustedTimeError waveform_bounds(certificate,6t0)
        println("charge FULL 6*t0 proof refused; separately checking a labelled 3*t0 prefix, not extending its scope")
        flush(stdout)
        prefix=filter(<=(3t0),fixture.times)
        elapsed=@elapsed run=certify_ir_transient(network,prefix;
            sources=fixture.sources,solver_options=fixture.solver_options,
            subdivisions=1,max_subdivisions=8)
        certificate=run.certificate
        println("charge PREFIX t0=",t0," horizon/t0=3 status=",certificate.status,
            " seconds=",round(elapsed;digits=3)," errors=",certificate.error_bounds,
            " residual_proved=",certificate.residual.proved)
        flush(stdout)
    end
    @test certificate.status===:trusted
    certificate.status===:trusted ||
        return (;fixture,network,simulation,reference,full_run,run)
    @test certificate.residual.proved
    @test certificate.options.tube_options.transport===:history
    @test certificate.valid_until==last(run.simulation.times)
    if last(run.simulation.times)<last(fixture.times)
        @test_throws UntrustedTimeError waveform_bounds(certificate,6t0)
    end
    replay_seconds=@elapsed replay=verify_certificate(certificate)
    @test replay
    println("charge replay t0=",t0," seconds=",round(replay_seconds;digits=3))
    flush(stdout)
    selected=unique(round.(Int,range(1,length(run.simulation.times);length=5)))
    for j in selected
        bounds=waveform_bounds(certificate,run.simulation.times[j])
        @test all(bounds.lower.<=bounds.nominal.<=bounds.upper)
        @test bounds.lower[1]<=run.simulation.values[1,j]<=bounds.upper[1]
    end
    for beta in (.5,.5625)
        endpoint=cc_reference(fixture,run.simulation.times;beta)
        for j in selected
            bounds=waveform_bounds(certificate,run.simulation.times[j])
            @test bounds.lower[1]<=endpoint.values[1,j]<=bounds.upper[1]
        end
    end
    crossing=certify_crossing(certificate;output=fixture.crossing.output,
        level=fixture.crossing.level,direction=fixture.crossing.direction)
    peak=certify_peak(certificate;output=1,reference=fixture.peak_reference)
    @test crossing.feature.status in
        (:guaranteed_first_crossing,:possible,:inconclusive,:no_crossing)
    @test peak.feature.status in (:trusted,:refused)
    println("charge features t0=",t0," crossing_status=",crossing.feature.status,
        " crossing_window=",crossing.feature.time_interval,
        " unique=",crossing.feature.uniqueness," peak_status=",peak.feature.status,
        " peak=",peak.feature.peak," overshoot=",peak.feature.overshoot,
        " crossing_reason=",crossing.feature.reason)
    flush(stdout)
    (;fixture,network,simulation,reference,full_run,run,crossing,peak)
end

@testset "generic IR charge-coordinate nonlinear capacitor" begin
    cc_case()
end

if get(ENV,"PEC_CHARGE_COORDINATE_SCALED","true")=="true"
    @testset "charge coordinate at 1 ns and 50 ohms" begin
        cc_case(;t0=1e-9,Z=50.)
    end
end
