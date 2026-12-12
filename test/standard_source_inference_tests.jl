using Test, CircuitDynamics, PortEmbedCertificates, IntervalArithmetic

const SICD = CircuitDynamics
const SIPEC = PortEmbedCertificates

function si_assembly(waveform; dc=.75, matched=false)
    elements = [
        NetlistElement("vdrive", :V, "source", "0"; dc, waveform),
        NetlistElement("rsource", :R, "source", matched ? "launch" : "output"; value=1.),
        NetlistElement("rload", :R, "output", "0"; value=2.),
        NetlistElement("cload", :C, "output", "0"; value=.5),
    ]
    matched && push!(elements, NetlistElement("tline", :T, "launch", "0";
        control_positive="output", control_negative="0", value=1., delay=.125))
    ModelAssembly(ModelRegistry(), Netlist(elements))
end

function si_network(waveform; kwargs...)
    assembly=si_assembly(waveform; kwargs...)
    (;source_names=["vdrive"],compiled=SICD.compile_nonlinear(assembly))
end

function si_exact_pulse(source,time; derivative=false)
    q=Rational{BigInt}
    low,high,delay,rise,fall,width,period=
        q.((source.low,source.high,source.delay,source.rise,
            source.fall,source.width,source.period))
    time<delay && return derivative ? q(0) : low
    phase=time-delay-period*fld(time-delay,period)
    phase<rise && return derivative ? (high-low)/rise :
        low+(high-low)*phase/rise
    phase<rise+width && return derivative ? q(0) : high
    phase<rise+width+fall && return derivative ? (low-high)/fall :
        high+(low-high)*(phase-rise-width)/fall
    derivative ? q(0) : low
end

function si_native_comparison(source; horizon=2.5)
    network=si_network(source)
    inferred=only(SIPEC._ir_order_sources(network,nothing,horizon))
    ordered=SIPEC._ir_owned_sources((inferred,))
    @test only(ordered)===inferred
    compiled=network.compiled
    times=collect(range(0.,horizon;length=81))
    initial=Dict(name=>0. for name in compiled.storage_names)
    options=(;initial,reltol=1e-9,vntol=1e-12,trtol=1,energy=false,
        force_output_steps=true,save=:all,optimize=:none,projection=:all)
    direct=SICD.solve_transient(compiled,times;options...)
    inferred_run=SICD.solve_transient(compiled,times;
        waveforms=Dict("vdrive"=>(t->SIPEC.waveform_nominal(inferred,t))),
        breakpoints=[Float64(t) for t in waveform_breakpoints(inferred) if 0<t<horizon],
        options...)
    direct_indices=[searchsortedfirst(direct.time,t) for t in times]
    inferred_indices=[searchsortedfirst(inferred_run.time,t) for t in times]
    @test direct.time[direct_indices]==times
    @test inferred_run.time[inferred_indices]==times
    direct_voltage=SICD.node_voltage(direct,"output")[direct_indices]
    inferred_voltage=SICD.node_voltage(inferred_run,"output")[inferred_indices]
    @test all(isfinite,direct_voltage) && all(isfinite,inferred_voltage)
    discrepancy=maximum(abs,direct_voltage-inferred_voltage)
    @test discrepancy<3e-7
    @test maximum(abs,direct_voltage)>.05
    println("native source card ",nameof(typeof(source)),
        ": inferred/direct voltage discrepancy=",discrepancy)
    inferred
end

@testset "native UncertainPWL source-card hooks" begin
    source=UncertainPWL([0.,.25,.5,1.],[0.,1.,.5,0.];
        delay=(.0625,.1875),nominal_delay=.125)
    @test source isa SICD.AbstractSpiceWaveform
    @test isimmutable(source)
    element=NetlistElement("vtest",:V,"a","0";waveform=source,dc=99.)
    @test element.waveform===source
    @test SICD.source_value(source,.25)==source(.25)==.5
    @test SICD.source_value(element,.25)==.5
    @test SICD.source_breakpoints(source,0.,.75)==[.125,.375,.625]
    @test SICD._model_source_rate(source,.1)==0.
    @test SICD._model_source_rate(source,.125)==4.
    @test SICD._model_source_rate(source,.375)==-2.
    @test SICD._model_source_rate(source,.625)==-1.
    @test SICD._model_source_rate(source,2.)==0.
    @test SICD._waveform_nonzero(source)
    @test !SICD._waveform_nonzero(UncertainPWL([0.,1.],[0.,0.]))
    @test SICD._waveform_nonzero(UncertainPWL([0.,1.],[0.,0.];prehistory=1.))
    @test_throws DomainError SICD._model_source_rate(source,NaN)
    @test_throws DomainError SICD._model_source_rate(source,Inf)
    @test_throws ArgumentError SICD.source_breakpoints(source,-1.,1.)
    needle=UncertainPWL([0.,nextfloat(0.)],[0.,1.])
    @test needle(nextfloat(0.))==1.
    @test_throws DomainError SICD._model_source_rate(needle,0.)
    @test si_native_comparison(source)===source
end

@testset "exact finite-horizon native PULSE evidence" begin
    q=Rational{BigInt}
    pulses=(
        PulseSource(0.,1.25,.125,.25,.125,.25,1.),
        PulseSource(0.,1.2,.1,.2,.3,.1,1.1),
        PulseSource(0.,-1.5,.1,.2,.3,.1,1.1),
    )
    @test q(pulses[2].delay)+q(pulses[2].rise)!=
        q(pulses[2].delay+pulses[2].rise)
    for pulse in pulses
        evidence=only(SIPEC._ir_order_sources(si_network(pulse),nothing,2.5))
        @test isimmutable(evidence)
        @test SIPEC._waveform_assurance(evidence)===:audited
        @test SIPEC._waveform_zero_history(evidence)
        @test SIPEC._waveform_continuous(evidence)
        @test evidence.parameters==(pulse.low,pulse.high,pulse.delay,
            pulse.rise,pulse.fall,pulse.width,pulse.period)
        exact_knots=SIPEC._native_pulse_exact_knots(evidence.parameters,q(0),q(2.5))
        @test all(Float64(t) in waveform_breakpoints(evidence) for t in exact_knots)
        for (lo,hi) in ((-.1,.05),(0.,.1),(.1,.3),
                (prevfloat(.3),nextfloat(.3)),(.4,.6),(1.,1.4),(0.,2.5))
            T=interval(lo,hi)
            range=waveform_enclosure(evidence,T)
            slope=SIPEC._waveform_nominal_slope_enclosure(evidence,T)
            @test isguaranteed(range) && decoration(range)==com
            @test slope!==nothing && isguaranteed(slope) && decoration(slope)==com
            @test isequal_interval(waveform_nominal_enclosure(evidence,T),range)
            @test SIPEC._waveform_difference(evidence,T)==interval(0.)
            for k in 0:20
                t=q(lo)+(q(hi)-q(lo))*k//20
                value=si_exact_pulse(pulse,t)
                rate=si_exact_pulse(pulse,t;derivative=true)
                @test inf(range)<=value<=sup(range)
                @test inf(slope)<=rate<=sup(slope)
                change=value-si_exact_pulse(pulse,q(lo))
                mean_value=slope*interval(Float64,t-q(lo))
                @test inf(mean_value)<=change<=sup(mean_value)
            end
        end
        @test waveform_nominal(evidence,.25)≈Float64(si_exact_pulse(pulse,q(.25)))
        @test_throws VerificationError waveform_enclosure(evidence,interval(2.5,3.))
        @test_throws VerificationError waveform_nominal(evidence,3.)
        si_native_comparison(pulse)
    end
    excessive=PulseSource(0.,1.,0.,.125,.125,.25,1.)
    @test_throws VerificationError SIPEC._ir_infer_source(excessive,1025.)
    overflowing=PulseSource(0.,floatmax(Float64),0.,.125,.125,.25,1.)
    @test_throws VerificationError SIPEC._ir_infer_source(overflowing,1.)
end

@testset "native PWL preserves held times and owns its data" begin
    source=PWLSource([.125,.375,.75,1.],[0.,1.,.5,0.])
    evidence=only(SIPEC._ir_order_sources(si_network(source),nothing,2.5))
    @test evidence isa ScalarWaveform
    @test evidence.knots==(0.,.125,.375,.75,1.)
    @test evidence.right==(0.,0.,1.,.5,0.)
    for t in range(0.,2.5;length=31)
        @test waveform_nominal(evidence,t)≈source(t) atol=2e-15
    end
    si_native_comparison(source)
    source.values[2]=9.
    @test waveform_nominal(evidence,.375)==1.
    @test waveform_nominal(evidence,.05)==0.
end

@testset "source inference refuses unsupported laws and bad source selection" begin
    unsupported=(
        SinusoidalSource(1.,1.),
        SICD.ExpSource(0.,1.,.1,.2,.5,.3),
        SICD.SFFMSource(0.,1.,1.,.5,2.),
        PWLSource([0.,1.,2.],[0.,1.,0.];repeat=true),
        SICD.SpicePulseSource(0.,1.,0.,0.,.1,.2,Inf),
        PulseSource(1.,2.,.125,.125,.125,.25,1.),
        PWLSource([0.,1.],[1.,0.]),
        PWLSource([.125,1.],[1.,0.]),
    )
    override=ScalarWaveform([0.,1.],[0.,1.])
    for source in unsupported
        network=si_network(source)
        @test_throws VerificationError SIPEC._ir_order_sources(network,nothing,2.)
        @test only(SIPEC._ir_order_sources(network,Dict("VDRIVE"=>override),2.))===override
    end
    uncertain=UncertainPWL([0.,1.],[0.,1.];prehistory=1.)
    @test_throws VerificationError SIPEC._ir_owned_sources(
        SIPEC._ir_order_sources(si_network(uncertain),nothing,2.))
    dc=si_network(nothing)
    inferred=only(SIPEC._ir_order_sources(dc,nothing,2.))
    @test inferred isa ScalarWaveform
    @test waveform_nominal(inferred,0.)==.75
    @test inferred.left[1]==0.
    @test SIPEC._waveform_zero_history(inferred)
    @test only(SIPEC._ir_order_sources(dc,Dict("vdrive"=>.25),2.)).right==(.25,.25)
    @test_throws ArgumentError SIPEC._ir_order_sources(dc,Dict("unknown"=>override),2.)
    @test_throws ArgumentError SIPEC._ir_order_sources(dc,
        Dict("vdrive"=>override,"VDRIVE"=>override),2.)
    @test_throws DimensionMismatch SIPEC._ir_order_sources(dc,(),2.)
    @test_throws DimensionMismatch SIPEC._ir_order_sources(dc,(override,override),2.)
    @test_throws ArgumentError SIPEC._ir_order_sources(dc,nothing,0.)
    @test_throws ArgumentError SIPEC._ir_order_sources(dc,nothing,Inf)
    current=UncertainPWL([0.,.5,1.],[0.,.25,0.])
    assembly=si_assembly(nothing)
    mixed=ModelAssembly(ModelRegistry(),Netlist([assembly.base.elements;
        NetlistElement("idrive",:I,"0","output";dc=9.,waveform=current)]))
    network=(;source_names=["idrive","vdrive"],compiled=SICD.compile_nonlinear(mixed))
    ordered=SIPEC._ir_order_sources(network,nothing,2.)
    @test ordered[1]===current
    @test waveform_nominal(ordered[2],.5)==.75
end

@testset "matched drive inference does not drop source cards" begin
    source=UncertainPWL([0.,.25,1.],[0.,1.,0.];delay=(.0625,.125))
    reduction=matched_drive_reduction(si_assembly(source;matched=true);
        line="tline",source="vdrive")
    @test uncertain_pwl_data(reduction.source)==uncertain_pwl_data(source)
    @test reduction.delayed_source.values==source.values
    @test reduction.delayed_source.nominal_delay==source.nominal_delay+.125
    for waveform in (PulseSource(0.,1.,.125,.125,.125,.25,1.),
            PWLSource([0.,1.],[0.,1.]),SinusoidalSource(1.,1.))
        @test_throws VerificationError matched_drive_reduction(
            si_assembly(waveform;matched=true);line="tline",source="vdrive")
    end
    dc=matched_drive_reduction(si_assembly(nothing;matched=true);
        line="tline",source="vdrive")
    @test dc.source.values==(.75,.75)
end
