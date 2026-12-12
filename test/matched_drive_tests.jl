using Test,CircuitDynamics,PortEmbedCertificates,IntervalArithmetic

const MATCHED_DRIVE_NETLIST="""
Vdrive drive 0 DC 0
Rsource drive launch 1
Tfeed launch 0 receive 0 Z0=1 TD=0.1
Rload receive 0 2
Cload receive 0 1
"""

@testset "matched uncertain drive-line boundary" begin
    assembly=ModelAssembly(ModelRegistry(),parse_netlist(MATCHED_DRIVE_NETLIST))
    line=only(filter(e->e.kind===:T,assembly.base.elements))
    @test line.control_positive=="receive"
    @test line.value==1. && line.delay==.1
    @test_throws ArgumentError parse_netlist("Tbad a 0 b 0 Z0=1 Z0=2")
    @test_throws ArgumentError parse_netlist("Tbad a 0 b 0 Z0=1 F=1")
    source=ScalarWaveform([0.,.25,.5,1.],[0.,1.,1.,0.])
    reduction=matched_drive_reduction(assembly;line="tfeed",source="vdrive",
        waveform=source,delay_bounds=(.08,.12))
    @test verify_certificate(reduction)
    @test all(e->e.kind!==:T,reduction.reduced.base.elements)
    @test reduction.delayed_source.nominal_delay==.1
    @test reduction.delayed_source.delay==(.08,.12)
    for (a,b) in ((0.,.1),(.1,.3),(.4,.6),(1.,1.5))
        value=waveform_enclosure(reduction.delayed_source,interval(a,b))
        for t in range(a,b;length=9),delay in range(.08,.12;length=7)
            # Piecewise-linear samples are a diagnostic in addition to the
            # exact source-family algebra tested separately.
            actual=PortEmbedCertificates.source_value(source,t-delay)
            @test inf(value)-8eps(max(1.,abs(actual)))<=actual<=
                sup(value)+8eps(max(1.,abs(actual)))
        end
    end
    bad=ModelAssembly(ModelRegistry(),parse_netlist(
        replace(MATCHED_DRIVE_NETLIST,"Rsource drive launch 1"=>"Rsource drive launch 2")))
    @test_throws VerificationError matched_drive_reduction(bad;
        line="tfeed",source="vdrive",waveform=source)
    extra=ModelAssembly(ModelRegistry(),parse_netlist(MATCHED_DRIVE_NETLIST*
        "\nRtap launch receive 10\n"))
    @test_throws VerificationError matched_drive_reduction(extra;
        line="tfeed",source="vdrive",waveform=source)
    @test_throws ArgumentError matched_drive_reduction(assembly;
        line="tfeed",source="vdrive",delay_bounds=(.11,.12))
    mutated=deepcopy(reduction)
    pop!(mutated.original.base.elements)
    @test !verify_certificate(mutated)
    uncertain_source=UncertainPWL([0.,.25,.5],[0.,1.,0.];delay=(.01,.02))
    combined=matched_drive_reduction(assembly;line="tfeed",source="vdrive",
        waveform=uncertain_source,delay_bounds=(.08,.12))
    lo=Rational{BigInt}(.01)+Rational{BigInt}(.08)
    hi=Rational{BigInt}(.02)+Rational{BigInt}(.12)
    @test combined.delayed_source.delay[1]<=lo<=hi<=combined.delayed_source.delay[2]
    @test verify_certificate(combined)

    times=collect(range(0.,2.;length=129))
    solve(assembly,drive)=begin
        circuit=compile_nonlinear(assembly)
        initial=Dict(name=>0. for name in circuit.storage_names)
        solve_transient(circuit,times;initial,
            waveforms=Dict("vdrive"=>(t->drive(t))),
            reltol=1e-8,vntol=1e-11,energy=false,
            save=:all,optimize=:none,projection=:all,
            breakpoints=collect(waveform_breakpoints(source)))
    end
    original=solve(assembly,t->PortEmbedCertificates.source_value(source,t))
    reduced=solve(reduction.reduced,reduction.delayed_source)
    mismatch=maximum(abs.(node_voltage(original,"receive")-node_voltage(reduced,"receive")))
    println("matched-line native downstream discrepancy: ",mismatch)
    @test mismatch<2e-6
end
