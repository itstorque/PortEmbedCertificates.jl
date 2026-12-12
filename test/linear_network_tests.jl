using Test, LinearAlgebra, IntervalArithmetic
using CircuitDynamics, PortEmbedCertificates

function network_static_evidence(d;z0=[1.,2.],band=2.,points=401)
    m = size(d,1)
    model = RationalScattering(zeros(0,0),zeros(0,m),zeros(m,0),d;z0)
    f = collect(range(0.,band;length=points))
    data = ScatteringData(f,repeat(reshape(complex.(d),m,m,1),1,1,length(f));
        radius=1e-5,z0)
    priors = ScatteringAssumptions(;sigma=1.,shifted_bound=1.,feedthrough_radius=1e-5,
        tail=ResidualTail(0.,1.,1.;starts_at=0.),
        shifted_residual=ShiftedResidualBound(.25,0.;provenance="constant physical family"),
        provenance="independently specified passive constant scattering family")
    certificate = certify_scattering(data,model,priors)
    @test certificate.status==:bounded
    certificate
end

function run_additional_network_tests()
@testset "Audited custom linear RC replaces physical native primitives" begin
    d = [.1 .2;.2 -.1]
    block = ScatteringBlockBinding("xfilter",network_static_evidence(d);
        ports=[("a","0"),("b","0")])
    stencil = [1. -1.;-1. 1.]
    component = LinearStampComponent("parallel_rc",.5stencil,(1/3)*stencil;
        terminals=["p","n"],provenance="known linear homogeneous parallel R/C law")
    binding = LinearComponentBinding("custom_rc",component;terminals=["c","0"])
    netlist = replace(NETWORK_BASE,"Cload c 0 0.5\n"=>"","Rload c 0 3\n"=>"")
    network = circuitdynamics_linear_network(netlist;blocks=[block],components=[binding],
        outputs=[CircuitVoltage("c"),CircuitCurrent("lseries")],
        provenance="RLC topology with tuple-backed audited custom RC")
    @test verify_certificate(network)
    @test isempty(network.compiled.assembly.groups)
    times = collect(range(0.,2.;length=257))
    run = certify_circuitdynamics_network_step(network,times;
        source_amplitudes=[.2],tolerances=[.02,.02],bound_method=:uniform)
    @test run.certificate.status==:trusted
    @test verify_certificate(run.certificate)
    expected = network_nodal_reference([d],[[1.,2.]],times)
    truth = reduce(hcat,([e.voltage,e.current] for e in expected))
    @test maximum(abs,run.simulation.values-truth)<2e-5
    @test_throws ArgumentError circuitdynamics_linear_network(netlist;blocks=[block],
        components=[sin],outputs=[CircuitVoltage("c")],provenance="unregistered kernel")
end

@testset "Independent current drives and primitive current observables" begin
    evidence = network_static_evidence(fill(.2,1,1);z0=[1.])
    block = ScatteringBlockBinding("xload",evidence;ports=[("a","0")])
    network = circuitdynamics_linear_network("Idrive a 0 DC 0\nRshunt a 0 2\n";
        blocks=[block],outputs=[CircuitVoltage("a"),CircuitCurrent("idrive"),
            CircuitCurrent("rshunt")],provenance="current-driven resistive one-port")
    @test network.embedding.source_units==["A"]
    run = certify_circuitdynamics_network_step(network,[0.,1.];
        source_amplitudes=[.2],tolerances=fill(.01,3),bound_method=:uniform)
    @test run.certificate.status==:trusted
    @test verify_certificate(run.certificate)
    voltage = -.2/(1/2+(1-.2)/(1+.2))
    @test run.simulation.values[:,1] ≈ [voltage,.2,voltage/2] atol=1e-12

    differential = circuitdynamics_linear_network(
        "Vdrive source 0 DC 0\nRsource source a 2\nRreturn ref 0 3\n";
        blocks=[ScatteringBlockBinding("xdifferential",evidence;ports=[("a","ref")])],
        outputs=[CircuitVoltage("a","ref"),CircuitCurrent("rsource")],
        provenance="differential one-port with explicit return conductor")
    drun = certify_circuitdynamics_network_step(differential,[0.,1.];
        source_amplitudes=[.2],tolerances=[.01,.01],bound_method=:uniform)
    @test drun.certificate.status==:trusted
    @test verify_certificate(drun.certificate)
    @test drun.simulation.values[:,1] ≈ [.2/6.5*1.5,.2/6.5] atol=1e-12
end

@testset "Custom transformer constraints participate in the whole proof" begin
    k = [0. 0. 0. 0. 1.;0. 0. 0. 0. -1.;
         0. 0. 0. 0. -2.;0. 0. 0. 0. 2.;1. -1. -2. 2. 0.]
    component = LinearStampComponent("ideal_turns",zeros(5,5),k;
        terminals=["pp","pn","sp","sn"],states=["ip"],provenance="ideal two-to-one turns")
    turns = LinearComponentBinding("xturns",component;terminals=["b","0","tap","0"])
    d = [.1 .2;.2 -.1]
    block = ScatteringBlockBinding("xfilter",network_static_evidence(d);
        ports=[("a","0"),("b","0")])
    network = circuitdynamics_linear_network(NETWORK_BASE*"Rtap tap 0 10\n";
        blocks=[block],components=[turns],outputs=[CircuitVoltage("tap"),CircuitVoltage("c")],
        provenance="custom ideal transformer with algebraic winding-current coordinate")
    times = collect(range(0.,2.;length=257))
    run = certify_circuitdynamics_network_step(network,times;
        source_amplitudes=[.2],tolerances=[.02,.02],bound_method=:uniform)
    @test run.certificate.status==:trusted
    @test verify_certificate(run.certificate)
    expected = network_nodal_reference([d],[[1.,2.]],times;transformer=true)
    truth = reduce(hcat,([e.port_voltage/2,e.voltage] for e in expected))
    @test maximum(abs,run.simulation.values-truth)<2e-5
end

@testset "Mixed independent voltage and current sources combine before uncertainty" begin
    d = [.1 .2;.2 -.1]
    block = ScatteringBlockBinding("xfilter",network_static_evidence(d);
        ports=[("a","0"),("b","0")])
    network = circuitdynamics_linear_network(NETWORK_BASE*"Ibias c 0 DC 0\n";
        blocks=[block],outputs=[CircuitVoltage("c"),CircuitCurrent("lseries")],
        provenance="simultaneous independent voltage and current drives")
    @test network.source_names==["ibias","vdrive"]
    @test network.embedding.source_units==["A","V"]
    times = collect(range(0.,2.;length=257))
    run = certify_circuitdynamics_network_step(network,times;
        source_amplitudes=[-.02,.2],tolerances=[.02,.02],bound_method=:uniform)
    @test run.certificate.status==:trusted
    @test verify_certificate(run.certificate)
    iz = Diagonal(1 ./ sqrt.([1.,2.]))
    y = iz*((I-d)/(I+d))*iz
    y[1,1] += .5
    v = y\[.5 0.;0. -1.]
    a = [v[2,2] -1.;2. -2/3]
    b = [.2v[2,1],.04]
    for time in (.013,.55,2.)
        state = a\((exp(a*time)-I)*b)
        box = output_interval(run.certificate,time)
        @test inf(box[1])<=state[2]<=sup(box[1])
        @test inf(box[2])<=state[1]<=sup(box[2])
    end
end

@testset "Actual independently fitted dynamic RLC blocks in a shared network" begin
    frequency = collect(range(0.,2.;length=2001))
    certificates = ScatteringCertificate[]
    for reference in (1.,2.)
        measured = sample_rlc_scattering(frequency;R=1.,L=1.,C=1.,z0=reference)
        fit = vector_fit(measured;poles=2,iterations=10,passivity=false)
        model = rational_scattering(fit)
        @test size(model.A,1)>0
        priors = rlc_family_assumptions(model;R=(1.,1.),L=(1.,1.),C=(1.,1.),
            sigma=.1,uniform_sigma=.05,provenance="independently specified exact RLC topology")
        data = ScatteringData(frequency,measured.s;radius=1e-8,z0=reference)
        certificate = certify_scattering(data,model,priors)
        @test certificate.status==:bounded
        push!(certificates,certificate)
    end
    blocks = [ScatteringBlockBinding("xleft",certificates[1];
        ports=[("a","0"),("mid","0")]),ScatteringBlockBinding("xright",certificates[2];
        ports=[("mid","0"),("b","0")])]
    network = circuitdynamics_linear_network(NETWORK_BASE;blocks,
        outputs=[CircuitVoltage("c"),CircuitCurrent("lseries")],
        allow_unstable_blocks=true,provenance="two separately measured fitted dynamic RLC blocks")
    times = collect(range(0.,2.;length=257))
    run = certify_circuitdynamics_network_step(network,times;
        source_amplitudes=[.2],tolerances=[.02,.02],bound_method=:uniform)
    @test run.certificate.status==:trusted
    @test verify_certificate(run.certificate)
    # Independent KCL states: (i1,v1,i2,v2,i_external,v_load).
    a = [-3. -1. 0. 0. 0. 0.;
          1. 0. -1. 0. 0. 0.;
          0. 1. -1. -1. 0. 0.;
          0. 0. 1. 0. -1. 0.;
          0. 0. 0. 1. 0. -1.;
          0. 0. 0. 0. 2. -2/3]
    b = [.2,0.,0.,0.,0.,0.]
    for time in (0.,.013,.55,1.999,2.)
        state = a\((exp(a*time)-I)*b)
        box = output_interval(run.certificate,time)
        @test inf(box[1])<=state[6]<=sup(box[1])
        @test inf(box[2])<=state[5]<=sup(box[2])
    end
end

@testset "Unsupported and nonclassical descriptor cases refuse explicitly" begin
    block = ScatteringBlockBinding("xfilter",network_static_evidence([.1 .2;.2 -.1]);
        ports=[("a","0"),("b","0")])
    @test_throws ArgumentError circuitdynamics_linear_network(NETWORK_BASE;
        blocks=[block],outputs=[CircuitCurrent("cload")],provenance="derivative observable")
    @test_throws VerificationError circuitdynamics_linear_network(
        "Vdrive a 0 DC 0\nCforced a 0 1\nRload b 0 3\n";
        blocks=[block],outputs=[CircuitVoltage("b")],provenance="source-determined charge")
    @test_throws ArgumentError circuitdynamics_linear_network(
        NETWORK_BASE*"Lother a 0 1\nKcouple Lseries Lother 0.9\n";
        blocks=[block],outputs=[CircuitVoltage("c")],provenance="unsupported mutual stamp")
    @test_throws ArgumentError circuitdynamics_linear_network(NETWORK_BASE;
        blocks=[block,block],outputs=[CircuitVoltage("c")],provenance="duplicate physical instance")
end

@testset "Finite pulses reuse the verified larger linear network" begin
    d = [.1 .2;.2 -.1]
    block = ScatteringBlockBinding("xfilter",network_static_evidence(d);
        ports=[("a","0"),("b","0")])
    network = circuitdynamics_linear_network(NETWORK_BASE;blocks=[block],
        outputs=[CircuitVoltage("c")],provenance="finite pulses through the complete RLC network")
    source = ScalarWaveform([0.,.5,1.,1.5,2.],
        [0.,.2,0.,-.1,0.],[.2,0.,-.1,0.,0.])
    times = collect(range(0.,2.;length=257))
    run = certify_circuitdynamics_network_waveform(network,source,times;tolerance=.02)
    @test run.simulation.backend==:CircuitDynamics
    @test run.certificate.status==:trusted
    @test verify_certificate(run.certificate)
    for time in (.013,.5,.75,1.,1.125,1.999,2.)
        truth = 0.
        for (knot,jump) in zip(source.knots,source.right.-source.left)
            time>=knot || continue
            truth += only(network_nodal_reference([d],[[1.,2.]],[time-knot];amplitude=jump)).voltage
        end
        box = output_interval(run.certificate,time)
        @test inf(box)<=truth<=sup(box)
    end
    @test_throws ArgumentError certify_circuitdynamics_network_waveform(network,sin,times)
end
end

const NETWORK_BASE = """
Vdrive source 0 DC 0
Rsource source a 2
Lseries b c 1
Cload c 0 0.5
Rload c 0 3
Ebuffer sensed 0 c 0 2
Rbuffer sensed 0 10
Gbuffer gnode 0 c 0 0.1
Rg gnode 0 5
Fbuffer fnode 0 Lseries 0.1
Rf fnode 0 5
Hbuffer hnode 0 Lseries 2
Rh hnode 0 10
"""

function network_nodal_reference(ds,refs,times;amplitude=.2,transformer=false)
    n = length(ds)+1
    y = zeros(n,n)
    for (index,(d,z)) in enumerate(zip(ds,refs))
        iz = Diagonal(1 ./ sqrt.(z))
        y[index:index+1,index:index+1] += iz*((I-d)/(I+d))*iz
    end
    y[1,1] += 1/2
    transformer && (y[end,end] += 1/40)
    rhs = zeros(n,2)
    rhs[1,1],rhs[end,2] = .5,-1.
    coefficients = y\rhs
    a = [coefficients[end,2] -1.;2. -2/3]
    b = [coefficients[end,1],0.]
    map(times) do time
        x = a\((exp(a*time)-I)*b)*amplitude
        (;current=x[1],voltage=x[2],
            port_voltage=dot(coefficients[end,:],[amplitude,x[1]]))
    end
end

@testset "Native linear RLC and controlled-source extraction" begin
    d = [.1 .2;.2 -.1]
    evidence = network_static_evidence(d)
    block = ScatteringBlockBinding("xfilter",evidence;ports=[("a","0"),("b","0")])
    outputs = [CircuitVoltage("c"),CircuitCurrent("lseries"),CircuitVoltage("sensed"),
        CircuitVoltage("gnode"),CircuitVoltage("fnode"),CircuitVoltage("hnode")]
    network = circuitdynamics_linear_network(NETWORK_BASE;blocks=[block],outputs,
        provenance="RLC ladder and native E/F/G/H controlled-source topology")
    @test network.source_names==["vdrive"]
    @test verify_certificate(network)
    times = collect(range(0.,2.;length=257))
    run = certify_circuitdynamics_network_step(network,times;
        source_amplitudes=[.2],tolerances=fill(.02,6),bound_method=:uniform)
    @test run.simulation.backend==:CircuitDynamics
    @test run.certificate.status==:trusted
    @test verify_certificate(run.certificate)
    expected = network_nodal_reference([d],[[1.,2.]],times)
    truth = reduce(hcat,([e.voltage,e.current,2e.voltage,-.5e.voltage,
        -.5e.current,2e.current] for e in expected))
    @test maximum(abs,run.simulation.values-truth)<2e-5
    for index in (1,2,20,129,257)
        box = output_interval(run.certificate,times[index])
        @test all(i -> inf(box[i])<=truth[i,index]<=sup(box[i]),1:6)
    end
    @test output_ball(run.certificate,1.015).units==["V","A","V","V","V","V"]
    tight = certify_circuitdynamics_network_step(network,times;
        source_amplitudes=[.2],tolerances=zeros(6))
    @test tight.certificate.status==:inconclusive
    @test_throws UntrustedTimeError output_ball(tight.certificate,0.)
    for mutate in (n -> (n.compiled.K[1,1]+=1.),
            n -> (n.environment.E[1,1]+=1.),
            n -> (n.embedding.reduction.inputs.E[1,1]+=1),
            n -> (n.blocks[1].certificate.model.D[1,1]+=.01),
            n -> (n.source_names[1]="wrong"))
        changed = deepcopy(network)
        mutate(changed)
        @test !verify_certificate(changed)
        @test_throws VerificationError circuitdynamics_network_step(changed,times;
            source_amplitudes=[.2])
    end
end

@testset "Native ideal transformer represented by controlled sources" begin
    d = [.1 .2;.2 -.1]
    block = ScatteringBlockBinding("xfilter",network_static_evidence(d);
        ports=[("a","0"),("b","0")])
    netlist = NETWORK_BASE*"""
    Eprimary b 0 tap 0 2
    Fsecondary tap 0 Eprimary -2
    Rtap tap 0 10
    """
    network = circuitdynamics_linear_network(netlist;blocks=[block],
        outputs=[CircuitVoltage("tap"),CircuitVoltage("c")],
        provenance="ideal 2:1 transformer built from native E/F constraints")
    times = collect(range(0.,2.;length=257))
    run = certify_circuitdynamics_network_step(network,times;
        source_amplitudes=[.2],tolerances=[.02,.02],bound_method=:uniform)
    @test run.certificate.status==:trusted
    @test verify_certificate(run.certificate)
    expected = network_nodal_reference([d],[[1.,2.]],times;transformer=true)
    truth = reduce(hcat,([e.port_voltage/2,e.voltage] for e in expected))
    @test maximum(abs,run.simulation.values-truth)<2e-5
end

@testset "Several measured blocks share native nodes and one proof" begin
    ds = ([.1 .2;.2 -.1],[.05 .15;.25 -.05])
    refs = ([1.,2.],[3.,1.5])
    left = network_static_evidence(ds[1];z0=refs[1],points=401)
    right = network_static_evidence(ds[2];z0=refs[2],band=3.,points=601)
    blocks = [ScatteringBlockBinding("xleft",left;ports=[("a","0"),("mid","0")]),
        ScatteringBlockBinding("xright",right;ports=[("mid","0"),("b","0")])]
    network = circuitdynamics_linear_network(NETWORK_BASE;blocks,
        outputs=[CircuitVoltage("c"),CircuitCurrent("lseries")],
        provenance="separately measured nonreciprocal blocks with shared mid node")
    @test network.scattering isa CompositeScatteringCertificate
    @test network.scattering.labels==["xleft","xright"]
    @test network.scattering.certificates[1].data.frequency_hz !=
        network.scattering.certificates[2].data.frequency_hz
    @test length(network.compiled.devices)==2
    times = collect(range(0.,2.;length=257))
    run = certify_circuitdynamics_network_step(network,times;
        source_amplitudes=[.2],tolerances=[.02,.02],bound_method=:uniform)
    @test run.certificate.status==:trusted
    @test verify_certificate(run.certificate)
    expected = network_nodal_reference(ds,refs,times)
    truth = reduce(hcat,([e.voltage,e.current] for e in expected))
    @test maximum(abs,run.simulation.values-truth)<2e-5
    for time in (0.,.013,.55,1.999,2.)
        e = only(network_nodal_reference(ds,refs,[time]))
        box = output_interval(run.certificate,time)
        @test inf(box[1])<=e.voltage<=sup(box[1])
        @test inf(box[2])<=e.current<=sup(box[2])
    end
end

run_additional_network_tests()
