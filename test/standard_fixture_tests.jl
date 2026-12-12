using Test, CircuitDynamics, PortEmbedCertificates, Printf
include(joinpath(@__DIR__, "../examples/standard_circuit_fixtures.jl"))

const SFCD = CircuitDynamics
const SFPEC = PortEmbedCertificates

function sf_scattering(; t0=1., Z=1.)
    frequency = collect(range(0., 2/t0; length=257))
    exact = sample_rlc_scattering(frequency; R=Z, L=Z*t0, C=t0/Z, z0=Z)
    measured = copy(exact.s)
    for k in eachindex(frequency)
        measured[:, :, k] .+= 1e-10*cos(k)*[1. 0.; 0. 1.]
    end
    fitted = vector_fit(Network(exact.frequency, measured; z0=Z);
        poles=2, iterations=10, passivity=false)
    model = rational_scattering(fitted)
    assumptions = rlc_family_assumptions(model;
        R=(Z, Z), L=(Z*t0, Z*t0), C=(t0/Z, t0/Z), sigma=.1/t0,
        provenance="private synthetic known-RLC fixture test, not experimental hardware")
    certificate = certify_scattering(
        ScatteringData(frequency, measured; radius=2e-10, z0=Z), model, assumptions)
    @test certificate.status==:bounded
    certificate
end

sf_assembly(fixture) = fixture.family isa CircuitModelFamily ?
    fixture.family.assembly : fixture.family

function sf_reference(fixture, times; sources=fixture.reference_sources,
        assembly=fixture.reference_builder())
    compiled = SFCD.compile_nonlinear(assembly)
    initial = Dict(name=>0. for name in compiled.storage_names)
    waveforms = Dict(name=>(let source=source
        t -> SFPEC.waveform_nominal(source, t)
    end) for (name, source) in sources)
    breakpoints = sort!(unique!([Float64(t) for source in values(sources)
        for t in SFPEC.waveform_breakpoints(source) if 0<t<last(times)]))
    result = SFCD.solve_transient(compiled, times; initial, waveforms, breakpoints,
        save=:all, optimize=:none, projection=:all, fixture.solver_options...)
    indices = [searchsortedfirst(result.time, t) for t in times]
    @test result.time[indices]==times
    rows = map(fixture.outputs) do output
        value = if output isa CircuitVoltage
            plus = output.positive=="0" ? zeros(length(result.time)) :
                SFCD.node_voltage(result, output.positive)
            minus = output.negative=="0" ? zeros(length(result.time)) :
                SFCD.node_voltage(result, output.negative)
            plus-minus
        elseif output isa CircuitState
            SFCD.model_state(result, output.coordinate)
        else
            SFCD.branch_current(result, output.element)
        end
        reshape(value[indices], 1, :)
    end
    (; result, compiled, values=reduce(vcat, rows))
end

function sf_crossing(times, values, crossing)
    crossing===nothing && return nothing
    row, level = crossing.output, crossing.level
    j = findfirst(i -> values[row, i]<level<=values[row, i+1], 1:length(times)-1)
    j===nothing && return nothing
    times[j]+(times[j+1]-times[j])*
        (level-values[row, j])/(values[row, j+1]-values[row, j])
end

function sf_validate(scattering; t0=1., Z=1.)
    fixtures = standard_circuit_fixtures(scattering; time_scale=t0, impedance_scale=Z)
    @test length(fixtures)==8
    @test allunique(getproperty.(fixtures, :name))
    runs = Dict{String,Any}()
    for fixture in fixtures
        @test fixture.sources isa Dict{String,Any}
        @test fixture.times isa Vector{Float64}
        @test fixture.solver_options isa NamedTuple
        @test all(s -> s isa Union{ScalarWaveform,UncertainPWL}, values(fixture.sources))
        @test all(s -> isimmutable(s), values(fixture.sources))
        @test all(diff(fixture.times).>0)
        assembly = sf_assembly(fixture)
        reference_assembly = fixture.reference_builder()
        @test isempty(reference_assembly.linear_blocks)
        @test length(reference_assembly.instances)==length(assembly.instances)
        for (original, reference) in zip(assembly.instances, reference_assembly.instances)
            @test original.implementation===reference.implementation
            @test original.implementation.kernel isa ConstitutiveIR
        end
        network = SFPEC.circuitdynamics_ir_network(fixture.family;
            blocks=fixture.blocks, outputs=fixture.outputs,
            hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
            provenance=fixture.description, allow_unstable_blocks=true)
        @test SFPEC.verify_certificate(network)
        simulation = SFPEC.circuitdynamics_ir_transient(network, fixture.times;
            sources=[fixture.sources[name] for name in network.source_names],
            solver_options=fixture.solver_options)
        @test simulation.backend===:CircuitDynamics
        @test all(isfinite, simulation.values)
        @test all(isfinite, simulation.states)
        @test maximum(abs, simulation.values)>.05
        @test maximum(abs, simulation.states[:, end]-simulation.states[:, 1])>.01
        reference = sf_reference(fixture, simulation.times; assembly=reference_assembly)
        @test all(isfinite, reference.values)
        errors = vec(maximum(abs.(simulation.values-reference.values); dims=2))
        units = network.linear.embedding.output_units[1:length(fixture.outputs)]
        normalized_errors = [error*(unit=="A" ? Z : 1.)
            for (error, unit) in zip(errors, units)]
        @test maximum(normalized_errors)<3e-5
        crossing = sf_crossing(simulation.times, simulation.values, fixture.crossing)
        @test crossing!==nothing
        @printf("%s t0=%.3g Z=%.3g states=%d peaks=%s crossing/t0=%.4f reference=ok err=%.2g\n",
            fixture.name, t0, Z, size(simulation.states, 1),
            string(round.(vec(maximum(abs.(simulation.values); dims=2)); sigdigits=4)),
            crossing/t0, maximum(normalized_errors))
        runs[fixture.name] = (; fixture, network, simulation, reference)
    end
    runs
end

@testset "standard native circuit scenarios" begin
    runs = sf_validate(sf_scattering())

    ringing = runs["quintic_ringing"]
    voltage = ringing.simulation.values[1, :]
    @test maximum(voltage)>1.01last(voltage)
    load = only(sf_assembly(ringing.fixture).instances).implementation
    bounds = ringing.fixture.family.parameter_bounds.xload
    @test load.parameters.g==bounds.g[1]<bounds.g[2]
    @test load.parameters.c==bounds.c[1]<bounds.c[2]

    bridge = runs["controlled_bridge"]
    baseline = bridge.fixture.reference_builder()
    uncontrolled_base = SFCD.Netlist(filter(
        element -> !(element.name in ("gforward", "gfeedback")), baseline.base.elements))
    uncontrolled_assembly = ModelAssembly(ModelRegistry(), uncontrolled_base;
        instances=baseline.instances)
    uncontrolled = sf_reference(bridge.fixture, bridge.simulation.times;
        assembly=uncontrolled_assembly)
    @test maximum(abs, bridge.reference.values[1, :]-uncontrolled.values[1, :])>.02
    vr = bridge.reference.result
    @test maximum(abs, SFCD.node_voltage(vr, "sensed")-
        .5*(SFCD.node_voltage(vr, "a")-SFCD.node_voltage(vr, "b")))<1e-9
    @test any(element -> element.name=="ebuffer", baseline.base.elements)

    gm = runs["smooth_transconductance"]
    gate_off = copy(gm.fixture.reference_sources)
    gate_off["vgate"] = ScalarWaveform([0., 6.], [0., 0.])
    no_gate = sf_reference(gm.fixture, gm.simulation.times; sources=gate_off)
    @test maximum(no_gate.values[1, :]-gm.reference.values[1, :])>.1
    @test length(only(sf_assembly(gm.fixture).instances).terminals)==3

    hot = runs["electrothermal_hotspot"]
    @test hot.fixture.outputs[1] isa CircuitState
    @test hot.fixture.outputs[1].coordinate=="xhot.theta"
    @test hot.simulation.values[1, 1]==0.
    @test maximum(hot.simulation.values[1, :])>.5
    onset = Float64[]
    for delay in (0., .125)
        sources = copy(hot.fixture.reference_sources)
        sources["vdrive"] = UncertainPWL([0., .25, 6.], [0., 1.5, 1.5];
            delay=(delay, delay), nominal_delay=delay)
        endpoint = sf_reference(hot.fixture, hot.simulation.times; sources)
        push!(onset, sf_crossing(hot.simulation.times, endpoint.values, hot.fixture.crossing))
    end
    @test onset[2]-onset[1]>.1
    @printf("hotspot exact-delay endpoint onsets=%s; diagnostic, not certified intervals\n",
        string(round.(onset; digits=5)))

    rcsj = runs["normalized_rcsj_phase"]
    @test rcsj.network.linear.embedding.output_units[1]=="rad"
    @test rcsj.simulation.values[1, end]>.75
    @test maximum(abs, rcsj.simulation.values[2, :])>.1

    two = runs["two_block_feedback"]
    @test getproperty.(two.fixture.blocks, :name)==["xleft", "xright"]
    @test two.fixture.blocks[1].certificate.model.A==
        two.fixture.blocks[2].certificate.model.A
    @test count(element -> startswith(element.name, "rtruth"),
        two.fixture.reference_builder().base.elements)==2
    @test size(two.simulation.states, 1)>size(ringing.simulation.states, 1)

    @test_throws ArgumentError standard_circuit_fixtures(
        ringing.fixture.blocks[1].certificate; time_scale=0.)
    @test_throws ArgumentError standard_circuit_fixtures(
        ringing.fixture.blocks[1].certificate; impedance_scale=Inf)
end

if get(ENV, "PEC_STANDARD_FIXTURE_SCALED", "false")=="true"
    @testset "standard native scenarios at ns and 50 ohm scales" begin
        sf_validate(sf_scattering(; t0=1e-9, Z=50.); t0=1e-9, Z=50.)
    end
end
