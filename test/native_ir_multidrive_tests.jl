if !isdefined(@__MODULE__,:ir_fixture)
    fixture_path = joinpath(@__DIR__,"native_ir_network_tests.jl")
    include_string(@__MODULE__,first(split(read(fixture_path,String),"@testset")),fixture_path)
end

@testset "exact algebraic block support, not numerical zeroing" begin
    @test size(XIR._ir_structural_inverse(zeros(Interval{Float64},0,0),
        zeros(Interval{Float64},0,0)))==(0,0)
    @test_throws DimensionMismatch XIR._ir_structural_inverse(
        interval.(ones(2,2)),interval.(ones(1,1)))
    blocks = Rational{BigInt}[2 1 0 0;1 3 0 0;0 0 3 1;0 0 0 2]
    for rows in ([1,2,3,4],[3,1,4,2]), columns in ([1,2,3,4],[4,2,1,3])
        exact = blocks[rows,columns]
        original = P.verified_inverse(interval.(exact))
        refined = XIR._ir_structural_inverse(original,interval.(exact))
        answer = inv(exact)
        @test all(inf(refined[i])<=answer[i]<=sup(refined[i]) for i in eachindex(answer))
        @test all(isguaranteed,refined) && all(x -> decoration(x)==com,refined)
        for i in eachindex(exact)
            @test inf(original[i])<=inf(refined[i])<=sup(refined[i])<=sup(original[i])
        end
        # Off-block zeros are exact. Triangular zeros inside a connected block
        # need not be proved by this deliberately structural refinement.
        @test count(P._iv_exact_zero,refined)>=8
        @test any(i -> !P._iv_exact_zero(original[i]) && P._iv_exact_zero(refined[i]),
            eachindex(original))
    end
    connected = copy(blocks)
    connected[1,3] = 1//big(2)^80
    original = P.verified_inverse(interval.(connected))
    refined = XIR._ir_structural_inverse(original,interval.(connected))
    @test !P._iv_exact_zero(refined[1,3])
    @test all(inf(refined[i])<=inv(connected)[i]<=sup(refined[i])
        for i in eachindex(refined))
    @test all(inf(original[i])==inf(refined[i]) && sup(original[i])==sup(refined[i])
        for i in eachindex(original))
    @test_throws VerificationError XIR._ir_structural_inverse(
        interval.(Matrix{Float64}(I,2,2)),interval.([1. 0.;0. 0.]))
end

function ir_multidrive_fixture(drive,auxiliary;reverse_elements=false)
    device = ir_electrothermal()
    instance = device_instance(device,"xdevice";terminals=["a","0"],reservoir="ir-test")
    base = parse_netlist("""
    $drive drive 0 DC 0
    Rdrive drive a 1
    Rload a 0 1
    $auxiliary aux 0 DC 1
    Raux aux tap 2
    Rtap tap 0 1
    """)
    elements = reverse_elements ? reverse(base.elements) : base.elements
    assembly = ModelAssembly(ModelRegistry(),Netlist(elements);instances=[instance])
    circuitdynamics_ir_network(assembly;blocks=[ir_static_block()],
        outputs=[CircuitVoltage("a"),CircuitCurrent("rload"),CircuitVoltage("tap")],
        hardware_regime=IRREGIME,provenance="private source-order and disconnected-readout regression")
end

@testset "two-source permutation and native field pairing" begin
    active_states = Matrix{Float64}[]
    for (drive,auxiliary,reversed) in (("vzdrive","vaaux",false),("vadrive","vzaux",true))
        network = ir_multidrive_fixture(drive,auxiliary;reverse_elements=reversed)
        @test verify_certificate(network)
        sources = P._ir_order_sources(network,nothing,1.)
        @test findfirst(==(auxiliary),network.source_names)==(reversed ? 2 : 1)
        @test [waveform_nominal(source,0.) for source in sources]==
            [name==auxiliary ? 1. : 0. for name in network.source_names]
        index = findfirst(==(auxiliary),network.source_names)
        @test all(P._iv_exact_zero,network.channels.Bu[:,index])
        @test all(P._iv_exact_zero,network.channels.Dau[:,index])
        @test all(P._iv_exact_zero,network.channels.Dzu[:,index])
        field = native_ir_field(network,sources)
        @test P._native_ir_deeply_immutable(field)
        zero_state = interval.([0.,0.])
        @test all(P._iv_exact_zero,P.hermite_field_value(field,interval(0.,1.),zero_state))
        @test all(P._iv_exact_zero,P.ir_incident(field,interval(0.,1.),zero_state))
        equilibrium = certify_ir_transient(network,[0.,.5,1.];max_subdivisions=1)
        explicit = certify_ir_transient(network,[0.,.5,1.];
            sources=Dict(auxiliary=>1.,drive=>0.),max_subdivisions=1)
        @test equilibrium.certificate.status===explicit.certificate.status===:trusted
        @test verify_certificate(equilibrium.certificate)
        @test all(iszero,equilibrium.simulation.states)
        @test all(iszero,equilibrium.simulation.reconstruction.right_rates)
        @test equilibrium.simulation.values==explicit.simulation.values
        @test all(abs.(equilibrium.simulation.values[3,:].-1/3).<eps(1.))
        @test equilibrium.certificate.residual.bound==0.
        # Activate both sources and compare the real native solution with its
        # field, independently using the exact rational thermal equations.
        active = Tuple(ScalarWaveform([0.,1.],fill(name==drive ? .25 : 1.,2))
            for name in network.source_names)
        nominal = native_ir_field(network,active;physical=false)
        simulation = circuitdynamics_ir_transient(network,collect(0.:.01:.1);
            sources=active,solver_options=(;rtol=1e-10,atol=1e-12))
        push!(active_states,simulation.states)
        native_voltage = findfirst(==("v:a"),network.compiled.unknown_names)
        native_thermal = findfirst(==("xdevice.z"),network.compiled.unknown_names)
        @test simulation.states==simulation.result.state[[native_voltage,native_thermal],:]
        for j in eachindex(simulation.times)
            v,z = Rational{BigInt}.(simulation.states[:,j])
            expected = (1//4-13//4*v-v*z/2,v^2/8-z)
            values = P.hermite_field_value(nominal,interval(simulation.times[j]),
                interval.(simulation.states[:,j]))
            @test all(inf(values[i])<=expected[i]<=sup(values[i]) for i in 1:2)
            @test all(abs(simulation.reconstruction.right_rates[i,j]-Float64(expected[i]))<1e-14
                for i in 1:2)
            observed = P.ir_observables(nominal,interval(simulation.times[j]),
                interval.(simulation.states[:,j]))
            @test all(inf(observed[i])-1e-14<=simulation.values[i,j]<=sup(observed[i])+1e-14
                for i in 1:3)
        end
    end
    @test isapprox(active_states[1],active_states[2];rtol=1e-9,atol=1e-12)
end

include(joinpath(@__DIR__,"../examples/standard_certification.jl"))

@testset "fitted RLC plus disconnected biased divider" begin
    scattering = nonlinear_measured_rlc(;samples=257)
    fixture = first(standard_circuit_fixtures(scattering))
    base = fixture.family.assembly
    elements = vcat(base.base.elements,parse_netlist("""
    Vaux aux 0 DC 1
    Raux aux tap 2
    Rtap tap 0 1
    """).elements)
    assembly = ModelAssembly(ModelRegistry(),Netlist(elements);instances=base.instances)
    family = CircuitModelFamily(assembly;parameter_bounds=fixture.family.parameter_bounds)
    network = circuitdynamics_ir_network(family;blocks=fixture.blocks,
        outputs=[CircuitVoltage("tap")],hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        provenance="private reproduction of disconnected divider in measured RLC circuit",
        allow_unstable_blocks=true)
    @test network.source_names==["vaux","vdrive"]
    @test all(P._iv_exact_zero,network.channels.Bu[:,1])
    @test all(P._iv_exact_zero,network.channels.Dau[:,1])
    @test all(P._iv_exact_zero,network.channels.Dyu[:,2])
    result = certify_ir_transient(network,[0.,.5,1.];max_subdivisions=1)
    @test result.certificate.status===:trusted
    @test verify_certificate(result.certificate)
    @test result.certificate.residual.bound==0.
    @test all(iszero,result.simulation.states)
    @test all(iszero,result.simulation.reconstruction.right_rates)
    @test all(abs.(result.simulation.values.-1/3).<eps(1.))
    field = native_ir_field(network,P._ir_order_sources(network,nothing,1.))
    @test all(P._iv_exact_zero,P.hermite_field_value(field,interval(0.,1.),
        fill(interval(0.),size(network.channels.A,1))))
end
