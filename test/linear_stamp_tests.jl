using Test
using LinearAlgebra
using IntervalArithmetic
using PortEmbedCertificates
using CircuitDynamics

const StampPEC = PortEmbedCertificates
const StampCD = CircuitDynamics
if !isdefined(StampPEC, :LinearStampComponent)
    Base.include(StampPEC, joinpath(@__DIR__, "..", "src", "linear_components.jl"))
end
const StampExt = Base.get_extension(StampPEC, :PortEmbedCertificatesCircuitDynamicsExt)
if !isdefined(StampExt, :_verified_environment_stamps)
    Base.include(StampExt, joinpath(@__DIR__, "..", "ext", "linear_stamps.jl"))
end
const StampComponent = StampPEC.LinearStampComponent
const StampBinding = StampPEC.LinearComponentBinding
const StampQ = Rational{BigInt}

function stamp_test_compile(net, bindings=StampBinding[])
    instances = [StampExt._linear_component_instance(binding) for binding in bindings]
    return StampCD.compile_nonlinear(StampCD.ModelAssembly(
        StampCD.ModelRegistry(), net; instances))
end
stamp_test_export(env, net, bindings=StampBinding[]) =
    StampExt._verified_environment_stamps(env, net, bindings)
stamp_test_contains(interval, rational) =
    StampQ(inf(interval)) <= rational <= StampQ(sup(interval))
stamp_test_index(env, name) = something(findfirst(==(name), env.unknown_names))

@testset "immutable homogeneous linear components" begin
    laplacian = [1.0 -1.0; -1.0 1.0]
    e, k = copy(laplacian), 2laplacian
    terminals = ["P", "N"]
    component = StampComponent("RC", e, k; terminals, provenance="authored SI law")
    nodes = ["OUT", "gnd"]
    binding = StampBinding("load", component; terminals=nodes)
    @test component.name == "rc"
    @test component.terminals == ("p", "n")
    @test binding.name == "load"
    @test binding.terminals == ("out", "0")
    e[1] = k[1] = 77.0
    terminals[1] = "changed"
    nodes[1] = "changed"
    component.E[1] = component.K[1] = 88.0
    @test component.E == laplacian
    @test component.K == 2laplacian
    @test component.terminals == ("p", "n")
    @test binding.terminals == ("out", "0")
    @test getfield(component, :_E) isa Tuple
    @test_throws MethodError StampComponent("fake", identity, identity;
        terminals=["p", "n"], provenance="arbitrary kernel refused")
    @test_throws MethodError StampBinding("fake", (; E=laplacian, K=laplacian); terminals=["a", "0"])
    @test_throws ArgumentError StampComponent("x", fill(1//3, 2, 2), k;
        terminals=["p", "n"], provenance="not dyadic")
    for bad in (Inf, NaN, true, interval(1.0))
        @test_throws ArgumentError StampComponent("x", fill(bad, 2, 2), k;
            terminals=["p", "n"], provenance="invalid coefficient")
    end
    @test_throws ArgumentError StampComponent("x", zeros(2, 2), [1.0 0.0; -1.0 0.0];
        terminals=["p", "n"], provenance="not gauge invariant")
    big = 2.0^53
    hidden = [big -big 0.0; 1.0 -1.0 0.0; -big big 0.0]
    @test sum(hidden[:, 1]) == 0.0
    @test_throws ArgumentError StampComponent("x", zeros(3, 3), hidden;
        terminals=["a", "b", "c"], provenance="floating conservation is insufficient")
    @test_throws ArgumentError StampComponent("x", zeros(2, 2), laplacian;
        terminals=["P", "p"], provenance="duplicate lowercase names")
    @test_throws ArgumentError StampComponent("x", zeros(2, 2), laplacian;
        terminals=["p"], states=["p"], provenance="duplicate state name")
    @test_throws ArgumentError StampComponent("x", zeros(2, 2), laplacian;
        terminals=["p", "n"], provenance=" ")
    @test_throws ArgumentError StampBinding("", component; terminals=["a", "0"])
    @test_throws ArgumentError StampBinding("load", component; terminals=["a", "#time"])
    @test_throws DimensionMismatch StampBinding("load", component; terminals=["a"])
    @test_throws ArgumentError StampComponent("big", zeros(30, 30), zeros(30, 30);
        terminals=string.("p", 1:30), provenance="bounded native coordinates")
end

@testset "closed exact native arithmetic" begin
    exact = StampExt._ExactStamp
    @test (1.0 / exact(3)).value == StampQ(1, 3)
    @test (exact(3) / 2.0).value == StampQ(3, 2)
    @test (exact(1) + 2.0^-1000).value == 1 + StampQ(2.0^-1000)
    @test sqrt(exact(9//16)).value == 3//4
    @test_throws StampPEC.VerificationError sqrt(exact(2))
    @test_throws StampPEC.VerificationError convert(Float64, exact(1//3))
    @test_throws Exception Float64(exact(1//3))
    @test_throws StampPEC.VerificationError exact((big(1) << 65537)//1)
end

@testset "exact reciprocal and widely separated capacitors" begin
    net = StampCD.parse_netlist("""
    Rthird a 0 3
    Cbig a 0 1
    Ctiny a 0 $(2.0^-1000)
    Csmall a 0 $(2.0^-100)
    """)
    env = stamp_test_compile(net)
    result = stamp_test_export(env, net)
    @test eltype(result.E) == StampQ
    @test eltype(result.K) == Interval{Float64}
    @test result.E[1, 1] == 1 + StampQ(2.0^-1000) + StampQ(2.0^-100)
    @test result.E[1, 1] != StampQ(env.E[1, 1])
    @test stamp_test_contains(result.K[1, 1], StampQ(1, 3))
    @test inf(result.K[1, 1]) < sup(result.K[1, 1])
    @test StampQ(inf(result.K[1, 1])) != StampQ(1, 3)
    @test result.diagnostics.coefficient_semantics === :ideal_stored_component_laws
    @test isempty(env.assembly.groups)
    @test result.diagnostics.numeric_E_enclosed
    @test result.diagnostics.numeric_K_enclosed
end

@testset "rounded native cancellation is diagnostic, not proof" begin
    laplacian = [1.0 -1.0; -1.0 1.0]
    net = StampCD.parse_netlist("R1 a 0 1")
    bindings = [StampBinding("x$index", StampComponent("conductance_$index",
        zeros(2, 2), gain*laplacian; terminals=["p", "n"], provenance="ideal stored gain");
        terminals=["a", "0"]) for (index, gain) in enumerate((2.0^54, 1.0, -2.0^54))]
    env = stamp_test_compile(net, bindings)
    result = stamp_test_export(env, net, bindings)
    @test result.K[1, 1] == interval(2.0)
    @test env.K[1, 1] != 2.0
    @test !result.diagnostics.numeric_K_enclosed
end

@testset "native RLC and every supported controlled source" begin
    net = StampCD.parse_netlist("""
    Vdrive input 0 DC 0
    Iprobe input out DC 0
    Rin input n 3
    L1 n out 0.5
    C1 out 0 0.25
    Rload out 0 5
    Evc ev 0 out 0 2
    Fcc fc 0 Vdrive 3
    Gvc gc 0 out 0 0.125
    Hcc hc 0 Vdrive 4
    Re ev 0 7
    Rf fc 0 7
    Rg gc 0 7
    Rh hc 0 7
    """)
    env = stamp_test_compile(net)
    result = stamp_test_export(env, net)
    idx(name) = stamp_test_index(env, name)
    @test result.E[idx("i:l1"), idx("i:l1")] == -1//2
    @test result.E[idx("v:out"), idx("v:out")] == 1//4
    @test stamp_test_contains(result.K[idx("v:input"), idx("v:input")], StampQ(1, 3))
    for (row, column, value) in (
            ("i:evc", "v:out", -2),
            ("v:ev", "i:evc", 1),
            ("v:fc", "i:vdrive", 3),
            ("v:gc", "v:out", 1//8),
            ("i:hcc", "i:vdrive", -4))
        @test stamp_test_contains(result.K[idx(row), idx(column)], StampQ(value))
    end
    voltage_direction = zeros(StampQ, length(env.unknown_names))
    voltage_direction[idx("i:vdrive")] = 1
    current_direction = zero(voltage_direction)
    current_direction[idx("v:input")] = -1
    current_direction[idx("v:out")] = 1
    @test result.source_stamps["vdrive"] == voltage_direction
    @test result.source_stamps["iprobe"] == current_direction
    @test Set(result.diagnostics.primitive_kinds) == Set((:R, :L, :C, :V, :I, :E, :F, :G, :H))
end

@testset "native coordinates, custom RC and ideal transformer constraint" begin
    laplacian = [1.0 -1.0; -1.0 1.0]
    rc = StampComponent("rc", 0.5laplacian, 0.25laplacian;
        terminals=["p", "n"], provenance="exact shunt R=4 ohm C=0.5 F")
    transformer_k = [0.0 0 0 0 1; 0 0 0 0 -1; 0 0 0 0 -2;
        0 0 0 0 2; 1 -1 -2 2 0]
    transformer = StampComponent("ideal_transformer", zeros(5, 5), transformer_k;
        terminals=["pp", "pn", "sp", "sn"], states=["winding_current"],
        provenance="v_primary=2v_secondary; i_secondary=-2i_primary")
    bindings = [
        StampBinding("load", rc; terminals=["new", "0"]),
        StampBinding("xtransformer", transformer; terminals=["tap", "0", "new", "0"])]
    net = StampCD.parse_netlist("""
    Vdrive drive 0 DC 1
    Rseries drive load 3
    Ltail load tap 0.125
    Ctap tap 0 0.25
    Rground tap 0 7
    """)
    env = stamp_test_compile(net, bindings)
    result = stamp_test_export(env, net, bindings)
    idx(name) = stamp_test_index(env, name)
    primitive = StampCD.compile_netlist(net)
    @test idx("i:vdrive") != length(primitive.nodes) + findfirst(==("vdrive"), primitive.branches)
    @test idx("v:new") <= length(env.nodes)
    @test result.E[idx("v:new"), idx("v:new")] == 1//2
    @test result.E[idx("i:ltail"), idx("i:ltail")] == -1//8
    state = idx("xtransformer.winding_current")
    @test stamp_test_contains(result.K[state, idx("v:tap")], StampQ(1))
    @test stamp_test_contains(result.K[state, idx("v:new")], StampQ(-2))
    @test stamp_test_contains(result.K[idx("v:new"), state], StampQ(-2))
    @test stamp_test_contains(result.K[idx("v:new"), idx("v:new")], StampQ(1, 4))
    @test result.source_stamps["vdrive"][idx("i:vdrive")] == 1
    @test all(iszero, result.source_stamps["vdrive"][[idx("v:new"), state]])
    @test isempty(env.assembly.groups)
    @test all(block -> StampCD.device_linearity(block.instance.implementation) === :linear, env.devices)
    dc = StampCD.solve_dc(env)
    @test dc.state[idx("v:tap")] ≈ 2dc.state[idx("v:new")]
    @test isfinite(dc.state[state])
    badmap = stamp_test_compile(net, bindings)
    badmap.devices[1].cols[1] = 0
    @test_throws StampPEC.VerificationError stamp_test_export(badmap, net, bindings)
    badoperator = stamp_test_compile(net, bindings)
    badoperator.K[1, 1] += 1
    @test_throws StampPEC.VerificationError stamp_test_export(badoperator, net, bindings)
    badgroups = stamp_test_compile(net, bindings)
    push!(badgroups.assembly.groups, :runtime_spoof)
    @test_throws StampPEC.VerificationError stamp_test_export(badgroups, net, bindings)
    @test_throws StampPEC.VerificationError stamp_test_export(env, net,
        [bindings[1], StampBinding("other", transformer; terminals=["tap", "0", "new", "0"])])
end

@testset "custom native CircuitDynamics transient" begin
    laplacian = [1.0 -1.0; -1.0 1.0]
    rc = StampComponent("rc", laplacian, laplacian;
        terminals=["p", "n"], provenance="R=1 ohm, C=1 F")
    bindings = [StampBinding("xload", rc; terminals=["out", "0"])]
    net = StampCD.parse_netlist("Vdrive source 0 DC 0\nRdrive source out 2")
    env = stamp_test_compile(net, bindings)
    stamp_test_export(env, net, bindings)
    times = collect(range(0.0, 1.0; length=21))
    initial = Dict(name => 0.0 for name in env.storage_names)
    result = StampCD.solve_transient(env, times; initial,
        waveforms=Dict("vdrive" => (_ -> 1.0)), reltol=1e-6,
        trtol=1, vntol=1e-9, energy=false)
    @test result.time == times
    @test maximum(abs.(StampCD.node_voltage(result, "out") .-
        ((1 .- exp.(-1.5times)) ./ 3))) < 5e-4
end

@testset "strict primitive and native-instance refusal" begin
    net = StampCD.parse_netlist("R1 a 0 3")
    laplacian = [1.0 -1.0; -1.0 1.0]
    component = StampComponent("r", zeros(2, 2), laplacian;
        terminals=["p", "n"], provenance="linear component")
    binding = StampBinding("xload", component; terminals=["a", "0"])
    spoof = StampCD.TerminalDevice("spoof", ["p", "n"],
        (z, _) -> ([zero(z[1]), zero(z[2])], [z[1]-z[2], z[2]-z[1]]);
        linear=true)
    nonlinear = StampCD.TerminalDevice("nonlinear", ["p", "n"],
        (z, _) -> ([zero(z[1]), zero(z[2])], [(z[1]-z[2])^3, -(z[1]-z[2])^3]);
        linear=false)
    for device in (spoof, nonlinear)
        instance = StampCD.device_instance(device, "xload"; terminals=["a", "0"], reservoir="test")
        env = StampCD.compile_nonlinear(StampCD.ModelAssembly(
            StampCD.ModelRegistry(), net; instances=[instance]))
        @test_throws StampPEC.VerificationError stamp_test_export(env, net, [binding])
        @test_throws StampPEC.VerificationError stamp_test_export(env, net, [instance])
    end
    @test_throws StampPEC.VerificationError stamp_test_export(stamp_test_compile(net), net,
        [(; name="xload", component, terminals=("a", "0"))])
    lines = StampCD.Netlist([
        StampCD.NetlistElement("r1", :R, "a", "0"; value=1),
        StampCD.NetlistElement("t1", :T, "a", "0"; value=50, delay=1e-9,
            control_positive="b", control_negative="0"),
        StampCD.NetlistElement("r2", :R, "b", "0"; value=1)])
    @test_throws StampPEC.VerificationError stamp_test_export(stamp_test_compile(net), lines)
    mutual = StampCD.Netlist([
        StampCD.NetlistElement("l1", :L, "a", "0"; value=1),
        StampCD.NetlistElement("l2", :L, "b", "0"; value=2),
        StampCD.NetlistElement("k1", :K, "0", "0"; value=0.5, coupled=("l1", "l2"))])
    @test_throws StampPEC.VerificationError stamp_test_export(stamp_test_compile(net), mutual)
end
