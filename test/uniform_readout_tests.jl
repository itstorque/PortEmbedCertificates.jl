using Test,CircuitDynamics,PortEmbedCertificates,IntervalArithmetic
include(joinpath(@__DIR__,"../examples/standard_certification.jl"))

@testset "uniform accuracy includes nominal output representation" begin
    scattering=nonlinear_measured_rlc(;samples=257)
    fixture=first(standard_circuit_fixtures(scattering))
    base=fixture.family.assembly
    elements=vcat(base.base.elements,parse_netlist("""
        Vaux aux 0 DC 1
        Raux aux tap 2
        Rtap tap 0 1
        """).elements)
    assembly=ModelAssembly(ModelRegistry(),Netlist(elements);instances=base.instances)
    family=CircuitModelFamily(assembly;parameter_bounds=fixture.family.parameter_bounds)
    network=circuitdynamics_ir_network(family;blocks=fixture.blocks,
        outputs=[CircuitVoltage("tap")],hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        provenance="exact 1/3 readout counterexample",allow_unstable_blocks=true)
    result=certify_ir_transient(network,[0.,.5,1.];max_subdivisions=8)
    c=result.certificate
    @test c.status===:trusted
    @test c.error_bounds[1]>0.
    legacy_error=maximum(begin
        row=c.tube.field.network.channels
        error=reshape(row.Cy[1,:],1,:)*collect(cell.error_whole)+
            reshape(row.Dyw[1,:],1,:)*collect(c.tube.field.disturbance)
        sup(abs(only(error)))
    end for cell in c.tube.cells)
    @test legacy_error<1e-20
    b=waveform_bounds(c,.5)
    exact=big(1)//big(3)
    @test inf(only(b.interval))<=exact<=sup(only(b.interval))
    @test abs(exact-Rational{BigInt}(only(b.nominal)))>0
    failed=certify_ir_reconstruction(network,result.simulation.reconstruction;
        tolerances=[1e-20],max_subdivisions=8)
    @test failed.status!==:trusted
    @test occursin("accuracy",failed.reason)
    @test_throws PortEmbedCertificates.UntrustedTimeError waveform_bounds(failed,.5)
end
