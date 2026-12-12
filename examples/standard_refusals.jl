include("standard_certification.jl")

function _standard_refusal(name,operation)
    try
        result=operation()
        hasproperty(result,:certificate) ||
            error("negative scenario $name was unexpectedly admitted")
        certificate=result.certificate
        certificate.status!==:trusted ||
            error("negative scenario $name unexpectedly met its refusal/accuracy condition")
        rejected=false
        try
            output_interval(certificate,0.)
        catch error
            error isa PortEmbedCertificates.UntrustedTimeError || rethrow()
            rejected=true
        end
        rejected || error("failed physical certificate authorized an output query")
        (;scenario=name,status=certificate.status,reason=certificate.reason,
            query_refused=true)
    catch error
        error isa Union{VerificationError,ArgumentError} || rethrow()
        (;scenario=name,status=:refused,reason=sprint(showerror,error),query_refused=true)
    end
end

"""
    run_standard_refusals(; output, samples=4001)

Exercise explicit unsupported-model, history, source, matching and requested
accuracy failures. A refusal is not evidence that the underlying native solve
is inaccurate: it identifies a missing theorem/premise or an unmet user budget.
The noisy case uses deterministic 0.1% scattering-amplitude perturbations.
"""
function run_standard_refusals(;output=joinpath(@__DIR__,"..","docs","src","assets",
        "standard"),samples=4001)
    mkpath(output)
    scattering=nonlinear_measured_rlc(;samples)
    fixture=first(standard_circuit_fixtures(scattering))
    build=(family;blocks=fixture.blocks)->circuitdynamics_ir_network(family;
        blocks,outputs=fixture.outputs,hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        provenance="explicit synthetic refusal demonstration",allow_unstable_blocks=true)
    network=build(fixture.family)
    rows=NamedTuple[]
    add(name,f)=push!(rows,_standard_refusal(name,f))
    times=collect(range(0.,.5;length=17))
    add("nonzero_start",()->certify_ir_transient(network,[1.,2.];sources=fixture.sources))
    add("opaque_source",()->certify_ir_transient(network,times;sources=[t->.1t]))
    add("nonzero_history",()->certify_ir_transient(network,times;
        sources=[UncertainPWL([0.,1.],[0.,0.];prehistory=1.)]))
    nonlinear_cap=constitutive_device("nonlinear_capacitor",("p","n"),
        (y,p)->begin
            v=y[1]-y[2]
            q=p.C*(v+p.beta*v^3)
            ((q,-q),(p.g*v,-p.g*v))
        end;parameters=(;C=.25,beta=.5,g=.03125))
    nonlinear_assembly=ModelAssembly(ModelRegistry(),fixture.family.assembly.base;
        instances=[device_instance(nonlinear_cap,"xload";terminals=["output","0"],
            reservoir="synthetic-nonlinear-storage")])
    add("nonlinear_charge_storage",()->build(nonlinear_assembly))
    algebraic=constitutive_device("algebraic_quintic",("p","n"),
        (y,p)->begin
            v=y[1]-y[2]
            i=p.g*v+p.c*v^5
            ((zero(v),zero(v)),(i,-i))
        end;parameters=(;g=.03125,c=.25))
    algebraic_assembly=ModelAssembly(ModelRegistry(),fixture.family.assembly.base;
        instances=[device_instance(algebraic,"xload";terminals=["output","0"],
            reservoir="synthetic-algebraic-load")])
    add("instantaneous_nonlinear_loop",()->build(algebraic_assembly))
    direct_assembly=ModelAssembly(ModelRegistry(),
        Netlist(filter(e->e.name!="llead",fixture.family.assembly.base.elements));
        instances=fixture.family.assembly.instances)
    direct_family=CircuitModelFamily(direct_assembly;
        parameter_bounds=fixture.family.parameter_bounds)
    direct_blocks=[ScatteringBlockBinding("xmeasured",scattering;
        ports=[("input","0"),("output","0")])]
    add("capacitive_highfrequency_feedback",()->certify_ir_transient(
        build(direct_family;blocks=direct_blocks),times;sources=[0.],
        max_subdivisions=1))
    sine_elements=map(fixture.family.assembly.base.elements) do e
        e.name=="vdrive" ? NetlistElement(e.name,:V,e.positive,e.negative;
            waveform=SinusoidalSource(.75,1.)) : e
    end
    sine=ModelAssembly(ModelRegistry(),Netlist(sine_elements);
        instances=fixture.family.assembly.instances)
    add("unsupported_native_sine_evidence",()->certify_ir_transient(build(sine),times))
    options=(;sources=fixture.sources,solver_options=fixture.solver_options,
        tolerances=[1e-8,1e-8],max_subdivisions=1)
    add("accuracy_budget_below_evidence",()->certify_ir_transient(network,times;options...))
    noisy=nonlinear_measured_rlc(;samples,noise=1e-3)
    noisy_fixture=first(standard_circuit_fixtures(noisy))
    noisy_network=build(noisy_fixture.family;blocks=noisy_fixture.blocks)
    add("realistic_noise_tight_accuracy",()->certify_ir_transient(noisy_network,times;
        sources=noisy_fixture.sources,solver_options=noisy_fixture.solver_options,
        tolerances=[1e-5,1e-5],max_subdivisions=1))
    flux=only(filter(f->f.name=="nonlinear_flux_inductor",
        standard_circuit_fixtures(scattering)))
    wire=only(flux.family.assembly.instances)
    device=wire.implementation
    near=TerminalDevice(device.name,device.terminals,device.kernel;
        states=device.states,parameters=merge(device.parameters,(;Is=.75,fluxscale=.375)),
        energy=device.energy)
    near_assembly=ModelAssembly(ModelRegistry(),flux.family.assembly.base;
        instances=[device_instance(near,wire.name;terminals=wire.terminals,
            reservoir=wire.reservoir)])
    near_family=CircuitModelFamily(near_assembly;
        parameter_bounds=(;xwire=(;Is=(.75,.78125))))
    add("near_saturation_flux_closure",()->certify_ir_transient(near_family,flux.times;
        blocks=flux.blocks,outputs=flux.outputs,sources=flux.sources,
        hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        builder_options=(;allow_unstable_blocks=true),solver_options=flux.solver_options,
        max_subdivisions=1,max_residual_iterations=3))
    hot=only(filter(f->f.name=="electrothermal_hotspot",
        standard_circuit_fixtures(scattering)))
    add("long_hotspot_horizon",()->certify_ir_transient(hot.family,
        collect(range(0.,6.;length=97));blocks=hot.blocks,outputs=hot.outputs,
        sources=hot.sources,hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
        builder_options=(;allow_unstable_blocks=true),solver_options=hot.solver_options,
        max_subdivisions=8))
    _standard_csv(joinpath(output,"refusals.csv"),rows)
    foreach(println,rows)
    rows
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS) in (0,2) || throw(ArgumentError("usage: standard_refusals.jl [--out path]"))
    isempty(ARGS) || first(ARGS)=="--out" || throw(ArgumentError("expected --out"))
    run_standard_refusals(;output=isempty(ARGS) ?
        joinpath(@__DIR__,"..","docs","src","assets","standard") : ARGS[2])
end
