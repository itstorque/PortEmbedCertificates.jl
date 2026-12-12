struct _NativeIRConductance{I,K,P,B} <: PortEmbedCertificates.AuditedConductanceLaw
    ir::I
    kernel::K
    parameters::P
    parameter_bounds::B
    voltage_domain::Union{Nothing,Tuple{Float64,Float64}}
    provenance::String
end

function _constitutive_enclosure(value)
    p = PortEmbedCertificates
    value isa p.Interval && p._finite_interval(value) &&
        p.isguaranteed(value) && p.decoration(value)==p.com ||
        throw(p.VerificationError("native constitutive IR did not produce a finite guaranteed whole-domain enclosure"))
    value
end

_constitutive_lift(value) = _constitutive_enclosure(
    PortEmbedCertificates._nl_guaranteed_real(value,"native constitutive IR operand"))

function _constitutive_parameter_bounds(parameters,bounds)
    p = PortEmbedCertificates
    bounds isa NamedTuple && all(name -> name in keys(parameters),keys(bounds)) ||
        throw(ArgumentError("parameter_bounds must be a named tuple of declared parameter names"))
    NamedTuple{keys(parameters)}(map(keys(parameters)) do name
        nominal = getproperty(parameters,name)
        endpoints = get(bounds,name,(nominal,nominal))
        endpoints isa Tuple && length(endpoints)==2 ||
            throw(ArgumentError("parameter bound $name needs two endpoints"))
        lo,hi = (p._delay_exact_float(x,"IR parameter $name bound") for x in endpoints)
        lo<=nominal<=hi ||
            throw(ArgumentError("IR parameter $name must belong to its physical interval"))
        (lo,hi)
    end)
end

function PortEmbedCertificates.circuitdynamics_conductance(
        device::CircuitDynamics.TerminalDevice;parameter_bounds=(;),
        voltage_domain=nothing,provenance="exact declared native constitutive IR")
    p = PortEmbedCertificates
    ir = CircuitDynamics.constitutive_conductance_ir(device)
    CircuitDynamics.constitutive_ir_data(ir).version===1 ||
        throw(p.VerificationError("unsupported native constitutive IR semantic version"))
    length(device.terminals)==2 && isempty(device.states) &&
        isempty(device.storage) && isempty(device.charge_range) &&
        device.jacobian===nothing && device.limiter===nothing &&
        device.stored_energy===nothing ||
        throw(p.VerificationError("generic native admission requires a canonical charge-free two-terminal IR conductance"))
    parameters = device.parameters
    parameters isa NamedTuple ||
        throw(p.VerificationError("native IR parameters must be an immutable named tuple"))
    owned_parameters = map(value -> p._delay_exact_float(value,"native IR parameter"),
        parameters)
    bounds = _constitutive_parameter_bounds(owned_parameters,parameter_bounds)
    domain = voltage_domain===nothing ? nothing : p._conductance_domain(voltage_domain)
    law = _NativeIRConductance(ir,device.kernel,owned_parameters,bounds,domain,
        p._delay_provenance(provenance,"native IR provenance"))
    if domain!==nothing
        p._conductance_value(law,p.interval(domain...))
        p._conductance_slope(law,p.interval(domain...))
        p._conductance_mismatch(law,p.interval(domain...))
    end
    law
end

function PortEmbedCertificates.NonlinearConductanceBinding(name,
        device::CircuitDynamics.TerminalDevice;terminals,kwargs...)
    PortEmbedCertificates.NonlinearConductanceBinding(name,
        PortEmbedCertificates.circuitdynamics_conductance(device;kwargs...);terminals)
end

function PortEmbedCertificates.circuitdynamics_nonlinear_network(
        assembly::CircuitDynamics.ModelAssembly;nonlinearities=nothing,kwargs...)
    p = PortEmbedCertificates
    nonlinearities===nothing ||
        throw(ArgumentError("assembly conductances are extracted automatically; do not supply a second nonlinearities list"))
    assembly.base isa CircuitDynamics.Netlist && isempty(assembly.linear_blocks) ||
        throw(p.VerificationError("IR extraction requires a primitive base netlist and no unbound frequency-domain blocks"))
    bindings = map(assembly.instances) do instance
        instance.implementation isa CircuitDynamics.TerminalDevice ||
            throw(p.VerificationError("assembly instances must be supported native closed-IR conductances; supply measured blocks through ScatteringBlockBindings"))
        p.NonlinearConductanceBinding(instance.name,instance.implementation;
            terminals=instance.terminals)
    end
    p.circuitdynamics_nonlinear_network(assembly.base;nonlinearities=bindings,kwargs...)
end

_admitted_conductance_law(::_NativeIRConductance) = true
_conductance_native_energy(::_NativeIRConductance) = :unverified
_conductance_native_law(law::_NativeIRConductance) = (law.kernel,law.parameters)

function _constitutive_parameters(law::_NativeIRConductance,physical)
    physical ? map(bounds -> PortEmbedCertificates.interval(bounds...),law.parameter_bounds) :
        law.parameters
end

function PortEmbedCertificates._conductance_value(law::_NativeIRConductance,v)
    if v isa PortEmbedCertificates.Interval
        q,f = CircuitDynamics.evaluate_constitutive(law.ir,(v,),law.parameters;
            lift=_constitutive_lift,check=_constitutive_enclosure)
        _constitutive_enclosure(only(q))
        return _constitutive_enclosure(only(f))
    end
    q,f = CircuitDynamics.evaluate_constitutive(law.ir,(v,),law.parameters)
    all(isfinite,q) && all(isfinite,f) ||
        throw(PortEmbedCertificates.VerificationError("native constitutive IR value overflowed"))
    only(f)
end

function PortEmbedCertificates._conductance_slope(law::_NativeIRConductance,v;
        physical=true)
    q,f,dq,df = CircuitDynamics.constitutive_jacobian(law.ir,
        (_constitutive_lift(v),),_constitutive_parameters(law,physical);
        lift=_constitutive_lift,check=_constitutive_enclosure)
    foreach(_constitutive_enclosure,q)
    foreach(_constitutive_enclosure,f)
    foreach(_constitutive_enclosure,dq)
    _constitutive_enclosure(only(df))
end

function PortEmbedCertificates._conductance_mismatch(law::_NativeIRConductance,v)
    p = PortEmbedCertificates
    all(bounds==(value,value) for (bounds,value) in
        zip(law.parameter_bounds,law.parameters)) && return p.interval(0.)
    parameters = _constitutive_parameters(law,true)
    dq,df = CircuitDynamics.constitutive_parameter_jacobian(law.ir,
        (_constitutive_lift(v),),parameters;lift=_constitutive_lift,
        check=_constitutive_enclosure)
    foreach(_constitutive_enclosure,dq)
    foreach(_constitutive_enclosure,df)
    mismatch = p.interval(0.)
    for (j,(bounds,nominal)) in enumerate(zip(law.parameter_bounds,law.parameters))
        mismatch += df[1,j]*(p.interval(bounds...)-p.interval(nominal))
    end
    _constitutive_enclosure(mismatch)
end

PortEmbedCertificates._nonlinear_sector_law(law::_NativeIRConductance) = law
PortEmbedCertificates._nl_computed_scalar_law(::_NativeIRConductance) = true
PortEmbedCertificates._nl_law_data(law::_NativeIRConductance) =
    (:native_constitutive_ir,CircuitDynamics.constitutive_ir_data(law.ir),
        law.parameters,law.parameter_bounds,law.voltage_domain,law.provenance)
PortEmbedCertificates._nl_derivative(law::_NativeIRConductance,v) =
    PortEmbedCertificates._conductance_slope(law,v)
PortEmbedCertificates._conductance_evidence(law::_NativeIRConductance) = (
    representation=:native_closed_constitutive_ir,
    parameters=all(bounds==(value,value) for (bounds,value) in
        zip(law.parameter_bounds,law.parameters)) ? :exact_stored_values : :declared_bounds,
    domain=law.voltage_domain===nothing ? :verified_mathematical_tube : :declared_voltage_domain,
    hardware_membership=:external_premise)

function PortEmbedCertificates._conductance_sector_domain(law::_NativeIRConductance,
        nominal,radius)
    p = PortEmbedCertificates
    law.voltage_domain===nothing ? nominal+p.interval(-radius,radius) :
        p.interval(law.voltage_domain...)
end
