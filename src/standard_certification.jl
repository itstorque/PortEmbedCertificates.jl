"""
A continuous-time physical waveform enclosure for a retained native IR circuit.
The signed tube includes source/parameter uncertainty and numerical defect.
`residual` separately proves that the measured-block discrepancy stays within
the forcing envelope used by that tube. A failed closure never authorizes
physical queries, even if its conditional state tube has a numerical prefix.
"""
struct CertifiedIRWaveform{N,T,F}
    status::Symbol
    reason::String
    network::N
    sources::Tuple
    reconstruction::HermiteTrace
    tube::T
    nominal_field::F
    residual::NamedTuple
    attempts::Tuple
    error_bounds::Tuple
    tolerances::Union{Nothing,Tuple}
    valid_until::Float64
    options::NamedTuple
    snapshot::String
end

function _ir_waveform_payload(c)
    (c.status,c.reason,c.network.snapshot,c.sources,c.reconstruction,
        c.tube===nothing ? nothing : c.tube.snapshot,
        _tube_digest(c.nominal_field),
        c.residual,c.attempts,c.error_bounds,c.tolerances,c.valid_until,c.options)
end

function _ir_residual_summary(tube,field)
    peak,derivative=0.,0.
    energy=interval(0.)
    for cell in tube.cells
        time=_hermite_time_interval(cell.segment...)
        state=collect(cell.state_whole)
        evaluation=_ir_incident_evaluation(field,time,state)
        a=evaluation.value
        value=norm_upper(reshape(a,:,1))
        peak=max(peak,value)
        width=_hermite_interval(cell.segment[2]-cell.segment[1])
        energy+=width*interval(value)^2
        derivative=max(derivative,norm_upper(evaluation.jacobian_w))
    end
    _finite_interval(energy) && isguaranteed(energy) ||
        throw(VerificationError("incident-wave energy enclosure overflowed"))
    (;incident_peak=peak,incident_energy=sup(sqrt(energy)),
        incident_w_lipschitz=derivative)
end

function _ir_initialization_route(network,sources,nominal_field)
    active=collect(network.channels.active_coordinates)
    all(_iv_exact_zero,network.channels.Dzw[active,:]) &&
        return :globally_affine_instantaneous_residual_loop
    all(_waveform_continuous,sources) ||
        throw(VerificationError("nonlinear instantaneous residual feedback requires continuous sources and a verified quiescent initial wave"))
    initial=fill(interval(0.),size(network.channels.A,1))
    family=native_ir_field(network,sources;domain=nominal_field.domain)
    a0=ir_incident(family,interval(0.),initial)
    all(_iv_exact_zero,a0) ||
        throw(VerificationError("zero residual history does not determine an unambiguous nonlinear initial wave; quiescent initialization was not proved"))
    :quiescent_continuous_branch
end

function _ir_nominal_incident_bound(network,h,sources,domain)
    field=native_ir_field(network,sources;physical=true,domain)
    peak,energy=0.,interval(0.)
    for cell in 1:length(h.times)-1
        a,b=_hermite_cell(h,cell)
        T=_hermite_time_interval(a,b)
        value=norm_upper(reshape(ir_incident(field,T,
            _hermite_range(h,cell,a,b,false)),:,1))
        peak=max(peak,value)
        energy+=_hermite_interval(b-a)*interval(value)^2
    end
    peak,sup(sqrt(energy))
end

function _ir_component_error(field,nominal_field,h,cell,component)
    c=field.network.channels
    T=_hermite_time_interval(cell.segment...)
    exact_sources=all(source->_waveform_exact_nominal(source,cell.segment[1])!==nothing,
        nominal_field.sources)
    if exact_sources && all(_iv_exact_zero,c.Dyn[component:component,:])
        C=reshape(c.Cy[component,:],1,:)
        D=reshape(c.Dyu[component,:],1,:)
        C0=interval.(mid.(C))
        D0=interval.(mid.(D))
        H=collect(cell.reconstruction)
        U=[waveform_nominal_enclosure(source,T) for source in nominal_field.sources]
        difference=[_waveform_difference(source,T) for source in field.sources]
        error=C*collect(cell.error_whole)+D*difference+
            reshape(c.Dyw[component,:],1,:)*collect(field.disturbance)+
            (C-C0)*H+(D-D0)*U
        magnitude=sup(abs(only(C0*H+D0*U)))
        isfinite(magnitude) || throw(VerificationError("nominal output range overflowed"))
        rounding=iszero(magnitude) ? 0. : eps(magnitude)
        return sup(abs(only(error)+interval(-rounding,rounding)))
    end
    physical=ir_observables(field,T,collect(cell.state_whole))[component]
    center=ir_observables(nominal_field,T,collect(cell.reconstruction))[component]
    sup(abs(physical-center))
end

function _ir_error_bounds(tube,nominal_field,outputs)
    Tuple(maximum(_ir_component_error(tube.field,nominal_field,
        tube.trace,cell,i) for cell in tube.cells) for i in 1:outputs)
end

function _certify_ir_reconstruction(network,h,sources;
        tolerances=nothing,subdivisions=1,max_subdivisions=16,
        max_residual_iterations=6,tube_options=(;),domain=nothing,
        incident_wave_limit=nothing)
    iszero(first(h.times)) ||
        throw(ArgumentError("zero-history physical certification must start at time zero; nonzero-start histories need separate evidence"))
    _require_native_ir_network(network)
    scattering=_replay_scattering(network.scattering)
    scattering.status===:bounded ||
        throw(VerificationError("measured-block residual evidence is not bounded"))
    owned=Tuple(deepcopy(s) for s in sources)
    all(s->_waveform_assurance(s)===:audited,owned) ||
        throw(VerificationError("physical circuit certification requires owned source-family evidence, not opaque callbacks"))
    all(_waveform_zero_history,owned) ||
        throw(VerificationError("nonzero source prehistory requires a separate residual-history certificate"))
    subdivisions isa Integer && !(subdivisions isa Bool) && subdivisions>0 &&
        max_subdivisions isa Integer && max_subdivisions>=subdivisions ||
        throw(ArgumentError("subdivision budgets must be ordered positive integers"))
    max_residual_iterations isa Integer && !(max_residual_iterations isa Bool) &&
        max_residual_iterations>0 ||
        throw(ArgumentError("max_residual_iterations must be positive"))
    tube_options isa NamedTuple &&
        isempty(intersect(keys(tube_options),(:initial_box,:subdivisions))) ||
        throw(ArgumentError("initialization and subdivisions are controlled by the circuit adapter"))
    tube_options=merge((;transport=:history),tube_options)
    ny=length(network.observables)
    tol=tolerances===nothing ? nothing :
        Tuple(_delay_exact_float(v,"output tolerance";nonnegative=true) for v in tolerances)
    tol===nothing || length(tol)==ny || throw(DimensionMismatch("one tolerance per output"))
    limit=incident_wave_limit===nothing ? nothing :
        _delay_exact_float(incident_wave_limit,"incident wave limit";positive=true)
    nominal=native_ir_field(network,owned;physical=false,domain)
    proof_model=nominal.network
    route=_ir_initialization_route(proof_model,owned,nominal)
    ahat,energy=_ir_nominal_incident_bound(proof_model,h,owned,domain)
    eta,gamma=scattering.eta,scattering.gamma21
    W=sup(interval(2.)*(interval(eta)*interval(ahat)+interval(gamma)*interval(energy)))
    isfinite(W) || throw(VerificationError("initial residual envelope overflowed"))
    attempts=NamedTuple[]
    tube=nothing
    residual=(;proved=false,bound=W,required=Inf,incident_peak=Inf,
        incident_energy=Inf,instantaneous_contraction=Inf,initialization=route,
        history=:zero,operating_regime=:external_scattering_family_premise)
    errors=Tuple(fill(Inf,ny))
    status,reason,valid=:inconclusive,"physical residual closure was not attempted",0.
    count=Int(subdivisions)
    for iteration in 1:max_residual_iterations
        field=native_ir_field(proof_model,owned;
            disturbance=ntuple(_->interval(-W,W),network.residual_dimension),domain)
        while true
            tube=validate_reachable_trace(h,field;subdivisions=count,tube_options...)
            push!(attempts,(;iteration,subdivisions=count,residual_bound=W,
                tube_status=tube.status,reason=tube.reason))
            tube.status===:trusted && break
            count>=max_subdivisions && break
            count=min(max_subdivisions,2count)
        end
        if tube.status!==:trusted
            reason="conditional state-tube proof failed: "*tube.reason
            break
        end
        tube.assurance===:audited ||
            throw(VerificationError("physical circuit tube retains unverified field/source assumptions"))
        summary=_ir_residual_summary(tube,tube.field)
        required=sup(interval(eta)*interval(summary.incident_peak)+
            interval(gamma)*interval(summary.incident_energy))
        contraction=sup(interval(eta)*interval(summary.incident_w_lipschitz))
        isfinite(required) && isfinite(contraction) ||
            throw(VerificationError("physical residual budget overflowed"))
        passed=(required<W || (required==W==0.)) && contraction<1
        regime=limit===nothing ? :external_scattering_family_premise :
            summary.incident_peak<=limit ? :proved_incident_limit : :incident_limit_exceeded
        residual=(;proved=passed,bound=W,required,
            summary.incident_peak,summary.incident_energy,
            instantaneous_contraction=contraction,initialization=route,
            history=:zero,operating_regime=regime,incident_wave_limit=limit,
            eta,gamma21=gamma)
        if passed
            errors=_ir_error_bounds(tube,nominal,ny)
            meets=tol===nothing || all(errors[i]<=tol[i] for i in 1:ny)
            if meets && regime!==:incident_limit_exceeded
                status,reason,valid=:trusted,
                    "signed continuous-time native-IR tube with verified measured-block residual closure",Float64(last(h.times))
            else
                reason=regime===:incident_limit_exceeded ?
                    "proved incident wave exceeds the declared operating limit" :
                    "requested output accuracy is not certified"
                if count<max_subdivisions
                    count=min(max_subdivisions,2count)
                    continue
                end
            end
            break
        elseif contraction>=1
            reason="instantaneous measured-block feedback contraction was not proved"
            if count<max_subdivisions
                count=min(max_subdivisions,2count)
                continue
            end
            break
        end
        reason="measured-block residual peak supersolution was not proved"
        W=sup(interval(1.25)*interval(required)+interval(eps(max(required,1e-12))))
    end
    options=(;tolerances=tol,subdivisions=Int(subdivisions),
        max_subdivisions=Int(max_subdivisions),
        max_residual_iterations=Int(max_residual_iterations),
        tube_options,domain=domain===nothing ? nothing : Tuple(domain),
        incident_wave_limit=limit)
    args=(status,reason,network,owned,h,tube,nominal,residual,Tuple(attempts),
        errors,tol,valid,options)
    provisional=CertifiedIRWaveform(args...,"")
    certificate=CertifiedIRWaveform(args...,_tube_digest(_ir_waveform_payload(provisional)))
    _require_native_ir_network(network)
    certificate
end

function _ir_infer_source(source,horizon)
    throw(VerificationError("native source waveform $(typeof(source)) has no audited automatic conversion; supply owned waveform evidence explicitly"))
end

function _ir_order_sources(network,sources,horizon)
    horizon=_delay_exact_float(horizon,"source inference horizon";positive=true)
    constant(value)=ScalarWaveform([0.,horizon],[value,value])
    if sources===nothing || sources isa AbstractDict
        supplied=Dict{String,Any}()
        if sources!==nothing
            for (name,source) in sources
                key=_network_token(String(name),"source name")
                haskey(supplied,key) && throw(ArgumentError("duplicate normalized source $key"))
                key in network.source_names || throw(ArgumentError("unknown source $key"))
                supplied[key]=source
            end
        end
        return Tuple(begin
            element=only(e for e in network.compiled.netlist.elements if e.name==name)
            source=haskey(supplied,name) ? supplied[name] :
                element.waveform===nothing ? element.dc :
                _ir_infer_source(element.waveform,horizon)
            source isa Real ? constant(_delay_exact_float(source,"source amplitude")) : source
        end for name in network.source_names)
    end
    length(sources)==length(network.source_names) ||
        throw(DimensionMismatch("one source per independent native drive is required"))
    Tuple(source isa Real ? constant(_delay_exact_float(source,"source amplitude")) : source
        for source in sources)
end

function _ir_owned_sources(sources)
    all(s->_waveform_assurance(s)===:audited,sources) ||
        throw(VerificationError("physical circuit certification needs owned waveform definitions, not opaque callbacks"))
    all(_waveform_zero_history,sources) ||
        throw(VerificationError("nonzero source prehistory requires explicit residual-history evidence"))
    sources
end

"""
    certify_ir_transient(network, times; sources, solver_options=(;), kwargs...)

Run CircuitDynamics once and certify its retained reconstruction for all declared
circuit/source parameters and measured-block residuals. The default computes a
bound without inventing an accuracy target; optional componentwise tolerances
are enforced over complete cells. Source/initial history is explicitly zero.
"""
function certify_ir_transient(network::CircuitIRNetwork,times;
        sources=nothing,waveforms=nothing,solver_options=(;),kwargs...)
    !isempty(times) && iszero(first(times)) ||
        throw(ArgumentError("zero-history physical certification requires a nonempty time grid starting at zero"))
    sources===nothing || waveforms===nothing ||
        throw(ArgumentError("supply sources or waveforms, not both"))
    ordered=_ir_owned_sources(_ir_order_sources(network,
        sources===nothing ? waveforms : sources,Float64(last(times))))
    simulation=circuitdynamics_ir_transient(network,times;sources=ordered,solver_options)
    certificate=_certify_ir_reconstruction(network,simulation.reconstruction,ordered;kwargs...)
    (;network,simulation,certificate)
end

function certify_ir_transient(circuit,times;blocks,outputs,sources=nothing,
        waveforms=nothing,hardware_regime=nothing,
        provenance="native circuit with retained measured-block evidence",
        solver_options=(;),builder_options=(;),kwargs...)
    regime=hardware_regime===nothing ? (
        lti_power="conditional on the supplied causal LTI scattering family; no independent compression or heating proof",
        bias="operating applicability remains part of the supplied scattering-family premise",
        temperature="operating applicability remains part of the supplied scattering-family premise") :
        hardware_regime
    network=circuitdynamics_ir_network(circuit;blocks,outputs,hardware_regime=regime,
        provenance,builder_options...)
    certify_ir_transient(network,times;sources,waveforms,solver_options,kwargs...)
end

"""
    certify_ir_reconstruction(network, reconstruction; sources, kwargs...)

Certify a retained `HermiteTrace` without rerunning the production solve.
The continuous-defect proof is valid for any candidate reconstruction; this
interface does not authenticate the provenance of an arbitrary caller curve.
"""
function certify_ir_reconstruction(network::CircuitIRNetwork,h::HermiteTrace;
        sources=nothing,waveforms=nothing,kwargs...)
    sources===nothing || waveforms===nothing ||
        throw(ArgumentError("supply sources or waveforms, not both"))
    ordered=_ir_owned_sources(_ir_order_sources(network,
        sources===nothing ? waveforms : sources,Float64(last(h.times))))
    _certify_ir_reconstruction(network,h,ordered;kwargs...)
end

function _require_ir_waveform(c::CertifiedIRWaveform)
    c.status===:trusted ||
        throw(UntrustedTimeError("physical circuit certificate is not trusted: "*c.reason))
    _require_native_ir_network(c.network)
    _tube_digest(_ir_waveform_payload(c))==c.snapshot ||
        throw(VerificationError("physical circuit certificate metadata changed"))
    _tube_query_guard(c.tube)
    nothing
end

function _ir_output_interval_unchecked(c,query)
    l,r=_tube_query_bounds_unchecked(c.tube,query)
    X=_tube_state_enclosure(c.tube,l,r)
    ir_observables(c.tube.field,_hermite_time_interval(l,r),X)
end

function output_interval(c::CertifiedIRWaveform,query)
    _require_ir_waveform(c)
    _ir_output_interval_unchecked(c,query)
end

"""
    waveform_bounds(certificate, time)

Retain the native nominal reconstruction separately from physical lower/upper
bounds and signed error intervals. No symmetric or time-uniform geometry is
imposed on the physical output family.
"""
function _ir_waveform_bounds_unchecked(c,time)
    physical=_ir_output_interval_unchecked(c,time)
    center=mid.(ir_observables(c.nominal_field,interval(Float64(time)),
        hermite_value(c.reconstruction,time)))
    exact_sources=map(source->_waveform_exact_nominal(source,time),c.nominal_field.sources)
    if all(value->value!==nothing,exact_sources)
        Q=Rational{BigInt}
        t=Q(time)
        h=c.reconstruction
        cell=min(findlast(k->Q(k)<=t,h.times),length(h.times)-1)
        H=[only(_hermite_power_coefficients(h,cell,row;subinterval=(t,t)))
            for row in 1:h.dimension]
        channels=c.nominal_field.network.channels
        for component in eachindex(center)
            all(_iv_exact_zero,channels.Dyn[component:component,:]) || continue
            value=sum((Q(mid(channels.Cy[component,j]))*H[j] for j in eachindex(H));
                init=zero(Q))
            value+=sum((Q(mid(channels.Dyu[component,j]))*exact_sources[j]
                for j in eachindex(exact_sources));init=zero(Q))
            center[component]=Float64(value)
        end
    end
    (;time,nominal=center,lower=inf.(physical),upper=sup.(physical),
        error=physical-interval.(center),interval=physical,
        labels=[o.label for o in c.network.observables],
        units=c.network.linear.embedding.output_units[1:length(center)])
end

function waveform_bounds(c::CertifiedIRWaveform,time::Real)
    _require_ir_waveform(c)
    _ir_waveform_bounds_unchecked(c,time)
end

"""
    waveform_bounds(certificate, times::AbstractVector)

Evaluate several physical times under one checked scope. The model, numerical
trace and proof witnesses are checked before and after the batch; intermediate
data are not cached by mutable input identity. Use `output_interval(c,(a,b))`
for a whole-time window rather than a list of point queries.
"""
function waveform_bounds(c::CertifiedIRWaveform,times::AbstractVector{<:Real})
    isempty(times) && throw(ArgumentError("waveform query batch must not be empty"))
    _require_ir_waveform(c)
    owned=Tuple(times)
    result=[_ir_waveform_bounds_unchecked(c,time) for time in owned]
    _require_ir_waveform(c)
    result
end

function output_ball(c::CertifiedIRWaveform,time::Real)
    b=waveform_bounds(c,time)
    VectorOutputBall(b.nominal,[sup(abs(e)) for e in b.error],b.labels,b.units)
end

function verify_certificate(c::CertifiedIRWaveform)
    try
        _require_ir_waveform(c)
        verify_certificate(c.network) || return false
        fresh=_certify_ir_reconstruction(c.network,c.reconstruction,c.sources;c.options...)
        fresh.status===:trusted && fresh.snapshot==c.snapshot
    catch error
        error isa Union{VerificationError,UntrustedTimeError,ArgumentError,DimensionMismatch,
            BoundsError,DomainError} || rethrow()
        false
    end
end

struct NativeIRObservable{F} <: AbstractTubeObservable
    field::F
    component::Int
    continuous::Bool
    linear_state::Bool
    state_only::Bool
end
NativeIRObservable(field,component,continuous,linear_state)=
    NativeIRObservable(field,component,continuous,linear_state,linear_state)
tube_observable_assurance(::NativeIRObservable)=:audited
tube_observable_continuity(o::NativeIRObservable)=o.continuous
tube_observe(o::NativeIRObservable,T,X)=[ir_observables(o.field,T,X)[o.component]]
function tube_observe_rate(o::NativeIRObservable,T,X,F)
    o.state_only || return nothing
    J=o.linear_state ? o.field.network.channels.Cy :
        _ir_observable_state_jacobian(o.field,T,X)
    reshape(J[o.component,:],1,:)*F
end

function _ir_observable(c::CertifiedIRWaveform,component)
    _require_ir_waveform(c)
    1<=component<=length(c.network.observables) || throw(BoundsError(c.network.observables,component))
    m=c.network.channels
    active=collect(m.active_coordinates)
    no_n=all(_iv_exact_zero,m.Dyn[component:component,:])
    no_w=all(_iv_exact_zero,m.Dyw[component:component,:]) &&
        (no_n || all(_iv_exact_zero,m.Dzw[active,:]))
    no_u=all(_iv_exact_zero,m.Dyu[component:component,:]) &&
        (no_n || all(_iv_exact_zero,m.Dzu[active,:]))
    continuous=no_w && (no_u || all(_waveform_continuous,c.sources))
    NativeIRObservable(c.tube.field,Int(component),continuous,
        no_w && no_u && no_n,no_w && no_u)
end

"""A threshold/peak result retaining the physical measured-block closure."""
struct IRFeatureCertificate{C,F}
    status::Symbol
    reason::String
    waveform::C
    feature::F
    snapshot::String
end

function _ir_feature(c,result)
    args=(result.status,result.reason,c,result)
    IRFeatureCertificate(args...,_tube_digest((result.status,result.reason,c.snapshot,result.snapshot)))
end
function certify_crossing(c::CertifiedIRWaveform;output=1,kwargs...)
    _ir_feature(c,certify_crossing(c.tube,_ir_observable(c,output);kwargs...))
end
function certify_peak(c::CertifiedIRWaveform;output=1,kwargs...)
    _ir_feature(c,certify_peak(c.tube,_ir_observable(c,output);kwargs...))
end
function verify_certificate(c::IRFeatureCertificate)
    _tube_digest((c.status,c.reason,c.waveform.snapshot,c.feature.snapshot))==c.snapshot &&
        verify_certificate(c.waveform) && verify_certificate(c.feature)
end
