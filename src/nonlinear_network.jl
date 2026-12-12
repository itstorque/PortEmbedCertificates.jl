"""
An admitted, charge-free, scalar memoryless conductance. Native instances use
owned explicit laws or a closed native constitutive IR. Opaque callbacks are
never authenticated by a digest or sampled derivatives.
"""
abstract type AuditedConductanceLaw end

"""
    circuitdynamics_conductance(device; parameter_bounds=(;),
        voltage_domain=nothing, provenance="exact declared native constitutive IR")

Reuse a closed-IR conductance from CircuitDynamics without supplying another
equation or derivative. Requires the CircuitDynamics constitutive-proof-IR
interface. Opaque Julia kernels, nonlinear charge and internal states refuse.

Parameters are exact stored model values unless `parameter_bounds` supplies
finite enclosing endpoint pairs by parameter name. If `voltage_domain` is
omitted, the proof derives a candidate mathematical domain from the whole-cell
nominal voltage enclosure and requested error tube, then verifies it. Neither
mode infers empirical hardware tolerances or physical model validity.
"""
function circuitdynamics_conductance(device;kwargs...)
    throw(VerificationError("generic conductances require the CircuitDynamics constitutive-proof-IR interface and a native closed-IR conductance"))
end

function _conductance_domain(value)
    length(value)==2 || throw(ArgumentError("voltage_domain needs two endpoints"))
    lo,hi = (_delay_exact_float(x,"voltage domain endpoint") for x in value)
    lo < hi && lo <= 0 <= hi ||
        throw(ArgumentError("voltage_domain must be finite, ordered and contain zero"))
    (lo,hi)
end

function _conductance_parameter(value,bounds,name;positive=false)
    v = _delay_exact_float(value,name;nonnegative=true)
    length(bounds)==2 || throw(ArgumentError("$name bounds need two endpoints"))
    lo,hi = (_delay_exact_float(x,"$name bound";nonnegative=true) for x in bounds)
    lo <= v <= hi && (!positive || lo>0) ||
        throw(ArgumentError("$name nominal must belong to its nonnegative parameter interval"))
    v,(lo,hi)
end

"""
    AuditedCubicConductance(; g1, g3, voltage_domain,
        g1_bounds=(g1,g1), g3_bounds=(g3,g3), provenance)

Declare `i(v)=g1*v+g3*v^3`, in amperes, with nonnegative conductance
coefficients and an explicit whole-voltage validity domain. Parameter bounds
define the conditional physical family; the native nominal uses `g1,g3`.
This model has no charge, internal state, temperature or omitted-physics model.
"""
struct AuditedCubicConductance <: AuditedConductanceLaw
    g1::Float64
    g3::Float64
    g1_bounds::Tuple{Float64,Float64}
    g3_bounds::Tuple{Float64,Float64}
    voltage_domain::Tuple{Float64,Float64}
    provenance::String
    function AuditedCubicConductance(;g1,g3,voltage_domain,
            g1_bounds=(g1,g1),g3_bounds=(g3,g3),provenance)
        a,ab = _conductance_parameter(g1,g1_bounds,"g1")
        b,bb = _conductance_parameter(g3,g3_bounds,"g3")
        new(a,b,ab,bb,_conductance_domain(voltage_domain),
            _delay_provenance(provenance,"conductance provenance"))
    end
end

"""
    AuditedShockleyDiode(; saturation_current, thermal_voltage, voltage_domain,
        saturation_bounds=(saturation_current,saturation_current),
        thermal_bounds=(thermal_voltage,thermal_voltage), provenance)

Declare the **charge-free** Shockley law
`i(v)=saturation_current*expm1(v/thermal_voltage)`. The effective thermal
voltage includes any declared ideality factor. No junction/diffusion charge,
breakdown, series resistance, self-heating or reverse-recovery claim is made.
Such physics must be independently excluded by the conditional validity domain.
"""
struct AuditedShockleyDiode <: AuditedConductanceLaw
    saturation_current::Float64
    thermal_voltage::Float64
    saturation_bounds::Tuple{Float64,Float64}
    thermal_bounds::Tuple{Float64,Float64}
    voltage_domain::Tuple{Float64,Float64}
    provenance::String
    function AuditedShockleyDiode(;saturation_current,thermal_voltage,voltage_domain,
            saturation_bounds=(saturation_current,saturation_current),
            thermal_bounds=(thermal_voltage,thermal_voltage),provenance)
        a,ab = _conductance_parameter(saturation_current,saturation_bounds,
            "saturation_current";positive=true)
        b,bb = _conductance_parameter(thermal_voltage,thermal_bounds,
            "thermal_voltage";positive=true)
        new(a,b,ab,bb,_conductance_domain(voltage_domain),
            _delay_provenance(provenance,"charge-free diode provenance"))
    end
end

_conductance_value(law::AuditedCubicConductance,v) = law.g1*v+law.g3*v^3
_conductance_value(law::AuditedShockleyDiode,v) =
    law.saturation_current*(exp(v/law.thermal_voltage)-1)
_conductance_value(law::AuditedCubicConductance,v::Interval) =
    interval(law.g1)*v+interval(law.g3)*v^3
_conductance_value(law::AuditedShockleyDiode,v::Interval) =
    interval(law.saturation_current)*(exp(v/interval(law.thermal_voltage))-interval(1.))
_conductance_slope(law::AuditedCubicConductance,v;physical=true) =
    (physical ? interval(law.g1_bounds...) : interval(law.g1))+
    interval(3.)*(physical ? interval(law.g3_bounds...) : interval(law.g3))*v^2
_conductance_slope(law::AuditedShockleyDiode,v;physical=true) = begin
    a = physical ? interval(law.saturation_bounds...) : interval(law.saturation_current)
    b = physical ? interval(law.thermal_bounds...) : interval(law.thermal_voltage)
    a/b*exp(v/b)
end
function _conductance_mismatch(law::AuditedCubicConductance,v)
    (interval(law.g1_bounds...)-interval(law.g1))*v+
        (interval(law.g3_bounds...)-interval(law.g3))*v^3
end
function _conductance_mismatch(law::AuditedShockleyDiode,v)
    law.saturation_bounds==(law.saturation_current,law.saturation_current) &&
        law.thermal_bounds==(law.thermal_voltage,law.thermal_voltage) &&
        return interval(0.)
    a,b = interval(law.saturation_bounds...),interval(law.thermal_bounds...)
    (a-interval(law.saturation_current))*(exp(v/b)-interval(1.))+
        interval(law.saturation_current)*(exp(v/b)-exp(v/interval(law.thermal_voltage)))
end

"""
    NonlinearConductanceBinding(name, law; terminals)
    NonlinearConductanceBinding(name, native_ir_device; terminals, kwargs...)

Bind an audited scalar law to exactly two oriented native nodes. Positive
current leaves `terminals[1]` and enters `terminals[2]`. Instance identity,
orientation, law type and nominal/physical parameters are retained in replay.
The native constitutive-proof-IR interface also accepts a canonical
CircuitDynamics conductance directly, forwarding optional model evidence to
`circuitdynamics_conductance` without another constitutive equation.
"""
struct NonlinearConductanceBinding{L<:AuditedConductanceLaw}
    name::String
    law::L
    terminals::Tuple{String,String}
    function NonlinearConductanceBinding(name,law::AuditedConductanceLaw;terminals)
        length(terminals)==2 || throw(ArgumentError("a scalar conductance has two terminals"))
        nodes = (_network_node(terminals[1]),_network_node(terminals[2]))
        nodes[1]!=nodes[2] || throw(ArgumentError("a conductance cannot short its own terminals"))
        new{typeof(law)}(_network_token(name,"nonlinear instance name"),deepcopy(law),nodes)
    end
end

"""
A native semilinear RLC circuit with measured scattering blocks and owned,
audited memoryless conductances. The verified joint reduction must have zero
instantaneous nonlinear-current-to-nonlinear-voltage map (`Dzn=0`).
Construction does not itself issue a waveform certificate.
"""
struct CircuitNonlinearNetwork{C}
    compiled::C
    linear::CircuitLinearNetwork
    nonlinearities::Vector{NonlinearConductanceBinding}
    source_indices::Vector{Int}
    nonlinear_indices::Vector{Int}
    state_map::Matrix{Float64}
    channels::NamedTuple
    observables::Vector{CircuitObservable}
    source_names::Vector{String}
    hardware_regime::NamedTuple{(:lti_power,:bias,:temperature),Tuple{String,String,String}}
    incident_wave_limit::Union{Nothing,Float64}
    provenance::String
    snapshot::String
end

function circuitdynamics_nonlinear_network end
function circuitdynamics_nonlinear_network_transient end
function certify_circuitdynamics_nonlinear_network end

struct NativeSemilinearField <: AbstractHermiteField
    channels::NamedTuple
    laws::Tuple
    sources::Tuple
    domain::Tuple
    network_snapshot::String
end

hermite_field_assurance(::NativeSemilinearField) = :audited
hermite_field_domain(field::NativeSemilinearField) = field.domain
hermite_field_provenance(::NativeSemilinearField) =
    "owned scalar conductance laws and replayed verified native descriptor reduction"
hermite_field_breakpoints(field::NativeSemilinearField) =
    Tuple(sort!(unique!([t for source in field.sources for t in source.knots])))

function _nonlinear_source_range(source,T)
    a,b = Float64(inf(T)),Float64(sup(T))
    values = [_waveform_value(source,a),_waveform_value(source,b)]
    for (j,t) in enumerate(source.knots)
        if a<t<=b
            push!(values,interval(source.left[j]),interval(source.right[j]))
        end
    end
    interval(minimum(inf,values),maximum(sup,values))
end

_nonlinear_source_values(field,T) =
    Interval{Float64}[_nonlinear_source_range(source,T) for source in field.sources]

function _nonlinear_reconstructed(field,T,x)
    c = field.channels
    u = _nonlinear_source_values(field,T)
    z = c.Cz*x+c.Dzu*u
    n = [_conductance_value(law,value) for (law,value) in zip(field.laws,z)]
    (;u,z,n,a=c.Ca*x+c.Dau*u+c.Dan*n,
        y=c.Cy*x+c.Dyu*u+c.Dyn*n)
end

function hermite_field_value(field::NativeSemilinearField,T,x)
    c = field.channels
    values = _nonlinear_reconstructed(field,T,x)
    c.A*x+c.Bu*values.u+c.Bn*values.n
end

function hermite_field_jacobian(field::NativeSemilinearField,T,x)
    c = field.channels
    values = _nonlinear_reconstructed(field,T,x)
    slopes = [_conductance_slope(law,z;physical=false)
        for (law,z) in zip(field.laws,values.z)]
    c.A+c.Bn*Diagonal(slopes)*c.Cz
end

function _nonlinear_field(network,sources,states,state_domain)
    n = size(states,1)
    domain = state_domain===nothing ? Tuple(begin
        bound = max(1.,4maximum(abs,states[i,:]))
        interval(-bound,bound)
    end for i in 1:n) : _hermite_box(state_domain)
    length(domain)==n || throw(DimensionMismatch("one state-domain interval per independent coordinate"))
    verify_certificate(network.linear.embedding.reduction) ||
        throw(VerificationError("native descriptor reduction replay failed"))
    # Legacy verified descriptor arithmetic uses exact scalar literals (e.g.
    # 1/sqrt(interval(z0))), which IA flags NG even though the operation is
    # outward. After replay, adopt those audited bounds explicitly; no
    # caller-supplied callback or unverified enclosure is upgraded here.
    channels = map(matrix -> map(x -> interval(inf(x),sup(x)),matrix),network.channels)
    NativeSemilinearField(channels,Tuple(b.law for b in network.nonlinearities),
        Tuple(sources),domain,network.snapshot)
end

function _nonlinear_hermite(field,times,states)
    rates = zeros(size(states))
    for (j,time) in enumerate(times)
        rates[:,j] = mid.(hermite_field_value(field,interval(time),interval.(states[:,j])))
    end
    all(isfinite,rates) || throw(VerificationError("audited endpoint-rate candidates overflowed"))
    HermiteTrace(times,states,rates;
        provenance="actual coupled CircuitDynamics endpoint states; audited reduced-field endpoint rates")
end

function _nonlinear_closure_model(network)
    c = network.channels
    NonlinearClosureModel(c.A,c.Bw,c.Bn,c.Ca,c.Daw,c.Dan,c.Cz,c.Dzw,c.Dzn;
        nominal=network.linear.scattering.model,Cy=c.Cy,Dyw=c.Dyw,Dyn=c.Dyn)
end

_nonlinear_sector_law(law::AuditedCubicConductance) =
    CubicConductance(interval(law.g1_bounds...),interval(law.g3_bounds...))
_nonlinear_sector_law(law::AuditedShockleyDiode) =
    DiodeConductance(interval(law.saturation_bounds...),interval(law.thermal_bounds...))
_conductance_sector_domain(law,nominal,radius) = interval(law.voltage_domain...)
_conductance_evidence(::AuditedConductanceLaw) = (
    representation=:owned_explicit_law,parameters=:declared_bounds,
    domain=:declared_voltage_domain,hardware_membership=:external_premise)

function _nonlinear_reconstruction_evidence(network,field,h,defects,endpoint_values)
    na,nz,ny = size(network.channels.Ca,1),length(field.laws),size(endpoint_values,1)
    energy,forcing_energy,discrepancy_energy = interval(0.),interval(0.),interval(0.)
    apeak,fpeak,dpeak = 0.,0.,0.
    zlo,zhi = fill(Inf,nz),fill(-Inf,nz)
    for cell in defects
        l,r = cell.segment
        time = _hermite_time_interval(l,r)
        values = _nonlinear_reconstructed(field,time,collect(cell.state))
        av = norm_upper(reshape(values.a,na,1))
        fv = norm_upper(reshape(collect(cell.defect),h.dimension,1))
        discrepancy = [_conductance_mismatch(law,z) for (law,z) in zip(field.laws,values.z)]
        dv = norm_upper(reshape(discrepancy,nz,1))
        width = _hermite_interval(r-l)
        energy += width*interval(av)^2
        forcing_energy += width*interval(fv)^2
        discrepancy_energy += width*interval(dv)^2
        apeak,fpeak,dpeak = max(apeak,av),max(fpeak,fv),max(dpeak,dv)
        for i in 1:nz
            zlo[i],zhi[i] = min(zlo[i],inf(values.z[i])),max(zhi[i],sup(values.z[i]))
        end
    end
    output_discrepancy = zeros(ny)
    for (j,time) in enumerate(h.times)
        y = _nonlinear_reconstructed(field,interval(time),hermite_value(h,time)).y
        for i in 1:ny
            output_discrepancy[i] = max(output_discrepancy[i],
                sup(abs(y[i]-interval(endpoint_values[i,j]))))
        end
    end
    initial = norm_upper(reshape(interval.(h.states[:,1]),h.dimension,1))
    forcing = NonlinearForcingAssumptions(ahat2=sup(sqrt(energy)),ahat_inf=apeak,
        initial_error=initial,forcing2=sup(sqrt(forcing_energy)),forcing_inf=fpeak,
        discrepancy2=sup(sqrt(discrepancy_energy)),discrepancy_inf=dpeak,
        history2=0.,history_inf=0.,
        provenance="computed whole-subcell Hermite defect, incident waves, parameter discrepancy; exact zero storage and residual prehistory")
    (;forcing,nominal_z=Tuple(interval(zlo[i],zhi[i]) for i in 1:nz),
        output_discrepancy=Tuple(output_discrepancy),
        constitutive_models=Tuple(_conductance_evidence(law) for law in field.laws))
end

"""
A replayable, conditional physical waveform tube for an admitted native
semilinear network. `reconstruction` is the default endpoint Hermite state
polynomial; `numerical` retains its independent continuous nominal validation.
`closure` includes the actual measured-S reflected feedback, the continuous
defect, initialization and physical parameter discrepancy exactly once.
Centers are the audited physical output map of native-state Hermite snapshots;
the discrepancy from native recorded output endpoints is additionally charged.

No experiment-to-family membership claim follows from synthetic validation.
Only `:trusted` or `:partial` permits queries within the closed `valid_until`.
"""
struct CertifiedNonlinearNetworkTrace
    status::Symbol
    reason::String
    network::CircuitNonlinearNetwork
    sources::Tuple
    times::Tuple
    native_states::Matrix{Float64}
    native_outputs::Matrix{Float64}
    reconstruction::HermiteTrace
    numerical::HermiteValidation
    reconstruction_evidence_snapshot::String
    closure::Union{Nothing,NonlinearClosureResult}
    evidence::Union{Nothing,NamedTuple}
    radii::Tuple
    tolerances::Tuple
    output_limits::Tuple
    valid_until::Float64
    options::NamedTuple
    snapshot::String
end

function _nonlinear_trace_digest(trace::CertifiedNonlinearNetworkTrace)
    buffer = IOBuffer()
    io = _identity_io(buffer)
    _nonlinear_write(io,(trace.status,trace.reason,trace.network.snapshot,trace.sources,trace.times,
        trace.native_states,trace.native_outputs,trace.reconstruction_evidence_snapshot,
        trace.numerical.field,
        trace.closure===nothing ? nothing : trace.closure.snapshot,trace.evidence,
        trace.radii,trace.tolerances,trace.output_limits,trace.valid_until,trace.options))
    bytes2hex(sha256(take!(buffer)))
end

function _nonlinear_reconstruction_digest(h,numerical)
    buffer = IOBuffer()
    io = _identity_io(buffer)
    _nonlinear_write(io,(h,numerical))
    bytes2hex(sha256(take!(buffer)))
end

_nonlinear_write(io,value::Rational) = _descriptor_write(io,value)
_nonlinear_write(io,value::Union{Number,AbstractString,Symbol,Nothing}) = _delay_write(io,value)
function _nonlinear_write(io,value::AbstractArray)
    _delay_write(io,("array",size(value),_identity_type_name(io,eltype(value))))
    for x in value
        _nonlinear_write(io,x)
    end
end
function _nonlinear_write(io,value::AbstractDict)
    _delay_write(io,("dictionary",_identity_type_name(io,typeof(value)),length(value)))
    for key in _stable_dictionary_keys(io,value,_nonlinear_write)
        _delay_write(io,_identity_type_name(io,typeof(key)))
        _nonlinear_write(io,key)
        _nonlinear_write(io,value[key])
    end
end
function _nonlinear_write(io,value)
    _delay_write(io,_identity_type_name(io,typeof(value)))
    for name in fieldnames(typeof(value))
        _delay_write(io,name)
        _nonlinear_write(io,getfield(value,name))
    end
end

function _require_native_nonlinear_network end

function _native_nonlinear_trace(network,times,states,values,sources;
        tolerances,output_limits=fill(Inf,length(network.observables)),
        tube_radius=.1,center=true,hermite_subdivisions=4,gain_cells=16,
        state_domain=nothing,metric=I,numerical_options=(;),
        incident_wave_limit=network.incident_wave_limit)
    _require_native_nonlinear_network(network)
    requested_incident_limit = incident_wave_limit===nothing ? nothing :
        _delay_exact_float(incident_wave_limit,"incident wave limit";positive=true)
    effective_incident_limit = network.incident_wave_limit===nothing ?
        requested_incident_limit : requested_incident_limit===nothing ?
            network.incident_wave_limit : min(network.incident_wave_limit,requested_incident_limit)
    ny,n = length(network.observables),size(network.channels.A,1)
    size(states)==(n,length(times)) && size(values)==(ny,length(times)) ||
        throw(DimensionMismatch("native state/output endpoint shapes differ"))
    tol = Tuple(_delay_exact_float(x,"output tolerance";nonnegative=true) for x in tolerances)
    length(tol)==ny || throw(DimensionMismatch("one tolerance per output is required"))
    limits = Tuple(x==Inf ? Inf : _delay_exact_float(x,"output limit";positive=true)
        for x in output_limits)
    length(limits)==ny || throw(DimensionMismatch("one validity limit per output is required"))
    numerical_options isa NamedTuple ||
        throw(ArgumentError("numerical_options must be a named tuple"))
    isempty(intersect(keys(numerical_options),(:initial_radius,:metric,:subdivisions))) ||
        throw(ArgumentError("native initial radius, metric and subdivision policy are controlled explicitly"))
    field = _nonlinear_field(network,sources,states,state_domain)
    h = _nonlinear_hermite(field,times,states)
    _,pm,_ = _hermite_metric(metric,n)
    r0 = _hermite_pnorm(pm,interval.(states[:,1]))
    numerical = validate_hermite_trace(h,field;metric,initial_radius=r0,
        subdivisions=hermite_subdivisions,numerical_options...)
    status,reason,valid = :inconclusive,numerical.reason,0.
    closure,evidence = nothing,nothing
    radii = Tuple(fill(Inf,ny))
    if numerical.status==:trusted
        defects = Tuple(cell.reconstruction for cell in numerical.cells)
        evidence = _nonlinear_reconstruction_evidence(network,field,h,defects,values)
        slope = verified_scalar_sector(_nonlinear_sector_law.(field.laws),
            Tuple(_conductance_sector_domain(law,nominal,
                _delay_exact_float(tube_radius,"nonlinear tube radius";positive=true))
                for (law,nominal) in zip(field.laws,evidence.nominal_z)))
        closure = certify_nonlinear_closure(_nonlinear_closure_model(network),
            network.linear.scattering,slope,evidence.forcing;horizon=last(times),
            tube_radius,center,cells=gain_cells,nominal_z=evidence.nominal_z)
        reason = closure.reason
        if closure.status==:bounded
            incident_limit = effective_incident_limit
            incident_peak = closure.values.ainf
            incident_passes = incident_limit===nothing || incident_peak<=incident_limit
            incident_regime = (;
                status=incident_limit===nothing ? :external_lti_premise :
                    incident_passes ? :proved_incident_limit : :incident_limit_exceeded,
                proved_incident_peak=incident_peak,
                declared_incident_wave_limit=incident_limit,
                network_incident_wave_limit=network.incident_wave_limit,
                requested_incident_wave_limit=requested_incident_limit,
                units="sqrt(W), aggregate Euclidean power-wave amplitude",
                premise="LTI power/bias/temperature applicability and absence of heating/nonlinearity remain external physical assumptions")
            evidence = merge(evidence,(;incident_operating_regime=incident_regime))
            radii = Tuple(sup(interval(closure.values.yinf)+interval(d))
                for d in evidence.output_discrepancy)
            meets = all(radii[i]<=tol[i] for i in 1:ny)
            within = all(begin
                y = _nonlinear_reconstructed(field,
                    _hermite_time_interval(cell.segment...),collect(cell.state)).y
                all(sup(abs(y[i])+interval(radii[i])) <= limits[i] for i in 1:ny)
            end for cell in defects)
            if meets && within && incident_passes
                status,reason,valid = :trusted,
                    "conditional native nonlinear waveform tube with audited scalar sectors and continuous Hermite defect",last(times)
                incident_limit===nothing &&
                    (reason *= "; LTI operating regime is an external premise (no incident-wave limit supplied)")
            else
                reason = !incident_passes ?
                    "proved incident-wave peak exceeds the declared measured-block operating limit" :
                    meets ? "physical output validity limit exceeded" :
                        "requested output accuracy is not certified"
            end
        end
    end
    options = (;tube_radius,center,hermite_subdivisions,gain_cells,
        state_domain=state_domain===nothing ? nothing : Tuple(state_domain),
        metric=metric isa UniformScaling ? Matrix{Float64}(metric,n,n) : copy(metric),
        numerical_options,incident_wave_limit=requested_incident_limit)
    # Polynomial controls and numerical cell witnesses are owned tuples. Hash
    # them once, while query identity checks still hash every mutable endpoint
    # array, field matrix and option. Full replay recomputes all cell evidence.
    reconstruction_snapshot = _nonlinear_reconstruction_digest(h,numerical)
    args = (status,reason,network,Tuple(sources),Tuple(times),copy(states),copy(values),
        h,numerical,reconstruction_snapshot,closure,evidence,radii,tol,limits,valid,options)
    provisional = CertifiedNonlinearNetworkTrace(args...,"")
    CertifiedNonlinearNetworkTrace(args...,_nonlinear_trace_digest(provisional))
end

function _require_native_nonlinear_trace(trace::CertifiedNonlinearNetworkTrace)
    _require_native_nonlinear_network(trace.network)
    _nonlinear_trace_digest(trace)==trace.snapshot ||
        throw(VerificationError("native nonlinear trace evidence or output snapshots changed"))
    nothing
end

function verify_certificate(trace::CertifiedNonlinearNetworkTrace)
    try
        _require_native_nonlinear_trace(trace)
        verify_certificate(trace.network) || return false
        fresh = _native_nonlinear_trace(trace.network,collect(trace.times),
            trace.native_states,trace.native_outputs,trace.sources;
            tolerances=trace.tolerances,output_limits=trace.output_limits,trace.options...)
        fresh.status in (:trusted,:partial) && fresh.snapshot==trace.snapshot
    catch error
        error isa Union{VerificationError,ArgumentError,DimensionMismatch} || rethrow()
        false
    end
end

function output_ball(trace::CertifiedNonlinearNetworkTrace,t::Real)
    _require_native_nonlinear_trace(trace)
    time = _delay_exact_float(t,"nonlinear output query time";nonnegative=true)
    trace.status in (:trusted,:partial) && time<=trace.valid_until ||
        throw(UntrustedTimeError("query lies beyond the closed native nonlinear trusted prefix"))
    x = hermite_value(trace.reconstruction,time)
    y = _nonlinear_reconstructed(trace.numerical.field,interval(time),x).y
    centers = mid.(y)
    radii = [sup(interval(trace.radii[i])+abs(y[i]-interval(centers[i])))
        for i in eachindex(y)]
    labels = [o.label for o in trace.network.observables]
    units = trace.network.linear.embedding.output_units[1:length(labels)]
    VectorOutputBall(centers,radii,labels,units)
end

function output_interval(trace::CertifiedNonlinearNetworkTrace,t::Real)
    ball = output_ball(trace,t)
    [interval(ball.center[i])+interval(-ball.radius[i],ball.radius[i])
        for i in eachindex(ball.center)]
end
