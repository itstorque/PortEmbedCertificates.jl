function _native_waveform_grid(source,times,solver_options)
    p = PortEmbedCertificates
    requested = [p._delay_exact_float(x,"sample time";nonnegative=true) for x in times]
    length(requested)>=2 && first(requested)==0 && all(>(0),diff(requested)) ||
        throw(ArgumentError("times must increase strictly from zero and include two points"))
    corners = [k for k in source.knots if k<=last(requested)]
    merged = sort!(unique!(vcat(requested,corners)))
    solver_options isa NamedTuple || throw(ArgumentError("solver_options must be a named tuple"))
    jumps = any(j -> 0<source.knots[j]<=last(merged) &&
        source.left[j]!=source.right[j],eachindex(source.knots))
    defaults = jumps ? (;adaptive=false,method=:trbdf2,
        maxstep=max(min(minimum(diff(requested)),minimum(diff(corners)))/8,nextfloat(0.))) : (;)
    (;merged,corners,options=merge(defaults,solver_options))
end

function _native_waveform_sides(embedding,source,times,values)
    p = PortEmbedCertificates
    left,right = copy(values),copy(values)
    left[1] = 0.
    flags = fill(false,length(times))
    for j in 2:length(times)
        knot = findfirst(==(times[j]),source.knots)
        if knot !== nothing && source.left[knot]!=source.right[knot]
            jump = p._ivreal(source.right[knot])-p._ivreal(source.left[knot])
            right[j] = p.mid(p._ivreal(left[j])+embedding.Jy[1]*jump)
            flags[j] = true
        end
    end
    left,right,flags
end

"""
    certify_circuitdynamics_waveform(certificate, source::ScalarWaveform, times;
        resistances=certificate.model.z0, capacitances=zeros(nports),
        source_port=1, output_port=nports, tolerance=0.02, output_limit=Inf,
        solver_options=(;), allow_unstable_block=false)

Run CircuitDynamics for a causal scalar pulse/PWL schedule in a rational
reflective/reactive terminal environment, then certify the complete scalar
continuous-time balls. Requested `times` must start at zero and increase
strictly. All source knots through the horizon are merged before simulation.
Return `(; simulation, certificate)`; success of the nominal solver alone
does not imply a trusted certificate.

At positive source breakpoints the native samples are left limits. Right
centers are reconstructed as `left + Jy*(u_right-u_left)` using the matching
verified nominal embedding. The certificate encloses all numerical and
reconstruction discrepancy and records `right_reconstructed`. At zero native
initialization is already right sided; the left center is zero prehistory.
For positive-time jumps the default solver is fixed-step TRBDF2 with maximum
step one eighth of the smaller source-knot/requested-grid spacing. Nearly
coincident source and requested times do not collapse this global step cap;
both times are still retained. Explicit solver options override this numerical
choice. It does not change the validated source law.
No exact delays, arbitrary callable sources or all-time bounds are supported.
"""
function PortEmbedCertificates.certify_circuitdynamics_waveform(
        certificate::PortEmbedCertificates.AbstractScatteringCertificate,
        source::PortEmbedCertificates.ScalarWaveform,times;
        resistances=certificate.model.z0,capacitances=zeros(length(certificate.model.z0)),
        source_port=1,output_port=length(certificate.model.z0),tolerance=.02,output_limit=Inf,
        solver_options=(;),allow_unstable_block=false,delays=nothing)
    p = PortEmbedCertificates
    delays === nothing ||
        throw(ArgumentError("exact delays are unsupported by finite-horizon waveform certification"))
    p._require_scattering_identity(certificate)
    (;merged,corners,options) = _native_waveform_grid(source,times,solver_options)
    environment = p.terminal_environment(certificate.model;
        resistances,capacitances,source_port,output_port)
    embedding = p.embed_environment(certificate.model;environment...)
    p._require_embedding_identity(embedding,certificate)
    simulation = circuitdynamics_transient(certificate.model,merged;
        source=time -> p.source_value(source,time),breakpoints=corners,
        resistances,capacitances,source_port,output_port,solver_options=options,allow_unstable_block)
    left,right,reconstructed = _native_waveform_sides(embedding,source,merged,simulation.values)
    trace = p.certify_waveform(embedding,certificate,source,merged;
        left_centers=left,right_centers=right,tolerance,output_limit,
        center_provenance="CircuitDynamics native transient; positive-breakpoint left limits; " *
            "right limits reconstructed with nominal Jy*source jump; zero-time native right limit",
        right_reconstructed=reconstructed)
    (;simulation,certificate=trace)
end

function PortEmbedCertificates.certify_circuitdynamics_waveform(
        certificate::PortEmbedCertificates.AbstractScatteringCertificate,source,times;kwargs...)
    throw(ArgumentError("certification requires immutable ScalarWaveform source evidence, not a callable"))
end
