function trace_failure(status,reason,embedding,certificate,times,tolerance;
                       centers=Float64[],bound_method=:energy)
    CertifiedTrace(status,reason,times,centers,Float64[],Float64[],0.0,tolerance,
        certificate,embedding,Inf,Inf,Float64[],
        "no trusted waveform enclosure was issued",0.0,"",Inf,bound_method)
end

function quadratic_upper(row,gramian)
    value = (row*gramian*row')[1,1]
    sup(value) >= 0 || throw(VerificationError("negative quadratic upper bound"))
    sup(sqrt(interval(0.0,max(0.0,sup(value)))))
end

function trace_upper(matrix)
    sum(matrix[i,i] for i in axes(matrix,1);init=interval(0.0))
end

function _step_witness(embedding,certificate)
    _require_embedding_identity(embedding,certificate)
    size(embedding.Daw,1)==size(certificate.model.D,1) ||
        throw(DimensionMismatch("embedding uncertainty ports differ from scattering model"))
    algebraic = interval(norm_upper(embedding.Daw))*interval(certificate.eta)
    sup(algebraic)<1 || return (;success=false,
        reason="instantaneous uncertainty loop is not verified invertible")
    gain = gain_witness(embedding.A,embedding.Bw,embedding.Ca,embedding.Daw)
    gain === nothing && return (;success=false,
        reason="nominal sensitivity has no verified bounded-real witness")
    margin = interval(gain.beta)*interval(certificate.gamma2)
    sup(margin)<1 || return (;success=false,reason="small-gain sufficient test failed")
    gw = gramian_witness(embedding.A,embedding.Bw)
    gw === nothing && return (;success=false,
        reason="Lyapunov Gramian supersolution could not be verified")
    (;success=true,reason="",gain,gw,margin,algebraic)
end

"""
    certify_step(embedding, certificate, times; source_voltage=0.2,
                 tolerance=0.02, centers=nothing, bound_method=:auto)

Certify a zero-history response to a constant voltage step. The scalar center
is piecewise linear through supplied simulator values (or validated nominal
midpoints). Each segment has a directed-rounded model + numerical + interpolation
error ball. Only the longest prefix meeting `tolerance` is trusted.
`:uniform` uses an all-time DC/transient bound and requires shifted residual
L2 evidence. `:energy` preserves the finite-energy method. `:auto` selects
uniform only when that additional evidence was explicitly supplied.
"""
function certify_step(embedding::Embedding, certificate::ScatteringCertificate, times;
                      source_voltage=0.2,tolerance=0.02,centers=nothing,output_limit=Inf,
                      bound_method=:auto)
    bound_method in (:auto,:energy,:uniform) ||
        throw(ArgumentError("bound_method must be :auto, :energy or :uniform"))
    method = bound_method == :auto ?
        (certificate.assumptions.shifted_residual === nothing ? :energy : :uniform) : bound_method
    t = Float64.(collect(times))
    length(t)>=2 && first(t)==0 && all(isfinite,t) && all(>(0),diff(t)) ||
        throw(ArgumentError("times must increase strictly from zero and include two points"))
    isfinite(source_voltage) || throw(ArgumentError("source voltage must be finite"))
    isfinite(tolerance) && tolerance>=0 ||
        throw(ArgumentError("absolute output tolerance must be finite and nonnegative"))
    output_limit>0 && !isnan(output_limit) ||
        throw(ArgumentError("output validity limit must be positive"))
    if centers !== nothing
        length(centers)==length(t) && all(isfinite,centers) ||
            throw(ArgumentError("simulator centers must be finite and match the time grid"))
    end
    tol = Float64(tolerance)
    _require_embedding_identity(embedding,certificate)
    if certificate.status == :bounded
        _require_scattering_identity(certificate)
        certificate = certify_scattering(certificate.data,certificate.model,certificate.assumptions)
    end
    certificate.status == :bounded || return trace_failure(certificate.status,
        certificate.reason,embedding,certificate,t,tol;bound_method=method)
    if method == :uniform && certificate.assumptions.shifted_residual === nothing
        return trace_failure(:inconclusive,
            "uniform bounds require independently justified shifted residual L2 evidence",
            embedding,certificate,t,tol;bound_method=method)
    end
    a,bu,bw,ca,dau,daw,ly,jy,ky = (getfield(embedding,name) for name in
        (:A,:Bu,:Bw,:Ca,:Dau,:Daw,:Ly,:Jy,:Ky))
    witness = _step_witness(embedding,certificate)
    witness.success || return trace_failure(:inconclusive,witness.reason,
        embedding,certificate,t,tol;bound_method=method)
    gain,gw,margin,algebraic = witness.gain,witness.gw,witness.margin,witness.algebraic
    u = interval(Float64(source_voltage))
    uniform = nothing
    if method == :uniform
        proof = _uniform_step_bound(embedding,certificate,Float64(source_voltage),witness)
        proof.status == :bounded || return trace_failure(proof.status,proof.reason,
            embedding,certificate,t,tol;bound_method=method)
        uniform = proof.values
        state_bound = interval(uniform.state_bound)
    else
        gu = gramian_witness(a,bu)
        gu === nothing && return trace_failure(:inconclusive,
            "Lyapunov Gramian supersolution could not be verified",
            embedding,certificate,t,tol;bound_method=method)
        state_bound = sqrt(interval(0.0,max(0.0,sup(trace_upper(gu)))))*abs(u)*sqrt(interval(last(t)))
    end
    wave_lipschitz = interval(norm_upper(ca*a))*state_bound+
                     interval(norm_upper(ca*bu))*abs(u)
    output_second = interval(norm_upper(ly*a*a))*state_bound+
                    interval(norm_upper(ly*a*bu))*abs(u)
    n = size(a,1)
    flow = [a bu;zeros(Interval{Float64},1,n+1)]
    initial = [zeros(Interval{Float64},n);u]
    y_values = Vector{Interval{Float64}}(undef,length(t))
    wave_values = Vector{Float64}(undef,length(t))
    for j in eachindex(t)
        if method == :uniform
            y_values[j] = _uniform_nominal_output(embedding,uniform,t[j],Float64(source_voltage))
        else
            state = (verified_exp(flow,t[j])*initial)[1:n]
            y_values[j] = (ly*state)[1]+jy[1,1]*u
            wave = ca*state+vec(dau)*u
            wave_values[j] = norm_upper(reshape(wave,:,1))
        end
    end
    center_values = centers===nothing ? mid.(y_values) : Float64.(collect(centers))
    numerical = [sup(abs(y_values[j]-interval(center_values[j]))) for j in eachindex(t)]
    denominator = 1-margin
    point_radii = method == :uniform ?
        [sup(interval(uniform.model_error)+interval(r)) for r in numerical] : copy(numerical)
    segment_radii = Float64[]
    energy = interval(0.0)
    output_dynamic = interval(quadratic_upper(ly,gw))
    wave_dynamic = sqrt(interval(0.0,max(0.0,sup(trace_upper(ca*gw*ca')))))
    for j in 1:length(t)-1
        h = interval(t[j+1])-interval(t[j])
        if method == :uniform
            model_error = interval(uniform.model_error)
        else
            anom_peak = interval(max(wave_values[j],wave_values[j+1]))+h*wave_lipschitz/2
            energy += h*anom_peak^2
            a_energy = sqrt(energy)/denominator
            w_energy = interval(certificate.gamma2)*a_energy
            a_peak = (anom_peak+wave_dynamic*w_energy+
                interval(norm_upper(daw))*interval(certificate.gamma21)*a_energy)/(1-algebraic)
            w_peak = interval(certificate.eta)*a_peak+interval(certificate.gamma21)*a_energy
            model_error = output_dynamic*w_energy+interval(norm_upper(ky))*w_peak
        end
        interpolation_error = method == :uniform ?
            _uniform_chord_error(uniform,h,t[j]) : h^2*output_second/8
        radius = sup(model_error+interpolation_error+
                     interval(max(numerical[j],numerical[j+1])))
        isfinite(radius) || throw(VerificationError("trajectory enclosure overflowed"))
        push!(segment_radii,radius)
        point_radii[j+1] = sup(model_error+interval(numerical[j+1]))
    end
    prefix = 0
    for (j,radius) in enumerate(segment_radii)
        radius <= tol &&
            sup(interval(max(abs(center_values[j]),abs(center_values[j+1])))+
                interval(radius)) <= output_limit || break
        prefix += 1
    end
    valid_until = t[prefix+1]
    status = prefix==length(segment_radii) ? :trusted : prefix>0 ? :partial : :inconclusive
    reason = status==:trusted ? "all continuous-time segments meet the absolute accuracy request" :
        status==:partial ? "only the stated prefix meets the requested accuracy" :
        "no nonzero time interval meets the requested accuracy and output-domain guard"
    snapshot = trace_digest(embedding,certificate,t,center_values,point_radii,
        segment_radii,valid_until,tol,gain.beta,sup(margin),Float64(source_voltage),
        Float64(output_limit),method)
    CertifiedTrace(status,reason,t,center_values,point_radii,segment_radii,
        valid_until,tol,certificate,embedding,gain.beta,sup(margin),numerical,
        method == :uniform ?
            "conditional zero-history step; all-time DC/transient model bound; finite piecewise-linear center" :
            "conditional zero-history linear step response; scalar center is piecewise linear",
        Float64(source_voltage),snapshot,Float64(output_limit),method)
end

"""
    output_ball(trace,t)

Return a scalar center and a rigorous nonnegative error radius on a trusted
continuous-time segment. Refuse requests outside the proved accuracy horizon.
"""
function output_ball(trace::CertifiedTrace,t::Real)
    t = _delay_exact_float(t,"query time")
    trace.status in (:trusted,:partial) && 0<=t<=trace.valid_until ||
        throw(UntrustedTimeError("no trusted output at t=$t: $(trace.reason)"))
    trace_digest(trace)==trace.snapshot ||
        throw(UntrustedTimeError("certificate inputs or output enclosures were modified"))
    _embedding_identity_matches(trace.embedding,trace.scattering) ||
        throw(UntrustedTimeError("embedding nominal binding or matrices no longer match the certificate"))
    j = clamp(searchsortedlast(trace.times,Float64(t)),1,length(trace.times)-1)
    j = min(j,searchsortedlast(trace.times,trace.valid_until)-1)
    alpha = (interval(Float64(t))-interval(trace.times[j]))/
            (interval(trace.times[j+1])-interval(trace.times[j]))
    center_interval = (1-alpha)*interval(trace.centers[j])+alpha*interval(trace.centers[j+1])
    center = mid(center_interval)
    rounding = sup(abs(center_interval-interval(center)))
    radius = sup(interval(trace.segment_radii[j])+interval(rounding))
    radius<=trace.tolerance ||
        throw(UntrustedTimeError("query rounding exceeds the requested accuracy margin"))
    sup(abs(interval(center))+interval(radius))<=trace.output_limit ||
        throw(UntrustedTimeError("query rounding exceeds the output validity margin"))
    OutputBall(center,radius)
end

function output_interval(trace::CertifiedTrace,t::Real)
    ball = output_ball(trace,t)
    interval(ball.center)+interval(-ball.radius,ball.radius)
end

"""
    verify_certificate(trace) -> Bool

Check input/output identity and independently recompute the interval proof
without an SDP optimizer. This is in-memory replay, not an executable-object
serialization format.
"""
function verify_certificate(trace::CertifiedTrace)
    trace.status in (:trusted,:partial) || return false
    trace_digest(trace)==trace.snapshot || return false
    _embedding_identity_matches(trace.embedding,trace.scattering) || return false
    certificate = certify_scattering(trace.scattering.data,trace.scattering.model,
                                     trace.scattering.assumptions)
    fresh = certify_step(trace.embedding,certificate,trace.times;
        source_voltage=trace.source_voltage,tolerance=trace.tolerance,centers=trace.centers,
        output_limit=trace.output_limit,bound_method=trace.bound_method)
    fresh.status in (:trusted,:partial) && fresh.valid_until>=trace.valid_until &&
        all(trace.segment_radii .>= fresh.segment_radii)
end
