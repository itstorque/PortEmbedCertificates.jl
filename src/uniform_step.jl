function _uniform_root(value)
    upper = sup(value)
    isfinite(upper) && upper >= 0 ||
        throw(VerificationError("invalid uniform energy bound"))
    interval(sup(sqrt(interval(0.,upper))))
end

_uniform_matrix_energy(matrix, metric) =
    _uniform_root(trace_upper(transpose(matrix)*metric*matrix))
_uniform_output_factor(matrix, inverse_metric) =
    _uniform_root(trace_upper(matrix*inverse_metric*transpose(matrix)))

function _aligned_residual_realization(a,b,c,a0,b0,c0)
    nf,nn,m = size(a,1),size(a0,1),size(b,2)
    unknowns = nf*nn
    unknowns > 0 && nf != nn &&
        unknowns*(unknowns+m*(nf+nn)) <= 1_000_000 || return nothing
    input,output = norm(mid.(b0)),norm(mid.(c0))
    all(x -> isfinite(x) && x > 0,(input,output)) || return nothing
    scale = interval(exp2(clamp(round(Int,(log2(output)-log2(input))/2),-256,256)))
    normalized_a,normalized_b,normalized_c = a0,b0*scale,c0/scale
    all(_proof_finite,(normalized_a,normalized_b,normalized_c)) || return nothing
    ac,bc,cc,an,bn,cn = map(_midpoint_matrix,(a,b,c,normalized_a,normalized_b,normalized_c))
    anorm,bnorm,cnorm = norm(ac),norm(bc),norm(cn)
    all(x -> isfinite(x) && x > 0,(anorm,bnorm,cnorm)) || return nothing
    ifamily,inorm = Matrix{Float64}(I,nf,nf),Matrix{Float64}(I,nn,nn)
    equations = [(kron(inorm,ac)-kron(transpose(an),ifamily))/anorm;
                 kron(transpose(bn),ifamily)/bnorm;
                 kron(inorm,cc)/cnorm]
    target = [zeros(unknowns);vec(bc)/bnorm;vec(cn)/cnorm]
    all(isfinite,equations) && all(isfinite,target) || return nothing
    # This map is only a numerical candidate. Any finite T gives an exact
    # residual realization in coordinates (x_family - T*x_nominal, x_nominal).
    candidate = reshape(pinv(equations)*target,nf,nn)
    all(isfinite,candidate) || return nothing
    transform = ivmatrix(candidate)
    ar = [a a*transform-transform*normalized_a;
          zeros(Interval{Float64},nn,nf) normalized_a]
    br = [b-transform*normalized_b;normalized_b]
    cr = [c c*transform-normalized_c]
    all(_proof_finite,(ar,br,cr)) ? (ar,br,cr) : nothing
end

function _family_shifted_evidence(model,a,b,c; sigma1,sigma,provenance)
    sigma1 isa Real && !(sigma1 isa Union{Bool,Interval}) &&
        isfinite(sigma1) && 0 < sigma1 < sigma ||
        throw(ArgumentError("uniform_sigma must satisfy 0 < uniform_sigma < sigma"))
    shift = inf(_ivreal(sigma1))
    a0,b0,c0 = map(ivmatrix,(model.A,model.B,model.C))
    nf,nn = size(a,1),size(a0,1)
    if nf == nn
        # Difference coordinates preserve cancellation when the two realizations
        # use nearby state coordinates; equality is not assumed.
        residual_a = [a a-a0;zeros(Interval{Float64},nn,nf) a0]
        residual_b = [b-b0;b0]
        residual_c = [c c-c0]
        identically_zero = all(_iv_exact_zero,a-a0) &&
            all(_iv_exact_zero,b-b0) && all(_iv_exact_zero,c-c0)
    else
        residual_a = [a zeros(Interval{Float64},nf,nn);
                      zeros(Interval{Float64},nn,nf) a0]
        residual_b = [b;b0]
        residual_c = [c -c0]
        identically_zero = false
    end
    energy = interval(0.)
    if !identically_zero
        realizations = [(residual_a,residual_b,residual_c)]
        aligned = _aligned_residual_realization(a,b,c,a0,b0,c0)
        aligned === nothing || push!(realizations,aligned)
        energies = Interval{Float64}[]
        for (ar,br,cr) in realizations
            gramian = gramian_witness(ar+interval(shift)*_ividentity(nf+nn),br)
            gramian === nothing && continue
            push!(energies,trace_upper(cr*gramian*transpose(cr)))
        end
        isempty(energies) &&
            throw(VerificationError("family has no verified shifted residual energy witness"))
        energy = interval(minimum(sup,energies))
    end
    norm_bound = sup(sqrt(2interval(pi))*_uniform_root(energy))
    ShiftedResidualBound(sigma1,norm_bound;
        provenance="$provenance; verified common shifted residual Gramian, feedthrough excluded")
end

function _uniform_decay_rate(a, p)
    isempty(a) && return 1.0
    alpha = -maximum(real,eigvals(_midpoint_matrix(a)))/2
    isfinite(alpha) && alpha > 0 || return nothing
    for _ in 1:128
        residual = -(transpose(a)*p+p*a+2interval(alpha)*p)
        _prove_symmetric_spd(residual) && return alpha
        alpha /= 2
        alpha > 0 || break
    end
    nothing
end

function _uniform_values(embedding, certificate, voltage, witness)
    a,bu,bw,ca,dau,daw,ly,jy,ky = (getfield(embedding,name) for name in
        (:A,:Bu,:Bw,:Ca,:Dau,:Daw,:Ly,:Jy,:Ky))
    evidence = certificate.assumptions.shifted_residual
    p = witness.gain.P
    alpha = _uniform_decay_rate(a,p)
    alpha === nothing && return nothing
    observation = gramian_witness(Matrix(transpose(a)),Matrix(transpose(ca)))
    observation === nothing && return nothing
    pinv = verified_inverse(p)
    inverse_a = verified_inverse(a)
    xdc = -inverse_a*bu*interval(voltage)
    xw = -inverse_a*bw
    nominal_dc = ca*xdc+dau*interval(voltage)
    nominal_energy = _uniform_matrix_energy(xdc,observation)
    nominal_p = _uniform_matrix_energy(xdc,p)
    wave_factor = _uniform_output_factor(ca,pinv)
    nominal_peak = wave_factor*nominal_p
    feedback_energy = _uniform_matrix_energy(xw,observation)
    feedback_peak = wave_factor*_uniform_matrix_energy(xw,p)
    dc_map = ca*xw+daw
    dc_gain = interval(min(witness.gain.beta,norm_upper(dc_map)))

    shifted_norm = interval(evidence.l2_frobenius)
    shift = interval(evidence.sigma1)
    residual_step_peak = shifted_norm/(2sqrt(interval(pi)*shift))
    residual_step_energy = residual_step_peak/sqrt(2shift)
    gamma_infinity = interval(certificate.eta)+residual_step_peak
    dc_residual = _complex_enclosure(certificate.data.s[:,:,1]) -
                  interval_response(certificate.model,interval(0.))
    delta_dc = interval(min(certificate.gamma2,sup(gamma_infinity),
        sup(interval(norm_upper(dc_residual))+interval(certificate.data.radius[1]))))
    dc_margin = dc_gain*delta_dc
    sup(dc_margin) < 1 || return nothing
    a_dc = interval(norm_upper(nominal_dc))/(1-dc_margin)
    w_dc = delta_dc*a_dc
    v_forcing_energy = nominal_energy+feedback_energy*w_dc
    r_energy = (residual_step_energy*a_dc+
                interval(certificate.gamma2)*v_forcing_energy)/(1-witness.margin)
    v_energy = v_forcing_energy+interval(witness.gain.beta)*r_energy
    wave_dynamic = _uniform_root(trace_upper(ca*witness.gw*transpose(ca)))
    v_peak_forcing = nominal_peak+feedback_peak*w_dc+wave_dynamic*r_energy
    r_peak = (residual_step_peak*a_dc+
              interval(certificate.eta)*v_peak_forcing+
              interval(certificate.gamma21)*v_energy)/(1-witness.algebraic)
    output_factor = _uniform_output_factor(ly,pinv)
    output_step_peak = interval(norm_upper(ly*xw+ky))+
                       output_factor*_uniform_matrix_energy(xw,p)
    dynamic_output = interval(quadratic_upper(ly,witness.gw))
    model_error = output_step_peak*w_dc+dynamic_output*r_energy+
                  interval(norm_upper(ky))*r_peak
    state_peak = interval(norm_upper(xdc))+
                 _uniform_output_factor(_ividentity(size(a,1)),pinv)*nominal_p
    wave_lipschitz = interval(norm_upper(ca*a))*state_peak+
                     interval(norm_upper(ca*bu))*abs(interval(voltage))
    output_second = interval(norm_upper(ly*a*a))*state_peak+
                    interval(norm_upper(ly*a*bu))*abs(interval(voltage))
    dc_output = (ly*xdc)[1]+jy[1]*interval(voltage)
    values = (; alpha,P=p,Pinv=pinv,x_dc=xdc,nominal_dc_output=dc_output,
        nominal_transient_output=sup(output_factor*nominal_p),
        nominal_second_peak=sup(_uniform_output_factor(ly*a*a,pinv)*nominal_p),
        state_bound=sup(state_peak),model_error=sup(model_error),
        gamma_infinity=sup(gamma_infinity),dc_residual_bound=sup(delta_dc),
        a_dc_bound=sup(a_dc),w_dc_bound=sup(w_dc),
        residual_step_peak=sup(residual_step_peak),
        residual_step_energy=sup(residual_step_energy),
        nominal_transient_energy=sup(nominal_energy),
        feedback_transient_energy=sup(feedback_energy),
        residual_transient_energy=sup(r_energy),residual_transient_peak=sup(r_peak),
        wave_lipschitz=sup(wave_lipschitz),output_second=sup(output_second),
        beta=witness.gain.beta,loop_margin=sup(witness.margin))
    all(x -> !(x isa AbstractFloat) || isfinite(x), values) ||
        throw(VerificationError("uniform step bound overflowed"))
    values
end

function _uniform_digest(bound::UniformStepBound)
    io = IOBuffer()
    _delay_write(io,"PortEmbedCertificates uniform DC/transient bound v1")
    for name in fieldnames(typeof(bound))
        name === :snapshot && continue
        _delay_write(io,name)
        _delay_write(io,getfield(bound,name))
    end
    bytes2hex(sha256(take!(io)))
end

function _uniform_result(status,reason,values,embedding,certificate,voltage)
    bound = UniformStepBound(status,reason,values,embedding,certificate,voltage,"")
    UniformStepBound(status,reason,values,embedding,certificate,voltage,_uniform_digest(bound))
end

function _uniform_step_bound(embedding,certificate,voltage,witness)
    values = _uniform_values(embedding,certificate,voltage,witness)
    values === nothing && return _uniform_result(:inconclusive,
        "uniform Lyapunov/observation/DC witness could not be verified",
        (;),embedding,certificate,voltage)
    _uniform_result(:bounded,
        "conditional model/state bounds valid for every t>=0; no infinite numerical trace is implied",
        values,embedding,certificate,voltage)
end

"""
    uniform_step_bound(embedding, certificate; source_voltage=0.2)

Verify horizon-independent DC/transient model-error and nominal-state bounds.
Requires independently justified `assumptions.shifted_residual` evidence.
Uses the existing strict L2 small-gain and feedthrough-loop tests; it does not
assume that persistent DC feedback is L2 or impose an unproved L-infinity
small-gain condition. `status == :bounded` exposes all-time constants in
`values`, including `model_error`, `gamma_infinity` and `state_bound`.

This object is not a waveform center or an accuracy certificate for a simulator.
Finite-grid numerical/interpolation errors are additionally checked by
`certify_step(...; bound_method=:uniform)`.
"""
function uniform_step_bound(embedding::Embedding,certificate::ScatteringCertificate;
        source_voltage=0.2)
    isfinite(source_voltage) ||
        throw(ArgumentError("source voltage must be finite"))
    voltage = Float64(source_voltage)
    isfinite(voltage) || throw(ArgumentError("source voltage overflows Float64"))
    _require_embedding_identity(embedding,certificate)
    if certificate.status == :bounded
        _require_scattering_identity(certificate)
        certificate = certify_scattering(certificate.data,certificate.model,certificate.assumptions)
    end
    if certificate.status != :bounded
        return _uniform_result(certificate.status,certificate.reason,(;),
            embedding,certificate,voltage)
    end
    certificate.assumptions.shifted_residual === nothing &&
        return _uniform_result(:inconclusive,
            "uniform bounds require independently justified shifted residual L2 evidence",
            (;),embedding,certificate,voltage)
    witness = _step_witness(embedding,certificate)
    witness.success || return _uniform_result(:inconclusive,witness.reason,(;),
        embedding,certificate,voltage)
    _uniform_step_bound(embedding,certificate,voltage,witness)
end

function _uniform_propagated_output(embedding,values,time,steps)
    width = interval(time)/steps
    transition = verified_exp(embedding.A,width)
    center_transition = mid.(transition)
    center = mid.(values.x_dc)
    radius = _uniform_matrix_energy(values.x_dc-ivmatrix(center),values.P)
    contraction = exp(-interval(values.alpha)*width)
    for _ in 1:steps
        next = center_transition*center
        defect = transition*ivmatrix(center)-ivmatrix(next)
        radius = contraction*radius+_uniform_matrix_energy(defect,values.P)
        center = next
    end
    center_output = values.nominal_dc_output-(embedding.Ly*ivmatrix(center))[1]
    output_radius = _uniform_output_factor(embedding.Ly,values.Pinv)*radius
    center_output+interval(-sup(output_radius),sup(output_radius))
end

function _uniform_nominal_output(embedding,values,time,voltage)
    time == 0 && return embedding.Jy[1]*interval(voltage)
    decay = exp(-interval(values.alpha)*interval(time))
    radius = interval(values.nominal_transient_output)*decay
    analytic = values.nominal_dc_output+interval(-sup(radius),sup(radius))
    # This explicit regime switch avoids long-time interval-exponential wrapping;
    # the Lyapunov decay enclosure remains valid at every finite query time.
    scaled_time = sup(interval(norm_upper(embedding.A))*interval(time))
    if scaled_time <= 4096
        direct = if scaled_time <= 16
            state = values.x_dc-verified_exp(embedding.A,time)*values.x_dc
            (embedding.Ly*state)[1]+embedding.Jy[1]*interval(voltage)
        else
            _uniform_propagated_output(embedding,values,time,ceil(Int,scaled_time/8))
        end
        lower,upper = max(inf(analytic),inf(direct)),min(sup(analytic),sup(direct))
        lower <= upper || throw(VerificationError("nominal exponential/decay enclosures disagree"))
        return interval(lower,upper)
    end
    analytic
end

function _uniform_chord_error(values,width,left_time)
    iszero(values.nominal_second_peak) && return interval(0.)
    decay = exp(-interval(values.alpha)*interval(left_time))
    range_bound = 2interval(values.nominal_transient_output)*decay
    curvature = width^2*interval(values.nominal_second_peak)/8
    _finite_interval(curvature) ?
        interval(min(sup(curvature*decay),sup(range_bound))) : interval(sup(range_bound))
end

function verify_certificate(bound::UniformStepBound)
    bound.status == :bounded && _uniform_digest(bound) == bound.snapshot || return false
    _embedding_identity_matches(bound.embedding,bound.scattering) || return false
    certificate = certify_scattering(bound.scattering.data,bound.scattering.model,
                                     bound.scattering.assumptions)
    fresh = uniform_step_bound(bound.embedding,certificate;source_voltage=bound.source_voltage)
    fresh.status == :bounded && fresh.snapshot == bound.snapshot
end

function output_ball(::UniformStepBound,t::Real)
    throw(UntrustedTimeError("all-time model bound is not a numerical waveform trace; use certify_step"))
end
output_interval(bound::UniformStepBound,t::Real) = output_ball(bound,t)
