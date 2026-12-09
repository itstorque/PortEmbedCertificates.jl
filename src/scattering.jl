"""Evaluate a candidate rational model at an angular frequency in rad/s."""
function response(model::RationalScattering, omega::Real)
    isfinite(omega) || throw(ArgumentError("angular frequency must be finite"))
    n = size(model.A, 1)
    n == 0 && return complex.(model.D)
    model.C * ((im * Float64(omega) * I - model.A) \ model.B) + model.D
end

function interval_response(model::RationalScattering, omega)
    n = size(model.A, 1)
    n == 0 && return complex.(ivmatrix(model.D))
    a, b, c, d = map(ivmatrix, (model.A, model.B, model.C, model.D))
    wi = omega * ivmatrix(Matrix{Float64}(I, n, n))
    inverse = verified_inverse([-a -wi; wi -a])
    states = inverse * [b; zeros(Interval{Float64}, n, size(b,2))]
    complex.(c * states[1:n,:] + d, c * states[n+1:2n,:])
end

function scattering_failure(status, reason, data, model, assumptions)
    ScatteringCertificate(status, reason, Inf, Inf,
        assumptions.feedthrough_radius, Float64[], assumptions, data, model)
end

function _complex_enclosure(matrix)
    complex.(interval.(real.(matrix)), interval.(imag.(matrix)))
end

function _verified_gain_exceeds(matrix, candidate, threshold)
    v = _complex_enclosure(reshape(candidate, :, 1))
    result = matrix * v
    input_energy = sum(_abs2_interval(x) for x in v)
    output_energy = sum(_abs2_interval(x) for x in result)
    inf(output_energy - threshold^2 * input_energy) > 0
end

function _verified_spectral_exceeds(matrix, candidate_matrix, threshold)
    for col in axes(matrix, 2)
        energy = sum(_abs2_interval(x) for x in matrix[:, col])
        inf(energy - threshold^2) > 0 && return true
    end
    candidate = svd(candidate_matrix)
    _verified_gain_exceeds(matrix, candidate.V[:, 1], threshold)
end

"""
    certify_scattering(data, model, assumptions)

Bound the residual operator over the complete frequency axis, conditional on
the stated physical priors. This method does not infer damping or tail behavior
from samples and does not claim full Nevanlinna-Pick consistency. It rejects
verified necessary passivity/reality violations before issuing residual bounds.
"""
function certify_scattering(data::ScatteringData, model::RationalScattering,
                            assumptions::ScatteringAssumptions)
    m, _, k = size(data.s)
    size(model.D) == (m,m) || throw(DimensionMismatch("model and data port counts differ"))
    data.z0 == model.z0 || throw(ArgumentError("model and data references differ"))
    if k < 2 || first(data.frequency_hz) != 0
        return scattering_failure(:unsupported,
            "complete frequency cover requires at least two samples including DC",
            data, model, assumptions)
    end
    for j in 1:k
        measured = data.s[:, :, j]
        enclosure = _complex_enclosure(measured)
        if assumptions.passive &&
           _verified_spectral_exceeds(enclosure, measured, interval(1) + interval(data.radius[j]))
            return scattering_failure(:inconsistent,
                "measurement $j spectral-norm tube excludes every passive scattering matrix",
                data, model, assumptions)
        end
        if assumptions.reciprocal &&
           _verified_spectral_exceeds(enclosure - transpose(enclosure),
               measured - transpose(measured), 2 * interval(data.radius[j]))
            return scattering_failure(:inconsistent,
                "measurement $j tube excludes every reciprocal scattering matrix",
                data, model, assumptions)
        end
        if j == 1
            for value in measured
                if inf(abs(interval(imag(value))) - interval(data.radius[1])) > 0
                    return scattering_failure(:inconsistent,
                        "DC measurement tube excludes real scattering values",
                        data, model, assumptions)
                end
            end
        end
    end
    tail = assumptions.tail
    tail === nothing && return scattering_failure(:inconclusive,
        "no independently justified out-of-band residual prior", data, model, assumptions)
    omega = [2 * interval(pi) * interval(f) for f in data.frequency_hz]
    if inf(last(omega)) < tail.starts_at
        return scattering_failure(:inconclusive,
            "unmeasured gap before the out-of-band prior starts", data, model, assumptions)
    end
    n = size(model.A,1)
    shifted = ivmatrix(model.A) + interval(assumptions.sigma) *
              ivmatrix(Matrix{Float64}(I,n,n))
    witness = gain_witness(shifted, model.B, model.C, model.D)
    witness === nothing && return scattering_failure(:inconclusive,
        "nominal shifted stability/gain witness could not be verified", data, model, assumptions)
    residual_shift = interval(assumptions.shifted_bound) + interval(witness.beta)
    endpoints = Vector{Interval{Float64}}(undef,k)
    for j in 1:k
        evaluated = interval_response(model, omega[j])
        residual = complex.(interval.(real.(data.s[:,:,j])),
                            interval.(imag.(data.s[:,:,j]))) - evaluated
        endpoints[j] = interval(norm_upper(residual)) + interval(data.radius[j])
    end
    envelope = Float64[]
    energy = interval(0.0)
    for j in 1:k-1
        h = omega[j+1] - omega[j]
        delta = interval(max(sup(endpoints[j]),sup(endpoints[j+1]))) +
                h^2 * residual_shift / (4 * interval(assumptions.sigma)^2)
        bound = sup(delta)
        if assumptions.passive
            bound = min(bound, sup(interval(1) + interval(witness.beta)))
        end
        push!(envelope,bound)
        energy += h * (interval(bound) + interval(assumptions.feedthrough_radius))^2
    end
    scale = 1 + last(omega)/interval(tail.omega_ref)
    tail_peak = interval(tail.C) / scale^interval(tail.p)
    tail_energy = interval(tail.C)^2 * interval(tail.omega_ref) /
                  (2 * interval(tail.p)-1) * scale^(1-2*interval(tail.p))
    gamma2 = max(maximum(envelope),
                 sup(interval(assumptions.feedthrough_radius)+tail_peak))
    gamma21 = sup(sqrt(interval(m)/interval(pi) * (energy+tail_energy)))
    isfinite(gamma2) && isfinite(gamma21) ||
        throw(VerificationError("operator-norm bound overflowed"))
    ScatteringCertificate(:bounded,
        "conditional residual bounds; full physical-class nonemptiness is not inferred",
        gamma2, gamma21, assumptions.feedthrough_radius, envelope,
        assumptions, data, model)
end
