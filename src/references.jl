function _verified_complex_inverse(matrix)
    m, n = size(matrix)
    m == n || throw(DimensionMismatch("complex inverse needs a square matrix"))
    a, b = real.(matrix), imag.(matrix)
    inverse = verified_inverse([a -b; b a])
    complex.(inverse[1:m, 1:m], inverse[m+1:2m, 1:m])
end

"""
    renormalize_scattering(data, z0)

Transform measurement tubes between constant positive real **power-wave**
references, including unequal per-port references. Enclose center arithmetic
and transport the entire spectral-norm tube using verified inverses and a
strict Neumann test. Throws `VerificationError` if an inverse or transformed
tube cannot be verified.

Returns new `ScatteringData`; never transforms or reuses physical assumptions.
Re-establish shifted analyticity, feedthrough, tails and any delay-support
assertions at the new references before certification. Complex, frequency-
dependent and uncertain references are not supported.
"""
function renormalize_scattering(data::ScatteringData, z0)
    m, _, k = size(data.s)
    entries = z0 isa Real ? fill(z0, m) : collect(z0)
    length(entries) == m && all(x -> x isa Real && !(x isa Bool) &&
        isfinite(x) && x > 0, entries) ||
        throw(ArgumentError("one finite, positive, real reference per port is required"))
    refs = Float64.(entries)
    all(x -> isfinite(x) && x > 0, refs) ||
        throw(ArgumentError("references must admit finite positive Float64 values"))
    if refs == data.z0
        return ScatteringData(copy(data.frequency_hz), copy(data.s);
            radius=copy(data.radius), z0=refs)
    end
    old, new = interval.(data.z0), interval.(refs)
    gamma = (new .- old) ./ (new .+ old)
    normalization = 1 .- gamma.^2
    all(x -> _finite_interval(x) && inf(x) > 0, normalization) ||
        throw(VerificationError("reference-ratio normalization is not verified positive"))
    diagonal = sqrt.(normalization)
    g, d = Diagonal(gamma), Diagonal(diagonal)
    gamma_bound = maximum(sup.(abs.(gamma)))
    d_bound = maximum(sup.(diagonal))
    identity = _ividentity(m)
    values = Array{ComplexF64}(undef, m, m, k)
    radii = Vector{Float64}(undef, k)
    for j in 1:k
        measured = _complex_enclosure(data.s[:, :, j])
        right_inverse = _verified_complex_inverse(identity - g * measured)
        left_inverse = _verified_complex_inverse(identity - measured * g)
        left_bound = norm_upper(left_inverse)
        rho = interval(left_bound) * interval(data.radius[j]) * interval(gamma_bound)
        sup(rho) < 1 ||
            throw(VerificationError("measurement $j reference transform is not verified invertible over its tube"))
        enclosure = Diagonal(1 ./ diagonal) * (measured - g) * right_inverse * d
        center = complex.(mid.(real.(enclosure)), mid.(imag.(enclosure)))
        arithmetic_error = norm_upper(enclosure - _complex_enclosure(center))
        transported = interval(d_bound)^2 * interval(left_bound) / (1 - rho) *
            interval(norm_upper(right_inverse)) * interval(data.radius[j])
        radius = sup(transported + interval(arithmetic_error))
        isfinite(radius) && all(isfinite, center) ||
            throw(VerificationError("measurement $j reference-transform enclosure overflowed"))
        values[:, :, j] = center
        radii[j] = radius
    end
    ScatteringData(copy(data.frequency_hz), values; radius=radii, z0=refs)
end
