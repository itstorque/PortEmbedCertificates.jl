function _diagnostic_median(values)
    ordered = sort(collect(values))
    isempty(ordered) && throw(ArgumentError("median needs at least one observation"))
    n = length(ordered)
    isodd(n) ? ordered[(n + 1) ÷ 2] : ordered[n ÷ 2] / 2 + ordered[n ÷ 2 + 1] / 2
end

function _diagnostic_noise(data, uniform)
    method = "coordinatewise centered MAD of second differences / (sqrt(6)*Phi^-1(0.75))"
    caveat = "Assumes independent equal-variance Gaussian real/imaginary noise, a uniform grid, " *
        "and negligible signal curvature. Excludes systematic/calibration error; not a deterministic tube."
    k = length(data.frequency_hz)
    if k < 5 || !uniform
        return (; available=false, real_component_std_estimate=nothing, method,
            reason="needs at least five uniformly spaced samples", caveat)
    end
    estimates = Float64[]
    for row in axes(data.s, 1), col in axes(data.s, 2), part in (real, imag)
        differences = [part(data.s[row, col, j + 1]) / 2 -
            part(data.s[row, col, j]) + part(data.s[row, col, j - 1]) / 2
            for j in 2:k-1]
        center = _diagnostic_median(differences)
        mad = _diagnostic_median(abs.(differences .- center))
        push!(estimates, 2mad / (sqrt(6) * 0.6744897501960817))
    end
    (; available=true, real_component_std_estimate=_diagnostic_median(estimates),
        method, reason="", caveat)
end

function _diagnostic_group_delay(data, entry, passband, amplitude_floor)
    row, col = entry
    f = data.frequency_hz
    selected = findall(x -> passband[1] <= x <= passband[2], f)
    estimates, midpoints = Float64[], Float64[]
    excluded = 0
    for j in 1:length(f)-1
        passband[1] <= f[j] && f[j + 1] <= passband[2] || continue
        a, b = data.s[row, col, j], data.s[row, col, j + 1]
        if abs(a) <= amplitude_floor || abs(b) <= amplitude_floor
            excluded += 1
            continue
        end
        phase = mod(angle(b) - angle(a) + pi, 2pi) - pi
        push!(estimates, -phase / (2pi * (f[j + 1] - f[j])))
        push!(midpoints, f[j] / 2 + f[j + 1] / 2)
    end
    available = !isempty(estimates)
    (; available, entry, passband_hz=passband, passband_indices=selected,
        midpoint_frequency_hz=midpoints, estimates_seconds=estimates,
        minimum_seconds=available ? minimum(estimates) : nothing,
        maximum_seconds=available ? maximum(estimates) : nothing,
        excluded_near_zero_pairs=excluded,
        reason=available ? "" : "no adjacent in-band samples exceed the amplitude floor",
        method="principal adjacent phase increment divided by angular-frequency spacing",
        caveat="Phase increments are aliased modulo 2pi. Group delay is not a causal " *
            "transport-delay lower bound; negative values need not imply noncausality.")
end

function _diagnostic_rolloff(data)
    f, s = data.frequency_hz, data.s
    target = last(f) / 2
    method = "spectral-norm slope over the last octave of stored/interpolated data"
    caveat = "Describes measured S, not the residual or unmeasured frequencies; never a tail prior."
    if length(f) < 2 || target < first(f) || target == 0
        return (; available=false, rolloff_exponent=nothing, method, caveat,
            reason="measured grid does not cover a nonzero upper octave")
    end
    j = searchsortedlast(f, target)
    interpolated = f[j] != target
    low = if interpolated
        weight = (target - f[j]) / (f[j + 1] - f[j])
        opnorm((1 - weight) * s[:, :, j] + weight * s[:, :, j + 1])
    else
        opnorm(s[:, :, j])
    end
    high = opnorm(s[:, :, end])
    available = isfinite(low) && isfinite(high) && low > 0 && high > 0
    (; available, rolloff_exponent=available ? (log(low) - log(high)) / log(2) : nothing,
        low_frequency_hz=target, high_frequency_hz=last(f),
        low_norm=low, high_norm=high, interpolation_used=interpolated, method, caveat,
        reason=available ? "" : "zero or nonfinite endpoint magnitude")
end

"""
    diagnose_scattering(data; entries=nothing, passband=nothing,
                        amplitude_floor=1e-8, sigma=nothing,
                        residual_shifted_bound=nothing, interpolation_budget=nothing)

Non-mutating, **noncertifying** diagnostics of stored S-parameter measurements.
`entries` selects `(output_port, input_port)` pairs; `passband` is in Hz.
Noise, phase slope and measured roll-off never create physical assumptions or
deterministic measurement radii. Floating SVD results are advisory, not verified
rejections. Supply all three optional interpolation inputs together to compare
the largest frequency gap with an externally justified scattering-error budget.
"""
function diagnose_scattering(data::ScatteringData; entries=nothing, passband=nothing,
        amplitude_floor=1e-8, sigma=nothing, residual_shifted_bound=nothing,
        interpolation_budget=nothing)
    amplitude_floor isa Real && !(amplitude_floor isa Bool) &&
        isfinite(amplitude_floor) && amplitude_floor >= 0 ||
        throw(ArgumentError("amplitude_floor must be finite and nonnegative"))
    m, _, k = size(data.s)
    f = data.frequency_hz
    band = passband === nothing ? (first(f), last(f)) : Tuple(passband)
    length(band) == 2 && all(x -> x isa Real && isfinite(x) && x >= 0, band) &&
        band[1] <= band[2] || throw(ArgumentError("passband must be an ordered pair in Hz"))
    chosen = entries === nothing ? [(m > 1 ? 2 : 1, 1)] : collect(entries)
    all(entry -> entry isa Tuple && length(entry) == 2 &&
        all(x -> x isa Integer && !(x isa Bool) && 1 <= x <= m, entry), chosen) ||
        throw(ArgumentError("entries must contain valid (output_port, input_port) pairs"))
    gaps = diff(f)
    uniform = k >= 2 && all(h -> isapprox(h, first(gaps); rtol=1e-10, atol=0), gaps)
    singular = [opnorm(data.s[:, :, j]) for j in 1:k]
    skew = [opnorm(data.s[:, :, j] - transpose(data.s[:, :, j])) for j in 1:k]
    rows = [sum(abs2, data.s[row, :, j]) for row in 1:m, j in 1:k]
    columns = [sum(abs2, data.s[:, col, j]) for col in 1:m, j in 1:k]
    inputs = (sigma, residual_shifted_bound, interpolation_budget)
    supplied = count(!isnothing, inputs)
    supplied in (0, 3) ||
        throw(ArgumentError("supply sigma, residual_shifted_bound and interpolation_budget together"))
    if supplied == 3
        all(x -> x isa Real && !(x isa Bool) && isfinite(x) && x > 0, inputs) ||
            throw(ArgumentError("interpolation inputs must be finite and positive"))
    end
    interpolation = supplied == 3 && k >= 2 ?
        (2pi * maximum(gaps))^2 * residual_shifted_bound / (4sigma^2) : nothing
    warnings = [
        "All estimates are advisory; finite samples do not prove physical priors.",
        "Supplied measurement radii are assertions, not validated calibration bounds.",
        "Do not infer deterministic radii from estimated Gaussian noise.",
        "Do not infer causal delay support, damping or residual tails from these estimates.",
        "Sample row/column energy limits are necessary, not sufficient, for passivity.",
    ]
    first(f) == 0 || push!(warnings, "Missing DC: current waveform certification needs justified DC coverage.")
    any(>(0), singular .- 1 .- data.radius) &&
        push!(warnings, "Candidate passive-tube violation; use certify_scattering for interval-verified rejection.")
    (; certifying=false, evidence_kind=:diagnostic,
        grid=(; port_count=m, sample_count=k, includes_dc=first(f) == 0,
            is_uniform=uniform, min_step_hz=isempty(gaps) ? nothing : minimum(gaps),
            max_step_hz=isempty(gaps) ? nothing : maximum(gaps)),
        measurement_tubes=(; radius=copy(data.radius), interpretation=:asserted_spectral_norm),
        wave_energy=(; sample_row_energy=rows, sample_column_energy=columns),
        passivity=(; sample_sigma_max=singular, worst_index=argmax(singular .- data.radius),
            tube_excess=singular .- 1 .- data.radius,
            violation_candidate=any(>(0), singular .- 1 .- data.radius)),
        reciprocity=(; sample_skew_norm=skew, tube_excess=skew .- 2 .* data.radius,
            compatible_at_samples=all(<=(0), skew .- 2 .* data.radius),
            caveat="Compatibility at samples is not a reciprocity assertion."),
        noise=_diagnostic_noise(data, uniform),
        group_delay=[_diagnostic_group_delay(data, entry, band, amplitude_floor) for entry in chosen],
        grid_damping=(; available=interpolation !== nothing,
            interpolation_bound_estimate=interpolation, sigma, residual_shifted_bound,
            interpolation_budget, within_budget=interpolation === nothing ? nothing :
                interpolation <= interpolation_budget,
            caveat="Uses supplied global priors, does not infer a pole/damping bound; advisory arithmetic."),
        upper_octave=_diagnostic_rolloff(data),
        assumption_requirements=(
            deterministic_measurement_tubes=:external_evidence_required,
            dc_coverage=first(f) == 0 ? :present : :missing,
            shifted_analyticity_and_bound=:external_evidence_required,
            family_membership=:external_evidence_required,
            passivity_and_reciprocity=:external_evidence_required,
            causal_delay_support=:external_evidence_required,
            feedthrough_and_residual_tail=:external_evidence_required,
            source_and_initial_history=:must_match_certificate_contract),
        warnings)
end
