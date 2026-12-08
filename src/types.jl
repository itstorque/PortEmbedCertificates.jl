"""
    RationalScattering(A, B, C, D; z0=50.0)

A proper real scattering realization `S(s)=C*(s*I-A)^(-1)*B+D`.
Stored floating-point coefficients are exact proof inputs, not estimates with
implicit rounding radii. Port references are constant, real and positive.
"""
struct RationalScattering
    A::Matrix{Float64}
    B::Matrix{Float64}
    C::Matrix{Float64}
    D::Matrix{Float64}
    z0::Vector{Float64}
    function RationalScattering(A, B, C, D; z0=50.0)
        a, b, c, d = Matrix{Float64}(A), Matrix{Float64}(B),
                     Matrix{Float64}(C), Matrix{Float64}(D)
        n, m = size(b)
        size(a) == (n, n) || throw(DimensionMismatch("A must be n by n"))
        size(c) == (m, n) || throw(DimensionMismatch("C must be m by n"))
        size(d) == (m, m) || throw(DimensionMismatch("D must be m by m"))
        m > 0 || throw(ArgumentError("at least one port is required"))
        all(x -> all(isfinite, x), (a, b, c, d)) ||
            throw(ArgumentError("realization coefficients must be finite"))
        refs = z0 isa Number ? fill(Float64(z0), m) : Float64.(collect(z0))
        length(refs) == m || throw(DimensionMismatch("one reference per port is required"))
        all(x -> isfinite(x) && x > 0, refs) ||
            throw(ArgumentError("port references must be finite and positive"))
        new(a, b, c, d, refs)
    end
end

"""
    ScatteringData(frequency_hz, s; radius, z0=50.0)

Noisy measurements in `[output_port,input_port,frequency]` order. `radius[k]`
is a deterministic spectral-norm error bound, not a noise standard deviation.
"""
struct ScatteringData
    frequency_hz::Vector{Float64}
    s::Array{ComplexF64,3}
    radius::Vector{Float64}
    z0::Vector{Float64}
    function ScatteringData(frequency_hz, s; radius, z0=50.0)
        f, values = Float64.(collect(frequency_hz)), Array{ComplexF64,3}(s)
        isempty(f) && throw(ArgumentError("measurement grid must not be empty"))
        all(isfinite, f) && all(>=(0), f) && all(>(0), diff(f)) ||
            throw(ArgumentError("frequencies must be finite, nonnegative and strictly increasing"))
        m = size(values, 1)
        size(values) == (m, m, length(f)) && m > 0 ||
            throw(DimensionMismatch("S must have shape (m,m,K)"))
        all(isfinite, values) || throw(ArgumentError("S measurements must be finite"))
        eps = radius isa Number ? fill(Float64(radius), length(f)) : Float64.(collect(radius))
        length(eps) == length(f) || throw(DimensionMismatch("one error radius per frequency is required"))
        all(x -> isfinite(x) && x >= 0, eps) ||
            throw(ArgumentError("measurement radii must be finite and nonnegative"))
        refs = z0 isa Number ? fill(Float64(z0), m) : Float64.(collect(z0))
        length(refs) == m && all(x -> isfinite(x) && x > 0, refs) ||
            throw(ArgumentError("constant positive references are required"))
        new(f, values, eps, refs)
    end
end

"""
    ResidualTail(C, p, omega_ref; starts_at=omega_ref)

An explicit physical prior:
`norm(Delta(j*omega)-D_delta) <= C/(1+omega/omega_ref)^p`
for `omega >= starts_at` (all angular frequencies in rad/s).
This is a residual prior, not a conclusion inferred from finite-band data.
"""
struct ResidualTail
    C::Float64
    p::Float64
    omega_ref::Float64
    starts_at::Float64
    function ResidualTail(C, p, omega_ref; starts_at=omega_ref)
        vals = Float64.((C, p, omega_ref, starts_at))
        all(isfinite, vals) && vals[1] >= 0 && vals[2] > 0.5 &&
            vals[3] > 0 && vals[4] >= 0 ||
            throw(ArgumentError("tail requires C>=0, p>1/2, omega_ref>0 and starts_at>=0"))
        new(vals...)
    end
end

"""
Physical assumptions defining the admissible unknown scattering operator.
No samples can prove these assumptions. `provenance` is mandatory so a trust
result never hides the source of its damping and out-of-band evidence.
"""
struct ScatteringAssumptions
    sigma::Float64
    shifted_bound::Float64
    feedthrough_radius::Float64
    tail::Union{Nothing,ResidualTail}
    passive::Bool
    provenance::String
    function ScatteringAssumptions(; sigma, shifted_bound, feedthrough_radius=0.0,
                                  tail=nothing, passive=true, provenance)
        sig, bound, eta = Float64.((sigma, shifted_bound, feedthrough_radius))
        isfinite(sig) && sig > 0 && isfinite(bound) && bound > 0 &&
            isfinite(eta) && eta >= 0 ||
            throw(ArgumentError("invalid damping, shifted norm, or feedthrough bound"))
        isempty(strip(provenance)) && throw(ArgumentError("physical-prior provenance is required"))
        tail isa Union{Nothing,ResidualTail} || throw(ArgumentError("invalid tail prior"))
        new(sig, bound, eta, tail, passive, String(provenance))
    end
end

struct ScatteringCertificate
    status::Symbol
    reason::String
    gamma2::Float64
    gamma21::Float64
    eta::Float64
    envelope::Vector{Float64}
    assumptions::ScatteringAssumptions
    data::ScatteringData
    model::RationalScattering
end

"""A real linear nominal/uncertainty interconnection, with scalar physical output."""
struct Embedding
    A::Matrix{Interval{Float64}}
    Bu::Matrix{Interval{Float64}}
    Bw::Matrix{Interval{Float64}}
    Ca::Matrix{Interval{Float64}}
    Dau::Matrix{Interval{Float64}}
    Daw::Matrix{Interval{Float64}}
    Ly::Matrix{Interval{Float64}}
    Jy::Matrix{Interval{Float64}}
    Ky::Matrix{Interval{Float64}}
    function Embedding(A, Bu, Bw, Ca, Dau, Daw, Ly, Jy, Ky)
        matrices = map(ivmatrix, (A, Bu, Bw, Ca, Dau, Daw, Ly, Jy, Ky))
        a, bu, bw, ca, dau, daw, ly, jy, ky = matrices
        n, m = size(bw)
        size(a) == (n,n) && size(bu) == (n,1) && size(ca) == (m,n) &&
            size(dau) == (m,1) && size(daw) == (m,m) &&
            size(ly) == (1,n) && size(jy) == (1,1) && size(ky) == (1,m) ||
            throw(DimensionMismatch("invalid embedding matrix shapes"))
        new(matrices...)
    end
end

"""`center + [-radius,radius]` at a stated time; radius is nonnegative."""
struct OutputBall
    center::Float64
    radius::Float64
end

"""
A piecewise-linear scalar center plus a certified error ball. `valid_until`
is the longest proved prefix satisfying the requested absolute accuracy.
Outside that prefix `output_ball` refuses to issue a trusted output.
"""
struct CertifiedTrace
    status::Symbol
    reason::String
    times::Vector{Float64}
    centers::Vector{Float64}
    radii::Vector{Float64}
    segment_radii::Vector{Float64}
    valid_until::Float64
    tolerance::Float64
    scattering::ScatteringCertificate
    embedding::Embedding
    beta::Float64
    loop_margin::Float64
    numeric_radii::Vector{Float64}
    certificate_scope::String
    source_voltage::Float64
    snapshot::String
    output_limit::Float64
end
