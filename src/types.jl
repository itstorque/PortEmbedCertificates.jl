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
    ShiftedResidualBound(sigma1, l2_frobenius; provenance)

Additional physical evidence:
`integral(norm(Delta(-sigma1 + im*omega)-D_delta, Frobenius)^2, omega=-Inf:Inf)
 <= l2_frobenius^2`.
Angular frequency is in rad/s. This excludes residual feedthrough and is not
inferred from a finite imaginary-axis sweep. Require `0 < sigma1 < sigma`.
"""
struct ShiftedResidualBound
    sigma1::Float64
    l2_frobenius::Float64
    provenance::String
    function ShiftedResidualBound(sigma1, l2_frobenius; provenance)
        all(x -> x isa Real && !(x isa Union{Bool,Interval}) && isfinite(x),
            (sigma1,l2_frobenius)) ||
            throw(ArgumentError("shift and residual norm must be finite real numbers"))
        sigma1 > 0 && l2_frobenius >= 0 ||
            throw(ArgumentError("shifted residual evidence needs sigma1>0 and norm>=0"))
        shift = inf(IntervalArithmetic.interval(Float64,sigma1))
        bound = sup(IntervalArithmetic.interval(Float64,l2_frobenius))
        isfinite(shift) && shift > 0 && isfinite(bound) && bound >= 0 ||
            throw(ArgumentError("shifted residual evidence needs sigma1>0 and norm>=0"))
        provenance isa AbstractString && !isempty(strip(provenance)) ||
            throw(ArgumentError("shifted residual provenance is required"))
        new(shift,bound,String(provenance))
    end
end

"""
Physical assumptions defining the admissible unknown scattering operator.
No samples can prove these assumptions. `provenance` is mandatory so a trust
result never hides the source of its damping and out-of-band evidence.
`passive=true` and `reciprocal=true` assert physical properties and enable
necessary tube checks; passing those checks does not prove either property.
"""
struct ScatteringAssumptions
    sigma::Float64
    shifted_bound::Float64
    feedthrough_radius::Float64
    tail::Union{Nothing,ResidualTail}
    passive::Bool
    reciprocal::Bool
    shifted_residual::Union{Nothing,ShiftedResidualBound}
    provenance::String
    function ScatteringAssumptions(; sigma, shifted_bound, feedthrough_radius=0.0,
                                  tail=nothing, passive=true, reciprocal=false,
                                  shifted_residual=nothing, provenance)
        sig, bound, eta = Float64.((sigma, shifted_bound, feedthrough_radius))
        isfinite(sig) && sig > 0 && isfinite(bound) && bound > 0 &&
            isfinite(eta) && eta >= 0 ||
            throw(ArgumentError("invalid damping, shifted norm, or feedthrough bound"))
        isempty(strip(provenance)) && throw(ArgumentError("physical-prior provenance is required"))
        tail isa Union{Nothing,ResidualTail} || throw(ArgumentError("invalid tail prior"))
        passive isa Bool && reciprocal isa Bool ||
            throw(ArgumentError("passive and reciprocal must be Boolean physical assertions"))
        shifted_residual isa Union{Nothing,ShiftedResidualBound} ||
            throw(ArgumentError("invalid shifted residual evidence"))
        shifted_residual === nothing || shifted_residual.sigma1 < sig ||
            throw(ArgumentError("shifted residual evidence requires sigma1 < sigma"))
        new(sig, bound, eta, tail, passive, reciprocal, shifted_residual, String(provenance))
    end
end

"""
Common evidence interface for a measured scattering block or an exact direct
sum of measured blocks. Consumers replay evidence before using its operator
bounds; a composite need not expose a fabricated common measurement grid.

Evidence supplies `status`, `reason`, `model`, `gamma2`, `gamma21`, `eta` and
`snapshot`, together with identity writing, independent replay and verification
methods. Internal `_shifted_residual`, `_dc_residual_bound` and
`_scattering_sigma` dispatch preserve per-kind physical evidence without
requiring a shared `data` or `assumptions` field.
"""
abstract type AbstractScatteringCertificate end

struct ScatteringCertificate <: AbstractScatteringCertificate
    status::Symbol
    reason::String
    gamma2::Float64
    gamma21::Float64
    eta::Float64
    envelope::Vector{Float64}
    assumptions::ScatteringAssumptions
    data::ScatteringData
    model::RationalScattering
    snapshot::String
end

function ScatteringCertificate(status,reason,gamma2,gamma21,eta,envelope,assumptions,data,model)
    certificate = ScatteringCertificate(status,reason,gamma2,gamma21,eta,envelope,
        assumptions,data,model,"")
    ScatteringCertificate(status,reason,gamma2,gamma21,eta,envelope,
        assumptions,data,model,scattering_digest(certificate))
end

"""
    Embedding(A, Bu, Bw, Ca, Dau, Daw, Ly, Jy, Ky; nominal=nothing)

A real linear nominal/uncertainty interconnection with scalar physical output.
`embed_environment` binds its reduction to the nominal scattering realization
automatically. A caller-derived reduction must explicitly supply `nominal`;
this records its association, not a proof of the physical reduction.
Unbound embeddings cannot be used to issue certificates. Stored matrices and
the nominal association are identity-guarded against subsequent mutation.
"""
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
    nominal_snapshot::Union{Nothing,String}
    snapshot::String
    function Embedding(A, Bu, Bw, Ca, Dau, Daw, Ly, Jy, Ky; nominal=nothing)
        matrices = map(ivmatrix, (A, Bu, Bw, Ca, Dau, Daw, Ly, Jy, Ky))
        a, bu, bw, ca, dau, daw, ly, jy, ky = matrices
        n, m = size(bw)
        size(a) == (n,n) && size(bu) == (n,1) && size(ca) == (m,n) &&
            size(dau) == (m,1) && size(daw) == (m,m) &&
            size(ly) == (1,n) && size(jy) == (1,1) && size(ky) == (1,m) ||
            throw(DimensionMismatch("invalid embedding matrix shapes"))
        nominal isa Union{Nothing,RationalScattering} ||
            throw(ArgumentError("nominal must be a RationalScattering model"))
        nominal === nothing || size(nominal.D,1) == m ||
            throw(DimensionMismatch("embedding uncertainty ports differ from nominal model"))
        binding = nominal === nothing ? nothing : nominal_digest(nominal)
        new(matrices...,binding,_embedding_digest(matrices,binding))
    end
end

"""`center + [-radius,radius]` at a stated time; radius is nonnegative."""
struct OutputBall
    center::Float64
    radius::Float64
end

"""
Verified all-time DC/transient model-error and nominal-state bounds. The
`values` named tuple is available only when `status == :bounded`.
This is not an infinite stored waveform or an accuracy claim about arbitrary
numerical centers. Use it through `certify_step(...; bound_method=:uniform)`.
"""
struct UniformStepBound{T<:NamedTuple}
    status::Symbol
    reason::String
    values::T
    embedding::Embedding
    scattering::AbstractScatteringCertificate
    source_voltage::Float64
    snapshot::String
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
    scattering::AbstractScatteringCertificate
    embedding::Embedding
    beta::Float64
    loop_margin::Float64
    numeric_radii::Vector{Float64}
    certificate_scope::String
    source_voltage::Float64
    snapshot::String
    output_limit::Float64
    bound_method::Symbol
end

CertifiedTrace(status,reason,times,centers,radii,segments,valid_until,tolerance,
    scattering,embedding,beta,margin,numeric_radii,scope,source_voltage,snapshot,output_limit) =
    CertifiedTrace(status,reason,times,centers,radii,segments,valid_until,tolerance,
        scattering,embedding,beta,margin,numeric_radii,scope,source_voltage,snapshot,output_limit,:energy)
