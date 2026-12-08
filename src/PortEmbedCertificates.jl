module PortEmbedCertificates

using LinearAlgebra
using IntervalArithmetic
using SHA

export RationalScattering, ScatteringData, ResidualTail, ScatteringAssumptions,
       ScatteringCertificate, Embedding, OutputBall, CertifiedTrace,
       VerificationError, UntrustedTimeError, response, certify_scattering,
       resistive_embedding, embed_environment, certify_step, output_ball, output_interval,
       verify_certificate,
       rational_scattering, circuitdynamics_step, sample_rlc_scattering,
       rlc_model, rlc_family_assumptions, rational_family_assumptions

struct VerificationError <: Exception
    message::String
end
Base.showerror(io::IO, e::VerificationError) = print(io, e.message)

struct UntrustedTimeError <: Exception
    message::String
end
Base.showerror(io::IO, e::UntrustedTimeError) = print(io, e.message)

function rational_scattering end
function circuitdynamics_step end
function sample_rlc_scattering end

include("types.jl")
include("verified.jl")
include("scattering.jl")
include("embedding.jl")
include("identity.jl")
include("trajectory.jl")
include("rlc.jl")

end
