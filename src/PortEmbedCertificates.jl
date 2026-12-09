module PortEmbedCertificates

using LinearAlgebra
using IntervalArithmetic
using SHA

export RationalScattering, ScatteringData, ResidualTail, ScatteringAssumptions,
       ShiftedResidualBound, UniformStepBound, uniform_step_bound,
       ScatteringCertificate, Embedding, OutputBall, CertifiedTrace,
       VerificationError, UntrustedTimeError, response, certify_scattering,
       resistive_embedding, embed_environment, certify_step, output_ball, output_interval,
       verify_certificate,
       diagnose_scattering, renormalize_scattering,
       ExactDelayData, ExactDelayTrace, deembed_exact_common_delay, certify_matched_delay_step,
       DelayedFeedbackResult, delayed_feedback_step,
       DelayedFeedbackTrace, certify_delayed_feedback_step,
       rational_scattering, circuitdynamics_step, circuitdynamics_transient,
       certify_circuitdynamics_step, terminal_environment, sample_rlc_scattering,
       MultiEmbedding, embed_multi_environment, multi_terminal_environment,
       VectorOutputBall, MultiCertifiedTrace, certify_multi_step,
       circuitdynamics_multi_step, certify_circuitdynamics_multi_step,
       ScalarWaveform, source_value, CertifiedWaveformTrace, certify_waveform,
       certify_circuitdynamics_waveform,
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
function circuitdynamics_transient end
function certify_circuitdynamics_step end
function circuitdynamics_multi_step end
function certify_circuitdynamics_multi_step end
function certify_circuitdynamics_waveform end
function sample_rlc_scattering end

include("types.jl")
include("verified.jl")
include("scattering.jl")
include("embedding.jl")
include("terminals.jl")
include("identity.jl")
include("trajectory.jl")
include("rlc.jl")
include("diagnostics.jl")
include("references.jl")
include("delays.jl")
include("delay_feedback.jl")
include("uniform_step.jl")
include("delay_certificate.jl")
include("multiport.jl")
include("waveforms.jl")

end
