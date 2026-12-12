module PortEmbedCertificates

using LinearAlgebra
using IntervalArithmetic
using SHA

export RationalScattering, ScatteringData, ResidualTail, ScatteringAssumptions,
       ShiftedResidualBound, UniformStepBound, uniform_step_bound,
       ScatteringCertificate, Embedding, OutputBall, CertifiedTrace,
       AbstractScatteringCertificate, CompositeScatteringCertificate, compose_scattering,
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
       AbstractMultiEmbedding, VerifiedDescriptorReduction, reduce_linear_descriptor,
       VectorOutputBall, MultiCertifiedTrace, certify_multi_step,
       circuitdynamics_multi_step, certify_circuitdynamics_multi_step,
       ScalarWaveform, source_value, CertifiedWaveformTrace, certify_waveform,
       certify_circuitdynamics_waveform,
       LinearStampComponent, LinearComponentBinding, ScatteringBlockBinding,
       CircuitObservable, CircuitVoltage, CircuitCurrent, CircuitState, DescriptorEmbedding,
       CircuitLinearNetwork, circuitdynamics_linear_network,
       circuitdynamics_network_step, certify_circuitdynamics_network_step,
       certify_circuitdynamics_network_waveform,
       rlc_model, rlc_family_assumptions, rational_family_assumptions,
       HermiteTrace, AbstractHermiteField, DeclaredHermiteField,
       HermiteDefectEvidence, HermiteValidation,
       hermite_value, hermite_derivative, hermite_range, hermite_derivative_range,
       hermite_defect, validate_hermite_trace, hermite_numerical_radius,
       hermite_state_enclosure,
       NonlinearClosureModel, CubicConductance, DiodeConductance,
       NonlinearSlopeEvidence, verified_scalar_sector, ScalarSectorAssumption,
       SymmetricJacobianSectorAssumption, LipschitzAssumption,
       NonlinearLoopTransform, NonlinearGainWitness, verify_nonlinear_gains,
       NonlinearForcingAssumptions, NonlinearClosureResult, certify_nonlinear_closure,
       AuditedConductanceLaw, AuditedCubicConductance, AuditedShockleyDiode,
       circuitdynamics_conductance,
       NonlinearConductanceBinding, CircuitNonlinearNetwork,
       CertifiedNonlinearNetworkTrace, circuitdynamics_nonlinear_network,
       circuitdynamics_nonlinear_network_transient,
       certify_circuitdynamics_nonlinear_network,
       waveform_enclosure, waveform_nominal, waveform_nominal_enclosure, waveform_breakpoints,
       CircuitIRNetwork, NativeIRField, circuitdynamics_ir_network,
       circuitdynamics_ir_transient, native_ir_field,
       ValidatedTubeTrace, validate_reachable_trace, state_enclosure,
       AbstractTubeObservable, LinearTubeObservable, certify_crossing, certify_peak,
       CertifiedIRWaveform, certify_ir_transient, certify_ir_reconstruction,
       waveform_bounds, IRFeatureCertificate,
       MatchedDriveReduction, matched_drive_reduction,
       CertifiedMatchedDrive, certify_matched_drive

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
function circuitdynamics_linear_network end
function circuitdynamics_network_step end
function certify_circuitdynamics_network_step end
function certify_circuitdynamics_network_waveform end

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
include("composition.jl")
include("delay_certificate.jl")
include("descriptor.jl")
include("multiport.jl")
include("waveforms.jl")
include("linear_components.jl")
include("linear_network.jl")
include("hermite.jl")
include("nonlinear_closure.jl")
include("nonlinear_network.jl")
include("source_families.jl")
include("native_ir_network.jl")
include("reachable_tubes.jl")
include("feature_certificates.jl")
include("standard_certification.jl")
include("matched_drive.jl")

end
