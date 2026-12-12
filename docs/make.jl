using Documenter
using CircuitDynamics
using PortEmbedCertificates

const DOCS_ROOT = @__DIR__
const ADAPTER = Base.get_extension(PortEmbedCertificates, :PortEmbedCertificatesCircuitDynamicsExt)
const LINEAR_API_BINDINGS = Set((
    AbstractScatteringCertificate, CompositeScatteringCertificate, compose_scattering,
    VerifiedDescriptorReduction, reduce_linear_descriptor,
    LinearStampComponent, LinearComponentBinding, ScatteringBlockBinding,
    CircuitObservable, CircuitVoltage, CircuitCurrent, CircuitState, DescriptorEmbedding,
    CircuitLinearNetwork, circuitdynamics_linear_network, circuitdynamics_network_step,
    certify_circuitdynamics_network_step, certify_circuitdynamics_network_waveform,
))
const NONLINEAR_API_BINDINGS = Set((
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
    CircuitIRNetwork, NativeIRField, circuitdynamics_ir_network,
    circuitdynamics_ir_transient, native_ir_field,
    ValidatedTubeTrace, validate_reachable_trace, state_enclosure,
    AbstractTubeObservable, LinearTubeObservable, certify_crossing, certify_peak,
))
const STANDARD_API_BINDINGS = Set((
    waveform_enclosure, waveform_nominal, waveform_nominal_enclosure, waveform_breakpoints,
    CertifiedIRWaveform, certify_ir_transient, certify_ir_reconstruction,
    waveform_bounds, IRFeatureCertificate,
    MatchedDriveReduction, matched_drive_reduction,
    CertifiedMatchedDrive, certify_matched_drive,
))
for (a,b) in ((LINEAR_API_BINDINGS,NONLINEAR_API_BINDINGS),
        (LINEAR_API_BINDINGS,STANDARD_API_BINDINGS),
        (NONLINEAR_API_BINDINGS,STANDARD_API_BINDINGS))
    isempty(intersect(a,b)) || error("API documentation binding groups must be disjoint")
end
const DEVELOPMENT_BRANCH = "dev"
const SITE_ROOT = "https://circuitdynamics.github.io/PortEmbedCertificates.jl/"
const RELEASE_BUILD = startswith(get(ENV, "GITHUB_REF", ""), "refs/tags/v") &&
    !occursin('-', get(ENV, "GITHUB_REF_NAME", ""))
const CANONICAL = SITE_ROOT * (RELEASE_BUILD ? "stable/" : "dev/")

# Documenter's conventional sidebar-logo path reuses the supplied brand asset.
cp(joinpath(DOCS_ROOT, "src", "assets", "brand", "portembed-logo.svg"),
    joinpath(DOCS_ROOT, "src", "assets", "logo.svg"); force=true)

DocMeta.setdocmeta!(PortEmbedCertificates, :DocTestSetup,
    :(using PortEmbedCertificates); recursive=true)

makedocs(;
    root=DOCS_ROOT,
    modules=[PortEmbedCertificates, ADAPTER],
    sitename="PortEmbedCertificates.jl",
    authors="Torque El Dandachi",
    repo=Documenter.Remotes.GitHub("CircuitDynamics", "PortEmbedCertificates.jl"),
    doctest=true,
    checkdocs=:exports,
    warnonly=false,
    linkcheck=get(ENV, "DOCS_LINKCHECK", "false") == "true",
    format=Documenter.HTML(;
        prettyurls=true,
        canonical=CANONICAL,
        description="Deterministic, conditional time-domain error bounds for measured S-parameter circuits, with CircuitDynamics.jl nominal simulations and verified physical assumptions.",
        edit_link=DEVELOPMENT_BRANCH,
        collapselevel=2,
        assets=[
            "assets/site.css",
            Documenter.asset("assets/brand/portembed-favicon.ico"; class=:ico, islocal=true),
        ],
    ),
    pages=[
        "Overview" => "index.md",
        "Getting started" => "getting-started.md",
        "User guide" => [
            "Engineering methodology" => "methodology.md",
            "Physical assumptions" => "assumptions.md",
            "CircuitDynamics integration" => "integration.md",
            "Larger linear networks" => "linear-networks.md",
            "Custom linear components" => "linear-components.md",
            "Several measured blocks" => "composition.md",
            "Nonlinear embeddings" => "nonlinear-certification.md",
            "Standard native certification" => "standard-certification.md",
            "Pulses and PWL sources" => "waveforms.md",
            "Multiple drives and outputs" => "multiport.md",
        ],
        "Theory" => [
            "Mathematical contract" => "mathematics.md",
            "Exact-delay feedback" => "delayed-feedback.md",
            "Uniform step bounds" => "uniform-step.md",
            "Nonlinear physical models" => "nonlinear-environments.md",
            "Nonlinear tube derivation" => "nonlinear-tubes.md",
        ],
        "Worked examples" => [
            "End-to-end RLC" => "experiments.md",
            "Multi-resonant PWL pulse" => "raised-cosine-rlc.md",
            "Fit and numerical errors" => "rlc-fit.md",
            "Measurement bandwidth" => "rlc-bandwidth-pulses.md",
            "Frequency spacing" => "rlc-spacing-pulses.md",
            "Loaded circulator" => "circulator.md",
        ],
        "Development proposal" => "development-proposal.md",
        "API reference" => "api.md",
        "Linear-network API" => "linear-api.md",
        "Nonlinear API" => "nonlinear-api.md",
        hide("contributing.md"),
    ],
)

if get(ENV, "DOCS_DEPLOY", "false") == "true"
    withenv(
        "GIT_AUTHOR_NAME" => "Torque El Dandachi",
        "GIT_AUTHOR_EMAIL" => "tareqdandachi@gmail.com",
        "GIT_COMMITTER_NAME" => "Torque El Dandachi",
        "GIT_COMMITTER_EMAIL" => "tareqdandachi@gmail.com",
    ) do
        deploydocs(;
            repo="github.com/CircuitDynamics/PortEmbedCertificates.jl.git",
            devbranch=DEVELOPMENT_BRANCH,
            devurl="dev",
            versions=["stable" => "v^", "v#.#", "dev" => "dev"],
            push_preview=false,
        )
    end
end
