using Documenter
using CircuitDynamics
using PortEmbedCertificates

const DOCS_ROOT = @__DIR__
const ADAPTER = Base.get_extension(PortEmbedCertificates, :PortEmbedCertificatesCircuitDynamicsExt)
const DEVELOPMENT_BRANCH = "dev"
const SITE_ROOT = "https://www.itstorque.com/PortEmbedCertificates.jl/"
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
    repo=Documenter.Remotes.GitHub("itstorque", "PortEmbedCertificates.jl"),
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
            "Pulses and PWL sources" => "waveforms.md",
            "Multiple drives and outputs" => "multiport.md",
        ],
        "Theory" => [
            "Mathematical contract" => "mathematics.md",
            "Exact-delay feedback" => "delayed-feedback.md",
            "Uniform step bounds" => "uniform-step.md",
        ],
        "Worked examples" => [
            "End-to-end RLC" => "experiments.md",
            "Fit and numerical errors" => "rlc-fit.md",
            "Measurement bandwidth" => "rlc-bandwidth-pulses.md",
            "Frequency spacing" => "rlc-spacing-pulses.md",
            "Loaded circulator" => "circulator.md",
        ],
        "Development proposal" => "development-proposal.md",
        "API reference" => "api.md",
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
            repo="github.com/itstorque/PortEmbedCertificates.jl.git",
            devbranch=DEVELOPMENT_BRANCH,
            devurl="dev",
            versions=["stable" => "v^", "v#.#", "dev" => "dev"],
            push_preview=false,
        )
    end
end
