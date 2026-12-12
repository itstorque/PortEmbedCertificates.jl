using Test

const BUILD = joinpath(@__DIR__, "build")
const RELEASE_BUILD = startswith(get(ENV, "GITHUB_REF", ""), "refs/tags/v") &&
    !occursin('-', get(ENV, "GITHUB_REF_NAME", ""))
const PREFIX = "/PortEmbedCertificates.jl/" * (RELEASE_BUILD ? "stable/" : "dev/")
const ORIGIN = "https://circuitdynamics.github.io"
const REPOSITORY_ROOT = dirname(@__DIR__)
const EXPECTED_PAGES = Set(["index.html"; [
    "$page/index.html" for page in ("getting-started", "integration", "waveforms", "multiport", "methodology", "assumptions",
        "mathematics", "delayed-feedback", "uniform-step", "experiments", "rlc-fit",
        "rlc-bandwidth-pulses", "rlc-spacing-pulses", "circulator",
        "development-proposal", "linear-networks", "linear-components", "composition",
        "api", "linear-api", "raised-cosine-rlc", "nonlinear-environments",
        "nonlinear-tubes", "nonlinear-certification", "standard-certification",
        "nonlinear-api", "contributing")
]])

function decode_entities(text)
    text = replace(text, "&amp;" => "&", "&quot;" => "\"", "&#39;" => "'",
        "&lt;" => "<", "&gt;" => ">")
    return replace(text, r"&#(?:x[0-9a-fA-F]+|[0-9]+);" => token -> begin
        value = startswith(token, "&#x") ?
            parse(UInt32, token[4:end-1]; base=16) : parse(UInt32, token[3:end-1])
        string(Char(value))
    end)
end

function decode_percent(text)
    bytes = codeunits(text)
    decoded = UInt8[]
    i = 1
    while i <= length(bytes)
        if bytes[i] == UInt8('%') && i + 2 <= length(bytes)
            push!(decoded, parse(UInt8, String(bytes[i+1:i+2]); base=16))
            i += 3
        else
            push!(decoded, bytes[i])
            i += 1
        end
    end
    return String(decoded)
end

is_external(url) = startswith(url, "//") || occursin(r"^[A-Za-z][A-Za-z0-9+.-]*:", url)

function deployment_metadata(page, url)
    is_external(url) && return false
    target = normpath(joinpath(dirname(page), url))
    # Documenter adds these optional version-selector files only during deploydocs.
    return target in (joinpath(BUILD, "siteinfo.js"), normpath(joinpath(BUILD, "..", "versions.js")))
end

function destination(page, url)
    url = decode_entities(url)
    startswith(url, ORIGIN * PREFIX) && (url = url[length(ORIGIN)+1:end])
    is_external(url) && return nothing
    parts = split(url, '#'; limit=2)
    route = decode_percent(first(split(first(parts), '?'; limit=2)))
    fragment = length(parts) == 2 ? decode_percent(last(parts)) : ""
    if startswith(route, "/")
        startswith(route, PREFIX) || error("Root-relative URL escapes project prefix: $url")
        route = route[length(PREFIX)+1:end]
        target = joinpath(BUILD, route)
    else
        target = isempty(route) ? page : normpath(joinpath(dirname(page), route))
    end
    relative = relpath(target, BUILD)
    (relative == ".." || startswith(relative, "../")) &&
        error("Local URL escapes generated site: $url")
    isdir(target) && (target = joinpath(target, "index.html"))
    return target, fragment
end

isdir(BUILD) || error("Build the documentation first: julia --project=docs docs/make.jl")
pages = sort!([joinpath(root, name) for (root, _, files) in walkdir(BUILD)
    for name in files if endswith(name, ".html")])
anchors = Dict(page => Set(decode_entities(m[1]) for m in eachmatch(
    r"\bid=\"([^\"]*)\"", read(page, String))) for page in pages)
checked = 0
metadata = 0

@testset "Generated documentation at $PREFIX" begin
    @test Set(replace(relpath(page, BUILD), '\\' => '/') for page in pages) == EXPECTED_PAGES
    for page in pages
        html = read(page, String)
        relative = replace(relpath(page, BUILD), '\\' => '/')
        route = relative == "index.html" ? "" :
            endswith(relative, "/index.html") ? chop(relative; tail=10) : relative
        canonical = match(r"<link\b[^>]*rel=\"canonical\"[^>]*href=\"([^\"]+)\"", html)
        if relative != "search/index.html"
            @test !isnothing(canonical)
            if !isnothing(canonical)
                @test decode_entities(canonical[1]) == ORIGIN * PREFIX * route
            end
        end
        @test occursin("PortEmbedCertificates", html)
        for attribute in eachmatch(r"\b(?:href|src)=\"([^\"]*)\"", html)
            url = attribute[1]
            isempty(url) && continue
            repository_link = match(
                r"^https://github.com/CircuitDynamics/PortEmbedCertificates\.jl/(?:blob|edit)/[^/]+/([^#?]+)", url)
            if !isnothing(repository_link)
                @test isfile(joinpath(REPOSITORY_ROOT, decode_percent(repository_link[1])))
            end
            if deployment_metadata(page, url)
                global metadata += 1
                continue
            end
            resolved = destination(page, url)
            isnothing(resolved) && continue
            target, fragment = resolved
            @testset "$(relative): $(url)" begin
                @test isfile(target)
                if isfile(target) && !isempty(fragment) && endswith(target, ".html")
                    @test haskey(anchors, target) && fragment in anchors[target]
                end
            end
            global checked += 1
        end
    end
    for (root, _, files) in walkdir(joinpath(BUILD, "assets")), file in files
        endswith(file, ".css") || continue
        path = joinpath(root, file)
        for matched in eachmatch(r"url\(\s*[\"']?([^\"')]+)[\"']?\s*\)", read(path, String))
            url = strip(matched[1])
            (isempty(url) || startswith(url, "#") || is_external(url)) && continue
            resolved = destination(path, url)
            @test isfile(first(resolved))
            global checked += 1
        end
    end
    for asset in ("site.css", "logo.svg", "brand/portembed-favicon.ico",
                  "circulator-benchmark.svg", "circulator-uniform.svg",
                  "mismatched-load.svg", "noisy-rlc.svg", "nonlinear-embeddings.svg", "rlc-bandwidth-pulses.svg",
                  "rlc-fit-diagnostics.svg", "rlc-spacing-pulses.svg", "uniform-step.svg")
        @test isfile(joinpath(BUILD, "assets", asset))
    end
    @test !isfile(joinpath(BUILD, "Project.toml"))
    @test !isfile(joinpath(BUILD, "Manifest.toml"))
    @test !isfile(joinpath(BUILD, "make.jl"))
end

println("Validated $(length(pages)) HTML pages and $checked local links/assets at $PREFIX")
println("Recognized $metadata deploy-time Documenter version-selector script references.")
