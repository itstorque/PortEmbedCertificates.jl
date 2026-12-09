# Documentation maintenance

## Local build

Run from the repository root with Julia 1.11 or newer:

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
julia --project=docs docs/check_links.jl
```

The build checks exported API documentation, doctests, internal links and
assets. Warnings fail the build. Serve `docs/build/` with a static HTTP server;
the generated site uses directory-style URLs.

| Location | Purpose |
|---|---|
| `docs/src/` | Manual and API pages |
| `docs/src/assets/` | Figures, branding and stylesheet |
| `docs/make.jl` | Navigation, HTML build and deployment |
| `docs/check_links.jl` | Generated-site link and asset validation |

Example drivers write through the compatibility link `docs/assets`.
The generated build and local dependency manifest are ignored.
For optional external HTTP checks, set `DOCS_LINKCHECK=true` when building.

## Deployment

Development URL:
**[www.itstorque.com/PortEmbedCertificates.jl/dev/](https://www.itstorque.com/PortEmbedCertificates.jl/dev/)**.

| Event | Action |
|---|---|
| Pull request or push to `main` | Build and validate |
| Push to `dev` | Publish `/dev/` |
| Release tag | Publish a versioned manual; update `stable` for stable releases |

Documenter maintains the versioned site on `gh-pages`; the workflow publishes
it through GitHub Pages Actions. Authentication uses `GITHUB_TOKEN`.
Pull-request previews are disabled.

### Repository setup

1. Enable GitHub Actions and allow the workflow's requested write permissions.
2. Set **Settings → Pages → Source → GitHub Actions**.
3. Allow the `dev` branch and release tags in the `github-pages` deployment
   environment's protection rules.

The project site inherits the user site's custom domain; no project `CNAME`
is needed. Hosting and DNS are configured separately from this repository.
See the [Documenter hosting guide](https://documenter.juliadocs.org/stable/man/hosting/)
for authentication and versioning.
