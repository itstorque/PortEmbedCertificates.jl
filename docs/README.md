# Building the documentation

From the repository root, using Julia 1.11 or newer:

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
julia --project=docs docs/check_links.jl
```

Serve `docs/build/` with a static HTTP server. The site uses directory-style
URLs; production is hosted under `/PortEmbedCertificates.jl/dev/`.

The manual and assets live in `docs/src/`; `docs/assets` is a compatibility
link for the example drivers. See [documentation maintenance](src/contributing.md)
for deployment and optional external link checks. Local builds do not deploy.
