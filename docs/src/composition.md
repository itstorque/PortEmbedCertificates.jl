# Composing measured fitted blocks

`compose_scattering` combines **already certified** measured blocks into an
exact ordered direct sum. It does not merge VNA sweeps, interpolate between
different measurement grids, or manufacture a new `ScatteringData` object.
Every constituent is independently replayed before its bounds are consumed.
Failed or missing out-of-band evidence therefore cannot be hidden by another
block's successful certificate.

```julia
# left_certificate and right_certificate are existing measured-block results.
combined = compose_scattering(
    [left_certificate, right_certificate];
    labels=["left fixture", "right fixture"],
)
@assert verify_certificate(combined)
model = combined.model
```

The copied constituents in `combined.certificates` retain their own models,
measurement grids, full measured matrices, radii, ordered reference impedances,
physical priors, and provenance. The aggregate has **no synthetic `data` or
`assumptions` field**. It supports nonreciprocal blocks, static zero-state
blocks, unequal positive real references, different grids, and nested direct
sums. The references are concatenated, never renormalized implicitly.

`combined.labels` names the immediate blocks. `port_ranges` and `state_ranges`
give their contiguous locations in the concatenated realization; static blocks
have empty state ranges. `port_labels` and `state_labels` default to
`"block label:p1"` and `"block label:x1"`, etc. Optional keyword arguments of
those names supply flat ordered label lists instead. Each label list must have
the correct length and distinct nonblank strings.

## What is certified

For constituent nominal models ``\widehat S_i`` and residuals ``\Delta_i``,

```math
\widehat S = \operatorname{diag}(\widehat S_1,\ldots,\widehat S_N),
\qquad
\Delta = \operatorname{diag}(\Delta_1,\ldots,\Delta_N).
```

The realization matrices are block diagonal in block/state and block/port
order. This is an assertion that the measured blocks have no *unmodeled
cross-block* scattering. External coupling, shared sources, terminations, and
reflections belong in one surrounding environment; they need not be diagonal.
Coupling omitted from both the block evidence and the environment is not
covered by this theorem.

The deterministic bounds are

```math
\gamma_2 = \max_i\gamma_{2,i},\qquad
\gamma_{21} = \max_i\gamma_{21,i},\qquad
\eta = \max_i\eta_i.
```

For example, the strictly proper residual outputs obey
``\sum_i\|w_i(t)\|^2 \leq
(\max_i\gamma_{21,i})^2\sum_i\|a_i\|_{L^2}^2``.
This proves the stated ``L^2``-to-pointwise-vector bound without assuming
independence, decorrelation, or disjoint excitation times.

Each child DC bound uses its own DC measurement tube and verified nominal
response. Their maximum bounds the block-diagonal DC residual. No fictitious
common frequency grid is needed.

### Optional all-time step evidence

Uniform mode is enabled **only when every child supplies explicit shifted
residual evidence**. Let those shifts and Frobenius line-norm bounds be
``\sigma_{1,i}`` and ``E_i``. Composition uses

```math
\sigma_1 = \min_i\sigma_{1,i},\qquad
E = \sqrt{\sum_i E_i^2},\qquad
\sigma = \min_i\sigma_i.
```

The square/sum/square-root calculation is rounded outward. For a causal,
strictly proper residual impulse response, Plancherel identifies the squared
line norm with ``2\pi\int_0^\infty e^{2\sigma_1 t}\|h(t)\|_F^2\,dt``.
Moving each child's line inward to the common minimum shift cannot increase
that integral. Frobenius energies add exactly for a direct sum. Feedthrough
is excluded from this energy and remains bounded separately by ``\eta``.
The common shift still satisfies ``0<\sigma_1<\sigma``.

If even one child lacks shifted evidence, `:auto` uses finite-energy mode;
an explicit `:uniform` request is inconclusive rather than silently falling
back. The original per-block priors remain the evidence: composition does not
invent an aggregate high-frequency tail or a common physical shifted gain.

## One coupled environment and one residual proof

Pass `combined.model` to `embed_environment` or `embed_multi_environment`.
Then pass `combined` as the scattering evidence to `certify_step`,
`uniform_step_bound`, `certify_waveform`, or `certify_multi_step`.
The existing small-gain/feedthrough tests close the **whole** surrounding
feedback loop against the direct-sum residual. In particular, do not add
independent per-block output error balls after interconnecting their outputs.

Scalar PWL/jump-aware waveform certification remains finite horizon;
simultaneous vector steps retain their shared-residual semantics. Proof-side
nominal propagation is not a production simulator: production circuit
trajectories must still come from the native CircuitDynamics integration.
Exact-delay and delayed-feedback APIs remain concrete single-block APIs;
composing delayed evidence is outside this interface.

## Identity and replay

Composition copies its inputs. Changing an original input after composition
does not alter that stored evidence. Changing a *stored* constituent, its grid,
measurements, references, priors, bounds, ordering, labels, coordinate mappings,
or aggregate model invalidates the composite. Trace queries reject changed
identities; replay independently recertifies every constituent and rebuilds the
aggregate realization, mappings, bounds, and optional shifted evidence.
Labels are audit metadata bound to the proof, not evidence that a physical
connector was wired to the intended port.
