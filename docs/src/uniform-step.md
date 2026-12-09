# Uniform step bounds

A constant step has energy proportional to elapsed time. An energy-based
proof can therefore grow even when a stable circuit settles.
The uniform method separates DC error from decaying transients, producing
a horizon-independent physical model-error bound.

## Additional evidence

The method requires a bound ``E_{\sigma_1}`` on the strictly proper
residual's Frobenius energy along ``\Re(s)=-\sigma_1``, with
``0<\sigma_1<\sigma``. This yields

```math
\gamma_\infty
=\eta+\frac{E_{\sigma_1}}{2\sqrt{\pi\sigma_1}}.
```

Physical-family helpers can derive the evidence using
`uniform_sigma=sigma1`. Direct evidence uses `ShiftedResidualBound`; see
[physical assumptions](assumptions.md#optional-evidence-for-uniform-steps).
Finite imaginary-axis samples alone do not establish this bound.

The [derivation](mathematics.md#41-optional-all-time-dctransient-bounds)
uses verified Lyapunov and observability witnesses, retaining nonnormal
transient amplification. It closes the transients around the unknown
physical DC equilibrium rather than treating persistent feedback error
as a finite-energy signal.

## Usage

```julia
bound = uniform_step_bound(embedding, sc; source_voltage=0.2)
bound.status == :bounded || error(bound.reason)
bound.values.model_error

trace = certify_step(embedding, sc, nominal.times;
    source_voltage=0.2, tolerance=0.025,
    centers=nominal.values, bound_method=:uniform)
```

Use the CircuitDynamics samples for the same nominal circuit.

| `bound_method` | Selection |
|---|---|
| `:auto` | Uniform when shifted-residual evidence is supplied; energy otherwise |
| `:uniform` | Require the uniform proof |
| `:energy` | Use the finite-energy proof |

A failed selected uniform proof does not fall back silently.

## Passive RC example

```sh
julia --project=examples examples/uniform_step.jl
```

![Energy and uniform bounds for the same physical RC circuit](assets/uniform-step.svg)

The one-port has ``S(s)=k/(1+s/p)`` with ``Z_0=50`` Ω and ``p=10^9`` s⁻¹.
Its physical realization is a series ``Z_0`` resistor followed by a parallel
branch,

```math
R_p=\frac{2Z_0k}{1-k},\qquad C_p=\frac{1}{2Z_0kp}.
```

A 0.2 V source drives it through 150 Ω. The nominal model uses ``k=0.5``;
the physical device uses ``k=0.51``. This deliberate bias leaves a nonzero
DC error. Independent priors specify ``k\in[0.509,0.511]``, a fixed pole,
``\sigma=5\times10^8`` and ``\sigma_1=2.5\times10^8`` s⁻¹.
The VNA fixture uses 2001 samples from DC to 2 GHz and matrix radius ``2\times10^{-4}``.

For a **5 mV** accuracy request and 0.05 ns output grid:

| Quantity | Result |
|---|---:|
| Energy proof's trusted prefix | 16.95 ns |
| Energy radius at 100 ns | 12.232371 mV |
| Uniform all-time physical model-error bound | 3.637285 mV |
| Maximum uniform plotted radius | 3.646078 mV |
| Uniform trusted horizon | 100 ns |
| Observed total physical/nominal difference | 1.342282 mV |

The energy envelope beyond its 5 mV prefix is displayed under a separate
20 mV certificate. CircuitDynamics supplies both panels' nominal centers;
an independent high-precision KCL solution validates the example.

## All-time bound versus finite trace

`uniform_step_bound` bounds physical model error without a horizon argument.
It does not store a numerical waveform: `output_ball(bound, t)` refuses.
Use `certify_step` for a numerical trace and query only its trusted prefix.

Numerical endpoint and inter-sample errors remain part of that finite trace.
An unresolved early transient can still prevent the requested accuracy.
The theorem supports rational multiport embeddings and the restricted
matched common-delay wrapper; it does not establish all-time stability for
the [delayed-feedback path](delayed-feedback.md).
