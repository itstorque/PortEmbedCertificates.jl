# PortEmbedCertificates.jl

An experimental **conditional waveform-certification layer** for
[CircuitDynamics.jl](https://github.com/itstorque/CircuitDynamics.jl).

The output is a scalar simulated center plus a rigorously bounded error ball:

```text
y(t) in f(t) + [-g_err(t), g_err(t)]
```

The package checks continuous-time segments, not just plotted samples. It
returns the longest prefix meeting a requested absolute accuracy and refuses
trusted-output queries outside it.

**Important:** finite noisy S-parameter measurements cannot prove unknown
damping, out-of-band behavior, absence of hidden modes, or linearity. Trust is
conditional on explicit physical priors and bounded measurement errors. The
package does not silently estimate these assumptions from a fit.

## Current scope

- Proper, real, stable rational multiport scattering models with constant
  positive real references.
- General linear wave-domain LE environments through `embed_environment`, or
  explicit linear `Embedding` matrices with verified reconstruction.
- A convenience adapter for a two-port with source/load resistors.
- Zero dynamic initial state and zero RF prehistory; a constant source step.
- Physical voltage outputs including instantaneous uncertainty feedthrough.
- Directed-rounded interval residual bounds, strict Lyapunov/KYP checks,
  validated matrix exponentials, and continuous interpolation-error bounds.
- Optional CircuitDynamics measurement, vector fitting, and actual compiled
  S-block transient simulation. It does not replace CircuitDynamics' solver.

This is **not** a general validated nonlinear DAE solver, a full
Nevanlinna-Pick feasibility solver, an unconditional physical-stability test, or
a datasheet compression-certification tool. A supplied LE reduction must be a
correct linear index-1 model; higher-index circuits are not regularized.

## Install

Julia 1.11 or newer; tested with Julia 1.11.1 and IntervalArithmetic 1.0.14.
This package and CircuitDynamics are currently unregistered.

```julia
using Pkg
Pkg.add(url="https://github.com/itstorque/PortEmbedCertificates.jl")
Pkg.add(url="https://github.com/itstorque/CircuitDynamics.jl")
```

For the reproducible experiments, clone this repository and run:

```sh
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
julia --project=examples examples/run_experiments.jl
```

The examples pin a tested public CircuitDynamics commit. The core package
depends only on IntervalArithmetic, LinearAlgebra and SHA; CircuitDynamics is
a weak dependency and activates the extension when loaded.

## Example

```julia
using CircuitDynamics, PortEmbedCertificates

frequencies = range(0.0, 40e9; length=2001)  # Hz, including DC
network = sample_rlc_scattering(frequencies; R=5.0, L=2e-9, C=0.5e-12)
fit = vector_fit(network; poles=2, passivity=false)
model = rational_scattering(fit)
data = ScatteringData(frequencies, network.s; radius=2e-4, z0=50.0)

# Independently known component tolerances, not inferred from the noisy samples.
assumptions = rlc_family_assumptions(model;
    R=(4.98,5.02), L=(1.998e-9,2.002e-9), C=(0.4995e-12,0.5005e-12),
    sigma=1e10, provenance="positive RLC component box from component specifications")

certificate = certify_scattering(data, model, assumptions)
embedding = resistive_embedding(model; source_resistance=50.0, load_resistance=50.0)
times = range(0.0, 2e-9; length=501)
nominal = circuitdynamics_step(model, times; source_voltage=0.2)
trace = certify_step(embedding, certificate, times;
    source_voltage=0.2, tolerance=0.025, centers=nominal.values)

trace.status in (:trusted, :partial) || error(trace.reason)
trace.valid_until                    # seconds: proved accuracy horizon
ball = output_ball(trace, trace.valid_until/2)
ball.center                          # scalar f(t), volts
ball.radius                          # nonnegative g_err(t), volts
output_interval(trace, trace.valid_until/2)
verify_certificate(trace)            # recomputes the interval proof
```

`run_experiments.jl` adds bounded complex VNA noise, fits the measurements,
compares compiled S-block TD with an independent RLC oracle, and demonstrates
both trusted and rejected cases. See [experiment results](docs/experiments.md).

## Status and failure semantics

| Status | Meaning |
|---|---|
| `:trusted` | Every segment on the requested horizon meets the accuracy and optional validity-domain limits, conditional on the recorded assumptions. |
| `:partial` | Only `[0, valid_until]` is certified to those requirements. |
| `:inconclusive` | A sufficient proof, bandwidth/tail cover, or accuracy requirement failed. It does **not** prove the physical circuit unstable or the numerical curve wrong. |
| `:inconsistent` | A verified necessary passivity/reality check contradicts a measurement tube. |
| `:unsupported` | The supported proof contract does not cover the request, such as a missing DC sample. |

Malformed input throws an explicit error. `output_ball`/`output_interval` throw
`UntrustedTimeError` after the certified prefix or if certificate inputs/results
have been modified. A failed certificate is never replaced with a nominal
curve marked as trusted.

`ScatteringCertificate.status == :bounded` means conditional operator bounds,
**not** proved full physical-class nonemptiness. The initial release performs
necessary measurement checks but does not solve the full Pick problem.

## Physical assumptions

`ScatteringAssumptions` records:

1. Real-conjugate symmetry, causality and bounded analyticity on
   `Re(s) > -sigma`, with a supplied shifted norm bound.
2. Deterministic spectral-norm measurement tubes. A noise standard deviation
   alone is not such a bound.
3. Optional passive scattering behavior on the imaginary axis.
4. A feedthrough-error bound and a complete infinite residual tail.
5. Mandatory provenance describing where the physical evidence came from.

Use `rational_family_assumptions` to derive shifted-gain and residual-tail
priors from an interval state-space family. Nominal and family state dimensions
may differ. `rlc_family_assumptions` specializes this to a positive
series-RL/shunt-C component box. The assertion that the actual device belongs
to the box remains explicit.

Alternatively supply `ResidualTail` directly. A small tail must be independently
justified; a decaying nominal fit does not establish it.

An optional `output_limit` is a **supplied exact linear-validity domain**. The
guard checks the entire output tube against that limit and can shorten the
trusted prefix. A datasheet `P1dB` value is not an exact validity model.

## General LE embedding

The reusable environment interface is

```text
x_le' = A_le*x_le + B_b*b + B_u*u
a     = C_a*x_le + D_b*b + D_u*u
y     = L_y*x_le + J_y*u + K_a*a + K_b*b
```

`embed_environment` couples this to the nominal scattering realization,
preserves residual-wave injection, verifies algebraic elimination, and
reconstructs a scalar physical output. Multiple ports and dynamic LE states
are supported by this matrix interface.

The convenience CircuitDynamics adapter currently compiles one two-port block
with resistive source/load terminations. Automatic residual-channel extraction
from arbitrary CircuitDynamics model assemblies is future work.

## Proof and limitations

See [the mathematical contract](docs/mathematics.md) for the theorem,
normalization, tail construction, and numerical-verification details.

Conservative intervals can be much wider than the observed simulation error.
Insufficient evidence must cause rejection, even when a particular nominal
curve happens to look correct. False physical priors cannot in general be
detected from finite-band data.

Unit tests have been run locally and intentionally are not published in this
initial repository snapshot. The reproducible experiment drivers and results
are included.
