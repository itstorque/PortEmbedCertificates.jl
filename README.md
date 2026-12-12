<p align="center">
  <img src="docs/src/assets/brand/portembed-logo-wordmark.svg" alt="PortEmbedCertificates" width="640">
</p>

# PortEmbedCertificates.jl

**Certified time-domain error bounds for S-parameter circuit simulations—built
as an add-on to
[CircuitDynamics.jl](https://github.com/CircuitDynamics/CircuitDynamics.jl).**

Embedding measured S-parameters in a time-domain simulation leaves an accuracy
question that a good fit alone cannot answer. A finite, noisy VNA sweep does
not uniquely determine the causal, all-frequency device response between
points, at DC or above the highest measured frequency. Fast step edges
excite out-of-band behavior and hidden lightly damped modes. Reactive or
mismatched terminations create reflected feedback that can amplify fit errors
negligible in a matched 50 Ω measurement. Enforcing causality or passivity is
valuable, and tight numerical tolerances help resolve the fitted model; none
alone bounds its discrepancy from actual hardware.

**CircuitDynamics owns fitting and production nominal transient simulation.**
PortEmbedCertificates addresses the remaining hardware-accuracy question
conditionally: it combines deterministic VNA error bounds with explicit,
independently justified physical-class evidence, such as passivity, DC
coverage, minimum damping and high-frequency residual roll-off. Directed-rounded
interval calculations bound complete-frequency residuals, their effect in the
coupled source/load circuit, nominal solver discrepancies and behavior between
time samples. The result is a **deterministic output ball** (or a componentwise
vector box) and the longest time prefix meeting the requested output
tolerance—or an explicit
refusal when the evidence or proof is insufficient.

**Scope:** circuits containing one or more measured S-parameter blocks in a
supported surrounding environment. Its component laws, values, initialization
and coupling are part of the certificate's premises. Standalone circuits
without an S-block are useful validation references, not a separate
general-purpose circuit-certification goal.

```text
measured S + justified physical priors → complete-frequency residual bounds
                                     → actual source/load embedding
CircuitDynamics nominal samples      → scalar center f(t) and radius g_err(t)

                              |y_physical(t) - f(t)| ≤ g_err(t)
```

- **Conditional and deterministic:** worst-case bounds cover every device
  satisfying the recorded assumptions, not a three-sigma interval or Monte
  Carlo spread. They cannot recover missing physics, rescue an inadequate fit
  or prove that the full physical assumption class is nonempty.
- **Conservative refusal:** failure means the requested accuracy was not
  proved—not that the hardware is unstable or the nominal simulation wrong.
- **Scope and architecture:** supported linear embeddings, restricted
  exact-delay cases, and an experimental native semilinear path with audited
  cubic or charge-free Shockley conductances. The CircuitDynamics
  constitutive-proof-IR branch additionally supports unknown smooth
  charge-free scalar laws without duplicate PEC equations. Arbitrary nonlinear
  devices,
  uncertain/general delays and hybrid switching are not covered. Linear
  centers use sample chords; the nonlinear path uses endpoint-Hermite
  reconstruction. Verified kernels are not a competing production simulator.

## Read in this order

[Documentation website](https://circuitdynamics.github.io/PortEmbedCertificates.jl/dev/) ·
[Local documentation build](docs/README.md)

| Guide | Purpose |
|---|---|
| [Methodology](docs/src/methodology.md) | From VNA data to voltage balls, with the circuit interpretation before the mathematics. |
| [Physical assumptions](docs/src/assumptions.md) | Evidence checklist, device-by-device table and family/direct-prior recipes. |
| [CircuitDynamics integration](docs/src/integration.md) | Source/load topology, native simulation and certification options. |
| [Larger linear networks](docs/src/linear-networks.md) | Verified RLC/controlled-source extraction, custom linear laws and several fitted blocks in one native solve. |
| [Nonlinear embeddings](docs/src/nonlinear-certification.md) | Audited conductance laws, scalar sector centering, endpoint-Hermite defects and hardware-conditional waveform tubes. |
| [Pulses and PWL sources](docs/src/waveforms.md) | Finite scalar schedules, jump sides and continuous-time error bounds. |
| [Multiple drives and outputs](docs/src/multiport.md) | Simultaneous constant sources and componentwise vector observables. |
| [Mathematical contract](docs/src/mathematics.md) | Norms, normalization, sufficient conditions and source-linked proof details. |
| [Delayed feedback](docs/src/delayed-feedback.md) | Exact common-delay scope, finite echoes and uncertainty norm triples. |
| [RLC experiments](docs/src/experiments.md) | End-to-end CircuitDynamics workflow and informative failures. |
| [Uniform steps](docs/src/uniform-step.md) | Why a persistent step need not cause an ever-growing model-error bound. |
| [Circulator](docs/src/circulator.md) | Nonreciprocal three-port with delayed, reflective/reactive loading. |
| [Capability map and development proposal](docs/src/development-proposal.md) | What can be simulated or certified, solver implications and prioritized next steps. |
| [Fit diagnostics](docs/src/rlc-fit.md) · [Bandwidth](docs/src/rlc-bandwidth-pulses.md) · [Spacing](docs/src/rlc-spacing-pulses.md) | Separate fit/numerical errors and study acquisition choices. |

## Install and reproduce

Development release; Julia 1.11 or newer. Both packages are currently
unregistered. For an existing checkout of this development branch:

```julia
using Pkg
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl")
Pkg.develop(path="/absolute/path/to/PortEmbedCertificates.jl")
```

For the examples, clone this repository and use its dedicated environment:

```sh
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
julia --project=examples examples/run_experiments.jl
```

The example environment pins its CircuitDynamics revision. Loading
CircuitDynamics activates the optional simulation adapter; the core
certificate calculations do not require it.

## A measured two-port in its actual circuit

This synthetic example obtains measurements from a CircuitDynamics RLC
netlist. On hardware, substitute calibrated measurements and independently
justified uncertainty/evidence; do not infer the component box from fit quality.

```julia
using CircuitDynamics, PortEmbedCertificates

frequency_hz = range(0.0, 40e9; length=2001)
network = sample_rlc_scattering(frequency_hz; R=5.0, L=2e-9, C=0.5e-12)
fit = vector_fit(network; parameter=:s, poles=2, passivity=false)
model = rational_scattering(fit)
data = ScatteringData(frequency_hz, network.s; radius=2e-4, z0=50.0)

priors = rlc_family_assumptions(model;
    R=(4.98, 5.02), L=(1.998e-9, 2.002e-9), C=(0.4995e-12, 0.5005e-12),
    sigma=1e10, provenance="specified topology and independent component bounds")
sc = certify_scattering(data, model, priors)
sc.status == :bounded || error(sc.reason)

times = range(0.0, 2e-9; length=501)
run = certify_circuitdynamics_step(sc, times;
    resistances=[50.0, 50.0], capacitances=zeros(2),
    source_port=1, output_port=2, source_voltage=0.2, tolerance=0.025)
nominal = run.simulation             # actual CircuitDynamics result and samples
trace = run.certificate              # physical + numerical + continuous errors

nominal.backend == :CircuitDynamics
trace.status in (:trusted, :partial) || error(trace.reason)
ball = output_ball(trace, trace.valid_until / 2)
ball.center                         # volts
ball.radius                         # volts, nonnegative
verify_certificate(trace)           # replays the mathematical checks
```

The source is a Thevenin voltage step; the output is port-2 voltage. The
adapter builds a real CircuitDynamics compiled S-block circuit, then passes
its scalar samples to the proof in the matching verified terminal environment.
It supports multiports and parallel R/C loads; the delayed overload inserts
native T-line arms for the supported common delay. See
[integration guide](docs/src/integration.md) for topology,
source and solver-option contracts. General environments also have an explicit
[wave-domain interface](docs/src/methodology.md#4-the-actual-circuit-matters);
matrix acceptance does not verify a circuit's physical reduction.
Embeddings retain their nominal model identity and ordered port references.
Mismatched, stale or modified reductions refuse certification and replay;
caller-derived reductions must explicitly declare their nominal model.

## Supported contracts

| Path | Scope |
|---|---|
| Rational `certify_step` | Proper real rational nominal multiport; correctly reduced linear environment; one scalar constant source step and scalar output; zero dynamic state/history. Strict stability, small-gain and feedthrough-loop witnesses are sufficient conditions. |
| Uniform step option | Same rational embedding, with additional independently justified shifted residual energy. Bounds physical model error for all `t ≥ 0`; a numerical trace still has a finite trusted grid. |
| `certify_waveform` | Finite scalar pulse/PWL schedules, reflective/reactive rational environments and scalar output. Separate one-sided jump balls; finite-energy feedback and inter-sample enclosures. [Guide](docs/src/waveforms.md). |
| `certify_multi_step` | Simultaneous constant vector drives and linear vector observables in a rational environment. Componentwise units, tolerances and output balls share one trusted prefix and one matrix residual. [Guide](docs/src/multiport.md). |
| Native linear-network adapters | Known R/L/C and E/F/G/H stamps, explicit ideal-transformer constraints, audited custom linear components, and separately certified fitted blocks. Verified joint index-one reduction; vector steps or scalar finite pulses. [Guide](docs/src/linear-networks.md). |
| `certify_matched_delay_step` | One exact common delay and a matched resistive two-port. Jump-aware shift of a core certificate. |
| `certify_delayed_feedback_step` | One exact **positive common output delay**, rational multiport nominal core and rational environment with verified stable factor witnesses. Finite-horizon echoes; no feedback contraction or all-time delayed-loop stability claim. |

Core data/model coordinates and CircuitDynamics fitting conversion use constant
positive **real power-wave** references, possibly unequal by port. Conversion
preserves each reference without renormalizing the fit. The legacy scalar-`z0`
`circuitdynamics_step` helper still requires equal references.
Measurements use **Hz**; analytic `response`, `sigma` and tail frequencies use
**rad/s** (damping rates are inverse seconds). See
[units and references](docs/src/methodology.md#units-and-power-waves).

Not supported: arbitrary or uncertain delays, nonlinear/time-varying
embeddings, unknown initial histories, higher-index circuit regularization,
automatic passivity inference, full Pick feasibility, or certification from
datasheet compression figures alone. Scalar waveform certification and
constant vector-step certification are separate paths; independently timed
multi-source PWL schedules are not yet covered.

## Interpret results, not just plots

| Result | Meaning |
|---|---|
| Scattering `:bounded` | Conditional complete-frequency residual bounds, not proof that the full physical assumption class is nonempty. |
| Trace `:trusted` | Every requested continuous-time segment meets the budget. |
| Trace `:partial` | Only `[0, valid_until]` meets it. |
| `:inconclusive` | A sufficient witness, evidence coverage or accuracy requirement failed; not proof of instability or a wrong nominal curve. |
| `:inconsistent` | A verified necessary measurement check contradicts an asserted physical property/reality condition. |
| `:unsupported` | The request is outside the proof contract, for example missing DC coverage. |

Malformed input, unverifiable algebraic elimination or resource exhaustion can
throw explicit errors. `output_ball` and `output_interval` refuse queries
outside the trusted prefix or after guarded proof data are changed. Passing
sampled oracle comparisons cannot override a failed proof.

![Delayed three-port validation example and conditional bands](docs/src/assets/circulator-benchmark.svg)

The [circulator guide](docs/src/circulator.md) explains the delayed target,
its error budget and the separate zero-delay control.
