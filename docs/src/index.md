# PortEmbedCertificates.jl

**Certified time-domain error bounds for measured S-parameter circuits.**

```@raw html
<div class="docs-hero">
<p><strong>CircuitDynamics computes the nominal response.<br>
PortEmbedCertificates bounds its discrepancy from the physical circuit.</strong></p>
</div>
```

A finite, noisy VNA sweep leaves uncertainty between samples, near DC and
above the measurement band. Fast edges excite unmeasured dynamics, while
mismatched or reactive terminations can amplify model errors through
reflections. An accurate rational fit alone does not bound that loaded
time-domain response.

With deterministic measurement bounds and independently justified physical
priors, the package returns a scalar center ``f(t)``, an error radius
``g_{\mathrm{err}}(t)`` and a trusted time horizon:

```math
\left|y_{\mathrm{physical}}(t)-f(t)\right|
\leq g_{\mathrm{err}}(t),
\qquad 0\leq t\leq t_{\mathrm{valid}}.
```

The bound applies to every device satisfying the recorded assumptions.
It is a conditional worst-case enclosure, not a statistical confidence
interval. An inconclusive result means accuracy was not proved, not that
the circuit is unstable.

The target is a **circuit containing one or more measured S-parameter blocks**.
The surrounding components' laws, values, initialization and coupling remain
part of the proof. Certifying standalone circuits without an S-block is not
a separate product goal; such circuits may serve as validation references.

## Start here

| Goal | Guide |
|---|---|
| Run a complete example | [Getting started](getting-started.md) |
| Understand the error budget | [Methodology](methodology.md) |
| Select evidence for a measured device | [Physical assumptions](assumptions.md) |
| Connect a block to its source and loads | [CircuitDynamics integration](integration.md) |
| Use larger linear circuits or several fitted blocks | [Linear networks](linear-networks.md) |
| Add audited nonlinear conductance loads | [Nonlinear embeddings](nonlinear-certification.md) |
| Certify finite pulses or ramps | [Pulses and PWL sources](waveforms.md) |
| Combine drives or observe several quantities | [Multiple drives and outputs](multiport.md) |
| Check the theorems and their conditions | [Mathematical contract](mathematics.md) |
| Assess kinetic, thermal and switching models | [Nonlinear physical study](nonlinear-environments.md) (these dynamic-device admissions remain proposed) |
| Find constructors and options | [API reference](api.md) |

## Example: a loaded circulator

![Measured circulator fit, loaded responses and conditional error bounds](assets/circulator-benchmark.svg)

The [circulator example](circulator.md) includes nonreciprocity, exact
propagation delay and a reactive termination. The fitted CircuitDynamics
response is compared with an independent physical reference and its
conditional enclosure.

## Supported scope

| | Contract |
|---|---|
| Device | Proper real rational nominal multiport; constant positive real power-wave references, possibly unequal by port |
| Circuit | Supported linear embeddings and an experimental audited semilinear RLC class; zero initial storage and residual history |
| Excitation and output | Scalar step or finite pulse/PWL schedule; simultaneous constant vector steps with componentwise outputs |
| Delay | Restricted exact common-delay paths |
| Coverage | Continuous time over the trusted prefix, including numerical and interpolation errors |

The [semilinear path](nonlinear-certification.md) admits owned cubic and
charge-free Shockley conductances, plus unknown smooth charge-free scalar
laws when using the CircuitDynamics constitutive-proof-IR branch. Native and
proof evaluation then share one closed law graph. The path uses continuous
PWL sources and a verified explicit reduction. Its first native certificate
covers the full requested horizon or refuses; it does not automatically search
for a shorter prefix.
It is not an arbitrary nonlinear-netlist interface.

Nonlinear storage/internal-state devices, unknown histories and uncertain or
general mixed delays are not covered by that native adapter.
Independent vector PWL schedules remain unsupported by the existing linear
waveform adapter. The earlier [pulse studies](rlc-bandwidth-pulses.md) retain
their narrower example-local construction; use the [waveform API](waveforms.md)
for general scalar pulse certification.
