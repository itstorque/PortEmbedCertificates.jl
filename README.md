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

### Choosing assumptions for a measured element

The name of an element does not determine its certificate. A microstrip
resonator, filter, line, or circulator can all produce a nominal rational
S-block fit; **whether that fit has a certified physical error ball depends on
the evidence supplied for the element**.

There are three current routes:

| What you independently know | How to supply it | What remains conditional |
|---|---|---|
| This specific series-RL/shunt-C topology and component bounds | `rlc_family_assumptions` | The physical device really has that topology and lies within the specified component box. |
| A finite-dimensional scattering state-space family enclosing the device | `rational_family_assumptions(model, A, B, C, D; sigma, provenance, ...)` | Family membership, omitted-physics coverage, and any asserted passivity. No RLC topology is required. |
| Analytic/damping, shifted-gain, feedthrough and complete residual-tail bounds, without a finite-dimensional physical model | Construct `ScatteringAssumptions` and `ResidualTail` directly | Those supplied global bounds apply to the real device. The device itself need not be exactly rational if it satisfies them. |

With only finite-band samples, passivity, or a qualitative element description,
you can run a nominal simulation, but there is not enough evidence for the
current physical waveform certificate. `assumptions=nothing` is not currently
an accepted argument. An assumptions object with no tail yields
`:inconclusive`, not an assumption-free error ball.

#### Evidence required by all routes

- **Measurement tubes:** deterministic bounds for the complete complex
  scattering matrix, including calibration, fixture removal/de-embedding,
  drift and repeatability where relevant. A per-entry error specification is
  not automatically the same as the matrix spectral-norm radius accepted by
  `ScatteringData`; convert it conservatively.
- **Port and operating conditions:** matching port order, wave convention and
  constant positive real reference impedances; fixed bias, temperature,
  magnetic field and other conditions as appropriate; LTI validity over the
  proposed excitation. Reciprocity is not required.
- **Damping and analytic behavior:** a justified positive `sigma` and a bound
  `shifted_bound` on `Re(s) > -sigma`. A good fit's pole locations alone do not
  establish these bounds for the unknown physical element.
- **Complete high-frequency evidence:** a feedthrough difference bound and a
  tail for the *strictly proper residual*, starting no later than the end of
  the measured band. `ResidualTail` describes the error relative to this
  particular nominal model, not just the nominal model's own roll-off.
- **Low-frequency coverage and initialization:** the current implementation
  requires a DC sample, zero dynamic initial state/RF prehistory, and a
  constant step drive. Most bandpass VNA sweeps do not include DC. A justified
  bounded DC value may be supplied as an additional datum, but an extrapolated
  point cannot silently be treated as an exact measurement.

`passive=true` asserts passive scattering and enables necessary data-rejection
checks; it does not prove continuum passivity or reciprocity.

#### Device-by-device guide

| Measured element | A useful assumption set | How it enters this solver / principal limitation | Example after the shared `measured_S_params` setup below |
|---|---|---|---|
| **Microstrip resonator** | A bounded modal/coupled-mode model with damping and coupling ranges, plus verified coverage of feed lines, higher modes, radiation and material effects; or direct global analytic/residual-tail bounds. | A justified finite-state scattering family can use `rational_family_assumptions`. An equivalent RLC fit to one resonance is not an all-frequency physical enclosure. Unmodeled propagation and higher resonances must be covered, not discarded. | `sc = certify_family(data, model, resonator_box; sigma=sigma_res, provenance="bounded resonator modes and omitted-physics coverage")` |
| **Lumped filter** | Known topology and bounded components, converted into a proper scattering realization family; include relevant parasitics or separately bound their contribution. | Use `rational_family_assumptions` for the whole filter, not the special three-component RLC helper. The family and fit may have different state dimensions. The current package does not automatically compile arbitrary uncertain netlists into interval families. | `sc = certify_family(data, model, filter_box; sigma=sigma_filter, provenance="filter topology, component tolerances and parasitics")` |
| **Distributed microstrip, cavity or acoustic filter** | Bounded modes plus a justified omitted-mode/delay error, or direct global operator priors. | Nominal rational fitting is possible, but a finite in-band modal fit is not by itself a complete physical family. Some distributed elements do not satisfy the present high-frequency-tail contract. | `sc = certify_scattering(data, model, distributed_priors)`; construct `distributed_priors` using the direct-bounds recipe below, only if its global conditions are justified. |
| **Impedance-mismatched transmission line** | Bounds on length, propagation, loss, characteristic impedance and discontinuities, with a proof that the resulting residual obeys the required tail. | Mismatch/reflections are allowed and affect the feedback bound, but matching the port count does not resolve distributed delay. A finite LC ladder is a physical certificate only if its discrepancy from the actual line is also covered. See the delay caveat below. | `sc = certify_scattering(data, model, line_priors)` when justified; the no-tail recipe below deliberately returns `:inconclusive` for a delay-only prior. |
| **Passive circulator or isolator** | The full multiport S matrix, deterministic uncertainty, fixed bias/temperature and linear operating range, plus a bounded dynamical family or direct global priors. | Nonreciprocity is allowed: do not impose `S == transpose(S)`. Use the general multiport matrix embedding. The convenience TD adapter is two-port only. For an isolator modeled as a terminated circulator, include the termination and its uncertainty; a two-port submatrix alone is not generally that terminated network. | `sc = certify_family(data, model, circulator_box; sigma=sigma_circ, provenance="full nonreciprocal scattering family at specified bias")`; use the multiport environment recipe below. |
| **Active filter or amplifier** | A stable linear dynamical family or direct bounds allowing gain, and an independently justified exact validity domain or additional modeling-error bound. | `passive=false` disables passive-data rejection, not stability or small-gain verification. General weighted-amplifier certification and arbitrary nonlinear distortion bounds are not implemented. An output-domain guard is useful only when that output actually defines the supplied validity condition. | `sc = certify_family(data, model, amplifier_box; sigma=sigma_amp, passive=false, provenance="stable biased small-signal family")`; a justified validity guard is still required if linearity is only local. |

#### Shared setup from `measured_S_params`

In the examples, `measured_S_params` is a CircuitDynamics `Network`, such as
one loaded from a Touchstone file. If you have a raw complex array instead,
first construct `Network(Frequency(frequency_hz), s_array; z0=reference)`.
The array layout is `[output_port, input_port, frequency]`.

The following is a **template using your supplied data and evidence**, not a
claim that the device-specific boxes below can be obtained from the file alone.
`measurement_radius` is your scalar or per-frequency deterministic matrix-norm
error bound; `fit_order` is your chosen nominal pole count.

```julia
using CircuitDynamics, PortEmbedCertificates

# These convenience fitting/conversion calls require equal, constant real
# references at every port and frequency.
z0 = real(measured_S_params.z0[1, 1])
all(z -> z == z0, measured_S_params.z0) ||
    error("This example requires equal, constant real port references")

data = ScatteringData(
    measured_S_params.frequency.hz, measured_S_params.s;
    radius=measurement_radius, z0=z0,
)
fit = vector_fit(measured_S_params;
    parameter=:s, poles=fit_order, passivity=false)
model = rational_scattering(fit)
```

`passivity=false` here only avoids treating the fitter's numerical passivity
processing as a physical proof. Passive-device assumptions are specified
separately. The resulting fit still has to pass the certificate's verified
shifted-stability checks. Data without DC need justified low-frequency
augmentation before certification; the setup does not invent it.

**Family recipe (resonator, filter, circulator or active device):**

```julia
# README-only convenience helper, not an exported package function.
# family is a caller-supplied NamedTuple (; A, B, C, D) of interval matrices
# in scattering-wave coordinates.
function certify_family(data, model, family;
                        sigma, provenance, passive=true)
    assumptions = rational_family_assumptions(
        model, family.A, family.B, family.C, family.D;
        sigma=sigma, provenance=provenance, passive=passive,
    )
    certify_scattering(data, model, assumptions)
end
```

`resonator_box`, `filter_box`, `circulator_box` and `amplifier_box` in the
table are names for your independently justified families, not built-in
constructors. Their `sigma_*` values are your proposed positive damping
margins, checked against those families. The helper does not turn a truncated
modal approximation into a family covering an unbounded distributed remainder.

**Where do `family.A`, `family.B`, `family.C`, and `family.D` come from?**
They describe independently bounded physical dynamics, not matrices that the
package automatically recovers from `measured_S_params`:

```text
x' = family.A*x + family.B*a
b  = family.C*x + family.D*a
```

For `n` internal states and `m` ports their sizes are `n x n`, `n x m`,
`m x n`, and `m x m`. Derive them from physical circuit/modal equations with
bounded parameters, a validated simulation model, or a separately justified
set-membership identification procedure. The latter is not implemented here.

For example, if independent device knowledge establishes a one-port
scattering law `S(s) = k/(1 + s*tau)` with the following parameter bounds:

```julia
using IntervalArithmetic

tau = interval(0.9e-9, 1.1e-9)
k = interval(0.75, 0.85)
family = (
    A=fill(-1/tau, 1, 1),
    B=fill(1/tau, 1, 1),
    C=fill(k, 1, 1),
    D=fill(interval(0.0), 1, 1),
)
sc = certify_family(data, model, family;
    sigma=2e8, provenance="one-port k/(1+s*tau), independently bounded k and tau")
```

Here `data` and `model` must come from matching **one-port** measurements; this
is a different example from the two-port RLC demonstration. The family is
valid because of the stated physical model and bounds, not because a fitted
response happens to resemble a low-pass. Interval arithmetic conservatively
discards correlations between repeated parameters.

By contrast, `CircuitDynamics.state_space(fit)` gives the **nominal** matrices
of one fitted model. Adding arbitrary percentage intervals to those
coefficients does not establish a physical family: state coordinates are
nonunique, and missing modes/delays need not lie inside those intervals. If
all you have is an S-parameter file, you do not automatically have a justified
`family`; you need additional physical evidence or the direct global bounds
below.

**Direct-bounds recipe (including nonrational elements that satisfy it):**

```julia
# Each *_bound, frequency and exponent below is supplied with physical
# justification; none is computed from the element name or fit error alone.
distributed_priors = ScatteringAssumptions(
    sigma=sigma_bound,
    shifted_bound=M_sigma_bound,
    feedthrough_radius=eta_bound,
    tail=ResidualTail(C_tail_bound, p_tail, omega_ref;
                      starts_at=omega_tail_start),
    passive=true,
    provenance="documented global distributed-device and residual bounds",
)
sc = certify_scattering(data, model, distributed_priors)
```

For a line satisfying the same contract, construct `line_priors` with the
line's own justified values instead. Frequencies in `ResidualTail` are in
rad/s, `p_tail` must exceed `1/2`, and measurements must reach
`omega_tail_start`. For an ideal delay with **no** admissible decaying residual
tail, represent the missing evidence honestly:

```julia
line_priors = ScatteringAssumptions(
    sigma=sigma_bound, shifted_bound=M_sigma_bound,
    tail=nothing, provenance="bounded delay, but no decaying residual tail",
)
sc = certify_scattering(data, model, line_priors)  # :inconclusive for valid data
```

Do not substitute a rational approximation's tail for the physical line's
missing tail. This path does not certify the ideal delay.

**Turn `sc` into a physical output ball:**

For a two-port element with resistive terminations:

```julia
sc.status == :bounded || error(sc.reason)
embedding = resistive_embedding(model;
    source_resistance=Rs, load_resistance=RL)
nominal = circuitdynamics_step(model, times;
    source_voltage=Vstep, source_resistance=Rs, load_resistance=RL, z0=z0)
trace = certify_step(embedding, sc, times;
    source_voltage=Vstep, tolerance=output_tolerance,
    centers=nominal.values)
trace.status in (:trusted, :partial) || error(trace.reason)
ball = output_ball(trace, query_time)  # query_time must be in the trusted prefix
```

`Rs`, `RL`, `Vstep`, `times` (in seconds), `output_tolerance` and `query_time`
are the circuit/accuracy request you supply. The scalar output is port-2
voltage; the same block connected to a different load must be certified again.

For a three-port circulator, another multiport, or a dynamic/reactive
environment, supply the environment matrices in the wave-domain form in
[General LE embedding](#general-le-embedding):

```julia
sc.status == :bounded || error(sc.reason)
# environment = (; A_le, B_b, B_u, C_a, D_b, D_u, L_y, J_y, K_a, K_b)
# describes the actual source, all terminations and the selected scalar output.
embedding = embed_environment(model; environment...)
trace = certify_step(embedding, sc, times;
    source_voltage=Vstep, tolerance=output_tolerance)
# Without external centers, validated nominal midpoints define the center.
trace.status in (:trusted, :partial) || error(trace.reason)
ball = output_ball(trace, query_time)
```

The environment is caller-supplied; there is no automatic arbitrary-circuit
or three-port TD adapter hidden in this recipe. For an active element with an
exact validity domain defined by this scalar output, additionally pass
`output_limit=verified_output_limit` to `certify_step`. If the validity domain
is defined by incident power or another quantity, this scalar output guard
does not check it automatically.

**High-Q resonators need especially careful damping evidence.** For a known
second-order resonance with pole real part `-omega0/(2Q)`, a proposed `sigma`
must be smaller than the least damping allowed by the frequency/Q bounds.
For example, bounded `omega0 >= omega_min` and `Q <= Q_max` suggest
`sigma < omega_min/(2Q_max)` for that mode. This is not a proof for other
unmeasured modes or port-loading conditions, nor does it provide the shifted
gain bound by itself. A smaller damping margin makes the inter-sample error
bound larger, so narrow resonances generally need finer frequency sampling.
Warm ring-down or driven steady-state initial energy also violates the current
zero-history contract unless treated separately.

**A pure delay is an important unsupported tail case.** For example, a matched
line with `S21(s) = exp(-s*tau)` is causal and passive and has a finite shifted
bound `exp(sigma*tau)`. Nevertheless, its imaginary-axis response has no
constant high-frequency limit. A rational model's strictly proper part tends
to zero, so it cannot produce the required decaying residual tail for that
ideal line. Constant attenuation does not fix this. A mismatched line can
add repeated delayed reflections without removing the problem.

A real lossy line may have enough asymptotic attenuation, but this must be
established together with the required shifted analyticity; it is not implied
by the word "lossy". Current code has no delay extraction, verified Padé
remainder, or delay-aware certificate path. Such an element can be simulated
nominally, but must not be certified using an unjustified small rational tail.

#### What `rational_family_assumptions` does and does not establish

The supplied matrices describe scattering waves:

```text
x' = A*x + B*a
b  = C*x + D*a
```

They must enclose a physical family, not just an error bar drawn around a
vector fit. For example, manufacturing tolerances can define interval modal
frequencies, damping rates and couplings, which can then be propagated into
these matrices with interval arithmetic. A reduced EM model needs an
independently justified reduction/discretization-error treatment; mesh
convergence or the spread of bootstrap fits alone is not a deterministic
global enclosure.

The helper verifies a common shifted stability/gain witness, bounds
feedthrough mismatch, and derives an infinite residual tail from the family
and nominal realization. It does not discover omitted modes, automatically
translate physical parameters, prove device-family membership, or prove the
asserted passivity. Entrywise interval matrices lose parameter correlations,
which can widen bounds or prevent a common witness from being found.

The derived tail has a conservative starting frequency; measurements must
reach it. Poor state scaling, broad parameter ranges or excessive requested
`sigma` may make the proof fail. A failed family witness currently raises
`VerificationError`; it does not establish physical instability.

### How an element's uncertainty reaches the output interval

Once an admissible element description is supplied, the steps are the same
for every topology:

1. **Fit the nominal S block** used for the simulated center. Physical
   assumptions are not inferred merely from that fit.
2. **Bound the residual over all frequencies.** Measurement tubes plus
   analyticity bound the gaps between samples; the supplied/derived tail
   covers the unmeasured high frequencies. This produces `gamma2`,
   `gamma21` and a feedthrough bound.
3. **Embed the block in its actual environment.** Port maps and terminations
   determine the uncertainty injection and feedback sensitivity. Reactive or
   mismatched loads can amplify error and change the trust decision; the same
   measured element need not have the same certificate in two circuits.
4. **Verify the loop and propagate uncertainty.** Algebraic well-posedness,
   nominal stability and small-gain checks precede Gramian/energy bounds on
   the physical output, including direct feedthrough.
5. **Add numerical and interpolation errors.** The result bounds the
   physical output around a scalar, piecewise-linear center, not just the
   fitted model around an exact solution of itself.
6. **Apply the requested accuracy and validity guards.** Return the longest
   proved prefix, or refuse a trusted ball if the evidence/tests do not pass.

Thus a trusted result means "every element satisfying these recorded
assumptions produces an output in this ball in this environment", not
"every element of this type is accurately represented by this fit".

The general embedding handles `m` ports but currently one scalar source and
one scalar physical output per trace. The convenience CircuitDynamics TD path
remains a two-port block with resistive terminations; arbitrary multiport
assemblies require user-supplied wave-domain environment matrices. The
published numerical examples validate the stated RLC cases, not every device
class in the guide above.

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
