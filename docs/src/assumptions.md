# Choosing physical assumptions

The element's name does not determine its certificate. A resonator, filter,
line or circulator can all have a nominal rational fit; a **physical waveform
ball** additionally needs evidence covering every admitted device, including
unmeasured behavior. Without that evidence, CircuitDynamics can still produce
a nominal simulation, but this package must not label it physically certified.

## Three evidence routes

| Independent knowledge | Interface | What remains conditional |
|---|---|---|
| Series-RL/shunt-C topology and positive component bounds | `rlc_family_assumptions` | Actual topology, box membership and coverage of relevant parasitics/omitted physics. |
| A proper finite-dimensional scattering realization family | `rational_family_assumptions(model, A, B, C, D; ...)` | Family membership and any independently asserted passivity/reciprocity. No RLC topology is required. |
| Global analytic, shifted-gain, feedthrough and residual-tail bounds | `ScatteringAssumptions` with `ResidualTail` | The supplied bounds apply to the real device. The physical operator need not itself be rational. |

`assumptions=nothing` is not an assumption-free route. With otherwise valid
data, `tail=nothing` yields `:inconclusive`. Even successful derived bounds do
not prove full consistency/nonemptiness of the physical family intersected
with all measurement tubes.

## Evidence checklist

- **Complex matrix tubes:** bound calibration, de-embedding, drift and
  repeatability as relevant. A matrix spectral-norm radius is not a per-entry
  noise standard deviation.
- **Coordinates and conditions:** fixed port order, constant positive real
  power-wave references, bias, temperature and magnetic conditions; a justified
  LTI operating range for the proposed excitation.
- **Damping and analyticity:** positive `sigma` and physical `shifted_bound`
  on `Re(s)>-sigma`. A good fit's stable poles do not establish the unknown
  device's margin.
- **Instantaneous and unmeasured dynamics:** `feedthrough_radius` bounds
  the physical-minus-nominal feedthrough, and the complete strictly proper
  residual tail starts no later than the measured-band endpoint.
- **Low frequencies, sources and initialization:** at least two samples
  including DC; zero dynamic initial state/RF prehistory; the declared
  step, [scalar pulse/PWL schedule](waveforms.md), or
  [simultaneous vector step](multiport.md), within its supported contract.
- **Provenance:** record the source and operating scope of the evidence.
  Required text is an audit trail, not a substitute for a physical argument.

The defaults matter: `ScatteringAssumptions` and
`rational_family_assumptions` default to `passive=true`, `reciprocal=false`.
Set `passive=false` explicitly for an active family. The RLC helper asserts
both properties from its stated topology. Passivity and reciprocity checks
are necessary-data rejection tests, not continuum property inference.

## Measurement diagnostics

```julia
report = diagnose_scattering(data;
    entries=[(2, 1)], passband=(1e9, 10e9))
report.certifying                    # false
report.grid
report.passivity
report.group_delay
```

Choose valid port indices and a passband in **Hz**.
Diagnostics are advisory, not physical priors:

| Diagnostic | Limitation |
|---|---|
| MAD noise estimate | Assumes independent equal-variance Gaussian components, uniform spacing and negligible curvature; excludes calibration bias. |
| Phase-slope delay | Adjacent phase is aliased modulo ``2\pi``; not a lower bound on causal transport time. |
| Last-octave roll-off | Describes the measured S, not the complete unmeasured residual. |
| Floating singular values | Flag candidates; verified rejection occurs in `certify_scattering`. |

With independently justified `sigma`, `residual_shifted_bound` and
`interpolation_budget`, supply all three to compare frequency spacing with
an advisory interpolation budget. The diagnostic never creates assumptions,
measurement radii or permission to strip a physical delay.

## Device-by-device guide

| Measured element | Useful independent evidence | Route and principal limitation |
|---|---|---|
| **Microstrip resonator** | Bounded modal frequencies, damping and couplings, with coverage of feed lines, higher modes, radiation and material effects; or direct global bounds. | A justified scattering family uses `rational_family_assumptions`. An equivalent RLC fit to one resonance is not an all-frequency physical enclosure. |
| **Lumped filter** | Known topology and bounded components, including relevant parasitics. | Derive the whole filter's scattering realization family. The special RLC helper is not a general filter compiler; uncertain netlist-to-family conversion is caller-supplied. |
| **Distributed microstrip, cavity or acoustic filter** | Bounded modes plus a justified omitted-mode/delay error, or direct global bounds. | A finite in-band modal fit alone is insufficient; some distributed elements do not meet the present rational-residual tail contract. |
| **Impedance-mismatched transmission line** | Length, propagation, loss, characteristic impedance and discontinuity bounds, plus a proof of the residual tail or a supported exact common-delay factorization. | Reflections are allowed but distributed delay cannot be erased by using a finite LC ladder. Its discrepancy from the actual line must also be covered. Mixed/uncertain delays are outside the current delay contract. |
| **Passive circulator or isolator** | Full multiport measurements/tubes, fixed bias and temperature, bounded dynamics and linear operating range. | Nonreciprocity is allowed; do not assert symmetry. Use the multiport environment. A terminated circulator requires the termination and its uncertainty; a two-port submatrix is not generally the terminated device. |
| **Active filter or amplifier** | A stable biased linear family or global bounds allowing gain, and an exact validity domain or separately justified modeling-error treatment. | Use `passive=false`; stability and feedback checks remain. No arbitrary nonlinear distortion or general weighted-amplifier theorem is provided. A scalar output guard checks only its stated variable. |

### High-Q devices

For a known second-order mode with pole real part `-omega0/(2Q)`, independent
bounds `omega0 ≥ omega_min` and `Q ≤ Q_max` suggest a candidate
`sigma < omega_min/(2Q_max)`. This does not cover other modes or establish
the shifted gain. Smaller damping margins enlarge the between-sample bound,
so narrow resonances generally need finer acquisition. Warm ring-down or
driven steady-state initial energy violates the zero-history contract.

### Ideal propagation is not a rational tail

A matched ideal line `S21(s)=exp(-s*tau)` is causal and passive and has
shifted magnitude `exp(sigma*tau)`. Nevertheless, for `tau>0` it has no
constant imaginary-axis high-frequency limit. Subtracting a proper rational
fit therefore does not leave the required constant-plus-decaying residual.
Constant attenuation does not fix that.

A real lossy line may have suitable asymptotic attenuation, but it must be
proved together with shifted analyticity. Alternatively, an independently
justified exact common-delay factorization can use the
[matched or finite-feedback delay path](delayed-feedback.md).
There is no automatic verified delay extraction or Padé-error certificate.

## Shared setup from measured S-parameters

This template uses a CircuitDynamics `Network`, for example from a measured
file. Every evidence variable below is caller-supplied, not inferred from
the file or the device name.

```julia
using CircuitDynamics, PortEmbedCertificates

z0 = real.(measured_S_params.z0[:, 1])
all(z -> isreal(z) && isfinite(real(z)) && real(z) > 0, measured_S_params.z0) ||
    error("References must be finite, positive and real")
all(references -> references == z0, eachcol(measured_S_params.z0)) ||
    error("Each port reference must be constant across frequency")
data = ScatteringData(measured_S_params.frequency.hz, measured_S_params.s;
    radius=measurement_radius, z0=z0)
fit = vector_fit(measured_S_params;
    parameter=:s, poles=fit_order, passivity=false)
model = rational_scattering(fit)
```

`passivity=false` concerns numerical fitting, not the physical assumption.
A verified shifted-stability check must still pass.
Raw arrays use `[output_port,input_port,frequency]`. Core data can carry
unequal per-port real references, but this convenience conversion cannot
silently replace them with their first entry.

## Recipe A: an independently bounded physical family

The caller supplies interval matrices in scattering-wave coordinates:

```text
x' = family.A*x + family.B*a
b  = family.C*x + family.D*a.
```

For `n` states and `m` ports the shapes are `n×n`, `n×m`, `m×n`, `m×m`.
Derive them from bounded physical circuit/modal equations, a validated
model or a separately justified set-membership procedure. This package does
not implement that identification procedure. Adding arbitrary percentage
intervals to `CircuitDynamics.state_space(fit)` does not prove physical
membership.

```julia
priors = rational_family_assumptions(
    model, family.A, family.B, family.C, family.D;
    sigma=sigma_bound, passive=true, reciprocal=false,
    provenance="documented physical realization family and omitted-physics coverage")
sc = certify_scattering(data, model, priors)
```

For example, independent knowledge of a **one-port**
`S(s)=k/(1+s*tau)` can supply:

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
priors = rational_family_assumptions(
    model, family.A, family.B, family.C, family.D;
    sigma=2e8, provenance="independently bounded one-port k/(1+s*tau)")
sc = certify_scattering(data, model, priors)
```

Here `data` and `model` must be matching **one-port** objects; this is not the
two-port RLC example. Interval arithmetic conservatively relaxes correlations
between repeated parameters.

The family helper verifies a common shifted gain/stability witness, bounds
feedthrough mismatch and constructs an infinite tail from Markov coefficients
and a Neumann remainder. Physical and nominal state dimensions may differ.
It does not prove the independently asserted passivity, discover hidden modes,
translate arbitrary physical parameters, or establish that a reduced EM model
covers its discretization and omitted-physics errors.

Broad boxes, poor scaling or excessive `sigma` can defeat the common witness;
failure raises `VerificationError`, not a physical instability verdict.
The derived tail can start high, and measurements must reach it.

For the known positive series-RL/shunt-C topology, use:

```julia
priors = rlc_family_assumptions(model;
    R=(4.98, 5.02), L=(1.998e-9, 2.002e-9), C=(0.4995e-12, 0.5005e-12),
    sigma=1e10, provenance="independent positive RLC component box")
```

## Recipe B: direct global bounds

```julia
priors = ScatteringAssumptions(
    sigma=sigma_bound,
    shifted_bound=M_sigma_bound,
    feedthrough_radius=eta_bound,
    tail=ResidualTail(C_tail_bound, p_tail, omega_ref;
        starts_at=omega_tail_start),
    passive=true, reciprocal=false,
    provenance="documented global physical and residual bounds")
sc = certify_scattering(data, model, priors)
```

All frequencies here are **angular** frequencies. The tail describes the
strictly proper **physical-minus-this-nominal residual**, not just the nominal
roll-off:

```text
norm(Delta(j*omega)-D_delta, 2)
    ≤ C_tail_bound/(1+omega/omega_ref)^p_tail
    for every omega ≥ omega_tail_start, with p_tail > 1/2.
```

Measurements must reach `omega_tail_start`. If there is no justified tail,
set `tail=nothing` and accept the inconclusive result rather than substitute
an observed slope or rational approximation's tail.

```@raw html
<a id="optional-evidence-for-uniform-steps"></a>
```

## Optional evidence for uniform steps

With `0 < sigma1 < sigma`, an independently justified

```text
integral(norm(Delta(-sigma1+j*omega)-D_delta, Frobenius)^2, omega=-Inf:Inf)
    ≤ E_sigma1^2
```

can be supplied as
`ShiftedResidualBound(sigma1, E_sigma1; provenance=...)` through
`ScatteringAssumptions(...; shifted_residual=...)`.
Family helpers can derive it with `uniform_sigma=sigma1`, using a verified
residual Gramian. Feedthrough is excluded and remains covered by `eta`.
This extra evidence is not inferred from the finite imaginary-axis sweep.
See [uniform steps](uniform-step.md).

## Next: certify the circuit, not just the element

Check `sc.status == :bounded`, then embed the actual source, every termination
and the selected physical output. Obtain CircuitDynamics nominal centers and
pass them to the supported trace certificate. Changing the environment
requires recertification. For the standard Thevenin/parallel-RC topology,
`terminal_environment` derives the wave reduction and
`certify_circuitdynamics_step` runs the matching CircuitDynamics simulation
before certification. See the
[adapter contracts](methodology.md#production-adapters) and
[working RLC workflow](getting-started.md#a-measured-two-port-in-its-actual-circuit).
