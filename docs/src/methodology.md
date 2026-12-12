# Methodology

Certification answers a circuit-level question: **how far can the physical
output be from the nominal simulation, given the measurements and physical
evidence?** It does not replace rational fitting or transient integration.

```text
Measured S + physical priors → complete-frequency residual bounds
                            → coupled source/load embedding
CircuitDynamics samples     → nominal center + certified error radius
```

The result covers every admissible causal real LTI device. Hardware coverage
therefore depends on the validity of the supplied priors. The package checks
necessary consistency conditions but does not prove that the full assumption
class is nonempty.

## 1. Define measurement uncertainty

At sample `k`, the input contract is

```math
\left\|S_{\mathrm{physical}}(j2\pi f_k)-S_{\mathrm{measured},k}\right\|_2
\leq r_k.
```

The radius bounds the spectral norm of the **whole complex matrix**.
For an ``m\times m`` matrix with deterministic entrywise errors at most ``e``,
the Frobenius estimate gives the valid radius ``me``. A noise standard
deviation is not a deterministic radius.

The data must contain at least two strictly increasing frequencies including
DC. A justified bounded DC datum may supplement a bandpass sweep; fitted
extrapolation is not a measurement.

```@raw html
<a id="units-and-power-waves"></a>
```

### Units and power waves

| Quantity | Unit or convention |
|---|---|
| `ScatteringData.frequency_hz`, CircuitDynamics `Frequency` | Hz |
| `response(model, omega)`, tail angular frequencies | rad/s |
| `sigma`, `uniform_sigma` | Inverse seconds |
| Measurement array | `[output_port, input_port, frequency]` |
| Port reference | Constant real ``Z_i>0``; current directed into the device |

Normalized waves satisfy

```math
a_i=\frac{v_i+Z_i i_i}{2\sqrt{Z_i}},\qquad
b_i=\frac{v_i-Z_i i_i}{2\sqrt{Z_i}},\qquad
v_i=\sqrt{Z_i}(a_i+b_i).
```

The core supports unequal positive real references. Complex, uncertain or
frequency-dependent references are unsupported.
`renormalize_scattering` transports the measurement tube, not a fit or its
physical priors: refit and re-establish the global bounds after renormalizing.

## 2. Separate the fit from the physical class

The nominal model is a proper real rational block,
``S_0(s)=C_0(sI-A_0)^{-1}B_0+D_0``. Its stored coefficients define the nominal
system exactly; its discrepancy from hardware is ``\Delta=S-S_0``.

Independent evidence must cover damping, feedthrough and unmeasured dynamics.
Use an [RLC box, rational physical family or direct global bounds](assumptions.md).
Stable fit poles and low RMS error do not establish these properties for
the unknown device. Passivity and reciprocity are physical assertions;
measurement checks can reject contradictions, not infer continuum properties.

## 3. Bound the complete residual

Write ``\Delta=D_\Delta+\widetilde{\Delta}``. Three regions must be covered:

| Region | Evidence |
|---|---|
| Measured frequencies | Nominal-to-measurement residual plus the measurement tube |
| Between samples | Cauchy derivative bound from the analytic strip and shifted gain |
| Beyond the sweep | Complete strictly proper residual tail, overlapping the measured band |

The resulting `ScatteringCertificate` retains three operator bounds:

| Field | Role |
|---|---|
| `gamma2` | Induced ``L^2`` gain of the full residual |
| `gamma21` | ``L^2\to L^\infty`` gain of its strictly proper part |
| `eta` | Instantaneous feedthrough-error norm |

Feedthrough is kept separate because an instantaneous error cannot be bounded
pointwise from input energy alone. The
[mathematical contract](mathematics.md#1-from-noisy-data-to-complete-frequency-residual-bounds)
gives the formulas and normalization.

```@raw html
<a id="4-the-actual-circuit-matters"></a>
```

## 4. Include the source and loads

Reflections change the sensitivity of the loaded output to ``\Delta``.
For a general linear wave environment,

```text
x_le' = A_le*x_le + B_b*b + B_u*u
a     = C_a*x_le + D_b*b + D_u*u
y     = L_y*x_le + J_y*u + K_a*a + K_b*b.
```

The rational path verifies instantaneous-loop elimination, nominal stability,
energy small gain and pointwise feedthrough closure. A failed sufficient
witness is inconclusive, not proof of instability. The
[exact-delay path](delayed-feedback.md) instead uses finitely many causal
echoes over a finite horizon.

The environment must use the model's port order and power-wave references.
For raw, caller-supplied matrices, the physical reduction remains the caller's
responsibility; dimensions alone do not establish a valid circuit reduction.
The [linear-network interface](linear-networks.md) instead verifies native
primitive/custom stamps and the joint descriptor reduction within its
explicitly supported circuit class.

```@raw html
<a id="production-adapters"></a>
```

### Production adapters

Use [CircuitDynamics integration](integration.md) to construct the nominal
MNA circuit and its matching verified terminal environment.
`certify_circuitdynamics_step` returns both the actual simulation and its
certificate. For custom environments, pass the paired simulator times and
values to the corresponding lower-level certificate.

## 5. Account for numerical and inter-sample error

Each cell combines three contributions:

| Contribution | What is enclosed |
|---|---|
| Physical model | Every device allowed by the measurement and physical bounds |
| Numerical | Discrepancy between CircuitDynamics samples and validated nominal endpoints |
| Inter-sample | Departure from the endpoint chord, including supported arrival jumps |

The existing linear trace center is piecewise linear through the supplied
samples. The [nonlinear adapter](nonlinear-certification.md) instead validates
an endpoint-Hermite state reconstruction and its physical output map, without
requiring solver-specific dense output. Its continuous defect is charged once
in the coupled physical proof; a separate nominal numerical radius is not
added a second time.
`output_ball` additionally encloses query arithmetic. Query times must be
finite and exactly representable as Float64.

Validated exponentials are verification kernels, not a production solver.
Independent analytic circuits validate examples; sampled agreement with
them does not replace the continuous-time enclosure.

## 6. Apply the accuracy requirement

`tolerance` is an absolute output budget, in volts for a voltage output.
The result is the longest **continuous prefix** satisfying it; a later
acceptable cell cannot repair an earlier failed cell.

- Additional shifted-residual evidence enables [uniform step bounds](uniform-step.md)
  without artificial long-time energy growth. Stored traces remain finite.
- The lower-level rational `output_limit` guard requires the **entire output
  tube** to stay within a supplied exact linear-validity domain. It is not
  a general nonlinear distortion bound.
- Monte Carlo spread or repeated measurements do not automatically tighten
  deterministic bounds. An external statistical confidence statement remains
  a separate layer of evidence.

Certificate inputs are identity-guarded and residual proofs are replayed
before their bounds are consumed. Use `verify_certificate` to replay the
returned proof.
