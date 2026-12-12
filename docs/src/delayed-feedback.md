# Certified finite-horizon delayed feedback

The finite-echo certificate supports a rational nominal multiport, one exact
positive common output delay and a rational source/load environment.
Nonreciprocity and reflective or reactive loads are allowed. The physical core
may be any causal real LTI operator admitted by the recorded residual bounds.

Unlike the rational small-gain path, it uses only the echoes that can arrive
within a finite horizon. The [loaded circulator](circulator.md) is a worked
application.

## Public interface

After fitting a delay-removed nominal model and constructing independently
justified core priors:

```julia
delay_data = deembed_exact_common_delay(measured_S_params, delay;
    provenance="independently calibrated equal matched arms")
core_certificate = certify_scattering(delay_data.core, model, core_priors)

run = certify_circuitdynamics_step(delay_data, core_certificate, times;
    environment_provenance="specified source and fixed R/C termination values",
    source_voltage=0.2, tolerance=0.025,
    resistances=port_resistances, capacitances=port_capacitances,
    source_port=1, output_port=2, solver_options=(;))
trace = run.certificate

run.simulation.backend              # :CircuitDynamics
trace.status
trace.valid_until
ball = output_ball(trace, t)  # refuses outside the trusted prefix
ball.center
ball.radius
verify_certificate(trace)
```

The wrapper runs the fitted core in CircuitDynamics with native matched
arms of one-way delay `delay/2`, then certifies the returned samples.
See [integration](integration.md) for terminal topology and solver options.

| Requirement | Contract |
|---|---|
| Core fit and priors | Describe the delay-removed device, including unmeasured dynamics |
| Excitation | Scalar constant step; zero initial state and incident/reflected history |
| Time grid | Strictly increasing from zero |
| Scalar inputs and centers | Finite, exactly representable Float64 values |
| Coordinates | Same normalized power waves, port order and references as the core |

For a custom rational environment, call
`certify_delayed_feedback_step` with `centers=nominal.values` and the
[environment matrices](integration.md#Custom-environments).
Interval coefficients may include load tolerances when verified witnesses
cover them. The simulator and proof must describe the same physical circuit.
Construction replays the delay binding and scattering bounds.

## Finite echoes, not an assumed contraction

Write the known environment as `a=R*b+U*u`, `y=Y*b+V*u`. For
`q=exp(-s*d)` and zero history:

```text
y = V*u + sum_k delay(k*d) * Y*(S*R)^(k-1)*S*U*u.
```

Only `floor(T/d)` terms can arrive by horizon `T`. There is no infinite
series truncation and no assumption that a feedback norm is less than one.
Even an unstable delayed closed loop can have a valid **finite-horizon**
enclosure, although its radius may rapidly exceed the requested tolerance.
This is not an all-time stability certificate.

All rational factors must have verified stable gain/energy witnesses.
Individually unstable source/load realizations that become stable only
after feedback are outside this sufficient proof. Zero delay requires a
different rational/descriptor reduction.

## General uncertainty propagation

For any causal stable proper operator `T=D+H`, retain bounds:

```text
g(T) >= induced L2 gain of T
d(T) >= spectral norm of D
h(T) >= L2-to-L-infinity gain of strictly proper H.
```

Verified bounded-real and controllability-Gramian witnesses supply these
for rational factors. The strictly proper Frobenius impulse-energy norm
upper-bounds `h`. Composition and addition obey:

```text
g(A*B) <= g(A)*g(B)
d(A*B) <= d(A)*d(B)
h(A*B) <= h(A)*g(B) + d(A)*h(B).
```

The last line follows from `(A*B)_proper = H_A*B + D_A*H_B`;
it does not incorrectly treat feedthrough as a finite-energy impulse.
Bounds for a sum are obtained by componentwise addition.

For `S=S0+Delta`, the scattering certificate supplies
`(gamma2, eta, gamma21)` for the residual. Passivity, **only when explicitly
asserted**, can bound `g(S)` and `d(S)` by one. Without that assertion the
triangle bounds `g(S0)+gamma2` and `d(S0)+eta` are used.

Optional shifted residual evidence additionally gives, for its recorded
`E=E_sigma1` and angular-frequency shift `sigma1`,

```text
h(Delta) <= E/sqrt(2*pi)
g(Delta) <= eta + E/(2*sqrt(pi*sigma1)).
```

These are independent improvements from Parseval and weighted
Cauchy-Schwarz, not estimates inferred from sampled trajectories.
The smaller verified bounds are used. No new shifted evidence is required
for the basic finite-horizon API, but it can greatly improve usefulness.

Let `N_k=(S0*R)^(k-1)*S0*U` and let `E_k` be the difference between
the physical and nominal `k`th undelayed cascade. Then

```text
N_1 = S0*U                 E_1 = Delta*U
N_(k+1) = S0*R*N_k         E_(k+1) = S*R*E_k + Delta*R*N_k.
```

Propagate the triples through this recurrence and through `Y`. For a source
step `u0`, the `k`th output-error contribution at age `r=t-k*d >= 0` is

```text
abs(u0) * (d(Y*E_k) + h(Y*E_k)*sqrt(r)).
```

Sum all arrived terms. This covers **one common uncertain physical core
reused in every reflection**; no independence or new random error per echo
is assumed. The bound is conservative because it relaxes correlations.

## Numerical and continuous-time enclosure

Nominal cascades are assembled with interval arithmetic, including matrix
products and environment output transformations. Only structurally
unreachable/unobservable states are removed; no approximate model
reduction is used. Power-of-two state scaling chooses coordinates only.

A verified Lyapunov metric transports accumulated numerical errors while
validated augmented matrix exponentials enclose each local forced step.
Floating-point centers are only candidates. Substep-width buckets enclose
the exact widths rather than replacing them by rounded approximations.
Smooth cells use a verified second-derivative chord bound.

Arrival comparisons use exact rational representations of the stored delay
and times. An arrival need not be exactly representable or be a grid knot.
A cell crossing one includes the full nominal feedthrough jump and a
validated range for its newly activated dynamic response. It is never
treated as a smooth chord across the jump.

The final segment radius is the sum of model error, endpoint numerical
discrepancy and continuous interpolation/arrival error. Queries additionally
include interpolation rounding and refuse if that spends the budget.
Proof inputs and all retained enclosures are mutation-guarded; replay
rebuilds the proof. Only the longest prefix meeting the accuracy budget
is queryable. Full finite radii remain inspectable beyond that prefix,
but that does not make the suffix meet the requested accuracy.

## Limits and failure behavior

- One exact **common positive delay** is supported. Unequal arm delays and
  uncertain delay require additional modeling/proofs, not a convenient
  single-delay approximation. Omitted dispersion or distributed physics
  must be covered by justified core residual bounds or modeled separately.
- The source is a constant scalar step. Arbitrary pulse schedules,
  nonlinear/time-varying circuits and unknown initial histories are not
  covered by this API.
- Insufficient frequency evidence, failed rational witnesses and exceeded
  accuracy budgets cannot become trusted results. A failed core proof does
  not produce a prearrival-only success.
- Invalid inputs and resource overruns throw. `max_echoes=128`,
  `max_states=256` and at most 4096 validated substeps per nominal cell
  prevent silent echo/state truncation.
- No uniformly bounded infinite-horizon error or decay rate is asserted
  for the delayed closed loop. Further dissipativity/stability analysis is
  needed for that stronger claim.

The [circulator driver](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/examples/run_circulator.jl) illustrates independent
physical-reference comparisons and insufficient-bandwidth refusal. Those
validation comparisons do not supply a theorem for unsupported delays.

## Separate matched two-port wrapper

For matched resistive terminations, `certify_matched_delay_step` gives a
narrower jump-aware shift of an ordinary rational core certificate:

```julia
delayed = deembed_exact_common_delay(raw, tau;
    provenance="independently specified common transit time and causal core")
# Fit delayed.core, not raw, and establish separate core priors.
sc = certify_scattering(delayed.core, core_model, core_priors)
R = core_model.z0[1]
all(==(R), core_model.z0) || error("This nominal adapter requires equal references")
nominal = circuitdynamics_step(core_model, core_times;
    source_voltage=0.2, source_resistance=R, load_resistance=R, z0=R)
trace = certify_matched_delay_step(delayed, sc, nominal.times;
    delay_provenance="matched terminations and exact delay support",
    delay_radius=0.0, source_voltage=0.2, output_port=2,
    centers=nominal.values, tolerance=0.025)
```

`core_times` starts at zero and represents time **after arrival**. Unlike
the feedback API's external grid, its finite trusted horizon is shifted by
`tau`. `ExactDelayTrace` never interpolates across arrival: port 2 is zero
before arrival, while source port 1 has the known direct value
`source_voltage/2`. Arrival is right-continuous. A failed core proof does
not produce a prearrival-only trusted wrapper; a partial core prefix is
shifted. Query times must be exactly representable Float64 values.
Optional `centers` here are **undelayed matched-core** CircuitDynamics samples
on `core_times`, not external samples interpolated through the arrival jump.

This wrapper allows nonzero core feedthrough uncertainty, but not uncertain
delay, mismatched/dynamic terminations, mixed delays or nonzero history.
Unlike the finite-echo feedback API, `certify_matched_delay_step` accepts
`output_limit`: it checks the exact scalar-domain guard for both the
source-direct prearrival ball and the shifted core continuation.
It also forwards `bound_method=:auto`, `:energy` or `:uniform` to the inner
rational certificate; the uniform option still requires its extra evidence.
See [`delays.jl`](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/src/delays.jl),
[the proof](mathematics.md#7-exact-common-delay-a-restricted-additional-theorem)
and `julia --project=examples examples/exact_delay.jl`.
That driver uses actual CircuitDynamics undelayed-core centers with this
matched jump wrapper; analytic references remain validation-only.
