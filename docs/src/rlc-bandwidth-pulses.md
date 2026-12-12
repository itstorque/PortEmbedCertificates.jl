# RLC bandwidth, step and five-pulse comparison

Run from the package root:

```sh
julia --project=examples examples/rlc_bandwidth_pulses.jl
```

For a controlled comparison with the same bandwidth but different acquisition
spacing, see [the frequency-spacing example](rlc-spacing-pulses.md).

![Nine-panel RLC bandwidth, step and pulse comparison](assets/rlc-bandwidth-pulses.svg)

The [driver](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/examples/rlc_bandwidth_pulses.jl) uses the same physical
RLC: `R=5.004 ohm`, `L=2.001 nH`, `C=0.5002 pF`, with matched 50 ohm source/load
and a 0.2 V drive.

## Figure layout

The three rows use **nested prefixes of one noisy measurement sweep**:

| Row | Raw data supplied to the fit | Samples |
|---|---|---:|
| 1 | DC-0.5 GHz | 26 |
| 2 | DC-5 GHz | 251 |
| 3 | DC-40 GHz | 2001 |

Frequency spacing, noise seed 71, deterministic tube radius `2e-4`, fitted
model order and independent component specifications are unchanged between
rows. The fit receives only its row's prefix, not the held-out frequencies.

- **Column (a): S-parameter fitting and extrapolation.** Gray background
  curves show the full physical response and all three full/extrapolated
  fits for context. Black highlights the true response inside the current
  measured band. Blue is the current row's fit; longer dashes identify its
  extrapolation beyond the vertical bandwidth marker. Orange dots and a
  lightly shaded region identify the actual supplied data. The gray curves
  are references, **not an uncertainty ensemble or certificate**.
- **Column (b): a step response.** Black is the independent physical KCL
  response; dashed blue is the nominal fitted-model response, supplied by
  CircuitDynamics in the production workflow. Available shading
  uses the uniform DC/transient certificate, including validated numerical
  endpoint and continuous interpolation errors.
- **Column (c): five rectangular pulses.** Each source pulse is ON for
  **2 ns**, repeated every **20 ns**, giving **10% duty**. Rising edges are
  at 0, 20, 40, 60 and 80 ns; falling edges are at 2, 22, 42, 62 and 82 ns.
  The plotted horizon is 100 ns. Gray bars mark the ON windows; the black
  and blue curves are output voltage, not the source waveform.

Axes are shared down each column. The step panel resolves the
fast RLC transient over 2 ns; the pulse panel shows the whole 100 ns train,
with additional evaluation points near every edge.

All stored Float64 source-edge times are exact inputs to the example's proof.
Rounded time subtraction is enclosed, not treated as exact. The physical KCL
oracle evaluates the corresponding shifts at 256-bit precision.

## What is trusted

The derived infinite-tail prior begins around 30.6-31.5 GHz, depending on the
nominal fit. The first two acquisitions do not reach it, so the current
certificate reports an unmeasured gap. Their response curves are displayed,
but **no finite certified band is issued**. This is an inconclusive proof,
not a computed infinite physical error or a demonstrated instability.

The full-band run with actual CircuitDynamics nominal centers passes an explicit
**50 mV absolute accuracy budget**:

| Full-band quantity | Result |
|---|---:|
| Maximum uniform step radius over 2 ns | 28.847924 mV |
| Maximum pulse-train radius over 100 ns | 7.788661 mV |
| Step proof | trusted over all 2 ns |
| Pulse proof | trusted over all 100 ns |

CircuitDynamics generates both nominal waveforms, using a 0.25 ps maximum
integration step for the pulse train. Observed total errors against independent
physical KCL truth are **2.392 µV** for the step and **242.123 µV** for the train.
These include integration error and are distinct from the certified radii.

The uniform step proof bounds arbitrary horizons conditionally, but its
all-time model bound can be looser than the earlier finite-energy proof over
a short 2 ns horizon. The figure uses the uniform method for a consistent
step comparison, not because it is always the tightest proof.

Gray full-band physical truth is available because this is a synthetic
validation fixture. It would not be known from a real narrow-band VNA sweep
alone. In particular, plausible-looking extrapolation does not replace the
missing evidence.

## Pulse proof: finite energy, not ten accumulated step-error balls

The proof's nominal reference uses exact LTI superposition of five rising
and five falling step responses. The plotted production estimate instead
comes from the native CircuitDynamics pulse-driven circuit. Neither resets
storage at a pulse edge: both retain the accumulated circuit state.

For matched terminations the incident wave is prescribed. In the reduced
embedding `Bw`, `Ca` and `Daw` vanish, so residual feedback is absent.
The example explicitly checks this restriction. Let `p(t)` be the unit
amplitude pulse train and let `Ton(t)` be its elapsed ON duration. Define

```text
K = norm(Ky) * norm(Dau) * abs(Vstep).
```

For the matched two-port this is `abs(Vstep)/2`, up to the conservative
directed-rounded norm factors. The existing feedthrough and strictly proper
L2-to-L-infinity residual bounds imply

```text
abs(y_true(t) - y_nominal(t))
    <= K * (eta*abs(p(t)) + gamma21*sqrt(Ton(t))).
```

For an entire plot cell, the implementation uses the largest source amplitude
in that cell and the elapsed ON time at its right endpoint. Total ON duration
is approximately **10 ns** and does not increase after the fifth pulse ends.
Thus this model-error bound stays finite after the train. No infinite-energy
step assumption or independent-error model per edge is introduced.

The nominal numerical error is separately enclosed using the verified
DC/decay and short-time propagator bounds. Continuous interpolation error
adds the individual shifted nominal step chord bounds. Every source edge is
an explicit grid boundary; a fitted feedthrough jump at a cell's right
endpoint contributes its full jump magnitude rather than being incorrectly
treated as a smooth chord.

The pulse enclosure is **example-local**, with replay through `verify_pulse`
and mutation-guarded `pulse_ball` queries. It is not a new general-purpose
package pulse API. It does not cover residual feedback, nonlinear operation,
unknown initial states or unverified waveform schedules. Queries outside
the recorded trusted grid are refused.

## Validation

The driver checks the physical KCL response at off-grid times and immediately
before, at and after all source edges. The available RF band is checked
against the independent ABCD response; the step, operator and pulse proofs
are replayed. These checks do not convert the example-local pulse theorem
into an exported general-purpose API or establish unknown hardware priors.
