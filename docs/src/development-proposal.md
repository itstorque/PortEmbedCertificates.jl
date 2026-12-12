# Capability map and development proposal

**Implementation update:** the bounded linear-network extractor, custom
linear stamp contract and compositional multi-block proof are implemented.
An experimental [semilinear native certificate](nonlinear-certification.md)
now adds audited cubic/charge-free Shockley conductances, scalar sector
centering and endpoint-Hermite defect validation. With the CircuitDynamics
constitutive-proof-IR branch it also admits previously unknown smooth
charge-free scalar laws from the same native graph, without PEC equations.
See [current linear-network coverage](linear-networks.md) and
[composition](composition.md). Section 1 records the earlier update at
`402d1ab`; the capability map describes the current implementation. The
original milestone labels are retained below with implementation-status notes.

**Recommendation:** extend the first single-source constitutive proof lowering
from charge-free scalar graphs to verified constant-storage/internal-state
and regular algebraic models. Component authors should supply their
CircuitDynamics equations once, not maintain a separate PEC law or manually
derived slope bounds. The local native-IR branch now supplies the generic
graph evaluator and scalar-conductance admission; broader storage/reduction
support remains proposed. Retain rigorous refusal for unsupported operations
or unproved regularity, and reuse the existing Hermite/closure machinery.
Retain the same measured-S and hardware-applicability obligations; nominal
parameter values do not establish physical tolerances or model validity.

**Product scope:** certify how measured S-parameter uncertainty propagates
through the surrounding circuit into physical-output error. Circuits containing
one or more measured S-blocks are the target. Standalone circuits without an
S-block are useful analytical references and validation cases, not a separate
general-purpose circuit-certification goal.

This document separates **implemented features**, **native simulation
capabilities** and **proposed work**. A CircuitDynamics simulation can be
perfectly legitimate without being covered by a PortEmbedCertificates
certificate. Conversely, an inconclusive certificate does not establish that
the circuit or simulation is wrong.

Every physical certificate remains conditional on deterministic measurement
tubes and independently justified global physics, including damping and
unmeasured residual behavior. A finite-band fit does not prove those
assumptions or full nonemptiness of their intersection.

The native capability audit uses the CircuitDynamics revision pinned by the
example environment,
[`ae4e2a7`](https://github.com/CircuitDynamics/CircuitDynamics.jl/tree/ae4e2a753641d715d0dcd562d6e392ff8f0b0454).
It is not a claim about every later upstream revision. The section 1 comparison
uses the previous PortEmbedCertificates development release, `ca703dc`, as
its baseline.

## 1. Baseline: features added at `402d1ab`

| Area | Previous development release | Added at `402d1ab` |
|---|---|---|
| Physical uncertainty | Deterministic measurement tubes, analytic-strip and residual-tail evidence; complete-frequency residual bounds | Same physical assumptions; no new inference of missing physics from the fit |
| Circuit interconnection | Rational multiport block in a caller-reduced linear environment; R/C terminal convenience adapter | Same topology convenience, with multiple constant Thevenin sources |
| Inputs and outputs | One scalar step and scalar output, even for a many-port block | Finite scalar pulse/PWL schedules; separately, simultaneous constant vector steps and vector observables |
| Long-time steps | DC/transient split with optional shifted-residual evidence | Reused componentwise for constant vector steps |
| Pulse examples | Narrower, example-local prescribed-wave constructions | Exported scalar waveform proof that also closes reflective/reactive feedback |
| Port references | Core data/model operations already admitted unequal positive real references; fitting adapter required equality | Fitting conversion preserves unequal references, without renormalizing the realization |
| Identity checks | Scattering and trace snapshots existed, but did not establish the reduced embedding's nominal association | Reduced matrices bind to the exact nominal realization and ordered references; mismatches and mutations refuse |
| Delays | Restricted exact common-delay step and finite-echo paths | Unchanged; the new waveform/vector adapters do not extend delay coverage |

### Public interfaces added in that update

| Interface | Role |
|---|---|
| `ScalarWaveform`, `source_value` | Immutable finite schedule, including separate left/right values at jumps |
| `certify_waveform`, `CertifiedWaveformTrace` | Scalar, finite-horizon continuous-time enclosure from supplied one-sided nominal centers |
| `certify_circuitdynamics_waveform` | Native simulation plus that scalar waveform certificate |
| `MultiEmbedding`, `embed_multi_environment`, `multi_terminal_environment` | Linear environments with several input/output coordinates |
| `certify_multi_step`, `MultiCertifiedTrace`, `VectorOutputBall` | Componentwise vector enclosures with separate units/tolerances and one common prefix |
| `circuitdynamics_multi_step`, `certify_circuitdynamics_multi_step` | One native circuit solve containing all constant sources, optionally followed by certification |

The waveform proof integrates source energy on each affine piece and closes
the shared residual feedback. It does **not** add independently persistent
step-response error balls. Jump sides are certified separately; interpolation
never bridges a discontinuity.

The vector proof combines the source amplitudes **before** the uncertain
matrix acts. Its output box is a simultaneous deterministic enclosure, not
an assumption of independent errors. Different output coordinates may have
different units; there is no invented volts/amperes aggregate norm.

These remain separate linear adapters: independent multi-source PWL schedules
and vector waveform outputs are not implemented by those APIs. The new
[semilinear adapter](nonlinear-certification.md) has its own continuous
vector-PWL source contract; this does not silently expand the earlier methods.
See the [waveform](waveforms.md) and [vector-step](multiport.md) guides.

## 2. Which circuits containing S-parameter blocks can we simulate or certify?

Here, **native TD** means constructing the circuit, including its fitted
S-blocks, in CircuitDynamics. Native component support is not itself a
PortEmbedCertificates certificate. The production adapters verify only their
documented circuit classes; they are not arbitrary-netlist front ends.

| Circuit being considered | Native CircuitDynamics TD | Current physical-output certification |
|---|---|---|
| S-block + supported R/C source/load environment | Yes, using a realizable state-space block | Current theorem, subject to physical evidence, supported source/history contracts and passing proof checks |
| S-block + larger linear RLC network, controlled sources or ideal transformers | Supported through native stamps and explicit constraints | Current verified extraction for R/L/C, E/F/G/H and declared transformer constraints; native mutual-inductance `K` cards are not yet supported |
| S-block + custom linear component | Yes through linear state-space or terminal-device interfaces | Current verified extraction for declared `LinearStampComponent` laws; arbitrary native callbacks are not automatically certified. Justified caller-derived reductions remain available |
| S-block + audited cubic/charge-free Shockley conductance | One fully coupled native semilinear solve | Experimental verified admission with scalar sectors, Hermite defects, exact `Dzn=0`, physical parameter/domain evidence and passing closure |
| S-block + unknown closed-IR scalar conductance | Same native constitutive graph drives the coupled solve | Experimental generic admission on the constitutive-proof-IR branch; automatic derivative bounds and optional parameter boxes; no duplicate PEC equation |
| S-block + arbitrary custom nonlinear component | Native `TerminalDevice` / `@device` simulation, subject to charge/storage regularity and solver convergence | Not automatically admitted; a justified caller-derived reduction and whole-domain evidence can use the lower-level conditional theorem |
| S-block + current-dependent kinetic inductance | Native `KineticInductor` model | No certificate for its full nonlinear dynamics; replacing it by a linear inductor certifies only the resulting LTI circuit |
| S-block + Josephson junction | Native RCSJ `JosephsonJunction`; transient phase can traverse wells | Requires additional verified native admission, including storage/phase-domain and any event-time obligations |
| Several fitted S-blocks + surrounding linear circuitry | Each instance contributes to one coupled native MNA solve | Current conservative compositional proof and native bindings; separate block evidence is retained and the full coupled loop must pass |
| S-block + ideal transmission lines | Native method-of-characteristics TD support | Only the documented exact common-delay certificate paths, not arbitrary line networks or uncertain delays |
| S-block + higher-index, singular or inconsistent ideal network | Not an unrestricted capability; singular stepping systems can fail explicitly | Not automatically regularized; verified elimination and witness tests must pass |
| S-block + linear time-varying environment | Not established by this audit as a general native solver contract | Outside the present LTI theorem |
| Circuit with no S-block | Native analysis depends on the components and solver contract | Not a required product capability; useful as an analytical reference or validation case |

The surrounding circuit is still part of the proof: its constitutive laws,
component values, initialization and coupling affect the output bound. The
current native extractor treats external component values as known constants;
it does not infer physical tolerance boxes. Unrepresented parameter variation,
parasitics or initial energy remain outside the certified claim.

"Linear" is not sufficient by itself. The current rational proof needs a
well-defined reduced connection, verified stability/gain witnesses and
uncertainty-loop margins. A lossless marginal oscillator or strongly active
feedback network may be simulatable over a finite interval while the present
certificate remains inconclusive.

### Linear networks and custom components

CircuitDynamics can retain descriptor equations such as

```math
E\dot x+Kx=b(t),
```

including algebraic variables and regular index-1 cases. Its general
`LinearStateSpaceBlock` can retain a singular state matrix `E`;
`RealMultiport` is a narrower interface requiring an invertible state `E`.
Neither fact means that an arbitrary singular DAE has a unique solution.

Ideal discontinuities also need care: an ideal voltage step across an ideal
capacitor can demand an impulse current. A distribution-valued output cannot
have a finite pointwise current-error ball. Finite edge times and a regular,
consistent connection are physical modeling choices, not just solver settings.

For caller-derived environments, the raw wave-environment API consumes
reduced equations:

```math
\dot x_{\rm le}=A_{\rm le}x_{\rm le}+B_b b+B_u u,\qquad
a=C_a x_{\rm le}+D_b b+D_u u.
```

Supplying raw matrices is a declaration that they describe the same
physical connection as the simulation. Model binding now prevents an
accidental nominal mismatch; it does not prove that the declared topology,
state ordering or component laws were reduced correctly. The
[linear-network extractor](linear-networks.md) instead verifies supported
native stamps and a joint descriptor reduction, including the fitted blocks.
Neither route proves that a declared constitutive law describes the hardware.

A custom component's constitutive law is also a physical assumption.
A nominal stamp does not enclose component tolerances, parasitics or omitted
losses unless those are represented in the evidence.

### S-blocks with kinetic inductance or Josephson junctions

The native kinetic-inductor model uses a smooth cubic flux law:

```math
\Phi(i)=(L_g+L_k)i+\frac{L_k}{3I_*^2}i^3,\qquad
L_{\rm diff}(i)=L_g+L_k\left[1+(i/I_*)^2\right].
```

That is useful nonlinear circuit physics, not a complete heating,
distributed-wave or material model. Other laws require an appropriate
custom component and consistent derivatives/storage declarations.

The native RCSJ junction uses

```math
i=I_c\sin\delta+\frac{v}{R}+C\dot v,\qquad
v=\bar\Phi\dot\delta.
```

CircuitDynamics can simulate this junction alongside a fitted linear network.
Its single-tone junction HB support is narrower than TD: librating zero-well
solutions, not running/winding states or imposed mean-voltage branches.
The inspected multi-tone HB implementation rejects Josephson phase blocks.

The certification obstacle is not missing nominal device syntax. The
environment is nonlinear, so the existing LTI gains and superposition
argument no longer establish a physical tube. A small-signal linearization
alone does not bound the omitted nonlinear terms. A scalar `output_limit`
guard is not a substitute for proving the necessary current, phase and
internal-state domains.

Also distinguish two situations:

- **A linear measured block connected to nonlinear external components:**
  its S-model can remain an LTI component, but this package lacks the
  nonlinear interconnection proof.
- **The measured block itself becomes pump/amplitude dependent:** ordinary
  small-signal S-parameters no longer describe its large-signal operator.
  Better time integration cannot repair that modeling mismatch.

Nonlinear devices generate harmonics and intermodulation products. The
embedded linear S-block must be credible at those frequencies, at DC and
during startup, not only around the drive carrier. A wider FFT is a
diagnostic, not evidence for an unmeasured residual tail.

## 3. Several S-parameter blocks

Native simulation does not require merging every block into a new RF fit.
Several `state_space_instance` objects can contribute states and port
stamps to the same MNA circuit. They can interact with each other and with
nonlinear devices. This is one coupled solve, not separate simulations
whose results are added afterward.

A many-port model and several independently measured physical blocks are
different concepts. The exported `compose_scattering` rule preserves the
constituent certificates; `circuitdynamics_linear_network` binds their actual
native instances and surrounding supported linear circuit to one proof.
Simply adding independently computed output radii is generally invalid when
the blocks reflect into one another.

The implemented representation is

```math
S_0=\operatorname{diag}(S_{0,1},\ldots,S_{0,N}),\qquad
\Delta=\operatorname{diag}(\Delta_1,\ldots,\Delta_N),
```

with all coupling in the common linear environment. Each block keeps its
own port references, measurement grid, priors and nominal identity.
Different measurement grids need not be interpolated into invented data.

The initial implementation uses a conservative unstructured bound:
for normalized wave coordinates, the induced L2 residual gain of this
block-diagonal operator is bounded by the largest block gain. The complete
peak/feedthrough and feedback proof is assembled consistently; see
[composition](composition.md) for the other bounds and optional shifted
evidence. A later structured proof can retain per-block budgets and certified
block scalings rather than collapsing this structure to aggregate bounds.

This construction assumes that the chosen component boundaries contain
the intended coupling. Unmodeled electromagnetic crosstalk between nominally
separate devices must be included in the environment or joint uncertainty.
No statistical independence is needed; correlations may be over-enclosed
conservatively. Repeated occurrences of the same physical uncertain device
must not accidentally be counted as different devices. Shared parameters
or repeated mathematical uncertainty blocks should eventually retain their
structure explicitly.

## 4. DC, coherent tones, pulses and other transients

| Excitation or initialization | Native simulation | Current certificate |
|---|---|---|
| Constant DC applied at zero | TD source override; a separate DC analysis finds operating points | Scalar step or simultaneous vector step, with zero dynamic initial state/history |
| Finite rectangular pulse train | `PulseSource`, PWL or callable source | Scalar `ScalarWaveform`, including genuine jumps and reflective feedback |
| Finite ramps/PWL | `PWLSource` or callable | Scalar affine pieces with recorded knots and one-sided values |
| Several independent pulse/PWL schedules | Several native sources with a common clock | Not yet; vector support currently means constant simultaneous steps |
| One sinusoid or coherent multi-tone drive | Real waveform calls / `SinusoidalSource`, with specified phases | Exact sinusoidal-source evidence is not implemented |
| Infinite periodic pulse train or persistent RF | Finite TD runs; HB where its device/solution assumptions apply | No general all-time periodic-waveform theorem; the uniform option is step-specific |
| Warm start, stored energy or already-driven steady state | Native initialization/operating-point mechanisms, subject to consistency | Present adapters impose zero storage/history; general initial-state/history evidence is missing |
| Arbitrary callable or measured source samples | Can supply nominal source values | Samples alone do not prove the waveform between them |

### Coherence is a source contract, not a new S-parameter type

For a linear circuit, coherent tones can be represented as

```math
u_p(t)=d_p+\Re\sum_k U_{pk}e^{j\omega_k t}.
```

The complex **peak phasors** `U` encode relative phases on a common clock.
They must be combined before bounding the common residual. An incoherent
power sum can miss constructive interference, cancellation and beats.
Frequency, phase and amplitude uncertainty require additional source
evidence; they should not silently become exact nominal values.

Native TD uses real instantaneous waveforms. An AC source card does not
automatically create that TD waveform. In native HB, the positive-frequency
Fourier coefficient is half the peak phasor, not an RMS voltage; these
conventions must not be mixed.

Sampling a sinusoid into `ScalarWaveform` currently certifies the **PWL-driven
circuit**, not the exact sinusoid-driven circuit. Transferring that result
requires a proved source-approximation error bound and its propagation.

### Startup and steady state are different claims

Turning a tone on at zero creates a transient. An already-running periodic
solution has nonzero prior history. HB solves for a periodic/quasiperiodic
steady state; convergence does not prove its uniqueness, dynamical stability
or the startup trajectory's attraction to it.

Native TD initialization may solve the initial sources' DC operating point;
the certificate adapters instead impose zero dynamic storage. The same
constant source value does not make these the same initial-value problem.

Finite-horizon exact tones are a natural next source extension: use known
oscillator states and verified source-energy/derivative bounds. Persistent
tones have infinite total L2 energy, so repeatedly extending that finite-energy
proof is not an all-time bound. A periodic forced-response/transient split,
or an independently verified L-infinity feedback theorem, is separate work.

Likewise, source energy stops growing after a finite pulse train ends at
zero, but an indefinitely repeated train is not a finite-energy input.
Current conservative bounds need not decay merely because the source ends.

## 5. What solver tolerances do, and do not, buy

The continuous enclosure has three conceptually distinct contributions:

```math
|y_{\rm physical}(t)-f(t)|\leq g_{\rm physical}(t)
                              +g_{\rm numerical}(t)
                              +g_{\rm interpolation}(t).
```

Here the right-hand side denotes the assembled upper bound, not independent
random errors. The certificate compares supplied centers against validated
nominal enclosures; interval rounding is included. Each smooth cell also
bounds departure from its endpoint chord.

| Lever | Can improve | Does not establish |
|---|---|---|
| `reltol`, appropriate absolute tolerances and Newton controls | Nominal integration/convergence accuracy where the chosen engine uses them | Physical model accuracy, missing frequency coverage or a global waveform bound |
| Smaller `maxstep` / appropriate integration method | Resolution of fast dynamics and discontinuities; numerical discrepancy | A certificate from solver success alone |
| Denser certificate output grid | Smaller chord error, nominally proportional to `h^2` on smooth cells | Correct behavior across an omitted source jump |
| Better measurements, fit or independently sharper physical evidence | Physical residual bounds and sometimes the feedback margin | Nonlinear validity or source/history assumptions |
| Better verified propagation/witnesses | Less interval overestimation and fewer sufficient-test failures | Permission to weaken the physical assumptions |

### The engine matters

The adapters compile a `CompiledNonlinearCircuit` even for a linear fitted
block. Their baseline overrides include `reltol=1e-6`, `vntol=1e-9`,
`trtol=1`, `energy=false`. These are numerical choices, not advertised
certificate radii.

For the pinned native compiled-circuit solver:

| Setting | Meaning |
|---|---|
| `reltol` | Relative local-error/adaptive Newton scaling; native default `1e-3` before adapter overrides |
| `abstol`, `vntol`, `chgtol` | Absolute floors for current, voltage/phase, and charge coordinates; native defaults `1e-12`, `1e-6`, `1e-14` |
| `trtol` | LTE acceptance multiplier; native default `7`, not a global-error multiplier |
| `atol`, `rtol` | Separate residual/initialization Newton controls, not aliases for the waveform accuracy request |
| `maxstep`, `minstep` | Internal step bounds; also relevant to event location and restart behavior |
| `energy` | Energy bookkeeping/diagnostics, not an energy-based physical-error acceptance rule |

Absolute floors must resolve the actual signal and state scales. This is
especially important for small superconducting signals and phase variables.
The adaptive compiled engine also provides per-unknown `xtol_abs` and
`signal_magnitudes` controls, plus separate `residual_abstol` row floors;
these options are not a replacement for choosing physically meaningful scales
and are restricted to adaptive mode in the pinned implementation.
The default legacy `LinearCircuit` engine instead uses fixed stepping;
changing its `rtol`/`atol` does not provide an adaptive integration accuracy
guarantee. Solver advice must name the engine.

A stable scattering fit can still produce an unstable or singular
open-port admittance descriptor, or an ill-conditioned TD realization.
`allow_unstable_block=true` only permits the nominal block representation;
it proves neither passivity nor stability of the connected circuit.
Tight tolerances cannot substitute for a well-posed model and the required
closed-loop witnesses.

Requested output times can be dense-interpolated rather than internal
integration steps; `force_output_steps` changes this policy. `save_steps=true`
does not automatically make all returned points certificate centers: adapters
select the requested times. Refining a certificate grid and restricting
internal steps are distinct operations, although wrapper defaults may
couple them.

At source corners, record both sides and the native sampling convention.
Positive-jump waveform defaults use fixed-step TR-BDF2; supported delayed
runs also use an L-stable fixed-step default. These avoid known native
adaptive-jump/algebraic-ringing problems. They do not prove accuracy.
Near-coincident requested times and corners can still expose native sampling
discrepancy and shorten the trusted prefix.

**Practical order:** inspect the failing budget; refine steps/tolerances for
numerical error, refine the output grid for chord error, and improve physical
evidence for model error. Tightening all tolerances cannot fix a physical
error floor or a failed uncertainty-loop margin.

## 6. Original milestones and current status

P1 now has a bounded verified extraction baseline, including declared custom
linear laws; P3 has a conservative compositional implementation. Their remaining
extensions, P2, P4 and P5 are proposed work. Every milestone concerns circuits
containing measured S-blocks and preserves the rule: **CircuitDynamics computes
production trajectories; PortEmbedCertificates verifies their scope and
physical error bounds.**

### P1. Verified linear-netlist/environment extraction

**Implemented baseline:** [supported extraction](linear-networks.md) removes
the need to hand-derive a second representation of these circuits. The
following design goals also identify boundaries for further extensions.

- Consume compiled topology, linear stamps, source maps and observable maps
  from CircuitDynamics. Start with one rational measured block and supported
  R/L/C and linear controlled-source stamps.
- Where needed, add a stable read-only export in CircuitDynamics rather than
  duplicating its parser, component stamps or simulator here. Native
  one-sided sampling/diagnostics also belong there; physical evidence and
  verified reduction witnesses belong in PortEmbedCertificates.
- Retain algebraic variables until a verified index-1 elimination succeeds.
  Verify the required solves/inverses with outward rounding; do not treat a
  floating pseudoinverse as a proof or silently add parasitic conductances.
- Produce reduced proof matrices, native state/port maps and an auditable
  joint descriptor witness. Bind topology, values, nominal instances,
  references, initialization and observables into its identity.
- Future external component-tolerance support must preserve declared
  intervals; the current extractor uses known constant component values.
  Unknown custom stamps, nonlinear laws, higher-index connections and
  unsupported delays must give specific refusals. Declared custom linear
  laws now use the [verified stamp contract](linear-components.md).

**Acceptance:** ladder/filter/transformer and controlled-source examples;
unequal references; differential voltage/current outputs; floating nodes;
mutation/miswiring refusals; singular ideal connections rejected; agreement
with independent KCL reductions and continuous physical-output enclosures.

This extracts a known environment. Automatically deriving an uncertain
*measured-device* realization family from an arbitrary netlist is another
task; it is not obtained merely by exporting nominal MNA matrices.

### P2. Unified vector waveform evidence and finite coherent tones

**Why next:** the new scalar waveform and vector-step paths contain most of
the separate ingredients, but cannot yet be combined.

- Represent several independent immutable schedules on a union corner grid;
  preserve their individual values, jump sides, units and labels.
- Add vector output waveforms with one common prefix and separate budgets.
  Bound combined incident waves, not sums of independently persistent
  source-response balls.
- Add exact sinusoidal/multi-tone source primitives with declared phase and
  a common clock. Validate energy, peaks, derivatives and source-generator
  propagation; keep Hz/rad/s and peak/Fourier conventions explicit.
- First certify finite zero-history runs. Add source uncertainty and
  bounded nonzero initial-state evidence as explicit subsequent contracts.

**Acceptance:** asynchronous pulse trains; ramp plus DC plus tone; coherent
addition/cancellation and beating tones; vector voltage/current observations;
all jump sides and partial-prefix refusals; independent analytical references.
A sampled waveform approximation must never be mislabeled as exact tone
evidence.

### P3. Compositional certification of several measured blocks

**Implemented baseline:** [composition](composition.md) and native instance
bindings provide the conservative coupled proof. Structured sharpening remains
future work.

- Associate each native instance with its own immutable model/certificate.
  Reuse P1's common environment extraction rather than simulating blocks
  separately.
- Use the implemented conservative stacked-residual baseline, including
  feedthrough loops, compatible shifted evidence and zero-history contracts.
- Retain block structure for sharper sufficient tests and per-block error
  attribution. Never assume that uncertainty realizations are statistically
  independent.

**Acceptance:** two reflective filters; a three-block feedback network;
different port references/data grids; repeated-device bookkeeping; one block
with missing tail evidence causing explicit refusal. Compare the conservative
fallback with independently derived composite-circuit bounds.

### P4. Sharper bounds and budget-directed refinement

Basic budget reporting can build on P1/P3 while P2 is developed. Optimization
should follow a correct, auditable baseline, not replace it.

- Report model, numerical and chord bounds per cell/output, plus margin and
  evidence failures. Separate nominal enclosure width from center/midpoint
  discrepancy diagnostics while retaining a sound combined numerical bound.
- For a large chord term, bisect the relevant time cells and rerun native
  sampling as needed. For numerical error, adjust solver controls. For model
  error, identify influential blocks and acquisition/evidence limitations.
- Explore certified source/output-specific storage functions, transient
  Gramians, block scalings and reduced wrapping in nominal propagation.
  Check every proposed witness after numerical optimization.
- Recommend new frequency samples where a verified interpolation budget
  dominates. Recompute the certificate after obtaining actual measurements;
  do not invent smaller noise tubes or infer an unmeasured tail.

**Acceptance:** meet a specified absolute output budget with fewer
measurements/time points than uniform refinement on selected benchmarks;
report explicit unattainability/resource limits otherwise. Monte Carlo and
sampled trajectories remain diagnostics, never replacements for worst-case
coverage. Finer grids must not be promised to monotonically tighten every
interval calculation.

### P5. Nonlinear local tubes and large-signal RF: a separate theorem track

The [semilinear certificate](nonlinear-certification.md) now implements a first
bounded admission with owned cubic and charge-free Shockley laws, physical
parameter intervals, constant scalar-sector centering, exact endpoint-Hermite
reconstruction and replayable coupled closure. Its first native path supports
zero history and continuous PWL inputs, issuing a full-horizon certificate or
refusing. It is not a general nonlinear-netlist certifier.
The constitutive-proof-IR branch extends this to unknown closed-graph scalar
conductances, retaining the same law for native and interval/derivative
evaluation. Broader charge/internal-state admission is still future work.

The [nonlinear physical study](nonlinear-environments.md) also contains
nanowire approximation bounds and an executed native kinetic-inductance
diagnostic. Nonlinear storage/internal-state admission remains unimplemented.

For kinetic inductance or junction circuits, start with a finite operating
domain, not a claim of arbitrary nonlinear coverage.

1. Define nonlinear device/family evidence: constitutive laws, parameter
   intervals, initialization and a bounded state/current/phase domain.
2. Verify local Jacobian/incremental-gain or dissipativity bounds and
   nonlinear remainder bounds over that domain.
3. Couple those bounds to the measured linear blocks' residuals and prove
   that the complete tube remains inside the asserted domain.
4. Treat branch changes, junction phase slips and event-time enclosures as
   additional proof obligations, not ordinary voltage error bars.

The current demonstration uses two different audited current laws connected to
noisy measured RLC blocks and compares native physical-reference trajectories
at nodes and midpoints. A positive-differential kinetic inductor is a next
storage-law target; subcritical RCSJ libration adds phase-state obligations.
General switching/SFQ or pumped-amplifier operation remains substantially
harder.

X-parameters/harmonic conversion models are a possible **steady-state**
large-signal interface, not a replacement for causal transient evidence.
An initial project could certify a local HB root/coefficient enclosure with
model and harmonic-truncation errors. That alone would not prove stability,
startup attraction, arbitrary pulse response or behavior outside the
characterized amplitude/bias domain.

## 7. Recommended next deliverable

Build on the implemented P1/P3 baseline with **readable per-cell error-budget
diagnostics and budget-directed refinement** from P4. Use the existing
measured-block RLC, custom-component and several-block examples as benchmarks,
including voltage and current outputs.

P2 remains the source extension for independent vector schedules and exact
coherent tones. Structured multi-block bounds can sharpen the conservative
P3 proof. Keep P5 explicitly experimental until its independent evidence and
invariant-domain proof are complete. None of these milestones requires a
separate general-purpose certifier for circuits without S-blocks.

## Evidence and related documentation

Current certificate contracts:
[mathematics](mathematics.md),
[integration](integration.md),
[physical evidence](assumptions.md),
[waveforms](waveforms.md),
[vector steps](multiport.md),
[linear networks](linear-networks.md),
[custom linear components](linear-components.md),
[composition](composition.md),
[uniform steps](uniform-step.md) and
[exact-delay feedback](delayed-feedback.md).

Pinned native implementation and model references:

- [Custom devices and linear blocks](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/ae4e2a753641d715d0dcd562d6e392ff8f0b0454/docs/src/devices.md)
- [Kinetic-inductor law](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/ae4e2a753641d715d0dcd562d6e392ff8f0b0454/models/nonlinear/kinetic_inductor.jl)
- [Josephson/RCSJ model and analysis restrictions](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/ae4e2a753641d715d0dcd562d6e392ff8f0b0454/models/nonlinear/josephson.jl)
- [State-space block stamping](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/ae4e2a753641d715d0dcd562d6e392ff8f0b0454/src/modeling/blocks/state_space.jl)
- [Compiled-circuit transient controls](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/ae4e2a753641d715d0dcd562d6e392ff8f0b0454/src/analysis/transient/nonlinear.jl)
- [Legacy linear transient engine](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/ae4e2a753641d715d0dcd562d6e392ff8f0b0454/src/analysis/transient/linear.jl)
- [Harmonic-balance conventions](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/ae4e2a753641d715d0dcd562d6e392ff8f0b0454/docs/src/harmonic-balance.md)
