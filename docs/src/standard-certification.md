# Standard native certification

The production trajectory remains a **CircuitDynamics native circuit solve**.
PortEmbedCertificates then proves a continuous-time enclosure about a retained
Hermite reconstruction of that solve. It does not substitute another nominal
solver, require a second device equation, or treat a solver's error estimate as
a proof.

This development workflow extends the
[scalar-conductance embedding](nonlinear-certification.md) to a conditional
class of native closed-IR circuits with multi-terminal devices and explicit
internal states. The [nonlinear API](nonlinear-api.md) lists admission, field,
tube and feature primitives; the integrated waveform API appears below.

## Inputs: the circuit, a candidate and physical evidence

The minimal additional physical input can be the measured-network evidence
when all other circuit laws and parameter values are explicitly exact model
premises. Physical tolerances, operating validity and omitted physics cannot
be inferred from nominal component values.

| Input | Meaning |
|---|---|
| Native circuit or `CircuitModelFamily` | The actual nominal assembly, oriented connections, closed device graphs, and any static parameter boxes |
| `ScatteringBlockBinding`s | Measured S-block certificates with retained port/reference conventions and causal-family, tail and operating assumptions |
| Source definitions and zero history | Owned nominal laws and, when declared, bounded source-family timing uncertainty |
| `CircuitVoltage`, `CircuitCurrent`, `CircuitState` | Selected physical coordinates, labels and declared units |
| Native time grid and solver options | Ordinary candidate-generation inputs, not the proof's validity premises |
| Optional componentwise `tolerances` | A requested accuracy target, not a condition silently invented by the package |

[`circuitdynamics_ir_network`](@ref) extracts the supported native instances,
terminals, states and parameters automatically and verifies the explicit
descriptor reduction. [`certify_ir_transient`](@ref) runs the native solver and
certifies its retained reconstruction. [`certify_ir_reconstruction`](@ref)
instead accepts a retained `HermiteTrace`, without rerunning the production
solve; its mathematical proof is valid for an arbitrary candidate, not an
authentication of a caller's solver provenance.

The state tube includes the physical parameter/source family and a forcing
envelope for the measured-block residual. A separate verified residual
supersolution closes that envelope around the actual feedback connection.
A conditional tube without this closure is **not** a trusted physical
measured-network waveform.

The integrated native workflow defaults to fixed-backbone
`transport=:history`: accepted forcing boxes are transported from their
original cells instead of repeatedly wrapping all past uncertainty into a new
axis-aligned endpoint box. The generic `validate_reachable_trace` primitive
retains its legacy `transport=:step` default. History summation has quadratic
worst-case work in the number of proof cells; it is not a constant-overhead
promise.

History mode also offers `nonnegative=:auto` (or `:off`). It verifies
zero-facet inward field bounds before restricting a coordinate to be
nonnegative. This is a co-validated invariant, not an assumption that all
states driven by positive sources stay positive. Witnesses retain the facet
checks; Jacobians still cover the candidate/physical convex hull when a
candidate has negative values. Failure to prove a facet does not authorize
clipping a state.

### One law defined once

CircuitDynamics' `constitutive_device(name, terminals, kernel; states,
parameters)` lowers `kernel(y,p) -> (q,f)` once into an owned closed
constitutive graph. Terminal voltages precede internal states in `y`.
Native simulation and verified graph evaluation use that same graph;
parameter and coordinate derivatives follow shared operator rules.
There are no per-device verifier equations or user-maintained proof Jacobians.
An opaque callback is not authenticated by running it or hashing it.

For example, the following is one capacitive quintic terminal law, not a
separate simulation/proof pair:

```julia
using CircuitDynamics, PortEmbedCertificates

load = constitutive_device("capacitive_quintic", ("p", "n"),
    (y,p) -> begin
        v = y[1]-y[2]
        q = p.C*v
        i = p.g*v+p.c*v^5
        ((q,-q),(i,-i))
    end; parameters=(; C=.25, g=.125, c=.03125))
instance = device_instance(load, "xload"; terminals=["output","0"],
    reservoir="declared load")
base = parse_netlist("""
Vdrive source 0 DC 0
Rsource source output 1
""")
assembly = ModelAssembly(ModelRegistry(),base;instances=[instance])
family = CircuitModelFamily(assembly;
    parameter_bounds=(; xload=(; g=(.125,.15625),)))
```

Each member has a **fixed** parameter choice from its declared boxes for the
entire run. These boxes are not time-varying device drift, statistical
confidence intervals or experimentally established hardware tolerances.
Unspecified parameters retain their exact stored nominal values. The proof
may conservatively lose correlations. Parameters affecting storage must
satisfy the fixed-storage restriction below.

`CircuitState("xhot","theta"; label="normalized hotspot")` selects the named
internal coordinate. Its units come from the declared model/observation
contract: a normalized thermal analogy is not automatically a temperature in
kelvins. No mixed-unit vector norm is substituted for componentwise errors.

### Sources and delay

Owned source definitions may be provided by source name. Native source-card
inference is used only when an audited conversion is available:

| Native card | Automatic physical evidence |
|---|---|
| DC | A step at time zero with zero preceding history |
| `UncertainPWL` | Its owned nominal waveform and declared fixed delay interval, without discarding uncertainty |
| Nonrepeating PWL | Its finite piecewise-linear law, requiring zero held prehistory |
| Repeating PULSE | Zero low level, positive finite rise/fall, and the admitted repeating-pulse form; immutable finite-horizon evidence evaluates corners with exact rational arithmetic |

Pulse evidence has a resource limit of 1,024 cycles over the requested
horizon. Unsupported SIN/EXP/SFFM cards, repeating PWL, nonzero PWL/PULSE
prehistory, ideal or single-pulse forms, and oversized pulse horizons
**refuse explicitly**, rather than silently using a DC value or a sampled
surrogate. Provide an admitted owned source definition instead where supported.
Ordinary source callbacks alone do not establish whole-time bounds.

CircuitDynamics' `UncertainPWL` represents a single fixed-but-unknown arrival
delay per admitted member, with its nominal member used by the native solve:

```julia
drive = UncertainPWL([0.,.25,1.], [0.,1.,0.];
    delay=(.0625,.125), nominal_delay=.09375, prehistory=0.)
```

The delay interval is not arbitrary time-varying jitter or independent
per-step resampling. The source remains an owned piecewise-linear law, and
whole-time range evaluation covers its declared family, including corners.
The physical certification route currently requires **zero initial storage
and zero source/residual history**, and the retained proof horizon must begin
at **time zero**. A nonzero start time explicitly refuses: nonzero or omitted
history is not repaired by starting the numerical trace later.

## A structurally complete synthetic workflow

The package's fixture helpers avoid repeating circuit and scattering setup.
From a development checkout containing these example files:

```julia
using CircuitDynamics, PortEmbedCertificates
include(joinpath(pkgdir(PortEmbedCertificates),"examples","standard_certification.jl"))

# Synthetic independently known RLC family, not experimental calibration.
scattering = nonlinear_measured_rlc(;samples=4001)
fixture = only(filter(f -> f.name=="quintic_ringing",
    standard_circuit_fixtures(scattering)))

certified_run = certify_ir_transient(fixture.family,fixture.times;
    blocks=fixture.blocks, outputs=fixture.outputs, sources=fixture.sources,
    hardware_regime=STANDARD_CIRCUIT_HARDWARE_REGIME,
    solver_options=fixture.solver_options,
    builder_options=(;allow_unstable_blocks=true),
    subdivisions=1, max_subdivisions=16)

certificate = certified_run.certificate
if certificate.status === :trusted
    @assert verify_certificate(certificate)
    bounds = waveform_bounds(certificate,fixture.times[end÷2])
    # bounds.nominal, bounds.lower, bounds.upper, bounds.error, bounds.units
    crossing = certify_crossing(certificate;
        output=1,level=fixture.crossing.level,direction=:rising)
    peak = certify_peak(certificate;output=1,reference=fixture.peak_reference)
else
    @info "No physical waveform claim" certificate.reason
end
```

This snippet intentionally asserts no certification outcome or error size.
The example's `allow_unstable_blocks=true` permits admission of a rational
candidate subject to the subsequent measured-family proof; it does not waive
that proof. Synthetic RLC knowledge is independently supplied by the helper,
not deduced from finite scattering samples.

For an accuracy requirement, add a finite nonnegative tolerance for **each**
selected output, in that output's units, such as a voltage tolerance and a
separate current tolerance. With no `tolerances`, `:trusted` means the computed
bounds and physical closure are proved; it does not mean they are small enough
for an unstated application target. With `tolerances`, trust also requires
every complete-cell componentwise error bound to pass. Failure returns an
explicit reason rather than loosening the target.

### Realistic-noise signal-integrity example

The development example `examples/realistic_noise_certification.jl` exercises
the same nonlinear controlled bridge at a 1 ns time scale and 50 ohm reference
impedance. Its 0.75 V source rises in 0.25 ns. The independently specified
series-RL/shunt-C calibration family has nominal values 50 ohm, 50 nH and 20 pF.
It writes and exactly rereads 8,001 synthetic Touchstone samples on 0--2 GHz
before fitting. These are generated calibration files, not laboratory VNA data.

The injected perturbation is `epsilon*cos(k)*I`; the declared deterministic
**spectral-norm** sample radius is `1.1epsilon`, not a Gaussian standard
deviation or a per-entry radius. The known family supplies the required
intersample and frequency-tail evidence.

In the recorded run, `epsilon=1e-3` gives a replayed uniform output-voltage
error bound of **21.3 mV over 0--2 ns**, meeting an explicitly requested 25 mV
budget. A 10 microvolt request on the same reconstruction is inconclusive
and refuses physical-output queries. At `epsilon=1e-4`, the 2 ns bound is
3.44 mV. Keeping the same circuit and `epsilon=1e-3` but extending the
requested window to 3 ns or 6 ns gives 35.2 mV or 74.3 mV bounds. The example
records these horizon changes explicitly rather than silently shortening
the request. Its elapsed values are first-invocation observations, not the
separate standard study's warmed timing medians.

A fixed-spacing horizon comparison in the paper artifact keeps the candidate
spacing at 20.83 ps and the proof spacing at 10.42 ps. Its 2, 3 and 6 ns
requests use 97/145/289 candidate points and 192/288/576 proof cells,
giving independently recomputed 19.9/30.6/50.4 mV bounds. Thus horizon
growth persists without coarsening the time grid. A single whole-window
residual allowance also broadens an early crossing bracket as the requested
horizon grows; a separately certified shorter request retains its own bound.

The paper also tests bounded coherent additive and tracking calibration
biases, rather than only the rapidly alternating cosine perturbation.
At amplitude `1e-3`, these fit the perturbed S-data nearly to machine
precision but give sampled reference deviations of 114 and 146 microvolts.
Their verified continuous-time bounds are 26.2 and 26.6 mV. For the additive
case, tighter native tolerances and fourfold grid refinement change the
nominal solution by only 0.338 and 0.153 microvolts. These convergence and
reference comparisons are diagnostics, not substitutes for certification.

The accompanying history-versus-reboxing comparison holds the candidate,
residual forcing cube, initial state and grid fixed, with facet refinement
disabled in both runs. These are conditional numerical tubes; only the
separate measured-loop closure authorizes physical S-block output claims.

The companion `examples/advisor_evidence.jl` adds eleven noise levels,
including the fixed-proof-grid transition from a 21.3 mV bound at
`epsilon=1e-3` to 26.3 mV at `1.25e-3`. At stress levels 0.05 and 0.1,
measured-loop closure itself is inconclusive; this is different from a
valid enclosure missing a requested accuracy target.

Its controlled ablations retain the same Hermite candidate, grid and trial
residual radius while switching parameter ranges and residual forcing on
and off. They are **conditional, nonadditive comparisons**, not independent
physical error-budget shares. In the normalized quintic case, 512 seeded
random parameter draws, four corners and the nominal member give a largest
sampled deviation of 8.52 mV versus a 226 mV certified bound. These draws vary
only the load parameters while keeping the physical RLC member fixed; the
certificate also covers the admitted operator-discrepancy class. Their ratio
is therefore not worst-case tightness over that entire class or a coverage proof.

The same driver tests exponential-diode loads behind four or ten measured
RLC sections. With the verified shifted-family evidence, the sixteen-fitted-state
case certifies 20.5 mV over 2 ns. The forty-fitted-state case solves natively
but refuses continuous-time certification within its stated proof budget.
State counts are taken from the realized state matrices, not common-pole counts.
These remain declared calibration families rather than measured-hardware
validation. A separate public measured-channel example in the paper
demonstrates nominal simulation only: its metadata lacks the DC,
deterministic calibration, intersample and tail evidence needed to authorize
a physical error bound.

## Signed, time-dependent physical outputs

[`waveform_bounds`](@ref) retains the native nominal value separately from
physical `lower`/`upper` bounds and signed `error` intervals. Parameter boxes
and forcing can produce genuinely asymmetric errors. The intervals depend on
query time; a uniform symmetric radius need not replace them.
[`output_interval`](@ref) also accepts an entire closed time interval, whose
enclosure covers all times in that interval, not sampled endpoints.

The lower-level [`validate_reachable_trace`](@ref) retains accepted subcell
error boxes and endpoint boxes, exact rational boundaries and replay options.
It can return a trusted prefix or a refusal. Public queries outside that
prefix refuse. The integrated physical certificate requires successful
whole-window measured-residual closure; its internal partial numerical tube
does not authorize physical queries after a failed closure.

[`verify_certificate`](@ref) recomputes decisive evidence.
`NativeIRField.network` holds a constructor-validated, fully immutable,
minimal proof model, not the mutable native compiler/assembly object. Its
frozen maps and device records retain an `origin_snapshot` identifying the
admitted original model. The outer physical certificate, its queries and its
replay check the association with that original model, including relevant
mutable-data changes. A content snapshot alone does not prove callback
semantics, physical model validity or empirical family membership.

## Thresholds, grazing and finite-window peaks

[`certify_crossing`](@ref) uses whole-cell exclusions and strict endpoint
brackets for continuous observations. Its result distinguishes:

- `:no_crossing`: every complete queried cell excludes the threshold;
- `:guaranteed_first_crossing`: a closed interval contains a first directed
  crossing for every admitted member, with all earlier cells excluded;
- `:possible` or `:inconclusive`: contact has not been excluded, but crossing
  existence for every member is not proved.

For plotting or comparing many point queries, use
`waveform_bounds(certificate, times)` with a nonempty vector of times. It
returns the same records as scalar queries, checking the complete model and
nested proof contents before and after the batch. It does not cache trust
using mutable-array identity.

Existence is separate from uniqueness. A first-crossing bracket need not
exclude multiple crossings inside it; uniqueness requires a verified strict
rate sign or an equivalent complete argument. Native nonlinear state-only
observations use the captured graph Jacobian and the proved field enclosure
for this rate check. Direct source/residual dependence does not justify
silently setting the corresponding unknown derivatives to zero.
Touching/grazing can remain
inconclusive, as can a family whose members may or may not cross. A threshold
query on a smooth hotspot state is not a theorem about a physical reset,
switching event or hybrid continuation.

[`certify_peak`](@ref) encloses each member's maximum on a finite closed
window. All whole-cell output ranges contribute to its upper bound; certified
pointwise lower bounds supply a valid lower bound, never a sampling-only
upper proof. `possible_peak_times` can be a union of disjoint intervals for
multimodal signals. Overshoot is relative to an **explicit reference level or
interval**, not an end value silently called steady state. Boxes may lose
time/parameter/reference correlations conservatively. Observation continuity
is a premise of the attained-maximum and crossing arguments.

For a physical wrapper, inspect `result.feature` for the detailed timing,
existence/uniqueness, peak and overshoot fields; the wrapper retains the
waveform's measured-block closure.

## Reproducing certificate performance measurements

`examples/benchmark_certification.jl` separates the retained native adapter,
reconstruction proof, full mathematical replay and a batch of 17 point queries.
It reports warmed median time, allocated bytes and GC time over three
repetitions, excluding fitting, admission and initial compilation. The CSV also
records a deterministic signature of the certificate, tube witnesses, error
bounds, residual closure, adaptive attempts and query results. Compare signatures
as well as timings when changing proof bookkeeping.

Run from the package root with an environment containing the native closed-IR
CircuitDynamics revision required by this workflow:

```sh
julia --project=/path/to/native-ir-environment -e \
  'pushfirst!(LOAD_PATH, pwd()); include("examples/benchmark_certification.jl"); BLAS.set_num_threads(1); benchmark_certification("performance.csv")'
```

The default cases are the normalized quintic, phase-state and two-block
feedback circuits. For the SI-scale quintic, call
`benchmark_certification("performance-si.csv"; cases=("quintic_ringing",),
time_scale=1e-9, impedance_scale=50.)` in the same environment. Use the same
Julia version, dependencies, thread settings and otherwise idle machine for
before/after comparisons.

Run the serialization-equivalence, snapshot-reuse and prepared-defect
regressions in that same environment:

```sh
julia --project=/path/to/native-ir-environment -e \
  'pushfirst!(LOAD_PATH, pwd()); include("test/certificate_performance_tests.jl")'
```

Each reconstruction proof shares one immutable mathematical model between its
nominal and physical fields. The original mutable native circuit is still
checked at entry and before returning the certificate, and subsequent queries
and replays retain their identity checks. Sharing this snapshot does not cache
trust across public calls or replace mathematical replay.

Identity serialization memoizes type names only within one digest operation;
it still traverses every current value and preserves the existing byte encoding.
On each exact proof subcell, reconstruction ranges and the checked defect are
reused across continuation trials. Candidate-dependent Jacobians, convex-domain
checks, facet checks and strict inclusion tests are still evaluated on every
trial. Neither optimization relaxes the proof or its refusal conditions.

## Exact matched-drive reduction, not a general DDE solver

[`matched_drive_reduction`](@ref) handles a restricted lossless line driven
by an independent Thevenin source with a verified matched source boundary.
It moves the line's fixed uncertain delay into an owned source family and
retains the reduction proof. [`certify_matched_drive`](@ref) certifies the
equivalent **downstream** native circuit and binds the waveform/features to
that reduction.

Automatic source-card extraction for this reduction is deliberately narrower
than the general native waveform route: **DC and native `UncertainPWL` only**.
Other source cards require explicit supported owned source evidence or refuse;
the general PWL/PULSE inference table above does not widen the matched-drive
reduction's contract.

The strict flat line syntax includes, for example,
`Tdrive launch 0 input 0 Z0=1 TD=0.125`
(`Tname in+ in- out+ out- Z0=value TD=delay`). Parsing such a card does not
itself prove a matched boundary or authorize a general delay-feedback claim.

Unmatched sources, extra upstream connections and upstream observations are
not covered. Zero initial line/storage/history is required. This is not a
theorem for arbitrary reflective uncertain-delay feedback, a general
reflective DDE integrator, or a time-varying jitter model. The separate
[exact-delay feedback guide](delayed-feedback.md) has its own assumptions.

## Admission boundaries and example scope

The admitted class requires constant, known **affine storage**, a verified
regular descriptor reduction, and verified `Dzn=0` **on active nonlinear
dependency coordinates**. The requirement is not incorrectly imposed on
every inactive affine coordinate. Algebraic nonlinear feedback that cannot
be eliminated under that contract refuses. Domain checks cover original
graph nodes, not just output samples.

### Instantaneous closure can exclude direct capacitive loading

The scalar measured-residual closure is a **sufficient condition**, not a
certificate for every otherwise admissible circuit topology. In particular,
directly connecting a capacitive load to the measured RLC output can expose a
high-frequency cancellation: the true block has ``S_{22}(\infty)=-1``, while a
fit may have ``D_{22}=-1+\epsilon``. The instantaneous residual-to-incident
map then has a term scaling as ``D_{aw,22}\approx-1/\epsilon``. A valid
independent residual bound must include the feedthrough discrepancy,
``\eta\geq|\epsilon|``; in this direct-capacitor reduction the required strict
scalar instantaneous contraction cannot be established from those bounds.
This obstruction can persist at **zero drive**: a quiet candidate is not a
substitute for the missing feedback closure proof.

Such a refusal does not establish physical instability or invalidate the
native circuit solution. It identifies a limitation of the current
instantaneous reduction and independent scalar residual closure. Passing a
native solve or a numerical reference comparison alone never establishes
the physical waveform certificate.

The eight positive demonstration circuits therefore retain **declared
physical isolation**, rather than claiming arbitrary direct-shunt-capacitance
support. The quintic, bridge and hotspot cases include `Llead`; the
transconductance case includes `Lgate`; the two-block case includes `Lright`.
These added physical fixture inductances are ``0.125\,Zt_0`` between the
measured port and the relevant capacitive load. The phase fixture already
has `Rbias`, the flux-wire fixture already has an inductive connection, and
the charge-capacitor fixture includes `Rlead`.
These components are part of the declared circuit and its reference model:
**the verifier inserts or tunes none of them**. They select a different,
explicit class of test circuits; they do not repair a certificate for the
original directly loaded circuit.

### Affine storage depends on coordinates

The affine-storage condition is **coordinate dependent**. A declared
nonlinear inductor can be admitted in explicit flux-state coordinates even
when its differential inductance is current dependent. The
`nonlinear_flux_inductor` fixture uses

```math
q_{\mathrm{flux}}=t_0\,\mathrm{flux},\qquad
i=I_s\tanh(\mathrm{flux}/s),\qquad
t_0\,\frac{d\,\mathrm{flux}}{dt}=v-Ri,\qquad s=1.
```

Its physical flux linkage is ``\Phi=t_0\,\mathrm{flux}``, with

```math
\frac{d\Phi}{di}
=\frac{t_0s}{I_s[1-(i/I_s)^2]},
\qquad |i|<I_s.
```

This differential inductance grows with current magnitude, while the
declared storage row is affine in the chosen coordinate. The exposed
`CircuitState("xwire","flux")` is the voltage-unit ``\Phi/t_0`` coordinate;
it is not silently relabeled as flux linkage in webers. The fixture is a
smooth kinetic-inductance analogue, not a calibrated nanowire or hybrid
hotspot law. Its explicit coordinate choice does **not** prove automatic
inversion of arbitrary constitutive relations.

Likewise, `charge_coordinate_capacitor` uses an internal voltage-like coordinate
``x=q/C_0`` and the constitutive constraint

```math
q_{\mathrm{terminal}}=C_0x,\qquad
V=x+\beta x^3,\qquad
C_{\mathrm{diff}}=\frac{C_0}{1+3\beta x^2}.
```

Storage is affine in the **provided charge coordinate**, although the physical
differential capacitance is voltage dependent. The static coefficient `beta`
can be uncertain without making that storage row uncertain. This is not
automatic inversion of an arbitrary ``q(V)`` callback.

Exact internal algebraic IR rows also refine output maps. In this example the
standalone internal equation gives ``V=x-n_r``, with ``n_r=-\beta x^3``.
The adapter checks that identity and intersects its output coefficients with
the original descriptor enclosure. This can prove the voltage independent of
instantaneous residual forcing and establish continuity without rounding a
small coefficient to zero. Terminal KCL contributions are **not** mistakenly
treated as standalone zero-current equations.

The adapter does not certify arbitrary nonlinear charge/storage in the provided
coordinates, uncertain storage
coefficients, opaque compact models, unrestricted Josephson junction models,
hybrid resets or higher-index/nonregular reductions. Smooth multi-terminal
and internal-state models are admitted only when they satisfy the same
explicit mathematical conditions; the device's familiar name is not
sufficient evidence.

`examples/standard_circuit_fixtures.jl` contains eight native scenarios:

| Fixture | Intended coverage, not an unconditional hardware claim |
|---|---|
| `quintic_ringing` | Fixed capacitive storage, quintic load and one-sided parameter boxes |
| `controlled_bridge` | Controlled sources, nonreciprocal coupling and smooth saturation |
| `smooth_transconductance` | Educational multi-terminal transconductance, not a foundry compact model |
| `electrothermal_hotspot` | Smooth internal `theta` state, explicitly a normalized thermal analogy |
| `normalized_rcsj_phase` | A normalized phase equation with fixed affine storage, not general JJ-model certification |
| `two_block_feedback` | Several measured blocks with an explicit feedback connection |
| `nonlinear_flux_inductor` | Current-dependent differential inductance with explicit affine flux-state storage; a declared smooth kinetic-inductance analogue |
| `charge_coordinate_capacitor` | Nonlinear differential capacitance with affine charge-state storage and an internal algebraic voltage constraint |

The hotspot-onset and charge-capacitor demonstrations explicitly request
``[0,3t_0]`` windows; the other fixtures request ``[0,6t_0]``. A shorter
certificate does not authorize queries after its horizon. Longer-horizon and
near-saturation requests are tested separately: failure identifies an unmet
sufficient proof condition, not necessarily a bad native solve.

These are synthetic development fixtures with independently specified model
premises. `examples/standard_certification.jl` supplies a warmed timing,
proof/replay and native corner-reference runner. Its numerical references are
diagnostics, not proofs. All eight explicitly scoped cases produced trusted
physical enclosures, passed replay, and enclosed the selected native
primitive-RLC/source-family reference trajectories at every reported grid point.
That check does not exhaust all parameter corners or replace the continuous-time
proof.

The controlled bridge proves an overshoot above its explicit 0.3 V reference
in the outward-rounded interval `[0.0279, 0.0639]` V. The charge-coordinate
capacitor proves a unique first crossing in `[1.84375, 1.96875]t0`, using the
generic nonlinear state-only readout derivative. The thermal example is
deliberately less conclusive: its broad enclosure gives only a **possible**
threshold window, not a guarantee that every admitted member triggers.

### Measured cost and practical accuracy

A frozen-source run used Julia 1.11.1 on an Apple M1 Max, one Julia thread and
one configured BLAS thread, 97 requested endpoints per circuit, and medians
of three warmed repetitions:

| Metric | Eight normalized examples | Separate 1 ns / 50 ohm quintic example |
|---|---:|---:|
| Default native solve | 18.8-58.8 ms | 32.7 ms |
| Certificate-only work | 0.886-3.38 s | 8.96 s |
| Proof / native | 19.4-57.5 times | 274 times |
| (Retained candidate + proof) / native | 27.4-68.4 times | 284 times |

These are local prototype measurements, **not** a constant-factor performance
guarantee or an exclusive-machine benchmark. Fitting/evidence, model admission,
first-invocation compilation, optional feature analysis and replay are recorded
separately rather than hidden in a nominal denominator. Replay timings also
use three warmed repetitions and check every result.

For the same 17 selected query times, checked batches were about 7.93-8.46 times
faster than repeated scalar queries, with exactly matching nominal values and
signed intervals. Batching saves repeated integrity checks; it does not weaken
the proof or accelerate the underlying native solve. The runner retains raw
repetition samples and checks that its source fingerprint is unchanged from
start to completion.

The positive examples use a synthetic, very-low-noise measurement family with
explicit topology/tail premises; they are not laboratory validation. The
refusal runner additionally exercises realistic-order 0.1% scattering noise
with an unmet tight voltage-accuracy request, longer thermal horizons,
near-saturation flux dynamics and unsupported model/evidence paths.
**Trusted means that the reported enclosure is proved, not that it meets an
unstated engineering accuracy target.** Supply componentwise `tolerances` to
require that additional claim. In particular, the thermal bands are broad,
and the direct-capacitive-loading limitation above remains unresolved.

## Standard certification API

### Source-family and integrated proof interfaces

```@autodocs
Modules = [PortEmbedCertificates]
Private = false
Order = [:type, :function]
Filter = t -> t in Main.STANDARD_API_BINDINGS
```

### Native matched-drive methods

```@autodocs
Modules = [Base.get_extension(PortEmbedCertificates, :PortEmbedCertificatesCircuitDynamicsExt)]
Private = false
Order = [:function]
Filter = t -> t in Main.STANDARD_API_BINDINGS
```
