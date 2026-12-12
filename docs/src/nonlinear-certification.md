# Nonlinear embedding certificates

!!! note "Scope of this guide"
    This page documents the scalar-conductance embedding and sector-closure
    path. The newer [standard native certification guide](standard-certification.md)
    covers supported multi-terminal/internal-state closed-IR circuits,
    constant affine storage, source families, signed tubes and threshold/peak
    queries. Restrictions stated below apply to this earlier adapter, not to
    every native IR construction; neither route claims unrestricted nonlinear
    storage, arbitrary compact models or hybrid-reset certification.

The objective is a waveform enclosure for a **measured linear S-block embedded
in a circuit with nonlinear elements**. The production trajectory remains a
CircuitDynamics simulation of the fully coupled nonlinear circuit.
PortEmbedCertificates verifies a reconstruction of that trajectory and
propagates measured-network uncertainty through the actual feedback connection.

!!! important "A hardware-conditional claim"
    A certificate covers every hardware realization satisfying the recorded
    measurement, constitutive, operating-domain and initialization evidence.
    It does not establish that an unspecified physical device satisfies those
    premises. A small fit residual, passivity enforcement and native solver
    convergence cannot replace that evidence.

## Implemented native class

The experimental adapter supports an audited linear RLC/controlled-source
backbone with measured S-block bindings and owned scalar memoryless laws:

- `AuditedCubicConductance`: ``i=g_1v+g_3v^3``, with nonnegative coefficients.
- `AuditedShockleyDiode`: a **charge-free** exponential current law, not a
  full semiconductor compact model.
- With the CircuitDynamics constitutive-proof-IR development interface,
  previously unknown smooth charge-free scalar conductances expressed in a
  closed native operator graph. These need no PEC-specific equations.

Both carry physical parameter intervals, a finite voltage-validity domain and
provenance. `NonlinearConductanceBinding` supplies oriented terminals.
The joint verified reduction must have exactly zero instantaneous
nonlinear-current-to-nonlinear-voltage map, ``D_{zn}=0``. The lower-level
sector transformation supports more general verified direct loops, but this
first native admission deliberately refuses them.

Use `circuitdynamics_nonlinear_network` to build the actual native circuit and
`certify_circuitdynamics_nonlinear_network` with explicit continuous PWL
`sources` and per-output `tolerances` to run and certify it.
Construction requires `hardware_regime=(; lti_power, bias, temperature)`,
with explicit nonempty applicability assertions. These are retained physical
premises, not conclusions inferred from the fit.
All initial storage and residual history are zero. The first native result
is full-horizon trusted or inconclusive; it does not automatically shorten
a failed physical claim. Queries outside the certified domain refuse.
See the [nonlinear API](nonlinear-api.md) for constructors and options.

Arbitrary callbacks, nonlinear storage, thermal/phase states, hybrid resets,
delays and higher-index reductions are not admitted by this adapter.

### Single-source lowered-IR conductances

The local CircuitDynamics branch `feat/constitutive-proof-ir` supplies a
closed constitutive operator graph. The pinned development dependency predates
this interface; the generic path requires that branch or a later revision
containing it. The original audited cubic/diode path remains available without
the new interface.

Write the law **once**:

```julia
device = CircuitDynamics.constitutive_conductance("custom_load",
    (v,p) -> p.g*v + p.c*v^5; parameters=(;g=0.2,c=80.0))
binding = NonlinearConductanceBinding("xload",device;
    terminals=["output","0"])
```

The builder creates an immutable operator graph. Both the actual native solve
and proof evaluation execute that graph, not separate device formulas.
Coordinate and parameter derivatives are generated from shared operator rules;
PEC computes whole-domain slopes and parameter-discrepancy bounds.
This is not a claim that one execution authenticates an arbitrary opaque
callback. Construction freezes the graph's constants and supported control
flow; the original builder is not executed during simulation or verification.
Existing opaque `TerminalDevice` callbacks are not silently upgraded.

Alternatively, pass an environment `CircuitDynamics.ModelAssembly` directly
to `circuitdynamics_nonlinear_network`, with measured blocks supplied through
`ScatteringBlockBinding`s as usual. Its explicitly bound instances must all be
supported closed-IR conductances: laws, nominal parameters and terminal maps
are extracted automatically. Unbound frequency-domain blocks and unsupported
instances refuse rather than being ignored.

`circuitdynamics_conductance(device)` exposes the same conversion when an
explicit law binding is useful. Parameters default to **exact stored model
values**. Optional `parameter_bounds=(;g=(lo,hi),...)` describes a physical
parameter family without another equation. An omitted `voltage_domain` is
derived from the whole-cell nominal voltage range plus the requested error
tube; this candidate domain is then checked by interval evaluation and
self-consistent closure. It is not inferred empirical model validity.
The result records these semantics in `evidence.constitutive_models`.

The first generic admission is still **scalar, memoryless and charge-free**,
with the existing verified `Dzn=0` and supported linear-backbone restrictions.
The native IR can express more general charge/static equations; their storage
regularity and nonlinear algebraic reduction are not yet automatically
certified. Supported smooth operator graphs are not unrestricted Julia code:
state/parameter-dependent branches, floating extraction and unsupported
operators refuse. Every intermediate node, including an unused one, is checked
for finite guaranteed intervals and full-domain decorations. Native folding
cannot silently erase a closed graph's domain restrictions.
Sampled storage discovery, energy tags and rounded
compiled matrices alone remain insufficient.

The executable `examples/constitutive_ir_embeddings.jl` compares unknown
quintic and saturation loads behind a noisy measured RLC block with explicit
physical-RLC reference circuits. To use the local checkout from the PEC
directory, create a separate environment instead of changing the pinned one:

```julia
using Pkg
Pkg.activate(;temp=true)
Pkg.develop([PackageSpec(path="../CircuitDynamics.jl"),PackageSpec(path=".")])
Pkg.add("IntervalArithmetic")
include("examples/constitutive_ir_embeddings.jl")
constitutive_ir_embeddings_main()
```

With 4,001 synthetic scattering samples over 0--2 Hz and 129 native state
endpoints on 0--2 s, the example certifies voltage radii of **2.183 mV**
(uncertain quintic parameters) and **2.285 mV** (exact saturation parameters).
Both replay and the explicit physical-RLC reference comparisons pass.
The 65 reference queries per case are numerical diagnostics, not the proof.
The proof uses whole-cell Hermite reconstruction and coupled uncertainty
closure throughout the continuous horizon.

The measurement grid matters independently of the time grid: retaining only
501 frequency samples in this fixture gives 15.15/16.19 mV voltage radii on the
same time/proof grid, insufficient for the requested 10 mV accuracy. Refining
the measurement evidence, rather than loosening the tolerance, makes the
demonstration pass. These are synthetic data with independently specified RLC
family evidence, not experimental calibration results.

Scattering evidence can be the only *additional physical evidence* when all
other declared component laws and values are explicitly exact model premises.
Physical tolerances, omitted physics, validity domains and initial uncertainty
cannot be deduced from nominal parameters. These belong in metadata/evidence,
not duplicate constitutive equations. Source schedules, initial conditions,
outputs and accuracy targets remain normal run inputs. See the
[development priorities](development-proposal.md).

## What hardware consistency means

For the recorded physical observable, the intended guarantee is

```math
y_{\rm physical}(t)\in[f(t)-r(t),f(t)+r(t)],
\qquad 0\le t\le T_{\rm valid}.
```

The quantifier is over the complete admitted family, including uncertain
measured-network realizations, nonlinear-device parameters and initial data.
It is not a comparison with one preferred circuit fitted to the same samples.

| Evidence | Required interpretation |
|---|---|
| Calibrated S-data | Correct port ordering, positive real reference impedances, wave definition, reference planes and complex measurement-error bounds. |
| Unmeasured frequencies | Independently justified DC, between-sample and high-frequency behavior, including the damping/tail assumptions used by the residual certificate. |
| Operating regime | The measured subnetwork remains linear and time invariant at the actual power, bias and temperature, including incident reflected waves. |
| Nonlinear elements | The actual current/charge/flux/state laws, parameter sets, initial conditions, and omitted-physics discrepancy on the entire certified domain. |
| Sources and observations | The exact certified waveform representation, clock and one-sided jump conventions; physical output coordinates and units. |
| Initialization and history | Consistent stored energy and residual memory; a biased history cannot be silently replaced by zero. |

Measurement bounds must have their own provenance. If they were obtained from
a statistical confidence calculation, the deterministic result is conditional
on the stated measurement event; it does not silently become an unconditional
worst-case hardware guarantee.

Nonlinear loads generate harmonics and intermodulation. An in-band source does
not make the incident waves at the measured block narrowband. The complete
frequency evidence remains necessary.

### Check a declared incident-wave limit

An optional finite `incident_wave_limit` can be retained in the network or
tightened for a certification run. It bounds the aggregate Euclidean amplitude
of the concatenated real incident power waves, in ``\sqrt{\mathrm W}``.
The guard compares it with the **proved** incident-wave peak, including
reflected feedback and physical uncertainty, not with sampled source voltage.
A run-level option cannot disable or relax a network-level limit.

Failure means the supplied operating limit was not proved, not that the
hardware necessarily exceeded it. Without a supplied limit, the result records
`:external_lti_premise`. Neither a descriptive assertion nor a passing amplitude
guard proves calibration validity, temperature control or absence of heating.
A CW compression specification also needs a justified conversion before being
used as an arbitrary-waveform limit.

## Verification pipeline

1. Retain the measured-block residual certificate and its physical assumptions.
2. Verify the supported circuit reduction and its maps to native states,
   incident waves, nonlinear-device variables and physical observations.
3. Run the full nonlinear nominal circuit in CircuitDynamics.
4. Construct the owned endpoint-Hermite state reconstruction described below.
5. Enclose its continuous equation defect and all initial/output-map errors.
6. Bound nonlinear incremental response on a proposed whole-domain tube.
   Apply sector centering where its hypotheses hold.
7. Close measured-S and nonlinear feedback together; verify peak bounds and
   every domain-inclusion condition.
8. Expose only the proved output/time scope and recompute decisive inequalities
   during replay.

An accuracy-budget failure differs from unsupported circuit structure,
insufficient evidence, or an inconclusive sufficient bound. None of these
alone proves the physical circuit unstable.

## Sector centering without changing the model

For a scalar law with a verified derivative sector
``m\le N'(v)\le M``, set ``k=(m+M)/2`` and subtract ``kq`` from its
incremental error channel. The remaining incremental Lipschitz constant is at
most ``(M-m)/2``. For ``[m,M]=[0,L]``, that is ``L/2``.
The known slope is retained in the comparison scaffold; the production
nonlinear law is not replaced by a linear resistor.

The direct algebraic loop and **all** state, incident-wave and output paths
must be transformed. A singular or unverified loop inverse is refusal.
Gains must then be recomputed, so halving the slope bound is not a promise to
halve the final output radius.

This reasoning applies to scalar sectors and appropriately verified diagonal
or symmetric-Jacobian sectors. Arbitrary vector monotonicity and ordinary
device passivity do not license a universal ``L/2`` replacement. See the
[tube derivation](nonlinear-tubes.md) for the transformation identities.

## Default numerical interface: endpoint Hermite

The baseline interface does not depend on a particular native integrator's
dense-output implementation. It retains independent differential-state
endpoints, their times, and per-cell endpoint rate candidates.

For ``h=t_{k+1}-t_k`` and ``s=(t-t_k)/h``, the retained curve is

```math
\widehat x(t)=
(2s^3-3s^2+1)x_k+h(s^3-2s^2+s)v_k^+
(-2s^3+3s^2)x_{k+1}+h(s^3-s^2)v_{k+1}^-.
```

States agree at adjacent endpoints. Rates may differ across a source corner;
cells must respect the source's jump conventions.
Rounded endpoint rates define the candidate polynomial; they need not be
exact solution derivatives. They can be evaluated from the audited nominal
field without accessing solver-specific interpolation internals.

The proof uses the **actual polynomial derivative** and encloses

```math
d(t)=\dot{\widehat x}(t)-F_{\rm nominal}(t,\widehat x(t),u(t))
```

over complete cells, not only endpoints. Directed rounding includes time
differences, coefficients, values and derivatives. Numerical propagation
must remain inside its assumed domain throughout each cell. A bound for the
known nominal model is not, by itself, a bound for measured-S uncertainty.

For example, consider ``F(x)=-x`` on ``[0,1]`` with candidate endpoints
``x_0=x_1=1`` and rates ``v_0=v_1=-1``. The Hermite curve is
``1-t+3t^2-2t^3``. Its defect is ``t(1-t)(5+2t)``: zero at both
endpoints, but ``3/2`` at the midpoint. Field-matched endpoint rates alone
would miss the error completely.

If the reported output center differs from the physical observation of this
state reconstruction, its interpolation/lift discrepancy is an additional
budget. Physical-unit conversion and interval-query rounding also belong in
the enclosure.

## Validation versus experimental evidence

A useful synthetic test replaces the fitted S-block by the known RLC network
from which noisy S-data were generated, leaving the same nonlinear environment,
source and initialization. Native waveform agreement, between-node checks and
step refinement are important regression controls.

The proof is still supplied by the residual, defect, feedback and domain
witnesses, not by the maximum observed difference. Synthetic measurements are
not experimental calibration. Applying the same workflow to hardware requires
the independent evidence listed above.

The [nonlinear physical study](nonlinear-environments.md) distinguishes kinetic,
thermal and switching models. A supported static conductance law does not
silently cover nonlinear storage, junction phase dynamics, heating, hybrid
resets or exact delayed nonlinear feedback.

## Worked synthetic example

```sh
julia --project=examples examples/nonlinear_certified_embeddings.jl
```

![Explicit physical RLC, nonlinear S-block approximation, certified bands and frozen-load controls](assets/nonlinear-embeddings.svg)

The measured subnetwork is a series-RL/shunt-C two-port. The surrounding circuit
contains a source resistor and an additional series inductor, shunt capacitor,
resistor and nonlinear conductance. The physical reference replaces only the
fitted S-block with primitive R/L/C components; **both circuits retain the same
full nonlinear load**.

This is a low-frequency SI-normalized fixture: nominal measured-network
``R=L=C=1`` in ohms, henries and farads. Time is seconds, not nanoseconds.
The demonstration uses 4001 synthetic measurements over 0--2 Hz, perturbations
of at most ``10^{-5}``, measurement radii ``2\times10^{-5}``, independent
approximately 0.1% RLC/constitutive parameter boxes, and a 0.6 V PWL drive.
There are 257 native state snapshots and 32 proof subcells per interval.
The RLC boxes describe the **measured subnetwork**; surrounding linear
component and source values are declared exact in this first native admission.
Their manufacturing tolerances are not silently included.

| Load | Certified voltage radius | Observed native physical-reference voltage difference | Frozen-load change / peak voltage |
|---|---:|---:|---:|
| Cubic conductance | 1.921 mV | 0.359 microvolt | 2.61% |
| Charge-free Shockley diode | 2.331 mV | 0.342 microvolt | 4.15% |

Both certificates cover the full closed interval ``[0,2]`` s under a 5 mV
voltage budget and replay successfully. The proved aggregate incident-wave
peaks are about 0.3041 and 0.3043 ``\sqrt{\mathrm W}``, below the declared
0.4 limit. Current-output boxes are returned separately in amperes.

The plotted physical reference is a tighter-tolerance **numerical** native
solve, not an exact analytical solution. Its 129 selected node/midpoint
comparisons are diagnostics; continuous coverage follows from the certificate.
Rendering interpolates displayed band samples.
The orange frozen-load curve is a separate zero-bias tangent-model control,
not an extra premise and not entitled to reuse the nonlinear certificate.
The lower panels show why discarding the nonlinearity needs its own discrepancy
budget. No experimental hardware membership follows from this synthetic test.
