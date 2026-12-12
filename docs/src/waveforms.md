# Finite-horizon pulses and piecewise-linear sources

The scalar waveform API certifies a **complete continuous-time ball**, not
only agreement at simulator samples. CircuitDynamics supplies production
nominal centers. PortEmbedCertificates independently validates the rational
nominal trajectory, numerical discrepancy, interpolation error, and uncertain
feedback closure.

This API supports one causal scalar source and one scalar physical
output in a rational `Embedding`, including reflective and reactive
environments. It does not certify exact delays, arbitrary callable sources,
nonzero initial history, multiple drives/outputs, or an all-time bound for a
nonconstant source. A failed sufficient witness is a refusal, not evidence of
instability or an invitation to rely on sampled agreement.

The terminal adapter below uses a Thevenin voltage source. The
[linear-network adapter](linear-networks.md) also supports an independent
current source; waveform amplitudes and source energy then use amperes and
ampere-squared seconds rather than volts and volt-squared seconds.

The [raised-cosine example](raised-cosine-rlc.md) compares a PWL pulse through
a six-section physical RLC ladder and its fitted multi-block approximation.

## Replayable source evidence

```julia
# Continuous PWL: zero -> positive ramp -> negative ramp -> zero.
ramp = ScalarWaveform([0.0, 1.0, 2.0, 3.0], [0.0, 0.3, -0.1, 0.0])

# Actual discontinuous rectangular pulse, not a smoothed PWL approximation.
pulse = ScalarWaveform(
    [0.0, 1.0, 2.0],
    [0.0, 0.2, 0.0],  # left limits
    [0.2, 0.0, 0.0],  # right limits
)
source_value(pulse, 1.0; side=:left)  # 0.2
source_value(pulse, 1.0)             # 0.0 (right-continuous)
```

Schedules are finite immutable tuples copied from the caller's arrays.
Every open interval interpolates **the right value at its left knot to the
left value at its right knot**. Negative time is identically zero, so the
first left value must be zero. After the last knot, the final right value
is held constant. Set it to zero for a finite pulse train. A finite-horizon
certificate can also stop before the end of a longer schedule.

The two-argument constructor is continuous at all positive knots; it may
include a step at zero. Amplitudes and signs are unrestricted finite real
Float64 values. Knots and values must be exactly representable as Float64;
an arbitrary-precision value is not silently rounded into different evidence.
Public `source_value` rounds off-knot affine evaluation to Float64 for
simulation. The proof uses interval enclosures of the mathematical affine
law, so any resulting simulator discrepancy is still charged.

An unrecorded function such as `t -> sin(t)` is not source evidence and is
explicitly rejected. A finite sample table does not prove that an arbitrary
callable follows the interpolant between samples.

## Native CircuitDynamics centers

Load CircuitDynamics to activate the adapter:

```julia
using PortEmbedCertificates, CircuitDynamics

# sc is an already constructed ScatteringCertificate for the nominal model.
# The adapter supports any port count, but only one source and one output.
result = certify_circuitdynamics_waveform(sc, pulse, [0.0, 0.5, 1.5, 3.0];
    resistances=sc.model.z0,
    capacitances=zeros(length(sc.model.z0)),
    source_port=1, output_port=length(sc.model.z0),
    tolerance=0.02,
)
trace = result.certificate
if trace.status in (:trusted, :partial)
    ball = output_ball(trace, trace.valid_until)
end
```

The adapter merges all source knots within the requested horizon into the
simulation grid and passes those corners as native solver breakpoints. It
uses `circuitdynamics_transient` and the matching `terminal_environment`:
the selected source resistor is the Thevenin series resistance; other
resistors terminate ports; capacitances shunt external ports.

For schedules with positive-time jumps, the default is fixed-step TRBDF2,
with maximum step one eighth of the smaller source-knot/requested-grid
spacing, computed before merging. Nearly coincident source and requested
times therefore do not impose an almost-zero global step; both times remain
in the proof grid. This avoids the native adaptive LTE controller repeatedly
shrinking against an actual algebraic jump. Explicit `solver_options` override
these numerical defaults;
they never relax the certificate. Smooth PWL schedules retain the ordinary
native solver defaults.

**Native breakpoint convention:** at positive interior breakpoints,
CircuitDynamics samples are left limits. A right center is reconstructed
with the nominal relation

```math
y_{\rm nom}(t^+)=y_{\rm nom}(t^-)+J_y\,[u(t^+)-u(t^-)].
```

The operation uses the interval-enclosed `Jy`; conversion to the stored center
is rounded. The core compares that center independently against its validated
right-limit nominal value, enclosing both simulator discrepancy and all
reconstruction rounding in `numerical_right`. The trace's provenance and
`right_reconstructed` flags identify these centers transparently. At zero,
native no-delay initialization is already right sided; the left center is
the exact zero-prehistory value. Positive final-time jumps use the same
separate left/right treatment.

A solver failure remains a solver failure. A successful solver can still
produce an inconclusive trace or only a short trusted prefix. In particular,
closely spaced samples around a jump can expose native one-sided sampling
errors; their discrepancy is charged rather than hidden by merging distinct
times or accepting an inaccurate center.

## Core API and query sides

For externally obtained nominal centers:

```julia
trace = certify_waveform(embedding, sc, pulse, times;
    left_centers=left_samples,
    right_centers=right_samples,
    tolerance=0.02,
    output_limit=1.0,
    center_provenance="recorded nominal simulator, one-sided samples",
)
```

The core requires both arrays and every source knot through the horizon to
occur exactly in `times`. It never synthesizes production nominal centers.
The numerical centers are not trusted evidence: their discrepancy from
validated nominal values is enclosed even if the simulator is inaccurate.
The `Embedding` must be bound to the same nominal model as the scattering
certificate; a raw, unbound `Embedding` is rejected. For caller-derived
reductions, declaring `nominal=model` establishes identity, not correctness of
the physical circuit reduction.

At a center time, `output_ball(trace, t; side=:left)` and the default
`side=:right` return separate one-sided balls. At zero, `:left` denotes
zero prehistory. Between knots both sides return the same chord, joining
`right_centers[j]` to `left_centers[j+1]`. There is **never a smooth chord
across a discontinuity**. `output_interval` has identical side semantics.

`valid_until` is the longest **closed, grid-aligned prefix** for which every
cell and both endpoint sides pass the accuracy and output-domain guards.
In particular, a bad right limit at the final endpoint prevents including
that endpoint, even if its left limit alone passes. This may conservatively
discard the preceding open cell. The implementation does not search for a
maximal subcell stopping time. An inconclusive trace permits no queries,
including an isolated query at zero. Query rounding is itself enclosed;
it can cause a final fail-closed refusal at an exact guard margin.

`verify_certificate(trace)` checks the source, scattering/model and embedding
identities and replays the proof. Source schedules are intrinsically immutable;
caller-owned source/time/center arrays are copied. Mutation of retained
model/embedding arrays, centers, radii, proof bounds or reconstruction metadata
is detected before query or replay. Identity checking is not a claim that
the physical source or the physical environment obeys the declared premises.

## Finite-energy feedback argument

On each smooth cell the nominal zero-state equations are

```math
x'=Ax+B_u u,\qquad
a_{\rm nom}=C_a x+D_{au}u,\qquad
y_{\rm nom}=L_yx+J_yu.
```

The source's energy is integrated with outward rounding using the exact
piecewise polynomial formula

```math
\int_{t_j}^{t_{j+1}}u(t)^2\,dt
=\frac{h_j}{3}(u_j^2+u_jv_j+v_j^2),
\quad u_j=u(t_j^+),\quad v_j=u(t_{j+1}^-).
```

Jumps contribute no L2 energy but do contribute to the cumulative peak.
Slopes are bounded separately on every open cell. A verified bounded-real
witness for `(A,Bu,Ca,Dau)` yields
``\|a_{\rm nom}\|_2 \leq \beta_u\|u\|_2``. With the verified residual-loop
gain ``\beta`` and scattering residual ``\gamma_2``,

```math
\|a\|_2\leq \frac{\beta_u\|u\|_2}{1-\beta\gamma_2},
\qquad \|w\|_2\leq\gamma_2\|a\|_2.
```

These are causal prefix bounds: truncating the source after the proof time
does not change earlier outputs. For a finite pulse train, cumulative source
energy stops increasing once the source becomes zero. This avoids artificial
ongoing energy drift from adding independently persistent step-response
error balls.

Source and residual Gramians bound nominal state peaks and dynamic wave/output
terms. The same ``\eta``, ``\gamma_{21}`` and instantaneous-loop closure used
by the step proof bound residual peaks. Both small-gain denominators must be
strictly positive under interval verification.

Nominal states propagate cell by cell with a validated augmented exponential
on ``[x;u;u']``. Every source corner splits the propagation. On an open affine
cell,

```math
y_{\rm nom}''
=L_yA^2x+L_yAB_u u+L_yB_u u',
```

because ``J_yu''=0`` there. If its absolute bound is ``M_j``, the cell chord
error is at most ``h_j^2M_j/8``. The complete segment radius adds this error,
the larger of its two one-sided numerical discrepancies, and the residual
feedback model bound. Point balls omit the chord term.

This first implementation is deliberately conservative. It uses global
prefix source-energy/state/peak bounds and accumulated interval propagation;
long or ill-conditioned problems can become inconclusive even when a tighter
proof exists. No optimizer, Monte Carlo run, or sampled agreement substitutes
for an accepted directed-rounded witness.

## API reference

See the [API reference](api.md) for constructors, proof records and query methods.
