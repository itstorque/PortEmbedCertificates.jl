# Exact linear components and native stamping

`LinearStampComponent` describes a **homogeneous**, constant-coefficient
terminal law. It does not accept a Julia callback:

```julia
using PortEmbedCertificates

laplacian = [1.0 -1.0; -1.0 1.0]
shunt = LinearStampComponent(
    "parallel_rc", 0.5laplacian, 0.25laplacian;
    terminals=["p", "n"],
    provenance="Authored ideal parallel R=4 Ω, C=0.5 F")
load = LinearComponentBinding("xload", shunt; terminals=["output", "0"])
```

In local coordinates `z`, the component contributes
`q = E*z`, `f = K*z`, with equation **`E*zdot + K*z = 0`**.
Terminal voltages and their KCL rows come first; explicitly named internal
coordinates and their equations follow. Terminal current is positive **into**
the component. Bind every terminal, including ground. Binding two local
terminals to the same external node is permitted.

The constructor copies matrices into immutable coefficient tuples. Reading
`component.E` or `component.K` returns a new matrix; changing it, or the
constructor's original matrices/name arrays, cannot change the law.
Names are normalized to lowercase and must be nonempty ordinary tokens.
Terminal and state names are unique jointly. Bindings cannot access native
time or branch-current probe pseudo-nodes.

## What is checked exactly

Each entry must be a finite real number **exactly representable as Float64**.
An integer or dyadic rational is acceptable when representable; `1//3`, Boolean
values, intervals, and nonfinite numbers are not. Write the intended stored
dyadic coefficient explicitly if rounding a physical coefficient is an
assumption. Native resistor values are different: a resistor of `3.0` Ω has
ideal conductance exactly `1//3`, which the exporter encloses, rather than
treating a rounded numerical reciprocal as exact.

For **both** `E` and `K`, rational arithmetic checks:

* each column sums to zero over the **terminal rows** (charge/current
  conservation);
* each row sums to zero over the **terminal-voltage columns** (gauge
  invariance).

State rows need not sum across rows. The checks use exact rational sums of
stored dyadics, never floating tolerances or sampled linearity detection.
They establish neither passivity nor stability, regularity, or descriptor
index. Those are separate obligations of the surrounding network and
certificate pipeline.

## Ideal transformer with an explicit constraint

An ideal turns ratio of two can be written with four terminals and one
internal winding-current coordinate:

```julia
K = [
    0.0  0  0  0   1
    0    0  0  0  -1
    0    0  0  0  -2
    0    0  0  0   2
    1   -1 -2  2   0
]
transformer = LinearStampComponent("transformer_2_to_1", zeros(5, 5), K;
    terminals=["primary_p", "primary_n", "secondary_p", "secondary_n"],
    states=["winding_current"],
    provenance="Ideal transformer: vp=2vs, is=-2ip")
turns = LinearComponentBinding("xturns", transformer;
    terminals=["input", "0", "output", "0"])
```

The final row is `vprimary - 2vsecondary = 0`; the terminal rows impose
`isecondary = -2iprimary`. Internal coordinate names are algebraic labels:
the coefficient law and provenance specify their physical units. Native
TerminalDevice metadata currently gives string-named states its default
voltage quantity; that metadata is not used as a certificate assumption.

## Native backend contract

The CircuitDynamics extension's internal helper
`_linear_component_instance(binding)` creates a `TerminalDevice` from our own
immutable tuple-backed linear kernel, with `linear=true`. No existing
`TerminalDevice`, user Jacobian, or arbitrary callable is accepted instead.
Binding names already beginning with `x` are retained; otherwise the native
instance name is prefixed with `x_`. Network assembly must reject collisions
after that normalization. All time-domain simulation remains in
CircuitDynamics; these laws introduce no separate integrator.

For backend integrations, the internal exporter
`_verified_environment_stamps(compiled_env, base_netlist, component_bindings)`
returns:

* `E::Matrix{Rational{BigInt}}`, exact in the native unknown order;
* `K::Matrix{Interval{Float64}}`, enclosing the ideal static coefficients;
* `source_stamps`, exact rational source direction vectors in that order;
* `diagnostics`, including unknown names and numerical-operator enclosure
  flags.

Primitive stamping reuses **`CircuitDynamics.compile_netlist`** with a closed
exact-rational scalar wrapper; it does not duplicate primitive stamp formulas
or parse netlist text itself. In particular, Float64 incidence constants
cannot silently promote a reciprocal to rounded BigFloat arithmetic.
Exact primitive coefficients are then enclosed outward in Float64 intervals.
Custom contributions are accumulated exactly from the stored matrices using
validated native `.rows` and `.cols`. Nodes added by custom components may
move native branch indices, so primitives are mapped by unknown name, not
assumed positional offsets.

Only native **R, L, C, V, I, E (VCVS), F (CCCS), G (VCCS), H (CCVS)** primitive
kinds are accepted initially. Mutual-inductance `K` elements are refused,
including cases involving nonrepresentable square roots. An explicit ideal
transformer law above, or a controlled-source ideal-transformer equivalent,
is supported when that is the intended physical model; an ideal transformer
alone is not equivalent to a general pair of coupled finite inductors.
Transmission-line `T` delays and unknown kinds are refused, not reduced to
their DC stamps.

The compiled environment must contain no runtime assembly groups, unfurled
constitutive blocks, multiports, or frequency-domain blocks. Every additional
instance must correspond to one supplied `LinearComponentBinding` and retain
our exact kernel type, snapshots, and terminal mapping. Native numerical
compilation is replayed to reject modified operators/order. Enclosure
comparisons against native Float64 matrices are **diagnostic**, not proof of
the physical law: the certified coefficients are the ideal stored component
laws, including exact accumulation of small capacitances.

This is a deliberately bounded backend: at most 29 local coordinates per
custom component, 512 global unknowns, 4096 primitives, and 65536 bits per
rational numerator/denominator. Nonfinite interval bounds, unsupported native
algorithms, attempted floating escapes, and complexity overruns fail
explicitly; they never silently approximate.
