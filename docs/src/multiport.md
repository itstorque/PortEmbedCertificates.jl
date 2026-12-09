# Simultaneous sources and vector observables

The multi-source API certifies a **finite-horizon, zero-history, simultaneous
constant vector step** through a rational scattering multiport. Each physical
output has its own absolute tolerance and units. The returned certificate has
one common trusted time prefix.

This is a distinct interface: scalar `Embedding`, `certify_step` and scalar
`OutputBall` retain their existing shapes and meaning. Use `MultiEmbedding`,
`certify_multi_step` and `VectorOutputBall` for vector coordinates.

## One production solve, several source voltages

Load CircuitDynamics to activate the optional production adapter. Given a
bounded `ScatteringCertificate` named `evidence` for a two-port with references
`[25.0, 75.0]`, for example:

```julia
using PortEmbedCertificates, CircuitDynamics

times = collect(range(0.0, 2e-6; length=513))
run = certify_circuitdynamics_multi_step(evidence, times;
    source_ports=[1, 2],
    source_voltages=[0.2, -0.1],
    output_ports=[1, 2],
    resistances=[30.0, 90.0],
    capacitances=[1e-9, 2e-9],
    tolerances=[0.01, 0.02],       # volts, separately for outputs 1 and 2
    solver_options=(; reltol=1e-7))

simulation, proof = run.simulation, run.certificate
size(simulation.values)           # (2, 513): output × time
simulation.result                # actual CircuitDynamics NonlinearTransientResult
proof.status                     # :trusted, :partial, or :inconclusive
proof.valid_until                # common prefix, not a component's private horizon

if proof.status in (:trusted, :partial)
    box = output_ball(proof, proof.valid_until / 2)
    box.center                   # one center per output
    box.radius                   # one nonnegative radius per output
    box.labels                   # ["V(p1)", "V(p2)"]
    box.units                    # ["V", "V"]
    output_interval(proof, proof.valid_until / 2)
    @assert verify_certificate(proof)
end
```

The physical assumptions in `evidence` still need independent justification.
No grid, fit quality, native solver success or source cancellation proves
those assumptions. A coarse output grid can make interpolation bounds too
large even when the native simulation is accurate. Refine the requested grid
or request an appropriately justified tolerance; never treat an inconclusive
result as trusted.

Every listed source is a Thevenin voltage source with its listed **series**
resistance. There is no additional shunt resistor at a driven port. An
undriven port has its resistance to ground. Shunt capacitance is allowed at
any port, including driven ports. All dynamic storage starts at zero;
algebraic states are solved consistently at the applied step.

`circuitdynamics_multi_step` runs exactly one native MNA circuit containing
all sources and one state-space terminal device. It reuses the native
`RealMultiport`/`LinearStateSpaceBlock` route and returns the actual transient
result. Curves are **not** constructed by response superposition or by
centering a simulation on the proof. Source/output order is the supplied
port order; native samples must retain exactly the requested times.
`solver_options` are forwarded and solver errors propagate. `initial`,
`waveforms` and `breakpoints` cannot be overridden through solver options.

## A custom multi-environment

For general linear rational environments supply the physical reduction:

```math
\begin{aligned}
 \dot x_{\mathrm{le}} &= A_{\mathrm{le}}x_{\mathrm{le}}+B_b b+B_u u,\\
 a &= C_a x_{\mathrm{le}}+D_b b+D_u u,\\
 y &= L_y x_{\mathrm{le}}+J_y u+K_a a+K_b b.
\end{aligned}
```

With `m` scattering ports, `n` environment states, `p` source coordinates
and `q` outputs, the shapes are:

| Matrix | Shape | Matrix | Shape |
|---|---|---|---|
| `A_le` | `n×n` | `B_b` | `n×m` |
| `B_u` | `n×p` | `C_a` | `m×n` |
| `D_b` | `m×m` | `D_u` | `m×p` |
| `L_y` | `q×n` | `J_y` | `q×p` |
| `K_a` | `q×m` | `K_b` | `q×m` |

`embed_multi_environment(model; matrices..., source_units, output_units, ...)`
accepts finite exact real or real-interval matrix entries. It copies and
snapshots all matrices, the complete nominal realization and port references,
and source/output labels and units. The caller must provide a correct
index-1 reduction; higher-index circuits are not regularized automatically.
Units are explicit nonempty descriptive strings, not a dimensional-analysis
engine: the caller remains responsible for dimensionally correct coefficients.
Source amplitudes, time samples, centers and accuracy requests are finite
real values exactly representable as `Float64`; output limits may also be
positive infinity.

The convenience constructor reuses the existing verified scalar terminal
reduction rather than deriving another topology:

```julia
raw = multi_terminal_environment(evidence.model;
    source_ports=[1, 2], output_ports=[1, 2],
    resistances=[30.0, 90.0], capacitances=[1e-9, 2e-9])
embedding = embed_multi_environment(evidence.model; raw...)
proof = certify_multi_step(embedding, evidence, simulation.times;
    source_amplitudes=[0.2, -0.1],
    tolerances=[0.01, 0.02], centers=simulation.values)
```

`centers`, when supplied, must be `q×length(times)`. Omitting them uses
validated nominal midpoints; that is a proof-only calculation, **not** a
production simulation.

Differential voltage, current or other linear observables can be specified
by their own rows. For example, on a two-port with physical power-wave
references `z`, rows for `V1−V2` and current entering port 1 are:

```julia
using LinearAlgebra
z = evidence.model.z0
voltage = reshape([1.0, -1.0], 1, :) * Diagonal(sqrt.(z))
current = reshape([1.0, 0.0], 1, :) * Diagonal(1 ./ sqrt.(z))
custom = embed_multi_environment(evidence.model;
    raw...,
    L_y=zeros(2, size(raw.A_le, 1)), J_y=zeros(2, 2),
    K_a=vcat(voltage, current), K_b=vcat(voltage, -current),
    output_labels=["V1-V2", "I1"], output_units=["V", "A"])
```

These `K` rows reconstruct terminal observables directly from the waves.
They are appropriate even if the R/C reduction's default output rows use
environment states instead. The zero `L_y`/`J_y` rows in this example are
intentional: the output is completely reconstructed from `a,b`. The native
convenience wrapper outputs terminal voltages; for custom observables compute
the corresponding physical centers from the native result and pass them to
`certify_multi_step`.

## One residual operator, componentwise guarantees

For a supplied constant input vector `v`, each output projection first forms
the **directed interval matrix products**

```math
B_{u,v}=B_u v,\qquad D_{u,v}=D_u v,\qquad
J_{y,i,v}=J_y[i,:]v.
```

It then calls the existing scalar model-bound `embed_environment` and
`certify_step` using that forcing, the selected output row and a unit scalar
step. Every component uses the **same full matrix residual** and scattering
certificate. There are no independent per-drive error balls to add. Opposite
drives can cancel in the combined forcing before uncertainty acts.

Each component's enclosure holds for every admissible shared residual.
Consequently their componentwise intersection is a simultaneous output box;
this makes **no claim of independent errors or a correlation model**.
No mixed volts/amperes norm or aggregate tolerance is invented.

The common horizon is the minimum component horizon:

```math
t_{\mathrm{valid}}=\min_i t_{\mathrm{valid},i},\qquad
|y_i(t)-c_i(t)|\le r_i(t)\le\mathrm{tolerances}[i].
```

`:trusted` requires every component to cover the full requested horizon.
`:partial` requires a common nonzero prefix. If any component has no trusted
nonzero interval, the vector is `:inconclusive`, even if other outputs pass.
`output_ball` and `output_interval` refuse times beyond the common prefix.
`output_limits` are optional per-output absolute-domain guards in each
output's own units.

`bound_method=:energy`, `:uniform` and `:auto` reuse the scalar proof routes.
Uniform bounds require the same independently justified shifted-residual
evidence; they do not justify an arbitrary infinite waveform or remove
finite-grid interpolation requirements.

Before certification the complete original model snapshot must match
`certificate.model`, including references. Queries and replay check model,
environment, amplitudes, metadata, centers, tolerances and component proofs.
Mutation invalidates a result. `verify_certificate` rebuilds the projections
from the original multi-environment and amplitude vector; it is in-memory
proof replay, not an executable-object serialization format.

## Supported boundary

Supported: proper real rational scattering cores, constant positive real
port references (including unequal references), nonreciprocity, finite exact
or interval environment coefficients, zero history, simultaneous constant
source steps, linear vector observables, per-output tolerances, and a common
finite trusted prefix. The convenience native topology supports multiple
distinct Thevenin source ports and parallel R/C terminations.

Deferred and explicitly rejected: positive T-line delays (including common
or mixed arms) in the multi-source native adapter, source breakpoints other
than zero, independent pulse/PWL schedules, source-port duplication and
nonzero initial history. The scalar finite-schedule and restricted delayed
APIs are separate; they are not silently generalized to vector drives.

Full signatures and returned records are in the [API reference](api.md).
