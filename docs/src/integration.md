# CircuitDynamics integration

Load both packages to activate the optional integration:

```julia
using CircuitDynamics, PortEmbedCertificates
```

CircuitDynamics performs fitting and production transient simulation.
PortEmbedCertificates constructs the verified embedding and encloses physical,
numerical and continuous inter-sample error.

## Simulate and certify a step

Given a bounded scattering certificate `sc`:

```julia
run = certify_circuitdynamics_step(sc, times;
    source_voltage=0.2,
    resistances=[50.0, 150.0],
    capacitances=[0.0, 1e-12],
    source_port=1, output_port=2,
    tolerance=0.025, bound_method=:auto)

simulation = run.simulation
trace = run.certificate
trace.status in (:trusted, :partial) || error(trace.reason)
ball = output_ball(trace, trace.valid_until / 2)
```

The raw rational embedding must admit verified instantaneous-loop elimination.
An unreduced singular connection may require a separate physical reduction;
the adapter does not regularize it automatically.

## Terminal topology

For ``m`` ports:

| Option | Meaning | Default |
|---|---|---|
| `resistances` | Source series resistance at the driven port; shunt terminations elsewhere | `model.z0` |
| `capacitances` | Shunt capacitance at each external port, including the source port | `zeros(m)` |
| `source_port` | Thevenin voltage-source port | `1` |
| `output_port` | External terminal voltage to observe | `m` |
| `source_voltage` | Constant step amplitude | `0.2` V |
| `tolerance` | Absolute output-error budget | `0.02` V |

Resistances must be finite and positive; capacitances must be nonnegative.
These convenience parameters are exact stored scalars, not tolerance boxes.
Set `output_port` explicitly when observing a port other than the last.

`terminal_environment(model; ...)` returns the matching wave-domain matrices
without running a simulation. The fitting/conversion convenience path uses
equal real references; the core `RationalScattering` interface also supports
unequal positive real references.

## Simulation without certification

```julia
simulation = circuitdynamics_transient(model, times;
    source=time -> time < 2e-9 ? 0.2 : 0.0,
    breakpoints=[2e-9], output_port=2,
    solver_options=(; reltol=1e-7))
```

| Returned field | Meaning |
|---|---|
| `times`, `values` | Paired physical sample times and external output voltages |
| `result` | Native CircuitDynamics result |
| `backend` | `:CircuitDynamics` |
| `clock_offset` | Solver-clock translation used to establish zero delay history |
| `environment` | Matching verified terminal reduction |

List every waveform corner in `breakpoints`. Samples at source breakpoints
follow the native solver's **left-limit** convention; source metadata may be
evaluated on the right. The certificate uses the actual output samples and
encloses their discrepancy.

The simulation interface accepts callable sources, but the exported step
certificates do not certify arbitrary pulse waveforms. The earlier
`circuitdynamics_step` convenience method remains available for a resistively
terminated two-port and port-2 output.

## Exact common delay

```julia
run = certify_circuitdynamics_step(delay_data, sc, times;
    environment_provenance="specified source and R/C terminations",
    resistances=port_resistances, capacitances=port_capacitances,
    source_port=1, output_port=2, tolerance=0.025)
```

This inserts native matched T-line arms with one-way delay
`delay_data.delay/2` and applies the [finite-echo certificate](delayed-feedback.md).
The common delay must be positive with an exactly representable positive
half-delay. The core model and priors must describe the delay-removed device.

Simulation-only `delays` may specify different one-way arms; accepting that
simulation does not extend the certificate to mixed or uncertain delays.
A zero-drive startup interval establishes zero prehistory. Returned
`simulation.times` use the physical clock; the raw `result` retains the
translated solver clock.

## Solver options

`solver_options` is a named tuple forwarded to CircuitDynamics. Initial
conditions, waveform and breakpoints are controlled by the adapter.
Requested samples remain aligned even with `save_steps=true`.

| Positive-delay default | Value |
|---|---|
| Integration | Fixed-step, L-stable TR-BDF2 |
| `adaptive` | `false` |
| `method` | `:trbdf2` |
| `maxstep` | Shortest positive one-way arm delay divided by 128 |

These defaults avoid adaptive failures and trapezoidal algebraic ringing
at ideal jumps in the pinned CircuitDynamics version. They can be overridden;
native solver failures propagate. Smaller integration tolerances or steps
may improve the centers but are not themselves rigorous error bounds.

`allow_unstable_block=true` explicitly permits a fitted block whose isolated
admittance descriptor has right-half-plane poles. It does **not** establish
passivity, bypass certificate witnesses or certify closed-loop stability.
The default is `false`.

## Custom environments

Use `embed_environment` and `certify_step`, or
`certify_delayed_feedback_step`, for a caller-derived wave environment:

| Matrices | Shape |
|---|---|
| `A_le`, `B_b`, `B_u` | ``n_l\times n_l``, ``n_l\times m``, ``n_l\times1`` |
| `C_a`, `D_b`, `D_u` | ``m\times n_l``, ``m\times m``, ``m\times1`` |
| `L_y`, `J_y`, `K_a`, `K_b` | ``1\times n_l``, ``1\times1``, ``1\times m``, ``1\times m`` |

Use the [wave equations](methodology.md#4-the-actual-circuit-matters) and
the same physical connection as the CircuitDynamics simulation. Interval
coefficients may represent tolerances when the required witnesses cover them.

Only the nondelayed convenience certificate accepts `bound_method`.
Neither convenience certificate forwards the rational `output_limit` guard;
use `certify_step` directly for that requirement.
