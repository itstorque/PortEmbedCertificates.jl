# Nonlinear loads connected to measured S-blocks

!!! important "Dynamic-device scope"
    The [native nonlinear certificate](nonlinear-certification.md) admits
    audited memoryless cubic and charge-free Shockley conductances.
    The kinetic-inductance study on this page remains a **native-simulation
    diagnostic**, not a certificate for nonlinear storage, thermal dynamics
    or switching. Those device classes need additional verified admission.

A measured filter or interconnect can remain a linear S-parameter block while
a connected device is nonlinear. The difficulty is not nominal simulation:
the unknown S-block error changes the load trajectory, which changes reflected
waves and feeds back through the same uncertain block.

The implemented semilinear method keeps **one fully coupled nonlinear
CircuitDynamics trajectory** as its center. PortEmbedCertificates bounds
deviations using measured-block residual evidence, validated numerical defects
and whole-domain nonlinear bounds. Extending native admission to the dynamic
devices below requires additional storage/state and physical evidence.

## Which approximations are defensible?

| Device regime | Useful approximation | Required error accounting |
|---|---|---|
| Smooth weak kinetic inductance | Differential inductor at a specified bias | Bound the omitted flux-law remainder and its dynamic effect; prove the complete current tube stays in the declared domain |
| Strong but smooth nonlinearity | Keep the full nonlinear nominal model | Bound incremental behavior and model/parameter discrepancy on a tube around that trajectory |
| Electrothermal nanowire | Include current and temperature dynamics | Retain Joule-heating feedback, thermal storage, bias and initial-state uncertainty |
| Hotspot formation, retrapping or another hybrid transition | Piecewise-smooth modes | Enclose event times, mode choices, resets and subsequent memory; ordinary linearization across a switch is insufficient |

These are not equivalent to changing the measured linear device into an
X-parameter model. Such a model becomes relevant if the **measured block itself**
is amplitude-, pump- or bias-dependent.

## Smooth kinetic-inductance wire: a useful first target

The pinned native `KineticInductor` uses

```math
\Phi(i)=L_0i+\frac{L_k}{3I_*^2}i^3,\qquad
L_d(i)=L_0+\frac{L_k}{I_*^2}i^2,\qquad L_0=L_g+L_k.
```

About bias ``I_b``, let ``\delta i=i-I_b``. Freezing the differential inductance
at ``L_b=L_d(I_b)`` omits the **exact within-model** flux remainder

```math
r_\Phi=\frac{L_k}{I_*^2}
\left(I_b\,\delta i^2+\frac{\delta i^3}{3}\right).
```

For an independently declared domain ``|\delta i|\le r``,

```math
|r_\Phi|\le\frac{L_k}{I_*^2}\left(|I_b|r^2+\frac{r^3}{3}\right),\qquad
|L_d(i)-L_b|\le\frac{L_k}{I_*^2}(2|I_b|r+r^2).
```

For zero bias and kinetic fraction ``L_k/L_0=0.9``:

| Assumed current domain | Differential-inductance variation relative to ``L_0`` | Flux error relative to ``L_0\lvert i\rvert`` for nonzero ``i`` |
|---|---:|---:|
| ``|i|\le0.1I_*`` | at most 0.9% | at most 0.3% |
| ``|i|\le0.3I_*`` | at most 8.1% | at most 2.7% |
| ``|i|\le0.5I_*`` | at most 22.5% | at most 7.5% |

**These are not output-voltage error percentages.** Reflections and resonances
can amplify their effects. Also, a flux remainder is not a voltage remainder:
since ``v=\dot\Phi``, charging an omitted series voltage requires a bound on
``[L_d(i)-L_b]\dot i``. An alternative is to use flux as the dynamic coordinate,
verify ``L_d\ge\ell_{\min}>0`` and bound the inverse current law in the state
equations.

The cubic law is itself a model assumption. Its agreement with a real wire,
unmodeled higher-order terms and temperature dependence need independent
evidence. **``I_*`` is not a switching or critical current.**

## Executed native feasibility study

```sh
julia --project=examples examples/nonlinear_nanowire_feasibility.jl
```

The driver connects a fitted two-port RLC filter to the native nonlinear
kinetic-inductance device and a 50-ohm load. It compares:

1. A primitive physical filter plus the nonlinear wire.
2. The fitted S-block plus the same nonlinear wire.
3. The fitted S-block plus a frozen ``L_0`` inductor.

The wire has ``L_g=2`` nH, ``L_k=18`` nH and ``I_*=100`` microampere.
A 2 ns PWL raised-cosine voltage pulse drives each circuit from zero storage.
All production solves are native CircuitDynamics transients; there is no
heating or switching in this illustrative wire model.

| Source peak | Sampled peak ``\lvert i\rvert/I_*`` | Observed frozen-model discrepancy / peak nonlinear output |
|---|---:|---:|
| 1 mV | 0.0882 | 0.0805% |
| 3 mV | 0.2633 | 0.7121% |
| 6 mV | 0.5191 | 2.7034% |

Halving the internal time step is checked to resolve these comparisons.
The increasing discrepancy demonstrates why freezing the inductance cannot
be treated as exact. Sampled current maxima do **not** prove an invariant
domain, and neither this table nor the constitutive inequalities constitute
a nonlinear waveform certificate.

## Heating: frozen resistance is not a small-signal model

For a constant-inductance lumped electrothermal wire,

```math
v=L\dot i+iR(i,T),\qquad
C_{\rm th}\dot T=i^2R(i,T)+P-G(T-T_b).
```

At a verified equilibrium on a differentiable constitutive branch, write ``R_0=R(I_b,T_0)``,
``R_i=\partial_iR`` and ``R_T=\partial_TR``. The electrical small-signal
impedance, with no incremental optical heating, is

```math
Z_{\rm inc}(s)=sL+R_0+I_bR_i+
\frac{I_bR_T(2I_bR_0+I_b^2R_i)}
     {C_{\rm th}s+G-I_b^2R_T}.
```

Thus ``R_0+sL`` misses both current sensitivity and dynamic electrothermal
feedback. The pinned `nanowire_network` intentionally returns **frozen-state**
RF data, not this incremental model. Thermal/electrical feedback can change
stability and latching behavior; see [Kerman et al.](https://arxiv.org/abs/0812.0290).
The scalar thermal denominator alone does not determine stability of the
complete electrically loaded circuit.

Combining temperature-dependent flux with thermal dynamics needs consistent
energy accounting: ``\dot\Phi=\Phi_i\dot i+\Phi_T\dot T``. It is not justified
to insert a temperature-dependent inductance into the constant-``L`` model
while dropping the second term.

The native SNSPD convenience API builds its own resistive readout load.
Reusing its compact electrothermal law with an arbitrary S-network needs an
explicit native device/assembly interface; replacing `load_resistance` by an
S-object is not an existing adapter operation.

## Proposed certificate and implementation path

The [conditional tube derivation](nonlinear-tubes.md) closes two interacting
uncertainties: the measured S-block residual and the incremental nonlinear
response. It requires both energy and peak bounds, plus a self-consistent
current/temperature/state domain. Failed sufficient conditions mean
**inconclusive**, not proof of instability.

| Stage | Deliverable |
|---|---|
| First | Audited smooth kinetic-inductance contract; verified state/port maps, initialization and local domain bounds |
| Numerical foundation | Native trajectory reconstruction and interval defect evaluation, with stability-aware error propagation |
| Nonlinear tube | Coupled residual/nonlinearity gain closure, direct-term checks and physical output balls |
| Sharpening | Trajectory-local Jacobians or verified incremental sector/IQC witnesses instead of a single conservative Lipschitz gain |
| Later | Biased electrothermal states, parameter/model families and hybrid event-time certificates |

Native automatic derivatives are candidate information, not interval
derivative bounds over a domain. Generic-number evaluation must cover the
whole constitutive contract, including storage and algebraic maps. No
arbitrary callback is certified merely because it runs with a new number type.

### Transmission-line boundary

A rational filter is the simplest first benchmark. A transmission line needs
care over propagation delay: an ideal delay cannot be given an arbitrarily
small complete-frequency rational-fit error. A unit-magnitude delay residual
also need not have the square-integrable impulse response required by the
present ``\gamma_{21}`` construction.

Explicit delays require retained history and appropriate causal peak/energy
gains in the nonlinear theorem. The existing linear [exact-delay
certificates](delayed-feedback.md) do not automatically certify a nonlinear
termination. Nonlinear loads also generate harmonics and intermodulation:
the S-block evidence must cover those frequencies, DC and startup, and the
measured device must remain within its independently justified linear regime.

### Biased initial conditions

An already biased nanowire may have nonzero current, temperature, magnetic
energy and line history. These must be bounded and included. The present
zero-storage adapters cannot silently stand in for that operating point.

## Native model sources

The feasibility study uses the pinned CircuitDynamics revision, not an
assertion about every later release:

- [Kinetic-inductor law](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/ae4e2a753641d715d0dcd562d6e392ff8f0b0454/models/nonlinear/kinetic_inductor.jl)
- [Nanowire regimes, frozen RF and model limits](https://github.com/CircuitDynamics/CircuitDynamics.jl/blob/ae4e2a753641d715d0dcd562d6e392ff8f0b0454/docs/src/nanowires.md)
