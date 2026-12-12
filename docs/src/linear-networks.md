# Larger linear circuits and measured blocks

The native linear-network interface implements three extensions together:
larger RLC/controlled-source environments, explicitly declared custom linear
components, and several separately measured S-blocks in one circuit.
**CircuitDynamics still performs every production transient solve.**

Every certified connection here contains one or more measured S-blocks.
Standalone linear circuits may be validation references; their general-purpose
certification is not a separate product goal.

For a complete pulse comparison with a physical 20-component circuit, see the
[multi-resonant raised-cosine example](raised-cosine-rlc.md).

| Supported now | Boundary |
|---|---|
| Native R/L/C and independent V/I sources | Known constant stored component values; external component tolerance boxes are not inferred |
| E/F/G/H controlled sources | The complete connection must admit the verified reduction and gain witnesses |
| Ideal transformer constraints | Explicit custom law or E/F equivalent; native mutual-inductance `K` cards are not yet supported |
| Audited custom linear components | `LinearStampComponent`, not arbitrary Julia kernels or sampled linearity promises |
| Several measured fitted blocks | Separate references, data grids and evidence; one coupled residual-loop proof |
| Several constant V/I drives and outputs | Componentwise units/tolerances and one common trusted prefix |
| Finite scalar pulse/PWL drive | Exactly one independent source and one observable in the waveform adapter |

Nonlinear devices, exact delays, uncertain descriptor storage coefficients,
higher-index constraint differentiation and general initial histories remain
outside this interface. Existing [exact-delay paths](delayed-feedback.md)
retain their separate contracts.

## Build the actual circuit

Given a bounded scattering certificate `sc` for a two-port:

```julia
using CircuitDynamics, PortEmbedCertificates

block = ScatteringBlockBinding("xfilter", sc;
    ports=[("input", "0"), ("blockout", "0")])

network = circuitdynamics_linear_network("""
    Vdrive source 0 DC 0
    Rsource source input 50
    Lseries blockout output 1e-6
    Cload output 0 1e-10
    Rload output 0 50
    Ebuffer buffered 0 output 0 2
    Rbuffer buffered 0 1000
    """;
    blocks=[block],
    outputs=[CircuitVoltage("output"), CircuitCurrent("lseries")],
    provenance="specified RLC ladder, voltage buffer and measured filter")

times = collect(range(0.0, 1e-6; length=1025))
run = certify_circuitdynamics_network_step(network, times;
    source_amplitudes=[0.2],
    tolerances=[0.025, 0.001])

if run.certificate.status in (:trusted, :partial)
    box = output_ball(run.certificate, run.certificate.valid_until / 2)
    box.units                         # ["V", "A"]
    @assert verify_certificate(run.certificate)
end
```

Independent source names are normalized and sorted in `network.source_names`.
Amplitudes follow that order; `network.embedding.source_units` records volts
or amperes per coordinate. All independent sources are supplied explicitly.
Netlist DC/AC or waveform defaults are not hidden additional drives.

Each S-block port is an oriented `(positive, negative)` pair. Ground is
explicit; differential ports and differential voltage observations are
supported. A source at zero applies a step to zero stored energy, not to an
already biased operating point.

`circuitdynamics_network_step` runs the same native circuit without claiming
a physical certificate. Both adapters return the actual native `result`;
`simulation.values[output,time]` contains the selected physical observables.
Solver options follow the [integration contract](integration.md).

## Several fitted blocks

Bind each block separately; do not identify a multiport with multiple physical
devices merely because both have several ports.

```julia
left = ScatteringBlockBinding("xleft", left_sc;
    ports=[("input", "0"), ("middle", "0")])
right = ScatteringBlockBinding("xright", right_sc;
    ports=[("middle", "0"), ("blockout", "0")])
# Pass blocks=[left, right] to the same network constructor.
```

The common `middle` node need not appear in a resistor or capacitor card.
The builder creates exact zero-current bookkeeping probes so native
compilation retains every block port, without adding a shunt conductance.
It then places both actual fitted instances into one native MNA solve.

The [composition theorem](composition.md) retains each block's data grid,
references and physical assumptions. It closes the full coupled environment
against the ordered block-diagonal residual. It neither assumes independent
errors nor adds separately simulated output balls.

## Custom components and transformers

```julia
laplacian = [1.0 -1.0; -1.0 1.0]
rc = LinearStampComponent("parallel_rc",
    1e-10laplacian, 0.02laplacian;
    terminals=["p", "n"], provenance="declared exact linear RC stamp")
load = LinearComponentBinding("xload", rc; terminals=["output", "0"])
# Pass components=[load], omitting the replaced primitive C/R cards.
```

The [component guide](linear-components.md) defines conservation, gauge
invariance, internal coordinates and a complete ideal-transformer example.
An alternative ideal transformer with turns ratio two uses:

```text
Eprimary primary 0 secondary 0 2
Fsecondary secondary 0 Eprimary -2
```

Leakage and magnetizing inductors may be represented explicitly when that
equivalent circuit is the independently justified physical model. No ideal
transformer is silently substituted for a general coupled-inductor `K` card.

## Scalar pulses through the larger network

For a network with one source and one observable:

```julia
source = ScalarWaveform([0.0, 1e-7, 2e-7],
    [0.0, 0.2, 0.0], [0.2, 0.0, 0.0])
run = certify_circuitdynamics_network_waveform(network, source, times;
    tolerance=0.025)
```

Construct that `network` with only the desired scalar output. Source corners
are merged into the native/proof grid, and the same one-sided reconstruction
and discrepancy checks as the [waveform adapter](waveforms.md) apply.
Source units are those of its native V/I source. Independent vector schedules
and vector pulse outputs remain future work.

## What the extraction verifies

The environment is first compiled without the measured blocks. Primitive
stamping reuses the native compiler with a closed exact-rational scalar type.
This matters: wrapping a rounded native `1/R` coefficient in a point interval
would certify that numerical approximation, not the declared resistor.
Custom contributions are accumulated from immutable declared laws in verified
native coordinates. Numerical compilation is also checked against the
supplied topology and bindings.

For environment variables `v`, nominal S states `x`, incident waves `a` and
residual `w`, the builder combines:

```math
\begin{aligned}
E_e\dot v+K_ev+T^\top i &= B_u u,\\
\dot x &= A_0x+B_0a,\qquad b=C_0x+D_0a+w,\\
Tv &= Z^{1/2}(a+b),\qquad i=Z^{-1/2}(a-b).
\end{aligned}
```

`T` is the exact oriented port incidence. The resulting **joint** descriptor
is reduced, rather than assuming that a separately eliminated wave
feedthrough loop is nonsingular.

`reduce_linear_descriptor` proves rank using exact rational row/column
operations. It checks an exact identity
`L*E*Tstate = diag(I_rank,0)`, then encloses the algebraic inverse and Schur
complements with directed rounding. No floating rank threshold,
pseudoinverse, artificial conductance or numerical differentiation enters
the proof. Singular/higher-index or insufficiently resolved algebraic
connections refuse explicitly.

The resulting `DescriptorEmbedding` uses the existing scalar/vector residual
and waveform proofs. Its states already contain the nominal block dynamics;
it must not be re-embedded as another uncoupled S-block.

All stored component scalars are exact proof inputs. The certificate remains
conditional on physical component laws and measured-block evidence, including
unmeasured behavior. `verify_certificate(network)` checks the retained native
identity, scattering evidence and reduction; a trusted *waveform* additionally
requires the gain/accuracy tests in the returned trace.

## Observables, initialization and limits

- Voltages may be node-to-ground or differential.
- Primitive `L/V/E/H` currents, resistor currents, independent current sources
  and `F/G` controlled-source currents have explicit algebraic maps.
- Capacitor currents and arbitrary custom-device currents can require
  derivative observables. They currently refuse rather than using unverified
  finite differences. Ideal source jumps can produce impulse currents for
  which no finite pointwise ball exists.
- Storage starts at zero. General warm-start, initial-energy and delay-history
  evidence is not added by this interface.
- The joint descriptor currently has a hard dimension limit of 128 and
  explicit exact-arithmetic work/bit limits. A custom component supports at
  most 29 local coordinates. Resource limits are numerical proof boundaries,
  not assertions about physical circuit size.
- `allow_unstable_blocks=true` permits a problematic isolated nominal
  admittance representation when explicitly requested. It does not bypass
  the connected-circuit stability or uncertainty-loop witnesses.

Run the complete synthetic fitting examples with:

```sh
julia --project=examples examples/linear_networks.jl
```
