# Nonlinear API

The [standard native guide](standard-certification.md) describes the
circuit-first closed-IR workflow, signed physical bounds and feature queries.
The [nonlinear embedding guide](nonlinear-certification.md) documents the
earlier scalar-conductance/sector-closure path and its narrower assumptions.
The [tube derivation](nonlinear-tubes.md) explains the coupled energy/peak
conditions and scalar sector transformation.

Audited native circuit construction is distinct from a caller-declared
mathematical reduction. In particular, `DeclaredHermiteField`,
`ScalarSectorAssumption`, `LipschitzAssumption` and
`NonlinearForcingAssumptions` retain explicit assumptions; successfully
executing their callbacks or inequalities cannot prove their physical
provenance. The native adapter derives and retains its supported circuit
maps, law bounds and reconstruction evidence.

`CircuitIRNetwork` admits the supported native closed-IR circuit; construction
alone is not a measured-feedback waveform certificate.
`validate_reachable_trace` is the lower-level signed IVP-family proof about an
arbitrary retained reconstruction. Its `:assumed` field contracts are not
upgraded to audited evidence. Use `certify_ir_transient` or
`certify_ir_reconstruction` from the [standard API](standard-certification.md#Standard-certification-API)
to retain the additional physical measured-block closure.

`certify_crossing` distinguishes existence from uniqueness; `certify_peak`
encloses a finite-window maximum relative to a declared reference. A trusted
state tube by itself does not establish a unique crossing, a unique peak, or a
steady state.

## Native IR, signed tubes, reconstruction and closure

```@autodocs
Modules = [PortEmbedCertificates]
Private = false
Order = [:type, :function]
Filter = t -> t in Main.NONLINEAR_API_BINDINGS
```

## Native simulation and certification

```@autodocs
Modules = [Base.get_extension(PortEmbedCertificates, :PortEmbedCertificatesCircuitDynamicsExt)]
Private = false
Order = [:function]
Filter = t -> t in Main.NONLINEAR_API_BINDINGS
```
