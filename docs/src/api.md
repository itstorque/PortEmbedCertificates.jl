# API reference

The [methodology](methodology.md) and [mathematical contract](mathematics.md)
define the meaning of these APIs. Documentation is generated from the loaded
package and its CircuitDynamics extension; no fit or certificate is inferred
merely by building this page.

```@contents
Pages = ["api.md"]
Depth = 2
```

## Core package

```@autodocs
Modules = [PortEmbedCertificates]
Private = false
Order = [:type, :function]
Filter = t -> !(t in Main.LINEAR_API_BINDINGS || t in Main.NONLINEAR_API_BINDINGS || t in Main.STANDARD_API_BINDINGS)
```

### Returned records and errors

`ScatteringCertificate` records the conditional residual proof.
`CertifiedTrace` records the continuous-time enclosure and its trusted prefix;
`DelayedFeedbackTrace` is its finite-echo counterpart. Inspect `status`,
`reason` and `valid_until` before querying a trace. Use `verify_certificate`
rather than interpreting mutable proof internals yourself.

`CertifiedWaveformTrace` adds separate left/right balls at waveform corners.
`MultiCertifiedTrace` returns componentwise `VectorOutputBall` boxes with a
common prefix and per-output units and tolerances; it does not imply
statistical independence or a mixed-unit vector norm.

`CertifiedIRWaveform` retains a signed physical tube and the measured-block
residual closure. Its `:trusted` status proves the recorded bounds, not an
unstated accuracy target. Componentwise `tolerances`, when supplied, must also
pass. `IRFeatureCertificate` retains that physical closure for a threshold or
finite-window peak query. `CertifiedMatchedDrive` additionally retains the
restricted exact matched-line reduction.

`VerificationError` reports a failed verified calculation.
`UntrustedTimeError` reports a query outside a trace's trusted domain.
Neither exception means that the physical circuit is unstable.

## CircuitDynamics integration

Load `CircuitDynamics` together with `PortEmbedCertificates` to activate these
methods. They compute nominal samples with native CircuitDynamics circuits;
the separate proof layer bounds discrepancies from hardware under the stated
assumptions. See [production adapters](methodology.md#production-adapters).

```@autodocs
Modules = [Base.get_extension(PortEmbedCertificates, :PortEmbedCertificatesCircuitDynamicsExt)]
Order = [:function]
Filter = t -> !(t in Main.LINEAR_API_BINDINGS || t in Main.NONLINEAR_API_BINDINGS || t in Main.STANDARD_API_BINDINGS)
```

## Index

The [linear-network API](linear-api.md) lists descriptor reductions, explicit
component/binding contracts and compositional measured-block interfaces.
The [nonlinear API](nonlinear-api.md) covers native closed-IR admission, signed
state tubes, features, conductance embeddings and sector closure.
The [standard native guide and API](standard-certification.md) covers the
minimal-input circuit/source/S-evidence workflow, physical waveform
certification and restricted matched-drive reductions.

```@index
```
