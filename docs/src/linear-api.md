# Linear-network API

See [linear networks](linear-networks.md) for the production workflow,
[custom components](linear-components.md) for the stamp contract, and
[composition](composition.md) for the multi-block proof.
The [main API reference](api.md) covers residual, trace and query interfaces.

`CircuitVoltage` and `CircuitCurrent` select oriented electrical observations.
`CircuitState(instance, state)` selects an explicitly named native internal
coordinate; its declared units are retained rather than inferred to be volts
or kelvins. It is also used by the
[standard native certification workflow](standard-certification.md).

## Evidence, components and descriptor reductions

```@autodocs
Modules = [PortEmbedCertificates]
Private = false
Order = [:type, :function]
Filter = t -> t in Main.LINEAR_API_BINDINGS
```

## Native circuit adapters

```@autodocs
Modules = [Base.get_extension(PortEmbedCertificates, :PortEmbedCertificatesCircuitDynamicsExt)]
Private = false
Order = [:function]
Filter = t -> t in Main.LINEAR_API_BINDINGS
```
