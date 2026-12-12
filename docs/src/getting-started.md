# Getting started

## Installation

Use **Julia 1.11 or newer**. Both packages are unregistered; from a checkout:

```julia
using Pkg
Pkg.add(url="https://github.com/CircuitDynamics/CircuitDynamics.jl")
Pkg.develop(path="/absolute/path/to/PortEmbedCertificates.jl")
```

The [example environment](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/examples/Project.toml)
pins the CircuitDynamics revision used by the experiments.

## Measurement conventions

| Input | Convention |
|---|---|
| Frequency samples | Hz; strictly increasing and including DC |
| S-parameter array | `[output_port, input_port, frequency]` |
| Measurement radius | Deterministic spectral-norm error bound for the full matrix |
| Port references | Constant, real and positive |

```jldoctest
julia> using PortEmbedCertificates

julia> data = ScatteringData([0.0, 1e9], zeros(ComplexF64, 2, 2, 2);
                           radius=1e-3, z0=50.0);

julia> size(data.s)
(2, 2, 2)
```

Analytic frequencies and damping parameters use rad/s or inverse seconds.
See [units and power waves](methodology.md#units-and-power-waves).

```@raw html
<a id="a-measured-two-port-in-its-actual-circuit"></a>
```

## A measured two-port in its actual circuit

This synthetic RLC example fits S-parameters, supplies an independently
specified component box, and certifies the loaded port-2 voltage.
For hardware, the component bounds and measurement uncertainty must be
justified independently; fit quality does not establish them.

```julia
using CircuitDynamics, PortEmbedCertificates

frequency_hz = range(0.0, 40e9; length=2001)
network = sample_rlc_scattering(frequency_hz; R=5.0, L=2e-9, C=0.5e-12)
fit = vector_fit(network; parameter=:s, poles=2, passivity=false)
model = rational_scattering(fit)
data = ScatteringData(frequency_hz, network.s; radius=2e-4, z0=50.0)

priors = rlc_family_assumptions(model;
    R=(4.98, 5.02), L=(1.998e-9, 2.002e-9), C=(0.4995e-12, 0.5005e-12),
    sigma=1e10, provenance="specified topology and independent component bounds")
sc = certify_scattering(data, model, priors)
sc.status == :bounded || error(sc.reason)

times = range(0.0, 2e-9; length=501)
run = certify_circuitdynamics_step(sc, times;
    resistances=[50.0, 50.0], capacitances=zeros(2),
    source_port=1, output_port=2, source_voltage=0.2, tolerance=0.025)
trace = run.certificate
trace.status in (:trusted, :partial) || error(trace.reason)

ball = output_ball(trace, trace.valid_until / 2)
ball.center                         # nominal voltage, V
ball.radius                         # certified error radius, V
verify_certificate(trace)
```

CircuitDynamics generates the nominal samples; the certificate encloses
model, numerical and continuous inter-sample errors. The center is the
piecewise-linear curve through those samples. See
[CircuitDynamics integration](integration.md) for topology and solver options.

## Reading the result

| Status | Meaning |
|---|---|
| Scattering `:bounded` | Complete-frequency residual bounds were established conditionally. |
| Trace `:trusted` | Every requested continuous-time segment meets the budget. |
| Trace `:partial` | Only `[0, valid_until]` meets the budget. |
| `:inconclusive` | Available evidence or sufficient witnesses did not prove the request. |
| `:inconsistent` | A verified necessary measurement check contradicts an assertion. |
| `:unsupported` | The request is outside the proof contract. |

`output_ball` refuses queries outside the trusted prefix or after guarded
proof inputs have changed. Invalid inputs and resource limits raise errors.

## Reproduce the experiments

From the repository root:

```sh
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
julia --project=examples examples/run_experiments.jl
```

Continue with the [RLC experiments](experiments.md), or compare
[bandwidth](rlc-bandwidth-pulses.md), [frequency spacing](rlc-spacing-pulses.md)
and [fit versus numerical error](rlc-fit.md).
