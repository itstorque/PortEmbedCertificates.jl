# Loaded three-port circulator

This example certifies a nonreciprocal three-port with exact propagation
delay and a reactive termination. It is a synthetic validation fixture:
physical priors come from the known circuit, not from VNA data alone.

```sh
julia --project=examples examples/run_circulator.jl
```

![Circulator fits, loaded responses and conditional bounds](assets/circulator-benchmark.svg)

## Results

Black curves are independent physical references; dashed curves are actual
CircuitDynamics outputs. The accuracy request is **25 mV**.

| Panel | Experiment | Result |
|---|---|---|
| A, B | Forward and reverse RF transmission | Conditional bands using DC–80 GHz evidence |
| C | Delayed core, 150 Ω loads and 1 pF at port 2 | Trusted through **3 ns**; maximum radius **10.062302 mV** |
| D | Zero-delay, resistive control | Trusted through **2 ns**; maximum radius **1.092577 mV** |

The control is a separate circuit, not a certificate for panel C.
RF amplitude uses a linear scale so bands reaching zero have a finite,
well-defined display.

## Device and measurements

| Parameter | Value |
|---|---|
| References and source | 50 Ω; matched port-1 source, 0.2 V step |
| Core | Three parallel tanks with skew-symmetric gyrator coupling |
| Design frequency | 6 GHz |
| Bandwidth-design parameter | 1.5 GHz; not an asserted measured 3 dB bandwidth |
| Internal resistance | 2500 Ω |
| Target terminations | Port 2: 150 Ω ∥ 1 pF; port 3: 150 Ω |
| Matched-arm delay | 250 ps one way; 500 ps external common delay |
| Fit | Six common poles, 18 stored states |
| Measurement tube | Deterministic matrix-norm radius 0.0025 |

The coupling is

```math
Y_g=G_0\begin{bmatrix}0&1&-1\\-1&0&1\\1&-1&0\end{bmatrix}.
```

The [physical realization](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/examples/circulator_model.jl)
has six states and ``D=-I``. At resonance,
``|S_{21}|\approx0.980295``, ``|S_{12}|\approx0.009706`` and the maximum
singular value is approximately ``0.990050``. Reciprocity is not asserted.

### Why the 15 GHz sweep is insufficient

The 1501-point DC–15 GHz sweep does not reach the independently derived
residual tail, which starts near **54.014158 GHz**. It therefore produces
an inconclusive scattering certificate. The certified panels use an explicit
auxiliary DC–80 GHz sweep.

Equal matched arms give
``S_{\mathrm{external}}(s)=e^{-sd}S_{\mathrm{core}}(s)``.
Delay is removed before fitting: the raw-data fit RMS is about ``0.566681``,
compared with ``0.000446604`` for the core. This factorization relies on
independently specified delay support, not a phase-slope estimate.

## Simulation and certification

```julia
run = certify_circuitdynamics_step(delay_data, core_certificate, times;
    resistances=[50.0, 150.0, 150.0],
    capacitances=[0.0, 1e-12, 0.0],
    source_port=1, output_port=2,
    source_voltage=0.2, tolerance=0.025,
    solver_options=(; adaptive=false, maxstep=1e-12),
    allow_unstable_block=true,
    environment_provenance="specified source and R/C terminations")
trace = run.certificate
```

Set `output_port=2` explicitly; the multiport adapter defaults to the last
port. `allow_unstable_block` permits this fit's isolated nominal admittance
descriptor; it does not bypass the external-circuit proof.
The [integration guide](integration.md) describes the native TR-BDF2 solver
and zero-history startup.

The [finite-echo theorem](delayed-feedback.md) retains the capacitor and
delay, including delayed reflections. Shifting the already-loaded zero-delay
response would give a different circuit. The proof does not require global
feedback contraction, but it does require verified stable rational factors.
It is a finite-horizon enclosure, not an all-time stability certificate.

### Error budget

For panel C on its 2.5 ps output grid:

| Contribution | Maximum |
|---|---:|
| Physical model | 7.275342 mV |
| Numerical discrepancy | 0.123101 mV |
| Continuous chord/arrival error | 3.170332 mV |
| Total segment radius | **10.062302 mV** |

Contribution maxima occur in different cells and need not add.
The observed total error at 601 validation times is **148.139 µV**, including
fitting and integration effects. It is a diagnostic, not the certified radius.

Reducing the native integration step confirms numerical convergence:

| Maximum step | Observed total error |
|---|---:|
| 1 ps | 148.139100 µV |
| 0.5 ps | 72.384517 µV |
| 0.25 ps | 35.572686 µV |

The discontinuous excitation precludes inferring a smooth-solution order
from the method's name. The validated enclosure remains the accuracy check.

## Uniform-bound control

![Energy and uniform proofs for the separate resistive control](assets/circulator-uniform.svg)

The control removes the delay and shunt capacitor. For the unreduced
zero-delay connection with the capacitor,
``D_b=\operatorname{diag}(0,-1,0.5)`` and ``D=-I`` make ``I-D_bD`` singular.
The physical circuit can be reduced by merging capacitances sharing a
voltage; the raw wave embedding does not perform that reduction.

| Control proof | Trusted prefix at 25 mV | Maximum radius over 2 ns |
|---|---:|---:|
| Energy | 0.248 ns | 63.660732 mV |
| Uniform, 4 ps output grid | 2 ns | 1.092577 mV |
| Uniform, 1 ps output grid | 2 ns | 1.023268 mV |

The wider energy envelope is displayed under a separately verified 100 mV
budget. The uniform proof's all-time physical model term is **1.009949 mV**.
Refining the output grid reduces maximum chord error from 0.082627 to
0.005164 mV; numerical discrepancy remains about 0.0105 mV because the
internal adaptive solve is not automatically refined.

Independent KCL/echo calculations and a refined RK4 history solution validate
the fixture. They do not determine the production centers or replace the
conditional proof.
