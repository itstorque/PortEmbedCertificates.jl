# RLC circuit experiments

The RLC experiments show successful certification, loss of a trusted prefix
and explicit refusal when measurement or physical evidence is inadequate.

```sh
julia --project=examples examples/run_experiments.jl
```

## Circuit and evidence

The two-port consists of a series resistor and inductor with a shunt output
capacitor.

| Parameter | Physical value | Independent component bounds |
|---|---:|---:|
| ``R`` | 5.004 Ω | [4.98, 5.02] Ω |
| ``L`` | 2.001 nH | [1.998, 2.002] nH |
| ``C`` | 0.5002 pF | [0.4995, 0.5005] pF |

CircuitDynamics samples its S-parameters, adds bounded complex noise and
fits a two-pole rational model. The nominal transient uses that S-block in
CircuitDynamics, driven by a 0.2 V step with 50 Ω source and load.

| Measurement/proof input | Value |
|---|---|
| Sweep | 2001 points, DC–40 GHz |
| Generated entrywise noise | Bounded by ``10^{-4}`` |
| Full-matrix measurement radius | ``2\times10^{-4}`` |
| Analytic-strip margin | ``\sigma=10^{10}\,\mathrm{s}^{-1}`` |
| Output horizon and grid | 2 ns, 501 samples |

The component box supplies shifted-gain and residual-tail bounds. The known
realized component values are used for independent validation, not to tighten
the certificate.

## Certificate outcomes

Results use the pinned example environment. Radii depend on the fit, physical
priors, solver configuration and requested output grid.

| Case | Accuracy request | Outcome | Maximum radius over 2 ns |
|---|---:|---|---:|
| Noisy fitted RLC | 25 mV | Trusted, 2 ns | 10.68 mV |
| 25 Ω source / 100 Ω load | 40 mV | Trusted, 2 ns | 12.16 mV |
| Higher bounded noise: matrix radius 0.0016 | 25 mV | Trusted, 2 ns | 13.09 mV |
| Large uncertainty: matrix radius 0.016 | 25 mV | Partial, 0.332 ns | 49.73 mV |
| Only 21 frequencies | 5 mV | Inconclusive | 3.265 V |
| Sweep ends at 1 GHz | 25 mV | Inconclusive: missing coverage | — |
| Passive-data outlier outside its tube | 25 mV | Inconsistent | — |
| Deliberately wrong ``L,C`` model | 10 mV | Inconclusive | 1.373 V |
| No residual-tail evidence | 25 mV | Inconclusive | — |

The large-uncertainty case has a maximum radius of 24.96 mV **within its
trusted prefix**. A finite radius outside that prefix does not meet the
requested accuracy.

![Fitted RLC and certified output ball](assets/noisy-rlc.svg)

![Mismatched source and load with certified output ball](assets/mismatched-load.svg)

## Interpreting a refusal

| Cause | Interpretation |
|---|---|
| Coarse frequency grid | Between-sample uncertainty is too large despite a good particular fit. |
| Insufficient bandwidth | A gap remains before the justified tail begins. |
| Passive-data outlier | A necessary measurement check contradicts the asserted physical class. |
| Wrong macromodel | The uncertainty exceeds the requested accuracy; the observed error is 27.36 mV. |
| Missing physical prior | Finite-band measurements do not supply a complete-frequency bound. |

An inconclusive certificate is not an instability diagnosis.
Certified balls cover all admitted devices; agreement with one physical
reference cannot replace that worst-case requirement.

## Breakdown of the linear operating domain

The [nonlinear fixture](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/examples/nonlinear_rlc.jl)
uses a shunt capacitor with charge

```math
q(v)=Cv+\frac{100C}{v_{\rm crit}^2}
\operatorname{sign}(v)\max(|v|-v_{\rm crit},0)^3,\qquad
v_{\rm crit}=0.15\ {\rm V}.
```

It is exactly linear below the stated voltage limit and develops increasing
differential capacitance above it.

| Source step | Guarded result | Physical comparison |
|---|---|---|
| 0.2 V | Trusted through 2 ns | Entire output tube stays below 0.15 V. |
| 2 V | Trusted prefix ends at 8 ps | First sampled threshold exit: 16 ps; nonlinear/linear discrepancy reaches 0.7431 V. |

The high-drive run uses a 0.3 V accuracy budget together with the independent
0.15 V output-domain guard. Its 8 ps cutoff is a proved safe-prefix boundary,
not an estimate of the actual nonlinearity onset. This is a controlled
breakdown example, not a general nonlinear certification theorem.

## Further experiments

| Question | Example |
|---|---|
| Does a PWL raised cosine work through a larger, multi-resonant RLC circuit? | [Six-section pulse experiment](raised-cosine-rlc.md) |
| Where does the fitted waveform error come from? | [Fit and numerical errors](rlc-fit.md) |
| How much measurement bandwidth is needed? | [Bandwidth comparison](rlc-bandwidth-pulses.md) |
| Does denser frequency sampling help? | [Frequency-spacing comparison](rlc-spacing-pulses.md) |
| Can step-error bounds remain uniform in time? | [Uniform step bounds](uniform-step.md) |
