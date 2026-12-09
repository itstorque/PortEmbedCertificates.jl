# Fit and numerical errors

This diagnostic separates error in the rational model from numerical
integration error. It uses the [RLC fixture](experiments.md), a two-pole fit
to 2001 noisy DC–40 GHz samples, and a 0.2 V step into matched 50 Ω terminals.

```sh
julia --project=examples examples/rlc_fit_diagnostics.jl
```

![RLC fit and separated error sources](assets/rlc-fit-diagnostics.svg)

## Reading the figure

| Panel | Quantity |
|---|---|
| A | True, measured and fitted ``|S_{21}|``, with a conditional RF band |
| B | Enlarged complex fit error ``|S_{21,\mathrm{fit}}-S_{21,\mathrm{true}}|`` |
| C | Physical KCL response, CircuitDynamics response and continuous-time certificate |
| D | Fit, numerical and total waveform errors with tighter integration |

Panels B and D are **observed-error diagnostics**, not additional certified
bands. In B, 1 ppm denotes an absolute S-parameter difference of ``10^{-6}``.
The noiseless same-order fit is a control for model-order adequacy.

## Error decomposition

Let ``y_{\rm true}`` be the physical output, ``y_{\rm fit}`` the exact nominal
response and ``y_{\rm TD}`` the CircuitDynamics output:

```math
y_{\rm TD}-y_{\rm true}
=\underbrace{y_{\rm fit}-y_{\rm true}}_{\text{fit error}}
+\underbrace{y_{\rm TD}-y_{\rm fit}}_{\text{numerical error}}.
```

The physical reference solves the RLC Kirchhoff equations independently at
256-bit precision:

```math
L\dot i=V_{\rm source}-(R_{\rm source}+R)i-v,\qquad
C\dot v=i-v/R_{\rm load}.
```

Validated nominal exponentials separate the numerical component, with
endpoint enclosure radius at most ``3.54\times10^{-14}`` V.
Comparing two numerical simulations alone can hide integration errors through
cancellation; it is not the physical reference used here.

## Fit error

The physical circuit is second order, so the two-pole model class is sufficient.
Noise perturbs the fitted poles, residues and feedthrough.

| Frequency diagnostic | Result |
|---|---:|
| Noisy fit RMS to measurements | ``4.066\times10^{-5}`` |
| Noiseless two-pole fit RMS | ``1.210\times10^{-15}`` |
| Maximum complex ``S_{21}`` error | ``1.308\times10^{-6}`` |
| Maximum complex error over all four S entries | ``2.428\times10^{-6}`` |

The maxima use an independent 4001-point validation grid. They are sampled
diagnostics, not continuous-frequency bounds.

For matched terminals,

```math
V_{\rm out}(s)=\frac{V_{\rm step}}{2s}S_{21}(s).
```

The fitted DC bias predicts **0.130821 µV** steady-state error, close to the
maximum transient fit-only error of **0.133554 µV**.

## Numerical error

At 501 output times over 2 ns:

| Maximum error | Default integration | Tighter integration, same fit |
|---|---:|---:|
| Fit only | 0.133554 µV | Unchanged |
| Numerical component | 2.302119 µV | 0.005873 µV |
| Total against physical truth | 2.391664 µV | 0.131458 µV |

The default settings are `reltol=1e-6`, `vntol=1e-9`; the tighter solve uses
`reltol=1e-10`, `vntol=1e-12`. Fit coefficients, source, loads and initial
state are unchanged. Component maxima occur at different times and may
partially cancel, so their maxima need not add.

Requesting 2001 output times without tightening integration leaves the
numerical component approximately unchanged at coincident times.
An adaptive solver's output grid is not its internal integration grid.

## Relation to the certificate

The maximum certified radius is **10.682549 mV** over 2 ns. It includes
physical uncertainty, numerical discrepancies and continuous interpolation.
The much smaller observed errors describe one realized circuit; they are
not substituted for the worst-case radius.
