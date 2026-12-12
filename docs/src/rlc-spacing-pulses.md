# Same bandwidth, different frequency spacing

Run from the package root:

```sh
julia --project=examples examples/rlc_spacing_pulses.jl
```

![Fixed-band RLC frequency-spacing comparison](assets/rlc-spacing-pulses.svg)

The [driver](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/examples/rlc_spacing_pulses.jl) repeats the
[bandwidth comparison](rlc-bandwidth-pulses.md), but **every row now measures
DC-40 GHz**. Only the frequency spacing changes:

| Row | Frequency spacing | Samples, including DC and 40 GHz |
|---|---:|---:|
| Coarse | 160 MHz | 251 |
| Medium | 80 MHz | 501 |
| Fine | 20 MHz | 2001 |

These are nested decimations of one noisy sweep, not newly generated noise
realizations. At shared frequencies the complex measurements and deterministic
`2e-4` error tubes are identical. Each row is fitted independently using only
its retained samples, with the same model order. The physical component box,
shifted-line evidence construction, source, loads, time grids and **50 mV
absolute accuracy budget** are unchanged.

The circuit has `R=5.004 ohm`, `L=2.001 nH`, `C=0.5002 pF`,
matched 50 ohm source/load, and a 0.2 V drive.

## Reading the nine panels

- **Column (a)** shows the S21 magnitude, supplied data, fitted model and
  finite certified RF band. Gray full-band curves give the physical truth and
  all three fits for context, not an uncertainty ensemble. The main panel
  display-thins orange data markers for legibility; each inset shows **all
  actual acquisition positions between 0 and 1 GHz**. No row extrapolates
  beyond its measurement band in this figure.
- **Column (b)** shows the physical and fitted step response over 2 ns,
  with the same uniform DC/transient proof as the bandwidth example.
- **Column (c)** shows five 2 ns pulses at 20 ns period, 10% duty,
  over 100 ns. Its finite-energy proof includes all ten switching events,
  validated nominal evaluation and continuous interpolation errors.

Black is the independent physical truth and dashed blue is the fitted
response. All axes are shared down their columns, and **the full certified
bands are shown without clipping to the source amplitude or tolerance**.
The [shared implementation](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/examples/rlc_bandwidth_pulses.jl) reuses the
same physical oracle, pulse theorem and renderer as the bandwidth comparison.

## Results

All three rows using actual CircuitDynamics nominal centers pass the same
50 mV budget:

| Spacing | Residual gain `gamma2` | Max. step radius | Max. pulse radius |
|---|---:|---:|---:|
| 160 MHz | 0.01196086 | 28.848003 mV | 49.735956 mV |
| 80 MHz | 0.00322416 | 28.847714 mV | 15.706688 mV |
| 20 MHz | 0.00111158 | 28.847924 mV | 7.788661 mV |

### Numerical comparison

CircuitDynamics generates the nominal waveforms, using a 0.25 ps maximum
integration step for the pulse train. Against independent physical KCL truth:

| Spacing | Observed total CD step error | Observed total CD pulse error |
|---|---:|---:|
| 160 MHz | 3.015114 microvolts | 242.464834 microvolts |
| 80 MHz | 2.731033 microvolts | 242.404137 microvolts |
| 20 MHz | 2.391664 microvolts | 242.123346 microvolts |

These sampled total errors include fitting and integration effects; they are
not certified radii. The coarse pulse radius is close to the 50 mV budget:
a coarser sweep or tighter request can fail.

## Why spacing affects the certificate

Between measured frequencies the current scattering proof uses

```text
cell_residual <= max(endpoint_residuals)
                 + (2*pi*df)^2 * (M_sigma + M0_sigma) / (4*sigma^2).
```

Here the endpoint residuals include the deterministic measurement tubes,
`M_sigma` is the independently justified physical shifted-gain bound, and
`M0_sigma` is a verified shifted-gain bound for that row's nominal model.
The between-frequency contribution is quadratic in the gap `df`.
The complete residual bounds also include the independently derived
infinite-frequency tail. All three grids reach that tail's starting region,
so this experiment changes **spacing**, not frequency coverage.

Smaller gaps reduce the unobserved between-sample uncertainty and its
integrated contribution to `gamma21`. The pulse proof directly uses
`gamma21*sqrt(Ton(t))`, so the certified pulse radius drops strongly.
Total elapsed ON time is approximately 10 ns for every row.

**The uniform step radius barely changes.** In this matched fixture the
incident wave is prescribed; its uniform proof is dominated by the
independently derived shifted-residual/DC bounds rather than the
between-frequency term. Those physical specifications are almost identical
across the nearly equal fits. A denser sweep does not force every proof to
tighten, and the tiny nonmonotone step-radius differences are not evidence
that denser measurements are worse.

This is not a `1/sqrt(N)` statistical-noise argument. Shared measurements
retain exactly the same noise; deterministic tube size and unmeasured-tail
uncertainty do not automatically vanish with sample count.

## Validation and scope

The driver checks the RF bands against an independent ABCD calculation and
the waveform bands against the physical KCL oracle, including off-grid
times and immediately around source edges, and replays the certificates.

The conditional assumptions and example-local, prescribed-wave pulse proof
have the same [limitations as the bandwidth example](rlc-bandwidth-pulses.md).
This adds no new general-purpose pulse API or topology-free physical evidence.
