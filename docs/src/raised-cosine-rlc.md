# Raised-cosine pulse through a multi-resonant RLC ladder

This example compares a native **20-component physical RLC network** with the
same circuit after three sections are replaced by noisy fitted S-parameter
blocks. Both production transients run in CircuitDynamics. One coupled
certificate bounds the fitted simulation's discrepancy from the physical
PWL-driven circuit, including nominal solver and inter-sample errors.

![PWL pulse, multi-resonant loaded response, certified transient and approximation error](assets/raised-cosine-rlc.svg)

```sh
julia --project=examples examples/raised_cosine_rlc.jl
```

## Physical circuit and approximation

Six series-RL/shunt-C sections form a ladder. A 0.3-ohm source resistor and
4-ohm load complete the circuit: eight resistors, six inductors and six
capacitors. This is a deliberately low-frequency **SI-scale benchmark**:
time is in seconds, inductance in henries and capacitance in farads.

| Section | R (ohm) | L (H) | C (F) | Approximate-circuit representation |
|---|---:|---:|---:|---|
| 1 | 0.08 | 0.55 | 0.65 | Fitted two-port |
| 2 | 0.08 | 0.75 | 0.80 | Native RLC |
| 3 | 0.08 | 0.95 | 1.00 | Fitted two-port |
| 4 | 0.08 | 1.15 | 1.15 | Native RLC |
| 5 | 0.08 | 1.40 | 1.35 | Fitted two-port |
| 6 | 0.08 | 1.65 | 1.55 | Native RLC |

The physical network has six damped oscillatory mode pairs, near
0.0346, 0.1021, 0.1624, 0.2145, 0.2763 and 0.3888 Hz. Four local maxima
are resolved in the **loaded voltage gain**. Mode frequencies and
gain-peak frequencies are not interchangeable; panel B is not an S21 plot.

For sections 1, 3 and 5, CircuitDynamics samples 4097 frequencies from DC
to 2 Hz at 1-ohm port references. A fixed 0.02% multiplicative calibration
bias and seeded bounded complex noise are added before two-pole vector fitting.
No LC stage is removed: this is a measured-model approximation, not an
order-reduction experiment.

## Source being certified

The smooth reference pulse is

```math
u_{\rm ref}(t)=
\begin{cases}
0.1[1-\cos(\pi t)]\ {\rm V}, & 0\leq t\leq 2\ {\rm s},\\
0, & \text{otherwise}.
\end{cases}
```

The actual source evidence is its **65-knot PWL interpolant**, with knots
spaced by 1/32 second. All source corners lie on the 1/256-second output
grid. The run starts with zero stored energy and observes the output through
12 seconds.

The certificate concerns this exact PWL source. It does **not** include the
source-approximation error relative to the smooth raised cosine. The black
smooth reference in panel A is a visual comparison only.

## Conditional certificate

Each measured section has a deterministic full-matrix measurement radius
of 0.00042. Independently specified 0.01% R/L/C boxes and the series-RL/shunt-C
topology supply global damping and residual-tail evidence with
``\sigma=0.2\ {\rm s}^{-1}``. The realized waveform does not determine or
tighten these assumptions. External native sections and terminations use
known stored values.

| Quantity | Default run |
|---|---:|
| Accuracy request | 3 mV |
| Certificate | Trusted through 12 s |
| Maximum total continuous-time radius | 2.268 mV |
| Maximum model contribution | 2.266 mV |
| Maximum validated numerical contribution | 1.664 microvolt |
| Maximum interpolation contribution | 0.499 microvolt |
| Peak physical-reference output | 66.92 mV |
| Maximum observed native output difference | 42.27 microvolt |

These are deterministic worst-case bounds, not statistical error bars.
The observed discrepancy is much smaller because it is one realized circuit
and noise pattern, whereas the certificate covers every admitted device.
Panel D resolves the small discrepancy; its vertical scale is a diagnostic
zoom, not a second, tighter certificate.

## Independent checks

The driver derives an independent 12-state KCL model from the physical
ladder and propagates affine inputs with matrix exponentials. It also checks
the fitted connection using its reduced nominal equations. These are
**validation references**, not alternative production simulators or inputs
used to select the physical uncertainty bounds.

The checks cover the output samples and their midpoints, verify that the
physical reference is inside the recorded enclosures, require native
time-step refinement to reduce the physical solver discrepancy, and replay
the retained circuit and waveform certificates. The script refuses to
report a successful default benchmark if those checks fail.

See the [linear-network interface](linear-networks.md),
[composition theorem](composition.md) and [waveform contract](waveforms.md)
for the general APIs and their limitations.
