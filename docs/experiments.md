# Noisy RLC S-block experiments

## Setup and independent comparisons

Run [the experiment driver](../examples/run_experiments.jl) with
[its environment](../examples/Project.toml).

The physical two-port is a series resistor/inductor with a shunt output
capacitor, referenced to 50 ohms. Actual values are:

- $R=5.004\,\Omega$;
- $L=2.001\,\mathrm{nH}$;
- $C=0.5002\,\mathrm{pF}$.

CircuitDynamics measures its S-parameters from a primitive RLC netlist. The
driver adds deterministic bounded complex noise, vector-fits the noisy data
with two common poles, compiles the rational S-block back into CircuitDynamics,
and drives it with a 0.2 V step. Default terminations are both 50 ohms.

The default measurement grid is 2,001 frequencies from DC to 40 GHz. Each
complex matrix entry receives bounded uniform noise with scale $10^{-4}$.
The spectral-norm measurement radius is $2\times10^{-4}$: a guaranteed bound
for this generated noise, not its standard deviation.

Independent specifications provide a component box:

$$
R\in[4.98,5.02],\quad
L\in[1.998,2.002]\,\mathrm{nH},\quad
C\in[0.4995,0.5005]\,\mathrm{pF}.
$$

The driver verifies a common shifted-gain witness for this family with
$\sigma=10^{10}\,\mathrm{s}^{-1}$ and derives an infinite residual-tail bound.
It does **not** use the realized oracle parameters or waveform to tighten
the certificate. The family-membership assumption remains explicit.

The requested horizon is 2 ns, with 501 nominal output samples. The certificate
also covers every time between those samples. The reference comparison uses
an independent analytical RLC realization; 101 selected points within each
trusted prefix are checked against independently interval-enclosed oracle
outputs. Those checks are regression evidence; the continuous-time proof
comes from the theorem and derivative/energy bounds, not sample agreement.

## Results

Measured on Julia 1.11.1 / IntervalArithmetic 1.0.14 and the pinned public
CircuitDynamics commit in the example environment.

| Case | Certificate | Trusted horizon | Maximum candidate radius over 2 ns | Observed maximum S-block/oracle difference |
|---|---|---:|---:|---:|
| Noisy fitted RLC | trusted | 2 ns | 10.68 mV | 0.1684 microvolt |
| 25-ohm source / 100-ohm load | trusted | 2 ns | 12.16 mV | 1.131 microvolts |
| Higher bounded VNA noise ($8\times10^{-4}$; radius $1.6\times10^{-3}$) | trusted | 2 ns | 13.09 mV | 1.102 microvolts |
| Large bounded VNA uncertainty ($0.008$; radius $0.016$) | partial | 0.332 ns | 49.73 mV over 2 ns; at most 24.96 mV on the trusted prefix | 10.69 microvolts |
| Only 21 measurement frequencies | inconclusive | none | 3.265 V | 0.1684 microvolt |
| Bandwidth reduced to 1 GHz | inconclusive | none | no complete bound | 0.1684 microvolt |
| One passive-data outlier outside its tube | inconsistent | none | no certificate | not a physical-noise model |
| Deliberately wrong $L,C$ macromodel | inconclusive | none | 1.373 V | 27.36 mV |
| No out-of-band evidence | inconclusive | none | no complete bound | 0.1684 microvolt |
| 2 V step with exact output-validity domain $|y|\le0.15$ V | partial | 8 ps | 106.8 mV over 2 ns; at most 80.88 mV on the safe prefix | 0.7431 V after genuine nonlinear departure |

The noisy matched case has $\gamma_2=0.001112$ and zero nominal wave-feedback
gain under matched terminations. The mismatched case has a verified loop
margin about $0.0007476$. Each fully trusted case passes certificate replay.

The error balls are conservative. They cover every admissible operator under
the physical priors, whereas the oracle is only one member. The observed
microvolt-scale discrepancy is **not** substituted for the millivolt-scale
certified uncertainty.

![Noisy fitted RLC with certified ball](assets/noisy-rlc.svg)

![Mismatched load with certified ball](assets/mismatched-load.svg)

## What the failures mean

- **Coarse sampling:** the inter-sample Cauchy term grows quadratically in
  spacing. A numerically excellent particular fit is not enough evidence for
  a small universal waveform ball.
- **Insufficient bandwidth:** a gap remains between the last measurement and
  the independently justified tail. The package refuses to invent coverage.
- **Outlier:** a matrix entry's measurement tube excludes every passive value.
  This is a genuine necessary-assumption contradiction.
- **Wrong macromodel:** the 27.36 mV observed error exceeds the requested
  10 mV accuracy. Its rigorous uncertainty radius is much larger, so no trusted
  time interval is returned.
- **Missing physical prior:** noisy finite-band samples alone cannot establish
  the needed infinite-axis operator bounds.
- **Validity-domain exit:** the package certifies only a safe prefix. It does
  not claim to detect an actual compression time from an overestimated tube.

Inconclusive outcomes are deliberately conservative and may reject a good
particular simulation. They are not assertions of physical instability.

## Genuine nonlinear breakdown

[The nonlinear RLC helper](../examples/nonlinear_rlc.jl) replaces the shunt
capacitor with a CircuitDynamics device whose charge is

$$
q(v)=Cv+\frac{100C}{v_{\rm crit}^2}
\operatorname{sign}(v)\max(|v|-v_{\rm crit},0)^3,\qquad v_{\rm crit}=0.15\ {\rm V}.
$$

This device is exactly the linear capacitor below the specified voltage domain
and develops strongly increasing differential capacitance above it. It is a
controlled nonlinear-breakdown fixture, not a fitted real capacitor model.

- With a 0.2 V step, the entire output ball stays below 0.15 V and the guarded
  certificate trusts all 2 ns. The nonlinear primitive circuit differs from
  the linear reference by approximately $4.4\times10^{-8}$ V numerically.
- With a 2 V step, the actual nonlinear/linear discrepancy reaches
  **0.7431 V**. The first sampled physical threshold exit is at **16 ps**.
  The certificate conservatively stops at **8 ps** and refuses trusted output
  after that prefix.

The 8 ps cutoff is a proved safe-prefix boundary, not an estimate of the true
nonlinearity onset. This demonstrates why a small-signal S-block should not be
trusted after its supplied exact validity domain is no longer certified.

## Additional local validation

Local unit checks cover directed-rounded SPD/inverse/exponential kernels,
missing DC/tail evidence, passive-data violations, dynamic LE environments,
scalar output balls, replay, mutations, and validity-prefix boundaries.

The CircuitDynamics adapter separately passed 59 assertions against both the
local checkout and the public pinned version. Its primitive-RLC versus
noiseless fitted-S-block example gave approximately $1.5\times10^{-9}$ V TD
discrepancy. The analytical S response agreed to approximately
$2.6\times10^{-15}$.

Unit-test files remain local and are intentionally excluded from the initial
push, as requested. The public drivers reproduce the research examples.

The final local runs passed **34 core assertions, 59 CircuitDynamics adapter
assertions, and 69 nonlinear-domain assertions**. An independent proof-core
review identified no blocking interval or mathematical soundness issue within
the stated conditional scope; this does not independently establish physical
priors or universal applicability.
