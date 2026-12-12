# Mathematical contract

This reference defines the complete-frequency residual bounds, verified
interconnections and continuous-time error enclosures. For the engineering
workflow, start with [Methodology](methodology.md).

```@contents
Pages = ["mathematics.md"]
Depth = 2
```

**Conventions.** Matrix norms are spectral norms unless `F` denotes Frobenius;
the implementation often uses a directed-rounded Frobenius upper bound for
a spectral norm. `L²` measures time-integrated squared amplitude; `L∞`
measures peak amplitude. Analytic frequencies `omega` are in rad/s, while
stored measurement frequencies are in Hz. All time inputs and centers below
refer to their stored Float64 values. The base theorem below uses a scalar
constant step with zero dynamic initial state and zero prehistory.
The [finite pulse/PWL extension](waveforms.md#Finite-energy-feedback-argument)
replaces the step-specific forcing bounds; the [vector-step extension](multiport.md)
combines constant drives before applying the shared residual and certifies
each output component. Both retain zero initial state and prehistory.

The proof is implemented in [`scattering.jl`](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/src/scattering.jl),
[`embedding.jl`](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/src/embedding.jl),
[`trajectory.jl`](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/src/trajectory.jl),
[`uniform_step.jl`](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/src/uniform_step.jl) and
[`verified.jl`](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/src/verified.jl). Delay and reference-coordinate
extensions are linked in their sections. Sufficient witness failure is
inconclusive, not a converse instability theorem.

## Conditional statement

For `m` ports, fix a proper real rational nominal scattering matrix
``S_0(s)=C_0(sI-A_0)^{-1}B_0+D_0`` and a correctly reduced linear LE environment.
All stored nominal coefficients and circuit parameters are exact proof inputs
unless explicitly enclosed by intervals.

Model-derived embeddings retain a fingerprint of the nominal realization and
ordered port references. Construction, queries and replay reject mismatched
nominals or modified embedding matrices. A manually reduced `Embedding` must
declare `nominal=model`; this association does not verify its physical circuit
reduction. An unbound embedding cannot issue a trusted certificate.

Assume the unknown physical scattering operator is causal and real-conjugate,
has zero prehistory, and obeys the recorded analyticity, measurement,
feedthrough and residual-tail conditions. Assume the source is the stated
constant step and all dynamic initial states are zero. Then, if the verified
tests below pass, every admissible physical output satisfies

```math
|y(t)-f(t)|\le g_{\rm err}(t)
```

on every reported trusted segment. Here ``f`` is the piecewise-linear
interpolation of the supplied simulator's scalar output samples; its numerical
and interpolation errors are included in ``g_{\rm err}``.

The theorem is conditional, not a finite-data proof of physical assumptions.
Full assumption-class nonemptiness is not established by this release.

```@raw html
<a id="1-from-noisy-data-to-complete-frequency-residual-bounds"></a>
```

## 1. From noisy data to complete-frequency residual bounds

Let ``S=S_0+\Delta``, and suppose

```math
\|S(s)\|_2\le M_\sigma,\qquad \Re s>-\sigma.
```

A verified shifted bounded-real witness gives
``G_{0,\sigma}\ge\sup_\omega\|S_0(-\sigma+j\omega)\|_2`` and verifies
``A_0+\sigma I`` is Hurwitz. Set ``M_{\Delta,\sigma}=M_\sigma+G_{0,\sigma}``.
Cauchy's estimate on scalarizations of ``\Delta`` gives

```math
\|\Delta''(j\omega)\|_2\le 2M_{\Delta,\sigma}/\sigma^2.
```

For measurement tubes of radius ``\epsilon_k``, define

```math
d_k=\|S_{{\rm meas},k}-S_0(j\omega_k)\|_2+\epsilon_k,
\qquad
\bar\delta_k=\max(d_k,d_{k+1})+
\frac{h_k^2M_{\Delta,\sigma}}{4\sigma^2}.
```

Frobenius norms are allowed as conservative spectral-norm upper bounds. The
grid must include DC; the cell bounds cover the gaps through its endpoint.
The implementation converts Hz to rad/s using an interval enclosure of ``\pi``.

Write ``\Delta=D_\Delta+\widetilde\Delta``, with
``\|D_\Delta\|_2\le\eta``. Require an independently justified tail

```math
\|\widetilde\Delta(j\omega)\|_2
\le C(1+\omega/\omega_{\rm ref})^{-p},
\quad \omega\ge\omega_{\rm start},\quad p>1/2,
```

where the measured band reaches ``\omega_{\rm start}``. Integrating this tail
analytically and using real-conjugate symmetry gives

```math
\gamma_2=\max\left\{\max_k\bar\delta_k,\,
\eta+C(1+\omega_{\max}/\omega_{\rm ref})^{-p}\right\},
```

```math
\gamma_{2\to\infty}^2=
\frac m\pi\left[
\sum_kh_k(\bar\delta_k+\eta)^2+
\frac{C^2\omega_{\rm ref}}{2p-1}
(1+\omega_{\max}/\omega_{\rm ref})^{1-2p}\right].
```

Thus ``\Delta:L^2\to L^2`` has gain at most ``\gamma_2``, and only the
**strictly proper** part ``\widetilde\Delta:L^2\to L^\infty`` has gain at most
``\gamma_{2\to\infty}``. Nonzero feedthrough cannot be bounded pointwise using
input energy alone.

Necessary passive-data rejection uses a verified vector witness:
find a floating-point candidate ``v``, then prove with intervals
``\|S_{\rm meas}v\|_2^2>(1+\epsilon)^2\|v\|_2^2``.
Column witnesses are tried first, then an SVD supplies a candidate only.
This catches collective violations missed by entrywise/column tests.
With the independent assertion `reciprocal=true`, similarly reject if
``\|(S_{\rm meas}-S_{\rm meas}^{\mathsf T})v\|_2^2>
4\epsilon^2\|v\|_2^2``. The transpose is not the adjoint.
DC imaginary parts whose tubes exclude real values are also rejected.
Passing these checks does not prove continuum passivity, reciprocity or full
Pick feasibility.

Under asserted passivity, a further valid cell-envelope cap is
``\|\Delta(j\omega)\|_2\le1+\|S_0(j\omega)\|_2\le1+G_{0,\sigma}``.
The implementation takes the minimum with this **global verified** bound,
not with an unverified endpoint-only singular value. The strictly proper
energy bound still includes the separate ``\eta`` term.

## 2. Independent rational-family tail construction

Suppose a physical component box produces interval matrices
``(A_f,B_f,C_f,D_f)``. A common verified shifted KYP witness controls all members.
Family and nominal state dimensions need not match.

Choose ``\Omega>2\max(\|A_f\|_2,\|A_0\|_2)``. Expand both proper transfers:

```math
C(sI-A)^{-1}B=
\sum_{j=0}^{q-1}\frac{CA^jB}{s^{j+1}}
+\frac{CA^q(sI-A)^{-1}B}{s^q}.
```

At the edge ``\Omega``, bound the coefficient differences and remainder by

```math
E_\Omega=
\sum_{j=0}^{q-1}
\left\|C_f(A_f/\Omega)^j B_f/\Omega
-C_0(A_0/\Omega)^j B_0/\Omega\right\|_2
+\frac{2}{\Omega}
\left(\|C_f(A_f/\Omega)^q\|_2\|B_f\|_2+
\|C_0(A_0/\Omega)^q\|_2\|B_0\|_2\right).
```

Every term decreases at least as ``\Omega/\omega`` for ``\omega\ge\Omega``.
Therefore a valid residual-tail prior is

```math
C=2E_\Omega,\quad p=1,\quad \omega_{\rm ref}=\omega_{\rm start}=\Omega.
```

Use ``\eta\ge\|D_f-D_0\|_2``. Dimensionless powers prevent overflow and preserve
asymptotic cancellation between a fitted model and the physical family.
Twenty expansion terms are used by default. Broad boxes or badly conditioned
realizations can produce large tails or unmeasured gaps and must be rejected
rather than silently tightened.

For the RLC fixture, inward port currents and power waves give the
energy-scaled realization

```math
A=\begin{bmatrix}
-(Z_0+R)/L&-1/\sqrt{LC}\\
1/\sqrt{LC}&-1/(Z_0C)
\end{bmatrix},\quad
B=\begin{bmatrix}2\sqrt{Z_0/L}&0\\0&2/\sqrt{Z_0C}\end{bmatrix},
```

```math
C_s=\begin{bmatrix}-\sqrt{Z_0/L}&0\\0&1/\sqrt{Z_0C}\end{bmatrix},\qquad
D=\operatorname{diag}(1,-1).
```

Positive ``R,L,C`` define a passive physical family. Finite samples select the
nominal fit; independent component specifications supply the box.

## 3. Verified wave interconnection

The environment equations are those in
[the methodology guide](methodology.md#4-the-actual-circuit-matters). With
``b=C_0x_0+D_0a+w``, eliminate the **nominal** instantaneous loop using a
verified inverse of ``I-D_bD_0``. Retain all wave and physical-output maps:

```math
\dot x=Ax+B_uu+B_ww,\quad
a=C_ax+D_{au}u+D_{aw}w,\quad
y=L_yx+J_yu+K_yw.
```

The adapter uses interval algebra and verified inverse enclosures, not
unconditional S-to-admittance inversion. A singular or unverified elimination
raises an explicit verification error.

Verify ``\|D_{aw}\|_2\eta<1``. A strict bounded-real witness ``P\succ0`` for
``H_{aw}=C_a(sI-A)^{-1}B_w+D_{aw}`` gives gain ``\beta`` and nominal Hurwitz
stability. Require ``\beta\gamma_2<1``.

The zero-state small-gain closure is

```math
\rho_a(t)=\frac{\|a_{\rm nom}\|_{L^2[0,t]}}{1-\beta\gamma_2},\qquad
\rho_w(t)=\gamma_2\rho_a(t).
```

A failed sufficient test is inconclusive, not a demonstrated instability.

## 4. Continuous scalar error balls

Verified Gramian supersolutions satisfy

```math
AG_w+G_wA^T+B_wB_w^T\preceq0,\qquad
AG_u+G_uA^T+B_uB_u^T\preceq0.
```

The exact Gramian may be singular; a positive-definite supersolution is used
when needed. For any prefix, dynamic-state output error is at most
``\sqrt{L_yG_wL_y^T}\rho_w``.

On each segment, bound the nominal incident-wave maximum using validated
endpoint values and a derivative bound. Integrate that maximum squared to
bound ``\|a_{\rm nom}\|_{L^2}^2``. For the constant step,

```math
\|x_{\rm nom}(t)\|_2\le\sqrt{\operatorname{tr}G_u}\,|u|\sqrt T,\qquad
\|a_{\rm nom}'\|_2\le
\|C_aA\|_2\|x_{\rm nom}\|_2+\|C_aB_u\|_2|u|.
```

An endpoint maximum plus half the segment width times this Lipschitz bound
covers every time in the segment.

Direct output uncertainty uses

```math
\overline a=
\frac{\overline{\|a_{\rm nom}\|}
+\sqrt{\operatorname{tr}(C_aG_wC_a^T)}\,\rho_w
+\|D_{aw}\|_2\gamma_{2\to\infty}\rho_a}
{1-\|D_{aw}\|_2\eta},
```

```math
\overline w=\eta\overline a+\gamma_{2\to\infty}\rho_a,\qquad
g_{\rm model}=\sqrt{L_yG_wL_y^T}\rho_w+\|K_y\|_2\overline w.
```

For the numerical center, validated augmented matrix exponentials enclose
exact nominal endpoint outputs. The maximum discrepancy from the supplied
simulator endpoints is included. The continuous chord error is at most
``h^2\sup|y_{\rm nom}''|/8``, where

```math
|y_{\rm nom}''|\le
\|L_yA^2\|_2\|x_{\rm nom}\|_2+\|L_yAB_u\|_2|u|.
```

Consequently ``g_{\rm err}`` includes model error, endpoint numerical error,
continuous interpolation error and query rounding. Each reported segment must
meet the requested absolute tolerance.

### Finite-horizon delayed feedback

The rational finite-state embedding above is not a license to replace a
physical delay by a rational fit. For one exact positive common delay and
zero history, `certify_delayed_feedback_step` instead uses the finite causal
echo expansion and propagates feedthrough, induced-L2 and strictly proper
L2-to-L-infinity bounds through every reflection. It includes validated
nominal evaluation, continuous interpolation and arrival jumps.
The [complete delayed-feedback contract and recurrence](delayed-feedback.md)
apply to arbitrary supported port counts and rational wave environments.
No global contraction, all-time stability or infinite-horizon error bound
is inferred from this finite-horizon result.

```@raw html
<a id="41-optional-all-time-dctransient-bounds"></a>
```

### 4.1. Optional all-time DC/transient bounds

The finite-energy bound above can grow on a persistent step even when the
physical error is bounded. An additional, independently justified hypothesis
enables `bound_method=:uniform`:

```math
\int_{-\infty}^{\infty}
\|\widetilde\Delta(-\sigma_1+j\omega)\|_F^2\,d\omega
\le E_{\sigma_1}^2,\qquad 0<\sigma_1<\sigma.
```

This is `ShiftedResidualBound(sigma1, E_sigma1; provenance)`. It excludes
feedthrough. It is not inferred from the measured imaginary-axis band.
For a physical rational family the optional `uniform_sigma` keyword derives it
from a verified shifted controllability Gramian of an exact strictly proper
residual realization:

```math
(A_\Delta+\sigma_1 I)G+G(A_\Delta+\sigma_1 I)^T
+B_\Delta B_\Delta^T\prec0,\qquad
\int_{-\infty}^{\infty}
\|\widetilde\Delta(-\sigma_1+j\omega)\|_F^2\,d\omega
\le 2\pi\,\operatorname{tr}(C_\Delta G C_\Delta^T)
\le E_{\sigma_1}^2.
```

Here the last expression is used as an upper bound on the integral, with
outward rounding. Block-diagonal family/nominal states always realize their
difference. When dimensions agree, difference coordinates
``(x_f-x_0,x_0)`` preserve cancellation:

```math
A_\Delta=\begin{bmatrix}A_f&A_f-A_0\\0&A_0\end{bmatrix},\quad
B_\Delta=\begin{bmatrix}B_f-B_0\\B_0\end{bmatrix},\quad
C_\Delta=\begin{bmatrix}C_f&C_f-C_0\end{bmatrix}.
```

For different state dimensions, a bounded-size candidate alignment also uses
coordinates ``(x_f-Tz_0,z_0)``, after an exact power-of-two scalar rescaling of
the nominal states. With the rescaled nominal matrices denoted
``(\widehat A_0,\widehat B_0,\widehat C_0)``, any finite rectangular ``T`` gives

```math
A_\Delta=\begin{bmatrix}A_f&A_fT-T\widehat A_0\\0&\widehat A_0\end{bmatrix},
\quad B_\Delta=\begin{bmatrix}B_f-T\widehat B_0\\\widehat B_0\end{bmatrix},
\quad C_\Delta=\begin{bmatrix}C_f&C_fT-\widehat C_0\end{bmatrix}.
```

A floating-point least-squares map only chooses coordinates; it does not
replace either model or assert a physical fit error. The residual matrices,
Gramian inequality and energy are verified with intervals. The minimum of the
verified original and aligned bounds is valid. In particular, different state
dimensions need not force a loss of cancellation between two close transfers.
Candidate alignment is skipped above a fixed matrix-allocation budget.

An unverified common Gramian is an explicit failure, not a guessed energy
prior. Identical strictly proper realizations have zero residual energy even
when their feedthroughs differ.

**Shifted-line normalization.** For the strictly proper residual impulse
response ``h``, Parseval gives
``\|e^{\sigma_1 t}h\|_{L^2,F}\le E_{\sigma_1}/\sqrt{2\pi}``.
Cauchy-Schwarz then gives

```math
q_\infty=\frac{E_{\sigma_1}}{2\sqrt{\pi\sigma_1}},\quad
\gamma_\infty=\eta+q_\infty,\quad
R_\Delta(t)=\Delta_{\rm step}(t)-\Delta(0)
=-\int_t^\infty h(s)\,ds,
```
```math
\|R_\Delta(t)\|_2\le q_\infty e^{-\sigma_1t},\qquad
\|R_\Delta\|_{L^2}\le q_2=\frac{q_\infty}{\sqrt{2\sigma_1}}.
```

Feedthrough cancels from ``R_\Delta``. For example, a scalar residual
``d/(s+a)`` has ``E_{\sigma_1}=|d|\sqrt{\pi/(a-\sigma_1)}``.

**Nonnormality must be retained.** In general
``\|Ce^{At}v\|\not\le\|Cv\|e^{-\alpha t}``.
For ``A=[-1\ M;0\ -1]``, ``C=[1\ 0]``, ``v=[0;1]``, the right side is zero
but the left side is ``|M|te^{-t}``. The implementation instead verifies

```math
A^TP+PA+2\alpha P\prec0,\quad P\succ0,\quad\alpha>0,\qquad
A^TQ+QA+C_a^TC_a\prec0,\quad Q\succ0.
```

Define conservative matrix seminorms
``n_Q(V)=\sqrt{\operatorname{tr}(V^TQV)}`` and
``m_P(C)=\sqrt{\operatorname{tr}(CP^{-1}C^T)}``.
Set

```math
x_{\rm dc}=-A^{-1}B_uu_0,\quad X_w=-A^{-1}B_w,\quad
a_{0,\rm dc}=C_ax_{\rm dc}+D_{au}u_0,\quad H_0=C_aX_w+D_{aw}.
```

Then ``x_{\rm nom}(t)=x_{\rm dc}-e^{At}x_{\rm dc}`` and

```math
\sup_t\|x_{\rm nom}(t)\|_2
\le\|x_{\rm dc}\|_2+m_P(I)n_P(x_{\rm dc}),\quad
N_2=n_Q(x_{\rm dc}),\quad H_2=n_Q(X_w)
```

bound the state, nominal incident-wave transient energy, and sensitivity
step-transient energy respectively, independently of the horizon.

**Close around the unknown physical DC equilibrium, not the nominal DC.**
The full feedback error is generally persistent and is not in ``L^2[0,\infty)``.
Let ``d_0`` bound ``\|\Delta(0)\|_2``, using the minimum of ``\gamma_2``,
``\gamma_\infty``, and the verified DC measurement residual plus its tube.
With ``h_0=\min(\beta,\|H_0\|_2)``, define

```math
A_{\rm dc}=\frac{\|a_{0,\rm dc}\|_2}{1-h_0d_0},\qquad
W_{\rm dc}=d_0 A_{\rm dc}.
```

These bound ``a_\infty=(I-H_0\Delta(0))^{-1}a_{0,\rm dc}`` and
``w_\infty=\Delta(0)a_\infty``. Write
``w=w_\infty 1_{t\ge0}+r`` and ``a=a_\infty 1_{t\ge0}+v``.
For ``H=C_a(sI-A)^{-1}B_w+D_{aw}``,

```math
v=a_{\rm nom,tr}+R_Hw_\infty+Hr,\qquad
r=R_\Delta a_\infty+\Delta v.
```

The existing strict ``L^2`` small-gain condition therefore yields

```math
\rho_r=
\frac{q_2A_{\rm dc}+\gamma_2(N_2+H_2W_{\rm dc})}{1-\beta\gamma_2},
\qquad
\rho_v=N_2+H_2W_{\rm dc}+\beta\rho_r.
```

It is **these transients**, not the persistent full errors, that are in ``L^2``.
No additional ``L^\infty`` small-gain assertion is needed. Put

```math
V_* =m_P(C_a)n_P(x_{\rm dc})+
       m_P(C_a)n_P(X_w)W_{\rm dc}+
       \sqrt{\operatorname{tr}(C_aG_wC_a^T)}\rho_r,
```
```math
r_*=\frac{q_\infty A_{\rm dc}+\eta V_*+
                 \gamma_{2\to\infty}\rho_v}{1-\|D_{aw}\|_2\eta}.
```

A uniform physical model-error radius is

```math
g_{\rm model,\infty}=
\left(\|L_yX_w+K_y\|_2+m_P(L_y)n_P(X_w)\right)W_{\rm dc}
+\sqrt{L_yG_wL_y^T}\rho_r+\|K_y\|_2r_*.
```

All quantities are computed with directed rounding and replayed.
`uniform_step_bound` reports these all-time constants; it is not itself a
numerical waveform or a promise to meet an arbitrary accuracy budget.

**Numerical and interpolation errors remain necessary.** A verified nominal
endpoint enclosure is
``y_{\rm dc}+[-B_0e^{-\alpha t},B_0e^{-\alpha t}]``,
where ``B_0=m_P(L_y)n_P(x_{\rm dc})``.
At small scaled times it is intersected with the validated matrix exponential
enclosure. At moderate times validated short-time propagation avoids repeated
interval-box wrapping. If ``v=e^{At}x_{\rm dc}`` is enclosed by a center ``\hat v``
and a ``P``-norm radius ``r``, then a verified short propagator
``F\supset e^{Ah}`` and any finite next center ``\hat v_+`` give

```math
r_+\le e^{-\alpha h}r+
\sup_{F_*\in F}\|F_*\hat v-\hat v_+\|_P.
```

The initial inverse-enclosure error is included. Each local defect is
outward-rounded and the verified Lyapunov contraction transports all previous
errors. The step width encloses the exact quotient ``t/n``; rounded step times
are not silently substituted. The output radius uses ``m_P(L_y)r``.
This is validated propagation between samples, not evidence from a finite
collection of unvalidated trajectories. Work per endpoint is capped at 512
short steps. At large times the DC/decay enclosure avoids exponential wrapping.
All enclosures are proofs, not a floating-point settling heuristic.

For a segment ``[t_j,t_j+h]``, put ``B_2=m_P(L_yA^2)n_P(x_{\rm dc})``.
The nominal chord error is at most

```math
e^{-\alpha t_j}\min\{h^2B_2/8,\;2B_0\}.
```

The second bound uses the distance of both the curve and its endpoint chord
from the same DC level. It also keeps arbitrarily wide late-time segments
bounded. Endpoint-center discrepancies and query rounding are still added.
Bad numerical centers, an overly coarse early-time grid, insufficient physical
evidence, or a tight requested tolerance can still prevent trust.
Stored traces remain limited to their finite certified grid; infinity is not
a query time. This does not certify general delayed reactive feedback.

## 5. Validity-domain guard

An optional exact domain ``|y|\le y_{\rm limit}`` requires the **entire**
output ball to remain inside the domain. For a device agreeing exactly with
its LTI model inside that domain, continuity and uniqueness identify the
physical trajectory with the globally extended LTI trajectory on the safe
prefix. No conclusion is issued after the first failed guard.

This is not an inference from a compression specification. A generic physical
nonlinearity that is merely approximately linear needs an additional modeling
error bound, which is not implemented here.

## 6. Numerical evidence and replay

All accept/reject verification inequalities use directed-rounded interval
operations. Floating-point Lyapunov solves only generate witnesses. Relative,
scale-aware forcing margins improve witness generation but are not themselves
proofs. Interval Cholesky verifies strict positivity; PSD boundary cases are
not automatically accepted.

Inverse enclosures use a verified residual/Neumann bound. Matrix exponentials
use scaling/squaring with an interval Taylor polynomial and an analytic
infinity-norm remainder. There is no reliance on a numerical integrator's local
error estimate as a global proof.

The in-memory snapshot covers measurement data, assumptions, matrices, source,
time grid and output balls. Mutations invalidate queries. `verify_certificate`
checks identity and independently recomputes the bounds without an SDP
optimizer. Portable serialized proof bundles are future work.
The scattering certificate has its own identity snapshot: constructors check
it before reusing/replaying bounds, including when inputs are changed before
a trace exists. `verify_certificate(::ScatteringCertificate)` checks identity
and replays its complete-frequency proof. See [`identity.jl`](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/src/identity.jl).

```@raw html
<a id="7-exact-common-delay-a-restricted-additional-theorem"></a>
```

## 7. Exact common delay: a restricted additional theorem

The delayed path assumes an independently justified physical factorization

```math
S_{\rm physical}(s)=e^{-s\tau}\widetilde S_{\rm physical}(s),\qquad \tau\ge0,
```

with **one exact known delay**, causal zero-history core, and the previous
core scattering assumptions. Delay uncertainty is not discarded. A nominal
phase-slope fit cannot establish this support assertion.

With matched resistive terminations at both ports,
``a_1=uH(t)/(2\sqrt{z_1})``, ``a_2=0``, so no reflected outgoing wave changes
the incident drive. For output port ``j``, let ``q_j=\delta_{j1}u/2``.
Writing ``y_{0,j}`` for the physical undelayed-core voltage gives

```math
y_{\tau,j}(t)=
\begin{cases}
q_j,&0\le t<\tau,\\
y_{0,j}(t-\tau),&t\ge\tau.
\end{cases}
```

Therefore the existing core ball transfers unchanged after arrival; before
arrival the output is the known source-direct value. The source-port value
is not generally zero before arrival. The arrival convention is right
continuous.

A separate `ExactDelayTrace` represents this possible jump; an ordinary
continuous piecewise-linear center would require radius at least half the
jump. Core feedthrough uncertainty ``\eta>0`` is allowed by the existing core
theorem and is shifted with the response. It is **not** falsely represented
as a decaying raw delayed residual.

Measured core data are obtained by multiplying each raw matrix by
``e^{+j2\pi f_k\tau}``. Exact multiplication preserves the spectral-norm tube
radius, but floating-point storage introduces additional error. The conversion
encloses phase arithmetic and complex multiplication and inflates the stored
core radius accordingly. It retains the raw/core link for verification.
Core priors must be established separately.

Shifted query times and horizons require outward-rounded arithmetic and
segment-aware evaluation. Arrival is never crossed by interpolation.
Wrapper identity/replay additionally covers delay, physical-support provenance,
raw/core data, connection parameters and pre-arrival guards.

This theorem does not cover mismatched/dynamic terminations, mixed port delays,
nonzero history, arbitrary sources, or delayed feedback. It does not add a
general delayed device to CircuitDynamics.

```@raw html
<a id="8-positive-real-reference-changes"></a>
```

## 8. Positive real reference changes

For constant positive diagonal power-wave references ``R,R'``, put

```math
\Gamma=(R'-R)(R'+R)^{-1},\qquad D=(I-\Gamma^2)^{1/2}.
```

The normalized transform is

```math
F(S)=D^{-1}(S-\Gamma)(I-\Gamma S)^{-1}D.
```

The outer factors cannot be omitted for general unequal references.
For example, ``S=\begin{bmatrix}0&1\\1&0\end{bmatrix}``, ``R=I``,
``R'=\operatorname{diag}(4,1)`` gives
``F(S)=\begin{bmatrix}-0.6&0.8\\0.8&0.6\end{bmatrix}``, which is symmetric and lossless.
Omitting normalization instead produces
``\begin{bmatrix}-0.6&0.64\\1&0.6\end{bmatrix}``,
which is not passive.

For a center ``T`` and any ``S`` in its radius-``\epsilon`` tube,

```math
F(S)-F(T)=D(I-S\Gamma)^{-1}(S-T)(I-\Gamma T)^{-1}D.
```

Let verified bounds be ``l\ge\|(I-T\Gamma)^{-1}\|_2``,
``r\ge\|(I-\Gamma T)^{-1}\|_2``,
``g\ge\|\Gamma\|_2``, ``d\ge\|D\|_2``. With the **strict** test
``\rho=l\epsilon g<1``, the transformed tube radius is bounded by

```math
\epsilon'\le\frac{d^2lr}{1-\rho}\epsilon+\epsilon_{\rm arithmetic}.
```

Realified interval inverse enclosures and the stored-center arithmetic bound
are used. An inverse failure raises `VerificationError`; there is no
success-shaped fallback.

This is a measurement-coordinate transformation, not automatic transport of
physical priors. For example, ``S(s)=1/(s+1)`` with scalar ``\Gamma=0.5`` has a
renormalized pole at ``-0.5``. An old strip margin ``\sigma=0.75`` cannot be reused.
Instantaneous reflections, residual tails and delay support can also change.

## 9. Evidence pitfalls, not additional inference rules

The advisory implementation is [`diagnostics.jl`](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/src/diagnostics.jl).
Its phase, noise and roll-off estimates do not enter a certificate as
physical evidence. The following elementary counterexamples explain why.

The stable all-pass ``((1-s)/(1+s))^2`` has positive group delay
``4/(1+\omega^2)`` but no positive causal transport delay. The stable passive
``(s+1)/(s+2)`` has negative DC group delay ``-1/2``. Neither phase observation
justifies automatic delay stripping or a noncausality diagnosis.

A Gaussian second-difference MAD is a statistical estimate, not a deterministic
measurement tube. Observed roll-off is not an infinite residual-tail theorem;
positive attenuation ``A`` dB corresponds to amplitude ``10^{-A/20}``.
Even physical ``S=0`` with nominal ``S_0=c`` needs feedthrough-error bound
``\eta\ge|c|``. The physical high-frequency limit and nominal limit must both
be considered.

For a known common delay, a shifted bound is
``M_{\sigma,\rm delayed}\le e^{\sigma\tau}M_{\sigma,\rm core}``, not just
``e^{\sigma\tau}``. Even the passive zero-delay low-pass ``a/(s+a)`` has
shifted gain ``a/(a-\sigma)>1`` for ``0<\sigma<a``.
Ideal steps do **not** require ``\eta=0``: memoryless uncertainty
``|d|\le\eta`` under a bounded incident step has error at most ``\eta|a|``.
Section 4 provides the implemented pointwise closure.

Passivity alone cannot rescue arbitrary lossless loops: with physical
``S=1`` and ``a=b+u``, the instantaneous loop is singular despite a passive
device. Section 3's failed sufficient checks must remain inconclusive.

## 10. Common-delay feedback: a separate finite-horizon theorem

For one exact positive common delay, causality leaves only
`floor(T/d)` arrived echoes on a finite horizon. The
[delayed-feedback guide](delayed-feedback.md) owns the finite-echo identity,
the `(g,d,h)` norm-triple algebra, physical/nominal cascade-error recurrence
and arrival-error proof. This avoids applying the rational small-gain theorem
to a falsely rationalized propagation delay.

[`certify_delayed_feedback_step`](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/src/delay_certificate.jl) issues
conditional physical balls; [`delayed_feedback_step`](https://github.com/CircuitDynamics/PortEmbedCertificates.jl/blob/dev/src/delay_feedback.jl)
is an ordinary floating-point reference and never does.
Neither constitutes an all-time delayed-loop stability proof. Unequal or
uncertain delays, nonlinear embeddings and unknown histories require
different proofs and are not implemented by these APIs.
