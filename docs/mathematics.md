# Mathematical contract

## Conditional statement

Fix a proper real rational nominal scattering matrix
$S_0(s)=C_0(sI-A_0)^{-1}B_0+D_0$ and a correctly reduced linear LE environment.
All stored nominal coefficients and circuit parameters are exact proof inputs
unless explicitly enclosed by intervals.

Assume the unknown physical scattering operator is causal and real-conjugate,
has zero prehistory, and obeys the recorded analyticity, measurement,
feedthrough and residual-tail conditions. Assume the source is the stated
constant step and all dynamic initial states are zero. Then, if the verified
tests below pass, every admissible physical output satisfies

$$
|y(t)-f(t)|\le g_{\rm err}(t)
$$

on every reported trusted segment. Here $f$ is the piecewise-linear
interpolation of the supplied simulator's scalar output samples; its numerical
and interpolation errors are included in $g_{\rm err}$.

The theorem is conditional, not a finite-data proof of physical assumptions.
Full assumption-class nonemptiness is not established by this release.

## 1. From noisy data to complete-frequency residual bounds

Let $S=S_0+\Delta$, and suppose

$$
\|S(s)\|_2\le M_\sigma,\qquad \Re s>-\sigma.
$$

A verified shifted bounded-real witness gives
$G_{0,\sigma}\ge\sup_\omega\|S_0(-\sigma+j\omega)\|_2$ and verifies
$A_0+\sigma I$ is Hurwitz. Set $M_{\Delta,\sigma}=M_\sigma+G_{0,\sigma}$.
Cauchy's estimate on scalarizations of $\Delta$ gives

$$
\|\Delta''(j\omega)\|_2\le 2M_{\Delta,\sigma}/\sigma^2.
$$

For measurement tubes of radius $\epsilon_k$, define

$$
d_k=\|S_{{\rm meas},k}-S_0(j\omega_k)\|_2+\epsilon_k,
\qquad
\bar\delta_k=\max(d_k,d_{k+1})+
\frac{h_k^2M_{\Delta,\sigma}}{4\sigma^2}.
$$

Frobenius norms are allowed as conservative spectral-norm upper bounds. The
grid must include DC and cover every positive frequency up to its endpoint.
The implementation converts Hz to rad/s using an interval enclosure of $\pi$.

Write $\Delta=D_\Delta+\widetilde\Delta$, with
$\|D_\Delta\|_2\le\eta$. Require an independently justified tail

$$
\|\widetilde\Delta(j\omega)\|_2
\le C(1+\omega/\omega_{\rm ref})^{-p},
\quad \omega\ge\omega_{\rm start},\quad p>1/2,
$$

where the measured band reaches $\omega_{\rm start}$. Integrating this tail
analytically and using real-conjugate symmetry gives

$$
\gamma_2=\max\left\{\max_k\bar\delta_k,\,
\eta+C(1+\omega_{\max}/\omega_{\rm ref})^{-p}\right\},
$$

$$
\gamma_{2\to\infty}^2=
\frac m\pi\left[
\sum_kh_k(\bar\delta_k+\eta)^2+
\frac{C^2\omega_{\rm ref}}{2p-1}
(1+\omega_{\max}/\omega_{\rm ref})^{1-2p}\right].
$$

Thus $\Delta:L^2\to L^2$ has gain at most $\gamma_2$, and only the
**strictly proper** part $\widetilde\Delta:L^2\to L^\infty$ has gain at most
$\gamma_{2\to\infty}$. Nonzero feedthrough cannot be bounded pointwise using
input energy alone.

Necessary data rejection checks use
$|S_{{\rm meas},ij}|-\epsilon>1$ for passive devices, and DC imaginary parts
whose tubes exclude real values. These are not a replacement for full Pick
feasibility. This implementation avoids the ill-scaled/inconsistently realified
Pick code in the preliminary worked example.

## 2. Independent rational-family tail construction

Suppose a physical component box produces interval matrices
$(A_f,B_f,C_f,D_f)$. A common verified shifted KYP witness controls all members.
Family and nominal state dimensions need not match.

Choose $\Omega>2\max(\|A_f\|_2,\|A_0\|_2)$. Expand both proper transfers:

$$
C(sI-A)^{-1}B=
\sum_{j=0}^{q-1}\frac{CA^jB}{s^{j+1}}
+\frac{CA^q(sI-A)^{-1}B}{s^q}.
$$

At the edge $\Omega$, bound the coefficient differences and remainder by

$$
E_\Omega=
\sum_{j=0}^{q-1}
\left\|C_f(A_f/\Omega)^j B_f/\Omega
-C_0(A_0/\Omega)^j B_0/\Omega\right\|_2
+\frac{2}{\Omega}
\left(\|C_f(A_f/\Omega)^q\|_2\|B_f\|_2+
\|C_0(A_0/\Omega)^q\|_2\|B_0\|_2\right).
$$

Every term decreases at least as $\Omega/\omega$ for $\omega\ge\Omega$.
Therefore a valid residual-tail prior is

$$
C=2E_\Omega,\quad p=1,\quad \omega_{\rm ref}=\omega_{\rm start}=\Omega.
$$

Use $\eta\ge\|D_f-D_0\|_2$. Dimensionless powers prevent overflow and preserve
asymptotic cancellation between a fitted model and the physical family.
Twenty expansion terms are used by default. Broad boxes or badly conditioned
realizations can produce large tails or unmeasured gaps and must be rejected
rather than silently tightened.

For the RLC fixture, inward port currents and power waves give the
energy-scaled realization

$$
A=\begin{bmatrix}
-(Z_0+R)/L&-1/\sqrt{LC}\\
1/\sqrt{LC}&-1/(Z_0C)
\end{bmatrix},\quad
B=\begin{bmatrix}2\sqrt{Z_0/L}&0\\0&2/\sqrt{Z_0C}\end{bmatrix},
$$

$$
C_s=\begin{bmatrix}-\sqrt{Z_0/L}&0\\0&1/\sqrt{Z_0C}\end{bmatrix},\qquad
D=\operatorname{diag}(1,-1).
$$

Positive $R,L,C$ define a passive physical family. Finite samples select the
nominal fit; independent component specifications supply the box.

## 3. Verified wave interconnection

The environment equations are those in [the README](../README.md). With
$b=C_0x_0+D_0a+w$, eliminate the **nominal** instantaneous loop using a
verified inverse of $I-D_bD_0$. Retain all wave and physical-output maps:

$$
\dot x=Ax+B_uu+B_ww,\quad
a=C_ax+D_{au}u+D_{aw}w,\quad
y=L_yx+J_yu+K_yw.
$$

The adapter uses interval algebra and verified inverse enclosures, not
unconditional S-to-admittance inversion. A singular or unverified elimination
raises an explicit verification error.

Verify $\|D_{aw}\|_2\eta<1$. A strict bounded-real witness $P\succ0$ for
$H_{aw}=C_a(sI-A)^{-1}B_w+D_{aw}$ gives gain $\beta$ and nominal Hurwitz
stability. Require $\beta\gamma_2<1$.

The zero-state small-gain closure is

$$
\rho_a(t)=\frac{\|a_{\rm nom}\|_{L^2[0,t]}}{1-\beta\gamma_2},\qquad
\rho_w(t)=\gamma_2\rho_a(t).
$$

A failed sufficient test is inconclusive, not a demonstrated instability.

## 4. Continuous scalar error balls

Verified Gramian supersolutions satisfy

$$
AG_w+G_wA^T+B_wB_w^T\preceq0,\qquad
AG_u+G_uA^T+B_uB_u^T\preceq0.
$$

The exact Gramian may be singular; a positive-definite supersolution is used
when needed. For any prefix, dynamic-state output error is at most
$\sqrt{L_yG_wL_y^T}\rho_w$.

On each segment, bound the nominal incident-wave maximum using validated
endpoint values and a derivative bound. Integrate that maximum squared to
bound $\|a_{\rm nom}\|_{L^2}^2$. For the constant step,

$$
\|x_{\rm nom}(t)\|_2\le\sqrt{\operatorname{tr}G_u}\,|u|\sqrt T,\qquad
\|a_{\rm nom}'\|_2\le
\|C_aA\|_2\|x_{\rm nom}\|_2+\|C_aB_u\|_2|u|.
$$

An endpoint maximum plus half the segment width times this Lipschitz bound
covers every time in the segment.

Direct output uncertainty uses

$$
\overline a=
\frac{\overline{\|a_{\rm nom}\|}
+\sqrt{\operatorname{tr}(C_aG_wC_a^T)}\,\rho_w
+\|D_{aw}\|_2\gamma_{2\to\infty}\rho_a}
{1-\|D_{aw}\|_2\eta},
$$

$$
\overline w=\eta\overline a+\gamma_{2\to\infty}\rho_a,\qquad
g_{\rm model}=\sqrt{L_yG_wL_y^T}\rho_w+\|K_y\|_2\overline w.
$$

For the numerical center, validated augmented matrix exponentials enclose
exact nominal endpoint outputs. The maximum discrepancy from the supplied
simulator endpoints is included. The continuous chord error is at most
$h^2\sup|y_{\rm nom}''|/8$, where

$$
|y_{\rm nom}''|\le
\|L_yA^2\|_2\|x_{\rm nom}\|_2+\|L_yAB_u\|_2|u|.
$$

Consequently $g_{\rm err}$ includes model error, endpoint numerical error,
continuous interpolation error and query rounding. Each reported segment must
meet the requested absolute tolerance.

## 5. Validity-domain guard

An optional exact domain $|y|\le y_{\rm limit}$ requires the **entire**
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
