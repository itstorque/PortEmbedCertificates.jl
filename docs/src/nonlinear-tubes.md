# Conditional nonlinear waveform tubes

!!! important "Conditional theorem and implemented subset"
    The [nonlinear adapter](nonlinear-certification.md) implements a bounded
    semilinear conductance class. The lower-level closure also accepts
    explicitly assumed reduced models and bounds; it does not automatically
    verify arbitrary nonlinear DAEs. This page derives the sufficient
    conditions, not a guarantee that every admitted device passes them.

## 1. Required representation

Normalize each signal block using declared physical scales before taking the
norms below; mixing unscaled amperes, kelvin and volts is not a physical norm.
Fix ``T<\infty``. Following a verified regular/index-one reduction, suppose
the exact error equations about a reconstructed nominal trajectory are

```math
\begin{aligned}
\dot e &= Ae+B_ww+B_nn-d,\qquad e(0)=e_0,\\
a &= \widehat a+C_ae+D_{aw}w+D_{an}n,\qquad w=\Delta a,\\
q:=z-\widehat z &= C_ze+D_{zw}w+D_{zn}n,\\
y-f &= (\widehat y-f)+C_ye+D_{yw}w+D_{yn}n.
\end{aligned}
```

Here ``d`` is the enclosed numerical reconstruction defect, ``e_0`` encloses
initial error, and ``f`` is the reported native output reconstruction.
``A`` is a verified Hurwitz scaffold; the trajectory itself can be nonlinear.
State-dependent storage, algebraic elimination and observables must actually
admit these equations on the proposed domain. Arbitrary nonlinear DAEs are
not covered merely by writing an ``A``.

Assume the zero-history causal residual obeys on every prefix

```math
\|w\|_2\le\gamma_2\|a\|_2,\qquad
\|w\|_\infty\le\eta\|a\|_\infty+\gamma_{21}\|a\|_2.
```

These are existing measured-block evidence *types*, not evidence inferred
from the nonlinear simulation. Let

```math
n(t)=\phi_t(q(t))+r(t),\qquad
\phi_t(0)=0,\qquad
|\phi_t(q_1)-\phi_t(q_2)|\le L|q_1-q_2|,
```

on ``|q|\le R``. The local law is measurable in time and Lipschitz in the
state argument. ``r`` is forcing from constitutive/model discrepancy along
the nominal trajectory, with bounds ``R_2,R_\infty``. Uniform bounds must
hold for every admissible fixed physical parameter/model instance.

## 2. Energy closure

Set

```math
e_f(t)=e^{At}e_0-\int_0^t e^{A(t-s)}d(s)\,ds,
\quad a_0=\widehat a+C_ae_f,\quad q_0=C_ze_f,
\quad y_0=(\widehat y-f)+C_ye_f.
```

For ``i\in\{a,z,y\}`` and ``j\in\{w,n\}``, define

```math
G_{ij}(s)=D_{ij}+C_i(sI-A)^{-1}B_j.
```

Let ``g_{ij}`` be verified ``L^2\to L^2`` gain bounds, **including direct
terms**. Let ``A_{0,2}\ge\|a_0\|_2`` and ``Q_{0,2}\ge\|q_0\|_2``. Then

```math
\begin{pmatrix}\|w\|_2\\\|n\|_2\end{pmatrix}
\le
\underbrace{\begin{pmatrix}
\gamma_2g_{aw}&\gamma_2g_{an}\\
Lg_{zw}&Lg_{zn}
\end{pmatrix}}_{M_2}
\begin{pmatrix}\|w\|_2\\\|n\|_2\end{pmatrix}
+
\underbrace{\begin{pmatrix}
\gamma_2A_{0,2}\\LQ_{0,2}+R_2
\end{pmatrix}}_{b_2}.
```

If ``\rho(M_2)<1``, nonnegativity gives

```math
\begin{pmatrix}\overline W_2\\\overline N_2\end{pmatrix}
=(I-M_2)^{-1}b_2,\qquad
\overline A_2=A_{0,2}+g_{aw}\overline W_2+g_{an}\overline N_2.
```

For a nonnegative two-by-two matrix ``M=(m_{ij})``, a directly checkable
acceptance condition is

```math
m_{11}<1,\quad m_{22}<1,\quad
(1-m_{11})(1-m_{22})-m_{12}m_{21}>0.
```

All acceptance margins and inverse bounds require verified arithmetic, not
an unvalidated floating-point eigenvalue.

### Scalar sector centering

Suppose the whole-domain derivative sector of a scalar device is
``m\le N_p'(v)\le M`` uniformly over its physical parameter family.
Choose a constant ``k=(m+M)/2``. By the mean-value theorem,

```math
\psi_{p,t}(q)=N_p(\widehat z+q)-N_p(\widehat z)-kq
```

has Lipschitz constant at most ``(M-m)/2``.
For a monotone scalar sector ``[0,L]``, this is ``L/2``.
Stored rounded centers require an outward bound on ``|[m,M]-k|``.
The constitutive discrepancy forcing remains present.

Writing ``n=Kq+\nu``, with diagonal ``K`` for separate scalar devices,
requires a full loop transformation. Define
``J=(I-D_{zn}K)^{-1}``, ``F=KJ`` and
``P_n=I+FD_{zn}``, with a verified inverse. Then

```math
\begin{aligned}
A_c&=A+B_nFC_z,&
B_{wc}&=B_w+B_nFD_{zw},&
B_{\nu c}&=B_nP_n,\\
C_{ic}&=C_i+D_{in}FC_z,&
D_{iwc}&=D_{iw}+D_{in}FD_{zw},&
D_{i\nu c}&=D_{in}P_n,\quad i\in\{a,z,y\}.
\end{aligned}
```

The identities follow by solving
``(I-D_{zn}K)q=C_ze+D_{zw}w+D_{zn}\nu``.
Transform additional affine terms too, and recompute every gain and domain
test. The full nonlinear nominal simulation is unchanged.
An unverified inverse cannot be replaced by a pseudoinverse.

This can retain useful dissipative slope in the scaffold, but does not
guarantee that the final radius halves. Arbitrary vector monotonicity is not
enough: a skew-symmetric map is monotone, yet subtracting ``(L/2)I`` can
increase its norm. A scalar or verified symmetric-Jacobian sector is required.

## 3. Peak closure and physical output

Let ``d_{ij}=\|D_{ij}\|``. Bound the strictly proper paths by constants
``K_{ij}`` satisfying

```math
\|G_{ij}v\|_\infty
\le d_{ij}\|v\|_\infty+K_{ij}\|v\|_2.
```

For example, ``K_{ij}^2`` can be bounded above by the largest eigenvalue of
``\int_0^T C_i e^{As}B_jB_j^\top e^{A^\top s}C_i^\top\,ds``.
This separates direct action from the finite-energy convolution.
**A nonzero direct term has no finite ``L^2\to L^\infty`` gain.**

With bounds ``A_{0,\infty}`` and ``Q_{0,\infty}``, define

```math
M_\infty=
\begin{pmatrix}
\eta d_{aw}&\eta d_{an}\\
Ld_{zw}&Ld_{zn}
\end{pmatrix},\qquad
b_\infty=
\begin{pmatrix}
\eta(A_{0,\infty}+K_{aw}\overline W_2+K_{an}\overline N_2)
 +\gamma_{21}\overline A_2\\
L(Q_{0,\infty}+K_{zw}\overline W_2+K_{zn}\overline N_2)+R_\infty
\end{pmatrix}.
```

If ``\rho(M_\infty)<1``, set
``(\overline W_\infty,\overline N_\infty)^\top=(I-M_\infty)^{-1}b_\infty``.
Then

```math
\overline Q_\infty=
Q_{0,\infty}+K_{zw}\overline W_2+K_{zn}\overline N_2
+d_{zw}\overline W_\infty+d_{zn}\overline N_\infty
```

must remain inside the proposed domain: ``\overline Q_\infty<R``.
Every additional physical state/parameter/operating-domain restriction must
also pass. Componentwise physical-output bounds follow from

```math
\|y-f\|_\infty\le
Y_{0,\infty}+K_{yw}\overline W_2+K_{yn}\overline N_2
+d_{yw}\overline W_\infty+d_{yn}\overline N_\infty,
```

using each output row and undoing its declared scaling.
The ``\gamma_{21}\overline A_2`` term cannot be dropped: ``\eta`` alone is
not a bound on the residual's complete peak response.

If all four ``D_{aw},D_{an},D_{zw},D_{zn}`` vanish, then ``M_\infty=0``;
the energy test plus direct evaluation of these peak bounds suffices.

## 4. Why the domain check is not circular

For a convex error ball, extend ``\phi_t`` by projection onto that ball.
The extension is globally Lipschitz with the same ``L``. The energy gain
test makes the coupled causal fixed-point map contractive in a weighted
product norm. The peak test bounds its iterates and their limit.
If the resulting tube lies strictly within the original domain, projection
was inactive and the solution satisfies the original constitutive laws.

This proves well-posedness for the **verified reduced equations**, not an
unexamined DAE. Algebraic branches, consistent initialization and reduction
maps remain separate obligations. An arbitrary bounded but discontinuous
state-dependent modeling error does not establish uniqueness.

The norm statements are initially almost-everywhere statements. Literal
pointwise and one-sided jump balls require the recorded causal regularity,
source conventions and a verified treatment of discontinuities; arbitrary
changes at isolated times are not controlled by ``L^2`` norms.

## 5. Frozen versus nonlinear nominal trajectories

For a full nonlinear nominal trajectory,
``\phi_t(q)=N(\widehat z+q,u)-N(\widehat z,u)``; the nominal nonlinearity
cancels. There is no need to charge its entire magnitude as an error.
Only incremental sensitivity, numerical defect and genuine model discrepancy
remain.

For a frozen affine approximation ``\mathcal L``, with remainder
``\mathcal R=N-\mathcal L``, the error channel is instead

```math
n=
\big[\mathcal R(\widehat z_L+q,u)-\mathcal R(\widehat z_L,u)\big]
+\mathcal R(\widehat z_L,u).
```

The final term is **nonzero remainder forcing**. Omitting it would falsely
certify the linearization as exact. A Jacobian at one point is not a bound
on this forcing or on incremental behavior over the tube.

## 6. Limits and sharper methods

- Unknown prehistory or stored S-block residual energy needs additional
  forcing/history evidence. A biased device is not automatically a
  zero-history initial-value problem.
- These are finite-horizon sufficient conditions. Persistent DC can make
  energy budgets grow; uniform nonlinear DC claims also need residual
  bounded-input evidence, a verified equilibrium and appropriate convergence
  or invariant-domain witnesses.
- Hybrid switches require event-time and reset enclosures, not the smooth
  theorem alone. Near a grazing threshold, multiple mode histories may remain
  admissible and must be retained or refused.
- Time-local linearization can reduce conservative incremental gains, but
  requires validated time-varying propagation rather than silently reusing
  LTI gains.
- Incremental sector or integral quadratic constraints can be sharper than
  scalar Lipschitz bounds. Ordinary passivity of individual devices is not
  automatically an incremental error bound around a biased trajectory.

The structured-feedback viewpoint is consistent with the classical
[Megretski--Rantzer IQC framework](https://portal.research.lu.se/en/publications/system-analysis-via-integral-quadratic-constraints/);
this derivation spells out the additional peak, numerical and domain
obligations needed for waveform balls.
