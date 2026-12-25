# What a standing-wave test can miss

The quantifiers matter. The [cubic calculation](../standing/README.md) rules out one determinant model for a particular class of waves. It cannot by itself single out the Einstein action among analytic chiral densities. Even an all-orders test on these waves leaves freedom in the choice of metric.

Use the [analytic pure-connection convention](../../metric/waverigidity.md). Put

```math
 X_{ij}=\frac{F_i\wedge F_j}{-2i\nu},\qquad
 U=\frac{3X}{\mathrm{tr}X}-I,\qquad
 R(U)=\frac{3\sqrt{I+U}}{\mathrm{tr}\sqrt{I+U}},\qquad
 f_E=2\,\mathrm{tr}X-\frac23(\mathrm{tr}\sqrt X)^2 .
```

Work locally at $X=I$ with a real oriented volume $\nu$. The equations are $d_A(PF)=0$ with $P=f_X$ and the real metric prescription $F=-s(U)R(U)\Sigma(g)$. Here $\Sigma$ denotes the chiral two-forms. The Einstein choice is $f=f_E$, $s=1$. There are three different ways an inference can fail.

## 1. No fixed finite order determines the holomorphic action

Keep $s=1$. For any integer $m\ge 2$ and nonzero real $\lambda$, set

```math
 D=\det U,\qquad
 f_m=f_E+\lambda(\mathrm{tr}X)D^m .
```

This is holomorphic, homogeneous of degree one, rotation invariant and real on the real slice. The perturbation leaves the normalization and nonzero traceless Hessian at $I$ unchanged. If a nonnegative perturbation on the positive slice is preferred, take even $m$ and positive $\lambda$.

The new term changes the field equation. On $X=I+t\,\operatorname{diag}(1,1,-2)$ its value is $3\lambda(-2t^3)^m$ with nonzero second derivative for small $t\ne0$. This Hessian can be probed by a temporal principal symbol. With diagonal $X$ and $F_i=-\sqrt{x_i}\,\Sigma_i$, take $\delta F_i=b_i e^0\wedge e^i$. Then $\delta X_{ii}=-i\sqrt{x_i}b_i$ with zero off-diagonal variation. Any diagonal direction can be reached by complex $b_i$, and the second wedge variations vanish. Thus the principal symbol changes. A rescaling of $f_E$ is excluded by the unchanged Hessian at $I$ and a trace term has zero Hessian.

With $C=\operatorname{adj}U$, the chain rule gives the exact identity

```math
 \lambda^{-1}(P_m-P_E)
 =D^m I +mD^{m-1}
 \left(3C-\mathrm{tr}\big(C(I+U)\big)I\right).
```

For a smooth amplitude expansion $U=\epsilon V+O(\epsilon^2)$, the adjugate starts at degree two and $D$ starts at degree three. If $\det V=0$ everywhere, the determinant starts at degree four or later. In particular the standing wave has $V=2h$ with a zero longitudinal row and column, by the [linear curvature calculation](../standing/quadratic.md) and the Einstein coframe.

| First variation | Change to the field equation | Einstein coefficients that always carry over |
| --- | --- | --- |
| Arbitrary | $O(\epsilon^{3m-1})$ | Through degree $3m-2$ |
| $\det V=0$ identically | $O(\epsilon^{4m-2})$ | Through degree $4m-3$ |

Indeed the difference is $d_A((P_m-P_E)F)$ on the **same** connection. Spacetime differentiation preserves formal amplitude order. The metric prescription is unchanged. For $m=2$ this transfers every Einstein solution through fourth order and the polarized wave through fifth order. The polarized construction below supplies the needed coefficients. For any chosen finite order there is one non-Einstein action passing the test at that order for every available Einstein family. Varying $m$ with the order does not produce one alternative action that passes all orders.

For the polarized wave, the [one-wave theorem](polarized/README.md) sharpens this lower bound under its stated assumptions. With $m=2$ a [change to the metric and connection](polarized/calculation.md#2-repair-at-order-r) reaches order six, and every real-cone continuation fails at order seven. For $D^m$ with $m\ge 1$ the corresponding orders are $4m-2$ and $4m-1$.

## 2. A holomorphic scale ambiguity for exact polarized waves

Keep the Einstein **action** and allow the metric prescription to vary. Write $J=\mathrm{tr}(U^2)$. We show that on this set of polarized waves the holomorphic choice

```math
 s(U)=1+\lambda J,\qquad g_*=\frac{g}{s(U)}
```

gives a real metric for every sufficiently small amplitude, yet $g_*$ fails the Einstein equations. This distinguishes uniqueness of the action from uniqueness of the reconstructed metric.

### Exact polarized solution germs

Use the [exact Ricci reduction](../standing/einstein.md#exact-component-reduction) for the diagonal metric there, with $a=-1/\eta$. Fix a negative time and give the following data on that slice for any of the real temporal profiles $q$ in that calculation,

```math
 w=\epsilon q\cos(kz),\quad w'=\epsilon q'\cos(kz),\quad
 n=\epsilon^2\frac{q q'}{4a}\cos(2kz),\quad d=0 .
```

They solve $a n_z-w'w_z=0$ exactly. Set $v=w'$, $b=w_z$ and evolve

```math
 \begin{aligned}
 d'&=3a(e^{2n}-1),&
 n'&=\frac{v^2+e^{-2d}b^2}{2a}-\frac{d'}2,\\
 w'&=v,& b'&=v_z,\\
 v'&=e^{-2d}(b_z-d_z b)-(2a+d')v .
 \end{aligned}
```

After substitution of $d'$ these first-order equations are in Cauchy–Kowalevski form, solved for all time derivatives. The coefficients and data are analytic. Treat $\epsilon$ as another tangential variable. Analytic local existence and uniqueness give jointly analytic periodic solutions for a short common time by patching around the compact spatial circle. The relation $b=w_z$ propagates and the exact Ricci reduction propagates the momentum condition, so all ten Einstein equations hold. The prescribed profile follows at first order by uniqueness. On any fixed compact interval of negative time the formal recursion also works at every finite order. At each order there are linear evolution equations with coefficients depending only on time, and forcing from finitely many lower-order Fourier coefficients. Each new harmonic therefore satisfies a regular linear ODE. The short-time analytic claim needs no convergence argument on the longer interval.

### Reality and the changed scalar curvature

Use the Einstein chiral Levi-Civita connection of $g$. In a real diagonal coframe its spatial matrix has imaginary diagonal entries and real entries only in the two transverse off-diagonal positions. This follows from the spatial spin connection and diagonal extrinsic curvature as in the [chiral control](../standing/einstein.md#a-second-control-in-the-chiral-variables). With $S=\operatorname{diag}(-1,1,1)$ this says $SAS=-\overline A$ for the spatial matrix. Hence $SBS=\overline B$ for $B=\operatorname{cof}A+K\partial_z A$, since $SKS=-K$. The real diagonal electric matrix $E$ commutes with $S$. For $N=E^{-1}B$ we obtain $SNS=\overline N$.

Here $F=N\Sigma(g)$ in a matched frame, $N$ is symmetric and $\mathrm{tr}N=-3$. With $\nu$ equal to the metric volume, $X=N^2$ and $R(U)=-N$. Thus $SUS=\overline U$ and $J$ is real, even when entries of $U$ are complex. Near the background $s$ is positive and $\Sigma(g_*)=\Sigma(g)/s$. Consequently the same stationary connection satisfies the new metric prescription exactly. Because $s=1+O(\epsilon^2)$, the first-order metric is unchanged.

To see a difference invariant under coordinates, set $p=-k\eta$, with temporal phase $\delta$. At first order $N=-I-\epsilon h+O(\epsilon^2)$ by the normalized spatial curvature and the real electric coframe. Therefore $U=2\epsilon h+O(\epsilon^2)$. Using the two transverse polarizations in the [quadratic calculation](../standing/quadratic.md) gives

```math
 J=\epsilon^2 J_2+O(\epsilon^3),\qquad
 J_2=16\eta^6\left(\cos(2kz)+\cos(2p+2\delta)\right).
```

For signature $(-,+,+,+)$ and $\Box=\nabla^\mu\nabla_\mu$, the four-dimensional conformal change formula gives

```math
 \mathrm{Scal}(g_*)=12+\lambda\epsilon^2(12+3\Box_0)J_2+O(\epsilon^3),\qquad
 \Box_0=\eta^2\left(-\partial_\eta^2+\frac2\eta\partial_\eta+\partial_z^2\right)
```

on these profiles. The coefficient of $\epsilon^2\cos(2kz)$ is $-16\lambda\eta^6(42+12k^2\eta^2)$, which never vanishes for $\eta<0$ and $\lambda\ne0$. An Einstein metric has constant scalar curvature. The scale ambiguity genuinely changes this physical interpretation. It remains a change of prescription. It is unavailable when the prescription is fixed to $s=1$ or tied independently to the action.

## 3. An action ambiguity if holomorphicity is dropped

For clarity, this example lies **outside the holomorphic class**. Use a single complex connection and its conjugate, keep $s=1$, and vary the real action with density

```math
 \operatorname{Re}f_E + \lambda\,\operatorname{Re}(\mathrm{tr}X)
          \left(\operatorname{Im}J\right)^2 .
```

This is real analytic and homogeneous under positive real rescaling. It mixes the two chiralities. The added term and its first derivative vanish on every polarized Einstein solution just constructed, so these exact real waves remain stationary under arbitrary connection variations. The new term starts at fourth degree in the shape and preserves the quadratic response at isotropy.

For $X=I+(u+iv)\operatorname{diag}(1,-1,0)$ with $u,v$ real, the added density is $48\lambda u^2v^2$. Its second derivative along $v$ at $v=0$ is $96\lambda u^2$. The temporal variation from Section 1 realizes this direction using real $b_i$. Thus the unrestricted field equation really changes. This says nothing about ghost freedom, well-posedness or arbitrary polarizations for the modified theory.

**Boundary of the argument.** The finite-order construction varies the action but tests a finite number of coefficients. The exact holomorphic example varies the metric scale alone. The exact action example drops holomorphicity. None defeats the [two-direction theorem](cone.md). For that specific pattern, $f_m$ passes through amplitude order $3m-2$ and fails at $3m-1$, since its first density difference has degree $3m$. For example the determinant-squared deformation first fails at degree five for that pattern. Its first failure for the older fixed-polarization pattern is a separate question.

Run `python -I limits.py` with SymPy 1.14 for the [algebraic checks](limits.py). They cover differentiation, order examples, the polarized conjugation identity and the scalar-curvature coefficient. The analytic existence and continuation arguments are mathematical steps above.
