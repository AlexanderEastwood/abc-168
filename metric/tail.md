# Can gravity be a local formula for the detector?

**A compact disturbance creates a problem for any such formula.** A detector can return exactly to its resting state outside a bounded region on a given time slice. In ordinary asymptotically flat Einstein gravity its positive energy requires a gravitational field extending arbitrarily far. No fixed number of extra detector derivatives repairs this mismatch.

We prove a lower bound on the metric change on every sufficiently distant annulus. Even unlimited causal memory fails under a specified smoothness and memory bound. These results test automatic reconstruction from freely prepared detector waves. They do not forbid an independent metric, initial data obtained by solving spatial constraints, or all forms of emergent gravity.

## 1. What is assumed

For the converse question of reconstructing detector data from a gravitational snapshot, see the [interior counterexamples](interior.md). If a rule must preserve every free wave throughout spacetime, the [feedback obstruction](feedback.md) removes the memory and spatial decay assumptions under a differentiability hypothesis.

Use three spatial dimensions, a complete spacelike slice diffeomorphic to $`\mathbb R^3`$, one asymptotically flat end, no boundary and zero cosmological constant. Use a common asymptotically Cartesian chart in which rest gives $`h=\delta`$, $K=0$. Here $h$ is the spatial metric and $K$ its extrinsic curvature. Assume smooth standard asymptotic decay for the spacetime positive mass theorem, for instance $`h-\delta=O_2(r^{-1})`$, $`K=O_1(r^{-2})`$ with the corresponding local Hölder bounds and integrable constraint densities. The subscript counts controlled derivatives, each with an extra power of decay.

Set

```math
2\mu=R^{(3)}+(\mathrm{tr}K)^2-|K|^2,\qquad
J=\mathrm{div}(K-h\mathrm{tr}K).
```

We require the dominant energy condition $`\mu\ge|J|_h`$. With the [supplied action](beam.md#1-the-coupled-model), $`\mu`$ is $`\kappa`$ times the sum of the positive setting and gauge energies. The momentum bound follows separately by Cauchy–Schwarz for the scalar derivatives and by the electric and magnetic field inequality for each gauge component. In particular any nonzero setting derivative gives $`\mu>0`$ somewhere. We require only the constraints for the obstruction with matter.

The geometric ADM energy, in length units, is the limit $`E=\lim_{r\to\infty}m(r)`$ of

```math
m(r)=\frac{1}{16\pi}\int_{|x|=r}
(\partial_j b_{ij}-\partial_i b_{jj})\,\nu_i\,dS,\qquad
b=h-\delta,\quad \nu=x/r .
```

The surface measure and indices in this flux are Euclidean. By the spacetime positive mass theorem and [Hirsch and Zhang's rigidity theorem, Theorems 1.1–1.2](https://arxiv.org/pdf/2203.01984#page=2), $`E\ge|\mathbf P|`$, and equality makes the initial data a spacelike slice of Minkowski spacetime. The Gauss and Codazzi equations then give $`\mu=J=0`$. Thus **$E>0$ for any nontrivial detector data in this class**. This uses the energy component of the ADM four-vector, irrespective of the choice of rest frame.

## 2. Arbitrary derivative order

Suppose a rule applied to every sufficiently small [detector wave](../geometry/README.md#4-putting-the-geometry-in-motion) on the flat reference spacetime produces gravitational data satisfying section 1. Assume that agreeing with the resting detector throughout a neighborhood of an event gives the resting metric there. This includes local formulas of arbitrary finite derivative order. It even permits dependence on the entire germ. The output is regular at rest.

Take smooth compactly supported initial changes of the settings or their velocities, with nonzero derivatives somewhere. Finite propagation gives an open spacetime neighborhood of rest at each sufficiently distant point on the initial slice. Hence $b$ is compactly supported and $E=0$, contradicting section 1. The same argument covers bounded comparison neighborhoods. No symmetry of the formula and no differentiability in its input were needed.

**Vacuum version.** If the output instead solves the vacuum Einstein equations, the same argument puts the data in Minkowski spacetime. The vacuum development is locally flat by Cauchy uniqueness. The induced spatial metric need not itself be flat on a bent slice. The conclusion concerns spacetime curvature.

For a rule depending smoothly on derivatives through order $m$, this vacuum conclusion holds for *all sufficiently small local solution data* near rest. Prescribe small spatial Taylor coefficients for position and velocity to the orders needed for the output Riemann tensor, at most $m+2$ for position and $m+1$ for velocity. In a setting chart multiply the corresponding Taylor polynomials by a fixed compact cutoff equal to one near the point. The wave equation determines all remaining time derivatives recursively. The compact data have arbitrarily small norms at any fixed finite regularity as the prescribed coefficients shrink. They realize the desired local curvature evaluation. If the resulting expression in the independent solution derivatives is real analytic, it therefore vanishes on its entire connected regular domain containing rest by the identity theorem.

This extends the [first-order test](first_order.md) in derivative order, with different global and rest-state hypotheses. In particular a metric defined only where four setting gradients are independent may be singular at rest and evade this argument.

## 3. How much of a tail is necessary?

Write $`\langle\cdot\rangle`$ for the normalized spherical mean and $`\tau=\log r`$, in fixed units. Put

```math
A=r\langle b_{\nu\nu}\rangle,\qquad
B=r\langle \mathrm{tr} b-b_{\nu\nu}\rangle .
```

Integrating the divergence tangentially on a sphere gives the exact identity

```math
4m=2A-\frac{dB}{d\tau}.
```

Indeed $`\partial_j\nu_i=(\delta_{ij}-\nu_i\nu_j)/r`$ and the mean radial divergence of $`b\nu`$ is $`r^{-2}\partial_r(r^2\langle b_{\nu\nu}\rangle)`$. The tangential trace is a sum of two diagonal entries, so $`A^2+B^2/2\le r^2\langle|b|_F^2\rangle`$.

On any annulus $`r_1\lt r\lt r_2`$ where $`m(r)\ge m_0>0`$, set $`L=\log(r_2/r_1)`$. Then

```math
\boxed{\quad
\int_{r_1}^{r_2} r^2\langle|b|_F^2\rangle\,\frac{dr}{r}
\ \ge\ 4m_0^2\left[L-\sqrt2\tanh(L/\sqrt2)\right].
\quad}
```

To prove it center $`\tau`$ on the logarithmic interval and use $`\chi=1-\cosh(\sqrt2\tau)/\cosh(L/\sqrt2)`$. This weight is nonnegative and zero at the endpoints. Integrate the flux identity against $`\chi`$ to get $`2\int\chi m=\int(\chi A+\chi' B/2)`$. Cauchy–Schwarz gives the bound because $`\chi-\chi''/2=1`$ implies $`\int(\chi^2+\chi'^2/2)=\int\chi=L-\sqrt2\tanh(L/\sqrt2)`$.

This holds on each sufficiently distant dyadic shell with $`m_0`$ arbitrarily close to $E$. Over long logarithmic intervals it yields

```math
\liminf_{T\to\infty}\frac1T
\int_{\tau_0}^{T}r^2\langle|h-\delta|_F^2\rangle\,d\tau\ge4E^2 .
```

The coefficient is sharp. In areal coordinates the Schwarzschild exterior has $`b=2E\,\nu\otimes\nu/(r-2E)`$. The inequality uses the metric *values*, so even small, rapidly oscillating changes of order $o(1/r)$ cannot supply a nonzero limiting flux. This is a statement in each chart satisfying the hypotheses, not a pointwise gauge-invariant metric amplitude.

## 4. Could the apparatus remember the entire past?

Test the rule on an explicit global input family. Follow a unit diagonal setting geodesic with signed parameter $`\pm\epsilon f(t,r)`$, where

```math
f(t,r)=\frac{F(r-t)-F(-r-t)}r
```

and $F$ is a nonzero smooth compact bump in $`(0,R_0)`$. Oddness of the numerator in $r$ gives a smooth radial solution at zero. The scalar satisfies the reference wave equation, so the geodesic gives exact setting waves. Their gauge curvature vanishes. They still have nonzero positive setting energy. These are inputs to the proposed reconstruction, with no claim that they already satisfy a coupled gravitational evolution.

At lookback $`u\ge0`$ the input differs from rest only for $`||y|-u|\le R_0`$. Its derivatives through each fixed order are bounded by $C/(1+u)$, by the explicit formula away from zero and regularity on the remaining compact set. Suppose the observer at $x$ can use history in $`|y-x|\le v u+B_0`$ with finite $`v,B_0\ge0`$. For $`r=|x|`$, no signal is available before lookback

```math
u\ge (r-R_0-B_0)/(1+v).
```

Thus any sublinear lookback fails. With unlimited lookback the entire history in that cone is still small, of order $1/r$ in the unweighted supremum norm of any fixed finite list of derivatives.

**Differentiable memory.** Use the same rest chart of the setting space for the two inputs, so their histories are opposite vectors. Suppose the metric response at rest is Fréchet differentiable in that supremum norm with remainder uniform in the observer's location. Then the linear responses cancel in $`b_++b_-`$, giving $o(1/r)$ uniformly. But the flux of this sum tends to $`E_++E_->0`$. Section 3 applies to the sum by linearity of the flux. We do not regard the sum as another physical solution. This proves impossibility even without an internal sign symmetry.

**An endpoint with growing memory weights.** Suppose more specifically that the response is one translation-independent map of the translated history, with a second-order Taylor expansion and bounded bilinear term in the norm

```math
\|w\|_\beta=\sup_{u\ge0,\ |y|\le vu+B_0}(1+u)^\beta |w(-u,y)| .
```

The history $w$ can list the setting and its derivatives through any fixed order in the geodesic chart. Assume the bilinear term is defined on the ambient space of continuous weighted histories, allowing time cutoffs there. For $`\beta<1/2`$ the norm is $`O(r^{\beta-1})`$, so the even response is $o(1/r)$. At **$`\beta=1/2`$ the obstruction still holds**.

To see this, if the uniform little-oh estimate failed, choose observers with radii $`r_j\to\infty`$ violating it. Multiply each translated history by $`\sqrt{r_j}`$ to give a bounded sequence $`w_j`$ in this norm. Each vanishes for lookback below a threshold tending to infinity, and each has weighted tail tending to zero for large lookback. Pass to a subsequence and truncate in time to disjoint successive intervals with errors tending to zero in norm. Denote the truncated list by $`v_j`$.

For any scalar component $B$ of the bounded quadratic term, $`\sum_j|B(v_j,v_j)|`$ is bounded. Indeed take independent random signs $`\eta_j`$ on any finite sublist. Both sums $`\sum\eta_j v_j`$ and $`\sum\eta_j\mathrm{sign}(B(v_j,v_j))v_j`$ are bounded in norm independently of the sublist by disjointness. Applying $B$ to this pair and averaging leaves exactly the sum of absolute diagonal values. Thus $`B(w_j,w_j)\to0`$ as well. The Taylor remainder times $`r_j`$ tends to zero. This contradicts the supposed failure and again gives zero flux for the pair.

The endpoint proof needs a common quadratic functional and the specified norm. It is not a prohibition on general causal dynamics. Stronger memory norms, nonlocal gravitational initial data, a singular resting state or a failure of the positive-energy hypotheses can change the conclusion. It also does not imply that gravitational signals travel faster than light. The Einstein constraints relate data **on the initial slice**.

The [offline checks](check_tail.py) verify the flux factors, a sharp exterior, the annulus weight identity, the radial wave cancellation and the finite signed-average identity. The positive mass theorem and the limiting arguments are mathematical inputs and proofs.
