# Can a different law hide from every small perturbation?

**Yes, even if it permits additional solutions.** In the [action classification](dynamics_test.md), a quadratic change generally adds a scalar wave. A cubic change in the very same quantity can leave **every order** of perturbation theory unchanged. There is a stronger local result for actual solutions, with no power series assumption.

This helps distinguish three tests of a proposed derivation of gravity.

| Test required on all original Einstein–detector solutions | Remaining freedom in the stated class |
|---|---|
| They still solve the equations | At least quadratic in the trace residual |
| Exactly the same linear disturbances | At least cubic in the trace residual |
| No additional local analytic solutions, with analytic actions | None |

We factor out overall nonzero normalization and closed terms as in [the classification](dynamics_test.md#1-precise-classification). Use the smooth, four-dimensional class there, restricted to the normalized actions
```math
 P=L_0+E^2 A,\qquad E=R-4\Lambda-\kappa\sigma T,\qquad T=\mathrm{tr}_g Q .
```
Here $A=A(R,g,q,dq)$ is any allowed smooth scalar. “Perturbation” means a change of a solution of the fixed source-free coupled system. Adding independent stress, changing the matter content or probing a different background need not respect this conclusion.

The table uses the full class in [section 1](dynamics_test.md#1-precise-classification) of the action theorem, including its assumptions on analytic original solutions and the allowed dependence on the Ricci scalar.

## 1. An exact linear test

At an original solution put $`A_0=A|_{E=0}`$. For a perturbation $`v=(\delta g,\delta q)`$ write $E'[v]$ for the first variation and set
```math
 \psi=2A_0 E'[v].
```
Then $v$ solves the competing linearized equations **if and only if**
```math
 v+(\psi g,0)\quad\text{solves the original linearized equations}.
```
This follows without transforming any independent matter variables. Suppress the common action normalization. On arbitrary histories, the original action variation along $`(\psi g,0)`$ equals $`\int\psi E\,dV_g`$ by its metric trace. Differentiate in an arbitrary compactly supported direction $w$ on an original solution. The result is
```math
 S_0''[(\psi g,0),w]=\int \psi E'[w]\,dV_g.
```
The first variation vanishes there and $E=0$, so there are no terms from variations of the conformal direction or volume. The formula is local, using cutoffs outside the support of $w$ if needed. The added term in the action Hessian on $(v,w)$ is exactly $`\int 2A_0 E'[v] E'[w]\,dV_g`$. This proves the equivalence including the detector equation.

The original linearized equations give $E'=0$. The conformal variation satisfies $`E'[(-\psi g,0)]=4\Lambda\psi+3\Box_g\psi`$ by the scalar curvature transformation and $`T'=\psi T`$. Thus on any open patch with $`A_0\ne0`$ the additional perturbations are **exactly** an independent scalar obeying
```math
 \left(3\Box_g+4\Lambda-\frac1{2A_0}\right)\psi=0,
 \qquad v_{\rm extra}=(-\psi g,0).
```
Nonzero smooth local waves exist by the [local Cauchy theorem of Bär, Ginoux and Pfäffle, Proposition 3.2.5](https://arxiv.org/pdf/0806.1036#page=85). They are not coordinate changes since they vary the initially identically zero scalar $E$. Their sign of mass squared need not be positive. We make no assertion about extending the wave through a zero of $`A_0`$.

The original test solutions realize all values of $g,q,dq$ at an event by [the initial-data proof](dynamics_test.md#2-why-the-required-initial-data-exist). Therefore equality of local linearized solution spaces on all such backgrounds is equivalent to $A$ vanishing everywhere on $E=0$. Smooth division in $R$ writes the correction as $E^3 D$ with smooth $D$.

## 2. No difference at any formal order

Suppose the action correction is $H=E^3 D$. Its metric trace correction is
```math
 R H_R+3\Box_g H_R+g^{ij}H_{g^{ij}}-2H .
```
The derivatives in $g^{ij}$ here keep $R$ fixed. Both $`H_R`$ and $`H_{g^{ij}}`$ have a factor $E^2$. In a formal expansion of solutions around an original history, if $E$ first appears at order $`m\ge1`$, every spacetime derivative of $E$ starts at order at least $m$. Thus the trace equation is $`-E+O(\epsilon^{2m})=0`$ in the expansion parameter $`\epsilon`$, impossible. So $E$ is zero to all orders. Every extra variational term then vanishes to all orders too, including those in the setting equation. Conversely every original formal solution passes the new test.

## 3. An exclusion region for smooth solutions

Fix an original smooth solution on a neighborhood of a closed coordinate ball $B$ in spacetime. Consider competitors with fixed smooth $D$, and smooth solutions close to that original in $C^4$ for the metric and $C^3$ for the detector on $B$. Use Euclidean coordinate norms for these estimates. For any smaller concentric closed ball $B'$ strictly inside, **all sufficiently close solutions of the competing law solve the original equations on $B'$ exactly**.

Indeed set $`H_R=E^2 U`$ for smooth $U$. All coefficients and the derivatives of $U$ through order two are uniformly bounded near the chosen history. In the trace equation,
```math
 \Box(E^2 U)=2U\,g^{-1}(dE,dE)+2EU\Box E
             +4E\,g^{-1}(dE,dU)+E^2\Box U .
```
The norms of $E,dE$ and its second derivatives are uniformly small since the reference has $E=0$. All terms except the first on the right, including the algebraic corrections to the trace, can therefore be absorbed against $`|E|`$. For a uniform constant $C>0$ this leaves
```math
 |E|\le C |dE|^2 .
```
Here the right side uses the positive coordinate norm, bounding the absolute Lorentzian contraction without assuming its sign.

If $`E\ne0`$ somewhere in $B'$, follow the ascending unit Euclidean gradient of $`|E|`$ from there. It is smooth and nonzero along the trajectory by the estimate. The trajectory continues until it reaches the boundary of $B$, since the value stays away from zero and increases. Per unit length, $`\sqrt{|E|}`$ increases at least $`1/(2\sqrt C)`$. Hence
```math
 \sup_B|E|\ge \frac{\mathrm{dist}(B',\partial B)^2}{4C}.
```
Sufficient closeness contradicts this. Thus $E=0$ on the interior of $B'$, and the original equations hold there and through its boundary by continuity.

In particular the analytic action $`P=L_0+\lambda E^3`$ with $`\lambda\ne0`$ has extra local analytic solutions by [the converse theorem](dynamics_test.md#8-what-if-we-insist-on-exactly-the-same-solutions). They cannot approach an original solution in the stated norms on a fixed ball while still differing from the original law inside a fixed smaller ball. Uniformly small metric values alone do not give this control.

Run **python3 -I -B metric/check_branch.py** for [rational checks](check_branch.py) and [results](branch_results.txt). The analytic and smooth arguments establish the general assertions.
