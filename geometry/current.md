# The detector can match the field and its slope. Does it obey the force law?

**The wave equation for the detector does not force the source-free Yang–Mills equation.** In fact, keeping the same curvature at an event, we can choose *any* effective current there. This holds for both versions of the 36-setting comparison. Conversely the model can fit the field and all its first covariant derivatives at any finite set of simultaneous sample points, including data that pass the vacuum test.

A practical distinction emerges in a restricted, exactly solvable example. Two isolated pulses each follow the vacuum equation. When they cross, the detector and a freely propagating field predict different answers. This is a proposed test within a simulator. It assumes a specified detector action, flat spacetime and negligible probe backreaction.

The [propagation test](propagation.md) goes further. It gives vacuum solutions that no regular wave-map realization can reproduce on a neighborhood, even when the entire initial gauge data can be matched.

## 1. What is being tested?

Let $q$ be the setting map into the [space of internal metrics and splittings](README.md). Use its positive target metric and ordinary wave-map dynamics. Let $`\alpha`$ be a fixed smooth connection on the setting space, $B$ its curvature, and $`A=q^*\alpha`$ the observed connection in a local frame. The [phase term](local.md) is allowed. Denote the four tangent vectors by $`X_\mu=\partial_\mu q`$ and their covariant derivatives by $`S_{\rho\mu}=\nabla_\rho X_\mu`$ using the target Levi-Civita connection. With signature $(-+++)$ they satisfy

```math
S_{\rho\mu}=S_{\mu\rho},\qquad -S_{00}+S_{11}+S_{22}+S_{33}=0.
```

At a given event the tangents and **all** such second derivatives are free. In normal target coordinates, choose the position, spatial gradient and spatial Hessian of the initial profile and the value and gradient of its initial velocity. The wave equation fixes exactly the remaining second derivative. For the analytic metric of this model these data extend to a local analytic solution by Cauchy–Kowalevski. For context on wave-map initial value problems see [Klainerman and Selberg](https://arxiv.org/abs/math/0101118).

The measured curvature, its first covariant derivative and the residual of the vacuum equation are

```math
F_{\mu\nu}=B(X_\mu,X_\nu),\qquad
G_{\rho,\mu\nu}=D_\rho F_{\mu\nu},\qquad
J_\nu=D^\mu F_{\mu\nu}.
```

Here $D$ differentiates with the measured connection. A nonzero $J$ means a source would be required by this equation. It does not identify a physical charged particle. The chain rule gives

```math
G_{\rho,\mu\nu}
=(\nabla^\alpha_{X_\rho}B)(X_\mu,X_\nu)
+B(S_{\rho\mu},X_\nu)+B(X_\mu,S_{\rho\nu}).
```

The first term includes the target metric connection on the two input slots and the adjoint connection on the output. With $q,X$ fixed it only shifts the origin of the allowed derivatives.

## 2. A general obstruction independent of dimension counts

Suppose one demands the vacuum equation for **every** local wave-map solution. At any target point take just $`X_1=v`$ nonzero and set $`S_{10}=S_{01}=w`$, all other second derivatives zero. The wave equation allows this choice. The field vanishes at the event, yet the formula above gives

```math
J_0=B(v,w).
```

Because $v,w$ are arbitrary, the only fixed comparison that always passes this demand has $B=0$. Conversely a flat comparison always gives zero field locally. The same argument uses only the freedom of these particular initial derivatives. It applies to many other setting spaces with regular unconstrained wave data.

This rules out automatic vacuum dynamics from an unconstrained wave map and a single pullback law. It leaves open special solutions, constrained initial conditions, source terms, backreaction and other field equations.

## 3. Stronger result for the two five-level laws

**Theorem.** At a point of four-dimensional Minkowski space, prescribe arbitrary paired block curvature $F$ and any $G$ with the antisymmetry and cyclic identity

```math
G_{\rho,\mu\nu}=-G_{\rho,\nu\mu},\qquad
G_{\rho,\mu\nu}+G_{\mu,\nu\rho}+G_{\nu,\rho\mu}=0 .
```

There is a local analytic solution of the setting wave equation realizing these tensors. This is true for each fixed phase coefficient $c$, including zero. It is a statement about values in a chosen frame. It gives no bound on the required derivatives or the lifetime of the solution.

**Step 1.** Start at the symmetric setting $h=I$, $`P=P_0`$. The phase correction to $B$ is zero here since $df=0$ for the normalized trace of a scalar two-by-two matrix. Its derivative need not vanish. The original [regular preimage of zero](check_geometry.py) thus works for all $c$. The four setting tangents $`X_*`$ give $F=0$ and derivative rank 72 for the map $`X\mapsto F`$. These tangents are nonzero.

**Step 2.** Keeping these tangents fixed, vary the symmetric trace-free $S$. Each of 36 setting coordinates has nine independent coefficients. The part of $G$ linear in $S$ is the derivative of the same quadratic curvature map in each of four directions, with the Hessian symmetry and wave trace imposed. The [certificate](check_current.py) constructs all 324 columns. Each satisfies the cyclic identity. There are $`4\cdot6\cdot12=288`$ entries and $`4\cdot12=48`$ independent cyclic equations, one for each three-element index set and Lie component. The code verifies **rank 240**, the entire allowed space, by exact elimination modulo 101 and 1009. It also verifies rank 48 for the contraction to $J$. The nonzero minors certify the real ranks.

**Step 3.** A full-rank minor remains nonzero near $`X_*`$. Take a neighborhood on which the Hessian map still has rank 240. By the submersion theorem the curvature values from this neighborhood cover a ball about zero. For a desired $F$, realize $t^2F$ there with $t>0$ sufficiently small, then divide all four tangents by $t$. The curvature scales quadratically. The Hessian map scales linearly and retains its rank. The shift involving $`\nabla^\alpha B`$ obeys the cyclic identity by the Bianchi identity on setting space, so it can be compensated when solving for any prescribed $G$. Section 1 supplies the solution.

In particular there are 240 free first derivatives for the field at fixed curvature. The vacuum equation removes 48, leaving 192. On the full-rank set of first derivatives of the settings, imposing $J=0$ at one event costs 48 independent linear conditions on the 324 second derivatives. The full-rank set is open and dense at this resting value, since a nonzero polynomial minor cannot vanish on an open set.

### A finite set of measurements

Choose finitely many distinct spatial points at the same time. The construction works independently at all of them within a single solution on a short time slab of a flat spatial three-torus. For clarity one can use the global parametrization $`g=\exp Z`$ with $Z$ in the 36-dimensional complement of the block frame algebra. This formula is defined for every $Z$, though only a neighborhood of zero is needed as a coordinate chart. Give $Z$ value zero at every sample and use the preceding prescription for its derivatives, converting covariant to coordinate Hessians by subtracting the target Christoffel terms.

To interpolate these data analytically in $`2\pi`$-periodic coordinates, for each point $p$ multiply a local polynomial in the three $`\sin(x_i-p_i)`$ by

```math
W_p(x)=\prod_{b\ne p}\left(\sum_{i=1}^3 [1-\cos(x_i-b_i)]\right)^2 .
```

It vanishes through order three at the other samples and is nonzero at $p$. Choose the polynomial to be the Taylor expansion of the desired local initial data divided by $`W_p`$, in these local sine coordinates, through order two for position and order one for velocity. Sum over $p$. Exponentiating gives analytic setting data on a compact spatial manifold, of finite energy. Local analytic solutions in target charts patch by uniqueness, and compactness gives a common short time interval. Different samples need not share the same values of $F,G$.

One can even keep the exact same samples while reducing the [total setting energy](energy.md) arbitrarily by concentrating the initial data. A fixed-volume average obeys a different bound. Finitely many successful checks on a time slice need not identify the law that controls the next slice. This is compatible with the [restriction on higher derivatives](README.md#5-a-restriction-that-survives-over-a-region).

## 4. Two pulses that agree separately and disagree when combined

Restrict to the [diagonal metric family](signal.md) and use phase coefficient one. Write $`T=i\,\mathrm{diag}(3,3,-2,-2,-2)`$ and $`f(s)=-2\cosh(s)/3`$. The comparison in this frame gives

```math
A=T f(s)\,dr,\qquad F=T\,df\wedge dr .
```

This is a pair of scalar potentials for a simple two-form, a familiar construction in [Gralla and Jacobson, section 3.2.6](https://arxiv.org/pdf/1401.6159#page=6). Its trace square vanishes. The setting equations in this family reduce to $`\Box r=\Box s=0`$. Indeed the diagonal Hermitian form $g^{-1}dg$ commutes with each of its components, and the first variation in any target direction vanishes when its divergence is zero. This checks the full wave equation, including variations away from the family.

**One beam.** Use $u=t-z$ and choose $s=s(u)$, $r=x p(u)+y q(u)$. Both solve the scalar wave equation. The observed field is

```math
F=T\,\frac{d f(s(u))}{du}\,du\wedge[p(u)\,dx+q(u)\,dy].
```

This is an exact vacuum solution. The Lie brackets vanish and $du$ is null and orthogonal to both transverse directions. Where the scalar coefficient is nonzero we can specify both transverse profiles freely. The example concerns a commuting one-generator sector of the internal connection. No identification with the physical photon is assumed.

**Two beams.** Now set $v=t+z$ and superpose *the underlying setting waves*,

```math
s=\log 2+S(u)+S(v),\qquad r=x p(u)+y p(v).
```

Use a smooth compactly supported $S$ with $S(w)=w$ near zero and a smooth compactly supported $p$ equal to $-2$ near zero. The detector equations hold exactly. At early and late times the supports of the two pulses are disjoint, so each pulse agrees with its free vacuum counterpart. The profiles are plane-wave idealizations. No finite transverse energy claim is made.

At the central crossing $u=v=0$ one has $`f'(\log 2)=-1/2`$ and $`f''(\log 2)=-5/6`$. The incoming vacuum pulses, propagated independently, would add to $`T(du\wedge dx+dv\wedge dy)`$ there. The actual combined setting gives $`2T\,dt\wedge(dx+dy)`$ instead.

| At the center, in the stated units | Free vacuum sum | Detector solution |
|---|---:|---:|
| Coefficients of $`F_{tx},F_{ty}`$ along $T$ | 1, 1 | 2, 2 |
| $`\mathrm{tr}(F\wedge F)`$ in $`dt\wedge dx\wedge dy\wedge dz`$ | 120 | 0 |
| Coefficients of $`J_x,J_y`$ along $T$ | 0, 0 | $-20/3,-20/3$ |

For the trace test use $`\mathrm{tr}(T^2)=-30`$. The free sum has scalar wedge square $-4$ in these coordinates. Every simple two-form has square zero. For the current test, near the center $`F_{tx}=F_{ty}=-4T f'(\log 2+2t)`$, giving the displayed signs after raising the time derivative. The nonzero current belongs to the effective internal field. It signals failure of the source-free comparison.

One could test this distinction by reconstructing the signed phase around small loops in several planes before and during overlap. The trace test is independent of the choice of internal frame. Parallel transport remains unitary throughout. This collision example distinguishes two specified laws in the diagonal sector. It does not preclude a different setting solution outside this sector from reproducing the free sum.

## Gravity test

The [metric reconstruction study](../metric/reconstruction.md) keeps all these local field and first derivative data fixed and changes the third derivatives of the detector settings. This tests whether the internal field can supply a metric that automatically satisfies the Einstein equation.

## Reproduction

Run **python3 geometry/check_current.py**. The [output](current_results.txt) covers the wave Hessian basis, cyclic and contraction tests, two exact rank computations and the central crossing. The scaling, interpolation and dynamical arguments above establish the results beyond the checked inputs.
