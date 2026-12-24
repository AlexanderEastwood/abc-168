# How many signs can one gravitational snapshot miss?

**For every finite $N$ we can hide $N$ independently chosen signs from the entire initial spacetime curvature.** All $2^N$ preparations have the same initial geometry, the same total stress, the same settings and the same spatial gauge connection. Its spatial holonomy is the full $`S(U(2)\times U(3))`$. The signs are measurable locally by a gauge invariant. The first change in the gravitational scalar curvature reads them too.

The exterior mass, exterior radius, proper size of each experiment and lower bounds on both local signals can all be fixed independently of $N$. The price is a growing interior proper volume and spheres approaching zero mean curvature. Each individual slice is smooth, complete and contains no closed minimal surface. There is no claim about event horizons, formation from dilute matter, or access from infinity.

This is a classical initial data construction for the [specified Einstein action](beam.md#1-the-coupled-model) and [settings](../geometry/README.md), including any fixed coefficient of the [optional phase](../geometry/local.md). It assumes gravity. It neither counts quantum states nor tests an entropy bound. Large proper interiors at fixed exterior mass have precedents in [Hsu and Reeb, examples 1 and 2](https://arxiv.org/pdf/0706.3239#page=2). See also [Guven and Ó Murchadha on spherical constraints](https://arxiv.org/abs/gr-qc/9411009). The question here is whether the constrained detector fits such an interior and leaves a calculable gravitational signal.

## 1. Paying for the interior

Fix a large $L$ and choose $`0<\epsilon\le 1/2`$. On $`\mathbb R^3`$ set

```math
h=\frac{dr^2}{1-2m(r)/r}+r^2 d\Omega^2,\qquad K=0.
```

The scalar curvature is $4m'/r^2$, as follows by differentiating the radius in proper distance. The constraints require normal energy density $`\mathcal E=2m'/(\kappa r^2)`$ and zero momentum. Vanishing extrinsic curvature places no requirement of time symmetry on the detector.

Take $`m=(1-\epsilon^2)m_0+\epsilon^2 m_1`$. Here are smooth profiles with a common final mass $M$.

* Write $`2m_0'=u(r/L)^2`$ and start at zero. Choose $u$ zero through $1/4$, rising smoothly to one by $1/2$, remaining one until 3 and falling to zero by 4. Add a nonnegative bump in $(3/4,5/4)$ tuned so that $`\int_0^2 u^2=2`$. The accumulated deficit from the initial rise decreases to zero during the bump and never goes negative. Thus $`m_0\le r/2`$, with equality throughout $[2L,3L]$, and $`3L/2\lt M=m_0(\infty)<2L`$.
* Start $`m_1`$ at zero and raise it to $M$ using a squared smooth bump for its derivative supported in $(5L,6L)$. Then $`2m_1\lt r`$ for $r>0$. The two derivative supports are disjoint and $`\sqrt{\mathcal E}`$ is smooth.

Hence $`2m\lt r`$ everywhere away from the regular center. The end beyond $6L$ is the same Schwarzschild slice for all choices. Coordinate spheres have outward mean curvature $`2\sqrt{1-2m/r}/r>0`$. At a radial maximum of a closed minimal surface the surface Laplacian of $r$ would be strictly positive, impossible. With $K=0$ the two null expansions have opposite signs wherever nonzero.

On the central interval $[2L,3L]$ the proper length, volume, density and integrated proper energy are respectively

```math
L/\epsilon,\qquad 4\pi\,19L^3/(3\epsilon),\qquad
\frac{1-\epsilon^2}{\kappa r^2},\qquad
\frac{4\pi(1-\epsilon^2)L}{\kappa\epsilon}.
```

Proper energy and ADM mass are different quantities. Fit $N+1$ disjoint balls of a small fixed proper radius $aL$ along a radial line by reducing $`\epsilon`$. In proper distance $s$ the radius satisfies $`dr/ds=\epsilon`$. After scaling lengths by $L$, the local metrics have uniformly regular charts even as $`\epsilon`$ tends to zero. In particular one can choose the same small normal coordinate radius in all balls.

## 2. Filling the exact energy and momentum

Write $T$ for the future unit normal, $V=dq(T)$, $`X_i=dq(e_i)`$ in an orthonormal spatial frame and $`F_{\mu\nu}=B(X_\mu,X_\nu)`$ with $`X_T=V`$. Define

```math
L_i z=B(z,X_i),\qquad G=\sigma I+\gamma\sum_i L_i^*L_i,\qquad
U=\frac{\sigma}{2}\sum_i|X_i|^2+\frac{\gamma}{2}\sum_{i\lt j}|F_{ij}|^2.
```

The total stress has normal components $`U+\langle V,GV\rangle/2`$ and $`\langle V,G X_i\rangle`$. The composite action has no separate gauge initial constraint. Outside the balls take $q$ at rest and $`V=\sqrt{2\mathcal E/\sigma}\,Z`$, where

```math
Z=\mathrm{diag}(3,3,-2,-2,-2)/\sqrt{30},\qquad
J=(E_{55}-E_{33})/\sqrt2 .
```

These are orthonormal setting tangents. In each ball with spatial normal coordinates $x$, set $`\zeta=(x/L)\chi(x/L)`$ with $`\chi=1`$ near the center and zero in an outer collar. Use $`q=\Phi(\zeta)`$ for one of the small immersions through rest below. Choose its parameters sufficiently small with the cutoff fixed. Then $`|X_i|\le C\eta/L`$ and $`U<\mathcal E/2`$ uniformly, since $`\mathcal E\ge 1/(12\kappa L^2)`$ there. We take $`0<\beta\le\eta`$ and may further reduce $`\beta`$.

Parallel transport a seed from rest along short radial target geodesics. Project it orthogonally in $G$ off the **whole three-plane** $`D\Phi_\zeta(\mathbb R^3)`$, even where the cutoff makes $dq$ lose rank. The projected vector stays nonzero by continuity, taking the parameter ball small and $L$ large. Normalize in $G$ and multiply by $`\sqrt{2(\mathcal E-U)}`$. This smooth $V$ solves both constraints identically. For seeds $`\pm J`$ rotate the unit seed in the resting collar from $`\pm J`$ to $Z$ using $`\cos\theta\,Z\pm\sin\theta\,J`$ with a smooth plateau at each end. In the collar $`X_i=0`$ and only the length matters.

Thus changing a sign reverses $V$ on the active patch. Spatial stresses are even there and total momentum vanishes. In the resting collar stress is independent of direction. For each fixed configuration of balls, the whole spacetime Riemann tensor on the slice follows from common $h,K$ and common Ricci via Gauss and Codazzi and contraction. The detector velocities and electric fields need not coincide. Uniformly $`|V|=O(L^{-1})`$ and the settings stay in a compact neighborhood. Large fixed $L$ ensures the [strict observer condition](characteristics.md#2-a-sufficient-condition-for-causal-evolution), giving local evolution for each finite preparation.

## 3. A common spatial holonomy experiment

Put $`S_{ij}=E_{ij}+E_{ji}`$ and $`J_{ij}=E_{ij}-E_{ji}`$. In the first ball use seed $Z$ and the setting represented by the unitary frame

```math
g=\exp\left(\eta\sum_i\zeta_i A_i\right),\qquad
(A_1,A_2,A_3)=(i S_{13},\,J_{14}+i S_{25}+J_{13},\,i S_{15}).
```

The internal metric is constant. At the center the three spatial curvatures are $`-(\eta/L)^2[A_i,A_j]`$. The three brackets in order $12,13,23$ are

```math
i S_{34}-2i(E_{11}-E_{33}),\qquad -J_{35},\qquad
J_{12}-i S_{35}-i S_{45}.
```

They generate all twelve Lie algebra directions by the rank certificate below. Infinitesimal loops put these curvatures in the holonomy algebra, so connectedness gives the entire block group.

## 4. Each sign has two local readouts

In each remaining ball choose the seed $`\pm J`$ and use the target Riemannian exponential

```math
\Phi(\zeta)=\mathrm{Exp}_{\rm rest}\left[
\eta(\zeta_1 S_{34}+\zeta_2 S_{13}+\zeta_3 S_{14})+\tfrac12\beta\zeta_2^2 J\right].
```

At its center write $`\ell=\eta/L`$, $`b=\beta/L^2`$. Then $`X_i=\ell(S_{34},S_{13},S_{14})_i`$, $`D_2 X_2=bJ`$ is the only nonzero spatial second derivative and $V=wJ$ with

```math
w=\pm\sqrt{\frac{2(\mathcal E-3\sigma\ell^2-\gamma\ell^4)}{\sigma+\gamma\ell^2}}.
```

On these Hermitian tangents curvature is minus the block projection of the commutator. Up to antisymmetry only $`F_{T1}=w\ell J_{34}/\sqrt2`$ and $`F_{23}=-\ell^2 J_{34}`$ survive. In the indicated oriented frame,

```math
\mathrm{tr}(F\wedge F)=2\sqrt2\, w\ell^3\,\mathrm{vol}_4,\qquad
\partial_T R=-4\kappa\sigma w b .
```

The first formula escapes the [older trace restriction](../joint/README.md#4-a-field-configuration-the-detector-cannot-generate). The second is for the **spacetime** scalar curvature. Here is its derivation.

Use a Gaussian frame at the center. For the basic connection $`\nabla B`$ vanishes on triples of Hermitian tangents there. Indeed the target isometry $`g\mapsto(g^\dagger)^{-1}`$ fixes rest, preserves the block connection by acting on the Maurer–Cartan form by negative adjoint, fixes the gauge fiber and reverses all three inputs. For the extra phase, $df=0$ at rest and the phase coordinate differential $dr$ vanishes on $`J,X_i`$, so its differentiated two-form contributes zero on those triples too.

The transported seed has zero first derivative here. The three $`X_j`$ are mutually $G$-orthogonal and $G$-orthogonal to $J$. Also $`\langle J,(\nabla_i G) X_j\rangle=0`$ since only $`L_2`$ can acquire a derivative from the bend, and $`B(J,X_2)=B(J,J)=0`$. Differentiating the projection, using $`\langle X_2,G X_2\rangle=2\ell^2\langle J,GJ\rangle`$, gives

```math
D_iV=w_i J-\delta_{i2}\frac{wb}{2\ell^2}X_2,\qquad
\sum_i\langle X_i,D_iV\rangle=-wb
```

for some $`w_i`$. Write $`W=D_TV`$, $`E_i=F_{Ti}`$, $`L_T z=B(z,V)`$, $`P=\sum_i L_i^*L_i`$ and $`\rho=\gamma/\sigma`$. The setting equation from the action is

```math
-W+bJ+\rho\left[L_T^*\sum_i D_iE_i+
\sum_i L_i^*\left(-D_T E_i+\sum_j D_jF_{ji}\right)\right]=0.
```

Here $`D_T E_i=L_i W`$ since $`B(V,D_iV)=0`$, $`\sum_j D_jF_{ji}=bL_iJ`$ and $`\sum_iD_i E_i=w_1 L_1J`$. Consequently

```math
(I+\rho P)(W-bJ)=\rho w_1 L_T^* L_1J .
```

The operator $P$ preserves diagonal Hermitian tangents. Only $`L_1`$ acts nontrivially on them and its adjoint on $`J_{34}`$ is diagonal. The right side is orthogonal to them because $`L_T`$ kills them. Thus $`\langle J,W\rangle=b`$. Differentiating $`R=\kappa\sigma(\sum_i|X_i|^2-|V|^2)`$ now gives the displayed derivative.

Since $`|w|`$ is comparable to $1/L$, the two magnitudes are bounded below by positive constants times $L^{-4}$ and $L^{-3}$ respectively, uniformly in $N$. This comparison uses marked centers and fixed orientation and time direction. A local observer sampling the change can distinguish the preparations. An exterior observer has identical data throughout the domain of dependence of the common exterior. Neither conclusion establishes a gravitational information capacity or a derivation of Einstein dynamics.

## 5. Reproduction

Run `python3 -I -B metric/check_interior.py` from the repository root. The [script](check_interior.py) checks integer commutators and rank modulo 101, both stress contributions at a center, energy and neck examples, all momentum derivatives and three rational solves of the 36-component acceleration equation. The [output](interior_results.txt) accompanies the analytic construction. The finite tests check the algebra and examples. Smooth gluing, arbitrary packing and local existence use the arguments above.
