# What can gravity reconstruct in the Hopf sphere?

**Spacetime curvature can determine the detector's internal distance measurements.** In the [Hopf sector](winding.md) the detector is a map $q$ into a round four-sphere. Its pullback $`Q=q^*g_{S^4}`$ is the Gram matrix of the four derivatives of its setting. At full rank it measures lengths and angles in a second, positive geometry on spacetime. Even when the rank drops, it records the local shape of the variation.

For a known spacetime metric and its Ricci tensor in the supplied Einstein model, the following are pointwise results. The energy $e$ below is dimensionless and measured by a specified unit timelike observer. Assume the strict regime specified below for comparisons beyond the first row.

| Available data | Guarantee for $Q$ |
|---|---|
| Gravity alone, $`e\le1`$ | Unique, at every rank |
| Gravity alone, strict regime | At most two possibilities |
| Gravity plus magnitude of either topological density, strict regime and $`e\le2`$ | Unique |
| Gravity plus one gauge intensity difference, strict regime | Unique |

**Both energy thresholds are sharp.** The two possible geometries can give the same entire spacetime curvature tensor across a closed spatial slice. Even the first derivative can agree. At full rank on a connected region, recovering $Q$ recovers the setting up to a single rigid motion of the target sphere. We give an extension across some rank changes in [section 6](#6-from-distances-to-the-setting).

We assume positive $`\kappa,\sigma,\gamma`$, signature $(-+++)$, zero cosmological constant and no other matter. The [consistent truncation](winding.md#1-the-consistent-four-dimensional-space-of-settings) is essential. The claims about reconstructing a setting are restricted to this sphere inside the larger model. For related reconstruction questions see [Krongos and Torre, §3](https://arxiv.org/pdf/1503.06311#page=9). Related forward problems include [Gibbons on the Skyrme strain tensor](https://arxiv.org/pdf/hep-th/0302149) and [Kantowski–Sachs cosmology with a constant Skyrme profile](https://arxiv.org/abs/1412.2249). Here the target is $S^4$ and we allow a moving profile.

## 1. Exact algebraic inverse

Use the dimensionless mixed tensors

```math
\ell^2=\gamma/\sigma,\qquad M=\ell^2 g^{-1}Q,\qquad
S=\frac{\gamma}{\kappa\sigma^2}\mathrm{Ric}^{\sharp}.
```

The kinetic term contributes $M$ to the normalized mixed Ricci tensor. The two gauge blocks together have the identity Gram form on target bivectors. Contracting it gives $tM-M^2$ with $`t=\mathrm{tr}M`$. The gauge stress is trace-free, so subtract a quarter of this term's trace. Thus

```math
S=(1+t)M-M^2-\tfrac14(t^2-\mathrm{tr}M^2)I,\qquad
t=\mathrm{tr}M=\mathrm{tr}S.
```

First take $Q>0$. The mixed tensor is similar to a real symmetric matrix under a positive square root of $Q$. A Lorentz-orthonormal eigenframe gives $m=(-a,b,c,d)$ with $a>0$ and $`0\lt b\le c\le d`$. Assume $`a<1`$, the strict regime here. In general this means there exists a unit timelike $T$ with $`\ell^2 Q(T,T)<1`$, sufficient for the [evolution test](crossing.md) by the Hopf curvature norm. The time eigenvector minimizes $Q(T,T)$ on unit timelike observers. Write $`s_i`$ for the corresponding eigenvalues of $S$. For complementary indices $k,l$,

```math
s_i-s_j=(m_i-m_j)(1+m_k+m_l).
```

Every factor on the right after the difference is positive. Thus $S$ determines the eigenspaces including the timelike line, and any repeated spatial eigenspace has a scalar $M$ restriction.

Put $k=1+t>0$, $`r_i=k/2-m_i`$, $`D_i=2r_i`$. Then $`r_0,r_1,r_2>0`$ and $`s_i-s_j=r_j^2-r_i^2`$. For $`c_i=s_3-s_i`$ and $`x=r_3`$ the entire inversion is

```math
F(x)=x+\sum_{i<3}\sqrt{x^2+c_i}=t+2,\qquad
m_3=k/2-x,\quad m_i=k/2-\sqrt{x^2+c_i}\quad(i<3).
```

The original equation follows because differences and trace have been recovered. The exact admissibility tests are

```math
k/2<\sqrt{x^2+c_0}\lt k/2+1,\qquad \sqrt{x^2+c_1}\lt k/2 .
```

Strict convexity from $`c_0>0`$ gives at most two roots. If $`c_2=0`$, equality of the upper spatial eigenvalues forces $x>0$ and the solution is unique. Both statements apply in particular to isotropic FLRW data. For $`c_2>0`$ the left root, when there are two, has $`x<0`$ and greater $`|x|`$. It gives larger $a,d$ and smaller $b,c$.

### Fold and a sharp energy criterion

On the trace-fixed diagonal subspace the differential is $`P\mathrm{diag}(D_i)`$ where $P$ subtracts the mean. Since $`D_0,D_1,D_2>0`$ the restricted quadratic form is positive definite just when

```math
J=D_3+\left(\sum_{i<3}1/D_i\right)^{-1}>0.
```

Indeed fix $`v_3`$ and minimize the first three weighted squares subject to $`\sum v_i=0`$. Also $`F'(x)=J\sum_{i<3}1/D_i`$. Thus each regular branch separately has only one possible inverse, and $J=0$ is the fold. Because the mapping is quadratic, differences equal the differential at the midpoint applied to the displacement. Every interior singular midpoint with simple largest eigenvalue therefore produces arbitrarily close indistinguishable pairs by small opposite steps along the kernel. For equal smaller eigenvalues the kernel steps preserve their equality.

An energy test uses the Einstein tensor $`\mathcal G`$ and the time eigenobserver $T$,

```math
e=\frac{2\gamma}{\kappa\sigma^2}\mathcal G(T,T)
=a+b+c+d+a(b+c+d)+bc+bd+cd .
```

If $`e\le1`$ every full-rank candidate is strict and the full-rank inverse is unique. Indeed $`x<0`$ implies $d>1-a+b+c$ and hence $e>1$. The strict observer assumption also follows from such an energy bound in any specified unit timelike frame, since $`2\gamma\rho/\sigma^2`$ bounds $`\ell^2Q(T,T)`$ from above by positivity of spatial and gauge energies.

The threshold is sharp. Fix $a=1-r$ for $r>0$ small. At $b=c=0$ the singular equation is

```math
(d-r)[1/(d+2-r)+2/(d+r)]=1,\qquad
d=r+\tfrac12(\sqrt{1+8r}-1)\sim3r.
```

The left side is strictly increasing in $d>r$ with nonzero derivative. First perturb $b=c$ to small positive values retaining a singular midpoint by continuity, then take small opposite kernel displacements. Full-rank strict pairs result with $`e\to1^+`$. The slice construction below realizes these pairs as well.

### Rank loss and the low energy inverse

In a frame with metric $`\eta=\mathrm{diag}(-1,1,1,1)`$ put $`P=\ell^2 Q\ge0`$. Then $`M=\eta P`$ has the same spectrum as $`P^{1/2}\eta P^{1/2}`$, with nonzero eigenspaces semisimple and a possible zero Jordan chain of length at most two. Indeed multiplying the two factors in reverse gives that symmetric matrix, which intertwines the products and can reduce any chain at zero by at most one. The trace norm of the symmetric matrix is bounded above by $`\mathrm{tr}P`$ by expanding into four signed rank-one terms. Hence

```math
\sum|m_i|\le\mathrm{tr}P\le e(T).
```

Here $`e(T)=2\gamma\mathcal G(T,T)/(\kappa\sigma^2)`$. The last inequality uses positivity of the gauge energy in this observer frame. When $`e(T)\le1`$, $`k=1+t\ge0`$ and every $`k/2-m_i\ge0`$. Solve $`\sum_i\sqrt{z-s_i}=2+t`$ with $`z\ge\max s_i`$ by strict monotonicity. Then

```math
M=kI/2-(zI-S)^{1/2}.
```

For a strictly positive spectrum the square root with positive eigenvalues is unique by analytic composition of the ordinary scalar square root on each Jordan block. It works also for a null Jordan chain. Zero root requires $e(T)=1$ with $`\mathrm{tr}P=1`$, hence zero gauge energy. The unit Hopf bivector norm forces rank one. Such a zero root requires either pure timelike $a=1$ or pure spacelike $d=1$, so both are semisimple.

For arbitrary energy in the strict observer regime, order the real eigenvalues $`m_0=-a\le0\le b\le c\le d`$ by continuity from $P>0$. Then $`a<1`$ (the negative eigenvector, when present, is timelike and minimizes $`P(T,T)`$). All differences of eigenvalues satisfy the same positive-factor identity as above. Nontrivial Jordan structure is possible only at $m=0$ and is preserved, since the scalar quadratic has derivative $k>0$ there. If $`s_0=s_1`$, the corresponding $`m_0=m_1=0`$, fixing the scalar shift. The other eigenvalue signs of $k/2-M$ are prescribed except possibly the largest, which is fixed by trace. The Jordan coefficient is recovered from the known derivative. There can thus be no two branches in this case. This also covers null Jordan behavior. Otherwise all candidates are semisimple and the earlier two-root analysis works with $`0\le a<1`$, $`0\le b\le c\le d`$. A repeated maximum forces positive top root. For two distinct branches every common eigenspace has scalar restrictions and $`m_\pm=m_*\pm u(1/D_i)`$, $u>0$, as in the earlier argument.

For clarity, the displacement formula follows because the common diagonal derivative at a singular midpoint annihilates the difference. Thus the products of $`D_i`$ and the displacements are constant, and $`\sum_i 1/D_i=0`$. A nontrivial ambiguity requires $`D_3<0`$. The strict case with $`s_0=s_1`$ and the possible nilpotent case were already unique.

## 2. A rational pair

At

```math
m_*=\tfrac1{10}(-8,7,7,28),\qquad D_*=(6,3,3,-6/5)
```

the kernel displacement $v=(1,2,2,-5)$ is trace free and $`D_i v_i=6`$. The resulting $`m_\pm=m_*\pm v/10`$ give

```math
m_+=\tfrac1{10}(-7,9,9,23),\qquad m_-=\tfrac1{10}(-9,5,5,33),
```

```math
S_+=S_-=\tfrac1{100}\mathrm{diag}(-461,211,211,379),
\qquad \gamma\rho_{\rm physical}/\sigma^2=631/100.
```

The two values of $`-\det M`$ are $13041/10000$ and $297/400$. Thus the absolute four-form densities differ as well. For example the magnitude of the normalized coarse Hopf density relative to spacetime volume is $`3\sqrt{-\det M}/(8\pi^2\ell^4)`$.

## 3. Realization everywhere on one compact Cauchy slice

Take a Kantowski–Sachs metric on a time interval times $`S^1\times S^2`$ and the equivariant map

```math
g=-dt^2+L(t)^2d\theta^2+R(t)^2d\Omega_2^2,\qquad
q(t,\theta,n)=(\cos\chi(t)e^{i\theta},\sin\chi(t)n)\in S^4.
```

Use dimensionless time $`\tau=t/\ell`$ for dots and set $`x=\dot R/R`$, $`y=\dot L/L`$. On a patch with $`0<\chi<\pi/2`$,

```math
a=\dot\chi^2,\qquad b=c=\ell^2\sin^2\chi/R^2,\qquad d=\ell^2\cos^2\chi/L^2.
```

The paired data are

```math
R^2/\ell^2=50/91,\qquad L^2/\ell^2=20/91,\qquad
\sin^2\chi_+=45/91,\qquad \sin^2\chi_-=25/91,\qquad
\dot\chi_+^2=7/10,\qquad \dot\chi_-^2=9/10 .
```

For general paired branches with $b=c$, take $`R^2/L^2=-\Delta d/\Delta b>0`$ and normalize $`R^2 b+L^2d=\ell^2`$. This works since the differences have opposite signs.

In the following formulas $`\rho,p_R,p_L`$ are dimensionless physical density and pressures multiplied by $`\gamma/\sigma^2`$. Define

```math
2\rho=a+2b+d+a(2b+d)+b^2+2bd,\qquad
U=\rho+p_R=(a+b)(1+b+d),\qquad V=\rho+p_L=(a+d)(1+2b).
```

Momentum vanishes identically. Both branches satisfy the same Hamiltonian constraint

```math
\ell^2/R^2+x^2+2xy=\kappa\sigma\rho.
```

Choose any $`x\ne0`$ and solve for $y$, or use $x=y=0$ for $`\kappa\sigma=182/631`$ for the rational pair. The induced metric, extrinsic curvature and spacetime Ricci coincide throughout the compact slice. The Gauss and Codazzi identities fix the spatial and one-normal Riemann components. Ricci then fixes the two-normal ones. Hence the full spacetime Riemann tensor agrees there.

There are genuine local developments. Both satisfy strict observer regularity initially. Alternatively the homogeneous Einstein evolution and energy conservation give smooth ODEs for $`R,L,x,y,\chi,\dot\chi`$ since $`\dot\chi\ne0`$ and $`\partial_a(2\rho)=1+2b+d>0`$. The spatial conservation equations hold by symmetry. On any full-rank patch the divergence of map stress equals the map Euler–Lagrange expression paired with $dq$, so conservation implies that equation. The [Hopf reduction](winding.md) then lifts the solutions to the full five-level action.

## 4. Even the first covariant derivative of curvature can agree

Use the rational pair and the positive choices of both $`\dot\chi`$. Set

```math
C=\ell^2\sin(2\chi)\dot\chi/R^2,\qquad
C_+=\sqrt{1449}/25,\quad C_-=\sqrt{1485}/25 .
```

The two respective time derivatives are obtained by substituting the data into

```math
\dot b=C-2xb,\qquad \dot d=-(5/2)C-2yd,\qquad
\dot\rho=-2xU-yV,
```

```math
(1+2b+d)\dot a=2\dot\rho-2(1+a+b+d)\dot b-(1+a+2b)\dot d,
```

```math
\dot U=(\dot a+\dot b)(1+b+d)+(a+b)(\dot b+\dot d),\qquad
\dot V=(\dot a+\dot d)(1+2b)+2(a+d)\dot b.
```

The density derivative already matches. Equality of the pressure derivatives is exactly

```math
\begin{pmatrix}
48884/22525&-18374/22525\\
-36748/22525&-64016/67575
\end{pmatrix}
\binom{x}{y}
+C_+\binom{159/170}{-134/85}
-C_-\binom{-561/530}{486/265}=0.
```

The matrix is invertible. The solution is $`x\simeq-2.11378567176,\ y\simeq-1.87769734231`$. The constraint fixes the positive coupling

```math
\kappa\sigma=(91/50+x^2+2xy)/(631/100)\simeq2.25454664696.
```

The Einstein spatial equations then fix the same metric derivatives through third order for both lists. This gives equality of the entire $`\nabla\mathrm{Riem}`$ on the slice in addition to $`\mathrm{Riem}`$. These statements concern finite jets only. At $K=0$ the same pair gives different pressure derivatives.

### Why a common moment of geometric rest excludes a matched slope in this ansatz

For any unequal **full-rank strict** branches in this same homogeneous ansatz, $b=c$ and the shared midpoint kernel has direction $(p,1,1,-r)$ in $m$, with $`0\lt p=D_1/D_0<1`$ and $r=2+p=R^2/L^2$. Parametrize the two candidates by $`\xi=\pm e_0`$ with $`e_0>0`$ and

```math
a=a_*-p\xi,\qquad b=b_*+\xi,\qquad d=d_*-r\xi.
```

When $x=y=0$, one has $`\dot\rho=0`$, $`\dot d=-r\dot b`$, and $`\dot b\ne0`$. Along the parameter line, $`2\rho,U,V`$ have zero linear coefficients at the midpoint. Their quadratic coefficients are $`(p+1)(p-3),\ p^2-1,\ -4(1+p)`$ respectively. Correcting the line derivative of $a$ to enforce $`\dot\rho=0`$ gives, with $D=1+2b+d$,

```math
\binom{\dot U}{\dot V}
=\frac{2\xi(1+p)\dot b}{D}
\binom{2D-(3-p)b}{-(1+p)D-(3-p)d}.
```

The vector on the right is affine in $`\xi`$ with derivative $(3+p)(-1,2)$, and twice its first component plus the second equals $3-p>0$. Therefore the two vectors at $`\pm e_0`$ are linearly independent. The slopes cannot match for any choices of the signs of the two velocities. This excludes a shared open development through a simultaneous zero-expansion slice under these full-rank hypotheses.

**Rank loss gives an exception to the slope test.** In the rank-three and rank-two family of section 5, $`\dot\chi_+=0`$ and $`\chi_-=0`$ make both $C$ values zero. At $x=y=0$ choose $`\kappa\sigma=(\ell^2/R^2)/\rho>0`$. Then $`\dot b=\dot d=\dot\rho=0`$ in both, so $`\dot a=\dot U=\dot V=0`$ as well. Thus the pressure slopes match at geometric rest.

## 5. Extra gauge measurements

Two strict candidates cannot agree on

```math
\langle F_{2,\mu\nu},F_2^{\mu\nu}\rangle
=\frac{t^2-\mathrm{tr}M^2}{2\ell^4}.
```

Indeed the branch difference in $`\mathrm{tr} M^2`$ is $`4u\sum m_{*i}/D_i=-8u`$, since $`D_i=k-2m_{*i}`$ and $`\sum 1/D_i=0`$. Either block separately suffices. This is a signed difference of magnetic and electric intensities. The topological density carries different information.

### Sharp threshold with a topological-density measurement

Suppose two strict branches have equal $`v=|\det M|`$, including the possibility zero. Use midpoint $`m_*=(-a,b,c,d)`$, $A=1-a+b$, $B=1-a+c$, $`z=-D_3=d-1+a-b-c>0`$. Then $`D_2=z+2A`$, $`D_1=z+2B`$, $`D_0>D_1`$ as $a+b>0$. The fold equation gives

```math
1/z<2/(z+2B)+1/(z+2A),\qquad z^2+Az>2AB.
```

Consequently $z>A$ and $`dz-bD_1=z(z+B)-2bB>0`$. If $`a\ge c`$ then $`aD_0>cD_2`$ as well. Under opposite kernel steps, $a$ and $d$ decrease as $b$ and $c$ increase. The products $ac$ and $bd$ both strictly increase, contradicting equal $v$. Thus $`a\lt c`$. This implies $d>2-2a+2b+c$. Averaging the branch energies bounds the shared $e$ below by $a+b+c+d>2$. In particular knowing rank is deficient gives uniqueness through $e=2$. Among candidates of rank at most two uniqueness holds at all strict energies, since the plus branch has all three spatial eigenvalues positive.

Sharpness is already visible in strict singular pairs with ranks 3 and 2. Let $p$ be close to one from below, $b=(1-p)(p+2)/(p^2+2p-1)$. Then

```math
m_+=(0,b,b,1+p),\qquad m_-=(-pb,0,0,(p+3)/(p^2+2p-1)).
```

They have equal $S$ and $`e\to 2^+`$. Both can use the compact slice construction in section 3 with $`\chi_-=0`$ and $`\dot\chi_+=0`$. Use the hyperbolic existence argument at rank loss.

Even restricting to full rank the threshold remains sharp. Write $r=2+p$, let $`B_0=b/2`$ and take a nearby parameter $B$. Set

```math
a=(1-p)r(1+2B)/2-B,\quad d=B+p(p+3)(1+2B)/2,\quad
m(u)=(-a,B,B,d)+u(p,1,1,-r).
```

The four midpoint $`D_i`$ times their respective displacement coefficients are identical. Thus opposite steps have the same $S$. At $`B=B_0`$ one has $a=pB$ and

```math
v(u)-v(-u)=2pu(B^2-u^2)(d-rB)>0\qquad (0\lt u\lt B).
```

Increase $B$ slightly. Then $`0\lt a\lt pB`$, the difference remains positive at $`u=B_0/2`$ but is negative at $u=a/p$. An intermediate root gives two full-rank strict profiles with equal positive $v$. Taking $`p\uparrow1`$ and the perturbation sufficiently small yields $`e\to2^+`$. The closed slice construction works with equal signs of $`\dot\chi`$ to match both signed four-forms.

A concrete full-rank pair uses $p=9/10$, $B=1/10$, $a=37/500$, $d=1103/500$. Then

```math
v(u)-v(-u)=u(13311-2097500u^2)/625000.
```

Use $`u=\sqrt{13311/2097500}`$. The common $v=40381616/274969140625$ and $e=16171321/5243750$. The slice has $`R^2/\ell^2=725/624`$, $`L^2/\ell^2=125/312`$. The signs of the two velocities can be chosen equal. This gives identical signed four-form densities at every point of the slice, even though the gauge intensity differences distinguish the two solutions.

## 6. From distances to the setting

Let $`f_g(M)=S`$ and $`H=\det Df_g`$ on the ten-dimensional space of metric-selfadjoint mixed matrices. In an eigenframe

```math
H=\tfrac14\bigg(\sum_i\prod_{j\ne i}D_j\bigg)
\prod_{i\lt j}(1+t-m_i-m_j).
```

The trace component has derivative one. On trace-free diagonals the determinant is the cofactor in the all-ones direction and the off-diagonals have the six factors shown. By density this also holds for the singular case. At a strict point with $`e(T)\le1`$ all factors are positive, including when just $`D_3=0`$. Indeed at most one $`D_i`$ can vanish at such a point.

Suppose two smooth $M$ fields on a connected region give the same $S$. If they agree at one regular point they agree near it by the inverse function theorem. On the open disagreement set $`H((M_1+M_2)/2)=0`$ by the exact midpoint identity. At a boundary of the interior of agreement there are approaching disagreement points. Hence every derivative of the midpoint determinant vanishes there. Also all jets of $`M_1-M_2`$ vanish there by approach from the interior of agreement. Thus $`H(M_1)`$ must have an infinite-order zero. Ruling out such zeros gives global agreement, with no full-rank or simple-spectrum hypothesis in this step.

Write $`\Phi=q`$ as a unit vector in $`\mathbb R^5`$. If $Q$ is known and $`\det Q`$ has no infinite-order zero, the maps differ by a single constant $O(5)$ even across rank drops. Full-rank points are dense. On each small full-rank patch round-sphere isometries identify the maps by matching their value and differential at one point, then using local geodesic uniqueness. At every point the value plus all partial derivatives of $`\Phi`$ span $`\mathbb R^5`$. Otherwise every derivative of $`\det[\Phi,\partial_1\Phi,\ldots,\partial_4\Phi]`$ vanishes, whereas its square is $`\det Q`$. Select five independent jet columns locally and define $A$ smoothly as corresponding jets of $`\Phi_2`$ times the inverse jets of $`\Phi_1`$. On the dense full-rank set this equals the local orthogonal transformation. By continuity $A$ is orthogonal with $dA=0$, and local definitions agree. In the analytic case a much shorter proof applies by continuation first of $Q$ from one regular agreement patch and then of the maps aligned on any full-rank patch.

In particular, on a connected analytic region, **one strict low energy point and one full-rank point anywhere suffice** to fix the analytic map up to a single sphere isometry. The earlier [independent twist examples](winding.md) exploit smooth profiles flat at their edges. Their exterior has deficient rank on an open set.

There is also a way to test an individual candidate on a full-rank spacetime patch. It must have constant sectional curvature $+1$ as a Riemannian metric. This is locally sufficient. In normal coordinates the radial Jacobi equation gives the angular metric $`\sin^2(r)d\Omega_3^2`$ and thereby a local isometry to $S^4$. The Einstein equation then forces the map equation by stress conservation and full rank. Global compatibility is a further question.

## 7. Reproduction

Run `python3 -I -B metric/check_inverse.py`. The [exact checks](check_inverse.py) include a null Jordan example, both energy thresholds, the pressure slopes, and the positive equal-density pair. See the [recorded output](inverse_results.txt). The examples here compare data on a slice. In the [homogeneous experiment](shear.md), unequal pullbacks must give different second curvature derivatives if they agree through first order. Extending two different full-rank pullbacks over a common open Einstein spacetime would require additional conditions.
