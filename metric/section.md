# Can gravity measure the curvature of the setting space?

**Two pulses suffice for a directional test.** Prepare two orthogonal excursions of an apparatus. In the example below the entire initial light cone has the same spacetime curvature for a continuous family of choices. Immediately outside the pulses, the rate of change of one tidal measurement determines how strongly their two internal generators fail to commute. This separation is exact at every positive finite pulse amplitude.

There are two geometries. Spacetime carries Einstein gravity, which we supply. The *target* is the space of possible detector settings. A calibrated family of weak experiments can in principle reconstruct the target metric near one setting when it is real analytic. The first signal of target curvature is of order eight in the amplitude. These are classical inverse results with no proposed laboratory sensitivity or priority claim.

## 1. The coupled equations

Assume a Riemannian target with a wave map $q$, and $`\mathrm{Ric}_{\mu\nu}=\alpha\langle\partial_\mu q,\partial_\nu q\rangle`$ with $`\alpha>0`$. For context see [Schimming and Gad on coupled Einstein and wave-map systems](https://arxiv.org/abs/1305.2110). Assume the coupling is known and the geodesics used below exist over the prescribed excursions. The explicit left-invariant example is complete. Section 4 gives a consistent sector of the [five-level action](beam.md#1-the-coupled-model) with $`\alpha=\kappa\sigma`$. Its gauge curvature vanishes. This isolates the effect of the target geometry.

Use spherical symmetry and switch from the [double-null experiment](echo.md#2-exact-transfer-on-one-cone) to retarded time $U$ and area radius $r$. Set

```math
g=-PA\,dU^2-2P\,dU\,dr+r^2d\omega^2,\qquad
X=\partial_U q,\quad Y=\partial_r q .
```

Time is normalized at the regular center. On the original cone $U=0$, the factors $P,A$ are precisely those in the previous experiment since $`R_V=1/2`$ there. In these coordinates the radial Einstein equations and the wave map equation are

```math
(\log P)'=\tfrac{\alpha}{2}r |Y|^2,\qquad
(rA)'=P,\qquad
D_r(rX)=\frac1{2r}D_r(r^2 A Y).
```

Primes mean radial derivatives, $D$ is the target covariant derivative and $P=A=1$ at the center. The first equation follows from $`\mathrm{Ric}_{rr}`$ and the second from $`\mathrm{Ric}_{\theta\theta}=0`$. The last follows from the divergence form of the wave map equation using $`D_UY=D_r X`$. In particular $`P\ge A>0`$ and $`A'\ge0`$.

Only a local development along a finite part of the cone is used. Start with an empty region near the vertex and the two compact excursions away from it. In the [characteristic rectangle](movie.md#2-a-regular-evolution-with-the-angles-as-parameters) replace the flat component wave equations by $`D_U q_V=-(R_U q_V+R_V q_U)/R`$ and use the target product in the mixed Einstein equation. The same constraint propagation follows by metric compatibility. For any fixed smooth finite data here, $R$ stays away from zero on the initial segment outside the empty core. Along it the transverse first derivatives solve a linear transport system with smooth bounded coefficients. One can cover the segment by finitely many short characteristic rectangles in target charts. On each, integrate the mixed equations with bounded first derivatives as in the rectangle argument, shrinking the transverse time as needed to stay near those initial derivatives. Local existence therefore suffices even for large fixed amplitudes. There is no uniform or global lifetime assertion.

## 2. Identical initial curvature

At a basepoint choose orthonormal directions $n,m$. On $U=0$ first follow $`\mathrm{Exp}(\epsilon p_1(r)n)`$ and return to the basepoint, then follow $`\mathrm{Exp}(\epsilon p_2(r)m)`$ and return. The $`p_i`$ are fixed nonnegative smooth nonzero bumps in ordered disjoint annuli. Use constant basepoint data elsewhere. Write $`\varphi_i=\epsilon p_i`$.

Identify vectors along the cone by parallel transport from the basepoint. Each geodesic excursion retraces its path, so the frame returns to its starting value. In this frame define

```math
f=\varphi_1 n+\varphi_2 m,\qquad
S(r)=\tfrac12\int_0^r A'(s) f(s)\,ds .
```

Then $Y=f'$ and direct integration gives

```math
r X=r A Y/2+A f/2-S.
```

The identities involve the developed tangent vectors $f$ in this frame. They do not require linear coordinates on the target. Write $S=C n+D m$ beyond the second support, and $S=Cn+c(r)m$ during the second excursion. Thus $`c'=A'\varphi_2/2`$ and $`0\le c\le D`$. Both $C,D$ are strictly positive since the radial energy makes $A'$ positive after a pulse begins varying.

All inner products of $X,Y$ and hence the entire Ricci tensor agree for different targets and different orthonormal pairs. The same is true of the spacetime Riemann tensor on the cone. Indeed the symmetry-sphere sectional curvature is $(1-A/P)/r^2$. In the spherical warped product the mixed curvature is given by the base Hessian of $r$ times the sphere metric. Its trace follows from the angular Ricci equation and its trace-free part from the radial two-dimensional Ricci equations, since the base Ricci tensor is pure trace. The remaining base curvature then follows by contraction.

## 3. A change in the tidal measurement

Use $`\mathcal K(X,Y)Z=[D_X,D_Y]Z-D_{[X,Y]}Z`$ for target curvature, where the bracket on the right is that of target vector fields. Along the map $`[D_U,D_r]Z=\mathcal K(X,Y)Z`$ for commuting coordinate fields. Differentiating the last radial equation gives, with $`Z=D_U X`$,

```math
D_r(r Z)=\frac1{2r}D_r\left[r^2(A_U Y+A D_r X)\right]
+\mathcal K(X,Y)(r A Y/2-r X).
```

In parallel frames the first term agrees with its flat-target value. In fact $`(\log P)_U'=\alpha r\langle D_r X,Y\rangle`$ and $`(r A_U)'=P_U`$ with common center normalization. The curvature term vanishes in the first pulse since there $X$ and $Y$ are parallel. The setup is empty near the center, so there is no integration constant in $rZ$.

Let $`k(v)=\langle n,\mathcal K(n,m)m\rangle`$ in the parallel frame at $`\mathrm{Exp}(v m)`$. On the second pulse put $`\varphi=\varphi_2`$. There $`\mathcal K(X,Y)=-C\varphi'\mathcal K(n,m)/r`$ and $`r A Y/2-r X=C n+(c-A\varphi/2)m`$. Pairing the curvature term with $Cn+Dm$ and using skew-adjointness gives $C^2$ times the integrand of

```math
I[k]=\int k(\varphi)\,\varphi'
\left[D-c+A\varphi/2\right]\frac{dr}{r}
```

over the second annulus. At a fixed exterior radius $`r_*`$ the radial observer has $`T=(PA)^{-1/2}\partial_U`$. Let $`\mathcal S=T[\mathrm{Ric}(T,T)]`$ there. Since $`\mathrm{Ric}(T,T)=\alpha |X|^2/(PA)`$, the common derivative of the metric prefactor cancels. With $`X=-(Cn+Dm)/r_*`$ the exact contrast is

```math
\boxed{\quad
\mathcal S-\mathcal S_{\rm flat}=
-\frac{2\alpha C^2}{r_*^2(PA)^{3/2}} I[k].
\quad}
```

The subscript denotes a **flat target at the same gravitational coupling**, with the same input profiles and orthogonality. Its value can be computed from the common radial equations. The observable is a proper-time slope along the constant-area observer, which includes the observer's motion.

## 4. A continuous measurement of a commutator

In the [setting space](../geometry/README.md) use real $`\mathrm{SL}(2,\mathbb R)`$ on levels 1 and 3 together with an independent diagonal stretch on 4 and 5. Use the following orthonormal generators for the real Frobenius product,

```math
e_1=(E_{11}-E_{33})/\sqrt2,\quad e_2=(E_{13}+E_{31})/\sqrt2,\quad
e_3=(E_{13}-E_{31})/\sqrt2,\quad e_4=(E_{44}-E_{55})/\sqrt2 .
```

All are horizontal for the resting split. This subalgebra is closed under adjoint. For a tangent Maurer–Cartan form $W$ and arbitrary frame variation $dZ+[W,Z]$, the bracket adjoint $`[W^\dagger,\cdot]`$ preserves the subalgebra. Hence the kinetic first variation against a normal variation vanishes. The basic projected connection is zero because the only skew direction is off block. The upper reference block of the internal metric is $`\mathrm{diag}(h_{11},1)`$, so both [phase functions](../geometry/local.md) depend on the same scalar and the added curvature is zero. Thus every solution of this reduced Einstein wave map system solves the full equations. The induced left-invariant target metric locally has an $`\mathrm{SL}(2,\mathbb R)`$ factor and a flat line.

Take $`m=e_2`$, $`n=\cos\theta\,e_1+\sin\theta\,e_4`$. Then $`\|[n,m]\|_F^2=2\cos^2\theta`$. At $`\cos\theta=0`$ the two directions lie in a flat commuting plane. For the other choices the target curvature entering the integral is

```math
k(v)=\cos^2\theta\,k_0(v),\qquad
k_0(v)=-\tfrac32-2\cos(\sqrt2 v).
```

To check this, the brackets in cyclic order on the first three axes are $`\sqrt2(e_3,-e_1,-e_2)`$. The left-invariant Koszul formula gives $`\nabla_2 e_1=-e_3/\sqrt2`$, $`\nabla_2 e_3=e_1/\sqrt2`$ and $`\nabla_2 e_2=0`$. The curvature operator $`w\mapsto\mathcal K(w,e_2)e_2`$ has eigenvalues $-7/2,1/2,0$ along $`e_1,e_3,e_4`$. Transport of $`e_1`$ along the $`e_2`$ geodesic gives $`\cos(v/\sqrt2)e_1+\sin(v/\sqrt2)e_3`$, yielding the formula.

**Strict contrast at every amplitude.** Define $`L_j(v)=\int_0^v y^j k_0(y)dy`$ for $j=0,1$. Integration by parts gives

```math
I[k_0]=\int\left[
\frac{L_0(\varphi)(D-c)+A L_1(\varphi)/2}{r^2}
+\frac{A'}{2r}\left(\varphi L_0(\varphi)-L_1(\varphi)\right)
\right]dr .
```

For $`x=\sqrt2 v>0`$ we have $`L_0=-(3x/2+2\sin x)/\sqrt2<0`$, and $`v L_0-L_1=\int_0^v L_0(y)dy<0`$. Also

```math
L_1=-3x^2/8-x\sin x+1-\cos x<0 .
```

On $`(0,\pi]`$ the last expression decreases and then increases to a negative value, by its derivative $`x(-3/4-\cos x)`$. On $`[\pi,4]`$ it is bounded above by the convex quadratic $`5x^2/8-\pi x+2`$, negative at both ends. For $x>4$ use $`-3x^2/8+x+2<0`$. Therefore $`I[k_0]<0`$ for every nonzero positive preparation, even though $`k_0`$ itself changes sign.

With $`\mathcal S_0`$ the reading at $`n=e_1`$, one obtains

```math
\|[n,m]\|_F^2=2\frac{\mathcal S-\mathcal S_{\rm flat}}
{\mathcal S_0-\mathcal S_{\rm flat}} .
```

This identity is specific to this calibrated family. The measured noncommutativity is that of setting generators. No Yang–Mills field strength is present.

## 5. What a weak amplitude scan can reconstruct

For an arbitrary target of the wave map sector, let $`k_j`$ denote the coefficient of $v^j$ at zero in the radial sectional curvature above. The functional $I$ is linear in $k$. Its weights are known from the profiles alone. Since $`A=1+O(\epsilon^2)`$ and $`D-c=O(\epsilon^3)`$,

```math
I[v^j]=\frac{\epsilon^{j+2}}{2(j+2)}
\int\frac{p_2(r)^{j+2}}{r^2}dr+O(\epsilon^{j+4}) .
```

The coefficient is strictly positive by the choice of pulse. Also $`C=C_3\epsilon^3+O(\epsilon^5)`$ with $`C_3>0`$ by the [cone integral](echo.md). Thus the leading contrast is

```math
-\frac{\alpha C_3^2}{2r_*^2}\epsilon^8 k(0)\int\frac{p_2^2}{r^2}dr+O(\epsilon^9).
```

After each lower coefficient is determined, subtract its known contribution. The first remaining power gives the next $`k_j`$. This requires a family of calibrated preparations at strengths approaching zero with arbitrarily accurate data. For a smooth target it determines the Taylor coefficients, which need not determine the function.

For a **real analytic** target, access to all orthonormal pairs at one basepoint determines the local target metric up to the choice of orthonormal frame. To see this, vary $n$ perpendicular to a fixed $m$. Polarization recovers the full radial curvature operator in the parallel frame along the $m$ geodesic for small $v$. Analyticity supplies its germ from the coefficients, with a common small radius by analyticity in normal coordinates. Differentiate the geodesic equation in the initial direction. The angular variation $J$ satisfies

```math
J''+\mathcal K(J,m)m=0,\qquad J(0)=0,\qquad J'(0)=\delta m .
```

The resulting inner products of angular variations give the angular metric in geodesic polar coordinates. Their radial components vanish by the equation and initial conditions, and the radial metric coefficient is one. This recovers the metric locally. The conclusion needs the ability to prescribe and label target geodesics by signed distance. It does not provide this control from the arithmetic matrices or resolve the full 36-dimensional model with nonzero gauge curvature.

## 6. Reproduction

Run `python3 -I -B metric/check_section.py`. The [script](check_section.py) computes the Lie brackets, connection and curvature with rational coefficients before normalization. It compares the two integrals at four amplitudes by direct numerical evolution along the cone and checks the weak-field scaling. See the [recorded results](section_results.txt). The strict inequality and inverse statement are analytic proofs.
