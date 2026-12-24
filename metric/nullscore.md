# Three light directions and a weak measurement test

**A conditional uniqueness result.** Work near isotropic curvature in a family of chiral connection actions. Ask for two independent complex wave amplitudes in each of three light directions, on **every** nearby algebraic background of the type below. Also ask that leaving one of three detector modes slightly brighter give the same leading loss, through cubic order in the contrast, as leaving two slightly brighter. These tests force the square-root action of general relativity up to normalization.

Neither test is enough alone. The two-amplitude condition allows a determinant action. The brightness comparison by itself misses any change that vanishes when two eigenvalues coincide.

These are tests of a proposed law. We assume a stationary action, a Lorentzian sector, a specific type of field and a link between what we score and what we vary. The wave test concerns the **principal symbol** at a point, before imposing differential reality or initial-value constraints. It counts independent amplitudes, without asserting that they integrate to physical waves. We derive neither time nor a rule that requires nature to run either test.

**Follow-up tests.** The backgrounds can be realized on [solutions of each candidate theory](onshell.md). The amplitude count is equivalent to [a short-wave bound in the frozen reduced equations](wavebound.md). Two routes then fix the last parameter. One uses a [reciprocal verifier](contrasttest.md) and links its score to the field. The other uses [a specific mixed spatial disturbance](metricreality.md) and reality of the reconstructed metric. Neither shows that nature must meet these requirements.

## 1. Inputs and statement

Take a complex three-component connection with internal group $`SO(3,\mathbb C)`$, curvature $F$ and a nonvanishing real oriented four-volume $`\nu`$. Use the normalized symmetric matrix

```math
 X_{ij}=\frac{F_i\wedge F_j}{2i\nu},\qquad
 S=\int f(X)\nu,\qquad P=f_X,\qquad df=\mathrm{tr}(P\,dX).
```

Use bilinear products throughout. The factor $2i$ makes $X$ real positive on the backgrounds used in the proof. It changes the convention in [the spinor readout](complexloops.md) by a constant. The action class is the [pure connection family, equation (12)](https://arxiv.org/pdf/1712.05579#page=4). Assume $f$ is analytic near $I$, real on real positive symmetric arguments, invariant by internal rotations and homogeneous of degree one, extended holomorphically to complex arguments there. Work locally on this branch. Homogeneity removes the choice of positive volume from the action. We need a nonzero second derivative at $I$. Assume the cost has a local minimum zero at $I$ on the real slice. A trace term can equivalently be subtracted first, since by the Bianchi identity its integral makes no contribution to the interior variation.

Use oriented coordinates at a point, $`\nu=dt\wedge dx^1\wedge dx^2\wedge dx^3`$, and take

```math
 F_i=\sqrt{x_i}\,\Sigma_i,\qquad
 \Sigma_i=dt\wedge dx^i+i\, dx^j\wedge dx^k
```

for cyclic $i,j,k$ and $`x_i>0`$ close to one. Thus $`X=\mathrm{diag}(x_i)`$. These point values are possible by choosing first derivatives of a connection. They obey $`F_i\wedge\bar F_j=0`$ and $`\mathrm{Re}\sum_i F_i\wedge F_i=0`$. We test the symbol even on backgrounds that need not solve the field equations. In this chart the supplied light cone has squared interval $`-dt^2+\sum_j(dx^j)^2`$.

The two extra requirements are as follows.

* **Two wave amplitudes.** For each probe covector $k=dt+dx^j$, $j=1,2,3$, the second-order field symbol has kernel of complex dimension at least two after removing infinitesimal gauge and coordinate changes. Require this at all the stated triples with distinct $`x_i`$.
* **Exchange of weak contrasts.** For $t$ near one require
```math
 f(\mathrm{diag}(t,1,1))-f(\mathrm{diag}(1,t,t))=O((t-1)^4).
```

Then on a neighborhood of the identity,

```math
 \boxed{f(X)=c_*\left[3\,\mathrm{tr}X-(\mathrm{tr}\sqrt X)^2\right],\qquad c_*>0.}
```

Use the root through $I$. Conversely this function passes both tests. On any connected analytic extension the identity continues on the same branch. The statement determines neither the overall coupling nor an absolute length.

**How to interpret the contrast test.** In a positive three-mode experiment tune a small branch effect to $`\epsilon\,\mathrm{diag}(t,1,1)`$ or $`\epsilon\,\mathrm{diag}(1,t,t)`$. Use failure per preparation. Extract its coefficient of $`\epsilon`$ first and then vary $t$. The [recovery calculation](recordaction.md) gives $`2(\sqrt t-1)^2`$ times the same scale both ways. The dominant branch contributes only at order $`\epsilon^2`$. Here we impose just the local equality through order three on candidate densities. This does not follow by renaming the outputs of a binary measurement. Both effects are small and they are not each other's complements. Linking this positive-slice calibration to a holomorphic action is an additional hypothesis. On more general Lorentzian data the continued expression can have [either sign](complexloops.md#5-can-an-ordinary-loss-equal-this-action).

## 2. Counting the symbol kernel

At $I$, the zero minimum, rotation invariance and homogeneity give $P(I)=0$ and Hessian $`H=f_{XX}`$ proportional to the identity on the five traceless symmetric directions and zero on the radial direction. To see the first assertion on the Hessian, diagonalize a real symmetric increment and use permutation symmetry of the quadratic term. The only symmetric quadratic polynomials are combinations of the trace squared and the trace of the square. Our assumptions give a positive coefficient on the traceless subspace. Rescale $f$ so this coefficient in the **Hessian** is one. Shrink the neighborhood so $H$ has rank five. Euler homogeneity gives $`\ker H=\langle X\rangle`$, $`\mathrm{im}\,H=X^\perp`$ for the trace pairing.

For a perturbation $a$ consisting of three one-forms define the map from 12 to 6 components

```math
 (K_k a)_{ij}=\frac{F_i\wedge k\wedge a_j+F_j\wedge k\wedge a_i}{2i\nu}.
```

Variation of the action gives $`d_A(P F)=0`$. When keeping only the highest derivatives, $`d_A`$ becomes wedge with $k$, and the term with $`P\,\delta F`$ drops out since $`k\wedge k=0`$. Pairing against a second perturbation shows that the symbol, up to a nonzero factor, is

```math
 K_k^{\mathsf T} H K_k .
```

Gauge and coordinate amplitudes are $`a_i=k\chi_i`$ and $`a_i=\iota_v F_i`$, respectively. For the second, $`K_k a=k(v)X`$ by contraction of the wedge products. This form of a coordinate change follows by subtracting a gauge change from the Lie derivative of a connection.

For $k=dt+dx^3$, restrict the $`\Sigma_i`$ to the three-plane $k=0$. There $dt=-dx^3$. The second restriction is $-i$ times the first, and the third is independent of them. Thus the restrictions have rank two. The linear combination $`w^i F_i`$ vanishing there is generated by

```math
 w=(i/\sqrt{x_1},1/\sqrt{x_2},0)^{\mathsf T},
 \qquad w^{\mathsf T}Xw=0.
```

Cyclically permute for the other probes. The gauge and coordinate amplitudes span seven dimensions. Indeed if $`\iota_vF`$ is gauge then $k(v)=0$. For a nonzero $v$ in that three-plane the alternating two-forms there killed by $v$ have dimension one, so both independent restrictions cannot be killed.

A symmetric matrix annihilates the image of $`K_k`$ precisely when each row gives a combination of the $`F_i`$ vanishing on the three-plane, by pairing against arbitrary $`a_j`$. Hence for $`W=ww^{\mathsf T}`$,

```math
 \ker K_k^{\mathsf T}=\langle W\rangle,\qquad
 \mathrm{im}\,K_k=W^\perp,\qquad X\in W^\perp .
```

There are eight dimensions in $`K_k^{-1}(\langle X\rangle)`$ including the seven just removed. The only way to get an additional amplitude is for $`H K_k a`$ to equal $W$ up to nonzero scale. Choose any symmetric $Y$ with $H Y=W$, possible because $`\mathrm{tr}(XW)=0`$. Its ambiguity is a multiple of $X$. We have **exactly two** remaining dimensions if and only if

```math
 \boxed{\mathrm{tr}(WY)=0.}
```

Otherwise there is just one. This is a kernel test, not a determinant multiplicity count. As a check, for $k=dt$ the restrictions have rank three, $`K_k`$ is onto and only the seven redundant amplitudes remain.

## 3. Three directions make the gradient surface flat in invariant coordinates

On the real slice $`\mathrm{tr}X=3`$, the gradient $P$ parametrizes a smooth five-dimensional hypersurface near zero. Its derivative is injective there since the radial kernel is transverse to the slice. Its normal line at $P$ is spanned by $X$. At a diagonal $X$ let $`p_i=P_{ii}`$. The matrix $P$ is diagonal by sign symmetries. For nearby distinct $`x_i`$ the $`p_i`$ are also distinct, since $`p_i-p_j`$ is divisible analytically by $`x_i-x_j`$ and their ratio approaches one by the normalized Hessian.

Use the three invariants

```math
 q(P)=(\mathrm{tr}P,\sigma_2(P),\det P),\qquad
 \sigma_2(P)=\tfrac12\big[(\mathrm{tr}P)^2-\mathrm{tr}(P^2)\big].
```

At distinct eigenvalues these are local coordinates on diagonal matrices. Their Jacobian has determinant equal up to sign to the product of the three eigenvalue differences. Locally the gradient surface is therefore $`\Phi(P)=\phi(q(P))=0`$, with $`\phi`$ defining a two-dimensional surface in three dimensions. Indeed the two independent diagonal variations of $X$ parametrize the diagonal part and rotations supply the other three tangents. Thus $`\Phi_P=\lambda X`$ on the surface for a nonzero smooth scalar $`\lambda`$.

For a tangent $W$ and $HY=W$, differentiate this normal relation along $Y$ tangent to the trace slice, choosing its radial ambiguity accordingly. Pair with $W$ and use $`\mathrm{tr}(XW)=0`$. The result extends by bilinearity to complex tangent directions and gives

```math
 \Phi_{PP}[W,W]=\lambda\,\mathrm{tr}(WY).
```

For $`W=ww^{\mathsf T}`$, **all minors are affine along $P+zW$** since any two updated columns are proportional. Hence

```math
 \Phi_{PP}[W,W]=\phi_{qq}[Dq(W),Dq(W)] .
```

At diagonal $P$, only the diagonal entries of $W$ affect $Dq$. Up to sign the three probes give diagonals

```math
 (1/x_1,-1/x_2,0),\qquad
 (0,1/x_2,-1/x_3),\qquad
 (-1/x_1,0,1/x_3).
```

They give three distinct lines in the tangent plane under the invertible diagonal Jacobian. By the wave test the quadratic form $`\phi_{qq}`$ vanishes on each. A quadratic polynomial in two variables that is homogeneous of degree two and vanishes on three distinct lines is identically zero. Thus the second fundamental form of the invariant surface vanishes. Its unit normal is locally constant, so it lies in a plane. This argument is related to the geometry of [Monge–Ampère equations and rank-one directions](https://arxiv.org/abs/1604.08361). Only the elementary spectral case above is needed.

There is a single plane on a connected ordered chamber of distinct diagonal inputs, as the local planes agree on overlaps. Permutation symmetry identifies the chambers. Taking limits includes repeated eigenvalues and $P=0$. The coefficient of $`\mathrm{tr}P`$ in its equation cannot vanish. Otherwise the leading term would be $`\sigma_2`$ or $`\det`$ vanishing on every traceless symmetric increment, which fails already on $`\mathrm{diag}(1,1,-2)`$. Normalize it to one. To find the quadratic coefficient write $X=I+uZ$, $`\mathrm{tr}Z=0`$. Then $P=uZ+O(u^2)$, $`f=\tfrac12u^2\mathrm{tr}(Z^2)+O(u^3)`$ and $`f=\mathrm{tr}(PX)`$, so $`\mathrm{tr}P=-\tfrac12u^2\mathrm{tr}(Z^2)+O(u^3)`$. We conclude

```math
 \boxed{\Phi(P)=\mathrm{tr}P-\sigma_2(P)+c\,\det P=0.}
```

Conversely each such gradient surface passes the symbol test, since $`\Phi`$ itself is affine along rank-one directions and its gradient is nonzero locally. Its normal determines $P$ uniquely near zero for a given normalized $X$. Indeed the map $`P\mapsto 3\Phi_P/\mathrm{tr}(\Phi_P)`$ from the surface to the trace-three slice has derivative the identity on traceless symmetric matrices at zero. Use the inverse function theorem and then $`f=\mathrm{tr}(PX)`$. For any real $c$ this local construction also gives a density. Extend $P$ constantly on rays and differentiate the pairing, using $`\mathrm{tr}(X\,dP)=0`$.

## 4. One cubic coefficient fixes the remaining parameter

Write $`U(t)=f(\mathrm{diag}(t,1,1))`$, $`P=\mathrm{diag}(r,s,s)`$ on this curve. The constraint gives $r$ in terms of $s$, and the ratio of the first two entries of $`\Phi_P`$ gives $t$.

```math
 A=1-2s+cs^2,\quad
 r=-\frac{2s-s^2}{A},\quad
 t=\frac{A}{1-r-s+crs}
 =\frac{A^2}{1-s+(1-c)s^2}.
```

Thus $t-1=-3s+3cs^2+O(s^3)$, $r=-2s-3s^2+O(s^3)$. Using $U'(t)=r$ and $U(1)=0$ gives, with $d=t-1$,

```math
 U(t)=\frac{d^2}{3}-\frac{2c+3}{27}d^3+O(d^4),\qquad
 U(t)-tU(1/t)=\frac{3-4c}{27}d^3+O(d^4).
```

The second term being compared is precisely $`f(\mathrm{diag}(1,t,t))`$ by homogeneity. The contrast test therefore forces $c=3/4$. For

```math
 f_0(X)=\tfrac23\left[3\,\mathrm{tr} X-(\mathrm{tr}\sqrt X)^2\right],
 \qquad P=2I-\tfrac23(\mathrm{tr}\sqrt X) X^{-1/2},
```

one has $`\mathrm{tr}[(2I-P)^{-1}]=3/2`$. Multiplying by the determinant and expanding gives the required plane equation with $c=3/4$. This $`f_0`$ has the normalized Hessian and the normal-map uniqueness above proves the claim. The contrast equality for $`f_0`$ holds exactly.

**Comparison to a known invariant.** Put $`\psi=(P-2I)^{-1}`$, regular near the zero matrix. Expanding $`\det(\psi)\Phi(2I+\psi^{-1})`$ gives the [Krasnov–Mitsou minimal polynomial form, equation (4.15)](https://arxiv.org/pdf/2012.05706#page=12). In order of the constant, trace, second elementary symmetric polynomial and determinant, the coefficients are

```math
 (\lambda_0,\lambda_1,\lambda_2,\lambda_3)=(c,2c-1,4c-3,8c-6).
```

Their [discriminant, equations (4.20) and (4.27)](https://arxiv.org/pdf/2012.05706#page=13), becomes

```math
 \Delta=(\lambda_1\lambda_2-\lambda_0\lambda_3)^2
 -4(\lambda_1^2-\lambda_0\lambda_2)(\lambda_2^2-\lambda_1\lambda_3)
 =4c-3.
```

In the normalization used here the cubic contrast coefficient is precisely $`-\Delta/27`$. This is an algebraic comparison of constraint polynomials. We have not measured a spacetime invariant experimentally.

By Bianchi the trace term is variationally inert. The remaining action is proportional to [Krasnov's equation (3)](https://arxiv.org/pdf/1103.4498#page=1). Its stationary equation is

```math
 d_A\left[(\mathrm{tr}\sqrt X)X^{-1/2} F\right]=0.
```

The bracketed triple has wedge matrix proportional to the identity. In the nondegenerate sector with appropriate reality conditions and branch, this is the usual pure connection description of Einstein geometry with nonzero cosmological constant. The Lorentzian metric interpretation requires those extra conditions. Our calibration of $f$ on a real slice does not show that a time evolution preserves them. See the discussion of [reality in chiral deformations](https://arxiv.org/abs/2012.05706).

**Reality of the reconstructed volume matters.** The two pointwise tests on $F$ alone need care. For example, set $`F_j=z_j\Sigma_j`$ and

```math
 z=(1+t+it,\ 1-i(1+t)t,\ 1)
```

for small real nonzero $t$. The mixed conjugate wedges vanish and $`\sum_j z_j^2`$ is real. But the reconstructed volume factor $`(\sum_j z_j)^2=(3+t-it^2)^2`$ is not real. These are algebraic data at a point, without imposing the equations of motion. For a physical interpretation require a real nonzero reconstructed volume with the chosen orientation, as well as the Lorentzian conformal class.

**Where stationarity could enter.** A [phase clock with a fixed reference](phaseaction.md#5-when-visibility-forces-stationarity) loses visibility at quadratic order under small random field displacements unless its programmed action is stationary in the probed directions. The clock example normalizes wedges by $-2i$ because its curvature triple carries an extra factor $i$ relative to ours. Testing all complex variations of the real part of a holomorphic action gives the full complex field equation. Restricting the disturbances to real geometries need not do so. The experiment assumes the phase coupling and demands resistance to these disturbances. This leaves a physical selection problem.

## 5. Counterexamples to dropping a test

* $`f_1(X)=\mathrm{tr}X-3(\det X)^{1/3}`$ has the normalized Hessian. Its gradient obeys $`\det(I-P)=1`$, giving $c=1$. It has both symbol amplitudes but the cubic contrast difference is $-d^3/27+O(d^4)$.
* Add to $`f_0`$ a positive multiple of $`\prod_{i\lt j}(x_i-x_j)^2/(\mathrm{tr}X)^5`$, with $`x_i`$ the eigenvalues. This is homogeneous of degree one and analytic near $I$ because the numerator is a symmetric polynomial. It keeps the Hessian at $I$ and passes **every** axial contrast comparison, since two eigenvalues coincide. It differs on distinct eigenvalues, so by the proof at least one wave test must fail arbitrarily close to $I$.

The [finite checks](check_nullscore.py) cover symbol ranks, the cubic expansion and both examples. See [output](nullscore_results.txt). They supplement the local argument. This calculation does not establish that the postulates hold in nature or that the result is new in the literature.
