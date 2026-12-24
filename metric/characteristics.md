# Same gravity and gauge field, different wave speeds

The [active probe](probe.md) extends the hidden circle to a sphere and recovers it from one scalar response without resolving characteristic roots or internal colors.

An entire family of exact detector histories gives **identical spacetime geometry, gauge transport around every loop, and stress throughout a region**. They even generate the full twelve-dimensional gauge algebra there. Yet at a specified event one admits 14 independent light-speed gauge amplitudes against the beam, another 13. Their slower modes reveal a continuous parameter for every positive choice of couplings.

The difference can be measured mathematically by linear response. Both backgrounds have a locally well-posed wave equation. This does not establish that a physical detector has these degrees of freedom.

## 1. Which waves are we testing?

Take the [coupled action](beam.md#1-the-coupled-model) as given. The setting $q$ has 36 real components. The spacetime metric is dynamical. The gauge field is built from $q$, with [target curvature](../geometry/local.md) $B$ and phase coefficient $c$, possibly zero. Set

```math
X_\mu=\partial_\mu q,\qquad F_{\mu\nu}=B(X_\mu,X_\nu),
\qquad L_\mu w=B(w,X_\mu).
```

Stars on maps denote adjoints in the positive target and gauge metrics. For a covector $k$, write $k^2=g^{-1}(k,k)$ and $`L_{k^\sharp}=k^\mu L_\mu`$. To get the principal symbol of the **actual composite equation**, vary the derivatives by $`k_\mu w`$. The first curvature variation is $`k\wedge L(w)`$. The second one along this line vanishes by antisymmetry. The derivative Hessian of the negative matter Lagrangian therefore gives

```math
P(k)=k^2 G-\gamma L_{k^\sharp}^* L_{k^\sharp},
\qquad G=\sigma I+\gamma L_\mu^* L^\mu .
```

Indeed the norm contraction of the wedge contributes twice the difference inside the $`\gamma`$ term. Derivatives of the coefficient $`B_q`$ are lower order. We do **not** impose a separate vacuum gauge equation on perturbations. That [stronger test](../geometry/rays.md) would delete the shifted branches by killing the entire gauge contribution to $P(k)w$.

* For timelike $k$, use its rest frame. Then $`P(k)=k^2(\sigma I+\gamma\sum_i L_i^*L_i)`$ is negative definite.
* For a nonzero null $k$, $`\ker P(k)=\ker L_{k^\sharp}`$ has dimension at least 24, since the gauge algebra has dimension 12. These count setting amplitudes. Some can give zero leading gauge curvature.
* When $G$ is invertible the rectangular determinant identity gives

```math
\det P(k)=\det(G)(k^2)^{24}
\det\!\left(k^2 I_{12}-\gamma L_{k^\sharp} G^{-1}L_{k^\sharp}^*\right).
```

It suffices to prove this away from $k^2=0$ and use polynomial continuity. Absence of timelike roots alone would say nothing about complex frequencies.

## 2. A sufficient condition for causal evolution

**Observer test.** Suppose some unit timelike observer $`e_0`$ satisfies

```math
\gamma\|L_0\|_{\rm op}^2<\sigma .
```

Then there is a local symmetric hyperbolic reduction, with signals confined to the spacetime light cone. This is an open condition. It applies to the [two exact gravitating beams](beam.md), at any finite pulse strength.

To see it, complete the observer to an orthonormal frame. Write

```math
P(k)=-M k_0^2+2 C_i k_0 k_i+S^{ij}k_i k_j,
\quad M=\sigma I+\gamma\sum_i L_i^*L_i,\quad
C_i=\tfrac\gamma2(L_0^*L_i+L_i^*L_0).
```

Choose the symmetric block matrix $S$ by its quadratic form on **arbitrary** triples $`w_i`$,

```math
\sum_{i,j}\langle w_i,S^{ij}w_j\rangle
=\sum_i(\sigma |w_i|^2-\gamma|L_0 w_i|^2)
+\gamma\sum_{i\lt j}|L_i w_j-L_j w_i|^2 .
```

Testing $`w_i=k_i w`$ gives the required spatial coefficient. Both $M$ and $S$ are positive definite under the observer test. Use target coordinates, set $`v=e_0 q,\ w_j=e_j q`$ and take the principal equations

```math
M e_0 v-2C_i e_i v-S^{ij}e_i w_j=0,\qquad
S^{ij}(e_0 w_j-e_j v)=0 .
```

Lower terms restore the original field equation and the frame commutators in the derivative identities. If $`[e_0,e_j]=b_j^a e_a`$, restore $`e_0w_j-e_j v=b_j^0 v+b_j^i w_i`$. With $`e_0q=v`$ this gives $`e_0(w_j-e_jq)=b_j^i(w_i-e_iq)`$ and propagates the gradient constraints. Locally the frame may depend smoothly on position and the metric. Its derivatives only introduce first derivatives of the metric. This construction uses the freedom to exchange mixed derivatives on compatible data.

The time matrix is $`\mathrm{diag}(M,S)`$. All principal matrices are symmetric. At a covector $`\tau`$ with $`\tau_0>0`$ the Schur complement of $`\tau_0 S`$ is $`-P(\tau)/\tau_0`$. Hence every timelike conormal with this orientation works, and every null one is singular. The positive cone is convex, so it cannot extend through any null boundary point. The extra equation for $q$ preserves the same positive cone.

In harmonic coordinates the reduced Einstein equations have metric wave principal part. Stress uses at most first derivatives of $q$. The setting equations use at most first derivatives of the metric. First-order reduction of both therefore gives separate principal blocks. With compatible smooth data satisfying the gravitational constraints and gauge conditions, this gives local evolution and finite propagation. The usual gauge constraints propagate by the contracted Bianchi identity and stress conservation from the setting equation. No global existence, decay or nonlinear stability estimate is implied.

For context see [Beig and Schmidt on first-order reductions](https://arxiv.org/pdf/gr-qc/0211054#page=9), [Geroch on causal cones](https://arxiv.org/pdf/1005.1614#page=7) and [Wong's related Skyrme criterion, Theorem 14](https://arxiv.org/pdf/1011.3029#page=22). The calculation here uses the pullback and the specific positive terms above.

**Application.** For a future null pair $`\ell,N`$ with $`g(\ell,N)=-1`$, use the observer $`(a\ell+a^{-1}N)/\sqrt2`$, $a>0$. Minimizing the triangle bound shows that

```math
2\gamma\|L_\ell\|_{\rm op}\|L_N\|_{\rm op}<\sigma
```

suffices. If either map vanishes, take a finite boost sufficiently far in the appropriate direction. Both beams have $`X_{\partial_v}=0`$. Thus each point and a neighborhood of it pass. This also explains why a large detector rate in one frame need not indicate a failure.

## 3. Two beams indistinguishable by background data

Use the [paired solution](../geometry/beam.md#6-can-the-same-method-reach-both-blocks-and-the-relative-phase) with its $T,M,z,b$ and [gravitational metric](beam.md#both-blocks-in-the-coupled-model). Keep the same pulse. Replace $M$ in the first exponential by $`M+H_1`$ or $`M+H_2`$, where

```math
H_1=E_{45}+E_{54},\qquad
H_2=\frac{-975(E_{44}-E_{55})+448i(E_{45}-E_{54})}{1073}.
```

Both additions are traceless Hermitian with norm squared 2, commute with $T$ and kill the first two columns of the identity. The $u$ derivative in the adapted frame gains just $`b'H_j`$. Its block anti-Hermitian projection vanishes. The upper reference metric stays the same because $`\exp(-b(M+H_j))`$ fixes the first two basis vectors. Thus even the optional phase law gives the same connection in these frames. All comparisons of transport use the matching frames at the endpoints.

The original $e^{-zT}Me^{zT}$ has zero submatrix on indices 4 and 5, for every complex $z$. Hence the added term is orthogonal to the old horizontal derivative and to both transverse derivatives. The setting tensor gains just $2(b')^2du^2$ in **both** cases. Relative to the unmodified beam one must recompute the metric profile $W$ with this increased source. The same new profile works for the two choices. The transverse wave-map proof is unchanged since all $u$ derivatives pair with $v$ derivatives. The gauge and Einstein equations hold as before. The equality of the two backgrounds covers a region and includes full holonomy and both stresses separately.

## 4. Resolving the difference

Work at $`b=0,\ b'=1,\ y=0,\ \cos x=3/5,\ \sin x=4/5`$. The prescribed transverse scale is one and $W=0$. The upper metric is identity. At that matrix the derivative of $`\mathrm{tr}(M_{\rm upper})/\sqrt{\det M_{\rm upper}}`$ is $`\mathrm{tr}(\delta M_{\rm upper})-2\mathrm{tr}(\delta M_{\rm upper})/2=0`$ in every direction. Thus $df=0$ and every $c$ gives the same curvature map there. In the adapted frame, $`X_x=T`$, $`X_y=iT`$, $`X_v=0`$ and

```math
X_u=C-\pi(C)-25iT/14+H_j,\qquad C=e^{-xT}Me^{xT}.
```

Use $`H_j=0`$ for the original beam. Each $`L_x,L_y`$ has rank 7 and their stack has rank 14. The ranks of the triple stack $`(L_x,L_y,L_u)`$ are 25, 26, 25, respectively.

For **every** real $`\alpha,\beta`$, $`L_u+\alpha L_x+\beta L_y`$ has rank 12 on all three beams. The [rational check](check_characteristics.py) exhibits a twelve-column minor for each. Eleven columns are unchanged by the transverse terms. The determinant is affine in $`\alpha,\beta`$ and has the same nonzero value at $(0,0),(1,0),(0,1)$. Thus there is no angular sampling assumption.

If $`\ell=k^\sharp`$ is null and not parallel to $`\partial_v`$, its $u$ component is nonzero. Then $`L_\ell`$ has rank 12. On the 24 admissible setting amplitudes the leading gauge signal is $L(w)$ restricted to $`\ell^\perp`$ modulo the ray, equivalently the two transverse components. Projection of $`\ell^\perp`$ onto the $u,x,y$ coordinates is an isomorphism. Since $`L_v=0`$, the kernel of that signal is the kernel of the triple stack. Its visible rank is therefore the triple rank minus 12. On the parallel ray all 36 settings are allowed and the transverse stack alone is visible.

| Generator | Visible parallel | Visible on every other null ray |
|---|---:|---:|
| $M$ | 14 | 13 |
| $`M+H_1`$ | 14 | 14 |
| $`M+H_2`$ | 14 | 13 |

These are principal amplitudes at one event. They need not solve the additional independent vacuum transport conditions of the earlier study.

### Speeds along the axis

Set $`du=(dt-dz_{\rm ax})/\sqrt2`$, $`dv=(dt+dz_{\rm ax})/\sqrt2`$ in this local frame. For $`k=-\omega\,dt+p\,dz_{\rm ax}`$, $`p\ne0`$, one has $`L_{k^\sharp}=(\omega-p)L_u/\sqrt2`$ and $`G=\sigma I+\gamma(L_x^*L_x+L_y^*L_y)`$. Put

```math
Z=\gamma L_u G^{-1}L_u^*.
```

There are 36 roots at $+1$, 24 at $-1$ and twelve axial phase speeds

```math
\frac{\omega}{p}=\frac{\lambda-2}{\lambda+2},\qquad
\lambda\in\mathrm{spec}(Z).
```

This follows by factoring $`p^2-\omega^2-\lambda(\omega-p)^2/2`$. All twelve $`\lambda`$ are positive for the three tabulated beams because $G>0$ and $`L_u`$ has rank 12. A shifted setting mode must give nonzero gauge curvature at principal order. Otherwise $`k\wedge L(w)=0`$ and the remaining equation $`\sigma k^2w=0`$ forces $w=0$.

At $`\sigma=\gamma=1`$ the [exact certificates](characteristics_results.txt) give

| Generator | $`\mathrm{tr} Z`$ | $`\mathrm{tr}(Z^2)`$ | Negative / positive shifted speeds |
|---|---:|---:|---:|
| $M$ | $10271/144$ | $1317329657/2073600$ | 2 / 10 |
| $`M+H_1`$ | $11999/144$ | $1765209977/2073600$ | 2 / 10 |
| $`M+H_2`$ | $11999/144$ | $1770048377/2073600$ | 3 / 9 |

In particular the matched pair agrees in the first moment but differs in the second by **exactly $7/3$**. Each row uses thirteen rational cuts including 2 at which $`\det(\lambda I-Z)`$ strictly alternates in sign. This isolates all twelve roots by degree. The implementation pairs the output with a gauge basis, then includes its inverse Gram matrix when raising the output index.

The signs are observer dependent. These are phase speeds, with no assumption of isotropic group velocity. The causal bound follows independently from section 2. The matched example rules out reconstructing the full local propagation law solely from the background metric, gauge connection and stresses, even using their derivatives throughout the region. An experiment sensitive to perturbations could distinguish histories that those background measurements miss **if** this action described the apparatus.

## 5. Recovering one continuous parameter

The two added matrices are orthogonal. Use $`H=aH_1+b_2H_2`$ with $`a^2+b_2^2=1`$, keeping the pulse fixed. Section 3 gives exactly the same backgrounds all around this circle. At the same event, let $`\rho=\gamma/\sigma`$ and denote the corresponding speed matrix by $`Z_H`$. Then

```math
\mathrm{tr}Z_H=\mathrm{tr}Z_{H_2},\qquad
\boxed{\ \mathrm{tr}(Z_{H_2}^2)-\mathrm{tr}(Z_H^2)
=\frac{7\rho^2(\rho+3)}{6(\rho+1)}\,a\ }.
```

Thus, within this known family in the specified frame, a speed spectrum determines $a$ at **every** positive coupling ratio. Recover the eigenvalues from speeds $s$ by $`\lambda=2(1+s)/(1-s)`$ after removing the universal 36 forward and 24 backward roots. Extra backward roots correspond to zeros and do not affect the moment. At the two tabulated choices the moment gap also persists near the event by continuity.

**Finite proof.** Write $`P_\perp=L_x^*L_x+L_y^*L_y`$ and $`L_u=L_{u,0}+L_H`$ where $`L_H w=B(w,H)`$. The [exact calculation](check_characteristics.py) checks $`P_\perp^3=5P_\perp^2-4P_\perp`$ and $`L_{H_j}P_\perp=0`$. Thus

```math
Z_H/\rho=L_u(I+\rho P_\perp)^{-1}L_u^* .
```

Entries have common denominator $`(1+\rho)(1+4\rho)`$ with numerators of degree at most two, by the spectrum $0,1,4$. All terms containing $`L_H`$ are independent of $`\rho`$ in this normalized expression. In the difference of traces of squares, cyclicity lets one take the trace of the product of a difference and a sum. The difference is constant in $`\rho`$, so only one copy of the denominator is needed. After clearing it, three ratios $1,2,3$ suffice to prove the identity. Each side at a fixed ratio is a trigonometric polynomial of degree at most four on the circle because the normalized matrix is quadratic in $`a,b_2`$. Nine distinct points therefore suffice by the degree-eight polynomial bound after multiplying by the fourth power of the unit complex coordinate. The script verifies both identities by exact fractions on the full three-by-nine grid.

## 6. One direction misses a sign that a second measurement recovers

**Exact ambiguity.** Let $`R=\mathrm{diag}(1,-1,1,-1,1)`$ and let $`\mathcal C(V)=R\overline V R`$. This real isometry on the setting and gauge matrices respects the bracket and block projection. At the event $df=0$, so it intertwines the full curvature map. It fixes $`T,H_2`$ and negates $`iT,X_{u,0},H_1`$, where $`X_{u,0}`$ is the original unmodified tangent. Thus it preserves $G$ and carries $`X_u(a,b_2)`$ to $`-X_u(a,-b_2)`$. The sign cancels in $Z$. **Every axial speed**, including its multiplicity, is identical for the two signs of $`b_2`$.

**Calibration.** Even $`\rho`$ can be inferred here. At the same fixed preparation and pulse normalization,

```math
\mathrm{tr}Z_H=\frac{5\rho(7900\rho^2+13187\rho+2911)}{144(1+\rho)(1+4\rho)} .
```

The three-ratio check proves this by the same degree bound for $`Z_H/\rho`$. Differentiating the matrix formula gives $`L_u(I+\rho P_\perp)^{-2} L_u^*`$ with strictly positive trace since $`L_u\ne0`$. Thus the axial first moment fixes the ratio uniquely. This does not determine the absolute energy scale.

**Tilted test.** Sample the setting characteristic polynomial along two lines of covectors defined by

```math
k^\sharp=\partial_u+\eta\,\partial_x+h\,\partial_v,\qquad \eta=0,1 .
```

These are slices of the full dispersion relation. In particular the second test varies the longitudinal wavenumber and frequency together. It is not a speed at one fixed spatial angle. Here $`k^2=\eta^2-2h`$ and $`L_{k^\sharp}=L_u+\eta L_x`$. After the universal 24 roots at $`2h=\eta^2`$ are removed, the remaining twelve values $`\eta^2-2h`$, counted with multiplicity, are the eigenvalues of

```math
Z_H(\eta)=\gamma(L_u+\eta L_x)G^{-1}(L_u+\eta L_x)^* .
```

Define $`m_\eta=\mathrm{tr}(Z_{H_2}(\eta)^2)-\mathrm{tr}(Z_H(\eta)^2)`$. With an oriented transverse axis, the calibrated ratio and the known family, the two measurements give

```math
a=\frac{6(\rho+1)m_0}{7\rho^2(\rho+3)},\qquad
b_2=1+\frac{(\rho+1)(4\rho+1)(m_1-m_0)}{32\rho^2(3\rho+1)} .
```

For the second identity repeat the exact polynomial test of section 5 with $`L_{u,0}`$ replaced by $`L_{u,0}+L_x`$. The supports of $`L_{H_j}`$ are unchanged, hence the same degree bounds apply. The script checks the reflection on the five input matrices and performs both interpolation proofs. At $`\rho=1`$ the two opposite choices $`\pm H_2`$ have identical axial spectra but their tilted second moments differ by $128/5$.

Within this circle the two spectral moments therefore recover the whole hidden setting parameter. This takes ideal knowledge of characteristic roots and multiplicities. It does not imply unique reconstruction of general settings, or establish an experimental readout. For backgrounds where the same action loses hyperbolicity see the [expanding solutions](cosmology.md).
