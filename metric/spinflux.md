# Does conservation of spinor probability fix a clock?

**A conditional answer.** For a single massless Weyl field, conservation on every local solution severely restricts even a nonlinear pointwise rule for counting the signal. With a fixed calibration and one particular coupling it pins down the physical metric up to a constant. Allow a different calibration or use the Hermitian kinetic action below, and the clock ambiguity returns.

Assume the [pulse test](conformalphase.md) and a connected local patch where the Weyl curvature is nonzero somewhere. Its canonical metric $h$ is then real and satisfies $`\mathrm{Ric}(h)=3h`$ in our units. We ask if physical clocks follow a metric $g$ in the same conformal class,

```math
 h=e^{2\omega}g .
```

The [anisotropic example](realscale.md) shows why this question matters. We introduce ordinary spacetime spinors of $`\mathrm{Spin}(1,3)`$ as test fields, neglecting backreaction. The internal spinors in the arithmetic model have no assumed identification with them. This is a classical wave calculation with a probability-current interpretation.

## 1. What the two clocks count

Use signature $(-,+,+,+)$ and paired orthonormal frames. Identify spinor components in these frames. Choose the chirality with matrices $`\sigma^a=(I,\sigma_1,\sigma_2,\sigma_3)`$ in a local laboratory frame, with the three Pauli matrices. The other chirality reverses the spatial signs. Thus

```math
 \sigma_h^\mu=e^{-\omega}\sigma_g^\mu,\qquad
 j_g^\mu=\psi^\dagger\sigma_g^\mu\psi,\qquad
 j_h^\mu=e^{-\omega}j_g^\mu .
```

Here $`j_g`$ is future null for nonzero $`\psi`$. For example its frame components for $`\psi=(u,v)^{\mathsf T}`$ are

```math
 (|u|^2+|v|^2,\ 2\,\mathrm{Re}(\bar u v),\ 2\,\mathrm{Im}(\bar u v),\ |u|^2-|v|^2).
```

Use the spin connection of $h$ supplied by the field, choosing its conjugate if needed for this chirality. The first proposed propagation rule is

```math
 D_{g,A}\psi=0,\qquad
 D_{g,A}=\sigma_g^\mu\nabla_\mu^h=e^\omega D_h .
```

This choice specifies the equation directly. For the compatible Weyl equation $`D_h\psi=0`$ one has $`\mathrm{div}_h j_h=0`$ by differentiating the bilinear and using compatibility of the spin connection. Since $`\mathrm{vol}_h=e^{4\omega}\mathrm{vol}_g`$, the same components yield

```math
 \boxed{\mathrm{div}_g j_g=-3\,d\omega(j_g).}
```

For a general complex-linear term of order zero write the equation as $`(D_{g,A}+\sigma_g(b))\psi=0`$, with $`\sigma_g(b)=\sigma_g^\mu b_\mu`$. Every complex two-by-two matrix in this frame has this form, with a complex covector $b$. The same calculation, adding the equation and its conjugate in the divergence, gives

```math
 \mathrm{div}_g j_g=-(3d\omega+2\,\mathrm{Re}\,b)(j_g).
```

## 2. What if the detector uses a nonlinear rule?

Suppose a real vector current $`J(x,\psi)`$ depends smoothly on the event and the spinor value, with no derivatives of the spinor. Arbitrary smooth background dependence is allowed. Require $J(x,0)=0$, a nonnegative time component, and $`\mathrm{div}_g J=0`$ for **every local solution** of this one-field equation. Then, for a nontrivial current,

```math
 \boxed{J=c(x)j_g,\qquad c>0,\qquad d\log c=3d\omega+2\,\mathrm{Re}\,b.}
```

No assumption of quadratic dependence on $`\psi`$ or rotational symmetry of the detector is needed. Conversely every such $c$ works.

**Proof.** At one event choose a laboratory frame adapted to a spacelike initial surface. Smooth initial data allow arbitrary $`\psi`$ and three spatial first derivatives there. Indeed the principal matrices are Hermitian with identity time coefficient and positive symbol on the appropriate timelike covectors. Apply [Bär's Cauchy existence theorem, 5.6](https://arxiv.org/pdf/1310.0738#page=23) on a small globally hyperbolic neighborhood with the spin bundle locally trivialized. The initial values can be prescribed by a smooth function times a cutoff. The equation fixes the time derivative.

View the spinor as four **real** components $y$ and let $`S_i`$ be the corresponding real matrices of the Pauli operators. In these coordinates $`\partial_0 y=-\sum_i S_i\partial_i y`$ plus terms depending only on $x,y$. Use this to expand the divergence. Independence of the three spatial gradients forces the row derivatives

```math
 d_y J^i=(d_y J^0) S_i .
```

Each $`S_i`$ is real symmetric. Therefore if $H$ is the real Hessian of $J^0$ in $y$, symmetry of the Hessians $`H S_i`$ of $J^i$ implies $`H S_i=S_i H`$ for each $i$. Commutation with the product $`S_1S_2S_3`$, which acts by multiplication by $i$, makes $H$ complex linear. A complex two-by-two matrix commuting with the diagonal and exchange Pauli matrices is a complex scalar. Real symmetry then makes $H$ a real scalar matrix.

The scalar cannot depend on $y$. For each coordinate $a$, choose a distinct coordinate $d$. Then $`\partial_a H_{dd}=\partial_d H_{ad}=0`$. Integrating twice, the constant and linear terms disappear because $J^0$ has minimum zero at $y=0$. Thus $`J^0=c(x)y^{\mathsf T}y`$. The row identities and the zero value in vacuum give $`J^i=c(x)y^{\mathsf T}S_i y`$. Substitution in Section 1 yields

```math
 [dc-c(3d\omega+2\,\mathrm{Re}\,b)](j_g)=0 .
```

All future null directions occur and span the tangent space. Hence the bracket vanishes. Along curves this gives a scalar linear equation, so on our connected patch $c$ is either identically zero or everywhere positive. This proves the result.

The theorem concerns pointwise currents of an ordinary complex wave field. It does not classify general quantum measurements, currents with derivative terms, or rules involving additional fields.

## 3. Four local readings and a sharp conditioning bound

For the fixed normalization $c=1$ and the direct propagation rule $b=0$, conserved currents in four independent directions at every event already imply $`d\omega=0`$. Then $g$ differs from $h$ only by a constant and $`\mathrm{Ric}(g)=3e^{2\omega}g`$. One event determines the gradient there only.

In an orthonormal frame normalize each test value to $`j_a=(1,n_a)`$ at the event with $`|n_a|=1`$. Use a constant rescaling of each solution. Normalizing afresh at every nearby point before differentiating would change the test. Set $`w=d\omega`$ and let

```math
 r_a=-\mathrm{div}_g j_a/3=w_0+w_{\mathrm{space}}\cdot n_a .
```

These are divergence readings, requiring derivatives or limiting fluxes in a neighborhood. Four point values of intensities alone would not give them. Fewer than four independent linear measurements cannot reconstruct an arbitrary four-component covector. A regular tetrahedron gives

```math
 w_0=\tfrac14\sum_a r_a,\qquad
 w_{\mathrm{space}}=\tfrac34\sum_a n_a r_a.
```

For equal weights and Euclidean component errors in this frame, this is optimal. The squared smallest singular value of the four-row matrix $L$ with rows $`(1,n_a^{\mathsf T})`$ is at most $4/3$, since its three-dimensional spatial Gram block has trace four. Equality requires this block to be $(4/3)I$ and $`\sum_a n_a=0`$ by positive semidefiniteness of $`L^{\mathsf T}L-(4/3)I`$. Hence the spatial row Gram matrix is $`(4/3)(I-\mathbf 1\mathbf 1^{\mathsf T}/4)`$, exactly the tetrahedron condition. Conversely this geometry attains the bound, with worst-case inverse error amplification $`\sqrt{3}/2`$ for errors in $r$.

Compare [tetrahedral qubit tomography](https://arxiv.org/pdf/quant-ph/0405084#page=8). Here the unknown is a spacetime covector. The [single-record ABC test](spinrays.md) and [shared steering calculation](raymemory.md) separately ask how directions could be labeled and updated.

## 4. Two ways the inference fails

**Change the calibration.** With $b=0$, the conserved current uses $`c=C e^{3\omega}`$ for a positive constant $C$. This works for every proposed $g$. The flux form obtained by contracting $`e^{3\omega}j_g`$ into $`\mathrm{vol}_g`$ is precisely that of $`j_h`$ in $`\mathrm{vol}_h`$. Moreover an arbitrary purely imaginary $b$ never appears in the divergence. Conservation does not demand a nonzero phase connection or give its dynamics.

**Change the coupling.** The [massless conformal transformation law, equations (8)–(10)](https://arxiv.org/pdf/1009.2064#page=6) gives, on either chirality,

```math
 D_{g,A}=e^\omega D_h
 =e^{-3\omega/2}D_g e^{3\omega/2}
 =D_g+\tfrac32\sigma_g(d\omega).
```

The coefficient can also be checked directly in a $g$-orthonormal frame. Take Clifford matrices with $`\{\gamma^a,\gamma^b\}=-2\eta^{ab}I`$ and $`\eta=\mathrm{diag}(-1,1,1,1)`$. The change of the orthonormal connection coefficients in paired frames is $`\delta\omega_{abc}=\eta_{ab}\partial_c\omega-\eta_{ac}\partial_b\omega`$ with derivative index first. Its spin lift changes the derivative by $`-[\gamma_a,\gamma^b]\partial_b\omega/4`$. Contracting with $`\gamma^a`$ gives $`3\gamma^b\partial_b\omega/2`$ and the chosen chiral block gives the displayed term.

Choosing $`b=-3d\omega/2`$ therefore restores the ordinary compatible equation of $g$, with conserved $`j_g`$ for arbitrary $`\omega`$. There is a natural way this cancellation occurs. Take the [Hermitian kinetic combination, compare equation (7)](https://arxiv.org/pdf/hep-th/0507253#page=4), using the clock volume and the independent spin connection as specified here.

```math
 S=\frac i2\int \left[
 \psi^\dagger D_{g,A}\psi-(D_{g,A}\psi)^\dagger\psi
 \right]\mathrm{vol}_g .
```

The term $`\tfrac32\sigma_g(d\omega)`$ is Hermitian and cancels identically between the two terms. Thus the action equals that for $`D_g`$. Integration by parts for compactly supported variations gives $`D_g\psi=0`$ by compatibility. This argument is restricted to the conformally related Levi-Civita connections above.

The direct equation with $b=0$ and the Hermitian variational prescription with clock volume make different assumptions. Conservation singles out a clock only after specifying the normalization and coupling. It supplies neither assumption by itself.

Run [the exact checks](check_spinflux.py) for the [results](spinflux_results.txt). They cover the current algebra, scalar Hessian, four directions and calibration. The argument for general smooth readouts uses the freedom to vary initial data.
