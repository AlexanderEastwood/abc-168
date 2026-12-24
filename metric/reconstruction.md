# Can the internal curvature determine an Einstein metric?

**It can define a light cone in more than one way. The detector waves do not force any of those choices to obey Einstein's equation.** We give two explicit choices with different cones, then prove a restriction covering *every* smooth pointwise metric rule built from the measured curvature alone. The proof works away from zero curvature, so dividing by a nonzero curvature invariant does not get around it.

Here is the operational distinction. Two allowed detector histories can agree at one event on the field, its first derivatives, the proposed metric and its first derivatives. They can even agree that the vacuum gauge equation holds there. Yet they can give different trace-free Ricci tensors. A rule claiming to infer gravity from these data has to explain what extra dynamics distinguish the histories.

## 1. Data and scope

Use the [two five-level comparison laws](../geometry/local.md), with any fixed phase coefficient $c$, and the [unconstrained setting wave equation](../geometry/README.md#4-putting-the-geometry-in-motion) on Minkowski space with $`\eta=\mathrm{diag}(-1,1,1,1)`$. Write $q$ for the 36 settings, $`X_\mu=\partial_\mu q`$, and $B$ for the curvature two-form of the chosen comparison on the space of settings. The measured field at a spacetime event is

```math
F_{\mu\nu}=B_q(X_\mu,X_\nu).
```

It takes values in the 12-dimensional Lie algebra of $`S(U(2)\times U(3))`$. In a local frame this is a list of 72 real entries. The setting dynamics already have a causal cone from $`\eta`$. The question here is whether a second, gravitational metric can be inferred from $F$ and automatically satisfy a gravitational field equation.

The natural candidates are invariant under changes of the internal frame. The obstruction below even allows an arbitrary fixed local section over setting space pulled back by $q$. A frame chosen separately using derivatives of each solution could introduce extra inputs. No spacetime symmetry, coordinate covariance or internal invariance of the proposed formula is needed until the last corollary.

## 2. A positive construction and its ambiguity

### What the coarse block can give

The traceless part of the two-by-two block has three real two-form coefficients $B^1,B^2,B^3$ in an orthonormal anti-Hermitian basis. Here superscripts label these spacetime forms, distinct from the setting curvature $B$. Use the inner product $`-\mathrm{tr}(XY)/2`$ on the traceless anti-Hermitian blocks. An internal frame rotation acts on the triple by a proper orthogonal transformation.

If the wedge pairing on the triple is positive definite in the chosen orientation, it gives a Riemannian conformal class in which the three forms are self-dual. This is the [definite connection construction](https://arxiv.org/pdf/1312.2831#page=3). One convention for the cubic Urbantke tensor density is

```math
U_{\mu\nu}=\frac1{12}\epsilon_{abc}\epsilon^{\alpha\beta\gamma\delta}
B^a_{\mu\alpha}B^b_{\beta\gamma}B^c_{\delta\nu}.
```

The conformal class still needs a scale. For this example choose the positive representative $h$ with volume $`\frac16\sum_a B^a\wedge B^a`$. This is a normalization choice.

Write $`ij=dx^i\wedge dx^j`$. In oriented coordinates take

```math
(B^1,B^2,B^3)=(01+23,\ 02+31,\ 03+12).
```

The cubic tensor has matrix $`I_4`$ in these coordinates, and our normalized $h$ is Euclidean. Changing just the last plus sign to a minus gives the cubic matrix $`\mathrm{diag}(1,-1,-1,1)`$ of split signature. A real triple of this type cannot itself produce a Lorentzian self-dual three-plane. The Lorentzian Hodge star squares to $-1$ on real two-forms. See [the Urbantke signature discussion](https://arxiv.org/pdf/1610.02343#page=8) and [Krasnov's complex connection and reality conditions](https://arxiv.org/pdf/1103.4498#page=1).

### The fine block allows a Lorentzian choice

Keep the positive coarse triple. Let $C^a$ be the eight two-form coefficients of the traceless fine block in an orthonormal basis. Build the covariant symmetric tensor

```math
S_{\mu\nu}=\sum_{a=1}^8 C^a_{\mu\rho}h^{\rho\sigma}C^a_{\nu\sigma}.
```

For any simple eigenvalue of $h^{-1}S$ take an $h$-unit eigenvector $n$ and set

```math
g_n=h-2\,n^\flat\otimes n^\flat,\qquad n^\flat=h(n,\cdot).
```

This reflects the sign along a line. It gives one negative and three positive eigenvalues without choosing the sign of $n$. The projector onto a simple eigenspace is smooth locally. Both the largest and smallest simple eigenvalues give valid rules with the same block symmetry. Neither rule establishes a future direction.

For example, put $`(C^1,C^2,C^3)=(3\cdot01,2\cdot02,03)`$ and set the other components and central curvature to zero. Then $h^{-1}S$ has eigenvalues $(14,9,4,1)$ in coordinate order. The two prescriptions give

```math
g_{\max}=\mathrm{diag}(-1,1,1,1),\qquad
g_{\min}=\mathrm{diag}(1,1,1,-1).
```

The covector $(1,1,0,0)$ is null for the first and has squared length two for the second. The [curvature theorem](../geometry/README.md) ensures that these same input tensors occur at a point of a detector solution. The example respects the joint internal symmetry and changes no transport gate. It demonstrates the freedom of a readout prescription. It does not show that any particle follows either inferred cone.

## 3. A local obstruction to automatic Einstein dynamics

**Theorem.** Let $`\mathcal G`$ be a twice continuously differentiable function of the full 72-component $F$, on any nonempty open domain, taking values in nondegenerate real symmetric four-by-four matrices. Suppose that on **every** local detector wave solution in this domain the metric $`g=\mathcal G(F)`$ satisfies

```math
\mathrm{Ric}(g)-\tfrac14 R(g)g
=\mathcal T(q,\partial q,\partial^2q).
```

The right-hand side is a fixed rule with no dependence on derivatives above second order after all substitutions. Then $`\mathcal G`$ is constant on each connected component of its domain.

This includes a proposed vacuum Einstein metric with any cosmological constant. It also covers the trace-free part of an Einstein equation with ordinary algebraic gauge-field stress. Quantities such as $`F,DF,g,\partial g`$ use at most two derivatives of $q$ here. The result does not cover an independent gravitational field, feedback that changes the setting equations, a metric using additional inputs, or a restricted set of solutions. Sources containing $D^2F$ generally exceed the allowed derivative order. A locally constant metric is flat, so its source must vanish on all the solutions in the hypothesis.

### Step A. A rank test in three null directions

Work at the resting target value $`h_{\rm internal}=I`$, $`P=P_0`$. The extra phase contributes zero to $B$ there for all $c$. Use the [same four tangents](../geometry/check_geometry.py) $`X_*`$ that give zero measured curvature. For a covector $k$ and a setting tangent $v$, write the curvature response to $`\delta X_\mu=k_\mu v`$ as

```math
R_X(k,v)_{\mu\nu}
=k_\mu B(v,X_\nu)-k_\nu B(v,X_\mu).
```

Take the three covectors

```math
(1,1,0,0),\qquad(1,0,1,0),\qquad(1,0,0,1).
```

They are null for $`\eta`$, and span the annihilator of the spacelike vector $`w_*=(1,-1,-1,-1)`$. The [certificate](check_reconstruction.py) restricts the earlier curvature derivative to these three directions and all 36 choices of basis tangent $v$. Its 108 columns still have rank **72**. The same $`X_*`$ has rank **240** for the change of the first covariant derivatives of $F$ under the allowed setting Hessians.

Both maximal ranks persist near $`X_*`$. The derivative of the quadratic map $`X\mapsto F`$ is onto there. Its image from this neighborhood contains a ball about zero. For an arbitrary desired $F$ realize $t^2 F$ in that ball and scale the tangents by $1/t$ with $t>0$. Both derivative tests scale linearly and retain their ranks. Thus every desired field value has a realization with these two rank properties. The [first-derivative argument](../geometry/current.md) then lets us choose any $DF$ consistent with Bianchi, including $DF=0$. Fix these setting derivatives through order two from now on.

### Step B. Two solutions that share all those data

For an arbitrary $`\eta`$-null covector $k$ and setting tangent $v$, compare two solutions whose third coordinate derivatives of $q$ differ at the event by

```math
\delta q^a_{,\lambda\rho\mu}=v^a k_\lambda k_\rho k_\mu .
```

Such solutions exist. Differentiating the wave equation once leaves the difference of the third derivatives symmetric with zero $`\eta`$-trace, since all lower terms agree. This displayed tensor has exactly that property. Prescribe its purely spatial entries and its entries with one time index by changing the cubic initial profile and quadratic initial velocity. The differentiated equation supplies the remaining entries. Local analytic existence then applies, just as for the earlier wave solutions. The amplitude of the change can be chosen arbitrarily by scaling $v$.

The two metrics have the same value and first derivative. Only the derivative of the curvature with respect to $X$ enters their difference at second order,

```math
\delta g_{ij,\lambda\rho}=k_\lambda k_\rho\,L_v(k)_{ij},
\qquad
L_v(k)=d\mathcal G_F[R_X(k,v)].
```

For fixed $v$ this is a linear map from covectors to symmetric matrices. The displayed difference is exact at the event. The nonlinear terms involving lower derivatives cancel.

### Step C. What the Ricci tensor sees

Write $`H=L_v(k)`$, $`\kappa=g^{ab}k_a k_b`$, $`z_i=H_{ij}g^{ja}k_a`$, and $`\tau=g^{ij}H_{ij}`$. Up to an overall sign and factor of two the Ricci difference is

```math
r_{ij}=\kappa H_{ij}+k_i k_j\tau-k_i z_j-k_j z_i .
```

This follows by differentiating the Christoffel symbols. It is the principal symbol of Ricci. The trace-free equation demands that $r$ be a multiple of $g$. Direct contraction gives $`k^i r_{ij}=\frac12 k_j\mathrm{tr}_g r`$, so this multiple must be zero in dimension four for nonzero $k$.

For $`\kappa\ne0`$, solving $r=0$ gives $`H=k\otimes a+a\otimes k`$ with $`a=(z-\tau k/2)/\kappa`$. These are the coordinate directions of the Einstein symbol. See [Reall, Tanahashi and Way, section 3.2](https://arxiv.org/pdf/1406.3379#page=9). In particular $H(w,w)=0$ whenever $k(w)=0$.

If $g$ is not proportional to $`\eta`$, the $`\eta`$-null covectors with $`\kappa\ne0`$ are dense in the $`\eta`$-null cone. Indeed, a quadratic form vanishing on an open part of $(1,n)$ with $`|n|=1`$ vanishes on the entire sphere by analyticity. Comparing $n,-n$ and then diagonalizing its spatial part forces that quadratic form to be proportional to $`\eta^{-1}`$. The vanishing of $H$ on the kernel of $k$ extends by continuity to every nonzero $`\eta`$-null $k$. For $`k_m\to k`$ and $k(w)=0$ choose $y$ with $`k(y)\ne0`$ and approximate $w$ by $`w-k_m(w)y/k_m(y)`$ in $`\ker k_m`$.

**Coincident cones require another argument.** When $g$ is proportional to $`\eta`$, a single null mode can have two physical polarizations. Here, however, the *same linear map* $`L_v`$ must pass the symbol test for every null direction. Define its trace reversal

```math
\overline H_{ij}=H_{ij}-\tfrac12\eta_{ij}\mathrm{tr}_{\eta}H
=N_{ij\ell} k^\ell ,
```

raising $k$ with $`\eta`$. The null equation gives $`k^i\overline H_{ij}=0`$. Each quadratic $`N_{ij\ell}k^i k^\ell`$ therefore vanishes on the null cone and is proportional to the metric quadratic. Hence

```math
N_{ij\ell}+N_{\ell ji}=2\eta_{i\ell}a_j .
```

The tensor $`\eta_{i\ell}a_j+\eta_{j\ell}a_i-\eta_{ij}a_\ell`$ solves this equation. It is unique because the difference would be symmetric in the first two slots and antisymmetric in the first and third, which forces it to vanish by cycling the slots. Undoing trace reversal gives $`H=k\otimes a+a\otimes k`$ once again. The code independently obtains four free coefficients out of 40 by testing nine null directions. This argument does not remove the physical polarizations of an independent gravitational wave.

### Step D. The metric derivative must vanish

For any spacelike $w$ near $`w_*`$, its annihilator has signature $(-++)$ for the background inverse metric. It is spanned by null covectors. For these covectors step C gives

```math
d\mathcal G_F[R_X(k,v)](w,w)=0 .
```

By linearity in $k$ the same holds for every $k$ annihilating $w$. The rank in step A is open under small changes of the three-dimensional annihilator, by choosing a basis continuously. Therefore $`d\mathcal G_F[\delta F](w,w)=0`$ for **every** curvature variation $`\delta F`$ and all $w$ in an open set. A quadratic form vanishing on an open set is zero. Thus $`d\mathcal G_F=0`$. We could start with any $F$ in the domain, proving the theorem.

## 4. What is excluded and what remains possible

For a covariant metric rule using only $F$ and no spacetime background, coordinate dilations require $`\mathcal G(t^2F)=t^2\mathcal G(F)`$ near $t=1$. This contradicts local constancy for a nondegenerate output. If the Minkowski background is supplied and Lorentz covariance required, a constant answer can be a multiple of $`\eta`$. That simply returns the assumed cone.

The proof is local at each $F$. Whenever $`d\mathcal G_F\ne0`$, it gives two detector solutions with the same chosen curvature and first covariant derivatives but different trace-free Ricci tensors. Even imposing the vacuum gauge equation **at that event** cannot resolve this ambiguity. Requiring the gauge equation on an entire neighborhood would be a stronger hypothesis, outside this proof.

There are known ways to obtain Einstein metrics from connections with additional dynamics. For example, [Fine, Krasnov and Panov, theorem 2.6](https://arxiv.org/pdf/1312.2831#page=5) impose a differential equation on a definite connection. That is precisely the kind of extra constraint the freely evolving detector lacks. Our result does not rule out such theories, nonlocal rules, or a metric built from the underlying settings or their derivatives instead of the field alone.

The [first-order classification](first_order.md) admits the setting values and their first derivatives as direct metric inputs while imposing a lower derivative bound on the source. In that larger class a prescribed Einstein geometry can be pulled back using four coordinates, including the four entries of the coarse Hermitian matrix.

## Reproduction

Run **python3 metric/check_reconstruction.py** from the repository root. The [results](reconstruction_results.txt) include the two ranks over two prime fields, the null symbol test, the cubic metrics and the two distinct cones. The arguments for arbitrary fields and all solutions are analytic.
