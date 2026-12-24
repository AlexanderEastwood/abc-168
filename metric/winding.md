# The same gravitational history can hide different winding numbers

**Even a continuous record of the whole spacetime metric can miss how the detector twists.** For each finite number of separated regions we can choose a sign independently in each one. All choices give exactly the same gravitational field on a common open time interval. Their gauge fields carry different signs, and even the absolute value of the total winding can differ. The interval can be made arbitrarily long by scaling the preparation.

This uses the [quaternionic Hopf sphere](README.md#1-a-hopf-geometry-in-the-five-levels) in the five joint levels. Both gauge blocks are active. We impose the [Lorentzian Einstein and setting action](beam.md#1-the-coupled-model) with positive $`\kappa,\sigma,\gamma`$ and no cosmological constant. The result is conditional on that choice. It concerns classical information available in different measurements.

## 1. The consistent four-dimensional space of settings

Keep the internal Hermitian form equal to the identity. Take a quaternionic line inside $`\mathbb H^2`$ for the first band, its orthogonal quaternionic line together with one fixed complex spectator for the second. Use a local adapted frame in $`\mathrm{Sp}(2)`$ on the four active levels. The horizontal part of its Maurer–Cartan form and the induced curvatures are

```math
X=\begin{pmatrix}0&-\beta^\dagger\\ \beta&0\end{pmatrix},\qquad
F_2=\beta^\dagger\wedge\beta,\qquad F_3=(\beta\wedge\beta^\dagger)\oplus 0 .
```

Here $`\beta`$ is a quaternion-valued one-form, represented by complex two-by-two matrices. In the [projector chart](README.md#2-what-changes-when-each-connection-gets-its-own-size) it is $`dq/(1+|q|^2)`$. Both scales equal one. The kinetic norm is $`2\mathrm{tr}(\beta^\dagger\beta)=4|\beta|^2`$, so the target has the unit round metric of $S^4$. For the classical bundle construction see [Landi, §5](https://arxiv.org/pdf/math-ph/9812004#page=16). We fix the orientation and trace convention explicitly below.

**Why this solves the full setting equations.** Write the adapted form as $A+X$ with $A$ in the block algebra $`\mathfrak{sp}(1)\oplus\mathfrak{sp}(1)`$. It preserves the horizontal quaternionic four-plane under commutation. For a normal horizontal variation $W$, the kinetic variation pairs $X$ with $dW+[A+X,W]$. The part with $dW+[A,W]$ is orthogonal. The contracted $[X,W]$ term vanishes by skew-adjointness of commutation by $X$ and symmetry of the spacetime contraction.

For the gauge term the variation modulo a frame change pairs $`D_\mu F^{\mu\nu}`$ with $`B(W,X_\nu)`$, where $B$ is the target curvature. The former lies in the same two quaternionic block algebras. Hermitian variations give zero mixed curvature with $X$. For skew normal variations the pairing of $`-\pi[W,X_\nu]`$ with a block generator $Z$ vanishes since $`[X_\nu,Z]`$ is tangent. Here $`\pi`$ projects onto the skew block algebra. The [optional phase](../geometry/local.md) also contributes zero since the reference metric block is the identity and $df=0$ there. This checks the discarded variations, including spectator directions. A solution of the restricted system is a solution of all 36 setting equations.

## 2. Which part of the curvature does gravity see?

For unit tangent coordinates identify $`\beta(x)=x/2`$ with $x$ a quaternion in the basis $1,i,j,k$. On real bivectors $a,b$ in this oriented tangent space, the two curvature maps have Gram forms

```math
\langle B_2(a),B_2(b)\rangle=\tfrac12\langle a,(1-*)b\rangle,\qquad
\langle B_3(a),B_3(b)\rangle=\tfrac12\langle a,(1+*)b\rangle .
```

The gauge product is $`-\mathrm{tr}(UV)`$ and the star is on the **target**. These identities follow on the six coordinate bivectors by quaternion multiplication. For instance $`B_2(1,i)=i/2`$, $`B_2(j,k)=-i/2`$. If $`\Phi`$ is the spacetime map to the unit sphere, the corresponding four-forms are

```math
\mathrm{tr}(F_2\wedge F_2)=3\Phi^*\mathrm{vol}_{S^4},\qquad
\mathrm{tr}(F_3\wedge F_3)=-3\Phi^*\mathrm{vol}_{S^4}.
```

Their sum vanishes identically. Each separately can be nonzero. The orientation is positive in the chart $1,i,j,k$, and our signed integral uses $`+1/(8\pi^2)`$ times the trace.

A general algebra fact explains why the sign disappears. Two symmetric forms on bivectors agree on squares of all simple bivectors precisely when they differ by a four-form. For the difference $C$, polarize $`C(x\wedge y,x\wedge y)=0`$ in $y$, obtaining $`C(x\wedge y,x\wedge z)=0`$. Polarizing in $x$ now gives antisymmetry between arguments one and three. Together with the pair antisymmetries this gives full alternation. The converse follows by repetition of arguments. Compare the [four-form modification of curvature operators](https://arxiv.org/pdf/1403.2117#page=2).

A four-form drops out of the spacetime contractions in the action and the stress. This statement applies to Gram forms of the curvature **throughout the chosen target**. It leaves the action identical as a functional, hence also the equations obtained by variation. For the Hopf pair the two blocks give equal gauge stresses separately and their sum uses the ordinary bivector metric. In terms of $`Q_{\mu\nu}=\langle\partial_\mu\Phi,\partial_\nu\Phi\rangle`$ and $M=g^{-1}Q$, the reduced matter Lagrangian is

```math
-\frac{\sigma}{2}\mathrm{tr}M
-\frac{\gamma}{4}\left[(\mathrm{tr}M)^2-\mathrm{tr}(M^2)\right] .
```

This is a sigma model with a Skyrme term. Every round-sphere isometry preserves the reduced field equations and stress, including reflections. The reflections reverse both displayed trace four-forms. This symmetry of solutions in the selected sector is sufficient even if the transformation does not preserve the full setting space.

**Regularity.** For unit Hopf tangent $X$, the full operator $`W\mapsto B(W,X)`$ has norm one. Rotate the lower block of $X$ to $`\binom{I_2/2}{0}`$. For a skew horizontal variation with lower block $`\binom{C}{h}`$, the squared output norm is $`2\|\mathrm{skew}\,C\|_F^2+\|h\|^2/2`$, compared to input norm $`2\|C\|_F^2+2\|h\|^2`$. Hermitian inputs vanish. Thus $`\gamma|\partial_T\Phi|^2<\sigma`$ guarantees [local causal evolution](characteristics.md#2-a-sufficient-condition-for-causal-evolution) even under perturbations outside the sphere.

## 3. Independent signs on a closed spatial slice

Take a round spatial $S^3$ of radius $A$ with zero extrinsic curvature. Set $`\Phi`$ equal to the north pole everywhere and prescribe the future unit normal derivative $`\partial_T\Phi=V n(x)`$, where

```math
n:S^3\longrightarrow S^3\subset T_{\rm north}S^4,\qquad
V=\frac1A\sqrt{\frac6{\kappa\sigma}} .
```

The spatial gradients and $F$ are initially zero. The Hamiltonian constraint is exactly $`6/A^2=\kappa\sigma V^2`$ and momentum vanishes. Take $A$ large enough for the strict observer test.

Choose finitely many disjoint spatial balls separated by positive angular distances. Use a smooth map of degree one on each ball, equal to a fixed $`n_0`$ in a collar and outside. For example use geodesic polar coordinates $`(s,\omega)`$ and $`(\cos\psi(s),\sin\psi(s)\omega)`$, with $`\psi`$ decreasing from $`\pi`$ to zero, linear near zero and identically zero near the boundary. Choose the angular orientation to give positive degree. On any selection of the balls reflect $n$ by an orthogonal map fixing $`n_0`$ and reversing orientation. Each sign change is smooth and changes the degree contribution from $+1$ to $-1$.

Each such reflection extends to a sphere isometry fixing the north pole. Before signals from two balls can meet, each point has a past domain on the initial slice containing at most one changed region. On that domain the data agree up to a **single constant** target isometry. Uniqueness and finite propagation for the reduced system give common spacetime metrics in common coordinates. The solutions glue across the collars because the unperturbed data there lie in the fixed direction. Equivalently, use a common harmonic gauge first and then the same Gaussian observers. The reduced equations are locally hyperbolic by restriction of the positive principal matrices in the observer test.

For every fixed finite arrangement the duration can grow proportionally to $A$. Write $`g=A^2\widehat g`$ and use proper time divided by $A$. The dimensionless initial data are fixed, and only the quartic coefficient changes to $`\gamma/A^2`$. The strict energy estimates for the first-order evolution are uniform near the limit at zero quartic coefficient, where the ordinary wave map equations apply. Smooth data on the compact sphere therefore give a common short dimensionless interval. Shrink it so the light cones stay separated between balls, using continuity of the metric from the unit round initial geometry. This dilation increases the size of the experiment and weakens the local signal. It gives no indefinite protection after contact. In the [collision experiment](collision.md), a pair of nearby gravitational measurements recovers every relative orientation shortly after the waves overlap.

## 4. A gauge measurement sees the missing integer

A [closed cosmological solution](crossing.md) also gives a complete signed unit of the spacetime integral between constant maps.

On the initial slice define a coarse electric derivative one-form $e$ by

```math
e(Y)=(D_T F_2)(T,Y)
```

for spatial $Y$, with spacetime and gauge derivatives included. Differentiating $`B_2(\partial_T\Phi,\partial_Y\Phi)`$ at zero spatial gradient gives exactly

```math
e=\frac{V^2}{2}\bar n\,dn,\qquad
\deg n=-\frac{1}{3\pi^2 V^6}\int_{S^3}\mathrm{tr}(e\wedge e\wedge e).
```

Indeed $n$ is a unit quaternion and $`\mathrm{tr}(ijk)=-2`$. The first expression is in a parallel initial frame, while the integral is independent of gauge. This is the usual unit-quaternion degree formula, with the trace convention in [Battye and Sutcliffe, equation 1.2](https://arxiv.org/pdf/hep-th/0103026#page=3). Once a parallel frame and one value of $n$ are fixed, integrating $dn=2ne/V^2$ recovers the whole direction field.

An alternative uses the curvature at small positive proper time $t$. In target normal coordinates $`\Phi(t,x)=t V n(x)+O(t^2)`$ at fixed $A$. The pullback volume starts with $`t^3 V^4 dt\wedge n^*\mathrm{vol}_{S^3}`$. Consequently

```math
\frac1{8\pi^2}\int_{[0,t]\times S^3}\mathrm{tr}(F_2\wedge F_2)
=\frac3{16}(Vt)^4\deg n+O(t^5).
```

This short-time integral need not be an integer. The integer belongs to the initial direction map. With two balls one can obtain degrees zero and two at identical gravitational histories. Even reversing the overall spatial orientation cannot identify their absolute degrees. Block frame changes conjugate the curvatures and preserve the traces. The comparison uses the specified initial slice.

## 5. A finite change of the apparatus also reads the directions

For a second experiment start at the same setting with adapted frame $G=I$. Give its initial horizontal velocity the extra Hermitian part $wD$, where $`w\ne0`$ is constant and $`D=\mathrm{diag}(3,3,-2,-2,-2)`$. The skew part $X$ still represents $V n$ and has lower-left block $`\beta_T`$. This experiment changes the initial data. Use $`K=\nu h_{\rm space}`$ with $`\nu^2=5\kappa\sigma w^2`$ to supply the additional energy $`15\sigma w^2`$. Indeed the extrinsic contribution to the scalar constraint is $`6\nu^2`$. The gauge curvature and spatial gradients still vanish on the slice. The strict observer test on this initial slice is unchanged for every finite $w$. Indeed $B(W,D)=0$ for any variation, since a commutator with $D$ has zero block diagonal and $df=0$ at rest. To retain the uniform duration argument under dilation, hold $Aw$ fixed.

Use Gaussian time and horizontal temporal gauge. With $`Z=G^{-1}\partial_t G=X+wD`$ initially, the local setting equation on this slice is

```math
\partial_t Z=[Z^\dagger,Z]-\theta Z,\qquad
\theta=\partial_t\log\sqrt{\det h_{\rm space}}.
```

To see this, vary the kinetic term by $`\partial_t W+[Z,W]`$ and integrate by parts. The commutator gives $`[Z^\dagger,Z]`$, which is horizontal. Spatial second derivatives of the initial setting are zero. In the composite gauge variation the spatial $`L_i`$ vanish and the remaining source is a spatial derivative of the initially zero electric curvature. Thus it contributes zero.

The laboratory internal metric is $`h_{\rm int}=(G^{-1})^\dagger G^{-1}`$. Differentiation twice at the initial point gives

```math
\partial_t^2 h_{\rm int}
=-\partial_t Z^\dagger-\partial_t Z+(Z^\dagger)^2+Z^2+2Z^\dagger Z .
```

Its fine-by-coarse block is $`2w[X,D]_{32}=10w\beta_T`$, since $`[Z^\dagger,Z]=-2w[X,D]`$. Here the subscript denotes the three-by-two block. Thus a measurement of the internal metric acceleration in the fixed laboratory frame recovers the velocity directions directly. This last readout assumes additional control and access to the apparatus. It is outside the original passive gravitational observation.

In particular, the measured three-by-two matrix $`W=(\partial_t^2 h_{\rm int})_{32}/(5wV)`$ has active block $n$ and zero spectator row. In the initial laboratory frame, $`-\int\mathrm{tr}[(W^\dagger dW)^3]/(24\pi^2)`$ gives the same degree, without having to name quaternionic axes.

**The driven comparisons can still hide the signs from gravity.** There is a larger consistent sector containing these velocities. Use frames $`\mathrm{diag}(e^s B,e^{-4s})`$ with $B$ an invertible two-by-two quaternionic matrix of complex determinant one. Its Lie algebra is adjoint-closed, the vertical projection stays in the two quaternionic block algebras and the upper metric block is scalar. Thus the extra phase curvature is zero. In the kinetic variation the adjoint bracket of any two subalgebra elements stays inside, and in the curvature variation the block generators act within the subalgebra. As in section 1 all normal variations vanish.

Let $J$ exchange the two active quaternionic levels. The map $`(B,s)\mapsto(J(B^\dagger)^{-1}J,s)`$ preserves the horizontal kinetic metric and exchanges the two active block curvatures. Indeed its differential on the active Maurer–Cartan form is negative adjoint followed by exchange, preserving the horizontal and vertical spaces. On initial skew velocities it sends $n$ to $`-\bar n`$. It fixes $D$, since

```math
D=\tfrac12\mathrm{diag}(1,1,1,1,-4)+\tfrac52\mathrm{diag}(1,1,-1,-1,0).
```

The first summand is in the unchanged scale direction. Combining this reflection with block quaternionic unit rotations, which act by left and right multiplication on $n$, gives any required reflection fixing $`n_0`$. Local uniqueness gives identical gravitational histories **between driven sign choices** up to the same separation condition. No equality with the undriven metric is needed.

## 6. Checks

Run `python3 -I -B metric/check_winding.py`. The [script](check_winding.py) checks the normal cancellations across the 36-dimensional setting tangent, the observer norm, all 512 block pairings, the two trace densities, the initial triple product and the kinetic cross coefficient. See the [recorded results](winding_results.txt). The local evolution and the domain argument are analytic. The calculations do not single out the Hopf family from the arithmetic or derive the Einstein action.
