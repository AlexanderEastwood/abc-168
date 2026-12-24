# Six pulses can hide an angle from every strength

Imagine giving each incoming pulse an internal arrow. We can repeat the experiment as many times as we like, turning up all amplitudes together. A fixed exterior observer measures the same component of curvature on the outgoing light cone. What does the entire response curve tell us about the angles between the arrows?

For the geometrically spaced train below, **five or fewer arrows are determined up to a common orthogonal transformation. Six suffice for an exact ambiguity in three dimensions.** The two lists can disagree by $1/2$ in a pairwise cosine while giving identical readings at every strength. In four dimensions even a continuum of answers can survive. Small known changes in the relative pulse heights can restore uniqueness.

These are theorems about a specific classical measurement with calibrated pulse shapes. We assume the [Einstein action](beam.md#1-the-coupled-model). Neither the number six nor the coupling constants are derived from the arithmetic.

## 1. Where the arrows live

The [five-level settings](../geometry/README.md) contain an exact sector of three massless scalars. Choose an orthonormal basis of real trace-free diagonal matrices with the first two entries equal, using $`\mathrm{tr}(XY)`$ on this space. Use the adapted frame $`\exp(\sum_a \phi_a T_a)`$ for these generators. Their commutators vanish and the upper metric block is scalar, so both the basic gauge curvature and the [optional phase curvature](../geometry/local.md) vanish for arbitrary spacetime dependence of $`\phi`$.

A fourth direction is possible even with that phase. For this version use a different orthonormal basis, obtained by normalizing

```math
J_{13},\quad J_{24},\quad iJ_{13},\quad \mathrm{diag}(1,0,1,0,-2),
\qquad J_{ij}=E_{ij}-E_{ji}.
```

These commute with one another and with each other's adjoints. The skew directions are off block. The upper metric block is $`\mathrm{diag}(e^{-2a}\cosh(2y),1)`$ with $a,y$ the unnormalized coefficients of the diagonal and $`iJ_{13}`$. Both phase functions depend on just its first entry, so their exterior product vanishes. Use real lifts for periodic coordinates.

In both cases $`g^{-1}dg=\sum_a T_a\,d\phi_a`$ is horizontal and the setting metric is Euclidean there. For any frame variation with $`g^{-1}\delta g=Z`$, the variation of the form is $dZ+[g^{-1}dg,Z]$. The bracket pairs to zero with the generators by the adjoint commutation relations, using the real Frobenius product. The vertical part also pairs to zero. Thus the **full** setting variation is stationary when $`\Box_g\phi_a=0`$ for all components. The curvature-squared variation vanishes at zero curvature. Here $`\Box_g`$ uses the spacetime metric. With $`\alpha=\kappa\sigma`$ the gravitational equation is $`\mathrm{Ric}=\alpha\sum_a d\phi_a\otimes d\phi_a`$.

An orthogonal mixing of these scalar solutions preserves their gravitational stress. We infer only the Gram matrix $`G_{ij}=n_i\cdot n_j`$ of unit directions $`n_i`$ in $`\mathbb R^d`$. This exactly specifies the list up to a common element of $O(d)$ by isometry of their spans. We do not identify every such mixing with an internal gauge transformation of the full theory.

## 2. The measurement

Use the [outgoing cone normalization](echo.md#2-exact-transfer-on-one-cone), with $R=V/2=r$, $`A=-2R_U`$, metric factor $P$ and unit observer $T$ at fixed area radius beyond every pulse. Take smooth nonzero nonnegative templates $`p_i`$ in ordered disjoint annuli away from zero. The prepared field on the cone is

```math
\phi=\epsilon\sum_{i=0}^{N-1}p_i(r)n_i,\qquad
\lambda=\alpha\epsilon^2/2,\qquad H(r)=\int_0^r s\sum_i p_i'(s)^2 ds.
```

By disjointness $`|\phi'|^2`$ is independent of the arrows. Therefore $`P=e^{\lambda H}`$, $A$ and the mass are common. The characteristic equations in [Luk and Oh, equations 2.5–2.8](https://arxiv.org/pdf/1402.2984#page=6) extend by adding the scalar stresses and using the same wave equation componentwise. The previous cone integration gives

```math
Y=\frac{r^2 PA}{\alpha\epsilon^2}\mathrm{Ric}(T,T)
=\left|\sum_i C_i n_i\right|^2,\qquad
C_i=\frac{\lambda}{2}\int_0^\infty s H'(s)e^{\lambda H(s)}
Q_i(s)\,ds,\quad Q_i(s)=\int_s^\infty p_i(x)\frac{dx}{x^2}.
```

Equivalently the integrand before $`Q_i`$ is $`s^2\sum_j p_j'(s)^2 e^{\lambda H(s)}`$. The data for the entire experiment are the values of $Y$ as only $`\epsilon`$ changes. This uses the same retarded instant for every preparation. Moving the observer farther out on this cone supplies the same normalized number.

## 3. Exactly which combinations are missed?

Fix $`p_i(r)=p_*(r/q^i)`$ with support of $`p_*`$ in $[a,b]$ and $q>b/a$. Put $z=1/q$, $`h=\int s p_*'(s)^2ds`$ and $`t=e^{\lambda h}`$. The [single-bump calculation](echo.md#3-a-single-reading-with-a-decoder) gives

```math
C_i=C_0t^i+L\frac{t^i-z^i}{qt-1},\qquad
d(t)=\frac{L}{(qt-1)C_0+L},\qquad v(t)=(1,t,\ldots,t^{N-1})^\top .
```

Here $`C_0,L`$ are positive functions of the strength from that calculation. Thus the coefficient vector is a known positive multiple of $v(t)-d(t)v(z)$.

**Kernel theorem.** Two lists with Gram difference $W$ agree on an open strength interval if and only if

```math
Wv(z)=0,\qquad v(t)^\top W v(t)\equiv0.
```

Consequently they agree at every strength. The second condition means each anti-diagonal sum vanishes.

To prove necessity, divide the data difference by the known squared multiplier. This gives a polynomial in $t,d(t)$ which vanishes on the interval and hence for all $t>1$ by real analyticity. There is no nontrivial polynomial relation between these functions. Indeed $`C_0/L`$ is the average of $`Q_0(s)/Q_0(0)`$ with weight $`s^2p_*'(s)^2e^{\lambda H(s)}`$ on the first support. As $`\lambda`$ increases, the weight concentrates at values of $H$ arbitrarily close to $h$. There $`Q_0`$ tends to zero since the bump must be zero after its last variation. Hence $`C_0/L\to0`$. For every $`\eta>0`$, restricting to a fixed positive-measure piece with $`H/h>1-\eta/2`$, nonzero slope and positive remaining integral also gives $`t^\eta C_0/L\to\infty`$.

It follows that $td(t)$ diverges but is $`o(t^\eta)`$ for every $`\eta>0`$. In any proposed relation $`\sum_j a_j(t)d(t)^j=0`$ with polynomial coefficients, take the largest $`\deg a_j-j`$, then the largest $j$ among those tied. Its leading term dominates all others. This contradiction proves independence. In particular the constant and linear coefficients of the data difference must vanish separately, proving the theorem. Sufficiency is immediate.

**Counting.** Multiply $`W_{ij}`$ by $z^{i+j}$ to convert the weighted rows to ordinary zero row sums while preserving the anti-diagonal test. The diagonal is zero. For five arrows the anti-diagonals leave only the following possible entries of the rescaled upper triangle, indexed from zero,

```math
W'_{03}=-W'_{12}=a_1,\quad W'_{04}=-W'_{13}=a_2,\quad W'_{14}=-W'_{23}=a_3 .
```

The row sums force all three to vanish. Smaller lists can be padded with zeros. For $`N\ge5`$ the $2N-3$ anti-diagonal constraints are independent. The row sums then have zero total and zero first moment. Their rank is exactly $N-2$ because on five successive indices the preceding calculation gives rank three, spanning all second differences on those indices. Sliding that window generates the whole zero-moment space. The dimension of the linear kernel on off-diagonal entries is therefore

```math
\binom N2-(2N-3)-(N-2)=\frac{(N-2)(N-5)}2 .
```

This dimension alone does not guarantee physically realizable Gram matrices of small rank.

## 4. Explicit six-arrow counterexample

Use complex numbers for the first two coordinates and append a third real coordinate. For either sign take the coefficients $`w_i`$ of

```math
Z_\pm(t)=(1\pm i t^3)(b_0+b_1t+b_2t^2),\qquad
b_1=1/2,\quad b_2=i/2,\quad b_0=-zb_1-z^2b_2.
```

Set $`n_i=(\Re w_i,\Im w_i,\sqrt{1-|w_i|^2})`$. The third coordinates are identical for both lists. For real $t$ the two polynomials have identical moduli and both vanish at $z$. Hence the transverse part of the measured sum has identical length for every strength, and the axial part agrees exactly. Yet $`n_1\cdot n_5`$ changes by $1/2$. No global orthogonal transformation identifies the lists.

Both transverse coefficients at indices 1 and 2 and their common axial completions are unchanged. A larger family comes from replacing the first factor by $`\prod_{j=0}^{k-1}(1+i\sigma_j t^{3\cdot2^j})`$, with independent $`\sigma_j=\pm1`$. Disjoint three-coefficient blocks keep each modulus fixed. The $2^k$ lists of length $`3\cdot2^k`$ have distinct Gram matrices. Pair index 1 with index $`2+3\cdot2^j`$ to read each sign from the Gram matrix. This is related to the familiar [ambiguity of recovering a signal from its modulus](https://arxiv.org/abs/2103.05937). The coefficient length and projection constraints here are additional. Appending any identical unit vectors to a six-arrow pair need not preserve equality because of cross terms. For arbitrary $N>6$ one can append the common axial unit vector, which does preserve it.

## 5. Can a continuous family remain hidden?

**In up to three dimensions every fiber is finite** after quotienting by global orthogonal transformations. Here is a useful argument that also covers a zero weighted resultant. Fix the diagonal and the polynomial $`v(t)^\top Gv(t)`$ and complexify the symmetric rank-at-most-three matrices. If this algebraic set were unbounded, normalize an unbounded sequence and pass to a limit. It would give a nonzero complex symmetric matrix of rank at most three with zero diagonal and all anti-diagonal sums zero.

Factor that limit as $`W_{ij}=u_i^\top u_j`$ in $`\mathbb C^3`$ by congruence, using the bilinear product without conjugation. Every $`u_i`$ is null. Choose the first nonzero $`u_h`$ and the first later $`u_j`$ independent of it. The coefficient of degree $h+j$ forces $`u_h^\top u_j=0`$ since all intermediate vectors are multiples of $`u_h`$. Two independent mutually orthogonal null vectors cannot exist in a nondegenerate three-space, as their span would lie in its one-dimensional orthogonal complement. If no such $j$ exists the Gram matrix is also zero. This contradiction gives boundedness. Each coordinate projection is constructible by [Chevalley's theorem](https://stacks.math.columbia.edu/tag/054K). A constructible subset of the complex line is finite or cofinite, so boundedness makes every projection finite.

**In four dimensions a continuum is possible exactly when**

```math
N\ge6,\qquad \sum_{i=1}^{N-1} z^i>1 .
```

If the weighted resultant $`\sum_i z^i n_i`$ is nonzero, its length and all projections onto it are known by the kernel theorem. Subtract the corresponding rank-one Gram matrix. This leaves rank at most three with known diagonal and anti-diagonals, hence finitely many possibilities. A zero resultant requires the weak polygon inequality, with equality forcing collinearity.

For strict inequality the lengths $`1,z,\ldots,z^{N-1}`$ close to a noncollinear planar polygon. Indeed attainable lengths of the sum of the last vectors range continuously from $`\max(0,z-\sum_{i\ge2}z^i)`$ to their sum by successive triangle inequalities, with noncollinear realizations at interior values. On $(S^3)^N$ the zero-resultant condition has derivative onto $`\mathbb R^4`$ at this list, since tangent hyperplanes of two nonparallel vectors span the space. The two planar coordinate rows lie in $`v(z)^\perp`$. Choose two more rows there independent of the first two and one another. Adding them in the two unused spatial directions is a tangent variation that preserves closure to first order. Integrate it in the smooth constraint manifold. A four-row minor has a nonzero quadratic leading term, giving nearby spanning lists.

The spanning closed configurations have dimension $3N-4$. The polynomial of squared length has at most $2N-5$ free coefficients since its endpoints are fixed and it has a double zero at $z$. Near a point of maximal derivative rank, the constant-rank theorem gives a fiber of dimension at least $N+1$. Global $O(4)$ orbits have dimension six there. For $`N\ge6`$ a continuum of inequivalent lists remains. The four-direction realization in section 1 makes this a sector of the supplied model. In particular $`q\ge2`$ prevents this continuous ambiguity.

**The planar cutoff is different.** In two dimensions a nonzero weighted resultant determines the projections on one axis. The remaining one-dimensional polynomial is known through its square, hence up to overall sign. For $`q\ge2`$ the first unit vector dominates the finite sum of the rest at $z$, so this always gives uniqueness. For any $`1\lt q<2`$ choose $M$ large enough that $`\sum_{j=1}^{M-1}z^j>1`$. Take complex numbers $`b_j`$ of modulus one giving a noncollinear closed polygon $`\sum_{j=0}^{M-1} b_j z^j=0`$. The coefficients of

```math
(1\pm i t^M)\sum_{j=0}^{M-1} b_j t^j
```

give two planar unit lists with identical measurements. The common first block spans the plane, so no nonidentity orthogonal map fixes it pointwise. Thus the factor two is sharp for uniqueness over all finite planar trains with sufficiently narrow pulses.

## 6. A way to recover the angles

If the observer can also measure the change in time, [one weak preparation suffices](movie.md) without adjusting any relative heights. Here we keep the original single-instant protocol.

Change the known heights of the pulses so that the endpoint energies $`h_i=H(\sup\mathrm{supp}p_i)`$ have distinct sums $`h_i+h_j`$ for $`i\lt j`$. One may choose $`h_i/h=(i+1)+\delta(i+1)^2`$ with $`0<\delta<1/(2N^2)`$ by scaling each template by the square root of the required relative energy increment. Integer sums separate pairs with different sums of indices, and sums of squares distinguish the rest.

The formula in section 2 gives $`\lim_{\lambda\to\infty}\lambda^{-1}\log C_i=h_i`$, by bounding above over the whole support and below on a fixed subinterval arbitrarily near its last variation. Thus all products $`C_i C_j`$ for $`i\lt j`$ have distinct exponential rates. No nontrivial linear combination vanishes identically, by taking its largest rate. Analyticity implies independence on every open positive strength interval. One can therefore choose $`\binom N2`$ strengths even in a weak interval giving an invertible evaluation matrix. Indeed the evaluation vectors span, and a nonzero analytic determinant stays nonzero on an open dense set of tuples.

Subtract the known diagonal contribution from $Y$ and solve the resulting linear system for the pairwise cosines. This conclusion assumes exact data. It gives no uniform bound on noise amplification.

## 7. Reproduction

Run `python3 -I -B metric/check_angles.py`. The [rational script](check_angles.py) checks kernel dimensions through 16 pulses, constructs families of up to 16 indistinguishable lists, verifies their different Gram entries and tests the energy schedules. The common axial products cancel from each difference, so irrational square roots need no approximation. See the [recorded output](angles_results.txt).
