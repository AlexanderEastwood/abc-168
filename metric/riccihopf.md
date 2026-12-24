# When the Hopf symmetry rules out a hidden quadratic term

A [counterexample with 36 settings](riccimodes.md) used four distinguished functions of the internal metric. What happens if the setting space itself is the unit Hopf sphere and we require the law to respect all its orientation-preserving isometries?

**For actions with at most six independent quadratic directions in the Einstein residual, equality of all linear disturbances forces the quadratic term to vanish.** This uses the full $SO(5)$ symmetry of the [reduced Hopf action](winding.md#2-which-part-of-the-curvature-does-gravity-see) as an extra requirement on the competing law. We use analyticity as well. The conclusion concerns four-dimensional spacetime and the map to the four-sphere. We do not infer this symmetry from the arithmetic.

## 1. Which actions and disturbances?

Use the [Ricci tensor action test](riccilaw.md) with setting $`q\in S^4`$, $X=dq$. Suppose the normalized analytic competitor admits all original Einstein–detector solutions. Factor out the closed term. Write
```math
 P=L_0+\tfrac12 B[\mathcal E,\mathcal E]+O(|\mathcal E|^3)
```
where $`\mathcal E`$ is the symmetric Einstein equation residual. At each event the Hessian $B=B(g,q,X)$ is a symmetric bilinear form on the ten components of the residual. Assume it is invariant under the target rotations and has rank at most six everywhere. There is no definiteness assumption. Analyticity holds on the full connected space of setting gradients, including zero.

If $B$ is nonzero somewhere, some local analytic original solution admits an additional nonzero local analytic perturbation in the competing equations. In the converse direction, if $B=0$ throughout, all original and competing linearized equations agree on all original solutions by second variation. The [second proof](blocks.md) removes the rank restriction by considering expanding three-spheres. Six is the rank of the linearized Einstein symbol at a timelike covector.

To prove the claim choose a region of maximal Hessian rank $m>0$. Factor the quadratic term locally there as $`\tfrac12 C^{ab}F_a F_b`$, where $`F_a=z_a^{ij}\mathcal E_{ij}`$, $`1\le a\le m`$, the covariant tensors $`z_a`$ are independent and $C$ is symmetric invertible. Use a nonsingular principal minor to choose an analytic factorization. This is possible by taking independent columns, since for a symmetric matrix of rank $m$ their indices give a nonsingular principal block by a full rank factorization. Let $W$ denote the span of the $`z_a`$, the image of $B$ after lowering indices.

By the [linear reduction](riccimodes.md#1-the-equation-for-an-additional-linear-disturbance), additional solutions exist if for some real covector $k$ the matrix
```math
 \langle z_a,\mathcal D(k)z_b\rangle_g
```
is nonsingular. Here $`\mathcal D(k)`$ is the [Einstein symbol](riccilaw.md#1-remove-the-part-invisible-on-original-solutions). Indeed take $`\delta q=0`$ and $`\delta g=\sum_b\psi^b z_b`$. It suffices to solve
```math
 (C^{-1})_{ab}\psi^b=z_a^{ij}\mathcal E'[(\delta g,0)]_{ij}.
```
The displayed symbol matrix is that of the right hand side. With a noncharacteristic surface the analytic equations give nonzero local solutions by [Cauchy–Kowalevski](https://doi.org/10.1515/crll.1875.80.1). A nonzero $`\psi`$ requires a nonzero residual perturbation. All desired point values of $g,q,X$ occur on original analytic solutions by the [initial data construction](dynamics_test.md#2-why-the-required-initial-data-exist). It remains to find one point and one covector giving invertibility.

## 2. Symmetry blocks and the role of analyticity

Fix the Lorentz metric to $`\mathrm{diag}(-1,1,1,1)`$ at the chosen point. Hold $q$ fixed using transitivity on the sphere. Its isotropy acts on the setting tangent by $SO(4)$. It suffices to study
```math
 X=\mathrm{diag}(x_0,x_1,x_2,x_3)
```
with arbitrary real entries in orthonormal frames. For invertible $X$ the form $`X^\top X`$ is positive definite. Diagonalize the Lorentz metric relative to it by the ordinary real spectral theorem and normalize the axes in the Lorentz metric. The images of these axes are mutually orthogonal. A target rotation brings them to the diagonal form, allowing signs for orientation. Invertible $X$ are dense, so we recover the maximal rank on the diagonal family.

Simultaneously flip any two spatial axes in the two frames. This fixes $X$. The sign characters split symmetric tensors into the diagonal block and three two-dimensional blocks
```math
 (01,23),\qquad (02,13),\qquad (03,12),
```
where $ij$ denotes the symmetric off-diagonal entry. The four characters are distinct, so $B$ and its image split into these blocks. The three paired blocks have the same maximal rank by permutations of spatial axes, allowing sign reversals to preserve orientation. All block ranks attain their maxima simultaneously on a dense open set of diagonal inputs, since the entries are real analytic. Let $d$ be the diagonal rank there and $b$ the common paired rank. Then $m=d+3b$.

We will also use permutations involving the time index **for identities**. Here are the details. At fixed $g,q$ expand the analytic tensor $B$ about $X=0$. Each homogeneous piece is a polynomial intertwining the Lorentz and target rotations, since the transformations of $X$ are linear. For a boost and a target rotation the polynomial identity extends to complex values of the boost parameter by analytic continuation. A boost of rapidity $`i\pi/2`$ interchanges the time and a spatial axis with factors $i$. A real quarter-turn in the same target pair restores a diagonal gradient, with the corresponding two entries permuted and multiplied by nonzero complex phases. All series converge for sufficiently small complex inputs. The tensor action on the diagonal entries $`y_j=g^{jj}(z)_{jj}`$, with no sum, is an ordinary permutation, since the factors $i^2=-1$ cancel the signature change. Off-diagonal entries are permuted up to nonzero factors.

Thus an identity expressed by vanishing entries or polynomial minors for every real diagonal input can be permuted in this way. First extend the identity to a complex neighborhood of zero. Use the invertible complex change of diagonal variables above. Restrict back to real inputs near zero and extend on the connected real parameter space by analyticity. No complex spacetime or observer is used.

## 3. Generic invertibility for the time covector

Use $k$ along axis zero. The Einstein symbol pairing ignores entries involving zero. On the spatial entries it is a nonzero factor times the ordinary matrix inner product minus the product of traces. In particular its restrictions to the four blocks do not mix.

For $b=1$, every paired block generically has nonzero projection to its spatial entry. Otherwise that entry of the image vanishes identically. Permuting axes as above would force all off-diagonal entries to vanish, contrary to $b=1$. Thus each of these lines gives a nondegenerate block. The case $b=0$ needs no check.

For the diagonal block write $`W_D\subset\mathbb R^4`$ in the $y$ variables of section 2. The required form, up to scale, is
```math
 Q_0(y)=\sum_{j\lt l,\ j,l\ne0} y_j y_l .
```
Suppose it is generically singular on the image of dimension $`1\le d\le3`$. Equivalently all $d$-rowed minors of the Gram matrix on the diagonal image generators vanish identically. Permuting the time index shows the same holds for every $`Q_i`$ omitting index $i$. We show this is impossible.

* **Dimension three.** The projection deleting index $i$ must be singular, because $`Q_i`$ is nondegenerate on the three remaining coordinates. Thus $`W_D`$ contains the $i$-th coordinate axis for every $i$, impossible.
* **Dimension one.** Let $y$ span the line. All $`Q_i(y)`$ vanish. Their sum is twice the sum of all pair products, so $`y_i(\sum_j y_j-y_i)=0`$ for every $i$. Only one entry can be nonzero. Thus the image must lie on a coordinate axis. On an open set of maximal rank that axis is locally constant. Analytic continuation forces the same axis for all diagonal inputs. Permuting axes contradicts nonzero rank.
* **Dimension two.** Use the ordinary Euclidean orthogonal complement in the four $y$ coordinates. Let $n,m'$ be an orthonormal basis of that complementary plane, and set $`P_{ij}=n_i m'_j-m'_i n_j`$. For projection deleting index $i$, the row $`(P_{ij})_{j\ne i}`$ is a normal to the projected plane. If the projection has smaller dimension this row vanishes, since then $`W_D`$ contains the omitted axis. Otherwise the restriction of $`Q_i`$ to the projected plane is singular exactly when its normal is null for the inverse form. Indeed a radical vector must be the inverse form applied to a normal, up to scale, and must itself lie in the plane. The inverse of the all-ones matrix minus the identity in three dimensions is half the all-ones matrix minus the identity. Thus in either case
```math
 \left(\sum_j P_{ij}\right)^2=2\sum_j P_{ij}^2.
```
Summation gives $`\|P\mathbf1\|^2=4`$. But $P$ is a right-angle rotation up to sign on the complementary plane and zero perpendicular to it. Equality therefore places $`\mathbf1=(1,1,1,1)`$ in that plane. Take $`n=\mathbf1/2`$. The row identity now gives $`4(m'_i)^2=1`$ for all $i$. Orthogonality gives two plus and two minus signs. Thus $`W_D`$ is one of three planes defined by vanishing sums on two disjoint pairs of axes. As in dimension one, the choice must be constant on some open set, then fixed by analytic continuation. Permuting axes takes each plane to a distinct one for some permutation, impossible.

This proves generic nonsingularity for $`d\le3`$, including the empty block, whenever $`b\le1`$.

## 4. Two exceptional block sizes

If $d=4$, the rank bound forces $b=0$. Use a covector such that $`g^{ii}k_i^2=1`$ for all $i$ with no summation, temporarily allowing $`k_0=i`$ in the complex numbers. The Einstein pairing on diagonal tensors is proportional to $`\sum_i g^{ii}k_i^2 Q_i(y)`$ by direct substitution. The sum of the four $`Q_i`$ is twice the sum of all pair products and is nondegenerate. Thus the determinant polynomial in $k$ is not identically zero, so some real covector works.

If $b=2$, the rank bound forces $d=0$ and $W$ is the whole six-dimensional off-diagonal space. Choose a timelike covector with every component nonzero. The Einstein symbol pairing has radical $`k\otimes u+u\otimes k`$ for arbitrary covectors $u$. Its intersection with $W$ is trivial by the diagonal entries. The dimensions add to ten, so $W$ is a complement of the radical and the pairing on it is nondegenerate. This completes the proof.

Run **python3 -I -B metric/check_riccihopf.py** for [exact checks](check_riccihopf.py) and [results](riccihopf_results.txt). The argument for general analytic coefficients is given above.
