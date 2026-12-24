# Can three-station costs recover the sphere of settings?

Suppose we only see the cost of sharing the same bit among three settings. What can we learn without reading the distances directly?

* Invariance of **all** three-site costs implies invariance of the binary distances. Watching one shape rotate can miss a failure. But if its **mean** cost over all rotations reaches the chord bound, it fixes the entire geometry even without assuming pair symmetry.
* Once pair symmetry and angular calibration are established, **one** three-site reading at the largest possible value fixes every pair cost. It also fixes the shape of the measured triangle.
* At [maximum antipodal separation](flat.md), the three-site costs determine the complete distance table from five or more settings. Ten triple readings on five settings suffice. Four settings can be ambiguous.
* A table on arbitrarily many settings fits the resulting four-sphere model exactly if every seven-setting subtable fits. Six at a time can miss a failure. The number seven here comes from the dimension of the sphere's Euclidean realization.

The tests below concern the cost geometry of an internal detector. The positions in a finite reconstruction are unknown and unrestricted on the sphere. Testing the actual trajectories of specified rotations would impose additional conditions.

## 1. From three copies to a wire

Let $p$ map the unit sphere $S^4$ continuously into a spectral space. Write $T(x,y,z)$ for the cost of sharing one bit at the three images and $d(x,y)$ for the cost on two. On the [ATG definitions and transport bound](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L639-L675),
```math
 T(x,y,y)=d(x,y),\qquad
 0\le T(x,y,z)-d(x,y)\le d(y,z).
```
One can copy or remove a repeated label locally. For the inequalities, forget the third reader, or add it by a wire from the second.

Suppose each of the three [prescribed rotations](densehopf.md) preserves $T$ on every triple of distinct settings. Send the third setting to the second. Continuity gives the same symmetry of $d$, which extends to all rotations by density. The same argument transfers a uniform additive error in the triple symmetry to the pair symmetry for each tested move. Iterating approximate symmetries can accumulate error.

## 2. What the maximum forces

Assume the settings have distinct sites and rotation-invariant distances. Write $L>0$ for the finite supremum of distance divided by angular separation and $D$ for the cost between opposite settings. The [antipodal test](flat.md) gives $`D\le 2L`$.

### One reading can force the full geometry

For any three settings, write $`r=2T(x,y,z)/(3\sqrt{3}L)`$. Then
```math
 \boxed{
 \frac{|x+y+z|^2}{18}
 +\frac{1-(D/(2L))^2}{4}
 \le 1-r^2 .}
```
Thus the maximum possible reading is $`3\sqrt{3}L/2`$. Attaining it forces both $D=2L$ and a centered equilateral triple, meaning $x+y+z=0$. The converse follows from the chord formula below. A lower bound on one reading also gives simultaneous error bounds on the setting geometry and the shape of the measured triangle.

For the proof, on each of the three edges write $`t_i`$ for half its angle, $`s_i=\sin^2 t_i`$ and $`d_i`$ for its cost. Set $`G_0=4L^2-D^2`$. The [single-angle estimate](flat.md#equality-at-a-single-angle-is-enough) gives
```math
 d_i^2\le 4L^2s_i - G_0 s_i(1-t_i\cot t_i)
       \le 4L^2s_i-G_0s_i^2/3 .
```
Indeed $`\sin t-t\cos t\ge\sin^3 t/3`$ on $`[0,\pi/2]`$, by differentiating and using $`t\ge\sin t\cos t`$. At zero take the continuous limit. Put $`s=(s_1+s_2+s_3)/3=3/4-|x+y+z|^2/12`$. By [the general ATG three-point upper bound](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L887-L907), followed by Cauchy–Schwarz,
```math
 4T^2/3\le (d_1+d_2+d_3)^2/3\le \sum_i d_i^2
 \le 12L^2s-G_0s^2 .
```
On $[0,3/4]$ the last quadratic has derivative at least $6L^2$. Therefore it is at most $`9L^2-9G_0/16-L^2|x+y+z|^2/2`$. Division by $9L^2$ gives the result.

### The costs on a flat ball

Assume now $D=2L$. Then in a complete geodesic spectral extension the settings bound a Euclidean ball of radius $L$ in five dimensions. A whole Euclidean space around it is unnecessary. The [ATG flat diagonal law](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L819-L885) explicitly covers **convex subsets**, including the closed ball. Thus for any finite nonempty collection $V$ of settings a common label with $q$ possible values costs
```math
 L\sqrt{2\pi}\,\mathbb E\max_{x\in V} G\cdot x\ \log_2 q,
 \qquad G\sim N(0,I_5).
```
For three readers and one bit this gives
```math
 T(x,y,z)=\frac{d(x,y)+d(y,z)+d(z,x)}2,\qquad d(x,y)=L|x-y|.
```
Indeed the range of three real projections is half the sum of their three absolute differences. Its expectation is twice the expected maximum by symmetry. Each difference has mean absolute value $`\sqrt{2/\pi}`$ times the unscaled chord length. This recovers the [three-station sharing cost](cost.md#2-where-atg-enters) for a label carried by the branches after local permutations. For distinct settings the chord is shorter than the corresponding arc on the sphere. Only a shared diagonal label has been evaluated. An arbitrary three-party tensor need not have that value.

There is a uniform qualitative stability statement. For any fixed bound on the number of readers, as $`D/(2L)\to1`$, every cost of sharing one bit divided by $L$ converges to the corresponding unit-sphere formula, uniformly over configurations and admissible systems. To see this, suppose some sequence has an error bounded below. Rescale the metrics and spectral values to $L=1$. By compactness of the sphere take a fixed number of readers and a subsequence on which each position converges. Transport lets us replace the moving configurations by their limits with vanishing error. The [pointed spectral ultralimit](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L708-L721), based at one fixed setting, retains the values of every fixed configuration. All setting sites are uniformly bounded from that base point. Their limiting distances are exactly the unit chords by the antipodal bound, so the equality argument gives the prescribed diagonal value, a contradiction. This argument supplies no explicit error rate.

### What a single rotating triangle can certify without pair symmetry

Drop rotation invariance of the distances. Keep the angular Lipschitz calibration $L$ and distinct sites. Fix **any** triangle of settings $x,y,z$ with at least two different vertices. Average over a uniformly distributed rotation $R$ in $SO(5)$. Then
```math
 \mathbb E_R T(Rx,Ry,Rz)\le \frac L2(|x-y|+|y-z|+|z-x|).
```
**Equality forces every pair distance on the sphere to be its scaled chord**, and the converse holds. This is a bound on a mean. An isolated reading without pair symmetry does not supply the same test. For a cost constant on the forward orbit of this one triangle, density and continuity make that constant the mean.

To prove the bound, take any great circle of settings, parametrized by angle $u$. Write $`p_u`$ for its image in the complete geodesic spectral extension. By [Reshetnyak's majorization theorem, 9.56](https://anton-petrunin.github.io/book/arXiv.pdf#page=137), there is a planar closed curve $Z(u)$ with $`|Z(u)-Z(v)|`$ at least the distance from $`p_u`$ to $`p_v`$, and with the same lengths on corresponding arcs. Use the original arc length as a function of $u$ to reparametrize the planar curve. It is $L$-Lipschitz. Denoting normalized angular average by $`\mathbb E_u`$ and Fourier coefficients by $`\widehat Z_k`$, Parseval gives for $`0\lt h\le\pi`$
```math
 \mathbb E_u |Z(u+h)-Z(u)|^2
 =\sum_{k\in\mathbb Z}4\sin^2(kh/2)|\widehat Z_k|^2
 \le 4\sin^2(h/2)\,\mathbb E_u|Z'(u)|^2
 \le 4 L^2\sin^2(h/2).
```
The multiplier inequality follows from the sum of $`|k|`$ consecutive unit phases, strictly for $`|k|\ge2`$.

A uniformly rotated pair of angle $h$ can be sampled by choosing a uniformly rotated circle, then a uniform starting angle. Thus its mean distance is at most its scaled chord by Cauchy–Schwarz. Sum over the three edges and apply the general ATG upper bound above.

If the mean cost attains the bound, every edge attains its own mean distance bound. Fix one with $h>0$. Equality must hold throughout the squared-distance estimate for **every** great circle, since the mean squared site distance on a circle is continuous in its frame and every open set of frames has positive measure. Thus $Z$ has only frequencies $0,1,-1$ and speed $L$ almost everywhere. Writing it as $`c+a\cos u+b\sin u`$ shows $a,b$ are perpendicular and each has length $L$. Hence all distances on this circle are at most the scaled chords, with equality for every pair at angle $h$ by continuity and equality of the averages.

Finally take the two crossing chords with endpoints at angles $0,h$ and $`\alpha,h+\alpha`$, for $`0<\alpha\lt h`$. The [squared comparison for these chords](flat.md#2-the-chord-upper-bound) bounds the squared separation of the interpolated points by a positive weighted sum of the four cross distances squared minus a weighted sum of the two chord lengths squared. The latter lengths are exact. Replacing the cross distances by their planar upper bounds gives zero because the planar chords intersect. Nonnegativity forces all four cross distances to be exact. Their angular separations include $`\alpha`$ and, whenever $`h+\alpha\le\pi`$, also $`h+\alpha`$. This proves equality at every angle below $`\min(2h,\pi)`$ on rotating the starting point. Iterate and use continuity at the endpoint. Every two settings share a great circle, completing the proof.

For the same fixed triangle, as the normalized mean approaches its maximum, the costs for any bounded number of readers converge uniformly to the flat formula after scaling by $L$. Use the ultralimit argument above. The functions of rotation are uniformly Lipschitz by transport after normalization, so their pointwise ultralimit on the compact rotation group preserves the mean by finite approximation. The equality proof still works if some sites initially coincide in the limit. A constant circle in the limit has a constant planar comparison curve and cannot attain the positive mean square bound. Equality therefore gives the full chord metric in the limit.

## 3. Why five stations suffice

Write $`T_{ijk}`$ for the binary triple costs, using distinct indices. On any five stations fix a pair $i,j$ and write $R$ for the other three. Let $`T_R`$ denote the reading on $R$. The inversion is
```math
 \boxed{d_{ij}=\frac13\left(
 2\sum_{a\in R}T_{ija}
 -\sum_{\{a,b\}\subset R}(T_{iab}+T_{jab})+2T_R
 \right).}
```
Substitution cancels every edge except $ij$. This uses ten triple costs. Errors at most $`\eta`$ per reading perturb a recovered distance by at most $`14\eta/3`$. This factor is sharp for five settings. Perturb the readings with the signs of the displayed coefficients, starting from five orthogonal unit vectors. The linear map from ten edge lengths to ten readings has a left inverse, so it is onto. For small perturbations the reconstructed matrix with entries $`1-d_{ij}^2/2`$ stays positive definite near the identity and has diagonal one. Thus these perturbed readings themselves come from points on the unit sphere.

With four settings start from four orthogonal unit vectors. Increase distances $12,34$ by a common small amount and decrease $13,24$ by the same amount. Every triangle sum stays fixed. Again the unit-sphere Gram matrix stays positive definite. Even an exact radius does not remove this ambiguity.

## 4. An exact seven-station test

Given a symmetric list of readings on distinct triples of at least seven stations, require that every seven-station restriction admit a realization as half-perimeters of chords on some four-sphere in $`\mathbb R^5`$. Either prescribe one common positive radius or allow each test to find its own. Then **the whole list has a common realization**, with the prescribed radius in the first case.

First recover pair distances. On any two five-station sets containing a given pair, move from one set to the other by replacing one of the other three indices at a time. Successive sets lie inside a seven-station test, so the answer agrees throughout. This gives a consistent distance table and recovers every triple by substitution.

Choose a largest affinely independent set $B$ in the table, using up to six points. Independence is determined by distances, for example by the Gram matrix of differences from one chosen point. Fix a realization of $B$ from a passing test. Every additional point is forced into the affine span of $B$ by maximality, and its distances to $B$ determine its coordinates there by subtracting squared distance equations. The projection of a sphere center to this span is the unique center in the span equidistant from $B$. Consequently each forced point lies on the same sphere as in the chosen realization, even if the test supplying its coordinates used a different radius.

If $`|B|\le5`$, any two extra points fit in a seven-station test together with $B$, verifying their distance. If $`|B|=6`$, omit one point of $B$ so the affine hyperplane of the other five avoids the sphere center. This is possible since at least one barycentric coordinate of the center is nonzero. Test those five together with any two extra points $x,y$. Align the five with their fixed locations by a rigid motion.

Distances to the five determine the projection of each extra point onto their hyperplane and the absolute value of its normal coordinate. If either extra point lies in the hyperplane, these data alone determine their mutual distance. Otherwise reflect the test if needed to place $x$ at its already inferred location. The five together with $x$ span $`\mathbb R^5`$, so they fix the sphere, including its center and radius. Exactly one of the two candidate positions of $y$ lies on that sphere since the center is off the hyperplane. Hence the test must give the inferred mutual distance. This finishes the proof.

For a practical test at known radius $L$, check exact recovery of the triple sums and positive distances, then check that the matrix $`1-d_{ij}^2/(2L^2)`$ is positive semidefinite of rank at most five, with $`d_{ii}=0`$. This is precisely the Gram condition for unit vectors in $`\mathbb R^5`$. The seven-station theorem shows that small sublists suffice even if the radius is not supplied.

Six-station checks cannot suffice. Give each pair the same distance $`L\sqrt{12/5}`$. Each six fits as a regular simplex of circumradius $L$, but seven equidistant points would need six affine dimensions. The obstruction survives if radii can vary. This is a dimension count, independent of any prime.

## 5. Why rotating a single shape can be misleading

A stronger assumption than rotating a single configuration entered section 1. Here is an explicit alternative spectral metric on $S^4$. Every equilateral triple centered at the origin has identical three-site cost, while even its three pair costs can vary with orientation.

Write $`u=x_1`$ for the first coordinate of a unit vector and place $x$ at $`(x,x^{\otimes2},x^{\otimes3})`$ in a direct sum with the following squared norm for $(a,b,c)$. Let $P$ contract the first tensor index against the first coordinate unit vector, with operator norm one. Use the ordinary tensor inner products within each term and set $`\alpha=1/5,\ \beta=1/150`$.
```math
 \|(a,b,c)\|_*^2=
 \frac{\|a\|^2+\|b\|^2+\|c\|^2}3+
 \alpha\langle a,Pb\rangle+\beta\langle a,P^2c\rangle
 +\beta\|Pb\|^2-\beta a_1^2 .
```
This is positive definite. Bounding each cross term by half the sum of its squared norms with the indicated coefficient leaves all three coefficients strictly positive. The [Euclidean spectral existence theorem](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L39-L58) therefore applies. The placement is injective by its first component and smooth.

For unit $x,y$, put $`v=y_1`$ and $`t=x\cdot y`$. Expanding the squared distance gives
```math
 d(x,y)^2=2-\tfrac23(t+t^2+t^3)
   +(1-t)\big(\alpha(u+v)+\beta(u+v)^2\big).
```
At $t=-1/2$ this is exactly $(3/2+(u+v)/10)^2$. For a centered equilateral triple on the unit sphere, each dot product is $-1/2$ and the three first coordinates sum to zero. Hence the half-perimeter is always $9/4$. But a pair with $u=1,v=-1/2$ costs $31/20$, and a rotation negating their plane gives $29/20$. Even a full orbit of this particular shape misses the anisotropy.

Run **python3 -I -B metric/check_costsphere.py** for [exact checks](check_costsphere.py) and [results](costsphere_results.txt). These check finite identities and counterexamples. The spectral and local-to-global assertions rely on the proofs above.
