# How many exact readings certify the detector geometry?

Suppose we can choose the settings and compare two at a time. **With a budget of $n$ exact queries, the smallest worst-case error that can hide behind a perfect flat transcript has order $n^{-1/2}$.** Equivalently, certifying all pair distances to additive error $`\epsilon`$ takes order $`\epsilon^{-2}`$ queries in this model.

Use the unit four-sphere, the [spectral cost rules](costsphere.md#1-from-three-copies-to-a-wire) and a known global angular Lipschitz bound normalized to one. Write $p(x)$ for the site at setting $x$ and $d(x,y)$ for the distance of the sites. For the explicit test we allow the query $T(x,y,y)=d(x,y)$, sharing one bit with a repeated site. We assume no rotation symmetry. The explicit certificate assumes exact agreement with the flat answers. Section 5 treats distinct settings and small errors qualitatively. It requires freely chosen settings, which is more access than rotating one fixed triangle.

The [hidden cap](sharp.md#1-an-error-that-a-finite-experiment-can-miss) gives the lower bound $`1/(4\sqrt n)`$ even when a deterministic test can choose arbitrary triples adaptively. Here we prove a matching exponent for a predetermined list of pairs. More is true. These tests also control all fixed-size common-label costs and exhibit an exactly Euclidean ball inside the spectral extension.

## 1. The test

Choose an integer $`m\ge 4`$, let $h=4/m$ and put $`\rho=1-h^2/2`$. Grid each of the ten four-dimensional faces of $[-1,1]^5$ into $m^4$ equal small cubes. For every small cube take these settings:

* Its 16 vertices normalized to unit length, together with their negatives.
* The ten signed coordinate unit vectors, the same for every cube.

Ask for every pair distance in this set and check equality with the straight chord length. Duplicates can be discarded. At most $`10\binom{42}{2}m^4=8610m^4`$ readings suffice. This count is a simple upper bound.

If every check passes, then
```math
 \boxed{\sup_{x,y}\big|d(x,y)-|x-y|\big|
        \le (2+2/\sqrt3)h^2.}
```
This gives the claimed order by taking $`m=\lfloor(n/8610)^{1/4}\rfloor`$ for sufficiently large $n$. The constants here are conservative. Small budgets have the trivial bound $`\pi`$.

## 2. Why opposite pairs fill their convex hull

We use the [complete geodesic CAT(0) extension](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L708-L723), writing $D$ for its distance. The following fact concerns just the metric.

**Lemma.** Any distance-preserving map of a finite centrally symmetric set $S=-S$ in Euclidean space to a complete geodesic CAT(0) space extends uniquely to an isometry onto its image on $`\mathrm{conv}(S)`$.

By [Kirszbraun's theorem for these spaces, Theorem 5.1](https://arxiv.org/pdf/1012.5636#page=9), extend the map to a 1-Lipschitz map $F$ on Euclidean space. Whenever a pair has its distance preserved, $F$ maps its entire segment isometrically by the triangle inequality. In particular all diameters $[-a,a]$ for $`a\in S`$ are preserved.

Here is a useful observation. On any segment preserved by $F$, parametrized affinely by $z(t)$, the difference
```math
 D(F(w),F(z(t)))^2-|w-z(t)|^2
```
is convex in $t$ by squared geodesic comparison, since the two length-squared correction terms cancel. It is nonpositive by the Lipschitz bound. If it is zero at an interior point it vanishes throughout.

Take $`a,b\in S`$. The triangle with base $[-a,a]$ and apex $b$ is preserved in full. First apply the observation to the base with $w=b$, using equality at zero. Thus all segments from $b$ to the base are preserved. For any interior point $P$ of the triangle, its line from $b$ meets the base at an interior point, so the observation with $w=P$ shows equality of distances from $P$ to the whole base. Now take another interior point $Q$ and any relative interior base point $Y$. The segment $[P,Y]$ is preserved. For $P'$ on this segment sufficiently close to $Y$, the ray from $Q$ through $P'$ meets the base in its relative interior. Thus $`D(F(Q),F(P'))=|Q-P'|`$. The observation along $[P,Y]$ with $w=Q$ proves equality for $P,Q$. Continuity includes the boundary. Collinear configurations already lie on a preserved diameter.

Consequently the whole parallelogram with vertices $`\pm a,\pm b`$ is preserved. Indeed either half cut by either diagonal is a triangle just treated. A generic straight segment avoiding the center is locally preserved, even at a diagonal crossing, since there it lies locally in one half cut by the other diagonal. Its image is a geodesic. To see this directly, two successive geodesic pieces meeting straight locally also meet straight globally. Compare points at the same small fraction $s$ from the join toward their far ends. Their distance is $s$ times the sum of the lengths, while CAT(0) comparison bounds it by $s$ times the distance of the far ends. Concatenate across the finitely many crossings and use continuity for exceptional segments.

Now adjoin any point $z$ of $[a,b]$ and its negative. Their mutual distance is preserved by the parallelogram argument. For every old $`c\in S`$, apply the observation along $[-c,c]$ with $`w=\pm z`$, using equality at zero. Thus the enlarged symmetric set is still preserved. Repeating for finite convex combinations proves the lemma. Uniqueness follows since isometries must carry segments to the unique geodesics joining their endpoints.

## 3. Joining the local pieces

For each small cube the lemma gives an isometry $`F_C`$ on the hull of the tested settings. All such maps agree on the hull of the ten signed axes, which contains a ball about zero. They also agree on the convex hull of any shared settings.

Take a unit direction $x$ whose ray meets a small cube $C$ at $y$. Write $`y=\sum_i t_i v_i`$ as a convex combination of its vertices. With $`u_i=v_i/|v_i|`$ and $`\lambda_i=t_i|v_i|/\sum_j t_j|v_j|`$ we have
```math
 b=\sum_i\lambda_i u_i=\beta x,\qquad
 \beta=|y|/\sum_j t_j|v_j|.
```
The angle $`\theta_i`$ from $x$ to $`u_i`$ is at most $h$, the diameter of the small cube. Indeed radial projection has differential norm at most one along the segment from $y$ to $`v_i`$ because its norm stays at least one. Therefore
```math
 1\ge\beta=\sum_i\lambda_i\cos\theta_i\ge 1-h^2/2=\rho .
```
The entire radial segment $`[0,\rho x]`$ is in the local hull. If the ray hits multiple cubes, use vertices of the common face in this argument. They are shared because the grids on adjacent faces agree.

Thus on the closed ball of radius $`\rho`$ we can define $F$ using the isometry for each radial cell. It preserves distances globally. For the upper bound subdivide each straight segment along the finitely many convex cones over the small cubes. On each piece distances are preserved. For the lower bound shrink both endpoints toward zero by a common positive factor $s$ until they are inside the hull of the signed axes. There the distance is exactly $s$ times the Euclidean distance of the original endpoints. The two radial images are geodesics from the same center, so CAT(0) comparison bounds this distance by $s$ times the original image distance.

## 4. Bounding the unsampled settings

In the local flat hull, squared comparison gives
```math
 D(p(x),F_C(b))^2
 \le \sum_i\lambda_i d(x,u_i)^2-\sum_i\lambda_i|u_i-b|^2 .
```
Indeed $`z\mapsto D(p(x),F_C(z))^2-|z|^2`$ is convex on that hull. Use $`d(x,u_i)\le\theta_i`$, the Euclidean variance identity and $`\theta^2-2(1-\cos\theta)\le\theta^4/12`$ to obtain
```math
 D(p(x),F_C(b))^2\le
 \sum_i\lambda_i\big(\theta_i^2-|x-u_i|^2\big)+|x-b|^2
 \le h^4/12+h^4/4=h^4/3.
```
Since $`0\le\beta-\rho\le h^2/2`$, every site is within $`(1/\sqrt3+1/2)h^2`$ of $`F(\rho x)`$. The ball is flat and shrinking either endpoint costs at most $h^2/2$ in the Euclidean model. This proves the pair bound.

For a common bit with $k$ readers the error relative to the Euclidean unit-sphere formula is at most $`k(1+1/\sqrt3)h^2`$. Apply [transport](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L660-L668) to move the $k$ sites onto the flat ball, use the [flat diagonal law](costsphere.md#the-costs-on-a-flat-ball) there, then use Euclidean transport for the radial change. A label with $q$ possible values multiplies this bound by $`\log_2 q`$.

## 5. If all three settings must differ

For each fixed mesh and reader count there is a positive tolerance $`\eta_m`$ on the queried pair errors for which both cost bounds remain true with twice the constants. Otherwise take a sequence with queried errors tending to zero and a violation of one doubled bound throughout. Pass to a subsequence where the offending settings converge by compactness. By transport, replacing these settings by their limits incurs vanishing error. The [pointed spectral ultralimit](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L708-L712), based at one signed axis, retains the limiting costs for every fixed configuration since all sites stay within $`\pi`$ of the base. Its setting map is still angularly 1-Lipschitz. The exact proof applies even if some untested sites coincide, contradicting the violation.

Thus one can use only triples of distinct settings with the same query count. Replace each pair by $T(x,y,z)$ with $z$ distinct and within angle $`\eta_m/3`$ of $y$. Matching the Euclidean reading bounds the pair error by $`2\eta_m/3`$ by transport in both models. This argument alone gives an existence result. A [quantitative extension](noisemesh.md) gives explicit noise tolerances for the pair distances. It leaves the many-reader tolerance implicit and supplies no exactly flat inner ball from approximate pair readings.

Run **python3 -I -B metric/check_mesh.py** for [finite checks](check_mesh.py) and [results](mesh_results.txt). The metric extension and continuum bounds rely on the proof.
