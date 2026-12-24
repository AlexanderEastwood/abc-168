# How to turn a triangle using only forward moves

Choose the [root rotation assignment](densehopf.md#2-a-rational-assignment-with-dense-image). The [rotating triangle test](costsphere.md#what-a-single-rotating-triangle-can-certify-without-pair-symmetry) calls for an average over all orientations. Can we approximate that test using only the three letters while restoring **all 168 finite records** at the end of every trial?

**Yes, even at a fixed depth.** Every target rotation can be approximated with angular error at most $0.003348$ radians on **every** setting, using a forward word of exactly $77{,}194{,}729{,}458$ letters. The same guarantee holds at any prescribed depth at least $77{,}194{,}738{,}914$. The [certificate table](orbitcost_results.txt) gives other accuracy and depth choices. These are conservative existence bounds. Their size is a real limitation for step-by-step implementation.

The word is designed for the target. This result gives no mixing time for independent random letters. It requires the chosen action on the sphere, repeatable preparations and access to the final cost. Restoring all finite records leaves the underlying integer triangle free to change.

## 1. Five layers suffice

Write $i$ for the family of rotations in plane $(i,i+1)$. The product of families with indices $4321432434$ covers $SO(5)$. Eliminate entries of the first column from the bottom up using adjacent row rotations, leaving the first basis vector. Repeat on successive columns in the complements, with the last sign fixed by determinant one. Inverting the eliminating rotations gives the product in the displayed order.

Disjoint planes commute. For adjacent indices $i,j$, the products $iji$ and $jij$ both cover the full rotation group of the three affected axes. Indeed the middle rotation chooses how far the axis fixed by $i$ moves, the left rotation chooses its azimuth and the remaining freedom fixes that axis. These two rewrites give

```text
4321432434   4324132434   4342132434   3432132434
3432312434   3423212434   3423121434   3421321434
3421321343   3421323143   3421232143   3412132143
3142132143   1342132143   1324132143   1324132413
```

Group the last string as $13,24,13,24,13$. Each $13$ is an arbitrary member of the two-angle torus in planes 12 and 34. Conjugation by $`V=(1\ 5)(2\ 4)`$ sends its planes to 54 and 32, accounting for both free angles of $24$. Thus every target can be written
```math
 H_1 V H_2 V H_3 V H_4 V H_5
```
with all five $`H_i`$ in the same torus.

## 2. A short certificate for a large set of powers

Let $`U=\rho(A)`$ and measure angles in turns for this section. The vector of angles of $U^{98}$ is, modulo integers,
```math
 \alpha=\frac{98}{\pi}\left(\arctan(2/3),\arctan(1/4)\right)
```
by the half-angle formulas for the two outer triangles. Take **any** three linearly independent integer rows $`(j_i,r_i,s_i)`$ and set
```math
 b_i=j_i\alpha-(r_i,s_i),\qquad
 J=\sum_i |j_i|,\qquad E=\tfrac12\max_{k=1,2}\sum_i |b_{ik}|.
```
For every pair of target angles $y$ there is an integer $`1\le j\le 1+J`$ with $`j\alpha`$ within $E$ in both coordinates modulo one. To find it, express $(1+J/2,y)$ in the real basis $`(j_i,b_i)`$. This is a basis by an invertible shear and two sign changes. Round each coefficient to a nearest integer. The first coordinate moves by at most $J/2$ and each of the other two by at most $E$. The new point has the form $`(j,j\alpha-\text{integer pair})`$, as desired.

This yields arbitrarily accurate certificates. Positive powers of $U^{98}$ are dense in the torus by the [two-angle proof](densehopf.md#2-a-rational-assignment-with-dense-image). Choose two small return errors spanning the angular plane. The span of their two three-dimensional rows has bounded first coordinate over any bounded set of errors, because projection to the error plane is invertible on that span. Returns with bounded small error occur at arbitrarily large indices, giving an independent third row.

The [checker](check_orbitcost.py) searches for rows by reducing an integer basis with scaled angle coordinates. The guarantee uses only the determinant and rational upper bounds on the errors. Alternating arctangent series bound the angles, using $`\pi=16\arctan(1/5)-4\arctan(1/239)`$, directly verifiable by the tangent addition formula. Finite precision need not decide a tie exactly. Compute each real coefficient to within $`\varepsilon`$ and round that approximation. The angular-coordinate bound becomes $`(1+2\varepsilon)E`$. If $`\varepsilon J<1`$, the rounded first coordinate still lies in the indicated integer range.

## 3. Restoring every finite record and synchronizing depths

Return to radians. If each of the two torus errors is at most $E$ turns, the displacement of every unit vector is at most $`2\pi E`$ radians. Indeed the dot product with its image is a weighted average of the two cosines and one. Use the trivial bound $`\pi`$ if $E>1/2$. Uniform angular errors add under composition because rotations preserve angles.

Use section 2 to replace each $`H_i`$ by $`U^{98j_i'}`$. Realize the first four factors $`U^{98j_i'}V`$ by $`A^{98j_i'-1}B`$, and the last by $`A^{98j_5'}`$. Products are written in matrix order, so apply the rightmost letter first. This costs $`98\sum_i j_i'`$ steps with total angular error at most $`2\pi\cdot 5E`$. The arithmetic action is trivial since $A^{49}$ fixes every finite record and the four swaps cancel.

To synchronize lengths choose one certificate row with nonzero $`j_i`$, put $`q=2|j_i|`$, $`d=\max_k |b_{ik}|`$, and let
```math
 M=5(1+J)+1,\qquad m=M-\sum_i j_i'\ge 1.
```
Append the word
```math
 \left(A^{49m-1} C\ A^{49q-1} B\right)^2.
```
Its rotation is $(U^{49m}VW U^{49q}V)^2$. Replacing each $U^{49q}$ by the identity costs at most $`2\pi d`$ per occurrence. What remains is $(U^{49m}W)^2=I$ since $V,W$ commute and $W$ inverts $U$. The finite action is the square of $D$, hence trivial. Every word now has the same depth and error guarantee
```math
 N=98(M+q),\qquad \delta=2\pi(5E+2d).
```

To accommodate extra depth, two finite identity words have lengths 49 and 198. They are $A^{49}$ and $`(A^{48}B\ A^{48}C\ A)^2`$, the latter acting as $(DA)^2$. For every integer $`n\ge9456`$, choose $`0\le b<49`$ with $`198b\equiv n\pmod{49}`$. Now $`n-198b\ge -48`$ is divisible by 49 and so nonnegative. These extra letters can rotate the detector. Compute their rotation $Q$ in advance and target $Q^{-1}R$ if they act last, giving the same error guarantee for $R$.

## 4. Two ways to estimate the mean

Let $F(R)=T(Rx,Ry,Rz)$ be the cost of sharing one bit at the three rotated settings. Assume a known upper bound $L$ for the ratio of pair cost to angular distance. By [ATG transport](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L660-L668), a uniform rotation error $`\delta`$ changes $F$ by at most $`3L\delta`$. In addition $`0\le F\le\pi L`$, by the [three-site upper bound](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L887-L907) and the fact that spherical triangle perimeters are at most $`2\pi`$. For the latter, bound one side by going through the antipode of the third vertex.

**Deterministic test.** In the elimination product of section 1, uniform rotation can be sampled one column at a time. For block $4321$ choose a uniform first column on the four-sphere. Use the rotation specified by its spherical coordinates, followed by the next block giving an independent uniform column in the complement, and continue. This produces a rotation-invariant frame because each column is uniform conditional on its predecessors, with the final sign fixed. In each block the rightmost angle is the first polar angle. By the spherical area element on the $k$-sphere, its density is proportional to $`\sin^{k-1}\theta`$ on $`[0,\pi]`$ and the remaining direction is uniform on the $(k-1)$-sphere. The last angle is uniform on $`[0,2\pi]`$.

Divide each polar angle into $s$ equal bins and each of the four final angles into $2s$ equal bins. Use the product of bin probabilities as weights. Compile the midpoint of each cell to a word. Each of the ten angles changes by at most $`\pi/(2s)`$, so the weighted average over these $16s^{10}$ words differs from the uniform mean by at most
```math
 3L(\delta+5\pi/s).
```
For a centered equilateral triangle only the first two columns are needed after aligning its plane with axes 1 and 2. More precisely, choose a fixed $P$ carrying the triangle into this plane and compile the product of the first two blocks times $P$. The unused blocks fix that plane pointwise. This gives $4s^7$ words and the smaller bound $`3L(\delta+7\pi/(2s))`$.

**Sampled test.** Alternatively draw $n$ independent target orientations by the column rule and compile each. With probability at least $`1-\gamma`$, the sample mean of the resulting readings differs from the uniform mean by at most
```math
 3L\delta + \pi L\sqrt{\frac{\log(2/\gamma)}{2n}}.
```
Indeed, after dividing the ideal readings by $`\pi L`$, the log moment generating function of a centered reading has value and slope zero at zero. Its second derivative is the variance under exponential weighting, at most $1/4$ since the range has length one. Integrating twice bounds it by $t^2/8$. Independence and exponential Markov bounds with $t=4u$ give tail probability $`2\exp(-2nu^2)`$ for absolute sample error above $u$. The compilation errors are bounded deterministically. Any additional bounded reading error adds directly.

With $L=1$, the depth in the introduction and $200{,}000$ samples give total error below $0.020$ with at least 95 percent confidence for exact readings. This supplies an interval for the uniform mean. Exact saturation cannot be inferred from a finite tolerance.

Run **python3 -I -B metric/check_orbitcost.py** for the [checks](check_orbitcost.py) and [certificate table](orbitcost_results.txt). The depth bound counts individual letters, even when their powers can be evaluated much faster.
