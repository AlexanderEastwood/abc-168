# What if the distance readings have errors?

A finite set of pair readings can certify approximate distances everywhere on the four-sphere of detector settings. The [exact mesh test](mesh.md) admits two explicit noise guarantees. **The original grid tolerates errors of order $m^{-6}$. Adding nearby pairs raises this to order $m^{-4}$ with the same order of measurement count.** Both statements refer to keeping the worst-case error of order $m^{-2}$. These are sufficient tolerances. Their optimality is open here.

Let $p(x)$ be the site of a unit vector $x$ in five dimensions. Write $D$ for the site distance in the [complete geodesic spectral extension](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L708-L723) and $d(x,y)=D(p(x),p(y))$. We need a global angular calibration $`d(x,y)\le\arccos(x\cdot y)`$, with no pair symmetry. We can freely choose the settings. Rotating a single rigid triangle is a different test.

## 1. The guarantees

Divide each of the ten faces of $[-1,1]^5$ into $m^4$ equal small cubes, $`m\ge4`$ an integer. Test each cube's 16 normalized vertices, their negatives and the ten signed coordinate axes. Ask for every distance in this set. This is at most $8610m^4$ pair queries. Ignore duplicates. Assume
```math
 \big|d(x,y)-|x-y|\big|\le\epsilon
```
on every queried pair. Put $`a=20\epsilon\le1`$, $h=4/m$ and $`B=\sup_{x,y}\big|d(x,y)-|x-y|\big|`$. Then
```math
 \boxed{B\le (2+2/\sqrt3)h^2+40m\sqrt a .}
```
For instance $`\epsilon\le1/(32000m^6)`$ makes the last term at most $1/m^2$. The trivial bound $`B\le\pi`$ is also available.

**Additional nearby pairs.** For any two original grid vertices whose unnormalized cube coordinates differ by at most $4/m$ in each component, test all sign choices of their normalized directions. This still takes $O(m^4)$ readings. There are at most $10(m+1)^4$ raw vertices and each has at most $5^5$ possible neighbors by the grid spacing. Under the same pair tolerance, this gives
```math
 \boxed{B\le (2+2/\sqrt3)h^2+80\sqrt a+800m^2a .}
```
For example $`\epsilon\le 1/(200000m^4)`$ keeps the two new terms together below $1/m^2$.

The tolerances apply to the true deviation. A certified instrument error and the observed deviation can be added. For three distinct readers one may instead test $T(x,y,z)$ within $`\eta`$ of the Euclidean answer with $z$ within angle $`\tau`$ of $y$, using $`\epsilon=\eta+2\tau`$. This follows by [transport](costsphere.md#1-from-three-copies-to-a-wire) in each model and $T(x,y,y)=d(x,y)$. No exact flat region is inferred from noisy readings.

### Choosing the grid for a fixed budget

With $n$ pair readings and a known tolerance $`\epsilon`$, the additional-pair design certifies
```math
 B=O(n^{-1/2}+\sqrt\epsilon).
```
Indeed $315000m^4$ readings suffice by the counts above. Choose
```math
 m=\left\lfloor\min\{(n/315000)^{1/4},a^{-1/4}\}\right\rfloor ,
```
omitting the second term at $a=0$. For $`m\ge4`$, $`m^{-2}\le4(\sqrt{315000/n}+\sqrt a)`$ and $`m^2a\le\sqrt a`$. For smaller budgets or larger errors use $`B\le\pi`$. This choice requires the tolerance in advance.

The [hidden cap](sharp.md#1-an-error-that-a-finite-experiment-can-miss) shows that even at zero error some deviation of order $n^{-1/2}$ can go undetected. Independently, a cap of height $`2\epsilon`$ in that example changes a polar distance by exactly $`\epsilon`$ and no distance by more. These examples leave a gap between $`\epsilon`$ and $`\sqrt\epsilon`$ in the dependence on noise.

## 2. A variance estimate for any signed set

The proof works in any complete geodesic $`\mathrm{CAT}(0)`$ target. We use squared distance comparison
```math
 D(Z,[X,Y]_t)^2\le(1-t)D(Z,X)^2+tD(Z,Y)^2-t(1-t)D(X,Y)^2
```
for the fraction-$`t`$ point on a geodesic. This follows from the midpoint inequality by dyadic subdivision and continuity.

On a finite list of sites $`X_i`$, take nonnegative weights $`v_i`$ of mass $M>0$. Define
```math
 B_v(Z)=\sum_i v_iD(Z,X_i)^2,\quad
 V_v=\min_Z B_v(Z),\quad
 P_v=\tfrac12\sum_{i,j}v_iv_jD(X_i,X_j)^2,\quad
 G(v)=P_v-MV_v.
```
The minimizer $`w_v`$ is the barycenter. Midpoint comparison makes any minimizing sequence Cauchy and proves uniqueness. Applied on the segment from $`w_v`$ to $Z$ and taking $`t\downarrow0`$, squared comparison gives
```math
 B_v(Z)\ge V_v+M D(Z,w_v)^2.
```
Summing with $`Z=X_i`$ and weights $`v_i`$ gives $`G(v)\ge0`$.

**Adding weight at any site cannot decrease $G$.** Indeed evaluating the new minimum at $`w_v`$ gives
```math
 G(v+t e_i)-G(v)
 \ge t\big(B_v(X_i)-V_v-MD(X_i,w_v)^2\big)-t^2 D(X_i,w_v)^2
 \ge -t^2 D(X_i,w_v)^2.
```
Subdivide the addition into $N$ equal steps. Every intermediate barycenter lies within the diameter of the sites from $`X_i`$ by the variance inequality. The total possible decrease tends to zero as $`N\to\infty`$.

Now let $S$ be any finite symmetric set of unit vectors with all its pairs tested. Write $`X_i=p(u_i)`$, $`u_i\in S`$. Squared distances differ from the Euclidean values by at most $`5\epsilon`$. For a probability $`\mu`$ on $S$, put $`x=\sum_i\mu_i u_i`$ and write $`\mu^-`$ for the reflected probability. The measure $`v=\mu+\mu^-`$ has zero Euclidean mean and mass two. Thus $`P_v\le4+10\epsilon`$. At any target point, half the squared distance between opposite sites bounds from below the sum of their two squared distances to the point. Hence $`V_v\ge 2-5\epsilon/2`$. By monotonicity,
```math
 0\le G(\mu)\le G(v)\le15\epsilon.
```
For the Euclidean variance $`V_\mu^0=1-|x|^2`$ we obtain
```math
 -17.5\epsilon\le V_\mu-V_\mu^0\le 2.5\epsilon
```
because $`P_\mu`$ differs from $`V_\mu^0`$ by at most $`2.5\epsilon`$.

## 3. Comparing two barycenters

For probabilities $`\mu,\nu`$ on the same tested set, write $x,y$ for their Euclidean means, $`l=|x-y|`$, and $`L=B_\nu(w_\mu)-V_\nu`$. Then
```math
 D(w_\mu,w_\nu)^2\le L\le l^2+2a,\qquad
 L\ge (1-r)l^2-2a/r\quad(0\lt r\le1).
```
For the upper bound, average the variance inequality of $`\mu`$ over $`\nu`$ and compare the cross distances and both variances with their Euclidean values. The error is at most $`(5+2\cdot17.5)\epsilon`$. For the lower bound use $`V_{\mu+r\nu}\le V_\mu+r B_\nu(w_\mu)`$. In Euclidean space $`V^0_{\mu+r\nu}-V^0_\mu-rV^0_\nu=r l^2/(1+r)`$. The error in this identity for the sites is at most $`20(1+r)\epsilon`$, by normalizing the weights in the preceding variance estimate.

A lower bound on $L$ alone does not bound the distance from below. Suppose now $`\mu_i\ge\theta\nu_i`$ for every $i$, $`\theta>0`$. For $`0\lt t<1`$ contract every site toward $`w_\mu`$ to the fraction $t$ of its original radius. Use a subscript $t$ for the quantities of this new list.

First, $`V_{\mu,t}=t^2 V_\mu`$. The upper bound holds at $`w_\mu`$. For any candidate center, the root mean square distance to the original list is at least $`\sqrt{V_\mu}`$, and the change from contraction is at most $`(1-t)\sqrt{V_\mu}`$ by the triangle inequality in the weighted Euclidean norm. Also $`t^2 P_v-P_{v,t}`$ has nonnegative coefficients by geodesic comparison from $`w_\mu`$. Thus this quadratic and $`G_t(v)`$ are each nondecreasing in the weights. Both scale quadratically. Consequently
```math
 t^2 P_\nu -V_{\nu,t}
 =t^2 P_\nu-P_{\nu,t}+G_t(\nu)
 \le\theta^{-2}(t^2 P_\mu-V_{\mu,t})
 \le t^2 a/\theta^2 .
```
So $`V_{\nu,t}\ge t^2(V_\nu-a/\theta^2)`$. Evaluating at $`w_\nu`$ and using squared comparison gives
```math
 V_{\nu,t}\le (1-t)D(w_\mu,w_\nu)^2+tV_\nu-t(1-t)B_\nu(w_\mu).
```
Rearranging,
```math
 D(w_\mu,w_\nu)^2\ge tL-\frac{t^2 a}{(1-t)\theta^2}.
```
In particular if $`l\le5/4`$ and $`\theta=1/4`$, taking $`r=1-t=\sqrt a`$ gives
```math
 D(w_\mu,w_\nu)^2\ge l^2-22\sqrt a .
```
At $a=0$ pass to the limit in the estimates. At $a=1$ this last bound is trivial.

## 4. A common set of reference points

Consider probabilities $`\nu,\nu'`$ from two possibly different cells, with means $x,y$ and barycenters $U,V$. In each cell all signed axes are included. For $`x\ne y`$ let $`z=(x-y)/|x-y|`$ and $`R=1/(2\sqrt5)`$. Choose axis probabilities $`\alpha_\pm`$ with means $`\pm 2Rz`$. These exist since the hull of the signed axes is the unit ball for the sum of absolute coordinates. Mix each equally with the uniform axis probability, giving means $`\pm Rz`$ and barycenters $`A_\pm`$.

To compare $U$ to $`A_\pm`$, replace the uniform half by the centered probability $`(\nu+\nu^-)/2`$. The resulting probability $`\mu`$ has unchanged mean and dominates $`\nu/4`$. Its barycenter is within $`\sqrt{2a}`$ of $`A_\pm`$ by the upper bound in section 3 at equal means. Distances from $U$ to both of these barycenters are at most $`\sqrt{(5/4)^2+2a}<2`$. Changing the reference point therefore alters squared distances by at most $`6\sqrt a`$. We conclude
```math
 |x\mp Rz|^2-28\sqrt a\le D(U,A_\pm)^2\le |x\mp Rz|^2+2a.
```
The same bounds hold for $V$ and $y$ with these reference points.

In a $`\mathrm{CAT}(0)`$ space the mixed difference of squared distances satisfies
```math
 D(U,A_-)^2+D(V,A_+)^2-D(U,A_+)^2-D(V,A_-)^2
 \le 2D(U,V)D(A_-,A_+).
```
Indeed the sum of squared diagonals of a quadrilateral is at most the sum of squared sides, by applying squared midpoint comparison on one diagonal and the triangle inequality on the other. Thus the right side can first be taken as $`D(U,V)^2+D(A_-,A_+)^2`$. Split these two geodesics into $k$ and $j$ equal pieces respectively, and sum over the $kj$ subrectangles. Mixed differences telescope. The upper bound becomes $`(j/k)D(U,V)^2+(k/j)D(A_-,A_+)^2`$. Approximate the minimizing ratio by positive rationals, including a limit for zero lengths.

The left side is at least $`4R|x-y|-60\sqrt a`$ and $`D(A_-,A_+)\le2R+\sqrt{2a}`$. Using $`|x-y|\le2`$ yields
```math
 D(U,V)\ge |x-y|-74\sqrt a ,
```
since $`(60+4\sqrt2)/(4R)<74`$. This also covers $x=y$.

## 5. Crossing cell boundaries

Every point of the ball of radius $`\rho=1-h^2/2`$ can be represented by a probability supported in a cell along its direction. Indeed let the ray of a unit vector $x$ meet the cube boundary at $`y=\sum_i t_i v_i`$ expressed as a convex combination of cell vertices. Use weights proportional to $`t_i|v_i|`$ at $`u_i=v_i/|v_i|`$. Their mean is $`\beta x`$, with $`\beta\ge\rho`$, because the angle from $x$ to each $`u_i`$ is at most $h$. To see this, radial projection along the segment from $y$ to $`v_i`$ has differential norm at most one, since this segment stays on a cube face. Its length is at most $h$. Mix with the uniform axis probability to reach any shorter radius. On cell boundaries use vertices of the common face so that the same representation works for every incident cell. Use only axes at zero.

Fix such representations and write $W(z)$ for their barycenters. A chord inside the ball splits into at most $20(m+1)+6$ segments each lying in a single cell cone. Indeed the signs of the five coordinates and the comparisons $`z_i=(2j/m-1)z_k`$ for $`i\ne k`$, $`0\le j\le m`$, determine the cells. Each changes sign at most once along a chord, and permanent ties cause no extra change. Section 3 bounds the distance between the two barycenters of each piece by its Euclidean length plus $`\sqrt{2a}`$. Thus the excess on a full chord is at most $`38m\sqrt a`$, since $`m\ge4`$. The lower bound from section 4 applies directly without subdivision.

For the additional nearby tests use an axis-only representation whenever $`|z|\le1/\sqrt5`$. The chord inside this smaller ball has excess at most $`\sqrt{2a}`$. There are at most two outer pieces. Divide each of positive length $l$ into $`N=\lceil 10ml\rceil`$ equal parts. On this outer region the maximum absolute coordinate is at least $1/5$, so the projections of consecutive endpoints onto the cube boundary differ in maximum norm by at most $10$ times the Euclidean distance between these endpoints. Indeed for $`q(z)=\max_i|z_i|`$, subtract $z/q(z)$ and $w/q(w)$, using $`|q(z)-q(w)|\le|z-w|`$ and $`q(z),q(w)\ge1/5`$. This is at most $1/m$. Each contributing raw vertex is within $2/m$ in maximum norm of its projected point. Hence all vertex pairs across the two supports are within $5/m$, which reduces to $4/m$ by the grid spacing. The combined signed set is fully tested. Axis-only endpoints require no extra pairs.

Section 3 now bounds the length of the outer image chain by $`\sqrt{l^2+2aN^2}`$. If $N=1$ the excess is at most $`\sqrt{2a}`$. Otherwise $`N\le20ml`$ and the excess is at most $400m^2 a l$. The entire chord has excess at most $`3\sqrt{2a}+800m^2a`$.

## 6. Returning to the detector

For a unit $x$, use the unscaled probability $`\mu`$ with mean $`\beta x`$ from section 5 and barycenter $U$. Denote the angles to its vertices by $`\theta_i`$. By the variance inequality, angular calibration and the bound on variance error,
```math
 D(p(x),U)^2
 \le \sum_i\mu_i(\theta_i^2-|x-u_i|^2)+|x-\beta x|^2+a
 \le h^4/3+a .
```
Here $`\theta^2-2(1-\cos\theta)\le\theta^4/12`$ and $`1-\beta\le h^2/2`$. Passing to $`W(\rho x)`$ costs at most $`h^2/2+\sqrt{2a}`$ by section 3. Do this at both ends, and allow another $h^2$ for shrinking the Euclidean chord. The total addition to the chord bounds is at most $`(2+2/\sqrt3)h^2+5\sqrt a`$. This gives both estimates of section 1.

Run **python3 -I -B metric/check_noisemesh.py** for [finite tests](check_noisemesh.py) and [output](noisemesh_results.txt). The general estimates rely on the proof above.
