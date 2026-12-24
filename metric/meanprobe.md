# An explicit error bound for a rotating triangle

**Nearly reaching the maximum on average limits the error at every angle.** The relative root mean square error stays controlled even for nearby pairs. A uniform guarantee in every orientation is harder. A [small hidden cap](sharp.md) gives a precise reason.

Keep the rotating triangle assumptions in [the mean test](costsphere.md#what-a-single-rotating-triangle-can-certify-without-pair-symmetry). Measure costs in units with $L=1$. We need no invariance of individual distances. Let $P$ be the sum of the three chord lengths and set $`a=P/2-\mathbb E_R T`$. Select a longest edge of angular length $h>0$ and put $`c(t)=2\sin(t/2)`$. Write
```math
 M_t=c(t)^2-\mathbb E_R d(Rx,Ry)^2,\qquad x\cdot y=\cos t.
```
All of these numbers are nonnegative. There is a uniform bound
```math
 0\le M_t\le M_\pi\le
 \frac{4c(h)a}{\sin^2(h/2)(1-(h/2)\cot(h/2))}.
```
Indeed, average the unsymmetrized squared comparison of the two crossing segments over rotations before identifying any equal-angle terms. This preserves the recurrence and the comparison sequence in [the chord argument](flat.md). Each of its terms is linear in squared distances. The angular upper bound on the first grid step is unchanged. This proves the first two inequalities and the single-angle lower bound on $`M_h`$ in terms of $`M_\pi`$. The mean distance on any edge falls short of its chord by at most $2a$, since all three shortfalls are nonnegative and their sum is at most $2a$. Cauchy–Schwarz bounds $`M_h`$ by $4c(h)a$.

### Controlling the variation across orientations

For each $t$ and each pair at angle $t$ we have
```math
 \left(\mathbb E_R|d(Rx,Ry)-c(t)|^2\right)^{1/2}
 \le (2+3/\sqrt{2})\sqrt{M_\pi}.
```
For the proof first fix a great circle and use the planar majorizer $Z$ from the rotating triangle argument. All norms below are mean square norms over the starting angle $u$. Write $`w_t(u)`$ for the actual distance of the two sites starting at $u$ with angular separation $t$, and $`b_t(u)=|Z(u+t)-Z(u)|`$. Put $`q_t=c(t)^2-\|w_t\|_2^2`$. The majorizer gives $`0\le w_t\le b_t`$ and $`\|b_t\|_2\le c(t)`$, so $`\|b_t-w_t\|_2\le\sqrt{q_t}`$.

Write $`Z=Z_0+H`$ with the constant and first harmonics in $`Z_0`$. Put $`e=q_\pi/4`$. Parseval on the antipodal difference together with $`|Z'|\le1`$ gives
```math
 1-e\le \|b_\pi\|_2^2/4
 \le\|Z_0'\|_2^2+\|H'\|_2^2/9
 \le 1-8\|H'\|_2^2/9.
```
The coefficient comes from odd frequencies of absolute value at least three. Thus $`\|H'\|_2\le 3\sqrt{e/8}`$, and $`\|1-|Z'|\|_2\le\sqrt{e}`$ since $`(1-|Z'|)^2\le1-|Z'|^2`$. The first harmonic increment is exactly $`c(t) Z_0'(u+t/2)`$. The remainder has increment norm at most $`c(t)\|H'\|_2`$ by the same multiplier inequality used in the mean test. It follows that
```math
 \|b_t-c(t)\|_2\le c(t)\left(\sqrt{e}+2\|H'\|_2\right)
 \le (1+3/\sqrt{2})\sqrt{q_\pi}.
```
Combine the two bounds and average over great circles with Minkowski's inequality. Since $`\mathbb E q_t=M_t\le M_\pi`$, this proves the estimate without a measurable choice of planar majorizers.

### Relative error at short distances

For every increment $t$ the stronger bound is
```math
 \boxed{\left(\mathbb E_R |d(Rx,Ry)-c(t)|^2\right)^{1/2}
 \le \left(\tfrac12+\tfrac5{2\sqrt 2}\right)c(t)\sqrt{M_\pi}.}
```
Here is why averaging preserves enough geometry. Put $p(x)$ for the site at setting $x$. Associate to $x$ the continuous function $`R\mapsto p(Rx)`$ with values in the complete geodesic spectral extension. Use the root mean square distance on these functions. This is a metric by Minkowski and full support of uniform rotations. Pointwise interpolation gives geodesics, continuous by convexity of distance. Integrating the squared comparison proves it again for this metric. The completion retains this property because interpolation is nonexpansive in the two endpoints with the usual convex weights, hence passes to limits. This gives a complete $`\mathrm{CAT}(0)`$ target. We need no spectral structure on the space of functions.

In this target the distances $`\rho(t)=\sqrt{c(t)^2-M_t}`$ are rotation invariant and angularly 1-Lipschitz. The [antipodal polygon proof](flat.md#3-from-antipodes-to-all-short-distances) uses only this comparison geometry and gives $`\rho(t)\ge(D-1)c(t)`$ with $`D=\sqrt{4-M_\pi}`$. For $`D\ge1`$,
```math
 M_t\le c(t)^2 D(2-D)\le c(t)^2 M_\pi/2 .
```
For $`D<1`$ the last bound follows from $`M_\pi>3`$. Retain the factor $c(t)$ in the Fourier bound on $`b_t`$ and use this improved bound for the error between $`w_t`$ and $`b_t`$. The resulting constant is $`1/\sqrt2+(1+3/\sqrt2)/2`$.

For an example with some distances exceeding their chord, take the Euclidean sites
```math
 p(x)=\left(sx,\sqrt{1-s^2}\arcsin(x_1)\right),\qquad 0\lt s<1.
```
Latitude equals $`\pi/2`$ minus the angular distance from the pole. Thus one is a valid angular Lipschitz constant, approached on short meridian arcs. Polar antipodes cost $`\sqrt{4s^2+\pi^2(1-s^2)}>2`$, while equatorial antipodes cost $2s$. This illustrates why the averaging step matters.

### From an average to the worst direction

The rotation orbit of an ordered pair has at most seven dimensions. Here is a direct bound without constants from manifold charts. Sample a uniform orthonormal frame $X,V$ of two vectors in five dimensions, and take the pair $`X, X\cos t + V\sin t`$. For a fixed reference frame $x,v$, ask that $X$ lie in a cap of radius $r$ about $x$ and that $V$ be within angle $r$ of $v$ transported by a minimal rotation taking $x$ to $X$. The second cap is in the orthogonal three-sphere. Both members of the sampled pair are within $2r$ of their intended partners in angular distance. Indeed the first rotation moves every vector by at most $r$ and the adjustment fixing $X$ moves every vector at most $r$. Thus the change in distance is at most $4r$.

For $`0\lt r\le\pi/2`$ a cap on the unit $k$-sphere has probability at least $`A_k r^k`$, where $`A_k=(2/\pi)^{k-1}/(k\pi)`$, by integrating $`\sin^{k-1} s`$ and using $`\sin s\ge 2s/\pi`$. The combined event has probability at least $`A_4 A_3 r^7`$. If the absolute error at a pair is $b>0$, set $r=b/8$ (valid since $`b\le\pi`$). On this event the error is at least $b/2$. Consequently
```math
 \sup_{x,y}|d(x,y)-|x-y||\le
 \left(\frac{4\cdot8^7(2+3/\sqrt 2)^2}{A_4 A_3} M_\pi\right)^{1/9}.
```
This bound is explicit and can be very loose. It does not assert optimality. It controls pair costs, with the fixed triangle mean as input.

The [stronger uniform bound](sharp.md) improves the exponent to $1/6$. For a finite way to approximate the required mean using forward moves, see [the rotation construction](orbitcost.md).

Run **python3 -I -B metric/check_meanprobe.py** for [numerical tests](check_meanprobe.py) and [output](meanprobe_results.txt). The continuum estimates use the argument above.
