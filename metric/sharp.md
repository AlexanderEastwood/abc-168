# How well can a bad direction hide?

Use the [rotating-triangle notation](meanprobe.md), with a valid angular Lipschitz bound normalized to one. Let $d(x,y)$ denote the distance of the two sites at unit settings $x,y$ on $S^4$. Put
```math
 B=\sup_{x,y}\big|d(x,y)-|x-y|\big|,\qquad
 M=4-\mathbb E_x d(x,-x)^2
```
for uniform $x$. Then
```math
 \boxed{B\le 2200\, M^{1/6}.}
```
The [mean bound](meanprobe.md) controls $M$ by the shortfall of any one fixed nontrivial rotating triangle. No pair symmetry is needed. The exponent improves the elementary cap argument for sufficiently small errors. The constant here is deliberately loose, so one should take the minimum of the available bounds. We also show that **no exponent above $1/3$ can hold** even for Euclidean placements. The optimal exponent is open here.

## 1. An error that a finite experiment can miss

Use the [Euclidean spectral model](flat.md#5-a-control-against-overinterpretation) with site
```math
 p_w(x)=x-\tfrac12(x_1-1+w)_+e_1,\qquad 0\lt w\le1.
```
It halves the vertical slope in a cap of height $w$, leaves every other point fixed, and preserves distinctness. Every chord contracts weakly. The angular Lipschitz constant is exactly one by testing short arcs outside the cap. Every displacement is at most $w/2$ in the same coordinate direction, so $B=w/2$, attained on the polar pair.

The density of $`x_1`$ is $`3(1-x_1^2)/4`$ by the polar area element $`\sin^3\theta\,d\theta`$. Thus the cap has probability $`\mu=3w^2/4-w^3/4`$ and the mean displacement is
```math
 J=\frac38\int_0^w(w-s)(2s-s^2)\,ds=\frac{w^3}{8}-\frac{w^4}{32}.
```
The loss on each edge is at most the sum of its endpoint displacements. The squared antipodal loss is at most four times the ordinary loss, giving $`M\le 8J`$. Every triple in this Euclidean space costs its half-perimeter by the [flat law](costsphere.md#the-costs-on-a-flat-ball), hence the mean shortfall $a$ from any fixed triangle satisfies $`a\le 3J`$. Since $B=w/2$, either an $`O(M^\gamma)`$ or an $`O(a^\gamma)`$ uniform bound would require $`\gamma\le1/3`$.

For example, $w=1/10$ changes one distance by $0.05$ while the mean cost of every triangle differs by at most $0.000365625$. One can compute $M$ exactly. Inside the cap, with $h=(w-s)/2$, the squared antipodal loss is $4(1-s)h-h^2$. Integrating over both caps gives $M=w^3-13w^4/16+13w^5/80$.

There is also a **finite sampling obstruction**. Fix any $`n\ge1`$ tested triples. With $`w=1/(2\sqrt n)`$, a uniformly rotated cap contains at least one tested vertex with probability at most $`3n\mu\le 9/16`$. Choose an orientation that misses every vertex. All measured values then match the exact flat model, while some distance differs by $`1/(4\sqrt n)`$. This works even for a deterministic adaptive test by first recording its queries on the flat model. The obstruction also applies to randomized tests. For each random seed, the probability over cap orientations of matching the entire flat transcript is at least $7/16$. Averaging over seeds gives a single cap orientation for which the match probability over seeds is at least $7/16$. If the test accepts the flat model with probability $`1-\eta`$, that alternative is accepted with probability at least $`7/16-\eta`$. This conclusion presumes a budget of at most $n$ triples and no further observables.

## 2. One good circle controls all its pairs

Fix a great circle $C$, parametrized by angle $u$. Use normalized angular averages. For an increment $`t\in[0,\pi]`$, let $`w_t(u)`$ be the distance between the two sites, $`c(t)=2\sin(t/2)`$ and $`q_t=c(t)^2-\mathbb E_u w_t^2`$. Write $`q(C)=q_\pi`$. We claim
```math
 \sup_{u,t}|w_t(u)-c(t)|\le 24\sqrt{q(C)}.
```
The averaged [crossing comparison](flat.md#2-the-chord-upper-bound) applies within one circle because every term is linear in squared distances, with an angular average independent of the starting point. It gives $`0\le q_t\le q_\pi`$. With $`\theta=2t`$, $`\alpha=t`$ it gives
```math
 q_{2t}\ge\left(1+\frac{\sin(3t/2)}{2\sin(t/2)}\right)q_t\ge2q_t
 \qquad (0\lt t\le\pi/3).
```
Double until the angle exceeds $`\pi/3`$. Then $`q_t\le(3t/\pi)q_\pi\le (3/2)c(t)q_\pi`$.

For the [planar majorizer](meanprobe.md#controlling-the-variation-across-orientations), write $`Z=Z_0+H`$ with $`Z_0`$ the constant and first harmonics. Put $`b_t(u)=|Z(u+t)-Z(u)|`$, so $`b_t\ge w_t`$. Write $`s=\sqrt{q_\pi}`$. The Fourier estimates there give
```math
 \|H'\|_2\le 3s/\sqrt{32},\qquad
 \|1-|Z_0'|\|_2\le (1/2+3/\sqrt{32})s.
```
We have $`\|Z_0'\|_\infty\le\sqrt2`$ by Cauchy–Schwarz on the two modes and $`\|Z_0'\|_2\le1`$. The function $`|Z_0'|^2-1`$ has only frequencies $0,2,-2$. Thus
```math
 \|1-|Z_0'|\|_\infty
 \le \|1-|Z_0'|^2\|_\infty
 \le \sqrt3(1+\sqrt2)(1/2+3/\sqrt{32})s<\tfrac92 s
```
when $s>0$, with zero bound at $s=0$. Integrating $H'$ gives $`|H(u+t)-H(u)|\le\sqrt{2\pi t}\|H'\|_2`$. The first harmonic increment is $`c(t)Z_0'(u+t/2)`$. Together these give $`|b_t-c(t)|\le12s`$ everywhere.

For the lower bound suppose $`c(t)-w_t(u)=\delta>24s`$. In a radius $`\delta/8`$ around $u$, the distance $`w_t`$ changes by at most $`\delta/4`$, so $`w_t\le c(t)-3\delta/4`$ while $`b_t\ge c(t)-\delta/2`$. Hence $`b_t^2-w_t^2\ge \delta c(t)/8`$ on that interval. Averaging, using $`\mathbb E b_t^2\le c(t)^2`$, gives
```math
 \frac{\delta^2 c(t)}{64\pi}\le q_t\le \tfrac32 c(t)s^2.
```
This contradicts $`\delta>24s`$ and proves the claim.

## 3. Finding a nearby good circle

We give the details of a polynomial averaging argument because a direct count of orientation parameters gives a weaker exponent. The key is that $q(C)$ is nonnegative, and is the circle average of a function on the **four-dimensional sphere**,
```math
 f(x)=4-d(x,-x)^2.
```
The function $f$ itself can have either sign. The mean of $q(C)$ over uniformly rotated circles is $M$.

Take a positive integer $m$. For $`R\in SO(5)`$ put $`\cos\theta=(\mathrm{tr}\,R-1)/4`$, $`0\le\theta\le\pi`$. A real rotation in five dimensions fixes some axis, so the ratio lies in $[-1,1]$. Average rotations with density relative to Haar measure proportional to
```math
 K(R)=\left(\frac{\sin(m\theta/2)}{m\sin(\theta/2)}\right)^{100}.
```
Use the continuous value at zero. This is a polynomial of degree at most $N=50(m-1)$ in the trace because the squared ratio is the squared modulus of the average of $m$ consecutive unit phases. Denote expectation under this probability by $`\mathbb E_K`$.

**Dimension bound.** The smoothed $`Q(C)=\mathbb E_K q(RC)`$ is the circle average of $`F(x)=\mathbb E_K f(Rx)`$, a polynomial on the sphere of degree at most $N$. To see this, condition Haar measure on $Rx=y$. By simultaneous rotation of coordinates we may take $`x=e_1`$ and $`y=t e_1+\sqrt{1-t^2}e_2`$ for $`t=x\cdot y`$. A conditional rotation is the corresponding plane rotation multiplied on the right by $`\mathrm{diag}(1,U)`$ for Haar $`U\in SO(4)`$, by invariance on the stabilizer. Its trace is $`t(1+U_{11})+U_{22}+U_{33}+U_{44}`$. Thus the averaged kernel is polynomial in $`x\cdot y`$ and integrating against $f(y)$ gives the assertion.

The space of such circle averages is rotation invariant and has dimension at most
```math
 D=\binom{N+4}{4}+\binom{N+3}{4}\le (50m)^4/12.
```
Indeed replace $`x_5^2`$ by $`1-\sum_{i=1}^4x_i^2`$. For a real orthonormal basis $`v_j`$ of this space in the uniform circle measure, $`\sum_j v_j(C)^2`$ is constant by rotation invariance, equal to the dimension by integration. The kernel $`\sum_j v_j(C)v_j(C')`$ therefore has absolute value at most $D$ and reproduces $Q$. As $`Q\ge0`$ and its integral is $M$,
```math
 Q(C)\le D M.
```

**Concentration bound.** The weighted probability that $`\theta>20/m`$ is less than $1/2$. Here is an elementary estimate. In the Frobenius norm $`\|I-R\|_F=4\sin(\theta/2)`$ lies between $`4\theta/\pi`$ and $`2\theta`$. Write $p$ for Haar probability of $`\theta\le1/m`$. For $`x\ge20`$, the Haar probability of $`\theta\le2x/m`$ is at most $(8x)^{25}p$. Indeed cover the rotations in the ambient ball of radius $4x/m$ by balls of radius $`4/(\pi m)`$ centered on those rotations. A maximal separated set of centers has at most $`(1+2\pi x)^{25}`$ elements by packing disjoint half-radius balls in the $25$ matrix coordinates. Each ball has Haar mass at most $p$ by translation invariance.

The normalizing integral of $K$ is at least $`(2/\pi)^{100}p`$. On $`x/m<\theta\le2x/m`$, the kernel is at most $`(\pi/x)^{100}`$. The weighted probability is therefore at most
```math
 (8x)^{25}(5/x)^{100}=(5000/x^3)^{25}.
```
Summing at $`x=20\cdot2^j`$ for $`j\ge0`$ proves the concentration bound.

**Combining the estimates.** Some $R$ has $`\theta\le20/m`$ and $`q(RC)\le 2DM`$ by the two bounds. Every unit vector moves through angle at most $`\pi\theta`$, by the Frobenius estimate and the chord comparison on the unit sphere. Moving both sites back and using section 2 gives, uniformly in $C$,
```math
 B\le 40\pi/m+24\sqrt{2DM}\le 126/m+24500m^2\sqrt M.
```
For $M=0$ let $m$ grow. Otherwise set $u=M^{-1/6}$. If $`u\ge12`$, take $`m=\lceil u/12\rceil\le u/6`$ to get $`B\le (1512+24500/36)/u`$. For $`u<12`$ use $`B\le\pi`$. This gives the advertised bound.

Run **python3 -I -B metric/check_sharp.py** for [checks](check_sharp.py) and [results](sharp_results.txt). The tests cover finite identities and inequalities. The continuum statements rely on the proof.
