# Every nonzero Pell wave admits a singular fall

The [generic argument](global_wave.md) required regularity of the level $V=0$. We can avoid this level entirely.

**For every nonzero smooth global profile in the fixed Pell model without constant curl, there is a null orbit and there are timelike observers reaching divergent tidal curvature in finite affine parameter.** The normalized divergence rate can even be kept within a fixed range, independently of the number, phases and amplitudes of the harmonics. Infinite series are allowed. No random choice of coefficients or shared node is needed.

The result uses the full continuation of the assumed Einstein–Hopf metric, with the [causality qualifications](escape.md). The observers can start away from the central torus. In particular, finding this orbit does not prove that any specified launch encounters it.

[At least one escaping orbit is unstable](saddle.md), even if the linearized system has no growing direction. [Starting higher on the ladder](manyfalls.md) forces many such positions.

## 1. The vector to be wound

Use the [notation and convergence](global_wave.md#1-precise-statement) on $s>0$, $`x=\log s`$. Number the modes by $`n=1,2,\ldots`$, writing $`q_n=3,17,99,\ldots`$, $`k_n=\sqrt{q_n^2-1}`$ and
```math
 \theta_n=k_n Y+\phi_n,\qquad p_n=k_n A_n\exp(q_n x),\qquad
 Q=\sum_n (p_n/k_n)\sin\theta_n,\qquad S=\sum_n p_n .
```
Here $`A_n\ge0`$ and missing modes have $`p_n=0`$. The thresholds below concern the known functions $`p_n(x)`$, not measurements by an observer. By absolute convergence on compact sets, $S$ increases continuously from zero to infinity for any nonzero wave. Set
```math
 V=3+Q^2/2+2Q_Y,\qquad r=\sqrt{V/2},\qquad
 H=\nabla V+2r(1+Q_Y,-Q_x).
```
We prove there is a compact region of nonzero boundary winding of $H$ in $`S<1.49`$, strictly inside $V>0$. At its interior zero the [null orbit](escape.md#1-finding-an-escaping-orbit) and [nearby massive observers](escape.md#4-why-massive-observers-can-fall-into-it) satisfy
```math
 \lim_{\tau\uparrow\tau_*}(\tau_*-\tau)^2\mathrm{Ric}(T,T)=1/(2r^2),\qquad 0.1\lt r<1.76.
```
Indeed $`r^2=1.5+Q_Y+Q^2/4`$ and $`|Q_Y|\le S`$. The construction needs only the local equations near a zero, even if that zero is degenerate. A compact winding region in $V>0$ also makes the existence conclusion stable under sufficiently small perturbations on that region through two derivatives.

Use the complex field $`F=(H_x-iH_Y)/2`$, where subscripts on $H$ denote components. A nonzero boundary winding forces an interior zero, and the sign reversal in this convention has no effect on existence. For $`d_n=q_n/k_n`$ direct differentiation gives
```math
 F=r+\sum_n p_n M_n,\qquad
 M_n=(q_n+r)\cos\theta_n+i(k_n+r d_n)\sin\theta_n
 +\frac Q2(d_n\sin\theta_n-i\cos\theta_n).
```
We regard $`M_n`$ as a perturbation of $`(q_n+r)\exp(i\theta_n)`$. The error is at most
```math
 |q_n-k_n-r(d_n-1)|+d_n|Q|/2 .
```
Whenever $`S<1.5`$, $V>0$, $`|Q|\le S/\sqrt8`$, $`r<1.76`$ and $`d_n\le3/\sqrt8`$. Consequently
```math
 |M_n|\le q_n+2.1,\qquad
 |M_n-(q_n+r)\exp(i\theta_n)|\le0.31\quad(n\ge3).
```
For the first bound use $`k_n+r d_n\le q_n+r`$ since $`r\lt k_n`$. For the second use $`q_n\ge99`$.

## 2. Why the high harmonics cannot interfere too early

If $F$ winds nontrivially on a circle with $`S<1.49`$, the strip to a sufficiently negative left circle already works. The left circle has positive real part for $F$ since $`F\to\sqrt{3/2}`$ uniformly there. Here we derive a bound that holds in the absence of any such winding circle.

Fix a cut $x=X$ with $`S(X)<1.5`$. Put
```math
 C=1.76+5.1p_1(X)+19.1p_2(X),\qquad R=10/3,\qquad b=7/3 .
```
If **no single mode $`n\ge3`$ dominates** at its own earlier cut $`X-0.61/q_n`$, in the sense made explicit below, then
```math
 u_n=(q_n+2.1)p_n(X)\le Cb R^{n-3},\qquad n\ge3 . \tag{1}
```
Indeed if this fails choose $n$ maximizing $`u_n/(CbR^{n-3})`$, with maximum $D>1$ attained by convergence. On its earlier cut the contribution of this mode has modulus at least
```math
 0.975\exp(-0.61) u_n .
```
This follows from $`(q_n-0.31)/(q_n+2.1)>0.975`$. The scalar, first two modes and all intervening modes contribute at most
```math
 C+DCb\sum_{j=3}^{n-1}R^{j-3}\le DC R^{n-3}=u_n/b.
```
Here $b=R-1$. All higher modes together contribute at most
```math
 u_n\sum_{\ell\ge1}R^\ell\exp(-0.61\cdot5.82^\ell)
 \lt u_n(0.029 R+0.0001).
```
The [recurrence](ladder.md#1-the-same-integer-matrix) gives $`q_{n+1}/q_n>5.82`$ for $`n\ge3`$, starting with $577/99$ and using the increasing map $`t\mapsto6-1/t`$. The displayed sum bound uses the first term separately and a geometric bound from the second. Since
```math
 0.975\cdot0.543>1/b+0.029 R+0.0001,\qquad \exp(-0.61)>0.543 ,
```
the selected mode strictly dominates all other contributions combined. This forces nonzero winding on that circle by straight deformation first to $`p_nM_n`$, then to $`p_n(q_n+r)\exp(i\theta_n)`$ using the error bound. Thus (1) holds whenever none of those circles carries a nonvanishing field of nonzero winding. Zeros on other circles do not affect this implication.

## 3. Reaching the two small test circles

Consider these alternatives. Use the first applicable one, with $`X_0`$ the indicated cut.

* **First mode.** If $`p_1`$ reaches $0.34$ while $`p_2\le0.012`$, take this cut.
* **Second mode.** Otherwise, if the second mode occurs, take $`p_2=0.12`$. There $`p_1\le0.34\cdot 10^{3/17}<0.511`$ by the exponential powers. The bound holds also when the first mode is absent.
* If neither mode occurs, only the estimate of section 2 is needed.

Suppose no compact winding region as claimed exists in $`S<1.49`$. Then (1) holds whenever $`S(X)<1.49`$. Move to the right of $`X_0`$ by $`\log f/17`$, with $f=10$ in the first case and $f=2.5$ in the second. Up to this enlarged cut we have $`p_1\le0.601`$ and $`p_2\le0.30`$. Indeed in the second case $`p_1\le0.34\cdot25^{3/17}`$ there, and the first case gives the smaller bound $`0.34\cdot10^{3/17}`$. Thus $`C<10.56`$. Whenever $`S<1.49`$ up to that enlarged cut,
```math
 S\le0.601+0.30+\frac{10.56 b}{99(1-R/5.82)}<1.49 .
```
The strict numerical margin excludes a first contact with $1.49$ by continuity. If neither mode occurs the same estimate would hold everywhere up to first contact, impossible since $S$ is unbounded.

Applying (1) at the enlarged cut and shrinking back to $`X_0`$ gives
```math
 E(X_0)=\sum_{n\ge3}(q_n+2.1)p_n(X_0)
 \le 10.56 b\sum_{\ell\ge0}R^\ell f^{-(99/17)5.82^\ell}.
```
This is less than $0.001$ in the first case and $0.122$ in the second. Throughout $`x\le X_0`$ one has $`E(x)\le E(X_0)\exp(99(x-X_0))`$. In particular $`S(X_0)<0.64`$.

## 4. Winding with just the first two phases

**First case.** At $`X_0`$ write $`\theta_1=\pi+\theta`$ and $`p=p_1=0.34`$. Then $`|Q|\le0.123`$ and $`1.06\lt r<1.37`$. Compare $F$ with
```math
 F_0=r-p(3+r)\exp(i\theta).
```
The error is at most $`0.34(0.12+0.066)+0.012(18.44)+0.001<0.286`$. This uses $`|3-\sqrt8-r(3/\sqrt8-1)|<0.12`$ and the direct matrix bound $`|M_2|\le17+r+d_2|Q|/2`$. For $`\cos\theta\ge0.9`$, $`r^2\le1.5-0.34(0.9)+0.012+0.001+0.123^2/4`$, so $`r<1.102`$. Hence $`|F_0|\ge1.02-0.66r>0.29`$. For $`\cos\theta\le0.9`$ use
```math
 |F_0|^2\ge 0.2 r p(3+r)>0.25 .
```
Thus $F$ winds like $`F_0`$, which winds nontrivially since $p(3+r)>r$ throughout the circle.

**Second case.** Use $`\theta_1=\pi+\theta`$ even if $`p_1=0`$, choosing an arbitrary phase then. Since $`k_2=6k_1`$ we can write $`\theta_2=6\theta+\phi`$. Throughout $`x\le X_0`$ we have
```math
 |Q|<0.19,\quad 0.92\lt r<1.47,\quad
 E(x)\le(0.122/0.12)p_2(x).
```
Writing $`p=p_1(x)`$, approximate $F$ by
```math
 r-p(3+r)\exp(i\theta)+p_2(17+r)\exp(i(6\theta+\phi)).
```
The error is bounded by $`0.23p+0.14p_2+E`$. Indeed the two diagonal mismatches are below $0.12,0.03$, respectively, and $`d_1|Q|/2<0.101`$.

Choose one angle $`\theta_+`$ in $[0.1,0.8]$ with $`\sin(6\theta_++\phi)<-0.45`$, and one $`\theta_-`$ in $[-0.8,-0.1]$ with $`\sin(6\theta_-+\phi)>0.45`$. This is possible since each phase interval has length $`4.2>\pi+2\arcsin(0.45)`$. On these two radial sides the imaginary part of $F$ is strictly negative and positive, respectively. Both leading imaginary contributions have the requested sign. Their combined magnitude is at least $`3p\sin(0.1)+17(0.45)p_2`$, greater than the error.

On the outer arc $`x=X_0`$, $`\theta_-\le\theta\le\theta_+`$, we have
```math
 |r-p(3+r)\exp(i\theta)|<1.66.
```
Use $`\cos\theta>0.69`$ in the squared norm, which is convex separately in $p$ and $r$ so it suffices to check the four corners of $`[0,0.511]\times[0.92,1.47]`$. Since $`1.66+0.23(0.511)+0.14(0.12)+0.122<17(0.12)`$, the second rotating term dominates on this arc.

Close the sector at a sufficiently negative left cut where $`\Re F>0`$. Along the outer arc deform to the second rotating term alone. Along each radial side perform the same deformation toward the second rotating term with a continuous cutoff from one at the outer edge to zero at the inner edge. Both the original field and the second term have the required imaginary sign everywhere on that side. The angle on the outer arc now strictly increases from the upper half-plane to the lower one, crossing the negative real ray at least once. No other side crosses this ray. Thus the winding is nonzero.

Run **python3 -I -B metric/check_degenerate.py** for the [numerical inequalities](check_degenerate.py) and [results](degenerate_results.txt).
