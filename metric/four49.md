# Four fixed readings are optimal at 49 stations for the first two modes

Use the [same two-mode mean experiment](noise49.md). **Four fixed times suffice for the sharp error rate. Every list of three fixed times in a sufficiently short interval fails even with exact data.** The times in the upper bound are $T$ times the fractions $`\delta^3,\delta^2,\delta,1`$, for sufficiently small fixed $`\delta>0`$ and then sufficiently small $T$. Conditioning constants may be large. With [adaptive timing](adapt49.md) three exact readings suffice.

## 1. The two lists of invariants

Use the scaled complex coefficients $x,y$ of weights 3 and 17. The [invariant list](noise49.md#1-eighteen-different-weights) consists of the squared radii, and
```math
 A=\bar x^6 y,\qquad B=xy^8,\qquad
 B_i=x^{1+6i}y^{8-i}\ (0\le i\le8),\qquad
 C_j=\bar x^{6-j}y^{1+8j}\ (0\le j\le6),
```
where $`B_0=B,C_0=A`$. In each list the weights increase in arithmetic progression, from 139 to 147 and from 35 to 833 respectively. Call the six weights $6,34,35,139,147,833$ endpoints.

As in [the stability proof](noise49.md#2-bounding-the-invariant-differences), consider a sequence of two inputs approaching zero and normalize the invariant differences by their Euclidean norm $D>0$. Pass to limits, denoted by brackets, for instance $`[A]=\lim\Delta A/D`$. If stability fails for a fixed schedule, some such unit limit vector gives a zero at every chosen fraction of
```math
 P(t)=\sum_M t^{W_M} L_M([M]),
```
where we multiplied the derivative by $t^2$ and $`L_M`$ is the [injective minimum-weight response](orbit49.md#4-exact-coefficient-certificates). Thus each response magnitude is comparable to the magnitude of its argument. The two squared-radius responses are real.

### Restrictions on a limiting vector

Write $`R=\sqrt{|x||x'|}`$ and $`S=\sqrt{|y||y'|}`$. The phase contribution to a monomial difference is the geometric mean of the magnitudes times the chord between the two unit phases. Its square plus the square of the difference in magnitudes equals the squared absolute difference. Choose any phase at a zero input.

For all interior list entries and both pure powers the magnitude difference is $o(D)$. This follows by differentiation in the two squared radii for powers with exponents zero or at least two and total degree above two. The exceptions $`B_7,C_5`$ have magnitudes $`|x|^{37}|A|`$ and $`|y|^{33}|B|`$ respectively, giving the same bound.

Let $`\alpha,\beta`$ denote the unit phases of $A,B$. The phases of $`B_i,C_j`$ are $`\beta\bar\alpha^i,\alpha\beta^j`$. The chord distance for products is bounded by the sum of chord distances. Thus for $`1\le i\le7`$ the phase contribution for $`B_i`$ is bounded by
```math
 (R^6/S)^i|\Delta B|+i R^{6i-5}S^{7-i}|\Delta A|.
```
Using $`B_8`$ as the reference instead gives the bound with $i$ in the first exponent replaced by $i-8$, $`|\Delta B|`$ by $`|\Delta B_8|`$, and the multiplier $i$ in the second term by $8-i$. Both second terms are $o(D)$. For $`1\le j\le5`$, the analogous first terms are $`(S^8/R)^j|\Delta A|`$ and $`(S^8/R)^{j-6}|\Delta C_6|`$, and the errors are bounded by $`6R^{5-j}S^{8j-7}|\Delta B|=o(D)`$. At $RS=0$ the phase contributions for interior entries vanish directly. The smaller of two bounds is at most their weighted geometric mean. Applying this to the first terms after allowing a common $o(D)$ error yields
```math
 |[B_i]|\le |[B]|^{1-i/8}|[B_8]|^{i/8},\qquad
 |[C_j]|\le |[A]|^{1-j/6}|[C_6]|^{j/6}.
```
Moreover if $`R\le S`$, the same bound before taking geometric means at $i=8$ has multipliers $(R^6/S)^8$ and $8R^{43}/S$, both tending to zero. Hence $`[B_8]=0`$ along that subsequence. If $`S\le R`$, the $j=6$ bound instead uses $(S^8/R)^6$ and $6S^{41}/R$ so $`[C_6]=0`$. At most five endpoints survive.

### When five endpoints survive

In this subsection assume all five endpoints survive, so $[A]$ and $[B]$ are nonzero. If $`[B_8]\ne0`$ we have $`S\le R`$ eventually, $D=O(R^{49})$ by the phase bound for the pure power, and both first radii are asymptotic to $R$. Both second radii are $O(R)$ by their squared difference bound. Then the magnitude difference of $B$ is $o(D)$ by differentiation. Put $p=R^6/S$. The endpoint bound at $i=8$ precludes $`p\to0`$, and the reverse estimate
```math
 |\Delta B|\le p^{-8}|\Delta B_8|+8(S^7/R^5)|\Delta A|+o(D)
```
precludes $`p\to\infty`$ since $`[B]\ne0`$. Here and below one may first work with nonzero inputs by perturbing the sequence by $o(D)$ in invariant coordinates. Pass to a finite positive limit $`p_0`$. Now $`S\sim R^6/p_0`$ so both radii in each pair are asymptotically equal, and the two phases of $A$ approach the same unit number $`\alpha_0`$. In particular
```math
 \Re(\bar\alpha_0[A])=\tfrac12 p_0[|y|^2],\qquad [B_i]=(p_0\bar\alpha_0)^i[B].
```
For the first identity differentiate $`|A|=(|x|^2)^3\sqrt{|y|^2}`$ along the segment in squared radii. The two derivatives tend uniformly to zero and $`p_0/2`$ respectively. The phases coalesce because $D=O(R^{49})$ while $`|A|`$ is of order $R^{12}$. The normalized chord part is bounded and becomes perpendicular to their limiting phase. The radial term survives. For the second identity, replace the second $`\bar\alpha^i`$ by the first in the phase difference. The resulting error after division by $D$ tends to zero since $`R^{6i-5}S^{7-i}\to0`$ also for $i=8$ in this regime.

If $`[C_6]\ne0`$ the same reasoning gives $`R\le S`$, $D=O(S^{49})$ and a finite positive limit $`d_0`$ of $d=S^8/R$. Indeed both second radii are asymptotic to $S$, both first radii are $O(S)$, the magnitude difference of $A$ is $o(D)$ and
```math
 |\Delta A|\le d^{-6}|\Delta C_6|+6(R^5/S^7)|\Delta B|+o(D).
```
The term $R^5/S^7$ need not always be small when $`R\le S`$, but tends to zero if $`d\to\infty`$, which is the only case needed here. Similarly in the preceding reverse estimate $`S^7/R^5\to0`$ for $`S\le R`$. Now $`R\sim S^8/d_0`$, the two phases of $B$ converge to $`\beta_0`$, and
```math
 \Re(\bar\beta_0[B])=\tfrac12 d_0[|x|^2],\qquad [C_j]=(d_0\beta_0)^j[A].
```

Here the derivative of $`|B|=\sqrt{|x|^2}(|y|^2)^4`$ in the first squared radius tends to $`d_0/2`$ and in the second to zero. The phases coalesce since $D=O(S^{49})$ and $`|B|`$ is of order $S^{16}$.

## 2. Four separated times

Suppose counterexamples to the derivative test exist along $`\delta\to0`$. For each of the four sample fractions the largest two endpoint magnitudes $`t^{W_M}|[M]|`$ must be comparable by constants independent of $`\delta`$. Otherwise every other term, including interior terms by geometric interpolation above, is negligible compared to the largest, contradicting injectivity of its response. Take subsequences to stabilize which endpoints are comparable to the maximum, meaning their ratios to it tend to positive numbers.

At successive fractions, the largest weight among such endpoints at the earlier fraction cannot exceed the smallest weight among them at the later fraction. Otherwise the ratio between those two terms would grow without bound as time increases by $`1/\delta`$. Since at most five endpoints are present, **all five must occur**, and the comparable pairs must be successive neighbors in increasing order. All endpoints outside each pair are negligible at that fraction.

For the first three samples the pairs are $(6,34),(34,35),(35,139)$. No interior terms survive relative to the maximum there, by geometric interpolation. Consequently the response directions at weights 35 and 139 tend to the real axis and are opposite to each other. Indeed each pair must cancel to leading order, starting with two real responses. For odd total degree the maps take imaginary inputs to real values and real inputs to imaginary values, with both factors nonzero. Hence $[A],[B]$ approach imaginary directions.

The comparisons also control the radial terms. At $`\delta^3,\delta^2,\delta`$ the three pairs respectively give
```math
 |[|x|^2]|\asymp\delta^{84}|[|y|^2]|,\qquad
 |[|y|^2]|\asymp\delta^2|[A]|,\qquad
 |[A]|\asymp\delta^{104}|[B]|.
```
These are comparisons across the sequence of limiting vectors as $`\delta\to0`$.

If the final pair is $(139,833)$, no interior term contributes there either because the other endpoint of the $C$ list has weight 35. Thus the responses at 35 and 833 must approach the same direction. At the last sample $`|[B]|\asymp |[C_6]|=d_0^6|[A]|`$, so $`d_0\asymp\delta^{-52/3}`$. Hence $`|\Re(\bar\beta_0[B])|/|[B]|=O(\delta^{190-52/3})\to0`$. Since $[B]$ approaches an imaginary direction, $`\beta_0`$ approaches the real axis, so $`[C_6]/[A]`$ approaches a positive direction. The map at 35 sends $i$ to a negative number by the [interval check](check_four49.py), while the [pure-power formula](ring.md#4-a-pure-harmonic-cannot-lose-its-phase-forever) at 833 sends $i$ to a positive number. This is impossible.

In the remaining case the final pair is $(139,147)$ at $t=1$. Thus $`p_0`$ stays bounded above and away from zero by comparability, and $`|\Re(\bar\alpha_0[A])|/|[A]|=O(\delta^2)`$. Thus $`\alpha_0`$ approaches the real axis. Passing to a further subsequence, $`p_0\bar\alpha_0\to\lambda`$ real and nonzero. Dividing by $`|[B]|`$, cancellation at the final time requires
```math
 \sum_{i=0}^8 L_{B_i}(\mathrm i)\lambda^i=0.
```
The response is $`(-\mathrm i)^i(C_+-C_-)`$ in the notation of [the 49-station recurrence](orbit49.md#4-exact-coefficient-certificates), since $`B_i`$ has total degree $9+5i$. Thus the even and odd parts, after removing the factor $`-\mathrm i\lambda`$ from the odd part, must have a common root in $`\lambda^2`$. Their degrees are four and three, both preserved modulo 4663 with $`\sqrt2\mapsto676`$. There their coefficient lists in ascending order are $(632,3404,33,636,1573)$ and $(3866,4006,1065,1928)$, with gcd one by the Euclidean algorithm. Hence their resultant is nonzero already in characteristic zero. This excludes the last case and proves the four-time upper bound using [the common-shift estimate](noise49.md#3-returning-to-one-common-shift).

## 3. Why three fixed readings fail

Work on the [real sine slice](few.md#5-why-three-times-cannot-suffice-for-two-charged-modes), now writing the physical inputs as $`z_1=\mathrm i u,z_2=\mathrm i v`$ for real $u,v$. Reflection again makes all the means real. Different points of this slice cannot be related by a station shift, since both charges are units and the group has odd order.

Fix three distinct positive times in a sufficiently short interval. Regard the three exact means as analytic functions of independent real generators
```math
 U=u^2,\quad V=v^2,\quad A_0=u^6v,\quad
 B_{i,0}=u^{1+6i}v^{8-i},\quad C_{j,0}=u^{6-j}v^{1+8j}
```
with $`0\le i\le8,\ 1\le j\le6`$. These are the same invariants as above with constant phase factors removed. At the origin the response columns for $`U,V,A_0,B_{0,0},B_{8,0}`$ have distinct leading time exponents $4,32,33,137,145$, with nonzero real coefficients by injectivity and reflection. Any three columns are independent for every choice of three such times by the [short-interval Rolle argument](few.md#5-why-three-times-cannot-suffice-for-two-charged-modes). The time threshold may be fixed before choosing the times.

Apply the local analytic inverse of the three-output map restricted to the independent coordinates $`(U,V,A_0)`$ with all other generators set to zero. Denote the new outputs by $F,G,H$. This change preserves exact coincidences. It gives the following identity, with each vector coefficient analytic in all generators,
```math
 (F,G,H)=(u^2,v^2,u^6v)
 +\sum_{i=0}^8 b_i u^{1+6i}v^{8-i}
 +\sum_{j=1}^6 c_j u^{6-j}v^{1+8j}.
```
Write $`\eta`$ for the third entry of $`b_0`$ at zero and $`\gamma`$ for the second entry of $`b_8`$ at zero. Both are nonzero by independence of the corresponding three columns, replacing respectively the third and the second of the chosen basis.

For small $r>0$, prescribe $F=r^2,G=t^2$ continuously for $`r^7\le t\le r`$. There are four branches with
```math
 u=\sigma r(1+o(1)),\qquad v=\rho t(1+o(1)),\qquad \sigma,\rho\in\{-1,1\}.
```
Indeed substitute $`u=rU_1,v=tV_1`$ and divide the first two equations by their respective target values. All correction terms tend uniformly to zero with their first derivatives in $`U_1,V_1`$ on fixed small boxes around the four sign pairs. For division by $r^2$ this follows by total degree. For division by $t^2$, powers of $v$ at least two cause no problem. The last two $B$ monomials contribute at most constant multiples of $r^{43}/t$ and $r^{49}/t^2$. Thus the four simple zeros of the limiting equations persist continuously, for instance by contraction using the inverse derivative at each sign pair.

At $t=r$, the first two outputs imply $`u=\sigma r+O(r^8)`$ and $`v=\rho r+O(r^8)`$. Hence
```math
 H=\rho r^7+\sigma\eta r^9+o(r^9).
```
At $t=r^7$ the $B$ monomials have powers $57-i$ in $r$, and the $C$ monomials powers $13+55j$. The sole correction at order 49 is $`b_8 u^{49}`$. Thus
```math
 u=\sigma r+O(r^{48}),\qquad
 v=\rho r^7-\rho\sigma\gamma r^{42}/2+o(r^{42}),\qquad
 H=\rho r^{13}-\rho\sigma\gamma r^{48}/2+o(r^{48}).
```
For fixed $`\rho`$, compare the two $H$ values on the branches of opposite $`\sigma`$. At $t=r$ the difference has the same sign for both choices of $`\rho`$. At $t=r^7$ it has opposite signs. For one choice of $`\rho`$ this forces equality at an intermediate $t$. The first two transformed readings already coincide there. This gives inequivalent inputs with identical exact data in arbitrarily small disks.

Shorter lists, repetitions and the zero reading at launch cannot improve the result. The lower bound requires times fixed before observing the data.

Run `python3 -I -B metric/check_four49.py` for the [coefficient checks](check_four49.py) and [output](four49_results.txt).
