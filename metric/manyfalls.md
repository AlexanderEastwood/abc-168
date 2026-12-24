# How many unstable falls can a high wave hide?

A wave may agree with the background through a long list of derivatives on the central torus. If it begins high on the [Pell ladder](ladder.md), the same restriction that hides it there forces **many** unstable null orbits elsewhere on the full chart.

Use the [global model and winding notation](degenerate.md) and the [zero-momentum null dynamics](saddle.md). Let $`j\ge3`$ be the first occupied index, so $`q_j\ge99`$ and $`k_j=\sqrt2 m_j`$. Count orbit positions $(x,Y)$ in one full original circle $`Y\bmod\sqrt2\pi`$. Do not identify different positions related by an isometry. In particular these are counts of solutions, not physical species.

## 1. A sharp local count

There are at least $`m_j`$ isolated index $-1$ zeros of $G$ in
```math
 S<10/q_j .
```
Each gives an unstable orbit, and each has a conjugate pair of linearly decaying oscillations in logarithmic time. A pure wave of weight $`q_j`$ has **exactly** this many zeros in the specified region. Thus for $`q_j=99`$ one already has at least 70 positions. Observers need not start on the central torus.

Indeed repeat the [high-mode bound](degenerate.md#2-why-the-high-harmonics-cannot-interfere-too-early) starting at index $j$. With $b=7/3$, $R=10/3$, the absence of a dominating cut up to $X$ gives
```math
 (q_n+2.1)p_n(X)\le1.76\, b R^{n-j},\qquad n\ge j.
```
The proof is identical since all lower terms are absent, the remaining ratios exceed $5.82$, and the scalar term costs at most $1.76$. Choose $X$ at $`S(X)=10/q_j`$, well below $1.49$. The estimate would imply
```math
 S(X)\le\frac{1.76\,b}{q_j(1-R/5.82)}<10/q_j.
```
Hence there is an earlier dominating cut of index $`n\ge j`$. The winding of $G$ on the strip to a far negative cut is exactly $`-m_n`$, because $`\theta_n`$ increases through $`m_n`$ turns and $G$ uses the conjugate representation. Each isolated zero contributes at least $-1$ and every non-isolated component contributes zero by [the index argument](saddle.md#1-a-factorization-and-a-negative-index). This proves the lower bound.

For any such negative-index zero, $`\det A\le0`$ with $A=DG$. The lower root of the characteristic quadratic in $`w=\lambda(\lambda+r)`$ satisfies $`w\le-(1+Q^2)/2`$. Since $`r^2=1.5+Q_Y+Q^2/4\le1.5+10/99+(10/99)^2/32<2`$, that root gives exponents
```math
 \lambda=-r/2\ \pm i\sqrt{-w-r^2/4}.
```
Also $`|r^2-1.5|\le10/q_j+100/(32q_j^2)`$ uniformly, so the leading tidal coefficient $1/(2r^2)$ tends uniformly to $1/3$ as the first occupied weight increases.

In a pure mode write $`q=q_j`$, $`k=k_j`$. The second component of $G$ is $`Q(Q_Y/2-k^2-rq)`$, which forces $Q=0$ here. Then the first component is $`(q+r)Q_Y+r`$, so only negative-slope nodes work. At such nodes put $`p=p_j`$. The equation is $p=r/(q+r)$ with $`r=\sqrt{1.5-p}`$. The right side decreases in $p$, starts positive and is less than $10/q$ throughout. Therefore each negative-slope node contributes once. Their number is $`m_j`$, proving sharpness. This is a count within the stated region, with no exclusion of other orbits beyond it.

## 2. Large amplification before departure

The reduced instability has a tidal consequence, even for trajectories that leave the neighborhood. This part applies to any of the isolated negative-index zeros of [the instability theorem](saddle.md), without a lower weight restriction. Fix the affine normalization $e(0)=1$ and an initial logarithmic time of zero for each test trajectory. Denote its affine tangent by $T$. The [Ricci identity](escape.md#1-finding-an-escaping-orbit) gives at any late section within a small neighborhood
```math
 \log\mathrm{Ric}(T,T)
 =2\int_0^\xi c(t)\,dt+\log\!\left(\frac{(1-x')^2+(Y')^2}{2}\right).
```
The last term stays bounded there. These are normalized null measurements and depend on the affine convention.

* For a simple positive exponent $`\lambda_+`$, follow one solution leaving the equilibrium on the one-dimensional unstable branch. Start it at reduced distance $`\epsilon`$ and stop at a fixed nearby point farther along that branch. Then
```math
 \log\mathrm{Ric}(T,T)\sim \frac{2r}{\lambda_+}\log(1/\epsilon).
```
Indeed the backward construction in [section 2](saddle.md#2-growth-in-the-two-cases) gives distance $`O(\exp(\eta t))`$ as $`t\to-\infty`$ in the original time orientation for any fixed $`\lambda_+/2<\eta<\lambda_+`$. Projecting the differential equation onto the growing direction and integrating after multiplication by $`\exp(-\lambda_+ t)`$ gives a limiting coefficient equal to the selected small initial projection plus an error quadratic in that projection. It is nonzero. The complementary components are $`O(\exp(2\eta t))`$ by the backward construction. Thus the time elapsed is $`\log(1/\epsilon)/\lambda_++O(1)`$ and the deviation of $c$ from $r$ is integrable.

* In the degenerate case use exactly the family $`a=\epsilon`$, $`U=U_0(\epsilon)`$ of [that proof](saddle.md#2-growth-in-the-two-cases) and stop at $`a=a_*`$. Then
```math
 \log\mathrm{Ric}(T,T)\sim
 \frac{2r d_{11}}{\kappa(k-1)}\epsilon^{1-k}.
```
Here $k$ denotes the odd order of the reduced scalar force. Integrate using $c=r+O(a)$ and $`a'=(\kappa/d_{11})a^k(1+O(a))`$ in the invariant region.

The parameter $`\epsilon`$ describes specially chosen reduced initial data. Neither estimate describes the subsequent evolution after leaving or presumes an experimentally controllable launch from the torus.

Run **python3 -I -B metric/check_manyfalls.py** for [the checks](check_manyfalls.py) and [results](manyfalls_results.txt).
