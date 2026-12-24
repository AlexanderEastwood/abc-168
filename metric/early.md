# How early can two different curl powers appear?

In the [hidden-wave chart](pell.md) leave **both the strength and the direction of the boost free**. Hold the primitive square Clifford torus and the dimensionless coupling $S=Kp=1/2$ fixed, where $p$ is the squared radius. Among waves that vary around the torus and vanish on the central leaf, the smallest possible **second distinct power** is 16. Only boosts along a side with $`p|\eta|^2=1`$ attain it. These give precisely the [middle-move recurrence](ladder.md).

There is an inverse result too. Even if $S$ is known only to lie in
```math
\frac{38}{77}\lt S<\frac{20}{39},
```
two such powers through order 16 force $S=1/2$ and that same boost up to square symmetries. Neither endpoint can be included without losing uniqueness. A [three-power test](spectrum.md) gives a wider interval. See also [how to measure the boost and vary the cover](transport.md) and [how fast a signal can disappear](detune.md).

These statements concern the available exponents of the curl profile. A solution may omit any of them. Fast access to two different powers is an extra criterion. The field equations give no reason that nature has to optimize it.

The [ordering theorem](order.md) shows that the same boost minimizes every power from the second onward at the central coupling.

## 1. What is counted

Use physical angular coordinates $`X=(X_1,X_2)`$ of period $`\sqrt{2p}\pi`$ on each side, and the [constant-radius equations](null.md)
```math
\Lambda p+\kappa\sigma+\frac{\kappa\gamma}{2p}=0,\qquad
S=Kp=\kappa\sigma+\frac{\kappa\gamma}{p}.
```
Replace $`\alpha X_1`$ in the [curl construction](pell.md#1-the-mass-term-in-the-mode-equation) by $`\eta\cdot X`$, where $`\eta`$ is any nonzero constant vector. Use real smooth profiles on a common connected $s$ interval containing zero. The curl equation becomes
```math
\sum_i[\partial_{X_i}+\eta_i(1+s\partial_s)]^2 C=2KC.
```
This follows by rotating the axes on the cover, keeping the actual period lattice. At frequency $k$ put $`k_\parallel=k\cdot\eta/|\eta|`$ and $`|k_\perp|^2=|k|^2-k_\parallel^2`$. The two powers on either side of zero are
```math
-1-i k_\parallel/|\eta|\ \pm\ \sqrt{|k_\perp|^2+2K}/|\eta|.
```
Smoothness through zero leaves a single nonnegative integer power $j$ with $`k\perp\eta`$. If $`\eta=0`$ there are no curl modes by the negative Fourier symbol of the Laplacian.

Restrict to $`j\ge1`$ and $`k\ne0`$. A power zero curl would make the bracket nonzero somewhere on the proposed leaf. A spatially uniform curl carries no oscillation around it. We count neither of these nor the separate harmonic profile. Different sine and cosine amplitudes at the same order count once.

All nonzero frequencies perpendicular to one boost lie on a line. Write them up to sign as $`k=\sqrt{2/p}\,m w`$ with $w$ a primitive integer vector, $`N=|w|^2`$, $`m\ge1`$. Set $q=j+1$ and $`a=p|\eta|^2`$. Every allowed pair satisfies
```math
a q^2=2(S+Nm^2).
```
Conversely choose the indicated boost perpendicular to $w$ and superpose any finite set of such modes, retaining the full square in the metric. The curl is the coefficient of the vertical bracket of the angular Ricci planes in the specified frame. Its leading vanishing order is intrinsic. Reading several coefficients uses the specified chart or a comparison of allowed profiles.

## 2. Optimizing over the boost

For two powers write $`2\le q\lt Q`$ and $`1\le m\lt M`$. Eliminating $a$ gives
```math
N\delta(2Qm+\delta)= S(Q^2-q^2),\qquad
\delta=qM-Qm>0 .
```
Take $S=1/2$. Both $q,Q$ have the same parity by the ratio of their squares, since $1+2Nm^2$ and $1+2NM^2$ are odd. If both are even, $`\delta`$ is even. If both are odd, $(Q^2-q^2)/2$ is divisible by four. As $`4\nmid N`$ by primitivity, an odd $`\delta`$ is again impossible.

Suppose $`Q\le17`$. If $`N\delta\ge4`$, the left side is at least $8Q+8$, greater than $(Q^2-4)/2$ throughout this range. Thus $N=1$ and $`\delta=2`$. Also $`4Qm\lt Q^2/2`$, so $`m\le2`$.

* For $m=1$, $(Q-4)^2-q^2=24$. Factoring gives $(Q,q)=(9,1)$ or $(11,5)$. The former violates $`q\ge2`$ and the latter makes $M=13/5$.
* For $m=2$, $(Q-8)^2-q^2=72$. The original equation gives $Q>16$, hence $Q=17$, $q=3$ and $M=12$.

This forces $a=1$ and $w$ along a coordinate axis. Conversely these values give $q^2-2m^2=1$ with first positive powers 2 and 16. Both vanish through first order, so adding that requirement to preserve the linearized return maps gives the same optimum.

## 3. The exact interval and its limits

For $`Q\le17`$ and $`S\le20/39`$, the same elimination gives
```math
N\delta m\lt SQ/2\le170/39<5 .
```
Thus $N$ is 1 or 2, since 3 is no sum of two squares and 4 is imprimitive. The following finite check is exhaustive. For $`2\le q\lt Q\le17`$, try $N$ in $`\{1,2\}`$ and positive $`m,\delta`$ with $`N\delta m\le4`$. Keep integral $`M=(Qm+\delta)/q`$, then evaluate $S$ by the elimination identity. In the **closed** interval only three rows survive.

| $S$ | $q$ | $Q$ | $N$ | $m$ | $M$ |
|---:|---:|---:|---:|---:|---:|
| $38/77$ | 2 | 9 | 2 | 1 | 5 |
| $1/2$ | 3 | 17 | 1 | 2 | 12 |
| $20/39$ | 4 | 17 | 1 | 2 | 9 |

These are actual parameters. For any $S>0$ one can choose $`p=\kappa=1`$, $`\sigma=\gamma=S/2`$ and $`\Lambda=-3S/4`$, then recover $a$ from either mode.

Other hypotheses matter as well. If the central leaf condition is dropped, $S=1/2$, $a=3$, $N=1$ admits $(q,m)=(1,1),(9,11)$ with powers zero and eight. Allow a uniform curl and $S=1/2$, $a=1/4$ permits $(q,m)=(2,0),(6,2)$ on an axis. On a fivefold cover in the frequency direction, $N$ in the formula is replaced by $1/25$ for that direction. With $S=1/2$, $a=3/25$ the pairs $(3,1),(5,5)$ work. Even with the original torus and coupling, $a=1/3$ gives $(3,1),(27,11)$ along an axis, allowing a different infinite sequence by the [nonsquare criterion](pell.md#4-which-fixed-rates-permit-unbounded-orders-of-curl).

Run `python3 -I -B metric/check_early.py` for [exact checks](check_early.py) and [results](early_results.txt).
