# When every outgoing spin is discarded

There are two ways to lose part of the experiment. [Recording every path](spins.md) can leave the spins informative. **Throwing away every outgoing spin can also preserve the best precision, if the paths remain coherent.** Losing both records eliminates the signal in the model below.

The construction needs a reproducible spin preparation device at the source and controlled phase at the interferometer. No spin readout at the destination is used. Here is a quantitative version allowing an imperfect path marker.

## 1. Experiment and theorem

Use the [forward arms](wilson.md) and [smoothness class](precision.md), with $`s=m+\beta`$, $r=1-1/p$ (use $p=2$ if $`p<2`$ and the $v$ interval is bounded) and $a=s+2+r$. Each query has a classically specified pair of paths with common endpoints. On path label $j=0,1$, a spin undergoes $`U_0=U`$ or $`U_1=V`$ and an independent marker enters a normalized state $`|b_j\rangle`$. The overlap is a common real $`\rho=\langle b_0|b_1\rangle`$ in $[0,1]$. We trace out the spin and marker. The controlled path register remains available. There is no additional coherent choice of unmarked routes. The loss of coherence refers to a marker acting on the path label, and the relative phase is calibrated.

Allow entanglement, ancillas and quantum memory. Pairs of paths may adapt to earlier classical outcomes. Assume the same frame invariance or endpoint restriction as in [the erasure model](loss.md). The background is reproducible and probes do not affect it. If $`\rho`$ is unknown, allow the marker to be calibrated by assigning two labels to the *same* arm with the same marking operation.

Define

```math
e_N=\min\left\{1,\max\left\{N^{-1},\sqrt{\frac{1-\rho^2}{N\rho^2}}\right\}\right\}
```

with $`e_N=1`$ at $`\rho=0`$. The minimax root-mean-square error of the signed motion at one interior point using $N$ spin passages has order

```math
\boxed{e_N^{s/a}.}
```

The constants are uniform in $`\rho`$, including $N$-dependent values. For fixed positive visibility below one the exponent is that of [independent shots](precision.md). For $`1-\rho=O(1/N)`$ one recovers the ideal coherent exponent. Even consistency fails if $`N\rho^2`$ stays bounded. At $`\rho=0`$ each output is just the input path diagonal with the spin traced out, independent of the field.

The phase part of the argument builds on [dyadic phase estimation](https://arxiv.org/pdf/1502.02677#page=7). For a single unknown phase under damping the $1/N$ threshold already appears in [Theorem 1 of this global phase analysis](https://arxiv.org/pdf/2110.01844#page=4). Here the relative transport has an unknown rotation axis as well, and the input of interest is a function.

## 2. Upper bound with known visibility

For one comparison write

```math
G=U^\dagger V=tI+i v\cdot\sigma,\qquad t^2+|v|^2=1
```

using Pauli matrices. A pure input spin with Bloch vector $n$ gives path coherence multiplier

```math
\rho z,\qquad z=\langle n|G|n\rangle=t+i n\cdot v.
```

Indeed the $10$ matrix entry of the path acquires that factor by the partial trace. Starting in the plus state, the path $X,Y$ measurements have means $`\rho\,\Re z,\rho\,\Im z`$ respectively.

All costs below are constant multiples of a budget parameter $M$ proportional to $N$ per trace, as only a fixed number of traces is needed. When $`0<\rho<1/2`$, average the $X$ outcomes and divide by $`\rho`$, then clip to $[-1,1]$. The root-mean-square error is $`O(\min(1,1/(\rho\sqrt M)))`$.

**Learn a direction.** For $`\rho\ge1/2`$, choose three orthogonal spin axes at the source. With $M$ independent path $Y$ outcomes per axis form the vector $w$ of sample means. Thus $`\mathbb E w=\rho v`$, with $`\mathbb E|w-\rho v|^4=O(M^{-2})`$ by expanding fourth moments of independent centered bounded variables. Use the spin direction $`n=w/|w|`$ for the remaining measurements, choosing any unit vector if $w=0$. Put $`\delta=1-|z|`$. Then

```math
0\le\delta\le1-|z|^2=|n\times v|^2\le |w-\rho v|^2/\rho^2.
```

This holds even at a degenerate rotation. Thus $`\mathbb E\delta^2=O(M^{-2})`$ without dividing by a small unknown $`|v|`$. For $`\varphi=\arg z`$ one has $`|\cos\varphi-t|\le\delta`$, with any phase assignment at $z=0$. A common random rotation of the three source axes, used also for preparing the inferred direction, makes the resulting law invariant under any source frame change. A common destination frame cancels in $G$. This requires a stable local device across repeated preparations at that source.

**Measure the phase.** Let $K=2^J$ be the largest power of two at most $`\min(M,1/(2(1-\rho)))`$, using $`K\le M`$ alone if $`\rho=1`$. At each $k=2^j$, $`0\le j\le J`$, prepare the path state

```math
(|0\rangle^{\otimes k}+|1\rangle^{\otimes k})/\sqrt2
```

with a product of $k$ spins pointing along $n$. Measure the effective $X$ or $Y$ on those two path strings. The means are the real and imaginary parts of $`(\rho z)^k`$ because spins and markers factor. This uses only forward passages. For each component take

```math
B_j=\lceil C_0(M/K)(J-j+1)\rceil
```

fresh groups. The sum of $`2k B_j`$ is $O(M)$ by the geometric series. Compute the angle of the two means, taking any convention at zero. At $k=1$ retain that angle. At each later level select its $k$-th root on the circle nearest the preceding phase estimate.

Here are error details, also useful when the visibility is unknown.

1. Call a level reliable if $`k(1-\rho)\le3/4`$ and $`k\delta\le1/2`$. By Bernoulli's inequality its vector of true means has norm at least $1/8$. For a reliable level the probability of angular error exceeding $`\pi/6`$ in the measured multiple angle is at most $`4\exp(-c B_j)`$ by the bounded sample mean tail bound on each component. Its angular mean-square error is $`O(1/B_j)`$, by the Lipschitz bound away from zero and the same tail estimate.
2. As long as every multiple angle is within $`\pi/6`$, the chosen root is the correct one with phase error at most $`\pi/(6k)`$. Indeed the preceding error is at most $`2\pi/(6k)`$ and alternative roots are $`2\pi/k`$ apart. If the first failure or unreliable level occurs at $k$, the final circular error is still at most $C/k$, since each subsequent update moves by at most $`\pi/2^j`$.
3. Sum the cost of first failures on reliable levels. For $`C_0`$ large enough,

```math
\sum_{j=0}^J 4^{-j}\exp(-c B_j)\le C/(MK).
```

This follows on setting $`\ell=J-j`$, since $`M/K\ge1`$ and $`4^\ell\exp(-c C_0(M/K)(\ell+1))`$ sums to $O(K/M)$. If no failure occurs up to a reliable last level, the last angle contributes $`O(1/(B_J K^2))`$. Otherwise an unreliable level due to the spin direction costs at most $`C\delta^2`$. A failure of the visibility condition can cost at most $`C(1-\rho)^2`$ and only occurs if $`K(1-\rho)>3/4`$.

Consequently the estimate $`\cos\widehat\varphi`$ has conditional mean-square error in $t$ bounded by

```math
C\left(\frac1{MK}+\delta^2+(1-\rho)^2\,\mathbf1_{\{K(1-\rho)>3/4\}}\right).
```

For the stated choice of $K$ the last term vanishes. Averaging over the direction estimates gives root-mean-square trace error $`O(e_N)`$. Use the [clipped forward reconstruction](precision.md) with $`h=c e_N^{1/a}`$ to obtain the upper bound.

## 3. A bound even with quantum memory

Use the [two test profiles](precision.md) with pointwise separation of order $h^s$ whose corresponding arm unitaries differ by $O(h^a)$ after frame changes. Write the two choices on arm $j$ as $`A_j`$ and $`e^{iH_j} A_j`$ with $`H_j`$ Hermitian of norm $O(h^a)$. We can compare in those frames by hypothesis. The usual telescoping bound gives final trace distance at most $CN h^a$. We improve this for $`0\le\rho<1`$ by choosing a common environment correction acting on the discarded marker and spin.

Let $`P_j=|b_j\rangle\langle b_j|`$, $`D=(P_0-P_1)/(1-\rho^2)`$ and

```math
L=I\otimes (H_0+H_1)/2+D\otimes (H_0-H_1)/2.
```

The expectation of $D$ in the two marker states is $+1,-1$ respectively, and its variance in either state is $`\rho^2/(1-\rho^2)`$, by squaring $`P_0-P_1`$. Compressing $L$ to marker $`b_j`$ therefore gives $`H_j`$. The norm of the off-diagonal block $B$ from this subspace to its orthogonal complement is at most

```math
\|B\|\le\frac{\rho}{\sqrt{1-\rho^2}}\|(H_0-H_1)/2\|.
```

Correct the second purification by applying $e^{-iL}$ to its environment only. Let $`T_j`$ be the compression of $e^{-iL}$ to the marker state $`b_j`$. Then

```math
\|T_j-e^{-iH_j}\|\le \|B\|^2/2.
```

Indeed, starting with a unit vector in the subspace, the complementary component after time $u$ has norm at most $`u\|B\|`$ by variation of constants with its own unitary diagonal evolution. Feeding it back into the first block for time one gives the stated bound. There is no commutativity assumption on the two spin perturbations.

The two purified query isometries have cross product block diagonal in the retained path label, with blocks $`A_j^\dagger T_j e^{iH_j} A_j`$. Its distance from identity is at most $`C\rho^2 h^{2a}/(1-\rho^2)`$. As in [the erasure argument](loss.md), the total overlap changes from one by at most $N$ times this amount. For classical adaptive choices one can purify by retaining a copy of the history in an inaccessible register and apply the correction controlled by that copy. The resulting trace distance is at most

```math
C\sqrt{\frac{N\rho^2}{1-\rho^2}}\,h^a .
```

Taking the better distance bound with $`h=c e_N^{1/a}`$ and sufficiently small constant $c$ gives the matching two-input testing lower bound. The marker correction is a mathematical choice of purification. No experimenter needs access to the lost spin.

## 4. Unknown common visibility

Here is one way to attain the same bound if the marker can be calibrated. Use $M$ extra probes with identical arms. The number $F$ of minus outcomes from path $X$ is binomial with probability $`p_0=(1-\rho)/2`$. Let

```math
\widehat\rho=1-2F/M,\qquad
D_*^2=\frac{1+F}{M(1+M\max(\widehat\rho,0)^2)},\qquad
d_*^2=\frac{1+M p_0}{M(1+M\rho^2)}.
```

Use $`h=c D_*^{1/a}`$. The quantity $`d_*`$ is comparable to $`e_N`$. All fixed positive and negative moments of $`D_*/d_*`$ are uniformly bounded. The numerator ratio has this property by the [binomial moment argument](loss.md). For the denominator ratio both directions are at most $C(1+Z^2)$ with $`Z=\sqrt M|\widehat\rho-\rho|`$, which has uniformly bounded moments by bounded-variable concentration.

If $`\widehat\rho<1/2`$, use the low-visibility sample mean with divisor $`\max(M^{-1/2},\widehat\rho)`$. If $`\rho\le3/4`$ its conditional mean-square error is at most

```math
C(1+Z^2)/(1+M\max(\widehat\rho,0)^2)\le C d_*^2(1+Z^2)^2
```

by bounding the variance and the bias due to the divisor. If $`\widehat\rho\ge1/2`$, use the direction and phase experiment with $K$ the largest power of two at most $`\max(1,M/(16(1+F)))`$. For $`\rho\ge1/4`$ the direction estimate still has $`\mathbb E\delta^2\le C/M^2`$. The term $1/(MK)$ is at most $`C d_*^2(1+F)/(1+M p_0)`$. The extra term from a visibility failure in section 2 is zero unless $`M p_0>6(1+F)`$, because $K=1$ always meets the condition in this range of $`\rho`$. Its ratio to $`d_*^2`$ is at most $`C M p_0`$ on that lower-tail event of probability at most $`e^{-M p_0/8}`$. Thus all fixed moments of this ratio are bounded as well.

Either excluded branch has probability exponentially small in $M$ by concentration and can be charged the globally clipped error. On the other pilots the conditional trace mean-square error is at most $`d_*^2`$ times a variable with bounded moments. Writing $V$ for that conditional bound, the mean-square reconstruction error is at most $C(h^{2s}+V h^{-2(2+r)})$. Averaging by Hölder as in [the pilot calculation](loss.md) gives the same rate.

[Correlated phases](pairs.md) and [continuous recording](distance.md) give two further experiments with different precision limits.

## 5. Reproduction and limits

Run `python3 -I -B metric/check_discard.py` for [representative checks](check_discard.py) and [results](discard_results.txt). The experiment assumes fresh independent markers, calibrated path phases, repeatable preparations and a common overlap. Correlations across probes, extra unobserved phases or varying visibilities could change the rates.
