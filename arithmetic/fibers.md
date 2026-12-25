# How much prime information does one real event hide?

[Overview](precision.md) · [One compatible history](sampling.md) · [One calibration](bridge.md)

Fix seven, or any prime $p\equiv3\pmod4$. There can be uncountably many different prime histories giving **exactly the same** real displacement, even zero. We can count the rate of independent digit choices. At depths $3,12,48,192,\ldots$ the set for one real displacement has Hausdorff dimension $1/3$ in the digit metric, compared with $3$ for the full space of three-entry records.

## Statement

Use the [short primitive pulse test](window.md), $P_i=p^{n_i}$, $L_i=p^{n_i/3}$ and the safe height $\lfloor\sqrt{(P_i-1)/2}\rfloor$. Assume $\Delta_i=n_i/3-n_{i-1}\to+\infty$, with $n_0=0$. The distance between distinct histories is $p^{-m}$ when their three entries agree through exactly $m$ common base-$`p`$ digits. A cylinder of depth $m$ fixes these digits. Each full cylinder splits into $p^3$ children.

For a fixed real positive semidefinite matrix $Y$, let $F_Y$ be the histories for which the centered matrix $S_i$ is reachable at every sufficiently late sampled depth and $S_i/L_i\to Y$. Then, even after fixing any finite prefix of digits,

```math
 \dim_H F_Y=\liminf_{j\to\infty}
 \frac{3}{n_j}\sum_{i=1}^j\Delta_i .
```

Every such set is uncountable and dense in the full digit space before fixing the prefix. Its uniform digit probability is zero by the [safe box estimate](sampling.md). With a prefix fixed, density is relative to its cylinder. These dimensions measure digit growth under a stated metric. They are not spatial dimensions.

## Upper estimate

First require every normalized entry to be within one of its target value from stage $i_0$ on. Inside a given depth $n_{i-1}$ cylinder, each new entry ranges over an interval of length $2L_i$ with spacing $P_{i-1}$. Thus there are at most $3p^{\Delta_i}$ choices per entry at all sufficiently late stages. Through stage $j$ this gives a cover by at most

```math
 p^{3\sum_{i=1}^j\Delta_i+O(j)}
```

cylinders of diameter $p^{-n_j}$. For any exponent above the stated liminf, along a subsequence the sum of these diameters raised to that exponent tends to zero, since $j/n_j\to0$. The countable union over possible starting stages has the same upper bound.

## Matching construction

At sufficiently late stages put

```math
 b_i=\lfloor n_i/3\rfloor-\lfloor\sqrt{\Delta_i}\rfloor,\qquad
 M_i=p^{b_i}.
```

Then $b_i>n_{i-1}$ eventually, $M_i/L_i\to0$, and $\sum_{i\le j}(n_i/3-b_i)=o(n_j)$ ignoring the initial stages. Indeed the depths eventually grow at least geometrically by a factor three, so the square-root losses sum to $O(\sqrt{n_j})$.

At each such stage choose the three integer entries independently in half-open intervals of length $M_i$ centered on the entries of

```math
 L_iY+2M_i I .
```

The symmetric error from this center has operator norm at most $M_i$ by row sums. All choices are positive definite, converge after normalization to $Y$, and fit the safe box eventually. The [decomposition into pulses](window.md) makes every choice reachable. Each interval includes exactly one integer of every residue modulo $M_i$. Fixing the preceding digits therefore leaves **all** digits from $n_{i-1}+1$ through $b_i$ free in each entry. The remaining digits through $n_i$ are then determined. This works for any earlier prefix, including at a null target.

Use independent uniform digits in the free positions. Every infinite choice gives a distinct history, so the set is uncountable. At intermediate depth $m$ the probability of any occupied cylinder equals $p^{-3f(m)}$, where $f(m)$ counts the free positions through $m$ per entry. Within each stage $f(m)/m$ first increases as positions are freed, then decreases while positions are determined. Its liminf is therefore attained along stage ends, where

```math
 f(n_j)=\sum_{i\le j}\Delta_i+o(n_j).
```

For any positive exponent $s$ below the claimed dimension, each sufficiently small cylinder has probability at most its diameter to power $s$. Any set of positive diameter $p^{-m}$ lies in such a cylinder, and singletons have probability zero. A cover of the constructed histories by sufficiently small sets therefore has sum of $s$-powers of diameters at least one. This proves the lower estimate.

## Changing the schedule

For $n_i=r n_{i-1}$ after the first depth, with integer $r>3$, the formula is $(r-3)/(r-1)$. At $r=4$ it gives $1/3$. At $n_i=3n_{i-1}+i$ it gives zero, although infinitely many independent digits still survive. Both schedules satisfy the [clock and calibration criterion](bridge.md). Identical limiting times can therefore conceal very different growth rates of compatible prime information.

[Finite digit checks](check_fibers.py) · [Expected output](fibers_results.txt)
