# How much does the weakest pair matter?

Compare three stations preparing a coherent label of $b$ bits without messages. Both layouts below use $2b$ bits of pair capacity. Every station has access to at least $b$.

| Pair capacities in bits | Best success exponent per target bit |
| --- | --- |
| $b, b/2, b/2$ | $1/2$ |
| $0,b,b$ | $1$ |

With a missing edge the best success probability is exactly $2^{-b}$. With the first layout the success probability can reach $2^{-b/2+o(b)}$ allowing sublinear slack in the pair sizes. Both layouts work with certainty if given $b$ classical bits of communication, in the rate limit.

## 1. The region for three stations

Use the [message model](messages.md#what-counts-as-a-message). Sources are independent quantum pairs conditional on shared classical randomness. The target is the uniform coherent label of size $Q$, a GHZ state. Let $`m_i`$ bound the local dimension at each end of the pair opposite station $i$, before any free local enlargement. Let $C$ bound classical communication in bits for the whole protocol.

Take $Q=2^b$ as $b$ tends to infinity. Allow at most $`bu_i+o(b)`$ bits of log dimension on edge $i$ and $bc+o(b)$ classical bits, for nonnegative rates. Demand exact outputs on accepted runs, with positive probability of acceptance. For each station we need
```math
 u_j+u_k\ge1\qquad(\{i,j,k\}=\{1,2,3\}).
```
If these cuts pass, the smallest achievable exponent in $p=2^{-bs+o(b)}$ is
```math
 \boxed{s_*=\max\left\{0,\ \frac{1-c}{2},\
           2-\sum_i u_i,\ 1-c-\min_i u_i\right\}.}
```
The same lower bound applies if the conditional overlap stays bounded away from zero. A zero exponent alone would allow a subexponential loss. Here certainty is attainable whenever $`s_*=0`$. The rates specify budgets with sublinear slack. Particular finite roundings may need more capacity.

For $k$ retained [phase directions](overlap.md), take $b=3k$. Restricting to multiples of three gives the same region. Coherence remains an added condition.

## 2. What each constraint tests

Write $p$ for success and $F$ for the overlap with the normalized target on acceptance. Set $pF=0$ if there are no successes. At finite dimensions we have
```math
 F\le m_jm_k/Q\quad(p>0),\qquad
 pF\le \sqrt{2^C/Q},\qquad
 pF^2\le \frac{m_1m_2m_3}{Q^2},\qquad
 pF\le\frac{2^C m_i}{Q}.
```
The first is the [station cut](price.md), the second is the [transcript inequality](messages.md) and the third is the [pair budget](price.md). Taking logarithms gives the necessary conditions. Here is a proof of the last bound, which tests each separate edge.

Fix the public randomness and a complete transcript. As in the [comparison experiment](messages.md#a-comparison-experiment-that-accounts-for-all-branches-at-once), have each station follow this path locally and fail if its own messages disagree. Let $`P_l`$ be the unconditional probability on this path of all three stations succeeding and giving the common outcome $l$ in the label basis, ignoring the final selection. Drop station $i$ from this event. The remaining stations share only their pair of dimension at most $`m_i`$ and local ancillas. Indeed the local failure and success maps at $i$ together preserve trace, so tracing that station out just leaves the other two incident sources as independent local states.

Let $`E_l,D_l`$ be the two remaining effects on the shared pair after absorbing the ancillas, with sums bounded by the identity. For a pure pair with Schmidt expansion $`\sum_h \lambda_h e_h\otimes f_h`$ and nonnegative $`\lambda_h`$,
```math
 \sum_l\sqrt{P_l}
 \le \sum_h\lambda_h\sum_l
 \sqrt{\langle e_h,E_l e_h\rangle\langle f_h,D_l f_h\rangle}
 \le\sum_h\lambda_h\le\sqrt{m_i}.
```
Use the triangle inequality after applying the square roots of the effects, then Cauchy–Schwarz twice. Positivity bounds the unnormalized target overlap of the path by $`(\sum_l\sqrt{P_l})^2/Q\le m_i/Q`$. For a mixed pair decompose into pure states and average **the overlap bound**, which is linear in the path output. No bound on a nonlinear sum of square roots is needed after mixing. Sum over at most $2^C$ paths, restore shared randomness by averaging, and drop the rejected contribution to obtain the result.

## 3. Achieving every intermediate budget

There are three elementary preparations per target bit, interpreted in blocks.

1. A [deterministic star](messages.md#a-matching-preparation) omits one edge and uses one bit on each other edge. It sends one classical bit and succeeds with certainty.
2. A silent star uses the same pairs and no messages. Accept only when the measured difference is zero. The exponent is one, with no need for a correction.
3. The [silent triangle filter](filter.md#matching-the-exponent) uses half a bit on each edge to leading order and no messages. The exponent is $1/2$.

Use independent blocks. Edge usage and messages add, and acceptance probabilities multiply. Round block sizes to nearby integers summing to $b$. Only sublinear overhead is needed, including the filter's $`O(\sqrt b)`$ overhead.

Put $`s=s_*`$, $`m=\min_i u_i`$. There are two cases.

**Every edge has at least $s$.** Then $`s\le1/2`$. Otherwise $`\sum_i u_i\ge3s>3/2`$ and $`1-c-m<1/2`$, contradicting the formula. Use the silent triangle for fraction $2s$, spending $s$ on each edge. Use deterministic stars for the remaining fraction $`h=1-2s\le c`$. To fit the stars, put $`v_i=u_i-s`$. We have $`v_j+v_k\ge h`$ and $`\sum_i v_i\ge2h`$. Hence $`\sum_i\min(v_i,h)\ge2h`$ by considering whether zero, one or at least two entries exceed $h$. Choose $`0\le w_i\le\min(v_i,h)`$ summing to $2h$. Use the star omitting edge $i$ for fraction $`h-w_i`$. These fractions sum to $h$ and consume $`w_i`$ on edge $i$. The total exponent is $s$.

**One edge has less than $s$.** Then $`m<1/2`$, since $`m\ge1/2`$ would bound all terms by $1/2$. The other two edges have at least $1-m$ each. In fact $`2-\sum_i u_i\le m`$ and $s>m$ force $1-c-m>m$, so $s=1-c-m$. Use the silent triangle for fraction $2m$, deterministic stars omitting the weakest edge for fraction $c$, and silent stars omitting that edge for fraction $1-2m-c$. The weakest edge uses $m$, the others $1-m$ each. The exponent is $m+1-2m-c=s$.

## 4. Exact deterministic test for integer budgets

If $b$ and the three available capacities $`B_i`$ are nonnegative integers, perfect deterministic preparation is possible exactly when
```math
 C\ge b,\qquad B_j+B_k\ge b\text{ for all pairs},\qquad
 \sum_i B_i\ge2b .
```
Necessity follows from section 2. For sufficiency take the star allocation in section 3 with $s=0$, in units of individual bits. The integers $`\min(B_i,b)`$ sum to at least $2b$, so they may be reduced to integers summing to $2b$ and the same proof works without rounding. When $b=0$ there is nothing to prepare.

The [weighted cost](price.md) allows the distribution of capacity to be optimized. The present region applies when the wiring is fixed. An arbitrarily large increase on either existing edge of a silent star cannot reduce its exponent. It takes a third edge or classical messages to change that conclusion.

Run **python3 -I -B metric/check_frontier.py** for [exact finite tests](check_frontier.py) and [results](frontier_results.txt). The checks enumerate allocations independently of the proof.
