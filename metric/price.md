# What if the stations must succeed every time?

Place three stations at unit separation. In the [phase correction model](overlap.md), one independent record needs a label with eight values. Allowing a local map to discard terms gives the [algebraic price](cost.md) of **4.5 units** per record in large batches. Requiring the stations to prepare a perfect coherent label every time raises the price to **6 units**, even with unlimited classical communication. Two pair sources of dimension eight and a three-bit message suffice. This is a resource requirement of the specified quantum task. A phase controller need not actually prepare this state.

The whole transition can be calculated. For three stations forming a triangle with sides $`d_1\le d_2\le d_3`$, suppose success must be at least $`2^{-\sigma b}`$ for a perfect accepted label of $b$ bits, $`\sigma\ge0`$. In the large-batch limit the minimum weighted wire length per bit is
```math
 \boxed{d_1+d_2-(d_1+d_2-d_3)\min(\sigma,1/2).}
```
At zero failure it is the length of the shortest tree joining the stations along their three edges. At $`\sigma=1/2`$ it reaches the semiperimeter. The two prices agree on a line. The same construction minimizes the [worst-case classical message rate](messages.md), giving $`\max(0,1-2\sigma)`$ communicated bits per common bit. The converse holds also if the accepted overlap tends to one.

## 1. Resources and sources

Use the [three-station model](filter.md), now with local operations and classical messages during preparation. Start with independent maximally entangled pairs of dimensions $`m_i`$ on the three edges. A dimension of one means an unused edge. Define
```math
 u_i=\log_2 m_i,\qquad W=m_1m_2m_3,\qquad
 \ell=\sum_i d_i u_i.
```
We count the capacities supplied on a trial, including trials that fail. Classical messages are counted separately. The desired pure state is $`|G_Q\rangle=Q^{-1/2}\sum_{j=1}^Q|j,j,j\rangle`$, with local relabeling allowed. Write $`b=\log_2 Q`$, $p$ for the chance of acceptance and $F$ for the overlap of the accepted density matrix with this state. The final flags may be compared after all corrections are complete.

The deterministic triangle rate is known. See [Sun on GHZ networks](https://arxiv.org/pdf/2611.32886#page=3), [Ishihara, Roga and Takeoka on multipartite network rates](https://arxiv.org/pdf/2611.38674#page=3) and [Shekhar and Elkouss on the strong converse](https://arxiv.org/pdf/2611.37558#page=23). In particular three unit Bell edges support an asymptotic yield of $3/2$ common bits per network copy. The key step here is to sum the [product-overlap inequality of Shekhar and Elkouss, equation (121)](https://arxiv.org/pdf/2611.37558#page=22) **only over accepted outcomes**. We give the three-site argument to make the success dependence explicit.

## 2. A bound that remembers the success probability

For every such protocol,
```math
 \boxed{pF^2\le W/Q^2,\qquad
 F\le\min_{i\lt j} m_i m_j/Q.}
```
The second bound assumes $p>0$. If $p=0$ interpret the first left side as zero. These bounds hold for separable operations with accepted outcomes consisting of product Kraus branches, a class containing the local protocols here.

Refine all measurement outcomes and unused local registers into individual Kraus branches. Condition on any shared random seed, or include its probability in the branch weights. Each branch acts by a product $`A\otimes B\otimes C`$, since choices of messages along that branch are fixed. The full instrument, including rejected outcomes, is trace preserving. Denote by $`p_t`$ the probability of branch $t$ and by $`q_t`$ its probability when each station instead independently receives its maximally mixed local input. The product of the three local dimensions is $W^2$. Hence
```math
 q_t=\|A\|_{\rm F}^2\|B\|_{\rm F}^2\|C\|_{\rm F}^2/W^2,
 \qquad \sum_t q_t=1.
```

Let $`z_j`$ be the coefficient of $`|j,j,j\rangle`$ in the unnormalized output vector of this branch. It is a contraction of the three $j$-th rows over the edge indices, divided by $`\sqrt W`$. Reshape the rows as matrices around the triangle. Cauchy–Schwarz on the trace and the Frobenius product bound give
```math
 |z_j|\le W^{-1/2}\|A_j\|_2\|B_j\|_2\|C_j\|_2,\qquad
 \left(\sum_j |z_j|^{2/3}\right)^3\le W q_t,
```
where the second step is Hölder. Write $`g_t=|\sum_j z_j|^2/Q`$ for the contribution to the target overlap. Since $`\sum_j |z_j|^2\le p_t`$, Hölder with powers $3/4$ and $1/4$ yields
```math
 Q^2g_t^2\le\left(\sum_j |z_j|\right)^4
 \le\left(\sum_j |z_j|^{2/3}\right)^3\sum_j |z_j|^2
 \le W q_t p_t .
```
For the set $E$ of accepted branches,
```math
 QpF=Q\sum_{t\in E}g_t
 \le\sqrt W\sum_{t\in E}\sqrt{q_t p_t}
 \le\sqrt{W p\sum_{t\in E}q_t}.
```
This proves the first bound. For the second, a station with incident dimensions $`m_i,m_j`$ has Schmidt rank at most $`m_i m_j`$ against the rest on every pure output branch. A unit vector of Schmidt rank at most $r$ has squared overlap at most $r/Q$ with the target. Indeed projecting that station onto the vector's local support retains at most $r/Q$ of the squared norm of the target. Average over the accepted branches.

The cost bounds also cover any independent pair states made from pure states of Schmidt rank at most $`m_i`$ by mixing. With free classical communication they can be prepared from the corresponding maximally entangled pairs. For a pure state with Schmidt probabilities $`\lambda_j`$ padded to length $m$, one end measures with diagonal operators having entries $`\sqrt{\lambda_{j+t\bmod m}}`$ for outcomes $`t=0,\ldots,m-1`$. Their squared effects sum to the identity. Sending $t$ allows both ends to shift the indices to the desired order and choose the Schmidt bases. This preprocessing argument is used only for the wire bound.

### A diagnostic near equality

For the original maximally entangled inputs, let $P$ be the true branch distribution conditioned on acceptance, extended by zero on rejected branches. If $p>0$ and $`pF^2\ge(1-\epsilon)W/Q^2`$, $`0\le\epsilon\le1`$, then
```math
 q(E)\ge 1-\epsilon,\qquad
 \frac12\sum_t|P_t-q_t|\le\sqrt\epsilon.
```
Indeed the preceding estimate gives $`\sum_t\sqrt{P_tq_t}\ge\sqrt{1-\epsilon}`$. Apply Cauchy–Schwarz to the product of the difference and sum of the square roots. Thus near equality constrains even the comparison run that has no correlations between stations. The bound persists after grouping branches, for instance by their messages.

## 3. Pricing the triangle

Assume $pF>0$ and put $`B=b+\log_2 F`$, $`s=-\log_2 p`$. The bounds above say
```math
 u_i+u_j\ge B\quad(i\ne j),\qquad
 \sum_i u_i\ge 2B-s .
```
Write $`S=(d_1+d_2+d_3)/2`$, $`D=d_1+d_2-d_3\ge0`$. The first three inequalities, each weighted by $`S-d_k`$ for the missing edge $k$, give $`\ell\ge SB`$. A second bound follows by expanding the cost with nonnegative coefficients,
```math
 \ell=D\sum_i u_i+(d_3-d_2)(u_1+u_3)+(d_3-d_1)(u_2+u_3)
 \ge (d_1+d_2)B-Ds.
```
Taking the larger lower bound proves the required converse for $`s\le\sigma b`$ and $`F\to1`$. The same limiting converse holds whenever $`-\log_2 F=o(b)`$.

## 4. Achieving both rates together

Take integer $b$, including $b=3k$ for the [optimal sign records](overlap.md). Use the two cheapest edges to prepare $b-h$ bits by the [deterministic difference message](messages.md#a-matching-preparation). Use the [three local filters](filter.md#matching-the-exponent) for the other $h$ bits. Keep the output only when all filters succeed. The tensor product on acceptance is exactly the desired coherent label. For $h=0$ omit the second part. Otherwise the resource counts are
```math
 \ell=(d_1+d_2)(b-h)+Sh+O(\sqrt h),\qquad
 s=h/2+O(\sqrt h),\qquad C=b-h
```
for fixed side lengths, with $C$ the number of transmitted bits. To meet the finite success requirement, take $`h=\max(0,\lfloor\min(2\sigma,1)b-b^{2/3}\rfloor)`$. For all sufficiently large $b$ the slack covers the filter overhead. Dividing by $b$ gives both optimal rates. At $`\sigma=1/2`$ the message **rate** vanishes, although this finite construction may still use messages. For arbitrary $Q$ one can round $b$ up to prepare a power-of-two label and reduce to $Q$ by local filtering at a loss below one bit of success exponent. At $`\sigma=0`$ simply use the deterministic protocol with the actual $Q$.

If each edge has a separate capacity limit, see the [full three-edge calculation](frontier.md).

These bounds concern a specified coherent preparation. They do not assign an energy or propagation law to the detector.

Run **python3 -I -B metric/check_price.py** for [checks](check_price.py) and [results](price_results.txt).
