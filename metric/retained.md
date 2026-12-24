# Who has to speak on a ring?

On a square of independent entangled pairs, two **adjacent** stations can be silent. Delete their shared edge and let the two middle stations of the resulting path each send one correction. Two **opposite** stations cannot both be silent, even with arbitrarily large pairs and unlimited messages from their neighbors. The target here is a perfect, deterministic coherent bit at all four sites.

This distinction extends to a budget test for any cycle. The proof starts with an inequality on arbitrary graphs, including imperfect accepted states.

## 1. Keep some stations and count the messages from the rest

Use the [independent pair and public transcript model](many.md#1-what-is-counted) with $`n\ge3`$ sites. On edge $e$ the log dimension limit is $`u_e`$, zero for a missing edge. The classical budget is $C$ bits per run and $`C_i`$ bits from site $i$. A bit counts once even if broadcast. There are no free routing or timing signals. Flags select runs only after preparation. Write

```math
 |G\rangle=Q^{-1/2}\sum_{j=1}^Q |j\rangle^{\otimes n},
 \qquad b=\log_2 Q,\qquad h=\log_2(QF),\qquad \lambda=-\log_2 p ,
```

where $p>0$ is acceptance probability and $F>0$ is the accepted expectation of $`|G\rangle\langle G|`$. For $`h<0`$ the basic budget bound below is trivial.

Retain a subset $T$ of sites. Partition it into $`k\ge2`$ nonempty blocks. Write $L$ for edges with both ends in $T$ in different blocks. **One common vector** of nonnegative sender costs $`y_i\le C_i`$, with $`\sum_i y_i\le C`$, satisfies every test

```math
 \boxed{\quad (k-1)h-\lambda\ \le\ \sum_{e\in L}u_e+\sum_{i\notin T} y_i .\quad}
```

The cost of discarding stations is their outgoing communication. Their incident pair capacities disappear. Taking all sites recovers the [partition bound](many.md#3-counting-pair-resources-at-each-partition). Keeping just two sites recovers the form of the [triangle sender test](senders.md) when $n=3$.

### Proof

Condition on a public seed and a pure decomposition index for each independent pair. Include those indices and the seed in $t$ along with the complete message transcript. The hidden indices are for analysis only. Use joint masses throughout, or densities relative to this initial draw and counting measure on message paths.

Let $`p_t,g_t`$ be the accepted mass and its contribution to the target expectation, so $`\sum p_t=p`$ and $`\sum g_t=pF`$. Set $`a_t=p_t/p`$ and $`z_t=g_t/(pF)`$. Under the probability law $z$, let $`y_i`$ be the expected number of bits sent by $i$. All budgets hold pathwise, so the claimed upper bounds on these means follow.

Freeze incoming messages along a path. Each site checks its own outgoing messages. If $`P_{tj}`$ is the accepted mass with this path and every output measured as $j$, positivity gives

```math
 Qg_t\le\left(\sum_j \sqrt{P_{tj}}\right)^2,\qquad
 \sum_j P_{tj}\le p_t .
```

Drop acceptance and all checks and label tests outside $T$. This only enlarges each diagonal probability. Tracing out the omitted sites leaves local marginals at retained ends of edges to those sites, because the frozen operations without checks are trace preserving. Within a block allow all its systems to be treated jointly.

Use the [product comparison](many.md#3-counting-pair-resources-at-each-partition) on just the edges in $L$, following [Sun's Lemma 1](https://arxiv.org/pdf/2611.32886#page=7). For a pure pair with Schmidt amplitudes $`s_r`$, give its endpoints independent diagonal states with probabilities $`s_r/\sum_\ell s_\ell`$. For a product of positive block effects, this bounds the original probability by the comparison probability times

```math
 M=\prod_{e\in L}2^{u_e}.
```

Indeed on rank-one effects split each Schmidt amplitude into two square roots and apply Cauchy–Schwarz successively over the edge indices. The squared norm factors cost $`(\sum_r s_r)^2\le 2^{u_e}`$ per edge. Sum over rank-one terms.

In the comparison, let $`A_B`$ be the conditional probability that block $B$ matches its outgoing bits for the frozen inputs, and $`A_{Bj}`$ the part also giving all labels $j$ within that block. Thus $`\sum_j A_{Bj}\le A_B`$. Write $w$ for the initial draw's mass or density. We have $`P_{tj}\le wM\prod_B A_{Bj}`$.

Run the comparison as an interactive protocol with omitted senders emitting independent fair bits. Its path law $r$ is normalized and

```math
 r_t=w\,2^{-d_t}\prod_B A_B,
```

where $`d_t`$ counts bits from omitted senders. This identity uses the original schedule, including any adaptive stopping. Hölder over labels gives $`\sum_j P_{tj}^{1/k}\le(M\,2^{d_t}r_t)^{1/k}`$. Interpolate the sums at exponents $1/k$ and $1$ with first weight $k/(2(k-1))$ to reach $1/2$. Squaring gives

```math
 (Qg_t)^{k-1}\le M\,2^{d_t} r_t\,p_t^{k-2}.
```

Take base-two logarithms on the support of $z$ and average under $z$. With $D$ denoting relative entropy in bits, this gives the stronger statement

```math
 (k-1)h-\lambda +D(z\Vert r)+(k-2)D(z\Vert a)
 \le \log_2 M+\sum_{i\notin T}y_i .
```

Nonnegativity proves the bound. One can even draw each simulated bit from its conditional law under $z$ given the initial draw and preceding bits, choosing arbitrary laws off support. In that version $r$ changes and $`y_i`$ becomes the sum of expected conditional bit entropies at turns belonging to $i$, again common to every test and bounded by the original mean length.

## 2. Trees and stars

For a tree delete site $i$ and use the remaining components as blocks. No retained edge crosses, so

```math
 y_i\ge(\deg(i)-1)h-\lambda
```

for each nonleaf. With $p=F=1$ every tree edge also needs $`u_e\ge b`$ by cutting that edge and bounding Schmidt rank across the cut. For integer $b$ these edge and sender requirements, together with $`C\ge(n-2)b`$, suffice. Start with one edge and [extend the state along the tree](many.md#4-certainty-on-a-weighted-graph). Each vertex sends one $b$-bit difference per edge beyond its first. Each difference is sent to a single station.

For a star with $F=1$, integer $b$, integer bit budgets and $b$ bits of pair capacity on each arm, the center's outgoing limit and the total budget control the exact optimum

```math
 p_{\max}=2^{-((n-2)b-\min(C,C_{\rm center}))_+}.
```

The center measures all the differences, sends as many correction bits as allowed and accepts only when every unsent bit is zero. The differences are jointly uniform and independent of the coherent label. Extra messages from the leaves cannot improve this probability.

## 3. A complete test for one cycle

Suppose the allowed pair graph is a simple cycle, $p=F=1$ and $`b,u_e,C_i,C`$ are nonnegative integers. Number vertices cyclically, with edge $i$ joining $i$ to $i+1$. Define

```math
 \ell_i=(b-u_i)_+,\qquad B=b-\sum_i\ell_i,\qquad
 r_i=(b-C_i-\ell_{i-1}-\ell_i)_+ .
```

Here $`u_i`$ denotes the capacity of edge $i$, and $`x_+=\max(x,0)`$. Preparation is possible **if and only if**

```math
 \boxed{\begin{aligned}
 \min(C,\sum_i C_i)&\ge(n-2)b,\\
 B&\ge 0,\\
 \sum_{i\in I} r_i&\le B\quad\text{for every independent vertex set } I .
 \end{aligned}}
```

An independent set contains no adjacent vertices. On the square with all $`u_i=b`$, two opposite silent vertices demand $2b$ against $B=b$.

### Necessity

The first line is the [total transcript lower bound](many.md#2-counting-classical-transcripts) applied with the effective total budget. For the second, cut every edge with $`\ell_i>0`$. If there are at least two, their number equals the number of connected components after cutting. Apply section 1 with all sites retained and these components as blocks. With zero or one such edge the bound is immediate.

For the last line discard vertices with $`r_i=0`$ from $I$. If $I$ is empty the claim holds. Otherwise delete $I$ and cut the set $J$ of deficient edges with neither end in $I$. The resulting paths, including isolated vertices, number $`k=|I|+|J|`$. Section 1 gives

```math
 \sum_{i\in I} C_i +\sum_{e\in J} u_e \ge (|I|+|J|-1)b.
```

This also holds trivially for $k=1$. The deficient edges touching $I$ each touch it once. Rearranging therefore gives exactly $`\sum_{i\in I}r_i\le B`$.

### Sufficiency, including integer budgets

Build each of the $b$ coherent bits on a path obtained by omitting one cycle edge. If edge $i$ is omitted $`x_i`$ times, its pair usage is $`b-x_i`$ and site $i$ sends $`b-x_{i-1}-x_i`$ bits. Write $`x_i=\ell_i+v_i`$. It suffices to find integers $`v_i\ge0`$ with

```math
 v_{i-1}+v_i\ge r_i,\qquad \sum_i v_i\le B.
```

Any unused omissions can be assigned arbitrarily until the sum is $B$.

First minimize $`\sum_i v_i`$ over nonnegative reals with the displayed neighbor constraints. The linear program's dual maximizes $`\sum_i r_i q_i`$ over $`q_i\ge0`$ with $`q_i+q_{i+1}\le1`$. Its extreme points are independent-set indicators and, on an odd cycle, the all-half vector. Indeed along any path of fractional vertices joined by tight constraints one can perturb values alternately in either direction. A tight edge cannot join an integral vertex to a fractional one. Only a full odd cycle prevents a perturbation, forcing every value to be $1/2$.

If some $`r_i=0`$, remove that vertex from the objective and split the remaining path into two alternating independent sets. One has weight at least half the total. If every $`r_i>0`$, then

```math
 \sum_i r_i=nb-\sum_i C_i-2\sum_i\ell_i\le2B .
```

Thus the dual optimum is at most $B$. By linear programming duality so is the primal optimum. At an optimal primal extreme point the same alternating perturbation works along fractional variables joined by tight constraints, since the demands are integers. The only fractional case is a full odd cycle with all values half-integral. Round alternately up and down around it, ending with two adjacent round-ups across the closing edge. Every pair sum stays feasible and the total rounds up to the next integer, still at most $B$.

This proves exact feasibility by paths on cycles. For real capacities the same test gives the asymptotic rate region by scaling rational allocations. The argument uses the one omitted edge per path property of a cycle. It leaves open how far tree allocations reach on more general graphs. These are limits in a specified quantum communication model. They give no evidence that physical space is a tree or a ring.

## 4. A stronger test that mixes the two comparisons

Even on a complete graph the unweighted retained tests and the total bit count can miss an obstruction. To see it, keep a partition as in section 1 and give each retained block a weight $`\alpha_B`$ of $1$ or $1/2$. Each site inherits its block's weight $`\alpha_i`$, with zero for omitted sites. Put

```math
 R=\sum_{B}\alpha_B,\qquad
 W=\sum_{ij\in L}(\alpha_i+\alpha_j-1)u_{ij}.
```

For $R>1$ the same mean lengths satisfy

```math
 \boxed{\quad
 (R-1)b+\max(1,R-1)\log_2 F-\lambda
 \ \le\ W+\sum_i(1-\alpha_i)y_i .\quad}
```

A pair between two full-weight blocks costs its full log dimension. A pair between full and half costs half. A pair between two halves costs zero. This combines the product comparison with the all-half case of the [quantum Finner inequality](https://arxiv.org/pdf/1901.08287#page=3). All full weights give section 1. All singleton halves with no omissions give the [total transcript tests](many.md#2-counting-classical-transcripts).

### Example with no leaves

Take four sites, $b=3$, and $p=F=1$. One site $H$ has three edges of capacity one, and the other three form a triangle of capacity three per edge. Give $H$ three outgoing bits and each triangle site one. The total is six, as required. All unweighted tests pass with these lengths. If retained triangle vertices meet $m$ distinct blocks, their edges alone cover $(m-1)b$ for $`m\ge1`$. A separate block for $H$ receives one unit from each retained triangle vertex in edge capacity and one from each omitted triangle vertex in messages.

Yet weight $H$ by one and each triangle vertex by half, in four singleton blocks. The left side is $9/2$ and the right side at most $3$. **The triangle sites together must send at least six bits**, including any they send to $H$. A higher message budget at $H$ cannot help. Giving each triangle site two outgoing bits works. Use each once as the center of a one-bit star spanning all four sites. This consumes one pair bit on each edge incident to $H$ and two on each triangle edge.

### Proof of the mixed comparison

For frozen checks and a fixed label, reduce each block to a positive effect $`0\le E_B\le I`$ on its incident crossing registers by averaging over all its other local inputs. Let $`S_B`$ be the tensor product of diagonal matrices of Schmidt amplitudes on those registers. At full blocks use the local state $`S_B/\mathrm{tr}S_B`$ and at half blocks use $`S_B^2`$. Denote the resulting probabilities by $`A_{Bj}`$ and the check-only probabilities by $`A_B`$, as in section 1. We claim

```math
 P_{tj}\le w\,2^W\prod_B A_{Bj}^{\alpha_B}.
```

Split each crossing Schmidt amplitude into square roots on the two ends. This replaces each effect by $`K_B=S_B^{1/2}E_B S_B^{1/2}`$ in the contraction for the probability. Each edge carries a bra and a ket index. Cauchy–Schwarz over these paired indices, one edge at a time, bounds the contraction by the product of the Frobenius norms of the $`K_B`$. At a full block positivity gives

```math
 \|K_B\|_{\rm F}\le \mathrm{tr} K_B
 =(\mathrm{tr} S_B) A_{Bj}.
```

At a half block, in the diagonal basis of $`S_B`$ with entries $`s_a`$, use $`2s_a s_c\le s_a^2+s_c^2`$ and $`E_B^2\le E_B`$ to get

```math
 \|K_B\|_{\rm F}^2
 =\sum_{a,c}s_a s_c |(E_B)_{ac}|^2
 \le\mathrm{tr}(S_B^2 E_B^2)
 \le A_{Bj}.
```

Each full endpoint contributes at most $`2^{u_e/2}`$ to the trace factor on edge $e$. This proves the claim, with no need for a joint product replacement having the same local law at both ends of an edge.

Hölder now gives

```math
 \left(\sum_j P_{tj}^{1/R}\right)^R
 \le w\,2^W\prod_B A_B^{\alpha_B}.
```

For $`R\ge2`$ the interpolation of section 1 bounds $`(Qg_t)^{R-1}`$ by the right side times $`p_t^{R-2}`$. For $`1\lt R<2`$, Hölder against the constant vector bounds $`Qg_t`$ by the right side times $Q^{2-R}$.

To average the logarithms, let $`H_i`$ be the expected sum under $z$ of conditional bit entropies at the turns of site $i$, given the initial draw and all previous bits. The chain rule on the protocol tree gives $`\mathbb E_z\log_2(w/z_t)\le\sum_i H_i`$ by nonnegativity of relative entropy for the initial draw. For each block, $`\mathbb E_z[-\log_2 A_B]\ge\sum_{i\in B} H_i`$. Indeed, conditional on the draw, run just that block with its specified local state, simulating all other turns from their conditional laws under $z$. The path probability equals $`A_B`$ times the product of the simulated bit probabilities. Relative entropy from the conditional path law under $z$ to this law is nonnegative. The claimed block bound follows after averaging. Insert both estimates, use $`\mathbb E_z\log_2(a_t/z_t)\le0`$ when $`R\ge2`$, and use $`H_i\le y_i`$ to finish.

### Intermediate weights

The same inequality holds for arbitrary $`\alpha_B\in[0,1]`$ with $R>1$ if

```math
 W=\sum_{ij\in L}(\alpha_i+\alpha_j-1)_+u_{ij}.
```

Cut the weight cube into closed cells along $`\alpha_B+\alpha_D=1`$ for pairs of distinct blocks. On each cell $W$ is affine. Every vertex of a cell has coordinates in $`\{0,1/2,1\}`$. Indeed, connect fractional coordinates joined by tight sum constraints. A bipartite component admits a small alternating perturbation in either direction, precluding a vertex. An odd cycle forces half throughout its component.

Write the chosen weight vector as a convex combination of vertices $`\alpha^{(v)}`$ in one cell, with coefficients $`\theta_v`$. At each vertex discard its zero-weight blocks before applying the pointwise product comparison. That comparison works even if the remaining weights sum to one or less, since the restriction $R>1$ only enters later. Take the geometric mean of the pointwise inequalities with weights $`\theta_v`$. The edge exponent is exactly $W$. The local probabilities now carry exponents $`\theta_v\alpha_B^{(v)}`$ totaling $R$, so Hölder applies over the pairs $(v,B)$. Use the conditional bit entropy estimate separately for each such block law. Its coefficients sum to $`\alpha_B`$ at each block, proving the extension.

Two [nested partitions](treebudget.md) give the exact minimum communication from any one chosen group on an arbitrary graph at integer budgets for deterministic perfect preparation.

The [checker](check_retained.py) compares the budget tests with explicit path schedules, tests larger cycles by integer dynamic programming and evaluates mixed product comparisons using rational arithmetic. Run **python3 -I -B metric/check_retained.py** to reproduce the [results](retained_results.txt).
