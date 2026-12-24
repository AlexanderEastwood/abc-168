# An exact price for messages from any chosen group

Pick any group $D$ of stations. Count every classical bit a member sends, including broadcasts. All other stations can talk for free. Can arbitrary quantum measurements and interactive communication beat the cheapest way of sending corrections along trees?

**For certain preparation with integer pair budgets, the answer is no.** With the same pair capacities, there is a protocol using one spanning tree per coherent bit that spends at most the original protocol's *expected* number of charged bits, even in its worst case. It also uses the minimum total communication. The minimizing trees may depend on the group.

## 1. Model and formula

Use the [many-station model](many.md#1-what-is-counted) of independent initial pairs, local quantum operations and classical communication, with no free information in the schedule. Prepare a uniform coherent label on $Q=2^b$ values at all $`n\ge3`$ sites $V$ with certainty. For now $b$ is a positive integer. A pair on edge $e$ has local dimensions at most $`2^{u_e}`$, where $`u_e`$ is a nonnegative integer. A missing link has $`u_e=0`$. Set $`U=V\setminus D`$.

Make $`u_e`$ copies of each edge. A protocol exists exactly when there are $b$ edge-disjoint spanning trees in this multigraph. Equivalently, every partition into $l$ nonempty blocks has at least $(l-1)b$ crossing copies. When this holds, the minimum number of charged bits is

```math
 \boxed{\min_{T_1,\ldots,T_b}\sum_{a=1}^b\sum_{i\in D}
 (\deg_{T_a}(i)-1)
 =2b(n-1)-b|D|-r_0-r_1 .}
```

Here $`r_0`$ is the largest number of copies one can split into $b$ forests using just edges within $U$. For $`r_1`$ one may use all edges except those within $D$. The minimum is over the disjoint spanning trees above. Compute the ranks separately. The same formula prices both expected cost and worst-case cost.

This is a statement for **one chosen group at a time**. Separate upper bounds on every sender pose a [different problem](simultaneous.md). For cycles see the [exact test](retained.md#3-a-complete-test-for-one-cycle).

## 2. Two nested partitions give a quantum lower bound

Take an outer partition $`\mathcal B`$ of $V$ and an inner partition $`\mathcal A`$ of $U$ with every inner block contained in one outer block. Use the empty partition on an empty set. Let $`k=|\mathcal A|+|\mathcal B|`$. Charge the following pair capacities, allowing the two sums to overlap.

```math
 W=\sum_{\substack{e\subset U\\ e\text{ crosses }\mathcal A}}u_e
 +\sum_{\substack{e\not\subset D\\ e\text{ crosses }\mathcal B}}u_e .
```

For any exact deterministic protocol,

```math
 \boxed{\mathbb E[\text{bits from }D]+W\ge(k-2)b.}
```

This bound allows real log dimensions. Its key feature is that a link from $U$ to $D$ within the same outer block contributes nothing. It can be arbitrarily large.

### Pointwise comparison

Fix the public seed and pure decompositions of the independent sources. Purity of the final target implies that almost every such draw gives the target on every positive-probability transcript. Freeze the incoming messages along transcript $t$. Each station checks its outgoing messages and tests its output for label $j$. These tests give local positive effects bounded by the identity. Their joint probability is $`P_{tj}=p_t/Q`$, with $`p_t`$ the transcript probability in this draw.

For each outer block $B$ contract its internal sources with its local effects, leaving an effect $`E_B`$ on its incident external registers. This means taking the partial expectation against the internal states. It is positive and at most the identity. Let $`a_{Bj}`$ be its expectation when each external register carries its actual marginal. The [half-weight comparison](retained.md#proof-of-the-mixed-comparison) applied to $`E_B/\|E_B\|_\infty`$ gives

```math
 P_{tj}^2\le\prod_{B\in\mathcal B} a_{Bj}\|E_B\|_\infty .
```

A zero effect makes this immediate. Here $`\|\cdot\|_\infty`$ is the largest eigenvalue for a positive operator. This step also follows from the [quantum Finner inequality](https://arxiv.org/pdf/1901.08287#page=3).

To bound each norm, replace the effects at all charged stations of $B$ by identities. This only increases the operator in positive order. It is now identity on their external registers and a positive operator on the external registers of $`B\cap U`$. The norm is at most the trace on the latter registers after stripping off the identities, or their joint dimension times the expectation putting them in the maximally mixed state. Thus each crossing edge of the outer partition pays one dimension factor per uncharged endpoint.

In that expectation the only remaining connections **between** inner blocks inside $B$ are direct pairs. Links to ignored stations leave local marginals. Apply the [full-weight product comparison](many.md#3-counting-pair-resources-at-each-partition) across these inner blocks, paying one dimension factor per connecting edge. Specifically, on such an edge with Schmidt amplitudes $`s_l`$, the comparison puts the diagonal probabilities $`s_l/\sum_m s_m`$ independently on both ends. Write $`a_{Aj}`$ for the resulting probability that inner block $A$ passes all its checks and all its labels are $j$.

Collect the factors. An outer crossing between two uncharged ends also crosses the inner partition and costs twice. An outer crossing with one uncharged end costs once. A crossing of inner blocks within an outer block costs once. This is exactly the accounting in $W$, so

```math
 P_{tj}^2\le 2^W\prod_{B\in\mathcal B} a_{Bj}\prod_{A\in\mathcal A} a_{Aj}.
```

### Sum over labels and transcripts

For either kind of block let $`a_L`$ be the probability of matching the outgoing messages alone, under that block's comparison input. Then $`\sum_j a_{Lj}\le a_L`$. The input used for each block is fixed independently of $t,j$. Taking $k$-th roots and summing over labels by Hölder yields

```math
 Q^{k-2}p_t^2\le 2^W q_t r_t,\qquad
 q_t=\prod_B a_B,\qquad r_t=\prod_A a_A .
```

The $`q_t`$ are a normalized transcript law obtained by running the interactive protocol on independent outer blocks. If $`d_t`$ counts bits from $D$, then $`s_t=2^{-d_t}r_t`$ is another normalized law. Run independent inner blocks and let the charged stations emit fair bits in place of their messages. The schedule and stopping rule are unchanged. Taking logarithms and averaging under $`p_t`$ gives the claimed bound, strengthened on its right by both nonnegative relative entropies $`D_{\rm KL}(p\Vert q)+D_{\rm KL}(p\Vert s)`$ in bits. Average over initial draws to finish.

### Allowing later selection

If a later observer may select runs without changing outputs, let $p$ be success probability and $F$ accepted target overlap. The [mixed comparison argument](retained.md#proof-of-the-mixed-comparison) applies to the nested pointwise inequality, with $R=k/2$ for $k>2$. Indeed selection can only reduce each diagonal probability. The $k$ factors each have weight $1/2$. The two comparison laws above charge each station of $U$ twice and each charged site once. With $`C_D`$ a worst-case group budget this yields

```math
 p^2 Q^{k-2} F^{\max(2,k-2)}\le 2^{W+C_D}.
```

In detail, write $`m_t,g_t`$ for accepted mass and target contribution on one path, before averaging over the initial draw. Put $`L_t=2^{W+d_t}q_t s_t`$. Hölder over labels gives $`\sum_j P_{tj}^{2/k}\le L_t^{1/k}`$ for the accepted diagonals. For $`k\ge4`$, interpolation with $`\sum_j P_{tj}\le m_t`$ as in [the transcript calculation](many.md#2-counting-classical-transcripts) gives $`Qg_t\le L_t^{1/(k-2)}m_t^{(k-4)/(k-2)}`$, omitting the last factor for $k=4$. For $k=3$ one gets $`Qg_t\le Q^{1/2} L_t^{1/2}`$ by Hölder against the constant vector. Sum by Hölder over paths and initial draws, using $`\sum_t q_t=\sum_t s_t=1`$, $`\sum_t m_t`$ averaging to $p$ and $`\sum_t g_t`$ averaging to $pF$. This proves the bound. Only the certain, exact case is claimed optimal here.

## 3. Why the price is attainable

For a multigraph on vertex set $X$ and a set of edge copies $J$, the largest size of a subset of $J$ splittable into $b$ forests is

```math
 r(J)=\min_{\pi}\left[b(|X|-|\pi|)+|J_\times(\pi)|\right].
```

Here $`\pi`$ runs over partitions of $X$ and $`J_\times`$ denotes the crossing copies. This is the [matroid union rank theorem of Edmonds, stated as Theorem 2.5 here](https://doi.org/10.1112/jlms.70668), applied to $b$ copies of the graphic matroid. Indeed its rank expression minimizes $`|J\setminus Y|+b(|X|-c(Y))`$ over $`Y\subseteq J`$, where $c(Y)$ counts components including isolated vertices. Taking components gives one direction. Taking all edges internal to a proposed partition gives the other.

For the full graph the [ordinary quantum partition bound](many.md#3-counting-pair-resources-at-each-partition) implies rank $b(n-1)$. A set of that size split into $b$ forests must give $b$ spanning trees. Conversely each tree prepares one bit using the [outward protocol](many.md#4-certainty-on-a-weighted-graph). Bundle independent qubit pairs into the allowed pair dimensions.

Price each edge by its number of endpoints in $D$. The matroid union theorem also says the sets splittable into $b$ forests form a matroid. Take a maximum independent set of price-zero edges, extend it to a maximal one with prices at most one, then extend to a basis using all prices. The successive sizes are $`r_0,r_1,b(n-1)`$ by matroid augmentation. Any basis has at most $`r_0`$ zero-price edges and at most $`r_1`$ edges of price at most one. Thus the minimum total price is $`2b(n-1)-r_0-r_1`$. Each charged station sends one fewer bit than its degree on each tree. Subtract $`b|D|`$ to get the announced communication cost.

It remains to show that the quantum lower bound attains this cost. Choose $`\mathcal A`$ minimizing the rank expression for $`r_0`$ on $U$, and $`\mathcal B`$ minimizing it for $`r_1`$ on $V$. We may make them nested. If an inner block meets $h$ outer blocks, splitting it along those blocks would lower its rank expression's first term by $b(h-1)$. Optimality forces at least $b(h-1)$ copies within that inner block crossing the split. So merging those $h$ outer blocks raises the first term for $`r_1`$ by exactly $b(h-1)$ while saving at least that many crossings. This preserves optimality. Repeat until every inner block is contained. The two minima now sum to

```math
 r_0+r_1=b(|U|+n-k)+W .
```

Substitution in section 2 proves equality with the tree protocol. The same proof applies at the level of rates to rational budgets by scaling.

## 4. When free messages cannot help

Take two triangles $ABC$ and $CDE$ meeting only at $C$. Give each of their links capacity $b$. Charge messages from $A,B,C$. Use inner block $DE$ and outer blocks $A,B,CDE$. Then $W=0$, so at least $2b$ charged bits are required. The tree $AC,BC,CD,DE$ attains this. For $b=1$, outgoing caps $(0,0,1,1,1)$ meet the total budget and every [unweighted retained test](retained.md#1-keep-some-stations-and-count-the-messages-from-the-rest). Indeed a retained graph has at most two components, and a disconnected one omits $C$, whose one bit pays the deficit. Nevertheless the charged stations have only one bit between them.

Now take $b=16$, scale the outgoing caps to $(0,0,16,16,16)$ and add one pair bit on each of $AD,AE,BD,BE$. All pairs are present. The same nested test gives $W=4$, hence a price of **28 charged bits**. To attain it use the old tree twelve times. On each of four other trees use a different added link in place of the edge from its $A$ or $B$ endpoint to $C$. Each substitution saves one charged bit. Even a complete graph can therefore pass all the unweighted tests while violating the required group price.

### Even the single-partition mixed tests can miss a cost

Take $b=8$, $`u_{AB}=u_{AC}=u_{BC}=8`$, $`u_{CD}=16`$,
$`u_{AD}=u_{BD}=1`$. Give $(A,B,C,D)$ outgoing budgets $(0,0,8,8)$.
Every [single-partition mixed test](retained.md) holds with the budget vector
itself. The checker enumerates 189 nontrivial half-integral choices including
redundant descriptions of omissions. For deterministic preparation linearity on each cell then implies
all intermediate choices. This complete graph has no leaves.

Here the charged group is $`\{A,B,C\}`$, so $`U=\{D\}`$. Choose outer blocks $`\{A\},\{B\},\{C,D\}`$.
The two-level test requires at least $16-2=14$ bits from $A,B,C$.
Raising the allowance of station $C$ to 14 suffices. Use $CD$ on all eight trees, attaching $A$
and $B$ directly to $C$ except that one tree substitutes $AD$ for $AC$,
and one substitutes $BD$ for $BC$. Station $D$ sends only two bits.
With both weak links absent the same example scaled to $b=1$ passes
all single-partition mixed tests but fails the nested test.

These are limits for a deliberately chosen quantum state and resource model. The arithmetic fixes neither the quantum preparation task nor the cost of sending a signal.

Run **python3 -I -B metric/check_treebudget.py** for [exhaustive and seeded checks](check_treebudget.py) and [output](treebudget_results.txt).
