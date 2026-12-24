# A forest count for jointly controlled measurement records

The [sign experiment](gaugeframe.md) gives a binary record. Imagine keeping the evidence in a long list of such records for three stations. Must they preserve the whole list, a count, or something in between?

For conditionally independent binary draws with affine probabilities, **the minimum number of summary labels is exactly the number of forests of a graph**. An edge represents a draw. Its endpoints describe how each possible reading depends on the controls. Using only one control parameter need not make the record cheap.

## 1. What must be recovered?

Let an unknown common parameter $z$ vary in a nonempty open ball in a finite-dimensional real vector space. Conditional on $z$, the $n$ observations are independent. Their probabilities $`p_i(z),1-p_i(z)`$ are known affine functions, strictly positive on the ball. Constant or deterministic slots can be omitted. For [quantum probes](gaugechannel.md), this includes separately prepared input states whose density matrices depend affinely on the same knobs, followed by fixed binary measurements. It does not include arbitrary entangled inputs.

A summary encoder sees the string $x$ of outcomes. A decoder receiving only the label must be able to **sample from the full original distribution** for every $z$, without knowing $z$. Both may use private randomness. They have no other channel or shared random seed. This is statistical sufficiency. We do not require reproducing the very same realization. If all strings have positive probability the latter task simply needs all $2^n$ labels.

### Even randomized encoders cannot merge different likelihood ratios

Write $`P_z(x)`$ for the string probability. Group strings when their likelihood functions are proportional by a positive constant. The group label suffices. Sample within it by the conditional distribution under one fixed $`z_0`$, since that distribution is independent of $z$.

Conversely take any successful encoder and decoder. Under $`P_{z_0}`$ consider the random input $x$, label $y$ and reconstruction $x'$. Write $`R(x)=P_z(x)/P_{z_0}(x)`$. The likelihood ratio at the label is the conditional mean of $R$ given $y$, by summation. Likewise the output ratio is the conditional mean of the label ratio given $x'$. The second moment cannot increase at either step, and the final one equals the initial one since the reconstructed laws match. Thus the first conditional variance is zero. All strings reaching a common label have the same ratio, for every $z$. This proves minimality.

## 2. Turn probabilities into edges

Normalize each nonconstant outcome function by its value at $`z_0`$. Make one vertex per distinct resulting affine function. For each slot draw an edge connecting its two vertices. Allow parallel edges and distinguish the slots. Its endpoints differ since the probability is nonconstant.

Orient each edge toward the observed outcome. The likelihood ratio of the whole string factors as
```math
 \frac{P_z(x)}{P_{z_0}(x)}
   =\prod_{v} v(z)^{d_x(v)},
```
where $`d_x(v)`$ is its indegree at $v$. Equality on a ball is polynomial identity. Nonconstant affine factors are irreducible and the normalization removes scalar ambiguity. Unique factorization therefore makes the **indegree vector exactly the minimal sufficient label**.

This graph is bipartite. The nonzero gradients of normalized factors on an edge are negative multiples of one another. In each component choose a direction along that line. The two parts correspond to positive and negative multiples.

### Count the labels

The number of indegree vectors equals the number of acyclic edge subsets, counting the empty set and regarding two parallel edges as a cycle. This classical orientation count is reviewed and proved in [Degree Sequences vs. Forests in Finite Graphs, Theorem 2.10](https://arxiv.org/pdf/2603.02151#page=9). Here is a direct derivation that includes parallel edges.

For a nonloop edge $uv$ first delete it and fix attainable indegrees at the other vertices. The possible indegrees at $u$ form an unbroken integer interval, with the value at $v$ then determined by the total. Indeed take orientations at the extremes. Among the edges reversed between them, directed as in the smaller choice, there is a directed path from $u$ to $v$ if the extremes differ. All intermediate vertices are balanced in this difference graph and $u$ has excess outgoing degree, so $v$ must be reachable. Reversing a path increases the indegree at $u$ by one, and iteration reaches the larger choice.

Restoring the edge grows each such interval by one. The number of intervals equals the number of indegree vectors in the contracted graph, since the merged indegree is determined and orientations lift. In the recursion count each loop as contributing one fixed indegree. Thus the count satisfies deletion plus contraction on nonloops, ignores loops and is one on the empty edge set. The same recurrence counts forests by separating those containing the edge, proving the claim.

## 3. Consequences for arithmetic tensor geometry

Let $D$ denote this count. Once a minimum label is formed, give the three stations a common index with one term per label, allowing fixed local permutations. Under exactly the [shared-index rule](cost.md#2-where-atg-enters) the arithmetic tensor geometry value at perimeter $L$ is
```math
 \boxed{\frac{L}{2}\log_2 D.}
```
This prices the formal target after statistical compression. It does not price preparing states, measuring them, learning the probability functions or locally generating random samples. Nor is it a Shannon entropy. Independent copies of the whole inference problem with separate parameters have disjoint graphs. Hence their $D$ values multiply and the same [asymptotic implementation argument](cost.md#3-reaching-the-rate-with-three-wires) applies under its grid and error assumptions.

* Independent unknown probabilities give $n$ disjoint edges and $D=2^n$.
* Repeating a common unknown probability gives $n$ parallel edges and $D=n+1$. One count suffices. Independent groups of sizes $`n_i`$ give the product of $`n_i+1`$.
* The four edges of a square give $D=15$ for 16 histories. A matching of four edges gives $D=16$ even if a **single scalar** drives every draw.
* For $`\ell`$ repetitions of each original draw, keeping the same parameter, every forest $F$ of the original graph yields $`\ell^{|F|}`$ choices of copies. Thus $`D_\ell=\sum_F\ell^{|F|}`$. The coefficient of $`\log_2\ell`$ in the asymptotic cost is $L/2$ times the maximum forest size, the number of vertices minus the number of components.

### Can one detector realize these graphs?

Yes. Fix any single binary effect with distinct minimum and maximum probabilities $`a\lt b`$. Choose $`p_0`$ strictly between them. For any finite bipartite multigraph without isolated vertices use positive distinct numbers $`\alpha_i`$ close to $`1-p_0`$ on the left and positive distinct numbers $`\beta_j`$ close to $`p_0`$ on the right. On edge $ij$ prescribe
```math
 p_{ij}(z)=\frac{\beta_j}{\alpha_i+\beta_j}(1+\alpha_i z),
 \qquad
 1-p_{ij}(z)=\frac{\alpha_i}{\alpha_i+\beta_j}(1-\beta_j z).
```
On a sufficiently small interval about zero all these probabilities for the first outcome lie in $(a,b)$. A mixture of the two extreme input eigenstates with weight $`(p_{ij}-a)/(b-a)`$ on the larger one realizes each slot. Normalizing the two factors at zero recovers exactly the given graph. The common preparation schedule, including its precision, is supplied to the model.

A generic small change in jointly controlled probabilities can destroy equality of normalized factors. The price of **exact** statistical preservation may then jump. Approximate compression and [coherent coding before measurement](gaugechannel.md) are separate problems. The earlier [arithmetic sign correction](overlap.md) imposes a different requirement on the record, so its minimum need not equal this one.

Run **python3 -I -B metric/check_flagcost.py** for [exact graph and likelihood checks](check_flagcost.py) and [results](flagcost_results.txt).
