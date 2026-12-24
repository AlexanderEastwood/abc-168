# Sharing one coherent label among many stations

Suppose four stations want a coherent copy of the eight directions used in the [phase experiment](overlap.md). With only independent quantum pairs to start from, certainty costs **six communicated bits and nine bits of pair capacity**. Both minima can be attained together. With no messages, a perfect accepted state has probability at most $1/8$. These statements refer to preparing a particular quantum state. The arithmetic alone requires no such preparation.

## 1. What is counted

Use the [communication model](messages.md) with $`n\ge 3`$ stations and independent finite-dimensional bipartite quantum sources, one per edge, conditional on any public seed. The stations may use local quantum operations and interactive classical communication. There is no additional shared quantum state. Preparation ends before an observer selects runs by local flags. No operations on the outputs depend on the observer's decision.

We take each output register to have $Q$ levels. If extra levels are present, a local channel can preserve the target subspace and send the complement to a fixed label in a separate branch. This can only add target overlap.

The classical protocol is a binary tree of depth at most $C$ for each seed, with no free signaling by timing or routing. A public broadcast bit counts once, regardless of audience. In a point-to-point protocol a bit sent privately to one recipient counts once per transmission. A broadcast can simulate that transmission with others ignoring it, so the converses cover both models. The constructions below specify which they use.

Each edge $e$ has local dimensions bounded by $`m_e`$. A missing edge has $`m_e=1`$. Write
```math
 U=\sum_e \log_2 m_e,\qquad
 |G_{n,Q}\rangle=\frac{1}{\sqrt Q}\sum_{j=1}^Q |j\rangle^{\otimes n},\qquad
 b=\log_2 Q .
```
Here $U$ is an unweighted pair budget, the sum of the logs of the dimensions at one end of each pair. Let $p$ denote the acceptance probability and $F$ the squared overlap with the target, meaning $`\langle G_{n,Q}|\rho_{\rm accepted}|G_{n,Q}\rangle`$. All bounds involving the accepted state are trivial at $p=0$.

### Joint tradeoff

With $p,F>0$ put $`h=\max(0,\log_2(QF))`$ and $`\lambda=-\log_2 p`$. For $`n\ge 4`$,
```math
 \boxed{
 U\ge nh/2,\qquad
 \lambda\ge\max\left\{0,\frac{(n-2)h-C}{2},(n-1)h-U\right\}.}
```
The same statements apply at $n=3$ for $F=1$. Rates refer to the limits of the budgets divided by the number of target bits. Section 7 gives the weighted tradeoff for imperfect three-station outputs. On the complete graph, with freedom to allocate pair capacity, all displayed bounds can be met simultaneously at leading order for fixed $n$ as $b$ grows. The proof below allows sublinear overhead in $U$ and in $`\lambda`$.

For perfect deterministic preparation $`U\ge(n-1)b`$ and $`C\ge(n-2)b`$. A star with unconstrained edge choice attains the pair bound and requires only $`\lceil(n-2)b\rceil`$ broadcast bits. Point-to-point transmission attains the same integer count for $Q$ a power of two, including all $Q=8^k$.

### Prior results and scope

[Hua Sun's product comparison and capacity theorem](https://arxiv.org/pdf/2611.32886#page=5), [Shekhar and Elkouss on distillation and the strong converse](https://arxiv.org/pdf/2611.37558#page=21) and [Ishihara, Roga and Takeoka on network limits](https://arxiv.org/pdf/2611.38674) treat distillation with unrestricted classical communication. In particular the deterministic pair bound is already known. The argument here tracks the number of possible transcripts, the accepted probability and the pair budget together. It uses the [quantum Finner inequality of Renou and collaborators](https://arxiv.org/pdf/1901.08287#page=3). See also the [zero-communication bounds](https://arxiv.org/abs/2503.09473) and [Vrana and Christandl on stochastic extraction](https://arxiv.org/abs/1603.03964). We make no priority claim.

## 2. Counting classical transcripts

Fix the public randomness. For a transcript $t$, let $`p_t`$ be the joint probability of the transcript and acceptance, and $`g_t`$ the overlap contribution from that unnormalized accepted output. Thus $`\sum_t p_t=p`$ and $`\sum_t g_t=pF`$ for the fixed-seed protocol. Let $`P_j`$ be the corresponding unnormalized probability of seeing label $j$ at all stations upon measuring those outputs in the label basis. Positivity bounds the magnitude of each off-diagonal entry between two common labels by the geometric mean of its two diagonal entries. Consequently
```math
 Qg_t\le\left(\sum_j\sqrt{P_j}\right)^2,\qquad \sum_j P_j\le p_t.
```

Freeze incoming messages as in the [three-station argument](messages.md). Each station checks its own outgoing messages against $t$, with local failure on a mismatch. Let $`a_{ij}`$ be the marginal probability that station $i$ passes its local transcript check and outputs $j$, **ignoring the final acceptance decision**. The product experiment runs the protocol on the product of all station marginals. Its probability of transcript $t$ is $`q_t=\prod_i\sum_j a_{ij}`$, so $`\sum_t q_t=1`$.

In the frozen experiment the only sources are independent pairs. By quantum Finner with exponent weight $1/2$ per station, the probability that all checks pass and all labels equal $j$ is at most $`\prod_i a_{ij}^{1/2}`$. Rejecting any subset of runs can only reduce that diagonal entry, even when the observer compares multiple flags. Thus Hölder gives
```math
 \sum_j P_j^{2/n}\le \sum_j\prod_i a_{ij}^{1/n}\le q_t^{1/n}.
```
For $`n\ge 4`$, write $1/2$ as the convex combination of $2/n$ and $1$ with first weight $n/(2(n-2))$. Interpolating the two sums by Hölder and squaring gives
```math
 Qg_t\le q_t^{1/(n-2)}p_t^{(n-4)/(n-2)} .
```
At $n=4$ omit the last factor. Summing over at most $K=2^C$ transcripts gives by Hölder again
```math
 QpF\le K^{1/(n-2)}p^{(n-4)/(n-2)},\qquad
 \boxed{p^2(QF)^{n-2}\le 2^C.}
```
The first inequality passes to random public seeds by averaging and concavity, with the same convention at $n=4$. For $n=3$ the interpolation step need not hold. The known bound here from the three-station calculation is $`p^2QF^2\le 2^C`$.

If $p=F=1$, each transcript with positive probability must itself give the target. A sharper statement follows directly from $`P_j=p_t/Q`$ and the frozen Finner bound for every $`n\ge3`$.
```math
 Q^{n-2}p_t^2\le q_t,\qquad \sum_t p_t^2\le Q^{2-n}.
```
The transcript entropy conditional on any public seed outside a null set is at least $(n-2)b$, by Jensen. This also bounds the average number of bits for prefix-free transcripts.

## 3. Counting pair resources at each partition

For any partition into $`k\ge 2`$ nonempty blocks, write $`E_\times`$ for the crossing edges. Then
```math
 \boxed{p(QF)^{k-1}\le\prod_{e\in E_\times}m_e.}
```
For independent pure edges, with nonnegative Schmidt coefficients $`s_{ej}`$ satisfying $`\sum_j s_{ej}^2=1`$, the right side can be replaced by
```math
 M=\prod_{e\in E_\times}\left(\sum_j s_{ej}\right)^2 .
```
This is at most the dimension product by Cauchy–Schwarz. The comparison below adapts [Sun, Section 3](https://arxiv.org/pdf/2611.32886#page=6) and [Shekhar and Elkouss, Lemma 8.1 and Theorem 8.2](https://arxiv.org/pdf/2611.37558#page=22), keeping only accepted branches.

Work first with pure sources. Allow free cooperation within each block and prepare internal edges locally. Compress the equal-label vectors $`|j\rangle^{\otimes |B|}`$ of a block $B$ to the single basis $`|j\rangle`$, mapping the orthogonal complement to a fixed output via a separate channel branch. The tensor product of the equal-label compression maps preserves the original target contribution, and the other branches add nonnegative overlap. It therefore suffices to upper-bound overlap for the $k$ blocks with one output each.

In a second comparison experiment, replace each crossing pair independently at its two endpoints by diagonal states with probabilities $`s_{ej}/z_e`$, where $`z_e=\sum_j s_{ej}`$. This experiment differs from the transcript comparison in section 2. For any product of positive effects on the blocks, the actual probability is at most $M$ times the comparison probability. Indeed decompose the effects into rank-one terms. In the amplitude of one such term, split each edge weight $`s_{ej}`$ between its two endpoints as two factors $`\sqrt{s_{ej}}`$. The absolute value of the contraction of these weighted local vectors is at most the product of their Euclidean norms. Apply Cauchy–Schwarz to one edge index at a time, replacing the two incident arrays by their norms over that index, with all other indices fixed. This preserves their full norms. After squaring, each local squared norm equals its comparison probability times one $`z_e`$ per incident edge. Summing the rank-one inequalities proves the claim.

Refine the transcript by all local flags to make acceptance fixed on each refined branch. This time there is no bound on the transcript count. The comparison input is a product between blocks. For each accepted branch $t$ its output comparison probabilities at label $j$ factor locally, so with the new comparison probability $`q_t`$,
```math
 \sum_j P_j^{1/k}\le (M q_t)^{1/k}.
```
Indeed apply the product-effect comparison to each $`P_j`$ and use Hölder over labels. Interpolation between $1/k$ and $1$ with first weight $k/(2(k-1))$ now gives
```math
 Qg_t\le (M q_t)^{1/(k-1)}p_t^{(k-2)/(k-1)}.
```
Sum over the accepted branches and use $`\sum_t q_t\le1`$. This gives $`QpF\le M^{1/(k-1)}p^{(k-2)/(k-1)}`$, including $k=2$ by omitting the power of $p$. For mixed independent pairs take any pure decomposition separately for each edge and average the last inequality by Hölder. The same bound holds with the mean of $M$ and hence with the dimension product. The same argument averages public seeds under common dimension limits. The sums can be replaced by integrals for classical flag distributions, using a dominating measure for the local instruments in finite dimension.

For $k=n$ this proves $`U\ge(n-1)h-\lambda`$ when $`QF\ge1`$. There is also a stronger cut constraint. For every single-station cut the Schmidt rank of each pure output after resolving all local operations is bounded by the product of incident dimensions. Its overlap with a state of $Q$ equal Schmidt coefficients is at most that rank divided by $Q$, by projecting onto the local Schmidt support. This also holds for mixtures on accepted runs. Each station therefore needs total incident log dimension at least $h$. Summing gives $`2U\ge nh`$.

## 4. Certainty on a weighted graph

Let a connected graph have nonnegative cost $`d_e`$ per pair bit on edge $e$. At $p=F=1$ the least possible weighted pair cost is exactly
```math
 \min\sum_e d_e\log_2 m_e=b\cdot\text{length of a minimum spanning tree}.
```
For a threshold $`t\ge0`$ partition the graph into the $k(t)$ components connected by edges of cost at most $t$. The crossing edges cost more than $t$. The partition bound gives $`\sum_{e:d_e>t}\log_2 m_e\ge (k(t)-1)b`$. Integrate over $t$. A minimum spanning tree built by adding edges in order of increasing cost whenever they join components has exactly $k(t)-1$ edges above each threshold. This proves the lower bound since any spanning tree must have at least that many.

To attain it, put one maximally entangled pair of dimension $Q$ on each chosen tree edge. Start with any one of these pairs as the coherent label. Add another edge joining the current subtree to a new vertex. At the attachment vertex subtract the current label from the fresh pair index modulo $Q$, measure the difference, and send it to the new vertex. Subtracting that difference there extends the coherent label without disturbing its amplitudes. This takes $n-2$ transmissions of one $Q$-valued symbol. For dyadic $Q$ it attains the message lower bound too. For any $Q$ a star center can encode its entire tuple of differences in one broadcast of $`\lceil(n-2)b\rceil`$ bits. The star need not be a minimum spanning tree. This extends the deterministic case of the [triangle calculation](price.md).

## 5. A cycle with rare exact success

Now suppose every edge is available and all pair bits have unit cost. For any positive integer $r$, we can prepare a perfect coherent label on $2^r$ values with no messages, using
```math
 U=nr/2+O_n(\sqrt r+1),\qquad
 -\log_2 p=(n-2)r/2+O_n(\sqrt r+1).
```
The subscript on the error term allows dependence on the fixed station count $n$. Use only a cycle, numbering its $n$ edges from $0$ to $n-1$. Put independent maximally entangled pairs of common dimension $m$ on those edges. As in the [three-site extraction](cost.md#3-reaching-the-rate-with-three-wires), we use local filters and accept only if every filter succeeds.

Here are explicit integer choices. Let
```math
 D=\max(2,\lceil\sqrt{r/2}\rceil),\quad B=2^{D+2},
 \quad L=(nB)^D,\quad m=nL.
```
Write each vector of $D$ digits from $0$ to $B-1$ as a base-$`nB`$ integer. Let $P$ contain all such encodings in the most populous squared-norm class. There are at most $DB^2$ classes. Thus
```math
 L|P|\ge n^D B^{2D-2}/D\ge 2^r,
```
since $`(D+2)(2D-2)\ge 2D^2\ge r`$ and $`n^D\ge D`$. If $`v_1+\cdots+v_{n-1}=(n-1)v`$ with every entry in $P$, no digit carries occur. The average of those digit vectors is the vector for $v$. Equal squared norms imply zero variance, so every vector agrees. This is the constant-norm construction of [Behrend](https://doi.org/10.1073/pnas.32.12.331) with enough room for $n-1$ summands.

Mark any $2^r$ distinct pairs $(x,v)$ with $`0\le x\lt L`$ and $`v\in P`$. The corresponding tuple on the cycle edges is
```math
 (x,\ x+v,\ \ldots,\ x+(n-1)v).
```
All entries are less than $m$. At each station the two adjacent indices determine a marked pair uniquely if one exists, including at the station where the last edge meets the first. On success the local map sends that pair of basis indices to the corresponding label and annihilates all unmarked pairs. Each such map is a partial isometry. A surviving cycle has $n-1$ successive increments in $P$ and total increment $(n-1)v$ with $`v\in P`$, so the constant-norm argument forces a single marked pair around the cycle. Exactly $2^r$ tuples survive with the same amplitude $m^{-n/2}$.

Hence $p=2^r/m^n$. Since $`\log_2 m=r/2+O_n(\sqrt r+1)`$, the two claimed bounds follow. For zero bits omit this step.

## 6. The joint optimum at leading order

Use first the dyadic case $Q=2^b$ and require $F=1$. To avoid confusion between available and used pair bits, write $`U_0\ge nb/2`$ for the available leading budget. Split the desired label into $s$ bits on a star and $b-s$ on a cycle, with
```math
 s=\left\lfloor\min\left(b,\frac C{n-2},\frac{2U_0-nb}{n-2}\right)\right\rfloor .
```
Prepare the star part with certainty and the cycle part by filtering. The tensor product of the two successful states gives the full label by a local relabeling. The number of transmitted bits is $(n-2)s$ under either accounting rule. The pair cost and negative log success are
```math
 \begin{aligned}
 U&=nb/2+(n-2)s/2+O_n(\sqrt{b-s}+1),\\
 \lambda&=(n-2)(b-s)/2+O_n(\sqrt{b-s}+1).
 \end{aligned}
```
This meets the lower bound on $`\lambda`$ with the stated sublinear slack and uses $`U\le U_0+O_n(\sqrt b+1)`$. It gives no guarantee at an exact finite pair cap without that slack. At the deterministic endpoint the cycle is absent and there is no overhead.

For $`n\ge4`$ and required overlap $`F_0>0`$, set $`h_0=\max(0,\log_2(QF_0))`$. Use the same construction for $`\lceil h_0\rceil`$ bits, allowing an extra $`O_n(1)`$ pair bits for rounding the leading budget $`U_0\ge nh_0/2`$ upward if necessary. Keep only the first $`\lceil QF_0\rceil`$ labels by a final local projection at each site. This costs at most one additional bit of negative log success. Embed the retained labels into the requested $Q$-dimensional outputs. The accepted uniform superposition has overlap $`\lceil QF_0\rceil/Q\ge F_0`$. Thus the same leading tradeoff holds with $`h_0`$ replacing $b$. The argument covers non-dyadic perfect targets as well, including $n=3$ for the perfect case. Use the direct star for certainty at finite non-dyadic size.

## 7. Three stations with imperfect accepted labels

For three stations the fidelity exponent in section 2 differs from the higher-dimensional result. The gap can be closed by accounting for **who sends each bit**. Assign edge $i$ opposite station $i$ the length $`d_i`$, with $`0\le d_1\le d_2\le d_3\le d_1+d_2`$. Put
```math
 u_i=\log_2 m_i,\qquad \ell=\sum_i d_i u_i,\qquad
 S=(d_1+d_2+d_3)/2,\qquad D=d_1+d_2-d_3.
```
Write $`f=-\log_2 F`$ and suppose $`h=b-f\ge0`$. If $`F\le1/Q`$, an uncorrelated basis state already meets the overlap requirement. The simultaneous bounds for $`h\ge0`$ are
```math
 C\ge b-2f-2\lambda,\qquad
 \boxed{\ell\ge\max\left\{Sh,\ (d_1+d_2)h-D\lambda,\ 2S(h-\lambda)-d_3 C\right\}.}
```
The first inequality comes from [the three-station message proof](messages.md). The first two length bounds follow from $`u_i+u_j\ge h`$ for every distinct pair and $`U\ge2h-\lambda`$ by the [triangle calculation](price.md). The third length bound is especially relevant when messages are scarce. At unit lengths these give
```math
 U\ge3h/2,\qquad
 \lambda\ge\max\left\{0,\frac{b-2f-C}{2},2h-U,h-\frac{U+C}{3}\right\}.
```

### Charging the missing station's messages

Condition on a public seed and pure edge decompositions first. Use the original communication transcripts, without charging for readout of final flags. For each $i$ let $`c_i(t)`$ count the bits sent by station $i$ in transcript $t$. Freeze the messages, and when bounding $`P_j`$ from above drop the final acceptance condition and **all** requirements at station $i$. This only enlarges the event. The other two stations now share just edge $i$. Their remaining incident input registers are independent local marginals. By the two-endpoint product comparison of section 3,
```math
 P_j\le m_i a_j b_j,
```
where $`a_j,b_j`$ are the two local probabilities of matching the prescribed outgoing messages and outputting label $j$ in that comparison. This comparison uses the normalized Schmidt weights on edge $i$ and leaves the other local marginal registers unchanged. Thus with $`A_t=\sum_j a_j`$ and $`B_t=\sum_j b_j`$, Cauchy–Schwarz gives
```math
 Qg_t\le m_i A_t B_t.
```
Now run a modified protocol. The two stations use the independent comparison inputs and their usual rules. Replace each outgoing bit from station $i$ by an independent fair coin. The probability of $t$ in this protocol is exactly $`2^{-c_i(t)} A_t B_t`$, by freezing the messages again. Hence
```math
 \sum_t 2^{-c_i(t)}Qg_t\le m_i .
```
This conclusion also holds after averaging the inequalities over pure decompositions and public seeds. In those averages include the seed in the transcript if the schedule varies. With weights $`z_t=g_t/(pF)`$, Jensen gives
```math
 h-\lambda=\log_2(QpF)\le u_i+\sum_t z_t c_i(t).
```
These weights are the same for every $i$. Multiply by $`d_i`$, sum and use $`\sum_i c_i(t)\le C`$ to prove the third length bound. A broadcast is charged once to its sender here.

### Attaining all three length regimes

Consider a required overlap $F$ and a permitted negative log success $`\lambda`$ at leading order, with $`C\ge b-2f-2\lambda`$. We allow additive $`O(\sqrt b+1)`$ slack in length and negative log success for fixed edge lengths, as in section 6. For dyadic $Q$, truncate $`\lambda`$ to $`\min(\lambda,h/2)`$, since beyond that point $Sh$ dominates the other length bounds. Use four independent ingredients, initially writing the sizes as real numbers.

* Prepare $`s=\min(C,h-2\lambda)`$ bits by the deterministic star on the two shortest edges.
* Prepare $`t=2\lambda`$ bits by the exact [three-station filter](filter.md), with no messages.
* Prepare $`u=2(h-2\lambda-s)`$ bits with overlap $2^{-u/2}$ and no messages, as described below.
* Supply $v=f-u/2$ further bits by a fixed product basis state, with overlap $2^{-v}$.

The message inequality guarantees $`v\ge0`$. The four sizes sum to $b$. The squared overlaps multiply to $F$ and only the filter incurs a success cost.

For the third ingredient take an even number $u$ of bits, put $m=2^{u/2}$ and start with three independent maximally entangled pairs of dimension $m$. For independent edge indices $x,y,z$ write the three output labels as
```math
 (x,y),\qquad (z-y,y),\qquad (x,z-x)
```
modulo $m$. These are local permutations. The labels all agree just when $z=x+y$, so $m^2$ terms of amplitude $m^{-3/2}$ contribute to the target overlap amplitude, each with target coefficient $1/m$. The squared overlap is $1/m$. See also [Zhou and collaborators on square-dimensional targets](https://www.nature.com/articles/s42005-025-02435-0).

Ignoring the sublinear filter overhead, the two cheapest edges each carry $`s+(t+u)/2=h-\lambda`$ bits. The third carries $`h-\lambda-s`$. Thus the length is $`2S(h-\lambda)-d_3s`$. For $s=C$ this attains the message-sensitive bound. Otherwise the length is $`(d_1+d_2)h-D\lambda`$, including $Sh$ at the truncated endpoint. To obtain integer sizes round $s,v$ down, round $u$ down to an even number, and put all remaining bits in the exact filter. This never decreases the overlap or increases the message count. At unit lengths and available $`U\ge3h/2`$, choosing the smallest $`\lambda`$ in the displayed budget bound therefore attains it at leading order.

For non-dyadic $Q$ with $`h\le\lfloor b\rfloor`$, use $`b'=\lfloor b\rfloor`$ bits with required overlap $2^{h-b'}$ and embed in the requested label set. This gives at least $F$ because the embedding multiplies the overlap by $2^{b'-b}$. The message inequality for $b'$ may require increasing $`\lambda`$ by at most half a bit, leaving leading rates unchanged. If $`h>\lfloor b\rfloor`$, use a perfect label on $`\lceil b\rceil`$ bits and project to $Q$ as in section 6. The star size can be taken as the integer part of $`\min(C,\max(0,h-2\lambda))`$, with all remaining bits handled by the filter. Since $`\lceil b\rceil-h<1`$ and $`h-2\lambda-C\le f<1`$, these roundings still have only bounded cost beyond the filter overhead.

For three separate edge budgets and per-sender limits, the [individual sender test](senders.md) gives a full set of inequalities for this model.

These are resource bounds for a designed network experiment. They depend on the independence of the initial pair sources and the chosen coherent target. No law of spacetime or of the detector dynamics is assumed or inferred.

Run **python3 -I -B metric/check_many.py** for [finite tests](check_many.py) and [output](many_results.txt). The interpolation and asymptotic claims rest on the proof.
