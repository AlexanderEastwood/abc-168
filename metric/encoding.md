# When the label comes from an unknown input

On a seven-station line, a prearranged eight-way superposition can be ready everywhere in three ticks. If a detector at the **left endpoint** receives a new unknown input, perfect encoding with certainty takes **six**. Even with unlimited classical bandwidth and arbitrarily large entangled pairs, at tick three the best chance of getting the exact channel by selecting runs later is one in eight.

| Ticks available | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Best exact chance, [known state](deadline.md) | 1/512 | 1/8 | 1/8 | 1 | 1 | 1 | 1 |
| Best exact chance, unknown input | 1/512 | 1/64 | 1/8 | 1/8 | 1/8 | 1/8 | 1 |
| Best unconditional worst-case overlap, unknown input | 1/64 | 1/64 | 1/8 | 1/8 | 1/8 | 1/8 | 1 |

**What could a detector miss?** At tick one, keeping one run in eight lets every station report the right basis label on every kept trial. At that acceptance rate, every trace of interference between different labels must disappear. At tick two the same rate permits full joint interference. [Section 4](#4-what-survives-if-every-basis-record-must-be-right) gives the visibility curve and the cost of allowing readout errors.

## 1. The experiment

Take $`n,Q\ge2`$. At time zero station $o$ receives an arbitrary $Q$-level input, possibly entangled with an inaccessible reference. The desired isometry to the $n$ stations, including $o$, is

```math
 V|j\rangle=|j\rangle^{\otimes n},\qquad
 V\sum_j c_j|j\rangle=\sum_j c_j |j\rangle^{\otimes n}.
```

This generalizes [Harrow's coherent bit](https://arxiv.org/pdf/quant-ph/0307091#page=1). Each individual output has the basis probabilities. The relative phases live in the joint state. This operation does not clone an arbitrary quantum state. Choosing $Q=8$ illustrates one [phase record](overlap.md). Requiring coherent transmission is an added physical task.

Use the [timed protocol assumptions](cones.md#1-the-deadline-on-any-connected-graph). Independent quantum pairs on the links of a connected graph may depend on public randomness. Positive classical delays may differ by direction. All resources and randomness are initially independent of the input and its reference. The observer can select runs after outputs freeze at deadline $T$, without acting on them. The channel tested consists of the output registers alone, with all other records and the random seed averaged out. The acceptance probability $p>0$ must be the same for every input after this averaging. Requiring the same guarantee conditioned on every seed separately would be a stronger task. The accepted operation divided by $p$ is then a channel $`\mathcal N`$.

The **Choi overlap** $F$ tests $`\mathcal N`$ on half of the normalized maximally entangled pair $`|\Phi_Q\rangle=Q^{-1/2}\sum_j |j\rangle_R|j\rangle_o`$. It is the expectation of the projector onto $`(I_R\otimes V)|\Phi_Q\rangle`$, the uniform coherent state on $n+1$ sites. This test determines exactness because its output's $(i,j)$ reference block is $`\mathcal N(|i\rangle\langle j|)/Q`$. See [Watrous, Eq. 2.66](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf#page=86).

The **worst-case overlap** $`F_{\min}`$ minimizes the analogous projector expectation over all pure inputs with any reference. The channel error $`\delta=\tfrac12\|\mathcal N-V(\cdot)V^*\|_\diamond`$ allows discrimination with an entangled input.

## 2. Exact answer on trees

Let $d$ be shortest directed travel time. Call a station remote if $d(o,v)>T$. For each remote $v$ let $`S_v`$ consist of the ordinary edges with at least one endpoint able to reach $v$ by $T$. Let $m$ be the fewest ordinary edges meeting every such $`S_v`$, with $m=0$ for no remote stations. Thus the input itself accounts for the first region, and $m$ more sources are needed.

On a tree the best exact probability is

```math
 \boxed{\max_{F=1}p=Q^{-m}.}
```

More generally write $G(p)$ for the greatest possible $pF$. The full tradeoff is as follows.

* For $m=0$, $G(p)=p$.
* For $m=1$, $`G(p)=\min(p,1/Q)`$.
* For $`m\ge2`$, join these points in the indicated order by straight segments. The final segment is horizontal.

```math
 (p,G(p))=(0,0),\qquad
 \left(\frac{r^{1-m}}{Q},\frac{r^{2-m}}{Q^2}\right)
 \quad (r=Q,Q-1,\ldots,1),\qquad
 (1,1/Q^2).
```

At any fixed $p>0$ one protocol attains the following three optima simultaneously.

```math
 \boxed{\max F=\max F_{\min}=G(p)/p,\qquad
 \min\delta=1-G(p)/p.}
```

### Why the fixed input changes the bound

On a tree, [subtree packing](deadline.md#2-count-disjoint-pasts) applied to just the remote stations gives $m$ of them with disjoint source sets. Fix the public seed and use the Choi input. Before selection the labels of these stations and of $R$ are independent. Indeed the remote pasts are disjoint and exclude the injection site at time zero. The reference has a fixed uniform marginal even at a fixed seed.

Let $`P_j`$ be the probability of acceptance with all stations and the reference reading $j$. Write $`p_s`$ for acceptance and $`g_s`$ for the unnormalized overlap at this seed. Define $`a_{ij}`$ as the unconditional probability of label $j$ at packed station $i$. With $`m\ge1`$,

```math
 QP_j\le\prod_{i=1}^m a_{ij},\qquad
 \sum_j (QP_j)^{1/m}\le1,\qquad
 Q^2g_s\le\left(\sum_j\sqrt{QP_j}\right)^2 .
```

These follow by dropping the acceptance requirement and other tests on the diagonal, applying Hölder and bounding off-diagonal entries by positivity. In particular acceptance on each seed separately need not be input-independent. For $m=1$ Cauchy–Schwarz gives $`g_s\le1/Q`$. For $`m\ge2`$ the [chord inequality](deadline.md#5-the-exact-finite-tradeoff) with exponent $m$, diagonal entries $`QP_j`$ and $`\sum_j QP_j\le Qp_s`$ gives, for any $`a\ge0`$,

```math
 Q^2g_s-aQp_s\le
 \max\left(0,\max_{1\le r\le Q}(r^{2-m}-a r^{1-m})\right).
```

The inequality uses only the displayed sums, so $`Qp_s`$ may exceed one. For $m=2$ use $`Q^2g_s\le1`$ and $`g_s\le p_s`$ directly. Average over seeds and use all the chord slopes and slope zero. This gives the stated upper boundary.

### Constructing the channel

For $`1\le r\le Q`$ use a public uniformly random $r$-element subset $A$ of the basis and let $`P_A`$ be its projector. The origin tests membership coherently, measuring only the yes/no answer. Reject on no, running a dummy continuation if needed. On yes, use the known enumeration of $A$ to work modulo $r$. Each link carries an independent equal superposition of matching $r$-level labels.

Use the [difference measurements](deadline.md#4-a-protocol-attaining-the-bound), with the input register as an extra local label at $o$. Keep it as that station's reference. All measured differences together determine the relative labels of every pair and the input. For a given string of consistent differences and a fixed input basis value there is exactly one assignment of the edge labels. Its amplitude is $`r^{-|E|/2}`$, where $E$ is the ordinary edge set. Thus no difference reveals the absolute input within $A$, and relative phases survive.

Each nonremote station shifts its register to match the input using differences along a shortest path from $o$. A remote station shifts to a chosen covering pair along a shortest path from its nearer endpoint. Forward the required differences starting at time zero. The messages arrive by $T$. The local inverse enumeration restores the original basis labels.

After freezing, accept if the input passed the membership test and all $m$ covering pair labels matched the input, a condition on the pooled differences. Those $m$ equalities each fix one independent label. The accepted map for this subset is exactly

```math
 \rho\longmapsto r^{-m} V P_A\rho P_A V^*.
```

This identity on basis matrix units applies also with an untouched external reference. Averaging over $A$ gives input-independent $p=r^{1-m}/Q$ and $F=r/Q$. In particular $r=Q$ attains the exact probability.

### Worst inputs and channel error

For $r$ fixed, divide the averaged map by $p$. Before applying $V$, this preserves diagonal entries and multiplies all off-diagonal entries by $(r-1)/(Q-1)$, the probability of including a second specified label given inclusion of the first. Thus it is a mixture of the identity and full basis dephasing. Dephasing averages the $Q$ phase rotations $`|j\rangle\mapsto e^{2\pi i hj/Q}|j\rangle`$ for $`h=0,\ldots,Q-1`$. The resulting identity weight is exactly $r/Q$.

For $`m\ge2`$ the endpoint $p=1$ is reached by discarding the input and outputting the same uniformly random basis label everywhere. This is complete depolarization followed by $V$, realizable as the uniform mixture of the $Q^2$ phase rotations and cyclic shifts taken in combination. The identity weight and Choi overlap both equal $1/Q^2$. For $m=1$ use the $r=Q$ protocol and accept all runs. Its exact branch has weight $1/Q$ and the upper bound prevents any further overlap. For $m=0$ use the exact protocol directly. Public random mixing and independent thinning interpolate the boundary since $p$ and $pF$ are linear before normalization.

In each case the normalized channel contains the ideal isometry with weight $F$ in a convex decomposition. Hence every input has overlap at least $F$, and the diamond error is at most $1-F$ since channels have diamond norm one by [Watrous, Proposition 3.44](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf#page=179). Conversely the maximally entangled input gives $`F_{\min}\le F`$, and testing its ideal output projector gives $`\delta\ge1-F`$ for every channel. This proves the simultaneous optima.

## 3. Two sharp thresholds on graphs with cycles

The construction works on every connected graph. All the measured differences are consistent around cycles. The upper proof works with the number of disjoint remote pasts, which can be smaller than the covering number.

**Certainty.** The first time for exact encoding on every run is
```math
 T_o=\max_v d(o,v).
```
A single remote station implies $`pF\le1/Q`$ by the one-station argument. When all are reachable the origin can extend the label along a directed shortest-path tree.

If only a nonempty subset $B$ needs outputs, the certainty threshold becomes $`\max_{v\in B}d(o,v)`$. Prune all unnecessary branches of a shortest-path tree. When a relay with corrected label $x$ sends corrections to its children, each child will recover $x$ after its message arrives. If the relay should retain no output, it also measures its own copy in the Fourier basis $`Q^{-1/2}\sum_x e^{2\pi i h x/Q}|x\rangle`$. Include the outcome $h$ in the same packet to one child. That child multiplies its corrected $`|x\rangle`$ by $`e^{2\pi i h x/Q}`$ to cancel the measurement phase. The branch amplitude is constant in $x$, so coherence survives and no extra time is required. This also works at the origin if it has no output. A single destination therefore tests the directed travel time itself, provided the clocks and processing assumptions are fixed. This extension concerns the deadline with unlimited bandwidth. The other formulas here require outputs at all sites.

[Triangular returns](optical.md) can remove synchronization offsets when comparing such delays.

**One extra source.** With at least one remote station, the ceiling $pF=1/Q$ is attainable exactly when a single ordinary edge can reach every remote station. Sufficiency uses $m=1$. For necessity suppose no such edge exists, and let $l$ be the number of remote stations. The [missing-input estimate](cones.md#a-complementary-bound-when-every-source-misses-someone) bounds their unconditional unanimity probability at label $j$ by $`x_j f(x_j)`$, with $`x_j`$ the mean marginal label probability across those $l$ sites and

```math
 f(x)=\frac{l-2+lx}{l+(l-2)x}.
```

Indeed no pair or private input reaches them all. These outputs jointly have a causal past excluding the origin's input, so they are independent of the reference at fixed seed before selection. Thus $`QP_j\le x_j f(x_j)`$. Cauchy–Schwarz and concavity give
```math
 Q^2g_s\le \sum_j f(x_j)\le Q f(1/Q),
 \qquad pF\le f(1/Q)/Q<1/Q.
```
This leaves the exact intermediate tradeoff open on graphs with a gap between packing and covering.

## 4. What survives if every basis record must be right?

Call a protocol **basis-perfect** when every basis input $j$ produces the unanimous record $j$ on accepted runs. This is weaker than transmitting arbitrary superpositions.

Suppose at least one station is remote. On **any** such graph, the best basis-perfect probability is $1/Q$. Before selection a remote station's label law is independent of the input. To permit acceptance at probability $p$ for each $j$, that law must put at least $p$ on each of the $Q$ labels. Equality is easy. Use a public uniform guess, have everyone write it down and have the origin check whether the input lies in that one-dimensional subspace. The observer chooses the matches later. This preserves basis records with complete dephasing.

### Exact interference curve on trees

Basis perfection forces every Kraus operator of the normalized accepted channel to map $`|j\rangle`$ into the line spanned by $`|j\rangle^{\otimes n}`$, because its output on that input is pure. Thus, writing $`|\bar j\rangle=V|j\rangle`$,

```math
 \mathcal N(|i\rangle\langle j|)=c_{ij}|\bar i\rangle\langle\bar j|,\qquad c_{ii}=1 .
```

Prepare an equal superposition of labels $i,j$ and project the outputs jointly onto $`(|\bar i\rangle+e^{i\theta}|\bar j\rangle)/\sqrt2`$. Scanning $`\theta`$ gives a fringe with visibility $`|c_{ij}|`$. Tracing out even one site removes the off-diagonal term. On trees with $`m\ge1`$ and $`0\lt p\le1/Q`$, the best **minimum joint visibility** across all label pairs is

```math
 \boxed{\max \min_{i\ne j}|c_{ij}|=\frac{QG(p)/p-1}{Q-1}.}
```

Indeed the positivity bound of section 2 already takes absolute values of the unnormalized Choi entries on common labels. By the triangle inequality it therefore bounds $`p\sum_{ij}|c_{ij}|/Q^2`$ by $G(p)$ even if phases vary across seeds. Subtract the $Q$ diagonal terms and bound the minimum by the off-diagonal average. The subset protocols and their mixtures up to $p=1/Q$ preserve the basis exactly and have equal nonnegative off-diagonal coefficients. They attain the bound. When $m=1$, thinning the perfect protocol suffices.

On the seven-site line at tick one, the classical ceiling of $1/8$ forces **zero** visibility. Accepting only $1/32$ of runs allows visibility $3/7$ using subsets of four. At $1/64$ one can retain the entire superposition. At tick two, the full $1/8$ becomes compatible with unit visibility. The difference comes from causal access to the pair sources.

### If some basis errors are allowed

Keep $`m\ge1`$ on a tree. Now require only that each basis input be read correctly at every station together with conditional probability at least $`1-\epsilon`$, where $`0\le\epsilon\le1`$. For the general channel define
```math
 c_{ij}=\langle\bar i|\mathcal N(|i\rangle\langle j|)|\bar j\rangle .
```
This measures transfer of the input coherence. Give the input superposition a phase $`\alpha`$ on $j$ and scan the output analyzer phase $`\theta`$ as above. The coefficient of $`e^{i(\theta-\alpha)}`$ in the probability is $`c_{ij}/4`$. The two phase scans distinguish transferred interference from fringes produced independently of the input.

For $`p(1-\epsilon)\le1/Q`$ the sharp answer is
```math
 \boxed{\max\min_{i\ne j}|c_{ij}|=
 \max_{p(1-\epsilon)\le z\le\min(p,1/Q)}
 \frac{Q G(z)-z}{p(Q-1)}.}
```
The interval condition is necessary by the remote marginal argument. For the converse set $`z=p\sum_i c_{ii}/Q`$. This is the total probability of the common-label diagonals in the accepted Choi test, so $`z\le1/Q`$. In the proof of section 2 replace $`p_s`$ by $`\sum_jP_j`$ and take absolute values of the corresponding common-label matrix entries before summing. All bounds still hold, including the trivial upper bound by the diagonal sum from Cauchy–Schwarz. Thus $`p\sum_{ij}|c_{ij}|/Q^2\le G(z)`$. Subtracting the diagonal contributions gives the formula's upper bound.

For attainment take a maximizing $z$. If $`p\le Q^{-m}`$ use the exact protocol. Otherwise we can take $`z\ge Q^{-m}`$ since $QG(z)-z$ increases up to that point. Use the basis-perfect subset protocols for success $z$, mixing without thinning. Every rejected branch has zero probability of unanimous correct readout on any basis input. Indeed on membership failure the origin can write a label in $A$, and if any covering label disagrees with the input some assigned output is wrong. Each covering edge has an assigned site since the cover is minimum. Positivity then forces every rejected contribution to the displayed $`c_{ij}`$ to vanish. Randomly admitting a fraction $(p-z)/(1-z)$ of rejections raises acceptance to $p$, preserves input independence and gives each basis input correctness $z/p$. The earlier equal positive or zero off-diagonals scale by $z/p$, attaining the bound.

For the seven-site example at tick one, take $p=1/8$ and allow one basis error in ten. Each pair's transferred coherence can simultaneously reach $1/70$, and no protocol guarantees more. This follows from the flat part of $G$ there.

### At the classical ceiling, an all-or-nothing test on any graph

When one edge covers all remote stations, $p=1/Q$ is possible with unit visibility. If no edge covers them all, **every** basis-perfect protocol at that same acceptance rate has zero visibility for every pair. This also follows from a quantitative bound.

At a fixed seed write $`u_j`$ for the preselection probability that every remote station reads $j$. This law is independent of the input. Write $`x_j`$ for the mean marginal as above, and $`M_j`$ for the fraction of remote outputs reading $j$. Let $`\rho`$ be the largest fraction of remote stations any edge can reach. With $`\rho<1`$, the [causal variance estimate](cones.md#2-a-variance-bound-from-causal-reach) gives

```math
 \sum_j u_j\le \sum_j\mathbb E M_j^2
 \le \rho+(1-\rho)\sum_j x_j^2 .
```

Write $`\mathbb E_s`$ for the average over seeds. Basis perfection implies $`\mathbb E_s u_j\ge p`$ for each $j$. At the fixed seed $`QP_j\le u_j`$ for the Choi diagonals, so positivity and averaging give $`p|c_{ij}|\le\mathbb E_s\sqrt{u_i u_j}`$. Since $`u_j\le x_j`$, Cauchy–Schwarz across seeds and ordered pairs yields

```math
 \frac{1}{Q(Q-1)}\sum_{i\ne j}|c_{ij}|
 \le \frac1p\sqrt{\frac{1-Qp}{Q(Q-1)(1-\rho)}} .
```

Indeed $`\sum_{i\ne j}x_i x_j=1-\sum_jx_j^2`$. For imperfect records the same calculation bounds the average transferred coherence by replacing $1-Qp$ with $1-Qz$. At $p=1/Q$ with perfect records this upper bound vanishes. The bound away from the ceiling need not be sharp. Selection compares records only after the deadline. It cannot be used to signal early.

For example, connect the origin by one two-tick link to a five-station ring whose own links each cost one tick. At tick one all five are remote. Each pair of remote pasts overlaps but every source misses somebody. At $p=1/Q$ exact basis records force complete dephasing. This conclusion would be missed by checking only for two disjoint remote pasts.

## 5. Who pays for certainty?

Remove the deadline. Take $Q=2^b$ with positive integer $b$ and integer log pair capacities as in the [group price theorem](treebudget.md). For a fixed group $D$, let $`C_D^{\rm state}`$ be its minimum communication for certain known-state preparation. For two sites this is zero if a pair of sufficient size is available. Then the least expected or worst-case cost of exact encoding is
```math
 \boxed{C_D^{\rm channel}=C_D^{\rm state}+b\,1_{\{o\in D\}}.}
```

For the lower bound apply the group theorem to the Choi test by adding the reference as a leaf with a $b$-bit pair to $o$. Allowing this leaf to participate can only help. Every spanning tree uses one copy of the added edge, increasing the charged degree only at the origin if it is charged. Removing the leaf recovers exactly the original tree choices. In particular both tasks have the same feasibility test. For the upper bound orient each minimizing tree outwards from $o$. On each tree one input bit is extended coherently, one correction bit per child. The reference does nothing. This construction handles input entanglement across bits by linearity. Counting everyone gives $(n-1)b$ bits, one more $b$-bit correction than for state preparation.

## 6. Exact probability and communication on a line

For the origin at an endpoint of an $n$-site unit-delay path let $`s=1+\lfloor T\rfloor`$. The input reaches the first $s$ sites or the whole path, and a covering pair reaches at most $2s$ consecutive sites. Partitioning the remaining sites into such intervals and choosing central edges, with an incident edge for a singleton, gives
```math
 m=\left\lceil\frac{(n-s)_+}{2s}\right\rceil .
```

With $Q=2^b$ for positive integer $b$, the minimum number of classical bits to attain the best exact success $Q^{-m}$ is
```math
 C_{\min}=b\max(0,n-1-2m).
```
Indeed the [transcript bound](many.md#2-counting-classical-transcripts) for the $n+1$-station Choi test gives $`p^2 Q^{n-1}\le2^C`$. Use the binary communication model without free timing, routing or silence signals. If $`n\ge1+2m`$, partition the line into one initial interval of size from $1$ to $s$ and $m$ others of sizes from $2$ to $2s$. The minimum and maximum possible totals bracket $n$, so such a choice exists. Inside the initial interval propagate corrections from $o$, and in the others propagate them outwards from central pairs. Keep the boundary differences for later selection. The cost is exactly one residue for each site except the origin and both endpoints of every selected central pair. If $`n<1+2m`$, then $`m=\lceil(n-1)/2\rceil`$, and the silent protocol already attains the optimum.

These costs concern a prescribed channel and assumed signal delays. They distinguish transporting a new input from preparing correlations in advance. They do not infer a law of gravity, a universal signal speed or a requirement that nature encode this particular label.

Run **python3 -I -B metric/check_encoding.py** for [finite checks](check_encoding.py) and [output](encoding_results.txt).
