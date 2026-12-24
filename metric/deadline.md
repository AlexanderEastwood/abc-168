# How soon can every station have the coherent label?

Place seven stations in a line. Start with independent entangled pairs on consecutive links. A classical signal takes one unit of time per link. For the [eight directions](overlap.md), what is the largest chance that the frozen outputs form a perfect eight-label GHZ state, if an observer can select runs later?

| Time available | 0 | 1 | 2 | 3 |
| --- | ---: | ---: | ---: | ---: |
| Fewest edges covering all stations | 4 | 2 | 2 | 1 |
| Best chance | 1/512 | 1/8 | 1/8 | 1 |

Think of each link as holding two registers in a superposition of matching numbers. Stations can learn how far apart two numbers are while keeping their absolute values in superposition. A correction message lets more stations align with the same pair. If two pairs still have to serve separate parts of the line, their labels agree by chance one time in eight. The observer can check this later by combining the differences.

Before time three the best **unconditional** overlap is just $1/8$, achieved by everyone writing zero. At time three a single protocol achieves unit overlap and the minimum total pair and communication budgets from [the many-station bounds](many.md).

## 1. Model and result

Take a tree on $`n\ge 2`$ stationary sites with positive link delays, possibly different in the two directions. Write $d(u,v)$ for the sum of delays along the path from $u$ to $v$. Each edge supplies one arbitrary bipartite quantum state at time zero. These states are independent conditional on public classical randomness. Allow private ancillas, instantaneous local operations, perfect storage and finite adaptive protocols with unlimited classical bandwidth. All messages travel along the tree with the stated delays. There is no communication or joint processing of different sources before time zero. The private ancillas start uncorrelated and there is no additional shared quantum resource.

Every output is frozen at time $`T\ge 0`$. As in [the message model](messages.md), an observer may subsequently combine classical flags and select runs. The observer cannot change frozen outputs. Write $p$ for the probability of acceptance and $F$ for the overlap of the normalized accepted state with the projector onto
```math
 |G_{n,Q}\rangle=Q^{-1/2}\sum_{j=0}^{Q-1}|j\rangle^{\otimes n},\qquad Q\ge 2.
```
Here $Q$ is an integer. An edge covers a station if a message from at least one endpoint could reach it by the deadline. Define
```math
 S_v=\{e:\min_{u\in e}d(u,v)\le T\},\qquad
 k=\min\{|H|: H\cap S_v\ne\varnothing\text{ for every }v\}.
```
Then
```math
 \boxed{\max_{F=1}p=Q^{1-k}},\qquad
 \boxed{p(QF)^{k-1}\le 1\quad(k\ge 2)} .
```
The first maximum uses one maximally entangled pair of local dimension $Q$ per edge. The upper bounds allow arbitrary finite pair sizes. For every integer $`1\le r\le Q`$, choosing dimension $r$ on each edge attains the second bound at $F=r/Q$. For $`k\ge 2`$, the exact maximum of $QpF$ at fixed success probability $p$ is the polygonal line through
```math
 (0,0),\qquad (r^{1-k},r^{2-k})\quad (r=Q,Q-1,\ldots,1).
```
The source choice may depend on the public seed. This matters for attaining points between vertices.

The first time for deterministic exact preparation is therefore
```math
 T_* = \min_e\max_v\min_{u\in e}d(u,v).
```
For unit delays this is the hyperedge radius in [Xu, de Vicente, Sun and Yu, Eq. (4)](https://arxiv.org/pdf/2311.13945#page=4). Their Observation 4 proves tightness on trees for pure targets with an entangled diameter pair. For $`n\ge3`$ the GHZ two-site marginals are separable. Here we use independence in disjoint causal pasts to bound even preparation with subsequent selection. We make no priority claim.

## 2. Count disjoint pasts

We use the [packing and transversal equality for subtrees, Lemma 2.1](https://arxiv.org/pdf/2611.24477#page=3), with the extra condition that covering points represent sources. The minimum cover size $k$ equals the maximum number of stations whose sets $`S_v`$ are pairwise disjoint. To see this, subdivide each tree edge by inserting a midpoint. For each $v$ take the stations $u$ with $`d(u,v)\le T`$ and all their adjacent midpoints, including the connecting half edges. This forms a subtree since every intermediate station on a qualifying path also qualifies. Its midpoints are precisely $`S_v`$.

Root the subdivided tree anywhere. Among remaining subtrees select one whose node nearest the root is deepest. Denote that node by $a$. Every remaining subtree meeting the selected one contains $a$. Indeed both nearest nodes lie on the root path to a common node, and the other nearest node lies at or above $a$. Delete all subtrees containing $a$ and repeat. Each step picks a subtree disjoint from all later picks and a point hitting everything deleted. If that point is a station, any adjacent midpoint still hits all the deleted subtrees. Thus we have as many covering edges as disjoint pasts. Each cover needs at least one edge for each disjoint past, proving equality.

## 3. What selection can buy

Fix the public seed. Ignore the observer's flags. For the $k$ disjoint pasts the joint distribution of label measurements factors. Indeed, follow the causal inputs of the output registers backwards through the circuit. A local operation at site $u$ can contribute to the output at $v$ only if $`d(u,v)\le T`$. Each possible input pair then belongs to $`S_v`$. Disjoint sets exclude both shared sites and shared pairs. Operations outside the combined past disappear when their outcomes are summed, by trace preservation. The remaining circuit acts separately on independent inputs. This argument uses the unconditional circuit before any selection.

For the fixed seed let $`p_s`$ denote success, $`g_s`$ the unnormalized accepted overlap and $`P_j`$ the joint probability of acceptance and all outputs reading $j$. Write $`a_{ij}`$ for the unconditional probability that selected station $i$ reads $j$. Independence and Hölder give
```math
 P_j\le\prod_{i=1}^k a_{ij},\qquad
 \sum_j P_j^{1/k}\le\prod_i\left(\sum_j a_{ij}\right)^{1/k}\le1.
```
For $`k\ge2`$, positivity bounds each common-label off-diagonal entry by the geometric mean of its diagonal entries. Applying Hölder again gives
```math
 Qg_s\le\left(\sum_j\sqrt{P_j}\right)^2
 \le\left(\sum_j P_j^{1/k}\right)^{k/(k-1)}
       \left(\sum_j P_j\right)^{(k-2)/(k-1)}
 \le p_s^{(k-2)/(k-1)} .
```
At $k=2$ simply use $`Qg_s\le 1`$. Average over the seed using concavity and $`\mathbb E g_s=pF`$ to obtain the claimed inequality. For $k=1$ the upper bound for perfect preparation is just $`p\le1`$.

## 4. A protocol attaining the bound

Choose a minimum set $H$ of covering edges. Each initial pair is the equal superposition of equal labels $`x_e`$ modulo $r$. At each station keep one incident label register as reference. Subtract it reversibly from every other incident register and measure only the differences. These records determine every difference $`x_e-x_f`$ by summing along the tree. Each possible record leaves exactly $r$ equally weighted assignments, differing by a common shift, with the same phase.

Assign station $v$ to any covering edge $e$ in $`H\cap S_v`$. To shift its reference register to $`x_e`$ it only needs differences along the path from the nearer endpoint to $v$, including differences at both ends. Forward all local difference records along the tree starting at time zero. Each needed record arrives by $T$. The station now makes the shift locally. No one measures an absolute label.

After freezing, accept exactly when all edges in $H$ have equal labels, as determined solely from the difference records. The fraction of assignments satisfying these $k-1$ independent equalities is $r^{1-k}$. Every accepted record gives the same coherent state $`|G_{n,r}\rangle`$ embedded in the first $r$ labels, with overlap $r/Q$. In particular $r=Q$ gives the perfect accepted state.

For $k=1$ forwarding every record is unnecessary. Start from the covering edge and work outwards. Each endpoint knows the local difference between the starting label and each outgoing edge. Send that difference to the next station, which adds its own differences and forwards the cumulative corrections. Each other edge carries exactly one residue and the last correction arrives by $`T_*`$ when using an optimal starting edge. For integer $b$ with $Q=2^b$, this uses $(n-2)b$ communicated bits and $(n-1)b$ bits of pair capacity, simultaneously attaining the [deterministic lower bounds](many.md) for $`n\ge3`$.

## 5. The exact finite tradeoff

Public randomness can choose between two adjacent protocols in Section 4. Both $p$ and $QpF$ average linearly. Randomly discarding runs also realizes the line from the origin. For $k=2$, the bounds $`QpF\le 1`$ and $`F\le1`$ already match this polygon. For $`k\ge3`$, the positive vertices lie on the strictly concave power curve $`p^{(k-2)/(k-1)}`$. To prove that no protocol beats the chords, we establish the following inequality for every slope $`a\ge0`$.
```math
 QpF-ap\le\max\left\{0,\max_{1\le r\le Q}(r^{2-k}-ar^{1-k})\right\}.
```
Taking $a$ equal to each successive chord slope then gives the desired upper bound.

Fix the seed and set $`y_j=P_j^{1/k}`$, $u=k/2>1$. By Section 3, $`\sum_j y_j\le1`$ and
```math
 Qg_s-ap_s\le L(y)=\left(\sum_j y_j^u\right)^2-a\sum_j y_j^{2u}.
```
Only a strictly positive maximum needs consideration. By homogeneity it uses $`\sum_j y_j=1`$. We show all its positive entries are equal.

Write $`S=\sum_j y_j^u`$. At an interior maximum on the face of positive entries, every positive entry $z$ has the same value of
```math
 h(z)=z^{u-1}(S-az^u),
```
since $2u h(z)$ is the partial derivative of $L$. For fixed $S$ this function increases and then decreases when $a>0$ and is increasing when $a=0$. Thus there are at most two distinct positive entries. If there are two, the smaller has $`h'(z)>0`$. Two copies of that smaller value would allow opposite perturbations leaving $S$ stationary to first order and giving second derivative $`4u h'(z)>0`$ for $L$, impossible at a maximum.

The remaining case has $m$ equal larger entries and one smaller, proportional to $`(1,\ldots,1,t)`$ with $`0\lt t<1`$. Along that line of ratios the objective is
```math
 \frac{(m+t^u)^2-a(m+t^{2u})}{(m+t)^{2u}}.
```
Its derivative has the sign of $a-A(t)$ where
```math
 A(t)=(m+t^u)\frac{1-t^{u-1}}{1-t^{2u-1}}
 =1-\frac{1}{\sum_{i=0}^{k-2} t^{i-(k-2)/2}}
   +(m-1)\frac{1-t^{u-1}}{1-t^{2u-1}}.
```
This decreases strictly. To see why, pair the opposite exponents in the denominator of the reciprocal term. Each such pair decreases, so subtracting the reciprocal gives a decreasing function. The final ratio decreases since it is $`(u-1)/(2u-1)`$ times the average of $`x^{-u}`$ on $[t,1]$ weighted by $`x^{2u-2}`$. Thus any interior stationary point is a minimum. This excludes the two-value case.

With $r$ equal positive entries, $L=r^{2-k}-ar^{1-k}$. Averaging the resulting bound over the seed proves the claim. For example, with $k=3$, $Q=3$ and $p=1/2$ the exact maximum $F$ is $4/9$, strictly below $`\sqrt{2}/3`$ from the smooth bound.

## 6. Paying for messages on a line

On a unit-delay path each covering edge reaches at most $`L=2\lfloor T\rfloor+2`$ consecutive stations. Partitioning the path into blocks of that length and using a central edge in each block attains the resulting ceiling bound. A singleton at the end uses its incident edge. Hence
```math
 k(T)=\left\lceil\frac{n}{2\lfloor T\rfloor+2}\right\rceil,\qquad
 T_*=\left\lfloor\frac{n-1}{2}\right\rfloor .
```
Take $`n\ge3`$, $Q=2^b$ for a positive integer $b$, $k=k(T)$ and $`\alpha=\lceil n/2\rceil`$. Impose the [binary transcript budget](messages.md) as well as the deadline, with at most $C$ bits on every run and no free signaling by routing, timing or silence. For **perfect accepted outputs**, the least number of bits to attain the deadline's best probability is
```math
 C_{\min}=b\max(0,n-2k).
```
For the seven stations and eight labels in the opening table the four costs are $0,9,9,15$ bits.

More generally, writing $`\lambda=-\log_2 p`$, we have
```math
 \lambda\ge\max\left\{(k-1)b,\ (\alpha-1)b-C,\ \frac{(n-2)b-C}{2}\right\}.
```
The first term is Section 1. For the second, fix the seed and a transcript. Freeze every incoming message to its prescribed value and flag inconsistent outgoing messages locally. This is a silent protocol. Its subnormalized accepted output, after requiring all checks to pass, is exactly the original contribution from that transcript. Every nonzero such contribution is proportional to the pure target since the total accepted output is pure. This holds almost surely for random seeds. The silent path has $`k(0)=\alpha`$, so each contribution has probability at most $`Q^{1-\alpha}`$. Summing over at most $2^C$ transcripts proves the second term. The last is the [many-station transcript inequality](many.md#2-counting-classical-transcripts) at $F=1$.

For each integer $`k\le j\le\lfloor n/2\rfloor`$, partition the line into $j$ consecutive blocks of lengths between $2$ and $L$. This is possible since $`2j\le n\le jL`$. Use a central edge in each block. Within each block propagate corrections from its center as in Section 4. Also measure differences involving the edges between blocks, so the observer can still compare all central labels. Each block finishes on time. The cost is $(n-2j)b$ bits and success is $Q^{1-j}$. For $`j=\alpha`$ the silent protocol always works. This proves the minimum cost formula.

The same constructions applied independently to the $b$ binary digits meet the three-term bound to within half a bit of $`\lambda`$. Indeed, for one digit the attainable points
```math
 (C,\lambda)=\big(\max(0,n-2j),\ j-1\big),\qquad j=\alpha,\alpha-1,\ldots,k
```
are the successive corners or intermediate points of that bound. Use two adjacent choices on complementary sets of digits. Their costs differ by two bits, except for the initial one-bit step when $n$ is odd. For integral budgets, rounding down to the affordable number of higher-cost digits loses at most one bit of communication on a slope of $-1/2$ and nothing on a slope of $-1$. If $`k=\alpha`$ only the silent point is needed. Local concatenation produces the desired state when all digits pass.

## 7. What geometry enters?

Compare the line with a star on seven stations with the same unit delays and pair sizes. For the star $k$ drops from six to one at time one. The deterministic resource totals agree for both layouts.

The path can describe equally spaced stations at rest in flat spacetime with light-speed messages and prepositioned pairs. Tree delays in general prescribe allowed channels. Free-space shortcuts, earlier entanglement processing or a requirement to know success locally by the deadline change the problem. The result constrains preparation **given** causal delays. It supplies no dynamics for the metric and selects neither seven stations nor eight labels.

For networks with cycles the [common source test](cones.md) still gives the first possible time of certainty. The best probabilities at earlier times can be harder to pin down.

Run `python3 -I -B metric/check_deadline.py` for the [finite checks](check_deadline.py) and compare the [recorded output](deadline_results.txt).
