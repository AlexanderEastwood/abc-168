# Fixed quantum pairs, communication limits and the exact overlap exponent

A link with a two-level system at each end can contain anything from a product state to a full Bell pair. **The achievable rate of a shared quantum label depends on the actual state and on who can communicate.** This note finds the asymptotic rate with both constraints. It also gives the exact exponential decay of the best overlap beyond that rate.

For example, on a line of seven sites suppose each link supplies one Bell pair per round and every interior station can send at most $`\lfloor N/2\rfloor`$ bits on any run of $`N`$ rounds. Target one shared coherent bit per round. After $`N`$ rounds the best overlap is exactly $`2^{-\lceil N/2\rceil}`$. Extra entanglement on every link cannot improve it. The middle stations' messages limit the rate.

## 1. Resources and claim

Use the [independent-pair model](many.md#1-what-is-counted) without a deadline, with a fixed connected graph on $`n\ge 3`$ sites. A missing link can equivalently be a product state. Each round supplies the same independent pure state on each edge $`e`$, with positive squared Schmidt coefficients $`s_e=(s_{ej})_j`$ on its finite support. Over $`N`$ rounds the source is the tensor product of all those states. Allow joint processing across rounds, local quantum operations, public randomness and interactive classical messages. Site $`i`$ can send at most $`\lfloor N c_i\rfloor`$ bits on **every** run, with $`c_i\ge0`$. No timing, routing or silence signals are free.

For $`R\ge0`$ take $`b=\lfloor NR\rfloor`$ bits of uniform coherent label, the $`n`$-station GHZ state on $`Q=2^b`$ levels. Let $`G_N`$ be the supremum of its projector expectation in the output. This equals the supremum of $`pF`$, acceptance probability times conditional projector expectation, because accepting all runs always weakly increases this product. In particular it bounds the probability of an exact selected state. It need not give the optimal exponent of that probability alone.

Write $`H`$ for Shannon entropy in bits and $`D`$ for relative entropy in bits. For edge capacities $`u`$ define the fractional spanning tree optimum
```math
 \tau(u,c)=\max_{x_T\ge0}\left\{\sum_T x_T:
 \sum_{T\ni e}x_T\le u_e,\quad
 \sum_T(\deg_T(i)-1)x_T\le c_i\right\}.
```

**The rate threshold for vanishing error is $`\tau((H(s_e))_e,c)`$.** Below it one can achieve overlap tending to one exponentially quickly. Above it the overlap vanishes exponentially. This is a supremum of rates. At equality we assert only a zero decay exponent.

For $`n\ge4`$ set $`h_R(u,c)=\min(R,\tau(u,c))`$. For $`n=3`$ number each edge by the site opposite it, giving absent pairs capacity zero. Set
```math
 h_R(u,c)=\min\left\{
 R,\frac{R+\sum_i c_i}{2},\frac{\sum_i u_i}{2},
 \min_{i\ne j}(u_i+u_j),\min_i(u_i+c_i)
 \right\}.
```
The exact overlap exponent, including the exceptional three-site case, is
```math
 \boxed{\lim_{N\to\infty}-\frac{1}{N}\log_2 G_N
 =\min_{(q_e)}\left\{\sum_e D(q_e\Vert s_e)
 +R-h_R((H(q_e))_e,c)\right\}.}
```
Each $`q_e`$ is any probability distribution on the corresponding Schmidt support. The two terms pay for atypical input spectra and for target bits left unmatched by those spectra.

### Prior work and scope

The entropy-weighted threshold with unrestricted classical communication is known. See [Shekhar and Elkouss, Theorems 6.3 and 8.3](https://arxiv.org/pdf/2611.37558#page=23), [Ishihara, Roga and Takeoka](https://arxiv.org/abs/2611.38674) and [Sun](https://arxiv.org/abs/2611.32886). See also [Pei's Bell triangle exponent](https://hexagonmath.org/pdf/2612.05160v1#page=3), [Bennett and collaborators on Schmidt projection](https://arxiv.org/pdf/quant-ph/9511030#page=5) and [Hayashi and collaborators on concentration exponents](https://arxiv.org/abs/quant-ph/0206097). Here we keep each sender's budget and use the [simultaneous resource bound](excess.md). We make no priority claim. These rates concern a chosen preparation task. They assign no intrinsic energy or communication law to the [arithmetic records](overlap.md).

## 2. Four or more sites have an effective label bound

First take arbitrary independent pair states under log dimension bounds $`U_e`$ with hard sender limits $`C_i`$. For $`n\ge4`$ we claim
```math
 \boxed{\log_2(Q pF)\le \tau(U,C).}
```
Take $`pF>0`$. The [price inequality](excess.md#3-a-strong-converse-for-hard-communication-caps) gives a starting point. For station and edge prices $`a_i,w_e\ge0`$ write
```math
 \ell_{ij}=a_i+a_j+w_{ij},\quad
 Z=\min_T\sum_{e\in T}\ell_e-\sum_i a_i
 =\min_T\left(\sum_{e\in T}w_e+\sum_i a_i(\deg_T(i)-1)\right).
```
Let $`B`$ be the largest edge length in a minimum tree. This is the first threshold at which the edges of length at most that threshold connect the graph. The price inequality remains valid for every $`L>B`$:
```math
 bZ+L\log_2 p+\max(Z,L)\log_2 F
 \le \sum_i a_i C_i+\sum_e w_e U_e.
```
Indeed the [hierarchy](laminar.md#1-prices-and-intervals) can stop after the last merger. All vertices have appeared by then. Longer edges have their endpoints in one block already, so the merger times still obey $`T_e\le\ell_e`$ and no comparison changes. The minimum-tree component count is already one. For zero station prices use a positive perturbation and continuity, keeping the strict slack $`L>B`$.

### Why we can take $`B\le Z`$

By linear programming duality $`\tau(U,C)`$ is the minimum right hand side over prices with $`Z\ge1`$. Choose an optimum with $`Z=1`$ by scaling. With edge prices fixed, reduce station prices within the box from zero to their present values, minimizing their sum subject to $`Z\ge1`$. This preserves optimality and $`Z=1`$. Every station whose price remains positive must be a nonleaf of at least one minimum tree. Otherwise all minimizing tree costs in the last expression for $`Z`$ are independent of this price. There are only finitely many trees and we could reduce it further.

Suppose $`B>Z`$. In any minimum tree an edge of length $`B`$ must have a leaf endpoint of positive price. Otherwise the expression for $`Z`$ includes at least both endpoint prices and that edge's own price. No such leaf has an incident edge shorter than $`B`$, since replacing its unique edge would lower the cost.

Take one such leaf $`v`$. It must be a nonleaf in some other minimum tree. In that tree every edge incident to $`v`$ has length $`B`$, so each of its neighbors is a leaf. Thus the entire tree is a star centered at $`v`$, all of whose edges have length $`B`$. Every minimum tree therefore uses only length $`B`$ and has no adjacent nonleaves, hence is a star. There must be two different centers since $`v`$ was originally a leaf. For $`n\ge4`$ this is impossible. Starting from one star, reattach one leaf other than the two centers to the second center using its star edge. Both centers are now nonleaves and the tree is still minimum. This contradiction proves $`B\le Z`$.

Letting $`L`$ decrease to $`Z=1`$ proves the effective label bound. With the same reasoning the seven-site example has effective label at most $`\lfloor N/2\rfloor`$ by the unique tree. Running that many tree bits and filling the remaining outputs with zeros attains it exactly.

## 3. What uniform resources can achieve

With maximally entangled inputs of log dimensions $`U_e`$, sender caps $`C_i`$, and $`b`$ target bits, one can achieve
```math
 \log_2(Q F)\ge h_b(U,C)-O_n(1)
```
without selection. For four or more sites use an optimal allocation scaled down to at most $`b`$ total bits and round each tree amount down. The loss is at most the fixed number of trees. The [tree protocol](many.md#4-certainty-on-a-weighted-graph) sends one bit per degree beyond the first. Appending a fixed product label in each unused bit halves the overlap per bit.

For three sites the converse $`\log_2(QF)\le h_b(U,C)`$ follows directly from the [individual sender tests](senders.md#1-test-the-budgets) at $`p=1`$. Conversely let $`h=\lfloor h_b(U,C)\rfloor`$ with integer capacities and budgets. Choose integer star counts $`z_i`$ with
```math
 (h-U_i)_+\le z_i\le C_i,\qquad
 z=\sum_i z_i=\min(h,\sum_i C_i).
```
The lower bounds sum to at most $`h`$. For one positive term this is immediate, for two use the corresponding pair sum, and for three use $`\sum U_i\ge2h`$. Each bound fits its cap, so distribute remaining counts up to $`z`$.

Use a one-bit star centered at $`i`$ exactly $`z_i`$ times. Put $`y=h-z`$. Then $`h+y\le b`$ by the communication constraint. On $`2y`$ more bits use the [silent triangle permutations](many.md#attaining-all-three-length-regimes), with $`y`$ pair bits per edge and overlap $`2^{-y}`$. Fill the rest with fixed labels. Edge $`i`$ uses $`z-z_i+y=h-z_i\le U_i`$. Thus $`QF=2^h`$. Rounding capacities and budgets down first changes the bound by only a constant. For instance with one Bell pair per edge and no messages, two target bits give overlap $`1/2`$ despite zero deterministic rate.

For either construction a maximally entangled pair of dimension $`M`$ need not have power-of-two dimension. To extract $`k\le\lfloor\log_2 M\rfloor`$ pair bits, each endpoint locally partitions the basis into consecutive groups of $`2^k`$ plus a possible remainder. Both obtain the same group index upon measuring it. The full groups have total probability at least $`1/2`$ and yield exactly the requested resource after relabeling. There is no communication. On failure use dummy local inputs with the same fixed schedule. All links succeeding costs at most a constant factor in overlap, since every other contribution is nonnegative.

## 4. Keep the coherence between Schmidt types in the converse

A type $`q_e`$ records the empirical frequencies of the Schmidt indices on edge $`e`$. For $`N`$ copies its multiplicity is $`M_e=N!/\prod_j(Nq_{ej})!`$. Uniformly over these types,
```math
 \log_2 M_e=NH(q_e)+O(\log(N+1)),\qquad
 \log_2 P_e(q_e)=-ND(q_e\Vert s_e)+O(\log(N+1)).
```
The first estimate follows from the factorial bounds or Stirling's formula with $`0!=1`$. The second uses $`P_e=M_e\prod_j s_{ej}^{Nq_{ej}}`$. For a joint type $`q`$ put $`P(q)=\prod_e P_e(q_e)`$. There are at most $`K_N=\prod_e(N+1)^{|\mathrm{supp}(s_e)|}`$ joint types. Inside each type the normalized pure state $`\psi_q`$ is exactly a product of maximally entangled pairs of dimensions $`M_e`$. The original state is a **coherent** sum $`\sum_q\sqrt{P(q)}\psi_q`$.

For any fixed protocol, pulling the final target projector back gives a positive effect $`A`$ on the inputs. The squared norm of its square root on the input is bounded by
```math
 \left\|\sum_q\sqrt{P(q)} A^{1/2}\psi_q\right\|^2
 \le K_N\sum_q P(q)\langle\psi_q,A\psi_q\rangle.
```
Thus replacing the coherent sum by a type mixture for this upper bound costs a polynomial factor. Apply the preceding finite bounds on each type, restricting the local input spaces to its Schmidt support. The hard communication caps remain unchanged. One can terminate with dummy outputs before any out-of-budget bit even on paths that never occur with the original input. We get
```math
 G_N\le K_N^2\max_q
 \left[P(q)\,2^{h_b((\log_2 M_e)_e,\,\lfloor Nc\rfloor)-b}\right].
```

For the reverse bound choose the single most favorable joint type in this expression in advance. Each endpoint measures only its local type. If all match the chosen values, the section 3 protocol works up to the stated constant factor. Otherwise run the same schedule, substituting dummy inputs at endpoints with the wrong outcome. No global test or conditional routing is needed. Therefore the maximum in brackets is also a lower bound up to a constant factor independent of $`N`$.

For a fixed graph, $`h`$ is positively homogeneous and Lipschitz in all its nonnegative arguments. For $`\tau`$ this follows from the dual price program. Every tree constraint has integer nonnegative coefficients, so truncating each price to one preserves feasibility for $`Z\ge1`$. Hence the program reduces to a compact polytope of prices. The three-site formula is already a minimum of finitely many linear forms. Applying the type estimates proves
```math
 -\log_2 G_N
 =N\min_q\left[\sum_e D(q_e\Vert s_e)+R-h_R((H(q_e))_e,c)\right]
 +O(\log(N+1)).
```
Here the minimum is over **all** distributions on the supports. Rounding them to types within $`O(1/N)`$ changes each entropy and divergence by $`O(\log(N+1)/N)`$ by the modulus of continuity of $`x\log x`$. Constants may depend on the fixed graph and input spectra.

### The exponential upper bound has no polynomial prefactor

Let $`E(R,c)`$ denote the boxed minimum of section 1. Then for every block size,
```math
 G_N\le 2^{-N E(b/N,\lfloor Nc\rfloor/N)}.
```
Indeed repeat any fixed $`N`$-round protocol independently $`k`$ times. The $`k`$ target projectors multiply to the larger target projector under local relabeling. An overlap $`f`$ therefore gives $`f^k`$ under exactly $`kb`$ target bits and $`k\lfloor Nc\rfloor`$ sender limits. Apply the exponent just proved to this subsequence at the displayed rates and let $`k`$ grow. This also works for a protocol arbitrarily close to the supremum. The polynomial factors in the proof of the upper bound disappear by repetition.

### Why this gives the threshold

The minimum vanishes exactly when $`q_e=s_e`$ for all $`e`$ and $`h_R=R`$. For $`n\ge4`$ this is the stated tree test. For $`n=3`$ equality requires $`\sum_i c_i\ge R`$ and the remaining conditions of section 3, exactly the feasibility conditions for nonnegative real star counts of sum $`R`$. A positive minimum proves exponential decay.

Strictly below the threshold choose a feasible tree allocation of rate greater than $`R`$. Scale to a rate strictly between $`R`$ and the chosen feasible rate. Round tree counts down and then discard any excess tree bits. For large $`N`$ this leaves precisely $`b`$ bits. All sender counts are integers bounded by $`N c_i`$. The slack on each used edge remains linear. With probability exponentially close to one the measured types are in a fixed small neighborhood of the original spectra, by the divergence bound above. Then $`M_e`$ exceeds the needed power of two by an exponential factor, so the remainder probability in section 3 is exponentially small too. The protocol produces the desired state on every all-success branch. If an observer can compare the local flags later, this is also exact selected preparation with probability exponentially close to one.

## 5. A second formula for the exponent

For $`n\ge4`$ the same number can be computed using prices only. Write $`H_\alpha(s)=\log_2(\sum_j s_j^\alpha)/(1-\alpha)`$, with the continuous value $`H`$ at one. Then the exponent equals
```math
 \max_{\substack{0\le a_i,w_e,t\le1\\ Z(a,w)\ge t}}
 \left[tR-\sum_i a_i c_i
 -\sum_e w_e H_{1/(1+w_e)}(s_e)\right].
```
Indeed $`R-h_R`$ is the maximum of $`tR-\sum_i a_i c_i-\sum_e w_e H(q_e)`$ on the displayed compact polytope by the tree linear program, including $`t=0`$. Add the divergences and exchange minimum and maximum by convex minimax, since the expression is continuous, convex in the distributions and affine in the prices. For fixed $`w`$, minimizing $`D(q\Vert s)-wH(q)`$ gives $`-wH_{1/(1+w)}(s)`$ by writing the difference from that value as $`1+w`$ times the divergence to the distribution proportional to $`s_j^{1/(1+w)}`$.

For instance take four stations on a line. Supply Bell pairs on the two outer links and a pure pair with squared Schmidt coefficients $`(4/5,1/5)`$ on the middle link. Each interior station can send one bit per round. With $`R=1`$, the exponent is
```math
 1-H_{1/2}(4/5,1/5)=\log_2(10/9).
```
The type minimum reduces to $`D(q\Vert s)+1-H(q)`$ on the middle edge and occurs at $`(2/3,1/3)`$. Measuring only the typical subspace near $`(4/5,1/5)`$ would miss the dominant rare events.

In fact $`G_N=(9/10)^N`$ here. Apply the [pure-pair comparison across the middle cut](many.md#3-counting-pair-resources-at-each-partition). It bounds $`2^N G_N`$ by $`(\sqrt{4/5}+\sqrt{1/5})^{2N}`$. To attain it, keep the middle pair and coherently extend each endpoint to its adjacent leaf by one correction per round. The unequal amplitudes are preserved, giving squared overlap $`9/10`$ per round.

## 6. If one charges only mean communication

Now replace pathwise caps by $`\mathbb E C_i\le Nc_i`$, with $`C_i`$ the number of bits sent by station $`i`$ on a run. The vanishing-error threshold stays the same, but the exponential conclusion can fail. With pure sources and an asymptotic overlap at least $`\alpha\in(0,1]`$, the rate in closure is exactly
```math
 \boxed{R\le\tau((H(s_e))_e,c/\alpha).}
```

For achievability below this threshold, run the high-overlap protocol with probability $`\alpha`$ using public randomness. On the remaining runs output zeros without communication. For necessity, suppose the inequality fails. By linear programming duality choose prices such that
```math
 RZ-\sum_e w_e H(s_e)>\sum_i a_i c_i/\alpha .
```
Pick $`K>0`$ strictly between the sides. Select only paths with $`\sum_i a_i C_i\le NK`$. Their *unnormalized* overlap is exponentially small. Indeed in the [strong converse argument](excess.md#3-a-strong-converse-for-hard-communication-caps), the tilted law is supported on selected paths. Its price-weighted sum of bit entropies is at most its mean weighted length, thus at most $`NK`$. The price inequality follows with this one budget in place of $`\sum_i a_i c_i`$. This use does not need $`B\le Z`$ and covers three sites too. On joint types in a small neighborhood of the true spectra the price gap remains positive per copy, so this bound is exponential. Types outside have exponentially small mass. Apply the coherent type bound in section 4 to the selected contribution. All other paths together have probability at most $`\sum_i a_i c_i/K<\alpha`$ by Markov's inequality. This proves necessity.

For instance, the seven-site example with mean cap $`N/2`$ at every interior site can achieve asymptotic overlap $`1/2`$ at rate one by running the full tree on half the trials. Under the hard cap its best overlap tends to zero.

## 7. A one-sided result for mixed pairs

For fixed independent mixed sources $`\rho_e`$, let
```math
 E_e=\inf_{k\ge1}\frac{1}{k} E_{\rm F}(\rho_e^{\otimes k}),
```
where the entanglement of formation $`E_{\rm F}`$ minimizes mean entropy over pure ensembles. This is the [regularized entanglement of formation of Hayden, Horodecki and Terhal](https://arxiv.org/abs/quant-ph/0008134). Above $`\tau(E,c)`$ the hard-cap overlap still decays exponentially. Here we claim only an upper bound.

Indeed a strict separating price gap persists when each edge entropy is replaced by a slightly larger number. For each edge choose a finite ensemble on a fixed block length $`k_e`$ whose mean entropy per round fits this slack. Tensor independent copies of these ensembles. At most $`k_e-1`$ leftover rounds per edge add bounded log dimension. For the argument we may condition on the ensemble choices. No access to them is required of the actual protocol.

Given the ensemble word, in the Schmidt expansion retain strings whose squared weights are at least $`2^{-N(E_e+\delta)}`$ for a fixed $`\delta`$ within the slack and strictly above the ensemble's excess cost per round. There are at most $`2^{N(E_e+\delta)}`$ retained strings. The mean omitted mass is exponentially small by the bounded independent sum estimate applied to the negative log of a Schmidt probability sampled first by ensemble member and then by its Schmidt law. These variables are bounded because each chosen ensemble and nonzero Schmidt support is finite. Use a union bound over edges.

For each ensemble word normalize the retained vector separately on each edge, substituting a product state if the retained vector is zero. The trace distance to the original pure network on that word is bounded by the square root of total omitted mass, by the pure-state formula. Its mean is exponentially small by concavity. On these truncated inputs the hard-cap [price bound](excess.md#3-a-strong-converse-for-hard-communication-caps) is exponential, including the bounded leftover costs. A larger ambient input space poses no problem since the small Schmidt supports embed locally. The trace distance controls the change in the unconditional projector expectation, proving the claim after averaging. No equality of entanglement cost and distillable entanglement is assumed.

Run **python3 -I -B metric/check_purepairs.py** for the [finite checks](check_purepairs.py) and [output](purepairs_results.txt).
