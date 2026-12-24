# Why two-by-two timing tests can miss the deadline

Five stations form a ring. A message can move one link in the time available. **Every two stations have a common possible source, but no pair source can affect all five.** Does this suffice to prepare a coherent label at all five with certainty? No. Even with arbitrary pair sizes and unlimited classical bandwidth, a common initial source is necessary. On this ring one more unit of time suffices.

## 1. The deadline on any connected graph

Use the [timed experiment](deadline.md#1-model-and-result) with $`n\ge2`$ stations. Allow cycles and positive, possibly asymmetric link delays. The graph is connected. Every link is available both for one independent pair at the start and for classical messages in either direction. Let $d(u,v)$ be the shortest directed delay. Conditional on public classical randomness, all pair sources and private inputs are independent. The finite circuit uses local operations with finite registers and messages, no free signals and no processing before time zero. Communication consists solely of classical messages. All target registers are frozen by time $T$. Any later selection uses only flags, with no feedback to the outputs.

For edge $e$ write $`R_e`$ for all stations reachable by the deadline from at least one endpoint, including the endpoints themselves. For weights $`w_v\ge0`$ of sum one put

```math
 \rho(w)=\max_e\sum_{v\in R_e}w_v,\qquad \rho_*=\min_w\rho(w).
```

Let $p$ be the probability of acceptance, $F$ the conditional overlap with the uniform $Q$-label GHZ state, $`Q\ge2`$. Then

```math
 \boxed{pF\le\rho_*+(1-\rho_*)/Q,\qquad
 F=1\ \Longrightarrow\ p\le\rho_* .}
```

In particular, when pair dimensions are freely chosen, the **first time of certain exact preparation** is

```math
 T_*=\min_e\max_v\min_{u\in e}d(u,v).
```

Indeed if no $`R_e`$ contains everyone, uniform weights give $`\rho_*\le1-1/n`$. Conversely, start with one covering edge and grow shortest paths from its two endpoints. For each other vertex choose an incoming link attaining its shortest delay from this set. Positive delays mean that following the predecessors backwards terminates at one of the endpoints. Adding the starting edge makes a tree. The [outward correction protocol](deadline.md#4-a-protocol-attaining-the-bound) on this tree finishes by $T$. It needs pairs of local dimension $Q$ on just the tree edges and, for $Q=2^b$ with $b$ an integer, sends $(n-2)b$ bits in total.

For unit delays this threshold is the hyperedge radius of [Xu, de Vicente, Sun and Yu](https://arxiv.org/pdf/2311.13945#page=4). The proof here uses fluctuations carried by independent inputs. For related source decompositions in networks see [Beigi and Renou](https://arxiv.org/abs/2103.14840). We give the timed calculation explicitly and make no priority claim.

## 2. A variance bound from causal reach

Condition on the public seed, prior to any selection. Measure each output register in the label basis, giving $`X_v`$. Take the registers to have dimension $Q$, folding any extra levels to a fixed label via a separate channel branch if necessary. This leaves the original target contribution intact and can only add overlap. For a fixed label $j$ define

```math
 B_v=1_{\{X_v=j\}},\quad \mu_v=\mathbb E B_v,\quad
 M_j=\sum_v w_v B_v,\quad \mu_j^{\rm av}=\mathbb E M_j .
```

We claim that

```math
 \mathrm{Var}(M_j)\le \rho(w)\sum_v w_v\mathrm{Var}(B_v)
 \le \rho(w)\mu_j^{\rm av}(1-\mu_j^{\rm av}).
```

Purify each input separately. Dilate the circuit unitarily, keeping environments, initializing fresh local ancillas independently and copying classical messages in their distinguished basis. Local controls can be padded with idle steps and blank symbols on the allowed channels. No instantaneous remote control of the schedule is available. Pull the output indicator projectors back through this same circuit to commuting projectors $`P_v`$. Write $`\psi`$ for the product of purified inputs. The vectors

```math
 \xi_v=(P_v-\mu_v I)\psi
```

have squared norms $`\mathrm{Var}(B_v)`$, and the squared norm of their weighted sum is $`\mathrm{Var}(M_j)`$. This argument allows a pair's two halves to be highly entangled. The entire purified pair counts as **one** input.

In each input space take the line of its starting vector and the orthogonal complement. Tensoring these decompositions gives orthogonal sectors indexed by subsets $A$ of inputs using the complement. The empty sector contributes zero by centering. A component $`\xi_{v,A}`$ can be nonzero only if every input in $A$ lies in the causal past of $v$, since other factors are untouched by $`P_v`$. Any one input in nonempty $A$ therefore restricts the total possible weight of contributing stations to at most $`\rho(w)`$. For a private input use any incident edge as an upper bound on its reach.

Cauchy–Schwarz gives $`\|\sum_v w_v\xi_{v,A}\|^2\le\rho(w)\sum_v w_v\|\xi_{v,A}\|^2`$. Sum over the sectors and apply concavity of $x(1-x)$ for the second inequality. This calculation takes place before selection. Conditional independence after selecting successful runs would be an unwarranted assumption.

## 3. From fluctuations to fidelity

Write $`\mu_j=\mu_j^{\rm av}`$ and $`\rho=\rho(w)`$. For the fixed seed use $`p_s`$ for the chance of success and $`g_s`$ for the contribution to the overlap, including that chance. Let $`P_j^{\rm all}`$ be the probability of acceptance and unanimous label $j$. On unanimous runs $`M_j=1`$ for that label. Thus

```math
 P_j^{\rm all}\le \mathbb E M_j^2
 \le \mu_j(\rho+(1-\rho)\mu_j).
```

Positivity, then Cauchy–Schwarz and $`\sum_j\mu_j=1`$, give

```math
 Q g_s\le\left(\sum_j \sqrt{P_j^{\rm all}}\right)^2
 \le Q\rho+1-\rho .
```

If $F=1$ the accepted state is pure. Almost every seed with positive acceptance must give this same state on acceptance. Conditional on success the vector $`(M_j)_j`$ is then a uniformly chosen unit coordinate vector. By total variance,

```math
 p_s(1-1/Q)\le \sum_j\mathrm{Var}(M_j)
 \le \rho(1-\sum_j\mu_j^2)\le \rho(1-1/Q).
```

Here we used $`1-\sum_j\mu_j^2\le 1-1/Q`$. Average over seeds and minimize over $w$ to prove both bounds.

### A complementary bound when every source misses someone

Suppose no input can reach every one of the $n$ stations by the deadline. A further constraint in this case is
```math
 pF\le\frac{(n-2)Q+n}{nQ+n-2}.
```
The same bound works with $n$ replaced by the size of any subset of at least two stations that no single input reaches in full. It gives $1/Q$ for disjoint pasts of two stations.

Fix the seed. Assign each independent purified input to **one** station it cannot reach. Group inputs with the same assignment, using a trivial one-dimensional factor for an empty group. In the unitary description above each station's pulled-back label projector acts as the identity on its assigned group.

For a given label $j$, denote these commuting projectors by $`P_i`$, their marginal probabilities by $`a_i`$, and the probability of unanimity at $j$ before selection by $r$. If $r>0$ set
```math
 \chi=\frac{\prod_i P_i\psi}{\sqrt r},\qquad
 |\langle\psi,\chi\rangle|^2=r.
```
Decompose this unit vector into orthogonal sectors as before, now using the grouped inputs. Let $`w_i`$ be the squared mass of sectors containing group $i$ and $`s_i`$ the mass of the singleton sector $`\{i\}`$. Then
```math
 r\le a_i(1-w_i),\qquad s_i\le a_i w_i .
```
Indeed, in a basis of group $i$ starting with its input vector, every coefficient vector of $`\chi`$ on the other groups lies in the range of the remaining projector factor of $`P_i`$. Its squared projection onto the other groups' initial product vector is at most $`a_i`$ times its squared norm by Cauchy–Schwarz. Use the first coefficient for the first bound and sum over the others for the second.

Counting each sector by its size gives
```math
 2(1-r)\le\sum_i(w_i+s_i)
 \le\sum_i(1+a_i)(1-r/a_i).
```
Put $`m_j=\sum_i a_i/n`$. Since $`\sum_i 1/a_i\ge n/m_j`$, rearranging yields
```math
 r\le m_j f(m_j),\qquad f(x)=\frac{n-2+nx}{n+(n-2)x}.
```
This is also true when $r=0$. The function $f$ is concave on $[0,1]$. Each accepted diagonal entry is at most the corresponding $r$. Thus positivity, Cauchy–Schwarz, $`\sum_j m_j=1`$ and Jensen give
```math
 Qg_s\le\left(\sum_j\sqrt{m_j f(m_j)}\right)^2
 \le\sum_j f(m_j)\le Q f(1/Q).
```
Average over seeds to finish. For the subset version, the accepted all-station diagonal entry is at most the probability of unanimity on the subset, so the same argument applies.

## 4. Between the bounds

For any connected graph let $k$ be the fewest edges whose reach covers the stations. A success probability $Q^{1-k}$ at $F=1$ is always possible. Use a pair on every edge, measure all local differences and forward them as in the [tree construction](deadline.md#4-a-protocol-attaining-the-bound). Connectivity means the differences still determine all edge labels up to one common additive shift. Around cycles the recorded differences necessarily sum to zero with consistent orientations. Each site uses a shortest path from an assigned covering edge to correct its register. The observer later accepts when all $k$ chosen labels agree. These equalities cost $k-1$ independent differences between initially uniform edge labels.

For the five-cycle at time one each edge reaches four stations and misses a different fifth. Uniform weights attain $`\rho_*=4/5`$ and averaging the five reach weights proves optimality. Two edges cover the ring. For $Q=8$ we have

```math
 1/8\le \sup_{F=1} p \le 29/43,\qquad pF\le29/43 .
```

The exact probability between these bounds remains open here. At time two a single edge reaches everyone. These are constraints on causal reach under specified independent sources and channel delays. They do not derive the signal speed, the spacetime metric or a law of gravity.

Run **python3 -I -B metric/check_cones.py** for [finite checks](check_cones.py) and [output](cones_results.txt).
