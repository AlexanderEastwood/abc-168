# All sender budgets at once

Fix a connected graph of independent pairs with **unrestricted finite dimensions** on those links. Under local quantum operations and interactive classical communication the **fractional spanning tree test is necessary** for perfect deterministic preparation. It is sufficient as a rate statement. This allows arbitrary simultaneous sender limits on a fixed topology, extending the [one-group optimum](treebudget.md). It does not imply that one can round an arbitrary feasible allocation at fixed block size.

Use the [many-station model](many.md) with $`b=\log_2 Q`$, and expected numbers $`c_i`$ of bits from individual stations. Take spanning trees of the allowed graph only. Then there exist nonnegative weights $`x_T`$ on spanning trees with

```math
 \sum_T x_T=b,\qquad
 \sum_T(\deg_T(i)-1)x_T\le c_i .
```

For rational allocations, scaling to integer weights gives a protocol for the corresponding number of binary labels by running [one tree per bit](many.md#4-certainty-on-a-weighted-graph), even with worst-case budgets. Take closure for rates. All of this concerns a prescribed state and network model.

## 1. Prices and intervals

Give station $i$ price $`a_i\ge0`$. It suffices to prove

```math
 b\,\mathrm{MST}(\ell)\le \sum_i a_i(b+c_i),
 \qquad \ell_{ij}=a_i+a_j .
```

Indeed the vectors of vertex degrees of trees, combined convexly, scaled by $b$ and enlarged by the nonnegative orthant, form a closed convex set. Any separating lower price has nonnegative coefficients, and its minimum there is the left side.

Start a singleton station at time $`a_i`$. Join components by edges as their lengths $`\ell_e`$ are reached, breaking ties arbitrarily. A block $B$ persists on an interval $`[s_B,t_B]`$ until the next merger involving it. Stop at $`L>\max_e\ell_e`$, taking the final block to end at $L$. Take station prices strictly positive for the argument and use continuity at zero. Let $`d_B=t_B-s_B`$. Omit zero-duration factors when taking products. The component-count proof of the spanning tree formula gives

```math
 \sum_B d_B=L+\mathrm{MST}(\ell)-\sum_i a_i .
```

Indeed, before removing the as-yet unborn singletons, the number of components minus one counts the edges of a greedy minimum tree longer than the threshold. For an allowed pair $e=ij$, write $`T_e`$ for the first time the two endpoints belong to one block. Then $`T_e\le\ell_e`$.

## 2. A comparison across the whole hierarchy

Fix a public seed and a pure decomposition index at each independent source. For any local effects between zero and identity, let $P$ be their joint probability. We will prove

```math
 \boxed{P^L\le
 \prod_B A_B^{d_B}.}
```

Here $`A_B`$ is the joint probability for the effects in $B$ on its original internal pairs and independent boundary inputs carrying the original endpoint marginals.

Restrict each pair to its Schmidt support. Write it as $`\sum_l\sqrt{\sigma_l}|ll\rangle`$, also writing $`\sigma`$ for the diagonal marginal. Use the actual marginal $`\sigma`$ on each boundary register in $`A_B`$.

Write $`E_B`$ for the effect left on the boundary by taking partial expectation against the internal sources. Combining two blocks contracts the newly internal pairs in these effects. At time $t$ in the block's interval set the reciprocal exponent on each boundary register to

```math
 r_{ei}(t)=1-a_i/t.
```

Dress the effect on both sides by the tensor product of $`\sigma^{r_{ei}(t)/2}`$. Let $`N_B(t)`$ be the nested Schatten norm of this dressed effect, taking the largest reciprocal exponent outermost and proceeding in decreasing order. The exact norm facts used are proved in section 3.

**Evolution on an interval.** Interpolate in reciprocal exponents between their starting values and one, with weights $`s_B/t_B`$ and $`d_B/t_B`$. Use the ending order of the registers throughout. At the start this can only decrease the norm relative to the sorted order. At the endpoint with all reciprocals one, the norm is ordinary trace norm. By positivity it equals $`A_B`$. Thus

```math
 N_B(t_B)^{t_B}\le N_B(s_B)^{s_B} A_B^{d_B}.
```

Interpolation of the dressing follows by varying the powers affinely on a complex strip. Imaginary powers are diagonal unitaries on the left and right, preserving each norm.

**Merger.** At $`T_e`$ the two reciprocals sum to at most one since $`T_e\le a_i+a_j`$. The missing amount $`\delta=1-r_{ei}-r_{ej}`$ is supplied on one side by multiplying on left and right by $`\sigma^{\delta/2}`$ and raising that reciprocal by $`\delta`$. This costs no norm. The resulting bare entrywise pairing exactly inserts $`\sqrt{\sigma_l\sigma_m}`$ at the two indices $l,m$ as required for the pair. Sort each child first into the order of its surviving external registers followed by all contracted registers in a common edge order, before raising the reciprocals. This can only decrease its norm. The contraction lemma below gives

```math
 N_B(s_B)\le N_{B_1}(t_{B_1})N_{B_2}(t_{B_2}).
```

Starting leaf norms are operator norms bounded by one. The final norm is $P$. Multiplying the inequalities cancels the intermediate norms, or one may substitute them recursively to cover zeros. This proves the comparison.

## 3. The mixed norms and the contraction lemma

All spaces are finite dimensional. We use the operator-space conventions of [Pisier](https://arxiv.org/abs/math/9306206), as presented in [Operator-valued Schatten spaces and quantum entropies, Theorem 4.2 and Proposition 4.3](https://arxiv.org/pdf/2207.06693#page=14). In these conventions the bilinear duality pairing of matrices uses matching entries, $`\sum_{ij}X_{ij}Y_{ij}`$. In particular the matrix unit $`e_{ij}`$ viewed in the trace class acts by extracting entry $ij$. This convention matters at matrix levels.

Write $`D_r(X)=S_{1/r}[X]`$ on one register, with $`D_0(X)=M_d(X)`$ for its dimension $d$. A list means repeated nesting, the first entry outermost, ending in scalars. Complete contractions are maps of norm at most one also after adjoining any outer matrix register. These constructions preserve complete contractions, are dual under $`r\mapsto 1-r`$ in the same list order, and interpolate isometrically in the reciprocal parameters. These properties follow from the cited results, including the finite-dimensional endpoints by duality. In particular all equal reciprocal parameters give an ordinary Schatten norm. We spell out the other details used here.

* **Swapping.** For $`r\ge s`$, converting $`D_r(D_s(X))`$ into $`D_s(D_r(X))`$ by exchanging the two register positions is completely contractive. Interpolate the vertices $(0,0),(1,1),(1,0)$ of this triangle. For equal parameters use Fubini, also with coefficients by the row and column factorization of Theorem 4.2. For $(1,0)$ the Haagerup factors around $X$ are $R,C,X,R,C$ and must become $C,R,X,C,R$. The swap $`R\otimes_h C\to C\otimes_h R`$ is completely contractive. Indeed a matrix-level factorization has coefficient blocks $`A_i B_j`$, with the two factor norms $`\|\sum_i A_i A_i^*\|^{1/2}`$ and $`\|\sum_j B_j^* B_j\|^{1/2}`$. After the flip the block at row $j$, column $i$ is $`A_i B_j`$. Applying the row operator of the $`A_i`$ separately for each $j$ and then summing squared norms gives the product bound. Take the infimum over factorizations. This proves the swap. Thus starting from descending reciprocals permits any reordering at no increase.

* **Increasing a reciprocal.** For $`r+\delta\le1`$, the map $`Z\mapsto \sigma^{\delta/2} Z\sigma^{\delta/2}`$ from $`D_r(X)`$ to $`D_{r+\delta}(X)`$ is completely contractive. Interpolate the identity endpoints and the case $`0\to1`$ using imaginary powers as above. At the latter endpoint the left column factor is sent to a row by the diagonal $`\sqrt\sigma`$ and the right row factor is sent to a column by the same diagonal. Each map is completely contractive since its squared diagonal entries sum to one. Indeed at matrix levels a weighted row of matrices has squared norm at most the weighted sum of their squared norms, each at most the squared norm of the original column. The reverse case is identical. Use functoriality of the Haagerup product.

* **Contraction.** Suppose a bilinear map $`b:E\times F\to G`$ is jointly completely contractive, meaning the matrix with entries $`b(x_{ij},y_{kl})`$ indexed by $(i,k),(j,l)$ has norm bounded by the product of the two matrix norms, at every pair of sizes. Then the same is true for the entrywise lift $`D_r(E)\times F\to D_r(G)`$. Indeed a fixed unit matrix over $F$ of size $m$ induces a complete contraction $`E\to M_m(G)`$. Apply $`D_r`$ and swap $`D_r(M_m(G))`$ into $`M_m(D_r(G))`$. The second argument can equally be lifted. Evaluation between an operator space and its dual is jointly completely contractive by the definition of the matrix norms on the dual. Apply this to the common ordered list of contracted registers with complementary reciprocals. Then lift one surviving register at a time in reverse order of the desired output nesting. This gives the merger inequality, with the child lists formed by restricting the output order and appending the common contraction list.

## 4. Application to the transcript

For the fixed initial draw let $`p_t`$ be the probability of transcript $t$. Every positive-probability transcript has the same pure target, almost surely in the initial draw. Freeze incoming messages, check outgoing messages and ask each station for label $j$. Then $`P=p_t/Q`$. Write $`A_{Bt}`$ for the comparison probability of matching the checks in $B$ without the label test. Sum the comparison over labels by Hölder with weights $`d_B/D`$, where $`D=\sum_B d_B`$. Since the label-specific comparison probabilities sum to at most $`A_{Bt}`$, this gives

```math
 Q^{D-L}p_t^L\le \prod_B A_{Bt}^{d_B}.
```

Take logarithms and average under the transcript law. As in the [conditional entropy comparison](retained.md#proof-of-the-mixed-comparison), $`\mathbb E[-\log_2 A_{Bt}]\ge\sum_{i\in B}H_i`$, where $`H_i`$ counts the expected conditional bit entropies at turns of station $i$, given preceding bits. Indeed run the block with the prescribed comparison input, simulating other stations' messages by their true conditional laws, chosen arbitrarily off support. The relative entropy of the original transcript law from this simulated law is nonnegative, giving the stated inequality. The total transcript entropy is $`\sum_i H_i`$. Each station is in blocks of total duration $`L-a_i`$, hence

```math
 (D-L)b\le\sum_i a_i H_i .
```

Use that each conditional bit has entropy at most one and average over initial draws. This proves the price inequality.

## 5. Scope

The conclusion gives the entire sender rate region when pair dimension can be chosen freely on the specified links. Each edge needs at most $b$ bits of log dimension in a tree allocation. With additional smaller limits on individual edges the price argument would need extra edge prices, so the key inequality $`T_e\le a_i+a_j`$ might fail. A naive interpolation using unequal reciprocal endpoints in place of the trace need not be valid. For the unnormalized rank-one operator $`X=\sum_{ij}|ii\rangle\langle jj|`$, the norm $`S_1[S_\infty]`$ can exceed its ordinary trace norm. Indeed its pairing with the same matrix is $d^2$, while the dual norm $`S_\infty[S_1]`$ of that matrix is one by the identity map convention, and the trace is $d$. The [extension to arbitrary edge prices](excess.md) separates the exponents on the conjugating matrices from the norm exponents and uses a scalar contraction for the remaining pairs.

Run **python3 -I -B metric/check_laminar.py** for [finite tests](check_laminar.py) and [output](laminar_results.txt). These checks illustrate the comparison and the allocation formula, leaving the operator-space argument to the proof.
