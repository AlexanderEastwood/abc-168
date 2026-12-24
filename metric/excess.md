# Simultaneously limiting all pairs and all senders

**In this model, a network of independent pairs can prepare one shared coherent label with certainty at the requested rates exactly when the available resources can support a fractional mixture of spanning trees.** The lower bound allows adaptive local quantum operations and public classical broadcasts. The construction needs only point-to-point corrections. See [the six-station example](simultaneous.md) for a case where checking every group separately misses a conflict.

Use the [hierarchy and operator-space conventions](laminar.md) for perfect deterministic preparation with independent pair sources and classical communication. We now allow **arbitrary** pair log dimension bounds $`u_e`$ together with the sender budgets $`c_i`$. Again take $`b=\log_2 Q`$ and expected bits for the converse.

The fractional tree condition remains necessary, now including the edge constraints,
```math
 \sum_T x_T=b,\qquad
 \sum_{T:\,e\in T}x_T\le u_e,\qquad
 \sum_T (\deg_T(i)-1)x_T\le c_i,\qquad x_T\ge0.
```
It suffices in the closure of rates by running the trees in proportions prescribed by the allocation, clearing denominators for rational allocations. These constructions respect worst-case budgets. We may choose maximally entangled pairs within the capacities for sufficiency. Necessity holds for arbitrary independent pair states within those capacities. For specified pure inputs see [the entropy and overlap bounds](purepairs.md). There is no rounding claim for a single finite target.

## 1. An outer contraction at scalar level

Use the notation $`D_r(E)=S_{1/r}[E]`$, with $`D_0(E)=M_d(E)`$ on a register of dimension $d$. Here $r$ is the reciprocal index. All list spaces nest the first register outermost. We use [the mixed norm facts](laminar.md#3-the-mixed-norms-and-the-contraction-lemma) and [Beigi and Goodarzi, Proposition 4.3 and Theorem 4.4](https://arxiv.org/pdf/2207.06693#page=15). In particular the scalar-level norm of $X$ in $`D_1(E)`$ is the infimum of
```math
 \|A\|_2\,\|M\|_{M_d(E)}\,\|B\|_2
 \qquad\text{for } X=A M B,
```
where the outside factors are scalar matrices with Hilbert–Schmidt norm.

Let $`b_0:E\times F\to G`$ be jointly completely contractive. Consider two lists of outer registers corresponding in pairs, with reciprocal indices $`r_e,s_e`$ and $`r_e+s_e\ge1`$ for each pair $e$. On each side sort these registers separately in descending reciprocal order, then append the coefficient space $E$ or $F$. Contract **all** matching row and column indices, applying $`b_0`$ to the coefficients. We claim the resulting bilinear map to $G$ has scalar norm at most one. We do not need complete contractivity of this last step.

Fix both list orders. For a common threshold $z$ uniformly distributed on $[0,1]$, replace the reciprocals by
```math
 r'_e=1_{\{r_e\ge z\}},\qquad s'_e=1_{\{s_e\ge1-z\}}.
```
These binary lists preserve their respective weak orders, still obey $`r'_e+s'_e\ge1`$, and average back to the original reciprocals. Only finitely many distinct binary lists occur. Thus it suffices to prove the bound for binary lists. Indeed each segment between two valid bounds gives the interpolated bound by applying the fixed bilinear map to two analytic interpolation families and using the three-lines inequality on the output. Proposition 4.3 identifies the interpolated input spaces in the fixed orders. Iterate for convex combinations.

Group the register pairs of types $(1,1),(1,0),(0,1)$ into three registers with respective indices $a,b,c$, taking dimension one for an empty group. This uses the equal-index Fubini property with coefficients. On the first side the reciprocal-one outer index is $(a,b)$ and the reciprocal-zero inner index is $c$. On the second they are $(a,c)$ and $b$. Factor the inputs by the trace-class formula above:
```math
 X_{abc,a'b'c'}=\sum_{k,k'} A_{ab,k}\, M_{kc,k'c'}\, B_{k',a'b'},
 \qquad
 Y_{abc,a'b'c'}=\sum_{l,l'} C_{ac,l}\, N_{lb,l'b'}\, D_{l',a'c'}.
```
Here $M$ and $N$ are ordinary matrix amplifications over $E$ and $F$ because their inner indices have reciprocal zero. The desired contraction is exactly the joint amplification on $M,N$ sandwiched between a row and a column with entries
```math
 U_{kclb}=\sum_a A_{ab,k}C_{ac,l},\qquad
 V_{k'c'l'b'}=\sum_{a'} B_{k',a'b'}D_{l',a'c'} .
```
Cauchy–Schwarz on the summed indices gives $`\|U\|_2\le\|A\|_2\|C\|_2`$ and $`\|V\|_2\le\|B\|_2\|D\|_2`$. The middle matrix has norm at most $`\|M\|\|N\|`$ by joint complete contractivity. The matrix sandwich estimate in $G$ and the infimum over both factorizations prove the scalar contraction claim.

## 2. The hierarchy with edge prices

Price station $i$ at $`a_i>0`$ and edge $ij$ at $`w_{ij}\ge0`$. Use the same intervals as in [the hierarchy proof](laminar.md#1-prices-and-intervals), now with
```math
 \ell_{ij}=a_i+a_j+w_{ij},\qquad
 T_e\le \ell_{ij}.
```
For edge $e=ij$ choose $`k_{ei},k_{ej}\in[0,1]`$ satisfying
```math
 k_{ei}(T_e-a_i)+k_{ej}(T_e-a_j)
 =\min\{T_e,2T_e-a_i-a_j\}.
```
Scale both coefficients down equally from one if needed. For example choose both equal to the right hand side divided by $`2T_e-a_i-a_j`$, taking one if the denominator vanishes. The choice depends only on the prices and hierarchy. Keep the reciprocal **norm** indices exactly $`r_{ei}(t)=1-a_i/t`$. Change only the **dressing** on each side of the effect to $`\sigma_e^{k_{ei}r_{ei}(t)/2}`$, where $`\sigma_e`$ is the diagonal Schmidt marginal on its support. In the block comparison probability $`A_B`$ put the normalized state $`\sigma_e^{k_{ei}}/\mathrm{tr}(\sigma_e^{k_{ei}})`$ on this boundary register.

Evolution on a block interval follows by the same strip interpolation as before. At the endpoint where all norm reciprocals are one, the ordinary trace of the positively dressed effect equals $`A_B`$ times the product of $`\mathrm{tr}(\sigma_e^{k_{ei}})\le 2^{u_e(1-k_{ei})}`$ over its boundary registers.

At a merger there are two kinds of contracted pairs.

* When $`T_e\le a_i+a_j`$, take $`k_{ei}=k_{ej}=1`$ and supply the reciprocal deficit on one side by the old dressing and index increase.
* When $`T_e>a_i+a_j`$, the norm reciprocals sum to more than one but the two dressing exponents before division by two sum to exactly one. The bare entrywise pairing therefore inserts precisely the original pair weights.

Put **all** contracted registers first on each child, ordered by their reciprocals after the planned increases, largest first on each side separately. Append surviving registers in the output order restricted to that child. Perform this permutation before changing any reciprocals, while the original descending order allows any permutation without norm growth. Then apply the increases in place. Every contracted pair now has reciprocal sum at least one. The coefficient map on the survivors is scalar multiplication lifted successively in reverse output order as in the [contraction lemma](laminar.md#3-the-mixed-norms-and-the-contraction-lemma). It is jointly completely contractive. Apply section 1 once to all outer registers. This proves the scalar merger inequality for either kind of pair or any mixture of them.

Each endpoint register persists from $`a_i`$ to $`T_e`$. The total dimension exponent incurred on its edge is
```math
 u_e\left[(1-k_{ei})(T_e-a_i)+(1-k_{ej})(T_e-a_j)\right]
 =u_e(T_e-a_i-a_j)_+\le u_e w_e .
```
Thus for any product of local effects we have
```math
 P^L\le 2^{\sum_e w_e u_e}\prod_B A_B^{d_B}.
```
The same [transcript argument](laminar.md#4-application-to-the-transcript) yields
```math
 b\,\mathrm{MST}(\ell)\le\sum_i a_i(b+c_i)+\sum_e w_e u_e.
```
Use continuity at zero station prices and separate in the joint space of degrees and edge uses. This gives the claimed fractional condition.

## 3. A strong converse for hard communication caps

Suppose each $`c_i`$ bounds outgoing bits on **every** path. Let $p$ be the probability of acceptance by a later observer and $F$ the accepted target overlap as in [the many-station model](many.md). Take $pF>0$. Put $`Z=\mathrm{MST}(\ell)-\sum_i a_i`$, $`M=\max(Z,L)`$, where $`L>\max_e\ell_e`$. Then

```math
 \boxed{b Z+ L\log_2 p+ M\log_2 F
 \le \sum_i a_i c_i+\sum_e w_e u_e.}
```

For a fixed network and fixed prices, a positive gap $`\Delta=b Z-\sum_i a_i c_i-\sum_e w_e u_e`$ therefore forces $`pF\le2^{-\Delta/M}`$. Under linear scaling of a budget outside the fractional region this decays exponentially.

To prove it, use the [overlap-weighted transcript argument](retained.md#proof-of-the-mixed-comparison). For the moment fix the initial draw. Write $`m_t,g_t`$ for accepted mass and unnormalized overlap on path $t$. Let $`P_{tj}`$ be its accepted common-label diagonal and $`A_{Bt}`$ the comparison check probability without the label test. Put $`\alpha_B=d_B/L`$, $`R=\sum_B\alpha_B=1+Z/L`$, $`U=\sum_e w_eu_e/L`$. Dropping acceptance from the diagonal bound, then using Hölder over labels as before, gives

```math
 (\sum_j P_{tj}^{1/R})^R\le 2^U\prod_B A_{Bt}^{\alpha_B}=J_t.
```

Positivity bounds each off-diagonal entry by the geometric mean of the corresponding diagonal entries, so $`Qg_t\le(\sum_j\sqrt{P_{tj}})^2`$. For $`R\ge2`$ combining the two estimates gives $`(Qg_t)^{R-1}\le J_t m_t^{R-2}`$ by interpolation, omitting the mass factor when $R=2$. For $`1\lt R<2`$ one gets $`Qg_t\le Q^{2-R}J_t`$ by Hölder with the constant vector. If $R=1$ the conclusion is trivial.

Take the probability law with density $`g_t/(pF)`$ relative to the original initial draw and path counting measure. Write $`H_i`$ for its expected sum of conditional bit entropies at turns of sender $i$, conditioning also on the draw. Under this law,

```math
 \mathbb E\log_2 g_t\ge \log_2(pF)-\sum_i H_i,\quad
 \mathbb E\log_2 (m_t/g_t)\le-\log_2 F,\quad
 \mathbb E\log_2 J_t\le U-\sum_i(1-a_i/L)H_i.
```

The first uses nonnegative relative entropy of the tilted draw from the original one. The second is Jensen's inequality. The third follows by [simulating turns outside each block](laminar.md#4-application-to-the-transcript) using the tilted conditional laws, since the total block weight at site $i$ is $`1-a_i/L`$. Substitute these into the logarithmic inequalities, using $`m_t=g_t(m_t/g_t)`$ in the first case, then multiply by $L$ and use $`H_i\le c_i`$. Ordinary mean budgets need not bound the means under this tilted law.

Run **python3 -I -B metric/check_excess.py** for [finite tests](check_excess.py) and [results](excess_results.txt). These finite tests illustrate the comparison. The proof establishes the general claim. We make no priority claim.
