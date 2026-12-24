# How much wire capacity can a shared label give back?

Place three stations at the corners of a unit equilateral triangle. Sharing the eight directions that correct a spinor sign costs **4.5 units** of weighted wire length per independent record. Convert the shared label back into independent pairwise wires, with freedom to choose the split. Even with the best split, only **4 units** can come back. Both numbers are exact limiting rates in a tensor model.

The missing half unit measures an asymmetry of two conversions. The first conversion produces the full label exactly. No probability of losing a record, entropy production or physical time arrow follows from the gap.

## One formula for every triangle

Use complex tensors, local linear maps at the three stations and arbitrarily large batches. The [branch updates](cost.md#2-where-atg-enters) are local permutations and can be undone. A wire of dimension $m$ shares a pairwise index with $m$ values. Its length here is the station separation times $`\log_2 m`$. Let $`d_i`$ be the length of the side opposite station $i$, and put
```math
 S=\frac{d_1+d_2+d_3}{2},\qquad a_i=S-d_i,\qquad
 H=\left(\sum_{i=1}^3 a_i^{-1}\right)^{-1}.
```
Use $H=0$ when any $`a_i=0`$. Thus $`\sum_i a_i=S`$ and $`d_i=a_j+a_k`$ for distinct indices. Assume $S>0$. Per bit of common label the limiting values are
```math
 \boxed{\text{minimum input length}=S,\qquad
        \text{maximum output length}=S-H.}
```
The input and output may use different allocations of capacity. The ratio is at least $8/9$, attained only at equal sides. The ratio reaches one exactly for a degenerate triangle, including three stations in a line. Both bounds still hold with any finite auxiliary tensor returned intact and separate, even if its size varies with the batch.

The gap formula has a geometric interpretation. For a nondegenerate triangle with inradius $r$ and circumradius $R$,
```math
 \frac{S-H}{S}=\frac{4R}{4R+r}.
```
Indeed, Heron's identity gives $`a_1a_2a_3=r^2 S`$. Expanding $`\prod_i(S-a_i)=4RrS`$ now gives $`\sum_{i\lt j}a_i a_j=r^2+4Rr`$. Substitute into $H$. Equivalently, the departure from the largest fractional gap is measured exactly by
```math
 \frac S H-9=\sum_{i\lt j}\frac{(a_i-a_j)^2}{a_i a_j}.
```
This equality also proves the $8/9$ statement directly.

### What is being used

The distinction between the two conversion directions is familiar from [Christandl, Vrana and Zuiddam on tensor irreversibility](https://pure.uva.nl/ws/files/127089225/Barriers_for_Fast_Matrix_Multiplication_from_Irreversibility.pdf#page=11). The expression $S-H$ already appears as a [spectral lower bound in the tripod principle](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/boundary.tex#L15-L24). We give an operational derivation of this value as the best return from the ABC label, allowing any allocation among the three edges. It uses the [exact rectangular matrix multiplication theorem](https://github.com/openai/math/blob/main/lean/docs/107.md#scope). The unit triangle also follows from the square exponent $9/4$.

The [forward ATG result](cost.md) covers a particular two-error approximation model. Here the question in both directions concerns exact local maps. A limit at fixed dimensions is addressed separately below. We make no reverse claim under arbitrary small errors in growing dimensions.

## Why putting the label together costs the semiperimeter

Let $`b=\log_2 Q`$ for a common label with $Q$ possible values. Write $`u_i=\log_2 m_i`$ for the capacities of the starting wires. Across the cut separating station $i$ from the other two, the matrix rank of the common label is $Q$, while the wire product has rank $`m_jm_k`$. Thus $`u_j+u_k\ge b`$. Multiply by $`a_i`$ and sum to obtain $`\sum_i d_i u_i\ge Sb`$. The cut ranks of a nonzero auxiliary tensor multiply both sides and cancel. The inequality persists under limits at fixed dimensions because matrix rank cannot increase in a limit of bounded-rank matrices.

The [integer extraction](cost.md#3-reaching-the-rate-with-three-wires) has $`u_i=b/2+O(\sqrt b)`$ on all three edges. For general $Q$, round the number of eight-valued labels up to $`\lceil b/3\rceil`$ and discard unused entries. For a strictly nondegenerate triangle, all $`a_i`$ are positive. Reaching the lower bound to within $o(b)$ then forces all three cut inequalities to have slack $o(b)$ and hence each $`u_i=b/2+o(b)`$.

## Optimizing the return

Use the [rank calculation below](#why-the-exponent-applies-to-exact-local-maps). For output rates $`v_i`$ in bits of wire capacity **per common bit**, the closed achievable region is
```math
 v_i\ge0,\qquad \Omega(v)\le 1 .
```
Indeed, if $`\Omega(v)<1`$, wires of dimensions $`\lfloor 2^{b v_i}\rfloor`$ have rank at most $2^b$ for all sufficiently large integer $b$. For $`\Omega(v)=1`$ first multiply the desired rates by $`1-\epsilon`$, then let $`\epsilon`$ decrease to zero along successively larger batches. This realizes the boundary as a limit. A noninteger $b$ can be rounded down for this construction. The converse follows from the rank formula, with a finite-size argument below that also covers an auxiliary tensor.

For $`q_i\ge0`$, $`\sum_i q_i=1`$, define
```math
 f_i(q)=(1-q_j)(1-q_k)\qquad (\{i,j,k\}=\{1,2,3\}).
```
Every achievable vector is bounded coordinatewise by some $f(q)$, and each $f(q)$ is on the boundary. To see this, sort $v$ into $`x\ge y\ge z`$. If $x>0$, increase $z$ to $xy/(x+y)$ whenever it is smaller. This leaves $`\Omega`$ unchanged. When $y=0$ the unit rate on the biggest edge gives the required bound directly. Otherwise the three new entries $`w_i`$ are positive with reciprocals satisfying the triangle inequalities. With $`Z=\sum_i1/w_i`$ set $`q_i=1-2/(Zw_i)`$. These numbers are nonnegative and sum to one. The rectangular formula simplifies to
```math
 \Omega(w)=w_1w_2w_3 Z^2/4,\qquad w_i=\Omega(w) f_i(q).
```
Conversely for $w=f(q)$ the reciprocals are proportional to $`1-q_i`$ when all entries are positive. Substitution gives $`\Omega(w)=1`$. A simplex vertex gives a single unit wire. The zero vector is covered as well.

Since $`f_j+f_k=1-q_i^2`$, the optimization is now elementary.
```math
 \sum_i d_i f_i(q)=S-\sum_i a_i q_i^2,\qquad
 \min_q\sum_i a_i q_i^2=H.
```
For positive arms this follows from Cauchy–Schwarz, with the unique optimum $`q_i=H/a_i`$. More precisely,
```math
 S-H-\sum_i d_i f_i(q)=\sum_i a_i(q_i-H/a_i)^2 .
```
Thus a nearly optimal choice has a quantitative constraint on its split. If an arm vanishes, placing the entire weight on it gives zero deficit and recovers a wire on a longest edge. Equality of weighted lengths on a line does not require restoration of the original wire dimensions.

## Can a borrowed tensor close the gap?

Suppose a nonzero finite tensor $C$ accompanies the shared label and must be returned as a separate factor alongside the output wires. Repeat the conversion $k$ times with fresh labels, passing the same $C$ from one step to the next. Contract it at the end against a product of covectors that gives a nonzero scalar. The input rank is at most $`Q^k\,\mathrm{rank}(C)`$, so
```math
 R(m_1^k,m_2^k,m_3^k)\le Q^k\,\mathrm{rank}(C).
```
Take logarithms, divide by $k$ and let $k$ tend to infinity at these **fixed** dimensions. The result is
```math
 \Omega(\log_2 m_1,\log_2 m_2,\log_2 m_3)\le \log_2 Q.
```
This holds for each batch, so even a different finite catalyst for every batch cannot help.

This converse also holds if the exact output with its catalyst is only a limit of local images at each fixed format. At fixed $k$, successive approximations still put the repeated output in the closure of tensors of rank at most $`Q^k\,\mathrm{rank}(C)`$. One may take the limits one step at a time, holding all later maps fixed when approximating an earlier step. If $T$ in a fixed $D$-dimensional tensor space is a limit of tensors of rank at most $r$, then
```math
 \mathrm{rank}(T^{\otimes j})\le \binom{D+j-1}{j}r^j .
```
Indeed the span of those $j$-th powers is closed and lies in the symmetric power, so a basis of that size suffices. Apply this to the repeated wire output, first letting $j$ tend to infinity and only then $k$. This is the [fixed-format span argument](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/consequences.tex#L19-L29).

## Why the exponent applies to exact local maps

Let $`R(m_1,m_2,m_3)`$ denote ordinary complex tensor rank of the three pairwise wires of dimensions $`m_i`$. Grouping the two local indices at each station gives the trilinear form $`\sum_{i,j,k} X_{ij}Y_{jk}Z_{ki}`$ of rectangular matrix multiplication. A shared label with $Q$ values can produce this tensor by one linear map at each site exactly when $`R\le Q`$. Each label contributes one simple tensor, and conversely the columns of the three maps can be chosen from any rank decomposition, padding with zeros.

For nonnegative rates $`r_i`$, write $`\Omega(r)`$ for the [formal circuit exponent](https://github.com/openai/math/blob/main/lean/OAI/LinearAlgebra/SpectralBooks/ArithmeticExponent.lean#L22-L30). With $`x\ge y\ge z`$ the sorted rates, the [rectangular exponent theorem](https://github.com/openai/math/blob/main/lean/OAI/LinearAlgebra/SpectralBooks/ExactExponent.lean#L48-L61) gives
```math
 \Omega(r)=x+y+\frac{\max(0,(x+y)z-xy)^2}{4xyz},
```
with the fraction defined as zero when $z=0$. The [model](https://github.com/openai/math/blob/main/lean/docs/107.md#scope) counts additions, subtractions and multiplications in division-free programs. We need the following consequence for **exact rank**.
```math
 \lim_{n\to\infty}\frac{1}{n}\log_2 R(m_1(n),m_2(n),m_3(n))=\Omega(r)
 \quad\text{if}\quad \log_2 m_i(n)=nr_i+o(n).
```

First use $`m_i(n)=\lceil 2^{nr_i}\rceil`$ and denote the rank by $`R_n`$. The [circuit-to-rank bound](https://github.com/openai/math/blob/main/lean/OAI/LinearAlgebra/SpectralBooks/ArithmeticExponent.lean#L52-L82) gives $`R_n\le C_\epsilon 2^{n(\Omega(r)+\epsilon)}`$ for every $`\epsilon>0`$. Indeed, retain the terms of bidegree $(1,1)$ in the two input matrices. Each multiplication introduces at most two new products of linear forms, one in each input. All other contributions to that bidegree are linear combinations of earlier ones.

Conversely fix $`n\ge1`$ and a decomposition with $`R_n`$ terms. Its bilinear algorithm applies two linear maps, multiplies coordinates pairwise and applies one output map. All map dimensions are at most $`R_n`$ because each one-site flattening has full row rank. Its rows have disjoint nonempty supports. Taking $k$ tensor copies multiplies matrices with wire dimensions $`m_i(n)^k`$. Apply each tensor power of a linear map one coordinate at a time. Each of its $k$ stages uses at most $`R_n^{k-1}`$ applications of the fixed map, so the whole program costs $`O_n((k+1)R_n^k)`$, including the coordinate products. For each integer $`N\ge2`$ take $`k=\lceil(\log_2 N)/n\rceil`$. Zero padding covers all dimensions $`\lceil N^{r_i}\rceil`$. Absorb the logarithmic factor into arbitrarily small exponent slack to get $`\Omega(r)\le(\log_2 R_n)/n`$ for every $n$.

Finally, for two positive integer dimension triples $u,v$, partition each index of size $`u_i`$ into blocks of size at most $`v_i`$. Summing the resulting padded subtensors gives
```math
 R(u)\le R(v)\prod_{i=1}^3\lceil u_i/v_i\rceil.
```
For two sequences with the same limiting rates the factor in either direction is $2^{o(n)}$. This covers floors, arbitrary subexponential rounding and zero rates.

## Consequences for the branch records

For the [overlapping controls](overlap.md) take the optimal deterministic summary of $8^k$ labels. Batch independent repetitions of this experiment, each with its own controls. At unit separation the best forward length is $9k/2$ per repetition and the best return is $4k$. Two independently movable slots have $k=2$, so the limiting cost goes from nine units to eight. If the two always move together, $k=0$ and no wire is needed for this sign correction. The zero-cost case has no recovery fraction.

As a different question, suppose we want to regenerate **the very capacities** used in an optimal nondegenerate forward conversion. They are each $b/2+o(b)$. The rank formula then demands $(9/8)b+o(b)$ common bits, independent of the side lengths. An extra common label of asymptotic rate $1/8$ per original bit is both necessary and sufficient if it may be consumed. The catalyst argument explains why merely borrowing a label cannot supply this difference.

Run **python3 -I -B metric/check_return.py** for [rational checks](check_return.py) and [results](return_results.txt). The asymptotic exponents rely on the cited theorem.
