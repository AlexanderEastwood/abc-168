# How much perfect transmission can a decoder leave in the channel?

Consider **any** fixed finite-dimensional quantum channel $N$ including all available records and any fixed encoding. Let $R$ range over all quantum channels from the resulting output to the original input space. Define

```math
 \epsilon(N)=\min_R\sup_{\rho_{AS}}
 \tfrac12\|((RN)\otimes\mathrm{id}_S)(\rho_{AS})-\rho_{AS}\|_1
```

with an untouched reference $S$. For any such channel $C$ from $A$ to itself let $w(C)$ be the largest $`\lambda`$ such that

```math
 C=\lambda\,\mathrm{id}+(1-\lambda)D
```

for some channel $D$. This is a decomposition of the resulting channel. A decoder need not receive a flag telling it when the identity occurred.

**Theorem.** For Kraus matrices $`K_j`$ of $N$, $`D_l`$ of $R$, write

```math
 P(R,\tau)=\sum_{jl}|\mathrm{tr}(\tau D_lK_j)|^2
```

for the probability of passing the projection back onto a purification of the input density $`\tau`$. Then

```math
 \boxed{1-\epsilon(N)
 =\max_R w(RN)
 =\min_{\tau}\max_R P(R,\tau)
 =\max_R\min_{\tau}P(R,\tau).}
```

The equality between optimal normalized diamond error and optimal worst-input entanglement infidelity is known. See [Dario Picozzi, equation (3)](https://arxiv.org/pdf/2611.07344#page=2), which also covers certain nonconvex decoder families. Here we exhibit the identity weight and a single adverse input for the unrestricted problem. We make no priority claim.

## 1. A minimax proof

Write $`J(C)=\sum_i |C_i\rangle\rangle\langle\langle C_i|`$ for the Choi matrix, using unnormalized vectorization of the Kraus matrices. The condition $`w(C)\ge\lambda`$ for $`0\le\lambda\le1`$ is exactly

```math
 J(C)\succeq\lambda |I\rangle\rangle\langle\langle I|.
```

Indeed the positive difference represents a completely positive map with total effect $`(1-\lambda)I`$. Test the inequality on vectorized matrices $`X^\dagger`$. When $`\mathrm{tr}(X)=0`$ the right side contributes zero. Otherwise rescale to trace one. With $C=RN$ this proves

```math
 w(RN)=\inf_{\mathrm{tr}X=1} P(R,X),
```

using the same formula on **arbitrary complex matrices** $X$. This infimum lies in $[0,1]$ by nonnegativity and the restriction to density matrices.

The function is continuous, affine in the Choi matrix of the recovery and convex quadratic in $X$ viewed over the reals. The recovery set is compact convex. [Sion’s minimax theorem, corollary on page 174](https://msp.org/pjm/1958/8-1/pjm-v8-n1-p14-p.pdf#page=5) with one compact side therefore gives

```math
 \max_R w(RN)=\inf_{\mathrm{tr}X=1}\max_R P(R,X).
```

Write $`X=t\tau U`$ by polar decomposition with $`t=\|X\|_1\ge1`$, $`\tau`$ a density and $U$ unitary, extending across the null space. Appending $U$ to the recovery is a bijection on channels. Hence

```math
 \max_R P(R,X)=t^2\max_R P(R,\tau).
```

So the infimum equals the minimum over densities. The same minimax argument now interchanges the two extrema over densities and recoveries. Finally the identity component bounds the error from above by one minus its weight. Projection onto the purification of the minimizing density bounds the error from below by one minus that same weight against every recovery. This proves the result.

The two ingredients are convex mixing of permitted decoders and the ability to append any output unitary. The conclusion about identity weight need not apply if these fail. For example the sole permitted recovery could be no operation. An arbitrarily small nontrivial unitary rotation has pure Choi support different from the identity, hence weight zero even though its operational error can be arbitrarily small.

## 2. Independent devices and a shared choice

For **arbitrary** independent channels $`N_i`$, even allowing joint recovery and entangled inputs,

```math
 1-\epsilon\left(\bigotimes_i N_i\right)
 =\prod_i(1-\epsilon(N_i)).
```

Separate recoveries multiply the identity components. Conversely take the product of the minimizing purifications in Section 1. The [positive product test argument](sharednoise.md#3-why-independent-factors-multiply) of [Molina and Watrous](https://arxiv.org/pdf/1104.1140#page=8) gives an upper bound on the pass probability equal to the product of the individual optima. In detail, maximizing each pass probability is a semidefinite program with positive payoff matrix $`Q_i`$ on the recovery Choi matrix and dual $`I\otimes H_i\succeq Q_i`$ minimizing $`\mathrm{tr}H_i`$. Strictly feasible primal and dual points exist. Since $`H_i\succeq0`$ and the payoff matrices tensor up to reordering, the tensor product of dual bounds is feasible for the joint recovery. Failure of the product projection certifies the stated operational error.

This does not apply if one hidden choice is reused across slots. See [the shared-rotation calculation](collective.md) for such examples. Neither the decomposition nor the product law specifies dynamics for a detector or spacetime.

## 3. A nonunital example

Take the qubit amplitude damping channel with Kraus matrices $`\mathrm{diag}(1,t)`$ and $`\sqrt{1-t^2}|0\rangle\langle1|`$ at $t=35/64$. Recover by damping in the other direction with matrices $`\mathrm{diag}(r,1)`$ and $`\sqrt{1-r^2}|1\rangle\langle0|`$ at $r=4/5$. On the two equal-index basis vectors of the Choi matrix the block is

```math
 \begin{pmatrix}r^2&rt\\rt&t^2+(1-r^2)(1-t^2)\end{pmatrix}.
```

The rest is a nonnegative diagonal block. Subtracting $319/625$ from every entry of the displayed block leaves a positive semidefinite matrix of rank one, so at least that much identity weight is possible.

For the converse take $`\tau=\mathrm{diag}(a,b)`$ with $a=9/25$ and $b=16/25$. For any recovery put $`x^2=\sum_l |(D_l)_{00}|^2`$. The column norms of the Kraus list and the triangle inequality give

```math
 P(R,\tau)\le (ax+bt)^2+b^2(1-t^2)(1-x^2)
 =\frac{319}{625}-\frac{63}{400}(x-4/5)^2.
```

This proves optimal error $306/625$. Two independent devices give $1-(319/625)^2$. The [exact checks](check_identityweight.py) reproduce these [certificates](identityweight_results.txt).
