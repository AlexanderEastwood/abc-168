# Which five launch velocities test every direction?

**Five is exactly enough** for the pointwise algebra in the [split-trip clock experiment](routeclock.md). There is a test on the proposed velocities alone. It uses a classical polynomial called the *pentad*. We find a role for it in checking the geometry of a detector.

For example use the signed cube from the [ABC spinor directions](spinrays.md). Launch a lab at the starting direction, then one after each letter of **AABC**. Make the second launch at a different speed from the other four. Any two distinct positive speeds below light speed work. At one fixed speed we need [a different schedule](launchcube.md).

## 1. The question at one event

Let $V$ be real four-space with Lorentzian metric $g$ of signature $(-,+,+,+)$. A velocity is a future timelike ray, represented by any positive multiple $u$ of the unit velocity. At a point we know

```math
 Q(u)=w\wedge u\wedge T u=0
```

for the chosen velocities. Here $w$ is an unknown vector and $T$ is an unknown $g$-self-adjoint endomorphism. In the clock problem these are the gradient and raised Hessian of the logarithmic scale. Their values are freely prescribable at a single point by a smooth function in normal coordinates. Call the list **complete** if the tests imply $Q(u)=0$ for every $u$, for every possible $w,T$.

For $w=0$ nothing needs proving. Otherwise the full condition is equivalent to

```math
 T=cI+d\,w\otimes g(w,\cdot).
```

Indeed the wedge identity at $u+w$ and $u$ gives $Tw$ parallel to $w$. On the quotient by its line every vector is an eigenvector, so the quotient map is scalar. Then $T-cI$ has image in the line of $w$, and self-adjointness gives the formula. This includes null $w$.

Four fixed tests cannot suffice. Choose $w$ along one of them. Each remaining test imposes **at most two** scalar equations, since it either imposes no condition or restricts $Tu$ to a plane. The ten-dimensional space of self-adjoint operators retains dimension at least four, whereas the required subspace has dimension two. This lower bound concerns tests fixed before $w$ is known, at a single event. It need not apply to adaptive data or to an inference that uses transport at neighboring events.

## 2. The exact criterion

Write $`G_{ij}=g(u_i,u_j)`$ for five representatives. For each permutation $`\pi`$ of five indices set $`\pi(6)=\pi(1)`$ in the cyclic product. Define

```math
 P(G)=\frac1{10}\sum_{\pi\in S_5}
 \mathrm{sgn}(\pi)\prod_{j=1}^5 G_{\pi(j),\pi(j+1)} .
```

This has twelve terms because rotating or reversing an ordering of five symbols preserves its parity. It is the [pentad of factor analysis, Drton, Sturmfels and Sullivant, Example 3](https://arxiv.org/pdf/math/0509390#page=7), with the five-vertex cycles described in their Example 12. We use a Lorentz Gram matrix. No probabilistic model for its entries is assumed.

**Theorem.** Five future timelike rays are complete if and only if

1. every four are linearly independent, and
2. $`P(G)\ne0`$.

The result is independent of ordering, frame and separate normalizations. In particular, multiplying the representatives by $`s_i`$ multiplies the pentad by $`\prod_i s_i^2`$.

If four lie in a proper subspace, take a nonzero normal $n$ to them and $`T=n\otimes g(n,\cdot)`$. Put $w$ along the fifth launch. All five tests vanish but the claimed form fails, because $n$ is spacelike and $w$ timelike. Hence we may assume every four are independent.

## 3. A gradient along a launch

First take $`w=u_5`$, rescaling if necessary. Write $`r_i=G_{i5}`$ for $`i\le4`$. These entries are all nonzero. No condition on $`Tu_5`$ is available. On the other four basis vectors the tests give

```math
 Tu_i=a_i u_i+b_i w,\qquad
 (a_i-a_j)G_{ij}=b_j r_i-b_i r_j.
```

The second equation is precisely self-adjointness. It says $`(a_i-a_j)G_{ij}/(r_i r_j)`$ is the difference of the two values $`b_j/r_j`$ and $`b_i/r_i`$. Such values exist exactly when the differences sum to zero around every triangle containing vertex 1. Indeed one can first assign the value at 1 and then use its three edges.

Subtract a common constant so $`a_4=0`$. After clearing denominators the three equations are

```math
 (a_i-a_j)G_{ij}r_k+
 (a_j-a_k)G_{jk}r_i+
 (a_k-a_i)G_{ki}r_j=0
```

for triples $123,124,134$. Their determinant in $`a_1,a_2,a_3`$ is $`-r_1P(G)`$ by expansion. For $P(G)=0$ there exists a nonconstant solution for the $`a_i`$ and the corresponding $`b_i`$ define a self-adjoint map on this basis. It fails the full condition since the coefficients $`a_i`$ are uniquely determined on the four basis rays and are unequal. For $`P(G)\ne0`$ the $`a_i`$ must be constant and the asserted full condition follows. Relabeling covers any gradient along a launch.

## 4. Every other gradient

For $`w\ne0`$ parallel to none of the launches, all five images have the form above, now with $`r_i=g(w,u_i)`$ possibly zero. Set $`a_5=0`$ by subtracting a scalar operator. The antisymmetric matrix $`B_{ij}=(a_i-a_j)G_{ij}=r_i b_j-b_i r_j`$ has rank at most two. For each increasing quadruple its four-index Pfaffian vanishes,

```math
 B_{ij}B_{kl}-B_{ik}B_{jl}+B_{il}B_{jk}=0 .
```

These five quadratic equations are linear in the six products $`a_i a_j`$ with $`1\le i\lt j\le4`$. Order rows and columns lexicographically. Two elementary identities finish the argument.

* The vector of six ones belongs to the kernel, by taking $`a_1=a_2=a_3=a_4=1`$.
* Deleting the last column gives determinant $-P(G)^2$.

For the second identity one can form each column by evaluating the five Pfaffians with just that pair of $a$ entries equal to one, the others zero. No squares occur. The [exact check](check_fiveclock.py) expands this determinant and the one in Section 3 in **ten indeterminates**, comparing every monomial with the cyclic formula.

If $`P(G)\ne0`$, all six products therefore agree. If their value is nonzero the first four $`a_i`$ are identical. Otherwise at most one of the first four is nonzero, and $`a_5=0`$. In both cases four $`a_i`$ are equal. Those four velocities span $V$, so after subtracting their common scalar the image lies in the line of $w$. This proves sufficiency and completes the theorem.

## 5. A four-move realization

Use the [signed slope encoding](spinrays.md#6-a-different-encoding-that-uses-proper-rotations), assigning $+++,+--,-+-,--+$ respectively to $`0,1,2,\infty`$ before the sign change. The sign is toggled by B. Starting with the pair $(1,3)$ the five launch vectors in a $g$-orthonormal frame are the rows of

```math
 \begin{pmatrix}
 t& 1& 1& 1\\
 h&-1& 1&-1\\
 t& 1&-1&-1\\
 t&-1&-1&-1\\
 t& 1& 1&-1
 \end{pmatrix},\qquad
 t,h>\sqrt3.
```

Here $h$ is just the second time component. The two speeds in units of light speed are $`\sqrt3/t`$ and $`\sqrt3/h`$. The five four-row determinants in lexicographic order and the pentad are

```math
 (8t,-4(h+t),-8t,8t,4(h-t)),\qquad P=16t^2(t^2-h^2).
```

Thus any $`h\ne t`$ works. Under the convention of at most one launch at each prefix including the start, the four moves are minimal. Near equality of the two speeds the nonzero determinants may be arbitrarily small. Exact sufficiency gives no uniform noise tolerance in that limit.

Applied at every event, the five launches give the [same clock conclusion](routeclock.md#4-the-gravitational-implication) as the six-velocity construction under its hypotheses, including optimality and composition on all short subintervals, the real Einstein branch, invertible curvature operator and nonzero Weyl curvature on a dense set. This calculation concerns a conditional identification of the clock up to constant scale. Neither the detector rule nor the field equations follow from five arithmetic labels.

See the [recorded results](fiveclock_results.txt) for the two determinant identities and the symbolic speed check.
