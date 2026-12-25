# Sharp loss along five fixed rays

[Exact Taylor ranks](rayloss.py) · [Output](rayloss_results.txt) · [Smooth slice norm](smooth.md)

For the unscaled slice operator of the smooth proof let $M(n)$ be its doubled Fourier symbol at $X=I$, $E=\operatorname{diag}(d)$ and $k=n v$ for a fixed nonzero integer vector $v$. Use the torus of period $2\pi$. The rows have fixed normalizations independent of $n$, including the gradient of the clock with all three components. We use arbitrary input vectors to the linearized operator, with no constraints imposed in advance. Let $b$ denote the least nonnegative loss for the estimate on the two rays $k=\pm n v$, with $n$ ranging over positive integers.

| $d$ | $v$ | Successive rank increments | Sharp $b$ |
|---|---|---|---|
| $(1/2,1,2)$ | $(1,0,0)$ | 3, 6, 10, 21, 29, 34, 35, 36 | 3 |
| $(1/2,1,2)$ | $(1,1,0)$ | 3, 7, 12, 24, 30, 35, 36 | 2 |
| $(1/2,1,2)$ | $(1,2,3)$ | 3, 7, 12, 24, 30, 35, 36 | 2 |
| $(1/2,4,1/2)$ | $(0,1,0)$ | 3, 6, 10, 21, 26, 33, 36 | 2 |
| $(1/2,4,1/2)$ | $(1,0,0)$ | 3, 6, 10, 21, 29, 34, 35, 36 | 3 |

**Finite rank criterion.** Put $t=1/n$ and $A(t)=t^4 M(1/t)$. This is polynomial of degree at most four by the [spatial order bound](effective.md). Let $T_r$ map the first $r$ vector coefficients of $x(t)$ to the first $r$ coefficients of $A(t)x(t)$. With indices starting at zero its block $(i,j)$ is $A_{i-j}$, the coefficient of degree $i-j$ in $A$, interpreted as zero outside the range zero to four. Set $\operatorname{rank}T_0=0$.

Deleting the first 36 columns from $T_r$ gives $T_{r-1}$ with zero rows added above it. Thus $\operatorname{rank}T_r-\operatorname{rank}T_{r-1}=36$ precisely when every kernel vector has $x_0=0$. At the first such $r$ the projection onto $x_0$ factors through $T_r$ by finite-dimensional linear algebra. Take a matrix of blocks $[B_0,\ldots,B_{r-1}]$ representing the factor map. Its product with $T_r$ is $[I,0,\ldots,0]$. Reversing the coefficients then gives

```math
 \left(\sum_{i=0}^{r-1} t^{r-1-i} B_i\right) A(t)
   = t^{r-1}I+O(t^r).
```

Indeed the coefficient of $t^{r-1-j}$ is precisely the block in column $j$ of the product. The left factor is bounded, so $\|A(t)u\|\ge c t^{r-1}\|u\|$ for sufficiently small positive $t$. Conversely the increment at $r-1$ is below 36 in these examples, giving a polynomial vector $x$ with $x_0\ne0$ and $A(t)x(t)=O(t^{r-1})$. This proves that the smallest singular value of $M(n)$ lies between positive multiples of $n^{5-r}$ at large $n$.

The [rank and gauge result](smooth.md) gives injectivity at the remaining finitely many frequencies. Conjugating and interchanging sectors pairs the opposite frequency without changing the norms. The weighted Fourier estimate on the two rays therefore has sharp loss $r-5$ in these examples. The constants need not be uniform as the direction or background varies. The [middle axis of a reciprocal triple](blockloss.md) requires five, including at the first background in this table.
