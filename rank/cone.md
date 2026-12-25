# Saturation on a cone of fixed opening angle

[Exact rank computation](cone.py) · [Output](cone_results.txt) · [Weighted reduction](offset.md)

Take the same matrix $M=M(x,n,z)$ at $X=I$, $E=\operatorname{diag}(1/2,1,2)$ as in the [bounded-offset calculation](oblique.md). Put $r=\sqrt{x^2+z^2}$. For some constant $\eta>0$ and uniformly for $n\ge1$ and $0\le r\le\eta n$,
```math
 \boxed{\displaystyle \sup_{u\ne0}\frac{\|u\|}{\|Mu\|}
 \asymp \frac{n^5}{1+n^3\min(r,1)}.}
```
Thus the quadratic growth at a transverse offset of one persists out to a fixed fraction of the axial frequency. The argument does not give a numerical aperture or a conclusion on all directions.

The [global calculation](directions.md) uses these degree bounds to handle every other direction at this background.

## Two global degree bounds

Let $P_s$ be the vector of all minors of size $s$. We first certify bounds on the **total** degree in $x,n,z$,
```math
 \deg P_{36}\le39,\qquad \deg P_{35}\le41.
```
For given real $a,b$, consider $H(t)=t^4 M(a/t,1/t,b/t)$. This is a matrix polynomial. Let $R$ be the rank of multiplication by $H$ modulo $t^6$, as a linear map over the reals from dimension 216 to dimension 300.

If a minor of size $s$ of $M(a/t,1/t,b/t)$ has highest power $d$ of $1/t$, the corresponding submatrix of $H$ has determinant vanishing to order $4s-d$. Its rank modulo $t^6$ is at least $6s-(4s-d)$. Indeed, over the power series ring one can pivot on an entry of least order, which divides every other entry, clear its column and row, and continue. The invertible operations remain invertible after truncation. The resulting diagonal orders $h_i$ sum to $4s-d$ and contribute ranks $\max(6-h_i,0)$. The submatrix map factors through the full map by inclusion and projection. Hence $d\le R-2s$.

The [integer computation](cone.py) verifies $R\le111$ for all nonnegative integer pairs with $a+b\le40$. It also verifies that each individual sign change of $a$ or $b$ acts by fixed signed row and column permutations, by matching all monomial coefficients after exchanging sectors. Signs are found by assigning one variable per row and column, then checking their required pairwise products on a bipartite graph. Thus the same bound holds for $|a|+|b|\le40$ on the integer lattice.

Why is this enough? The sum of the largest 36 row degrees is 78. In particular each homogeneous part of any such minor, evaluated at $(a,1,b)$, is a polynomial in $a,b$ of total degree at most 78. For degrees above the claimed bounds it vanishes on the stated lattice diamond. Write $s_0,s_1,\ldots=0,1,-1,2,-2,\ldots$. The diamond contains every $(s_i,s_j)$ for $i+j\le78$, since $|s_i|+|s_j|=\lceil i/2\rceil+\lceil j/2\rceil\le40$. The polynomials
```math
 \prod_{\ell\lt i}(a-s_\ell)\prod_{m\lt j}(b-s_m),\qquad i+j\le78,
```
form a basis with triangular evaluation matrix and nonzero diagonal on these nodes. Hence the homogeneous parts vanish identically after evaluation, and therefore before evaluation as well by homogeneity.

## Leading growth at fixed transverse offsets

For $r\ge1$ fixed and $n\to\infty$ we claim
```math
 \|P_{36}\|\asymp n^{35}r^4,\qquad
 \|P_{35}\|\asymp n^{37}r^4
```
with comparison constants independent of the fixed offsets. To see the first claim, use $B=W t^4 M T D^{-1}$ from the [weighted reduction](offset.md), with $t=1/n$. For all sufficiently large $n$ depending on $r$, that proof with $L=1$ bounds $B$ and bounds its smallest singular value below by a positive constant. Its four exceptional rows remain independent in every subsequential limit by the two invertible diagonal blocks in that calculation. Thus some 36-row minor of $B$ containing all four of those rows is bounded away from zero in absolute value, uniformly. Otherwise pass to a limit in which the four independent rows cannot be completed to a basis, contradicting full column rank.

Returning to $M$ multiplies these determinants by
```math
 t^{-144}\det(D)\det(T)^{-1} r^4 t^{-2}
 = n^{35}r^4.
```
Here $\sum_k p_k=111$, $\det T=1$ and the four factors of $W^{-1}$ are $r,r,r/t,r/t$. All other minors get at most this amplification. This proves the first claim. By singular value decomposition,
```math
 \frac{\|P_{35}\|^2}{\|P_{36}\|^2}=\sum_{j=1}^{36}\sigma_j(M)^{-2}.
```
Indeed the squared norms are the elementary symmetric functions of the squared singular values by Cauchy–Binet. The [quadratic estimate](offset.md) now proves the second claim.

## From fixed offsets to a cone

For either vector let $d$ be 35 or 37 respectively. The bound at every fixed offset with $r\ge1$ forces the degree in $n$ to be at most $d$, since any higher coefficient would vanish on an open set. Taking limits of $n^{-d}P_s$ gives a leading coefficient vector of norm comparable to $r^4$ throughout $r\ge1$. By the total-degree bound $d+4$, the coefficient of $n^{d-j}$ is a polynomial of degree at most $4+j$ in $x,z$. The combined lower terms therefore have norm at most
```math
 C n^d r^4 \sum_{j=1}^{d}(r/n)^j.
```
Choose $\eta>0$ so small that this is at most half the lower estimate for the leading term whenever $1\le r\le\eta n$. Both comparisons hold on the whole indicated region, and their ratio proves quadratic growth there since the square root of the sum of 36 inverse squares lies between the reciprocal of the least singular value and six times that reciprocal. The [bounded-offset theorem](oblique.md) covers $r\le1$.
