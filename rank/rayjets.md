# Two exceptional rays have a whole interval of limiting constants

[Exact calculation](extremes.py) · [Output](extremes_results.txt) · [Degree method](cone.md)

Use the same Euclidean conventions for the $50\times36$ slice matrix $M$ at $X=I$, $E=\operatorname{diag}(1/2,1,2)$. Write $\kappa=1/\sigma_{\min}(M)$ for its inverse norm. Near the two nonaxial directions at which the leading Gram coefficients vanish, the exponent stays two. The leading constant depends on the approach. With $n\to+\infty$ and $U,V\to0$, the set of all limits of $\kappa^2/n^4$ is exactly the indicated interval.

| Wave vector | Lower endpoint | Upper endpoint |
|---|---:|---:|
| $(\sqrt{10}\,n(1+U),n,nV)$ | $25168/19845$ | $163592/14175$ |
| $(\sqrt5\,n(1+U),nV,n)$ | $160/147$ | $610/147$ |

Both intervals persist on every full-rank frequency lattice. The denominators use the displayed coordinate $n$. On each exact ray the upper endpoint applies. Reflections give the other sign choices.

## Three characteristic coefficients

Clear the common denominator $d=48$ from $M$. For $s=36,35,34$ let $B_s$ be the sum of squares of all minors of size $s$ of $dM$. Equivalently these are the first three coefficients from the constant term up in the characteristic polynomial of $(dM)^\mathsf{T}(dM)$, after multiplying by signs $+,-,+$ respectively. Their total degrees are bounded by $D_s=78,82,84$.

For the first two bounds use [the six-term rank test](cone.md). For the third apply the same test modulo $t^5$. The maximum rank at the 861 interpolation nodes is 76. If a minor of size 34 has degree $m$ along the ray, its order of vanishing after multiplying each column by $t^4$ gives $5\cdot34-(4\cdot34-m)\le76$, hence degree at most 42 before squaring. The [signed interpolation grid](extremes.md#reducing-to-three-gram-coefficients) suffices by the prior row-degree bound 78. Each $B_s$ is even in each component. The script verifies the two transverse reflections coefficient by coefficient. Simultaneous negation swaps the two 18-column sectors, swaps the matching canonical and frame rows and negates the reality and differential gauge rows. All these operations preserve sums of squares of minors.

## Local calculation

For either chart put $q=10$ or $5$ respectively and set $t=1/n$. In that chart
```math
 H_s(U,V,t)=t^{D_s}B_s(k)
```
is a polynomial even in $V$ and $t$. Its first nonzero homogeneous part $J_s$ has degree four. All six coefficients in the following basis are strictly positive.
```math
 U^4,\quad U^2V^2,\quad V^4,\quad U^2t^2,\quad V^2t^2,\quad t^4.
```

Here is how the [exact check](extremes.py) proves this. Substitute $U=At$, $V=Bt$ at the six pairs
```math
 (A,B)=(0,0),(1,0),(0,1),(2,0),(0,2),(1,1).
```
Evaluate each $B_s$ on these paths for integers $n=1,\ldots,85$. This is a polynomial in $n$ of degree at most $D_s$. With $m=D_s-4$, its forward difference of order $m+1$ has degree at most three and vanishes at four consecutive points. Hence the original polynomial in $n$ has degree at most $m$. Dividing its order-$`m`$ difference by $m!$ gives the coefficient of $n^m$. These tests detect all homogeneous parts of $H_s$ through degree four. Indeed, evaluated at $(A,B,1)$ an even-degree part is a polynomial of degree at most two in $A^2,B^2$, recovered uniquely from the six nodes. An odd-degree part of degree at most three is $A$ times an affine polynomial in $A^2,B^2$, determined by the three noncollinear nodes with $A\ne0$ in squared coordinates.

To make the evaluations exact, replace each entry $a+b\sqrt q$ by the matrix with rows $(a,qb),(b,a)$. Represent the original transpose separately before multiplying. The resulting characteristic polynomial is the product of the two conjugate characteristic polynomials. They agree by reflection in the first component. Extract the first three coefficients from this square using the positive square root of its constant coefficient, positive by full column rank.

## From sums of squares to the operator norm

Put $h=\sqrt{U^2+V^2+t^2}$. Positivity gives $J_s\asymp h^4$, hence $H_s=J_s(1+O(h))$ uniformly. If $\lambda_i$ are the inverse squared singular values of $M$, define
```math
 S=\sum_i\lambda_i=d^2 B_{35}/B_{36},\qquad
 T=\sum_{i\lt j}\lambda_i\lambda_j=d^4 B_{34}/B_{36}.
```
Thus $S\asymp n^4$ and $T=O(n^6)$. Since $S^2-2T=\sum_i\lambda_i^2\le S\max_i\lambda_i$, we get
```math
 \frac{\kappa^2}{n^4}=d^2\frac{J_{35}}{J_{36}}+O(h).
```
In particular the estimate is uniform through every angular transition sufficiently close to either ray.

The quartic quotient is a weighted mean of the six corresponding coefficient ratios. The check verifies the minimum at $V^4$, with the maximum shared by $U^4,U^2t^2,t^4$. This proves both endpoint bounds and gives the upper endpoint on the exact ray. For attainment even on any full-rank lattice, take any $a,b\ge0$ with $a^2+b^2=1$. Start with the displayed chart at $U=a/\sqrt n$, $V=b/\sqrt n$. Choose a lattice vector at bounded distance by rounding in any lattice basis. Redefine $n$ by its actual axial component, which changes by $O(1)$, and use the actual offsets. Then $\sqrt n(U,V,t)\to(a,b,0)$. By continuity along the quarter circle the limiting quartic quotients cover the entire interval.

## A uniform relative error

Suppose a closed cone avoids the three axes. Combine the estimates here with positivity of the leading parts of $B_{35},B_{36}$ away from the axes and these two special squared directions. Where that positivity is uniform we have $S\asymp \|k\|^4$ and $T=O(\|k\|^6)$ by the degree bound for $B_{34}$. Therefore throughout the closed cone
```math
 \kappa^2=d^2\frac{B_{35}}{B_{36}}\big(1+O(\|k\|^{-2})\big).
```
In particular the fixed-direction limit of $\kappa^2/\|k\|^4$ off the axes is continuous except at the two indicated squared directions. At each of these, approach along the $U$- and $V$-directions with $t$ taken to zero first. The two quartic coefficient ratios differ, and conversion from $n^4$ to $\|k\|^4$ multiplies both limits by the same factor $1/(q+1)^2$.
