# Sharp constants for the best and worst conditioned waves

[Exact check](extremes.py) · [Results](extremes_results.txt) · [Narrow frequency windows](windows.md) · [Two exceptional rays](rayjets.md)

Use the Euclidean conventions of the [global theorem](directions.md) for the unscaled slice at $X=I$, $E=\operatorname{diag}(1/2,1,2)$, $N=\|k\|$, $\kappa=1/\sigma_{\min}(M(k))$. Over real waves, and also over the aligned integer lattice,
```math
 \liminf_{N\to\infty}\frac{\kappa(k)^4}{N^6}=\frac{1117316}{2139291},\qquad
 \limsup_{N\to\infty}\frac{\kappa(k)^2}{N^{10}}=\frac{72}{1225}.
```
Here a limit over waves allows arbitrary vectors in the domain of interest with lengths tending to infinity. The **lower** constant is the same for every full-rank frequency lattice. The **upper** constant can fall to zero on other lattices. Neither estimate concerns a moving background or a different norm on the residuals.

## Reducing to three Gram coefficients


Let $D,G,H$ be the sums of squares of minors of orders $36,35,34$ of $48M$. Their degrees are at most $78,82,84$. For the last claim, repeat the [cone rank test](cone.md) modulo the fifth power, using the same 861 nodes. The maximum rank is 76, so each minor has degree at most $76-34=42$ before squaring. More explicitly, a minor of degree $j$ along $(a,1,b)$ gives truncated rank at least $5\cdot34-(4\cdot34-j)=34+j$ by the power-series argument there. For interpolation we use the **signed** nodes. The sum of the largest 36 row degrees is 78, so every homogeneous part of every 34-minor has degree at most 78 before any reduction. Reflection symmetry transports the rank bound from the 861 nonnegative nodes to the full integer diamond $|a|+|b|\le40$. This includes a triangular grid of order 78 in the node order $0,1,-1,2,-2,\ldots$ of the cone proof. Thus all homogeneous parts above degree 42 vanish identically. Parity of the three Gram coefficients follows from the same signed permutations and simultaneous negation.

Let $T=48^2G/D$ and $S=48^4 H/D$. These are the first two elementary symmetric functions of the squared inverse singular values. Consequently
```math
 T-2S/T\le\kappa^2\le T
```
by bounding the sum of the squares of those values by $T\kappa^2$.

## The worst directions

By the [wave estimates](directions.md#reading-the-estimates-in-wave-coordinates), a sequence with $\kappa^2/N^{10}$ bounded away from zero must approach axis two, with $n=|k_2|\to\infty$ and bounded $(a,b)=n^3(k_1,k_3)$. Write $u=a^2$, $v=b^2$. After division by $n^{56}$ and $n^{66}$ respectively and by the corresponding positive axial leading coefficients, $D,G$ have the following limits as polynomials, with errors $O(n^{-2})$ uniformly on bounded sets.
```math
 \begin{aligned}
 D_* &=1+\frac{2079483}{30087968}u+\frac{1257501}{36320896}v+Q(u,v),\\
 G_* &=1+\frac{117279}{15043984}u+\frac{46065}{18160448}v .
 \end{aligned}
```
Here $Q$ is homogeneous quadratic with all three coefficients positive. These supports and signs follow immediately from the middle chart of the global proof with $x=u t^4$, $y=v t^4$, $t=n^{-2}$. The axial degrees of $D,G,H$ are $56,66,70$. In $H$ a term with transverse degree $j\ge1$ in squared coordinates scales at most as $n^{84-8j}$. For $j=1$ both possible coefficients at power 76 vanish. Hence $H=O(n^{74})$.

To check the linear coefficients and these two zeros, restrict to $k=(am,m,0)$ and $(0,m,am)$ in turn. Interpolate in $m^2$ and then $a^2$ at the squares of $0,\ldots,42$, sufficient by the degree bounds. The value at zero wave number is zero by rank 25. Extract the coefficient of $a^2$ from the terms of degrees $32,37,42$ in $m^2$ respectively. On the axis the ratio of leading coefficients of $48^2G$ and $D$ is $72/1225$. Thus $S/T^2=O(n^{-2})$ and
```math
 \frac{\kappa^2}{N^{10}}=\frac{72}{1225}\frac{G_*}{D_*}+O(n^{-2}).
```
Each linear coefficient of $G_*$ is strictly smaller. Therefore a sequence achieves the maximum limit exactly when $n\to\infty$ and $n^3(k_1,k_3)\to0$. Taking integer multiples of the second axis suffices.

**Two kinds of sharp lattice.** If a lattice meets this axis in a nonzero vector, its transverse projection is discrete. Complete a primitive vector on the axis to a lattice basis and project the other two independent directions. Hence the only limit values on this scale are zero and $72/1225$. If the lattice avoids the axis but still attains the upper constant as a limit, every value between these two occurs. Indeed pass to a subsequence with $\xi=n^3(k_1,k_3)\to0$ nonzero and $\xi/\|\xi\|\to w$. Multiplying the frequency by an integer $h$ multiplies $\xi$ by $h^4$. For any $z>0$ round $(z/\|\xi\|)^{1/4}$ to get $h^4\xi\to zw$. The profile above is continuous on this ray and tends to zero at infinity. A fixed off-axis lattice ray gives zero. The [category argument](typical.md) supplies many such lattices.

## The best directions

A sequence with bounded $\kappa^2/N^3$ must approach the third axis by the direction comparisons. Set $n=|k_3|$, $x=k_1^2/n^2$, $y=k_2^2/n^2$, $s=x+y$, $t=n^{-2}$. For $s\le t$ the ratio $F_{41}/F_{39}$ stays bounded below by a positive constant by comparison of the terms other than the quartic. Hence eventually $s>t$. For $s>t$ the ratio is comparable to
```math
 s+t/s+((225x-2y)/s)^2.
```
It must be $O(1/n)$. Thus $s\asymp1/n$ and $225x-2y=O(n^{-3/2})$. Passing to subsequences, $(k_1^2/n,k_2^2/n)\to (2r,225r)$ with $r>0$.

On substituting $k=(a m,b m,m^2)$ interpolate in $n=m^2$. A polynomial of degree $K$ in the three squared components has coefficient of $n^h$ of degree at most $2K-h$ in $a^2,b^2$. Indeed a monomial of transverse degree $j$ in squared coordinates scales at most as $n^{2K-j}$. Interpolate first in $m^2$ at the squares of $0,\ldots,84$. Then the triangular grid $a+b\le5$ suffices for the top six terms. The [exact check](extremes.py) gives the following consequences for bounded $a,b$ with $(a^2,b^2)\to(2r,225r)$.
* The coefficients of $D$ in degrees 75 through 78 and of $G$ in degrees 79 through 82 vanish identically.
* $H$ has vanishing coefficients above degree 80 and its degree-80 coefficient vanishes on this limiting line, giving $H=o(n^{80})$.
* $D/n^{74}$ tends to a positive multiple of $r^4$. The degree-78 coefficient of $G$ is nonnegative by the quartic factorization in the global proof. The degree-77 coefficient divided by the limiting denominator coefficient, multiplied by $48^2$, is
```math
 A r+B/r,\qquad A=108/49,\quad B=279329/4715172.
```
Therefore $S=o(n^6)$, so $\kappa^2/n^3=T/n^3+o(1)$ and the lower limit is at least $2\sqrt{AB}$. Since $N/n\to1$, the limit $4AB$ in the fourth-power formula occurs exactly when
```math
 (k_1^2/n,k_2^2/n)\to(2r_*,225r_*),\qquad
 (225k_1^2-2k_2^2)/\sqrt n\to0,\qquad r_*=\sqrt{B/A}.
```
Indeed $Ar+B/r$ has a unique minimum there. The extra contribution from degree 78 is $n(225a^2-2b^2)^2$ times a factor tending to a strictly positive number by the quartic factorization. This gives necessity on every convergent subsequence and sufficiency by substitution.

For example take integers $p,q$ from powers $p+q\sqrt2=(3+2\sqrt2)^j$ and use $k=(p,15q,\lfloor q^2/r_*+1/2\rfloor)$. The mismatch $225p^2-2(15q)^2$ stays at 225. On every other full-rank lattice the [window argument](windows.md) gives the same lower limit, even when the permitted lengths are restricted to intervals that widen arbitrarily slowly.
