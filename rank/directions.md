# Sharp global bounds on one anisotropic background

[Polynomial certificate](directions.py) · [Output](directions_results.txt) · [Slice convention](oblique.md) · [Degree bounds](cone.md)

Fix $X=I$, $E=\operatorname{diag}(1/2,1,2)$ and the [unscaled gauge-fixed slice matrix](smooth.md) $M(k)$ with 50 rows on 36 doubled components. All input components are free. Put $N=\|k\|_2\ge1$, and use Euclidean norms. There are constants $c,C>0$ such that for all real wave vectors in this range,
```math
 c N^{3/2}\le\kappa(k)=\sup_{u\ne0}\frac{\|u\|}{\|M(k)u\|}\le C N^5.
```
**Both powers are sharp, even on the integer lattice.** In particular the optimal spatial loss for this linear estimate on the aligned torus of period $2\pi$ is five on mean-zero fields. This follows by Fourier summation and testing individual modes, with opposite frequencies paired for real data. The [choice of period lattice](lattices.md) matters. On each fixed direction off the three axes the growth is quadratic. Allowing the direction to approach the third axis as frequency increases can improve that exponent to $3/2$. The middle axis gives the worst growth. These are properties of the chosen residual norms at one background. The result gives no optimal regularity threshold for nonlinear rigidity and no new physical degree of freedom.

## Recovering two scalar polynomials

Write $k=(k_1,k_2,k_3)$. Clear a common positive integer denominator in $M$. Let $G_{39},G_{41}$ be the sums of squares of all minors of sizes 36 and 35 respectively of the resulting matrix. They are the constant coefficient and negative linear coefficient of the characteristic polynomial of its Gram matrix. By [Cauchy–Binet and singular values](cone.md),
```math
 \kappa^2\asymp G_{41}/G_{39}.
```
The denominator clearing changes only a constant. The [degree certificate](cone.md) gives total degrees at most 78 and 82. Each is even in every coordinate. The two transverse sign flips act by signed row and column permutations. Simultaneous negation swaps the two input sectors and the canonical and frame row groups, and negates the reality and coordinate rows. These identities hold on every monomial. Thus $G_K$ is a polynomial of degree at most $K$ in $(k_1^2,k_2^2,k_3^2)$.

The script computes both **entire** polynomials. On $k=(am,m,bm)$ interpolate in $m^2$ at squares of integers zero through 41. The value at zero vanishes because the cleared matrix has rank 25 there. The coefficient of $m^{2h}$ is the degree-$`h`$ homogeneous part evaluated at $(a^2,1,b^2)$. Interpolate this coefficient in $a^2,b^2$ using all pairs of nonnegative integers with $a+b\le h$. To see uniqueness, expand in the Newton basis $\prod_{j\lt i}(x-j^2)$ in the first variable. Its coefficient of index $i$ is a polynomial of degree at most $h-i$ in the other variable, so the triangular grid gives enough points for every coefficient. Homogenization restores the missing power of the middle variable. This is an exact interpolation argument using the degree bounds. In total there are 903 angular nodes with 41 positive radial samples at each. The script uses up to six worker processes for these samples.

## Directions away from the axes

In squared coordinates let $A,B,C$ be the three coordinate vectors and put
```math
 P=(10,1,0),\quad Q=(5,0,1),\quad D=Q+300B,\quad H=2Q+1125B .
```
The five simplicial cones with generators $APQ,PQB,HBC,DHC,QDC$ partition the positive octant up to boundaries. First cut off $APQ$, then divide the remaining quadrilateral along $QB$ and subdivide that edge on the $QBC$ side. After each substitution the top homogeneous parts have only positive nonzero coefficients, a mixed monomial on every edge, and pure powers precisely at vertices $D,H$. Thus both vanish only on the axes and the rays through $P,Q$. Away from neighborhoods of these five points on the sphere, compactness gives $\kappa\asymp N^2$.

Near $P$ use the middle squared frequency $n^2=k_2^2$ as scale. Write $x=k_1^2/n^2-10$, $y=k_3^2/n^2$, $t=1/n^2$. Near $Q$ use $n^2=k_3^2$, $x=k_1^2/n^2-5$, $y=k_2^2/n^2$, $t=1/n^2$. In each case $F_K=t^K G_K$ is a polynomial in $x,y,t$. Both have precisely the six lowest terms
```math
 x^4,\quad x^2y,\quad x^2t,\quad y^2,\quad yt,\quad t^2
```
with positive coefficients. Here and below lowest means minimal in the componentwise order on exponent triples. Every other term is divisible by one of the listed monomials times a factor tending to zero. Hence both $F_K\asymp(x^2+y+t)^2$, even for varying directions. This proves uniform quadratic growth on every closed set of directions disjoint from the axes.

## The three axes

Near each axis use $n^2$ equal to the squared frequency along that axis. Let $x,y$ be the other two squared frequencies in their original order, divided by $n^2$, and set $s=x+y$, $t=n^{-2}$. Again put $F_K=t^K G_K$. In all these charts $n\asymp N$. The certificate checks the following comparisons as $s,t\to0$, with the positivity arguments given below.
```math
\begin{aligned}
 F_{39}&\asymp s^4+s^3t+s^2t^3+s t^5+t^9 &&\text{axes 1 and 3},\\
 F_{39}&\asymp s^4+s^3t+s^2t^3+s t^7+t^{11} &&\text{axis 2},\\
 F_{41}&\asymp s^4+s^3t+s^2t^2+s t^4+t^8 &&\text{axes 1 and 2},\\
 F_{41}&\asymp s^2(225x-2y)^2+s^5+s^3t+s^2t^2+s t^4+t^8 &&\text{axis 3}.
\end{aligned}
```
In each row expand each $s^j$ into all monomials of degree $j$ in $x,y$. Temporarily use $s^4$ for the first two terms of the last row. This gives exactly the componentwise minimal support. All coefficients there are positive except possibly in the pure transverse quartics on axis 3. The quartic in $F_{39}$ there is a positive multiple of
```math
 (2025x^2-36xy+4y^2)(38475x^2+30852xy+76y^2),
```
which is comparable to $s^4$ on the nonnegative quadrant. The quartic for $F_{41}$ is a positive multiple of
```math
 (225x-2y)^2(38475x^2+30852xy+76y^2).
```
Its pure transverse quintic is strictly positive at $(2,225)$. On $s=1$ it stays positive in a neighborhood of that point's direction. Outside this neighborhood the quartic is bounded below. Rescaling by $s$ shows that the sum of the two homogeneous terms is comparable to $s^2(225x-2y)^2+s^5$ for small $s$. All higher pure transverse terms are $O(s^6)$. Other nonminimal terms with a positive power of $t$ have an extra small factor relative to at least one displayed mixed term or pure $t$ power, including those divisible by $s^4 t$ in the degree count. This proves the comparisons uniformly.

## Reading the estimates in wave coordinates

In a sufficiently narrow cone take $n$ as the absolute frequency along its axis and $r$ as the Euclidean length of the transverse frequency. The comparisons imply

| Axis | $0\le r\le1$ | $1\le r\le\eta n$ |
|---|---|---|
| First | $n^3/(1+nr)$ | $n^2$ |
| Second | $n^5/(1+n^3r)$ | $n^2$ |
| Third | $n^3/(1+nr)$ | $n^2(1/r+r/n+\lvert225 k_1^2-2k_2^2\rvert/r^2)$ |

Each entry is comparable to $\kappa$. Use $s=r^2t$ and $\kappa^2\asymp n^4 F_{41}/F_{39}$. For $r\le1$ the [lattice argument](lattices.md) simplifies the first and third quotients and the [middle cone estimate](cone.md) gives the second. For $r\ge1$ one has $s\ge t$, so $F_{39}\asymp s^4$ throughout. On axis three the numerator divided by $s^4$ is comparable to $(225x-2y)^2/s^2+s+t/s$, which gives the last entry. In the other two cones the numerator is comparable to $s^4$.

See also the [exact limiting constants](extremes.md) and the [two exceptional off-axis profiles](rayjets.md).

## Sharpness

In each chart $\kappa^2\asymp n^4 F_{41}/F_{39}$. Comparing corresponding powers of $s$ gives $F_{41}\le C t^{-3}F_{39}$ on every axis and $F_{41}\ge c F_{39}$ near axes 1 and 2. Near axis 3 use
```math
 s^5+s^3t\ge 2s^4\sqrt t
```
and compare the other terms directly. Thus $F_{41}\ge c\sqrt t F_{39}$ there. On the remaining bounded closed annulus use continuity and [full column rank](smooth.md#3-uniform-estimates-at-the-homogeneous-centers) at every nonzero real frequency. The zero mode is excluded. The exact middle axis gives order $n^5$.

For the lower exponent take $k=(\lfloor\sqrt2\,m+1/2\rfloor,15m,m^2)$ as the positive integer $m$ tends to infinity. Then $s\asymp m^{-2}=\sqrt t$ up to constants and $225x-2y=O(m^{-3})$. Thus $F_{39}\asymp t^2$, $F_{41}\asymp t^{5/2}$, and $\kappa\asymp N^{3/2}$. This effect requires a moving direction. No fixed oblique ray shows this power.
