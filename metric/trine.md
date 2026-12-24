# The optimal three-message spin correction

A sender can say one of three things about a particle's momentum. The receiver applies the corresponding spin correction. For a small boost, **three rotations in an equilateral arrangement are optimal** even if the receiver is allowed arbitrary qubit channels. The best triangle is a little too small to enclose the disk of desired settings. That deliberate shortfall improves the error at cubic order.

Use the [unknown momentum experiment](unknownboost.md#4-a-three-message-threshold). The sender knows the launch setting, both parties know the boost and momentum bound, and the sender can randomize without a shared seed. Maximize trace distance over launches and spin inputs with any untouched quantum reference, **after discarding the message**. Let $`e_3`$ be the minimum of this error over protocols. This minimum exists by compactness of the three channel choices and continuity of the per-launch minimum over mixing probabilities.

## 1. The exact answer near zero

Write $`t=\beta`$ for the product of the two half-rapidity tangents in that experiment. Put $`L=\sqrt{1-t^2}`$. Let $E$ be the analytic solution near $t=0$ with $E(0)=4$ of

```math
 \boxed{r_*+t b=L,\qquad
 r_*=\tfrac12\sqrt{E(1-t^2 E)},\qquad b=\sqrt{5E/4-1}.}
```

It exists and is unique locally by the implicit function theorem, since the derivative of the first left side with respect to $E$ is $1/8$ there. For every $`0\lt t\le1/200`$,

```math
 \boxed{e_3=t^2 E
 =4t^2-16t^3+68t^4-320t^5+1620t^6+O(t^7).}
```

The coefficients follow by substitution, dividing the residual at each order by $-1/8$. Section 2 gives the upper bound through $t=1/16$. Sections 3 and 4 prove optimality and uniqueness through $t=1/200$. We do not determine the largest range in which the formula holds.

Choose three transverse unit directions $`u_i`$ separated by $120$ degrees. The three receiver operations are conjugations by

```math
 \sqrt{1-t^2 E}\,I+i t\sqrt E\, u_i\cdot\sigma .
```

Up to choice of axes and message names these operations are unique. The probabilities used to select them need not be unique. For a nonzero launch strictly inside the triangle in Section 2 the constructed Bell inequality has strict slack, so small changes of the probabilities work there as well.

We use the [Bell matrix argument](unknownboost.md#2-the-exact-universal-error). The desired inverse has Bell vector $`q=(\sqrt{1-t^2 p},t\sqrt p\,n,0)`$ where $`0\le p\le1`$ and $n$ ranges over the transverse unit circle. A necessary condition for error at most $t^2 E$ with the mixed Bell matrix $M$ is

```math
 M+t^2 E I-qq^{\mathsf T}\succeq0.
```

It is sufficient for real symmetric $M$ in the chosen basis. Such a matrix is a mixture of unitary Bell outputs. For the maximally entangled test on these mixtures see [Akibue, Kato and Tani, Lemma 5.2](https://arxiv.org/pdf/2301.06307#page=11). The two real transverse entries of the first column of the target matrix, divided by $t$, give a point $`x=\sqrt{p(1-t^2 p)}\,n`$ in the disk of radius $L$.

## 2. How to send the message

The three receiver matrices have corresponding scaled points $`z_i=2r_* u_i`$. For $x$ inside the triangle use its barycentric coordinates as probabilities. The first column then matches below its top entry. After division by $t^2$, the Bell inequality has top entry $p$ and transverse block bounded below by $(E-p)I$, so it holds.

The construction gives an upper bound on the whole interval $`0\lt t\le1/16`$. There is a unique solution $E$ between three and four there. The left side of the defining equation increases with $E$ on that interval. At three it is at most $`\sqrt3/2+\sqrt{11}/32\lt L`$, while at four the deficit $`L-\sqrt{1-4t^2}=3t^2/(L+\sqrt{1-4t^2})`$ is less than $2t$. Therefore $`r_*=L-tb>17/20`$.

If $x$ is outside, project it to the closest side and use the probabilities of that point. In axes with the first coordinate along the outward normal to the violated side, write $x=(X,Y)$ with $`X>r_*`$. This is the only violated side. Indeed the foot lies between the endpoints, which have second coordinates $`\pm\sqrt3\,r_*`$, and moving outward from there decreases the other two normal components. Write $n=(c,s)$ and $`d=(X-r_*)/t`$. The three relevant coordinates of the Bell inequality divided by $t^2$ give

```math
 \begin{pmatrix}
 p&-d&0\\
 -d&5E/4-pc^2&H\\
 0&H&7E/4-ps^2
 \end{pmatrix},
 \qquad H=\frac{EY}{4r_*}-pcs .
```

Here $`0\lt d\le b`$. The last diagonal is bounded away from zero, so the required inequality is

```math
 p\left(5E/4-pc^2-\frac{H^2}{7E/4-ps^2}\right)\ge d^2 .
```

The left side is at least $b^2-4(1-p)-3s^2$, since $`b^2\le4`$, $`|H|\le3|s|`$ and $`7E/4-ps^2\ge17/4`$. On the right,

```math
 b^2-d^2=(b+d)(L-X)/t\ge C_0(1-p+s^2)/t
```

with $`C_0=7/20`$. In fact $L^2-X^2=(1-p)(1-t^2(1+p))+p(1-t^2p)s^2$, both coefficients exceed $7/10$ since $`p(1-t^2p)\ge X^2>r_*^2`$, and $b>1$. Thus $`C_0/t>4`$, proving the inequality throughout the stated interval. At a boundary launch along a side normal we obtain equality. The zero launch also attains the bound.

## 3. What an equally good competitor must look like

Assume the same error bound for three arbitrary channels. For each Bell output take the real part of the principal block on the first three coordinates and write it as

```math
 M_i^{(3)}=
 \begin{pmatrix}
 1-t^2 c_i & t z_i^{\mathsf T}\\
 t z_i & t^2 D_i
 \end{pmatrix},
 \qquad
 \mathrm{tr}\,D_i\le c_i,\qquad
 |z_i|^2\le c_i(1-t^2c_i).
```

The last two inequalities use positivity and trace one of the full Bell matrix. The scaled points $`z_i`$ now refer to the competitor. The [first-column distance bound](unknownboost.md#4-a-three-message-threshold) implies their convex hull contains the disk of radius $L-t E$. This follows by testing each unit support direction at the boundary of the target disk. In particular the hull is a triangle enclosing zero.

Write its barycentric coordinates as

```math
 \lambda_i(z)=a_i(1-n_i\cdot z/r_i),
```

where $`n_i`$ is the outward unit normal to side $i$ opposite vertex $i$, and $`r_i\ge L-t E`$ is that side's distance from the origin. We have $`a_i>0`$, $`\sum a_i=1`$ and $`n_i\cdot z_i=-r_i(1-a_i)/a_i`$. Define

```math
 Z=\sum_i (1-a_i)^2/a_i,\qquad
 w_i=\frac{(1-a_i)^2}{a_i Z},\qquad r=\sum_i w_i r_i .
```

Then $`Z=\sum_i 1/a_i-5\ge4`$ with equality only at equal weights. Let $`z_i^\perp`$ be the component perpendicular to $`n_i`$. We have the exact identity

```math
 \sum_i a_i|z_i|^2=Zr^2+Z\sum_i w_i(r_i-r)^2+\sum_i a_i|z_i^\perp|^2 .
```

Write $u=1/b$, so $`1/2\le u<0.61`$ by $`3\lt E<4`$.

The idea is to measure deviations from the equilateral triangle by how much they raise the mean cost at zero. The zero launch then forces the sides inward. The three outer launches prevent that motion because the displacement penalty is amplified by $1/t$.

**Variance bounds.** At zero launch some point $z$ satisfies $`|z|\le tE`$ and $`c(z)\le E`$, where $c$ and $D$ are the affine interpolants of the vertex data. Since $`\lambda_i(z)\ge a_i(1-tE/r_i)`$ at that point, we have $`r_i\ge L-tE>0.95`$ and

```math
 C=\sum_i a_i c_i\le \frac{E}{1-tE/0.95}<4.18 .
```

The second-moment identity gives $`Z\le C/0.95^2<5`$. Since $`1/a_i+4/(1-a_i)\le Z+5<10`$, we have $`1/5\lt a_i<1/2`$. Hence $`c_i<21`$, $`|z_i|,r_i<5`$, and $`r\le\sqrt{C/4}<1.03`$.

Put $`f(y)=2y/(1+\sqrt{1-4t^2y})`$, $`F_i=f(|z_i|^2)`$, $`c_0=f(4r^2)`$ and $`V=C-c_0`$. Positivity gives $`l_i=c_i-F_i\ge0`$. On the range used, $`1\le f'\le1.01`$ and $f$ is convex. Thus $`\sum_i a_i F_i\ge f(4r^2+B)\ge c_0+B`$ for the excess second moment $B$ below. Consequently

```math
 0\le B=\sum_i a_i |z_i|^2-4r^2\le V-\sum_i a_i l_i,
 \qquad 0\le V\le4.18-4(0.95)^2<1 .
```

Writing $`d_i=-n_i\cdot z_i=r_i(1-a_i)/a_i`$ gives

```math
 d_i-2r=(r_i-r)(1-a_i)/a_i+r(1-3a_i)/a_i .
```

With weights $`a_i`$, the sums of squares of the two right-hand terms are $`Z\sum_i w_i(r_i-r)^2`$ and $r^2(Z-4)$, respectively. Thus

```math
 \sum_i a_i |z_i+2rn_i|^2\le2B,\qquad
 \sum_i a_i(|z_i|+2r)^2\le4C .
```

The second inequality uses $`2r\le\sqrt C`$. It follows by Cauchy-Schwarz that

```math
 \sum_i a_i|F_i-c_0|\le6\sqrt V,
 \qquad \sum_i a_i(F_i-c_0)^2\le110V.
```

Indeed $`1.01\sqrt{8C}<6`$ and $`2(1.01)^2(5+2.06)^2<110`$. Write $F$ for the affine interpolant of the $`F_i`$. The barycentric gradient lengths $`a_i/r_i`$ now give $`|\nabla F|\le7\sqrt V`$, $`|\nabla c|\le8\sqrt V`$, and every entry of $D$ in any orthonormal frame has gradient of length at most $`C/0.95<5`$.

On the zero launch the Schur complement gives

```math
 E\ge c(z)+t^{-2}z^{\mathsf T}(EI+D(z))^{-1}z
 \ge C-8\sqrt V |z|+\frac{|z|^2}{25t^2}
 \ge c_0+0.99V.
```

Here $`E+\max c_i\le25`$. Since $`E=f(4r_*^2)`$, we have $`r\le r_*`$ and $`0\le E-c_0\le8.1(r_*-r)`$.

## 4. The side tests force exact symmetry

Put $g(h)=1/(1-t^2h)$. At every vertex,

```math
 D_j=g(F_j)z_j z_j^{\mathsf T}+R_j,
 \qquad R_j\succeq0,\quad \mathrm{tr}\,R_j\le l_j .
```

This is the Schur complement and the definition of $`F_j`$. Write $`y_i=r_i n_i`$ for the foot on side $i$, and use subscripts $n,m$ for coordinates along $`n_i`$ and a unit tangent $`m_i`$. On the entire side line $`\lambda_i=0`$ and $`|\lambda_j(y_i)|<7a_j`$. Its endpoint normal coordinates are both $`r_i`$. The tangential interpolation of $`D_{nn}`$ therefore satisfies

```math
 |\partial_m D_{nn}|\le
 \frac{25(1.01)t^2\,6\sqrt V+V}{0.95}\le2\sqrt V .
```

Indeed subtract the constant $`r_i^2 g(c_0)`$ at the two endpoints and use $`g'\le1.01t^2`$. Likewise

```math
 |D_{nm}(y_i)|\le 7(25(1.01)t^2\,6\sqrt V+V)\le8\sqrt V ,
```

since the part using the constant $`g(c_0)`$ cancels by the zero tangential coordinate at the foot. These affine estimates do not require the foot to lie inside the side segment.

Take a passing mixture $z$ on the launch $`p=1,n=n_i`$. Write $`h=r_i-z_n\ge0`$, $`y=z_m`$, and $`Q=y/t+uD_{nm}(z)`$. Testing with $`(1,u n_i+\xi m_i)`$ and minimizing over $`\xi`$ gives

```math
 0\le E+1+u^2(E-1)+\frac{2u}{t}(r_i-L-h)
 +H_i(z)-\frac{Q^2}{E+D_{mm}(z)},\qquad
 H_i=-c+u^2D_{nn}.
```

By the preceding bounds,

```math
 H_i(z)\le H_i(y_i)+10h+9\sqrt V |y|,
 \qquad |y|\le2t(|Q|+u(8\sqrt V+5h)).
```

The first inequality uses separate bounds on the normal and tangential derivatives of $`H_i`$. The latter follows by moving $`5tu|y|`$ to the left. Completing the square in $Q$ gives

```math
 9\sqrt V |y|-Q^2/25
 \le (25(18t)^2/4+144tu)V+90tu h\le V+h.
```

Since $`2u/t\ge200`$ we obtain at each foot

```math
 0\le E+1+u^2(E-1)+\frac{2u}{t}(r_i-L)+H_i(y_i)+V .
```

**Averaging.** Write $`\langle\cdot\rangle`$ for the mean with weights $`w_i`$. Since $`\sum_i a_i n_i/r_i=0`$,

```math
 |\langle y_i\rangle|=
 \left|\frac1Z\sum_i \frac{a_i(d_i^2-4r^2)n_i}{r_i}\right|
 \le\frac{\sqrt{8CV}}{0.95Z}\le2\sqrt V .
```

Also $`\langle r_i^2\rangle\le C/4`$, $`\langle(r_i-r)^2\rangle\le V/4`$. By separating $`r_i^2=r^2+(r_i-r)(r_i+r)`$ and using Cauchy-Schwarz, $`|\langle r_i^2y_i\rangle|\le6\sqrt V`$. Therefore

```math
 \langle c(y_i)\rangle\ge C-16V=c_0-15V,\qquad
 |\langle r_i^2(F(y_i)-c_0)\rangle|\le44V ,
```

the latter by $`0\le F(0)-c_0\le V`$ and the gradient bound. For $`D_{nn}(y_i)`$ expand $`g(F_j)`$ about $`c_0`$ on each side. The remainder is at most $`1.02t^4(F_j-c_0)^2`$ since $g''/2=t^4g^3$. This gives

```math
 \langle D_{nn}(y_i)\rangle
 \le g(c_0)(r^2+V/4)+1.01t^2\cdot44V
       +7\cdot25\cdot1.02t^4\cdot110V+7V
 \le c_0/4+8V.
```

Here $`g(c_0)r^2=c_0/4`$, and $7V$ bounds the mean remainder from the matrices $`R_j`$. Substitute these bounds into the averaged foot tests and subtract the equality at $`r=r_*,c_0=E`$. The result is

```math
 200(r_*-r)\le\frac{2u}{t}(r_*-r)
 \le (1-u^2/4)(E-c_0)+(16+8u^2)V
 \le 21(E-c_0)\le170.1(r_*-r).
```

Thus $`r=r_*`$ and $V=0$. The variance bounds force $`a_i=1/3`$, $`r_i=r`$, $`z_i=-2rn_i`$ and $`c_i=E`$ at every vertex. The barycentric gradient relation $`\sum_i a_i n_i/r_i=0`$ then makes the three unit normals sum to zero, forcing equal angles. At each vertex $`|z_i|^2=E(1-t^2 E)`$ saturates the first-column positivity bound. In the full complex matrix the squared moduli of the subdiagonal column entries sum to at least $`t^2|z_i|^2`$ and at most $(1-t^2 E)t^2 E$. This leaves no imaginary component, no fourth component and zero Schur complement. Thus the three full matrices are exactly the proposed rank-one Bell matrices. The zero launch forces error at least $t^2E$ for these channels. This proves optimality and uniqueness.

## 5. What the result means for a clock

With the [common free-fall comparison](unknownboost.md#6-what-this-tests-about-a-clock) and fixed launch bound $T$, the error is $`T^2|A_u|^2\ell^2+O(\ell^3)`$ at proper duration $`\ell`$, where $`A_u`$ is the lab's spatial gradient of the logarithmic scale. Demanding $`o(\ell^2)`$ with exactly these communication resources would force $`A_u=0`$. Merely demanding $`o(\ell)`$ would allow an arbitrary gradient. The cubic correction is in $t$, so its conversion to proper time also depends on how the boost varies. The analysis supplies no reason for nature to impose the message restriction, the score or any gravitational equation.

Run [the exact checks](check_trine.py) for [the results](trine_results.txt). These include rational checks of the constants in Sections 3 and 4. The optimization over competitors is analytic.
