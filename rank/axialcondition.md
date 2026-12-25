# Conditioning on every eigenvector, including transitions between backgrounds

[Symbolic verification](axialcondition.py) · [Output](axialcondition_results.txt) · [Reciprocal case](blockloss.md)

**What changes as the background varies?** On an eigenvector, the third reality time derivative always completes the [rank test](README.md) in the anisotropic case. The precision required to recover the input from a small residual can still change by three powers of the spatial frequency. The comparison below controls both transitions, even along sequences of varying backgrounds.

Use the [unscaled slice symbol](smooth.md) and the fixed row conventions of the [reciprocal calculation](blockloss.md#four-independent-blocks). The matrix $M$ has 50 rows on 36 doubled input components. These include the six clock and harmonic rows and six frame rows that fix the gauge. Use Euclidean norms. No row or column gets a frequency-dependent weight. In the normalized frame write
```math
 X=I,\quad E=\operatorname{diag}(a,b,1/(ab)),\qquad k=(0,n,0),\qquad \delta=a^2 b-1 .
```
Here $b$ denotes the entry along the wave, not a derivative count. Let $\kappa$ be the supremum of $\|u\|/\|M(n)u\|$ over nonzero doubled input vectors. On any compact set of positive $(a,b)$ avoiding $(1,1)$, uniformly for $n\ge1$,
```math
 \boxed{\quad
 \kappa\asymp \frac{n^4(1+n|\delta|)}{1+n^2(b-1)^2}.
 \quad}
```
The same comparison holds with every linearized canonical, coordinate and frame constraint imposed exactly on the input. This includes no reality conditions imposed in advance.

For each fixed background the sharp spatial loss is therefore five if $b=1$, two if $\delta=0$, and three otherwise. The first two cases cannot overlap in this parameter set. Proper signed permutations and simultaneous rotations preserving a repeated eigenspace extend this to every eigenvector direction. Such constant frame changes have uniformly bounded input and output maps and inverses by the tensor transformation laws. This concerns the symbol and, on a fixed torus, the eigenvector waves present in its lattice. A [separate estimate](oblique.md) covers bounded transverse offsets at one background. The loss is uniformly at most five over all these eigendirections, even as the background and frequency vary together within the stated restrictions.

## Orthogonal separation

Use the [same four blocks and row numbering](blockloss.md) with $E$ as above. For each block choose the same square row restriction as before **except** that $(+,-)$ uses rows $1,4,6,14,17,19,20,26,32,45$. The [program](axialcondition.py) checks that the four output ranges are orthogonal in each row class. It computes every complementary minor by fraction-free elimination over rational multivariate polynomials after multiplying each entry by $(ab)^8$. This positive clearing factor is removed in the identities below. All coefficients are Laurent polynomials in $a,b$, hence bounded on the specified compact set.

For $(-,\pm)$ the determinants are $\mp8bn^3(a+b)(ab^2+1)/a$ and complementary minors have degree at most four in $n$, so the two inverses cost $O(n)$.

## The altered square matrix for $(+,-)$

Its determinant is $d_7n^7+d_5n^5+d_3n^3$ where
```math
 d_7=-16384 b(a^2b+1)(a+b)\delta^2/a,\qquad
 d_5(a,a^{-2})=-\frac{16384(a-1)^2(a+1)(a^2-a+1)(a^2+a+1)^2(a^3+1)^2}{3a^5}.
```
In a fixed neighborhood of $\delta=0$ within the compact set, $d_5$ is bounded strictly below zero and the two leading terms reinforce each other. Away from this neighborhood $d_7$ is bounded strictly below zero. Hence the absolute determinant is bounded below by a positive constant times $n^5(1+n^2\delta^2)$ for sufficiently large $n$, uniformly. Every complementary minor has degree at most nine, with its degree-nine coefficient divisible by $\delta^2$ and degree-eight coefficient divisible by $\delta$. The inverse is thus
```math
 O\left(\frac{n^7(1+n|\delta|+n^2\delta^2)}{n^5(1+n^2\delta^2)}\right)=O(n^2).
```
Possible singularities of this particular submatrix at bounded radii are harmless. On the compact range of remaining frequencies, injectivity of the full symbol gives the estimate by continuity.

## The controlling block $(+,+)$

Let $L$ be the ten-row restriction. With $F=((a^2b^2-a)^2+(a^2b^2-b)^2+(a-b)^2)/2$,
```math
 \det L=\frac{512n^5(a^2 b+1)F}{3a^5 b^6}
 \left[4(a-b)^2(ab^2-1)^2+a^2(b^3-1)^2 n^2\right].
```
The function $F$ is positive away from isotropy. The bracket is comparable to $1+n^2(b-1)^2$ since its constant term is positive at $b=1$ on this set. Every complementary minor has degree at most ten and every degree-ten coefficient is divisible by $\delta$. Thus $\|\operatorname{adj}L\|\le C n^9(1+n|\delta|)$. Division gives the stated upper bound, which also dominates $O(n^2)$ uniformly.

For the reverse estimate let $m_{ij}$ denote the minor deleting row $i$ of $L$ and column $j$, both numbered from zero within $L$. Two leading coefficients are
```math
 [n^{10}]m_{3,2}=\frac{512(a-b)(ab^2-1)\delta}{3a^2 b},
 \qquad
 [n^{10}]m_{4,2}=-\frac{128(b^3-1)\delta}{3a}.
```
Neither minor has an $n^9$ term. The two coefficients after dividing out $\delta$ never vanish simultaneously on the compact set. Consequently for $n|\delta|\ge1$ and sufficiently large $n$ the larger absolute minor is at least $c n^{10}|\delta|$, since both remainders are $O(n^8)$. When $n|\delta|\le1$, use instead the minor $m_{3,6}$. Its degree is exactly nine as a polynomial in $n$ over the entire parameter ring, so there is no competing degree-ten term. At $b=a^{-2}$ its leading coefficient is
```math
 -\frac{128(a-1)^3(a+1)(a^2-a+1)(a^2+a+1)^3}{3a^7}.
```
It is therefore bounded away from zero in a neighborhood of this locus on the compact set. This proves the matching lower estimate using inverse columns 3 and 4 only.

These columns represent unit residuals in full reality rows 16 and 22, respectively. The omitted rows in this block are zero or signed copies of selected canonical or frame rows. Thus the matching inputs have exactly zero canonical and gauge residual. For bounded $n$ the restricted quotient is also bounded below by $1/\|M(n)\|$ since these inputs exist. Conjugate-swapping the sectors supplies the opposite frequency for real field data.

## Further restrictions for fixed backgrounds

Impose the canonical and gauge rows exactly, and let the columns below refer to the last reality order also imposed exactly. Values denote sharp exponents in powers of $n$ for the inverse estimate, allowing negative powers.

| Case | None | Zero | One | Two |
|---|---:|---:|---:|---:|
| $b=1$ | 5 | 3 | 3 | 1 |
| $b\ne1,\ \delta\ne0$ | 3 | 3 | 1 | 1 |
| $\delta=0$ | 2 | 1 | 0 | −1 |

The reciprocal row follows from the previous calculation. After imposing order zero, the two eight-column blocks vanish by the selected rows. In the generic case the $(+,-)$ remaining inverse columns have numerator degrees at most seven over determinant degree seven, while rows 22, 28, 34 of $(+,+)$ have degrees at most 10, 8, 8 over degree seven. The leading coefficients in variable column two of the minors for rows 22 and 34 are respectively $-128(b^3-1)\delta/(3a)$ and $-256(b^3-1)\delta/(ab)$. This proves all three generic restricted sharp exponents.

At $\delta=0$ the surviving rows of $(+,-)$ have numerator degrees at most 6, 5, 4 over determinant degree five. For $(+,+)$ they are 8, 7, 6 over degree seven. The three minors for rows 22, 28, 34 deleting columns 5, 6, 5 respectively have those leading degrees, with leading coefficients
```math
 \frac{(a-1)^3(a+1)(a^2-a+1)(a^2+a+1)^3}{3}
 (128/a^6,-256/a^5,768/a^4).
```
They supply the isolated unit residuals as before. In particular the last entry means a gain of one power on this restricted subspace. Every allowed input satisfies $\|M(n)u\|\ge c n\|u\|$ there, and the row 34 inverse column realizes the order. The table is for fixed backgrounds. We do not claim the table entries have uniform constants across the transitions.

The [smooth argument](smooth.md) needs all directions at once. These bounds by themselves cannot give its optimal regularity threshold.

## Uniform transition laws with additional reality constraints

Use the same compact parameter sets. Write $\kappa_j$ for the inverse norm when the canonical and gauge constraints and reality through order $j$ are imposed exactly. Put
```math
 \beta=b-1,\qquad D=1+n^2\beta^2,\qquad
 T=n^2[n^8]m_{6,2}+[n^6]m_{6,2}.
```
Here $[n^r]$ extracts a polynomial coefficient with $a,b$ held fixed. One has the uniform comparisons
```math
 \kappa_0\asymp\frac{n^3(1+n^2|\beta\delta|)}{D},
 \qquad
 \kappa_1\asymp\frac{n^2(1+n|\delta|)}{D},
 \qquad
 \kappa_2\asymp\frac{1+n|\beta|+n|T|}{D}.
```
In particular, on compact sets containing a neighborhood of $(a_0,1)$ with $a_0\ne1$, the uniform sharp exponents are **four, three and two**, respectively. Two of these exceed every corresponding fixed-background exponent. The bounds follow from $n|\beta|/D\le1/2$ and bounded coefficients. Use $\beta=1/n$ at fixed $a_0$ for the first and last lower bounds, and $\beta=0$ for the middle one.

The eight-column blocks disappear. For $(+,-)$, take the remaining inverse columns after the specified exact constraints. The inverse columns corresponding to rows 20, 26 and 32 have respective numerator degrees at most seven, seven and five. The leading coefficients are divisible by $\delta,\delta^2,\delta$ respectively. In the middle column the degree-six coefficients are divisible by $\delta$ too. Their lengths are therefore bounded by
```math
 C\frac{n^{6-j}(1+n|\delta|+n^2\delta^2)}{n^5(1+n^2\delta^2)}
 \le C' n^{1-j}.
```
These bounds are dominated by the displayed comparisons, using $D\le C n^2$ and $(1+n|\beta|)/D\ge c/n$. In $(+,+)$ the largest absolute remaining minor divided by the determinant gives a two-sided estimate up to constants. Indeed the isolated row inputs used above all satisfy the exact constraints when their row is still allowed. This also handles bounded frequencies by compactness and injectivity. For unbounded frequencies it suffices to estimate the largest minor among deleted rows $4+j,\ldots,6$.

**Order zero.** The target minor size is $n^8(1+n^2|\beta\delta|)$. All coefficients of powers nine and ten are divisible by $\beta\delta$, proving the upper bound. When $n^2|\beta\delta|$ exceeds a sufficiently large constant, $m_{4,2}$ supplies the lower bound by its degree-ten term and absence of a degree-nine term. Otherwise parameters approach one of the two disjoint loci $\delta=0$ and $\beta=0$. On the first, $m_{4,5}$ has degree eight with nonvanishing leading coefficient, and on the second $m_{5,2}$ does. Neither has higher terms anywhere. These assertions follow from the previously given coefficients and
```math
 [n^8]m_{5,2}=-\frac{1024\delta}{3a^2 b}
  (a^2b^4-2a^2b+2ab^2+b^3-2).
```

**Order one.** The target size is $n^7(1+n|\delta|)$. Every degree-eight coefficient is divisible by $\delta$. The coefficients of $m_{5,2},m_{6,2}$ after division by $\delta$ cannot vanish simultaneously, since that would require $b=1$ and then $a=1$. Neither has a degree-seven term. This gives the lower bound for $n|\delta|\ge1$ at large $n$. For $n|\delta|\le1$ use $m_{5,6}$, which has degree exactly seven over the full parameter ring (its degree-eight coefficient vanishes identically), with nonzero leading coefficient on $\delta=0$.

**Order two.** The target size is $n^5(1+n|\beta|+n|T|)$. The exceptional minor satisfies
```math
 m_{6,2}=n^6T+O(n^5),\qquad
 [n^8]m_{6,2}=-\frac{256(b^3-1)\delta}{ab},\qquad
 [n^6]m_{6,2}\big|_{b=1}
 =-\frac{256(a-1)^3(a+1)(a^2-a+1)}{a^3}.
```
All the other minors in this row have degree at most seven, with the degree-seven coefficient divisible by $\beta\delta$ and degree-six coefficient divisible by $\beta$. Since $n^2|\beta\delta|\le C(1+|T|)$, the upper bound follows.

If the lower bound failed, take a sequence with largest minor divided by the target size tending to zero. Pass to limits of the parameters with $n\to\infty$. The expansion of $m_{6,2}$ forces $n|T|=o(1+n|\beta|)+O(1)$. Thus $T$ stays bounded and $\beta\delta\to0$. If $\delta$ tends to zero, $\beta$ stays away from zero and $m_{6,5}$ supplies size comparable to $n^6$, a contradiction. Otherwise $b\to1$, $n^2\beta$ stays bounded and $T\to0$. Writing $a_*$ for the limit of $a$, we have $a_*\ne1$ since $b\to1$ and the compact set avoids isotropy. Then $\delta\to a_*^2-1$, which gives
```math
 n^2\beta\ \longrightarrow\
 -\frac{(a_*-1)^2(a_*^2-a_*+1)}{3a_*^2}<0 .
```
Now $1+n|\beta|$ stays bounded, so $n|T|$ also stays bounded. But
```math
 \frac{m_{6,6}}{n^5}
 =-\frac{128n^2(b^3-1)\delta^2}{a^2b^2}
 +[n^5]m_{6,6}+O(1/n),\qquad
 [n^5]m_{6,6}\big|_{b=1}=\frac{256(a-1)^4}{a^2}.
```
Both leading terms have positive limits, contradicting failure of the lower bound.

For example, at fixed $a_*\ne1$ take $b=1-(a_*-1)^2(a_*^2-a_*+1)/(3a_*^2 n^2)$. Then $T=O(n^{-2})$ by smoothness and cancellation, so $\kappa_2\asymp1$, whereas the exactly reciprocal background has $\kappa_2\asymp n$. All these transitions concern sequences of different normalized backgrounds.

## Exact rank at the second derivative

For all $n>0$ the rank before adding gauge rows is exactly **25** through order two if the transverse entries differ ($`\delta\ne0`$). Equal transverse entries give 24 by [the symmetry-axis calculation](principal.md), still excluding isotropy. This resolves the [order-two upper bound](axial.md) on each axis.

In the $(+,-)$ block form the determinant with rows $1,4,6,14,17,19,20,23,i,45$ and divide it by $16384 n^3(a^2b+1)\delta$. Call this $R_i$. Suppose all four choices $i=25,29,31,26$ vanish. Set $u=b^3$ and $P=3a^2b^2-(u+5)a+3b$. The first two identities are
```math
 a^4b^2R_{25}=\delta(4a^2b^2+au(n^2+4)-12a+4b),\qquad
 a^3bR_{29}=2\delta P.
```
Thus $P=0$ and $n^2=16(1-u)/(3u)$, forcing $0\lt u<1$. Substitute this frequency and take remainders modulo $P$ as a polynomial in $a$. The expressions $9a^4b^6R_{31}/4$ and $81a^3b^7R_{26}/4$ reduce respectively to $(u-1)A$ and $(u-1)J$ where
```math
 A=a(u^2-12u+20)-3b(u+4),\quad
 J=a(4u^3-36u^2-192u+575)-b(12u^2-60u+345).
```
They cannot both vanish, since eliminating $a$ gives
```math
 (u^2-12u+20)J-(4u^3-36u^2-192u+575)A
 =9bu(16u^2-257u+529)>0.
```
Therefore the block has rank ten through order two. The other blocks contribute at least eight, eight and nine by the invertible restrictions above, dropping just the order-three row from $(+,+)$. Orthogonality holds within each retained row class, so the gauge-augmented rank is at least 35. Of the twelve gauge rows, two clock gradient components vanish identically on this axis. This gives original rank at least 25. The [previous upper bound](axial.md) gives equality and forces the augmented rank to be exactly 35, with exactly nine from $(+,+)$.

In particular for $\delta\ne0$ the exact restricted inverse norm is $\kappa_2=\sqrt{2}\,\|m_6\|_2/|\det L|$, with $m_6=(m_{6,j})_{j=0}^9$ the row of unsigned complementary minors. Here $\kappa_2$ includes every remaining residual. The other blocks have zero kernel at order two after the gauge constraints. Within $(+,+)$ the omitted rows are zero or copies up to sign of rows imposed exactly, as certified above. Only the $(+,+)$ inverse column for reality row 34 survives, and the input embedding multiplies lengths by $\sqrt2$.

## The two scales near a reciprocal background

The third comparison has a version containing no minors. Put
```math
 c=\frac{(a-1)^2(a^2-a+1)}{3a^2}.
```
Then
```math
 \boxed{\displaystyle
 \kappa_2\asymp\frac{1+n|\beta|+n|\delta|\,|n^2\beta+c|}{1+n^2\beta^2}.}
```
Indeed $T=-256(b^2+b+1)\delta(n^2\beta+c)/(ab)+O(|\beta|)$. The coefficients of $n^2$ agree identically, the constant terms agree at $b=1$, and the error is absorbed by the $n|\beta|$ term in both directions.

For more precision, use exactly the unscaled Euclidean row and input conventions above, including Taylor coefficients. Fix $a\ne1$ and let $b$ range over any compact interval in $(0,\infty)$ containing one in its interior. Write
```math
 h=\frac{2(a-1)^2}{3a},\quad Q=\frac{128(a^2-1)}a,\quad
 D_0=\frac{2048(a-1)^6(a^2+1)(a^2+a+1)}{3a^5},\quad
 K=\frac{\sqrt2\,|Q|}{D_0}.
```
At the scale $s=n(b-1)$ the following error tends uniformly to zero over the interval,
```math
 \left(\frac{\kappa_0}{n^4},\,\frac{\kappa_1}{n^3},\,\frac{\kappa_2}{n^2}\right)
 =\frac{K}{1+(s/h)^2}\left(|s|,4h,6|s|\right)+o(1).
```
Consequently the suprema of the three normalized quantities approach $(Kh/2)(1,8,6)$, with the first and last leading profiles peaking at $s=\pm h$ and the middle one at $s=0$.

To check this, write $m_i=(m_{ij})_{j=0}^9$ and let $e_j$ be the corresponding coordinate vector. On any bounded $s$ interval the certificate gives
```math
 \frac{\det L}{n^5}=D_0(1+(s/h)^2)+O(1/n),
 \qquad
 \begin{pmatrix}m_4/n^9\\m_5/n^8\\m_6/n^7\end{pmatrix}
 =Q\begin{pmatrix}-s\\4h\\-6s\end{pmatrix}e_2^{\mathsf T}+O(1/n).
```
Here the vectors in the matrix on the left are written as rows. In the $(+,+)$ block only rows of $L$ numbered $4+j,\ldots,6$ remain free after the constraints through order $j$. All omitted rows vanish under these constraints. Thus the inverse norm on that block is exactly $\sqrt2$ times the operator norm of the corresponding inverse columns, since the input embedding multiplies lengths by $\sqrt2$. After normalization only the first of these columns contributes in the limit. The other blocks are negligible by their previous bounds and orthogonality. The uniform comparisons imply that the three normalized quantities tend to zero along every sequence with $|s|\to\infty$. This proves uniformity over the interval.

A finer scale resolves the cancellation in the third comparison. Set $b=1-c/n^2+\lambda/n^3$. Uniformly for bounded real $\lambda$,
```math
 \lim_{n\to\infty}\kappa_2
 =\sqrt{\left(\frac{3a}{8(a-1)^2}\right)^2+36K^2\lambda^2}.
```
Indeed $\det L/n^5\to D_0$, and direct coefficient extraction gives
```math
 m_6/n^5\longrightarrow
 -6Q\lambda e_2+\frac{3aD_0}{16(a-1)^2}(e_6+e_8).
```
The $(+,-)$ contribution is $O(1/n)$. For instance at $a=1/2$, $b=1-1/(4n^2)$ the limit is $3/4$. Both scales describe paths through different backgrounds.
