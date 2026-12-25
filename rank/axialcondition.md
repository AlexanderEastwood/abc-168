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
