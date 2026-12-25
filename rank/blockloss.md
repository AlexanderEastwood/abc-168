# Exact loss on the reciprocal family, including constrained inputs

[Symbolic proof](blockloss.py) · [Output](blockloss_results.txt) · [Slice operator](smooth.md)

For every $a>0$ with $a\ne1$ take $X=I$, $E=\operatorname{diag}(a,1,1/a)$ and $k=(0,n,0)$ on the torus of period $2\pi$. Use the doubled linearized slice matrix $M(n)$ of [the ray test](rayloss.md). All components of its input have the same Sobolev index $s$, all rows have index $s+b$, and the rows have fixed normalizations independent of $n$. We use the whole mean-zero input, without any gauge quotient.

In symbols the question is the least $b\ge0$ for which
```math
 \|w\|_{H^s}\le C\|M w\|_{H^{s+b}}
```
on fields supported at $k=(0,n,0)$ with integers $n\ne0$. The input includes the two chiral sectors paired with the opposite Fourier mode as in [the equations](ranks-review.md). There are no frequency-dependent changes of row or column weights. This is the [slice estimate](smooth.md#3-uniform-estimates-at-the-homogeneous-centers) restricted to one axis.

The least loss $b$ on this axis is **five**. It remains five with all linearized canonical constraints and all coordinate and frame conditions imposed exactly. Further imposing successive linearized reality conditions as exact input requirements changes the answer.

| Conditions required exactly in addition to canonical and gauge rows | Least loss $b$ |
|---|---:|
| None | 5 |
| Reality through order zero | 3 |
| Reality through order one | 3 |
| Reality through order two | 1 |

For instance, with no prior conditions a unit-size field variation can leave a residual of size proportional to $|n|^{-5}$. With the canonical and gauge conditions and reality through order two already exact, the corresponding worst decay is $|n|^{-1}$. These are statements about the linear residual estimate. Only nonzero modes on this axis are included. Order counts time derivatives at an event. Loss counts spatial derivatives of the residual. All estimates are uniform on compact parameter subsets avoiding zero and one.

## Four independent blocks

Set $P=\operatorname{diag}(1,-1,-1)$, $D=\operatorname{diag}(-1,1,-1)$. For $s_0,p\in\{1,-1\}$ retain the entries of $U,V$ with $DUD=s_0U$ and $DVD=s_0V$. Use $(pPUP,pPVP)$ in the opposite sector. These four fixed embeddings are orthogonal, span the input, and multiply lengths by $\sqrt2$. Within each block order the variables in row order, first $U$ then $V$. Write $B_{s_0,p}$ for the resulting restriction of $M$.

Number the rows from zero with seven canonical per sector, four blocks of six reality rows, three clock gradient components, three harmonic rows, and three skew frame rows per sector. The clock and harmonic variations add the sectors before taking the common outer derivative. The [script](blockloss.py) checks symbolically that distinct block ranges are orthogonal even within each of the seven row classes (canonical, each reality order, clock plus harmonic, skew). This uses the same real row convention as the ray test. The row ordering within each six-row reality block is $11,12,13,22,23,33$ in one-based matrix indices. The tests use a fixed normalization within each class, including Taylor factorials. Any fixed invertible change within a class preserves the estimates up to constants.

Select the following square matrices $L_{s_0,p}$ by keeping the indicated rows of each $B_{s_0,p}$. The final column lists upper exponents for the lengths of the columns of the inverse, in the displayed order.

| Block | Retained rows | Powers of $n$ |
|---|---|---|
| $+,+$ | 1,4,6,16,22,28,34,39,42,45 | 3,3,4,5,3,3,1,1,−1,1 |
| $-,+$ | 0,2,3,5,15,43,44,46 | 0,0,1,1,1,0,1,1 |
| $+,-$ | 1,4,6,14,17,19,20,23,25,45 | 0,1,0,0,1,0,0,0,0,1 |
| $-,-$ | 0,2,3,5,18,41,44,46 | 0,0,1,1,1,0,1,1 |

The determinants in this order are

```math
\begin{aligned}
 &2048 n^5(a-1)^6(a^2+1)(a^2+a+1)/(3a^5),\\
 &-8n^3(a+1)^2/a,\\
 &16384n^3(a-1)^2(a+1)^2(a^2+1)(4(a-1)^2+an^2)/a^4,\\
 &8n^3(a+1)^2/a.
\end{aligned}
```

Each absolute value is bounded below by a positive multiple of its leading power of $n$ for $n\ge1$. The script computes every complementary minor as a polynomial in $n$ with coefficients depending on $a$. All its entries are Laurent polynomials in $a$ with rational coefficients, so specializing any allowed $a$ can lower degrees but cannot increase them. Subtracting the determinant degree from the largest minor degree for each deleted row gives the indicated bounds by the adjugate formula. Orthogonality bounds each separate output by the total output and forces every exactly zero row class to vanish in each block. Thus the largest exponent among the unconstrained rows gives an upper bound in each case.

## Matching lower bounds

In the first block alone let the retained outputs vanish except for a single one at row $r=16,22,28$ or $34$. The input is the corresponding inverse column. The omitted rows are zero or signed copies of canonical or frame rows, so the full output is still this one unit entry. In particular all canonical and gauge rows vanish exactly.

Put $c=128(a-1)^3(a+1)/(3a^2)$. Delete the indicated row and input column 2 (zero-based) of the first square matrix. The four unsigned minors have respective degrees $10,8,8,6$ with leading coefficients

```math
 4c,\qquad c(11a^2+9a+11)/a,\qquad 8c,\qquad -6c(a^2-a+1)/a .
```

These are nonzero throughout the parameter range. Division by the common determinant of degree five forces the four inverse columns to grow with powers $5,3,3,1$. The rows $16,22,28,34$ are the $13$ entries of orders zero through three of reality. Choose the first still permitted reality row in each case. For example, taking only row 16 nonzero is admissible if all canonical and gauge conditions are imposed but order-zero reality is not. Without any prior constraints the largest inverse power in the table is also five. All lower bounds are uniform on the same compact sets by continuity of the nonvanishing leading coefficients. Interchanging and conjugating the sectors at the opposite frequency gives real field data. The ratio of the Sobolev weights is comparable to $n^{-b}$, proving sharpness.

An [independent polarization calculation](otherfive.py) at $a=1/2$ gives a separate unrestrained input with eight nonzero residual rows, all of order $n^{-5}$. [Output](otherfive_results.txt). The tested input in this second calculation need not satisfy the canonical equations. The four-block proof supplies the constrained examples. The [extension to every eigenvector](axialcondition.md) controls changes of background. General oblique directions remain open.
