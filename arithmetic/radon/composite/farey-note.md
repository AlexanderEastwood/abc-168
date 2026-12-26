# A check on the composite Farey graph spectrum

**Update.** The [paper and full Lean proof](../../farey/README.md) now establish the exact criterion for all coprime factors above two. See the [downstream checks](../../farey/impact/README.md) for the thesis tables, Ramanujan classification and random-walk estimates.

The published composite spectrum predicts a trace for the fourth power of **506,880** at level 24. Direct counting gives **534,528**. The discrepancy concerns Theorem 1.4(ii) and the paired-row step of Lemma 7.1 of M. Stanier, [*Regular coverings and parallel products of Farey maps*, pp. 6 and 14](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=6). The same claims appear in the [preprint, p. 5](https://arxiv.org/pdf/2104.03905v2#page=5) and [proof, p. 12](https://arxiv.org/pdf/2104.03905v2#page=12). This check does not challenge the prime-power recurrence.

## A check of the paired rows

Use the [paper's graph convention](https://arxiv.org/pdf/2104.03905v2#page=3). For $n>2$ the vertices are pairs $(a,b)$ with $\gcd(a,b,n)=1$ modulo simultaneous negation. Adjacency means determinant $\pm 1$ modulo $n$. Write $V_n$ for the number of vertices and $A_n$ for adjacency.

Use $\ell=8$, $m=3$, and $u=17$, so $u$ reduces to $1$ and $-1$, respectively. The proposed paired rows correspond to $f=[1,0]$ and $f'=[17,0]$. Set $w=[1,12]$. Each neighbor of $f$ has a unique representative $(x,1)$. The determinant $\det(w,(x,1))$ is $1-12x$, equal to $\pm1$ precisely for even $x$. For $f'$ the analogous representatives are $(x,17)$ and the determinant is $17-12x$, always $17$ or $5$. Thus

$$
(A_{24}^2-24I)_{f,w}=12,\qquad (A_{24}^2-24I)_{f',w}=0.
$$

The Bézout coefficients in [the proof of Lemma 7.1](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=14) scale by $u$. The linear combination with the fixed second vertex scales too. In this example the values $1$ and $17$ differ even modulo $\gcd(12,24)=12$.

## An independent check of the conclusion

The action of $\mathrm{SL}_2(\mathbb Z/n)$ is transitive since a primitive first column extends to a determinant-one matrix by Bézout. It preserves the sign quotient and adjacency. Every diagonal of $A_n^4$ is therefore the value at $f=[1,0]$.

For $w=[a,b]$ put $e=\gcd(b,n)$. The two congruences $a-bx=\pm1$ give

$$
(A_n^2)_{f,w}=e\big([a=1\bmod e]+[a=-1\bmod e]\big).
$$

There are $\varphi(n/e)$ choices of $b$. Each sign gives $n/e$ choices of $a$, automatically primitive with $b$. The signs coincide for $e\mid 2$. Squaring, summing and dividing by two for global sign gives

$$
(A_n^4)_{f,f}=n\sum_{e\mid n}e\,\varphi(n/e)(1+[e\mid 2]).
$$

| $n$ | Vertices | One diagonal of $A_n^4$ | Trace |
|---|---:|---:|---:|
| 3 | 4 | 21 | 84 |
| 8 | 24 | 224 | 5,376 |
| 24 | 192 | 2,784 | 534,528 |

The sum of fourth powers of the product eigenvalues is the product of the two fourth traces. The stated extra $V_{24}/2=96$ eigenvalues each have fourth power $24^2$. Thus Theorem 1.4(ii) gives $5376\cdot84+96\cdot24^2=506880$. The discrepancy of 27,648 proves the proposed spectrum fails independently of the gap in the proof. A second exact check gives adjacency rank 132. The product prediction would give $15\cdot4+96=156$.

## A parity decomposition

Select one sign per vertex. Let $S_n(x,y)$ be the indicator of determinant $1$ minus that of determinant $-1$. The matrix $S_n$ is skew-symmetric. On oriented primitive pairs the determinant-one operator restricts to $A_n$ on even functions and $S_n$ on odd functions. The Chinese remainder theorem factors the oriented operator. For coprime $\ell,m>2$ the even space under global negation consequently gives

$$
A_{\ell m}\ \sim\ (A_\ell\otimes A_m)\oplus(S_\ell\otimes S_m).
$$

This parity decomposition already appears in [Nica, §8, p. 18, following Remark 8.2](https://arxiv.org/pdf/1505.05034v2#page=18) for the odd residue setting. The argument here also works for a factor divisible by four. At $(8,3)$ the second summand has rank $18\cdot4=72$ in dimension 96.

For the two-factor formula to hold, the second summand must have spectrum supported on $\pm\sqrt{\ell m}$. Each row of $S_n$ has squared norm $n$, so

$$
\mathrm{tr}(S_n^4)=\|S_n S_n^{\mathsf T}\|_F^2\ge V_n n^2.
$$

Equality requires $S_nS_n^{\mathsf T}=n I$. The same common-neighbor calculation now gives a **difference** of the two indicators, up to the sign chosen for $w$. The terms cancel for $e=1,2$, and $e=n$ contributes only on the diagonal. Any proper divisor $e>2$ yields an off-diagonal of absolute value $e$ at $w=[1,e]$. Transitivity preserves these absolute values. Equality therefore holds precisely when $n$ is prime or $4$.

It follows that within the stated hypotheses with both factors greater than two, the displayed spectrum of Theorem 1.4(ii) holds precisely when each factor is prime or $4$. In that case the symmetric second summand squares to $\ell m I$ and has zero trace, so the two signs have equal multiplicities. Otherwise the product of the fourth traces of the two signed matrices exceeds the proposed contribution.

## Reproduction and limits

- [farey.py](farey.py) checks both ranks by exact rational elimination, the two entries and three controls. [Transcript](farey.txt)
- [fourth.py](fourth.py) uses the other sign representative and directly counts all common-neighbor intersections. It has no dependency on the rank script. [Transcript](fourth.txt)
- [Farey.lean](Farey.lean) checks the hypotheses, vertex count and unequal entries. [FareyTrace.lean](FareyTrace.lean) enumerates the three fourth diagonals at the first vertex, checks vertex counts and proves the resulting totals differ.
- [Fourth.lean](Fourth.lean) proves the equivalence of the primitive-pair tests, sign normalization, vertex transitivity, the diagonal-to-trace identity and the discrepancy for the **actual real adjacency matrices**. [FourthCheck.lean](FourthCheck.lean) checks the two real trace expressions and their difference. These proofs use no native evaluator.
- [Spectrum.lean](Spectrum.lean) proves the real symmetric matrix has a different eigenvalue multiset from the pairwise products with 48 copies each of the two signed square roots of 24. It applies the spectral theorem with multiplicities. Matching those definitions to the printed statement is a reading of the paper. The general parity criterion above is a hand proof. The graph ranks use separate exact computation. [Lean transcript](verified.txt)

Searches for corrections and subsequent treatments also found the same proof in [Stanier's thesis, §4.5, p. 73](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=75). I found no correction in the sources inspected. This does not establish priority or exclude an earlier correction.
