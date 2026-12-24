# Seven words, eight encodings and 105 records

A tempting count fails. The [hidden waves](ladder.md) admit exactly eight encodings of lattice index at most two up to shift and sign, giving eight ways to turn successive modes into successive triangles. Each one visits 21 records. Multiplying gives 168, **but the records overlap and 63 are missing**. Here is a classification and a count at every higher precision.

[Relaxing the index restriction](orbits.md) allows full coverage with nine encodings.

## 1. What is being counted?

Use $x=(v-u)/2$, $y=u$ for the [triangle coordinates](../arithmetic/README.md). The inverse is $(u,v)=(y,y+2x)$. A positive primitive triangle in this convention requires positive coprime $x,y$ with $y$ odd. The moves in these coordinates are
```math
 A=\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
 B=\begin{pmatrix}1&1\\2&1\end{pmatrix},\qquad
 C=\begin{pmatrix}1&0\\2&1\end{pmatrix}.
```
These follow by substitution. For background on the spinor representation in Euclid coordinates see [Kocik, Theorem 5.3](https://arxiv.org/pdf/1201.4418#page=12). Products act from the rightmost letter first.

An encoding here is a **fixed nonsingular linear map** taking every positive wave mode $(q,m)$ to such a pair $(x,y)$, with one fixed nonempty word $W$ in the forward moves advancing the mode number by one. This is a requirement on the labels. The field equations impose no map to triangles.

The modes span the lattice $`(q,m/2)\in\mathbb Z^2`$ in these scaled coordinates. Indeed $m$ is even and the first two modes $(3,1),(17,6)$ in that basis have determinant one. So any such map is an integer matrix $S$ in this basis, even if initially allowed real coefficients. Call $`|\det S|`$ its **index**. The recursion implies
```math
 S T_0=W S,\qquad T_0=\begin{pmatrix}3&8\\1&3\end{pmatrix}.
```
We identify encodings that differ only by shifting the mode index and an overall sign, comparing the two-sided extensions by the recurrence. We require positivity on all positive modes for the representative used. Such shifts leave the finite orbits unchanged.

## 2. Exactly seven possible words

Similarity forces determinant one and trace six. Thus the number of Bs is even. Two Bs already have trace six together. Inserting any other letter strictly increases it, since one can rotate the product inside the trace and the remaining product is strictly positive. Without B, a pure power has trace two. A single cyclic pair of runs $A^iC^k$ has trace $2+2ik$. Two or more alternating pairs have trace at least that of $ACAC$, namely 14, by entrywise comparison with omitted letters replaced by identity. This proves the list below is exhaustive. Each word actually occurs.

## 3. All encodings of index at most two

The first four words are identity modulo two. Their smallest possible index is two. For each remaining word it is one. With those minimum indices the complete list, up to the equivalence above, is as follows. The last column gives a quadratic form that equals one along the indicated orbit.

| Row | Word | $(x,y)$ | Index | Form |
|---|---|---|---:|---|
| 1 | BB | $(m,q)$ | 2 | $y^2-2x^2$ |
| 2 | BB | $(q+m,q+2m)$ | 2 | $2x^2-y^2$ |
| 3 | AAC | $(m,q-m)$ | 2 | $(y+x)^2-2x^2$ |
| 4 | ACA | $(2m-q,q-m)$ | 2 | $2y^2-x^2$ |
| 5 | CAA | $(m,q+m)$ | 2 | $(y-x)^2-2x^2$ |
| 6 | ACC | $(m/2,q-m)$ | 1 | $(y+2x)^2-8x^2$ |
| 7 | CAC | $(m/2,q)$ | 1 | $y^2-8x^2$ |
| 8 | CCA | $(m/2,q+m)$ | 1 | $(y-2x)^2-8x^2$ |

For instance row 2 is the [first triangle encoding](ladder.md#2-all-three-moves-enter-through-two-different-encodings) shifted forward by one step, and row 3 is the second encoding there. Each row intertwines by multiplication, is positive at the first mode and stays positive. The indicated pairs are coprime by unimodularity in $(q,m)$ or $(q,m/2)$, and $y$ stays odd.

**Completeness.** If $z$ is the first column of $S$, the second must be $(W-3I)z$. The virtual seed $z$ is obtained by running one step back from the first triangle, so its second entry is odd. For the first four words the second column is even. For the other three, $W-3I$ modulo two has just a one in the upper right corner, so the determinant is odd. Consequently an encoding of index at most two must be unimodular in $(q,m)$ for the first four or in $(q,m/2)$ for the others.

Two unimodular solutions for a word differ on the right by an integral unimodular matrix commuting with the relevant recurrence. In $(q,m)$ all such matrices have rows $(a,2b),(b,a)$, with $`a^2-2b^2=\pm1`$. For norm one these are exactly $`\pm T^k`$, $`k\in\mathbb Z`$, by [descent](ladder.md#1-the-same-integer-matrix) and inversion. Every norm minus one solution is obtained from one of these by multiplying by
```math
 R=\begin{pmatrix}1&2\\1&1\end{pmatrix},\qquad R^2=T.
```
This gives row 2 from row 1. For each of rows 3 through 5 the second row of the map has both entries odd, so multiplication by $R$ makes the coefficient of $q$ even. Since $m$ is even this gives even $y$ and fails. In $(q,m/2)$ the commuting matrices have rows $(a,8b),(b,a)$. Norm minus one is impossible modulo eight, and every norm one solution is $`\pm T_0^k`$ by the same descent with $m=2b$. This finishes the classification.

## 4. The exact overlap at every precision

For the [records](../arithmetic/README.md#all-branch-compatible-refinements-at-one-odd-prime) $`X_{7,s,r}`$, $`1\le s\le r`$, the number of distinct records covered by these eight rows is
```math
\boxed{\quad 7^{r-s}\big(24\cdot 7^{s-1}-8-7^{\lfloor s/2\rfloor}\big).\quad}
```
For a triple modulo seven this is always five eighths of the full record, however many direction digits are retained. At $s=r=2$ it is 153 out of 1,176.

**Proof.** A triple modulo $7^s$ specifies a pair up to sign, and the change to $(x,y)$ is invertible there. Each row has full pair period and direction period $`3\cdot7^{r-1}`$ modulo $7^r$ by the [valuation calculation](ladder.md#3-why-seven-and-forty-nine-occur-together-here). The pair period is odd so no iterate reaches the negative of the initial pair. Dividing the period at $r$ by the period at $s$ gives exactly the number of direction lifts. Hence every visited triple at level $s$ occurs with all $7^{r-s}$ finer directions over it, including in a row where it is shared. It suffices to count triples at $s=r$.

Modulo seven, direct evaluation on the three steps gives twelve triples that occur once, plus the following repetitions, displayed by pair representatives up to sign.

| Pair | Rows |
|---|---|
| $(0,1)$ | 1, 3, 5, 6, 7, 8 |
| $(1,1)$ | 2, 4, 6 |
| $(1,-1)$ | 2, 4, 8 |

Above each pair a row visits all solutions of its form equal to one reducing to that pair. Indeed a partial derivative is a unit by homogeneity and the value one. For each new digit there are exactly seven lifts by the resulting single nonzero linear equation on two digits, matching the orbit size. Choose the sign reducing to the displayed representative.

At each of the last two pairs the three gradients are pairwise independent modulo seven. At the first pair the gradients have the form $(d,2)$ with $d=0,2,-2,4,0,-4$ in table order. Independent pairs of gradients allow exactly one common lift per digit, the same small integer point already displayed. The exception is rows 1 and 7. Subtracting their equations gives $6x^2=0$ modulo $7^s$, so $x$ is divisible by $`7^{\lceil s/2\rceil}`$ and $y=1$. This gives $`7^{\lfloor s/2\rfloor}`$ common lifts including $(0,1)$.

Subtract five repeats at the sixfold point, two at each threefold point, and one at each further double point. This gives the formula. Even though tagging the eight rows separately yields 168 tagged positions at $(s,r)=(1,2)$, those tags would be extra information.

Run `python3 -I -B metric/check_words.py` for the [checks](check_words.py) and [results](words_results.txt).
