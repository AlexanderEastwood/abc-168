# What do 25 random moves erase?

Choose A, B and C independently, each with probability $1/3$. Use the [rational rotations](densehopf.md) assigned using the children of $(3,4,5)$. Each word produces a rotation $Y$ in five dimensions and a permutation $P$ of the 168 records. Suppose we then learn **the entire permutation**. How much of the average rotation remains predictable?

**25 moves is the sharp threshold for the conditional mean rotation to have Frobenius norm below 0.01 for every permutation.** In particular this holds even if the word returns every record at once. For any unit arrow, the conditional mean of its rotated direction has length below 0.01. Every individual rotated arrow still has length one.

| Requirement for all 115,248 attainable permutations | First length, also sufficient at every later length |
|---|---:|
| Each probability within 1% of the uniform probability, in relative error | 23 |
| Conditional mean matrix norm below 0.01 | 25 |
| Below 0.001 | 30 |
| Below 0.0001 | 36 |
| Below 0.00001 | 41 |
| Below 0.000001 | 47 |

Each conditional test also requires that every permutation have positive probability. These are exact thresholds for the stated **first moment** and probabilities. The thresholds say little about arbitrary detector measurements. Opposite vectors can average to zero while retaining substantial information. The rotation law at finite length has finite support. See [the degree-dependent estimate](ratehopf.md) for other moments and different probabilities.

There is also a bound beyond the table. At $25k$ or more letters, $`k\ge1`$, every conditional mean has Frobenius norm below $100^{-k}$. Indeed split into $k$ independent segments of length at least 25. Given all their permutations, the conditional mean of the product is the product of the conditional means. Use submultiplicativity of the norm. Given just the final permutation, the answer is a convex mixture of those products.

[Two arrows](arrows.md) still remember a signed area at 25 steps, even when all the records return. A second-moment test gives a different threshold.

## 1. A recurrence that keeps track of the entire permutation

Use the [finite group](densehopf.md#4-a-random-walk-using-only-forward-moves) $K$ of pair matrices modulo 49 with determinant $`\pm1`$, identifying opposite signs. Its order is $m=115248$. Put
```math
 p_n(b)=\Pr(P=b),\qquad X_n(b)=\mathbb E[Y\,\mathbf1_{\{P=b\}}].
```
Initially the only nonzero entries are $`p_0(1)=1`$ and $`X_0(1)=I_5`$. For each $`b\in K`$, average the three predecessor contributions
```math
 p_{n+1}(b)=\tfrac13\sum_{L=A,B,C}p_n(L^{-1}b),
 \qquad
 X_{n+1}(b)=\tfrac13\sum_{L=A,B,C}\rho(L)X_n(L^{-1}b).
```
Use $L$ in the finite action in the subscripts. The largest relative probability error cannot increase. Where all probabilities are positive the conditional matrices $`X_n/p_n`$ update by convex combinations of left rotations of the old ones, so their maximum Frobenius norm cannot increase either. This proves persistence and allows us to certify sharpness by checking a successful step and a failure one step earlier.

## 2. A certificate using integer rounding

Measure everything in units of $`1/L_*`$ for $`L_*=10^{15}`$. Start with the exact scaled data. At every step compute the whole three-term update using the preceding integer table, then truncate each resulting entry toward zero. One can do this with integers alone. In each column add the A predecessor to the row-reversed B predecessor and the row-reversed C predecessor with alternating signs $+,-,+,-,+$. On rows 1 and 2 apply the integer rotation numerator for $(5,12,13)$ and divide by 39. On rows 3 and 4 use $(15,8,17)$ and divide by 51. Divide row 5 and the probability sum by three. This is the recurrence since the three assigned rotations are $U,UV,UVW$.

The largest probability error in scaled units is at most $n$. The maximum over $K$ of the Frobenius error of the scaled matrices is at most $5n$. Indeed each step before truncation is nonexpansive in the respective maximum norm, since the three rotations are orthogonal. Truncation contributes at most one per scalar and at most $`\sqrt{25}=5`$ per matrix. The estimate holds even for probabilities or individual signed entries that are extremely small.

In the [table](walkmix_table.txt) each row gives $n$, minimum and maximum integer probabilities $l,h$ and maximum squared integer matrix norm $Q$. The exact maximum conditional norm lies between
```math
 \frac{\sqrt Q-5n}{h+n}
 \quad\text{and}\quad
 \frac{\sqrt Q+5n}{l-n}
```
for the indicated steps with $l>n$. For the lower estimate take a permutation attaining the largest integer matrix norm. For the upper estimate bound all denominators from below. Neither estimate requires the extrema to occur at the same permutation. For instance, steps 24 and 25 give
```math
 \frac{\sqrt{8290177447166300}-120}{8708724411+24}>0.01,\qquad
 \frac{\sqrt{6181527710670312}+125}{8643689900-25}<0.01 .
```
The [Python check](check_walkmix.py) verifies all the comparisons by squaring positive quantities and using integer arithmetic. For the probability threshold it compares $m$ times the bounds on the scaled probabilities to $`0.99L_*`$ and $`1.01L_*`$.

## 3. Regenerating the certificate

The [C++17 enumerator](walkmix.cpp) is part of the computation. It lists all allowed pair matrices up to sign and checks that each of the three inverse maps permutes them. For a predecessor matrix the inverse moves on its two rows $(r,s)$ are $(r,s-2r)$, $(s-2r,r)$ and $(2r-s,r)$, respectively. The largest absolute intermediate numerator is at most $`3(15+8)(L_*+235)`$, well within signed 64-bit range. Squaring is needed only at steps 22 through 47. At those steps, before squaring, each matrix entry is checked to be strictly below 600 million in magnitude, so the sum of 25 squares is below $`9\cdot10^{18}`$. Run from the repository root with assertions enabled.

```sh
c++ -O3 -std=c++17 metric/walkmix.cpp -o /tmp/abc168-walkmix
/tmp/abc168-walkmix | diff -u metric/walkmix_table.txt -
python3 -I -B metric/check_walkmix.py
```

The ordinary repository check reads the saved table and verifies the inequalities. Regenerating all entries requires the separate compiler step. [Recorded comparisons](walkmix_results.txt)
