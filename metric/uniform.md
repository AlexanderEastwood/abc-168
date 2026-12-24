# Uniform sampling costs twelve more cycles per extra direction digit at base precision seven

Follow a [primitive linear encoding](orbits.md) around its finite cycle, giving each point equal probability. Choose the encoding with arbitrary probabilities. How many encodings of positive weight are needed for an exactly uniform reading?

**Theorem.** On the [record](../arithmetic/README.md) $`X_{7,s,r}`$, $`1\le s\le r`$, the minimum is
```math
(8+12(r-s))7^{s-1}.
```
Allowing all [seven words](words.md) gives the same minimum as fixing one. Every minimizing family partitions the record into disjoint cycles.

| Triple modulus | Direction modulus | Readings | Minimum to visit all | Minimum for uniform sampling |
|---:|---:|---:|---:|---:|
| 7 | 7 | 24 | 8 | 8 |
| 7 | 49 | 168 | 9 | 20 |
| 7 | 343 | 1,176 | 9 | 32 |
| 49 | 49 | 1,176 | 56 | 56 |

Even the same number of readings can have different sampling costs. At fixed triple precision each extra direction digit costs $`12\cdot7^{s-1}`$ cycles. The assumption of uniform sampling along a cycle is essential. The [integer checks](check_uniform.py) reproduce the tables and finite certificates below. The theorem supplies no physical law requiring this distribution or a particular cost budget.

## 1. What uniformity forces after projection

Write $h=r-s$. The [period calculation](orbits.md) proves the result for $h=0$ by equal cycle sizes, and gives the upper bound for every $h$ by taking all cycles of one word with weights proportional to their lengths. Assume $h>0$.

Project to $`X_{7,1,r}`$ by retaining only one digit of scale and all digits of direction. The uniform target projects to uniform, since each point has $7^{s-1}$ preimages. Each cycle average projects to the average on its projected cycle, possibly traversed repeatedly.

A generic cycle has $`k=\nu_7(\det(z,Wz))=0`$. As in [the covering argument](orbits.md), it spends a third of its time on the axes. Cycles based on eigenlines ($`k>0`$) avoid them. The uniform target gives the axes one quarter, forcing total generic mass $3/4$ and eigenline mass $1/4$.

Now fix a nonaxis slope $`\delta=Y/X\bmod 7`$. Each projected generic cycle visits all higher direction lifts equally at each base pair it meets. Subtracting their contributions from uniform leaves a combined eigenline contribution constant across the direction lifts at each scale. All eigenline cycles at $`\delta`$ give equal total weight to each of the three scales, since each step multiplies $X$ modulo seven by 2 or 4. Thus the remainder is constant across all lifts and all scales at $`\delta`$.

Sections 2 and 3 prove that **each individual word's eigenline contribution at this slope must also be constant**, even if several words share the slope.

## 2. Separating the words at the first direction digit

Represent the three scale classes $`X\bmod 7`$ up to sign by $`\sigma\in\{1,2,4\}`$. Write the slope modulo 49 as $`\delta+7j`$. For each word fixing $`\delta`$, the slope has a unique fixed lift $`\delta+7f_W`$ modulo 49. The entries in this table are $`f_W`$.

| $`\delta`$ | BB | AAC | ACA | CAA | ACC | CAC | CCA |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | | | | | | 4 | 3 |
| 2 | | 1 | 6 | | | | |
| 3 | 1 | 5 | | | | | 4 |
| 4 | 5 | | | 1 | 2 | | |
| 5 | | | 0 | 5 | | | |
| 6 | | | | | 3 | 2 | |

For $`W=\begin{pmatrix}a&b\\c&d\end{pmatrix}`$ the multiplier of $X$ modulo seven is $`\mu=a+b\delta\in\{2,4\}`$. The slope update $`t\mapsto(c+dt)/(a+bt)`$ has derivative $`\mu^{-2}=\mu`$ modulo seven at the fixed slope. Expanding about the fixed lift gives
```math
(\sigma,j)\longmapsto (\mu\sigma,\ f_W+\mu(j-f_W))\pmod 7 .
```
Let $`q_W(j)`$ be the projected eigenline mass from this word at scale one and digit $j$, summing over finer lifts. Invariance around the cycles makes its mass at $`(\sigma,j)`$ equal to $`q_W(f_W+\sigma^{-1}(j-f_W))`$.

Set $`u=j/\sigma`$. By section 1, for each $`\sigma`$ the sum
```math
\sum_W q_W\big(u+(1-\sigma^{-1})f_W\big)
```
is independent of $u$. Put $`\zeta=\exp(2\pi i/7)`$ and $`\widehat q_W(\ell)=\sum_u q_W(u)\zeta^{-\ell u}`$. At any $`\ell\ne0`$ modulo seven, the three equations for the coefficients $`\widehat q_W(\ell)`$ have columns
```math
(1,x_W,x_W^3)^t,\qquad x_W=\zeta^{-\ell f_W},
```
after ordering the rows by $`\sigma^{-1}=1,2,4`$. Each row of the table gives two or three distinct centers. Two columns are independent by their first two entries. For three columns, the determinant is the Vandermonde product times $`x_1+x_2+x_3`$. Three unit complex numbers can sum to zero only when spaced by a third of a turn, impossible for seventh roots. Thus every nonconstant Fourier coefficient vanishes for each word separately.

## 3. Lifting the result and counting the costs

For any digit $`j\ne f_W`$, the valuation $k$ for that word is exactly one. Its projected cycle has length $`3\cdot7^{r-2}`$ and visits three different scales modulo seven, returning to the same scale and digit every third step. Consequently it covers every one of the $7^{r-2}$ higher direction lifts over each of those three points. The word's contribution there is constant across the lifts. At $`j=f_W`$, every other word fixing $`\delta`$ is away from its own fixed lift, by the table. Subtracting their contributions from the combined constant mass proves constancy there too. Together with section 2 this proves the claimed uniformity for each word at each eigenline.

The bins $`1\le k\lt h`$ and $`k\ge h`$ can be read from direction alone once the word is specified. In a uniform lift of an eigenline, one of seven possible next digits continues the root of $`\det(z,Wz)=0`$ at each step. Thus the conditional fraction with exact $k$ is $6/7^k$ for $`1\le k\lt h`$, and the fraction with $`k\ge h`$ is $1/7^{h-1}$. These fractions hold for every active word and eigenline, so they determine the total mixture masses even before projection.

Write $`N=24\cdot7^{s+r-2}`$. A cycle of length $L$ can carry weight at most $L/N$ under exact uniformity, since every state has probability $1/N$ and the weights are nonnegative.

| Bin | Required mass | Cycle length | Minimum encodings |
|---|---:|---:|---:|
| $k=0$ | $3/4$ | $`3\cdot7^{r-1}`$ | $`6\cdot7^{s-1}`$ |
| Each $`1\le k\lt h`$ | $`6/(4\cdot7^k)`$ | $`3\cdot7^{r-1-k}`$ | $`12\cdot7^{s-1}`$ |
| $`k\ge h`$ | $`1/(4\cdot7^{h-1})`$ | $`3\cdot7^{s-1}`$ | $`14\cdot7^{s-1}`$ |

Summing gives the theorem. Equality requires every used cycle to saturate its weight bound, leaving no room for overlaps.

## 4. How large an index must uniform sampling allow?

The index is $`|D_W|=|\det(z,Wz)|`$ on the [lattice](orbits.md) with coordinates $(q,m/2)$. Fix $s=1$. For every $`r\ge2`$, the smallest possible maximum index among all uniform mixtures, even with arbitrarily many encodings, is
```math
46\cdot 7^{r-1}.
```
This is **322 at 168 readings**, where visiting every reading only requires index 41. The bound is attained at the same time as the minimum number of encodings.

**Lower bound.** Some word contributes positive eigenline mass. At such a slope, sections 2 and 3 force its mass to cover every direction lift and scale. Choose a root $`t_0`$ of $`P(t)=D_W(1,t)`$ modulo $7^{r-1}$ above that slope. At base scale one consider all seven slopes $`t=t_0+7^{r-1}j`$ modulo $7^r$. For the actual pair at any such reading,
```math
\frac{D_W(X,Y)}{7^{r-1}}\equiv
\frac{P(t_0)}{7^{r-1}}+P'(t_0)j\pmod7.
```
Indeed $`D_W(X,Y)\equiv X^2P(t)\pmod{7^r}`$ and $`X\equiv\pm1\pmod7`$. The derivative is a unit. Hence all seven residues for the signed quotient are necessary.

Write $`D_W=7^{r-1}n`$. Apply the [parity tests](orbits.md), and remove $n$ divisible by 3, 5, 11, 13 or 19. At each of these primes 32 is a nonsquare, so a primitive pair cannot give an eigenline. Testing $`-45\le n\le45`$ now leaves the following possible residues of $n$ modulo seven. Both parities of $r-1$ suffice because $`7^2\equiv1\pmod{16}`$.

| Word | Odd $r-1$ | Even $r-1$ |
|---|---|---|
| BB | 0,1,2,5,6 | 0,1,2,5,6 |
| Two As | 0,2,3,4,6 | 0,1,3,4,5 |
| Two Cs | 0,1,3,4,5,6 | 0,1,2,3,4,6 |

Every row misses a residue. Allowing $`|n|=46`$ completes only the BB row. Thus at the optimum every eigenline contribution uses BB.

**Construction.** Write $`\beta=Y+X\sqrt2`$ with norm $`N(\beta)=Y^2-2X^2`$. Then $`D_{BB}=-2N(\beta)`$ and BB acts by multiplication by $`3+2\sqrt2`$. For each $`k=0,\ldots,r-1`$ take
```math
\beta=(3\pm\sqrt2)^k\,\alpha\,\epsilon,\qquad
\alpha\in\{1,5+2\sqrt2,5+\sqrt2\},\qquad
\epsilon\in\{1,1+\sqrt2\}.
```
Use both signs for $k>0$ and just one at $k=0$. Add the two final seeds $`(3\pm\sqrt2)^r`$.

All have odd $Y$. A prime dividing both coordinates would have its square dividing the norm, whose absolute value is $7^k$ times 1, 17 or 23. Seven cannot divide both coordinates, since evaluating at one of the two square roots $`\pm3`$ of 2 modulo seven gives a nonzero product. We can make both coordinates positive by applying BB sufficiently often. The real value of each seed is positive and grows under the step while its conjugate tends to zero. Shifting does not affect the cycle or the index.

At $k=0$ the six values of $`D_{BB}`$ modulo seven are distinct and nonzero. At each $`0\lt k\lt r`$ the signs select opposite eigenlines, since the vanishing evaluations modulo seven are opposite. On each line the six residues of $`D_{BB}/7^k`$ modulo seven are again distinct and nonzero. These residues are well defined on each record by homogeneity and fixed along each cycle. The last two seeds have $k=r$, one on each eigenline. Thus these cycles are all distinct. Their count $6+12(r-1)+2$ exhausts the cycles of BB. Their maximum index is $`46\cdot7^{r-1}`$, as claimed.

**How much of the middle move is forced?** At the optimal index limit every eigenline cycle must use BB, so it carries at least a quarter of the probability in total. This fraction is sharp. Retain just the BB eigenline cycles above and replace the six generic BB cycles by these six generic ones.

| Word | Three seeds $(X,Y)$ | Absolute indices |
|---|---|---|
| AAC | $(3,1),(2,3),(1,5)$ | 4, 34, 68 |
| ACC | $(1,1),(5,3),(4,1)$ | 1, 31, 47 |

AAC covers the three slopes $0,5,6$ and ACC covers $`1,2,\infty`$ modulo seven. Within each word the three cycles give different scales at each of its slopes, by direct reduction. Each meets every higher direction lift by the period formula. The BB eigenline cycles supply slopes 3 and 4. Weight each cycle by length divided by the record size. Thus one can minimize both costs and give the remaining three quarters to words without a B. Mixing this ensemble with the all-BB construction realizes any BB mass from a quarter to one at the same index limit, if the number of encodings is unrestricted.

## 5. The base record has three different thresholds

At $s=r=1$ the smallest maximum indices for mere coverage, uniform mixtures and disjoint partitions are respectively **17, 41 and 46**. Here is a finite certificate using only the 24 base pairs up to sign.

For each word and base pair, retain its three-cycle if the pair's determinant modulo seven matches some signed index within the chosen bound passing the parity and prime tests of section 4. This gives a superset of all possible cycles, independently of the size of a seed.

* At index 16 the retained cycles meet only 23 readings. At 17 actual primitive seeds with both coordinates between one and seven cover all 24.
* At index 40 give $-1$ to $(0,3),(1,0),(3,2),(3,5)$ up to sign, $+1$ to $(1,3),(1,4)$ up to sign, and zero elsewhere. Every retained cycle has nonnegative sum, while the uniform mean is negative. At 41 the check gives a mixture of 19 actual encodings with probabilities in units of $1/96$.
* At index 45 no disjoint cover exists. The check takes the first uncovered pair and branches over every retained cycle through it disjoint from the cycles already chosen. At 46 the BB construction above also works at $r=1$.

Run `python3 -I -B metric/check_uniform.py` for [exact checks](check_uniform.py) and [results](uniform_results.txt). The script also constructs the actual incidence matrix of all eigenline cycles at each base slope for $s=1$ and $r=2,3,4$. A rank lower bound modulo 101 matches the rational upper bound from the common partitions. This independently checks that the only linear relations come from equating the sums of all cycle indicators for each word.
