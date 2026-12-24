# Nine encodings can visit all 168 readings. A uniform mixture needs twenty.

The [hidden wave ladder](ladder.md) has a simple obstruction to an eight-way partition. Every cycle with index coprime to seven spends a third of its time on two special directions, where a uniform reading spends only a quarter. This holds even after relaxing the [unimodular restrictions](words.md) and allowing every rational linear map taking the ladder to primitive triangles and intertwining one step with a fixed positive word in A, B and C.

| Question for the 168 readings | Sharp answer |
|---|---:|
| Fewest encodings that visit every reading, allowing different words | 9 |
| Fewest if every encoding uses the same word | 20 |
| Smallest maximum lattice index allowing full coverage | 41 |
| Fewest encodings giving a uniform distribution by weighted cycle averages | 20 |
| Least total variation from uniform if all indices are coprime to 7 | 1/12 |

These are counts of mathematical descriptions of one sequence. There is no physical rule here for drawing a mode or choosing an encoding.

The [uniform sampling theorem](uniform.md) treats every higher precision. At 168 it also shows that a uniform distribution costs at least 322 in maximum index.

## 1. All maps on the orbit

Use the lattice coordinates $(q,m/2)$, whose step is $`T'=\begin{pmatrix}3&8\\1&3\end{pmatrix}`$. Write $z=(X,Y)^t$ with $(u,v)=(Y,2X+Y)$. A primitive triangle needs $X,Y>0$, $Y$ odd and $`\gcd(X,Y)=1`$. Take any [one of the seven words](words.md) $W$ acting on $(X,Y)$ with trace 6 and determinant 1. A rational linear encoding $S$ obeying $ST'=WS$ has columns
```math
S=\big[z,\ (W-3I)z\big],\qquad D_W(z)=\det S=\det(z,Wz).
```
The first column determines the second, and $(W-3I)^2=8I$ proves the converse. The first positive mode has image $Wz$. Hence $z$ is integral and primitive with odd $Y$, since $W^{-1}$ preserves these conditions. Conversely these conditions and positivity of $Wz$ suffice. All $W$ have positive entries and preserve the parity of $Y$. The index $`|D_W(z)|`$ on **this lattice** is nonzero by irrational eigenvalues and constant under $`z\mapsto Wz`$.

At odd precision, changing from $(X,Y)$ to $(u,v)$ is invertible. The [record](../arithmetic/README.md) $`X_{7,s,r}`$ retains $z$ up to sign modulo $7^s$ and its direction modulo $7^r$, with $`1\le s\le r`$. Every primitive residue pair lifts to an admissible positive seed. Choose a positive odd representative of $Y$, then choose $X$ positive in its required residue class and congruent to one modulo each prime dividing $Y$ other than seven. Primitivity at seven handles the remaining prime. The seed at step zero is reached again in the finite record by a positive iterate.

## 2. Periods and the cost of fixing one word

Put $h=r-s$ and $`k=\nu_7(D_W(z))`$. The exact period is
```math
L=3\cdot 7^{r-1-\min(k,h)}.
```
Indeed $W$ has eigenvalues 2 and 4 modulo seven, both of order three even up to sign. Also
```math
W^3=I+7(5W-I),\qquad
W^{3\cdot 7^a}=I+7^{a+1}(b_a I+c_a W),
\quad (b_a,c_a)\equiv(-1,5)\pmod 7 .
```
The second identity follows by raising to the seventh power inductively. The bracket is invertible modulo seven. Thus the vector returns at precision $s$ exactly when $`a+1\ge s`$, and the direction at precision $r$ when $`a+1+k\ge r`$, by taking the determinant against $z$. This tests every possible period since the period divides $`3\cdot7^{r-1}`$ and is a multiple of three.

For one fixed word the required number of encodings is the number of cycles,
```math
(8+12h)7^{s-1}.
```
When $h=0$ divide $`24\cdot 7^{2s-2}`$ by the common period. When $h>0$ there are $`6\cdot7^{r-1}`$ directions with $k=0$. The two eigenlines are simple roots of the quadratic in slope given by $`D_W=0`$ modulo seven. Each lifts uniquely by one digit at a time, since its derivative is a unit. Hence there are $`12\cdot7^{r-1-k}`$ directions at each $`1\le k\lt h`$, and $`2\cdot7^s`$ with $`k\ge h`$. Multiply each count by $`3\cdot7^{s-1}`$ possible scales per direction and divide by its period to obtain the formula.

## 3. Why eight encodings cannot suffice at 168

Call $X=0$ and $Y=0$ modulo seven the two axes. For each word every matrix entry is nonzero modulo seven. Therefore neither axis is fixed or taken to the other, also true of the inverse. On the eight projective directions modulo seven there are two fixed eigenlines and two cycles of length three. Each length-three cycle contains exactly one axis.

For $r>s$, a generic encoding ($`k=0`$) visits $`2\cdot 7^{r-1}`$ readings off the axes. An eigenline encoding ($`k>0`$) stays off the axes but visits at most $`3\cdot7^{r-2}`$ readings. There are $`18\cdot7^{s+r-2}`$ readings off the axes. Dividing gives a lower bound of **$`9\cdot7^{s-1}`$ encodings**, even if words can vary.

These nine seeds attain the bound for $s=1$ and every $r>1$. Pairs in the last column represent base readings up to sign.

| Word | Seed $(X,Y)$ | $`D_W`$ | Three base readings |
|---|---|---:|---|
| AAC | (1,1) | −4 | (0,3) (1,1) (1,4) |
| AAC | (3,1) | 4 | (1,6) (3,0) (3,1) |
| ACA | (4,3) | −4 | (0,1) (3,3) (3,4) |
| ACC | (1,3) | −17 | (1,0) (1,3) (2,3) |
| ACC | (1,5) | −41 | (1,5) (3,0) (3,2) |
| ACC | (5,3) | 31 | (0,2) (2,2) (2,4) |
| CAA | (2,5) | −2 | (0,1) (2,5) (2,6) |
| CCA | (1,9) | −41 | (1,2) (3,0) (3,5) |
| CCA | (2,1) | 23 | (2,0) (2,1) (3,6) |

The three readings per row cover all 24 base readings between them. Each row visits every direction lift of each of its base readings by the period formula. For $s>1$, multiply each seed modulo $7^r$ by each of the $7^{s-1}$ factors $1+7j$ for $`0\le j<7^{s-1}`$, then lift to primitive positive seeds as in section 1. These factors preserve direction and supply every scale lift modulo $7^s$. This proves sharpness. For $r=s$, the common period already gives the optimum $`8\cdot7^{s-1}`$ with a single word.

## 4. Why index 41 is unavoidable

Consider the record at $(s,r)=(1,2)$ of $(52,9)$. Its base pair is $(3,2)$ and its slope $Y/X$ is 3 modulo 49. Two representatives differ modulo 49 by a scalar congruent to $`\pm1`$ modulo seven. Therefore $`D_W`$ is fixed modulo seven and, when divisible by seven, fixed modulo 49 by homogeneity. These tests use any representative, here $(3,9)$ modulo 49.

Separately, odd $Y$ in an actual seed forces $`D_W\equiv2,6\pmod8`$ for BB, $`D_W\equiv4,12,14\pmod{16}`$ for words with two As, and $`D_W\equiv7\pmod8`$ for words with two Cs. These follow by substitution into $`D_W=cX^2+(d-a)XY-bY^2`$ for $`W=\begin{pmatrix}a&b\\c&d\end{pmatrix}`$.

| Word | Required residue of $`D_W`$ | Candidates of absolute value at most 41 after parity |
|---|---|---|
| BB | 21 mod 49 | none |
| AAC | 42 mod 49 | none |
| ACA | 2 mod 7 | −12, 30 |
| CAA | 6 mod 7 | −36, 20 |
| ACC | 1 mod 7 | −41, 15 |
| CAC | 5 mod 7 | −9 |
| CCA | 14 mod 49 | none |

No prime 3 or 5 can divide the index. Otherwise the primitive seed gives an eigenline at that prime, impossible since the discriminant 32 is a nonsquare there. This leaves only $-41$. The nine seeds already attain the bound. By projection the same cutoff holds for every $`X_{7,1,r}`$ with $r>1$.

The [exhaustive computational check](check_orbits.py) compares these necessary congruences on every record with actual seed witnesses. The bounds match separately on all 168 records. With any number of encodings the cumulative counts change only as follows.

| Maximum index | 1 | 2 | 4 | 7 | 14 | 17 | 28 | 41 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Reachable readings | 49 | 105 | 147 | 149 | 155 | 162 | 164 | 168 |

## 5. Visiting and sampling differ

Choose an encoding with any probabilities, then sample uniformly along its finite cycle. At 168, uniform sampling of readings would put mass $1/4$ on the axes. Generic cycles place $1/3$ there, eigenline cycles zero. Thus a uniform mixture needs generic mass $3/4$ and eigenline mass $1/4$. A cycle of length $L$ can contribute at most $L/168$ under uniformity. This requires at least six generic cycles of length 21 and fourteen eigenline cycles of length three. A single fixed word with each cycle weighted by its length divided by 168 attains **twenty**.

If all indices are coprime to seven, the axis event gives total variation distance at least $1/12$ from uniform. This is sharp. Mix the 42 generic cycles equally. The fixed slopes $Y/X$ modulo seven for BB, AAC, ACA, CAA, ACC, CAC, CCA respectively are
```math
(3,4),\ (2,3),\ (2,5),\ (4,5),\ (4,6),\ (1,6),\ (1,3).
```
Every axis reading occurs in seven cycles and each other reading in four or five. The latter probabilities are at most $`5/(42\cdot21)<1/168`$, so all excess lies on the axes. The same argument works at higher directional precision by mixing all generic cycles equally.

The minimum number of encodings with freely chosen words therefore distinguishes equal precision from an extra direction digit. It cannot distinguish one extra digit from many, or turn a choice of mathematical descriptions into a law of measurement.

Run `python3 -I -B metric/check_orbits.py` for [exact checks](check_orbits.py) and [results](orbits_results.txt).
