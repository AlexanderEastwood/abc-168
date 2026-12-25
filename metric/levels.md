# Eight answers require fourteen occupied energies

[Detector assumptions](arcparity.md) · [Exact checks](check_levels.py) · [Output](levels_results.txt)

Use the [free minimum](multiread.md) with calibration error $0\le\epsilon<1-1/m$ for every unit input of each label, a pure detector blank, equally weighted answers, simple detector energies and conservation throughout the coupling. The final readout may mix energies. Under these assumptions **eight answers require exactly fourteen occupied energies**. For $m=8^k$ answers with $k\ge2$ the following bounds hold for the minimum number $N$.
```math
 m+8\le N\le 2(m-1).
```
The upper bound uses the binary character construction in the preceding note. These are dimensions in a specified measurement model. A physical principle selecting eight answers would require a separate argument.

## Double counting

Each occupied energy carries a balanced sign list $x\in\{\pm1\}^m$. The blank probabilities make the random list $X$ satisfy
```math
 \mathbb E X_i=0,\qquad \mathbb E X_i X_j=-1/(m-1)\quad(i\ne j).
```
Conversely any such distribution realizes the minimum on the corresponding number of simple levels by the diagonal motion and orthonormal pointer construction in the preceding note. Combine identical lists and count distinct lists. Write $w_x$ for their positive probabilities.

For $Z=x\cdot X$ we have $\mathbb E Z=0$ and $\mathbb E Z^2=m^2/(m-1)$. Since balanced lists differ in an even number of positions, $Z$ is divisible by four. Thus $Z(Z+4)\ge0$ and the term from $X=x$ bounds
```math
 w_x\le M=\frac{m}{(m-1)(m+4)}.
```
Every pair of distinct coordinates is simultaneously positive with probability
```math
 \frac{1+\mathbb E X_i X_j}{4}=\frac{m-2}{4(m-1)}.
```
Dividing by $M$ and rounding up forces at least $d=m/4+1$ lists per pair since $(m-2)(m+4)/(4m)=m/4+1/2-2/m$. Each list supplies exactly $\binom{m/2}{2}$ pairs. Hence
```math
 N\ge\left\lceil d\frac{\binom m2}{\binom{m/2}2}\right\rceil
 =\left\lceil m+5+\frac6{m-2}\right\rceil=m+6.
```

For $m=8$ this is fourteen. Concretely two atoms of size $2/21$ cannot supply probability $3/14$, and the 28 pairs each need three occurrences among lists supplying six pairs each. At equality every pair occurs exactly three times. The positive positions are therefore a $2$-$`(8,4,3)`$ design. Conversely such a design with distinct blocks and uniform weights works, since every point occurs seven times and every pair three times. Uniform weights are forced at this minimum. If two different positive assignments on the same minimal support worked, continuing along the line through them to the boundary of the probability simplex would delete a list while preserving the moment identities.

## A further obstruction for larger powers

For $m\ge64$, assume $N=m+6$. Counting positive pairs through a fixed coordinate shows that its number of positive lists is at least
```math
 \left\lceil\frac{(m-1)d}{m/2-1}\right\rceil=m/2+3 .
```
The same bound holds for negative lists, so both counts are exactly $m/2+3$. On two distinct coordinates the number $n_{++}$ of positive pairs is at least $d$. The count $n_{+-}$ must also be at least $d$, since its probability $m/(4(m-1))$ is exactly $dM$. Thus $n_{++}=d$ or $d+1$.

Join coordinates by an edge if $n_{++}=d+1$. Each vertex has degree
```math
 (m/2+3)(m/2-1)-(m-1)d=m/4-2.
```
There are at most four connected components, since each contains at least $m/4-1$ vertices. On each edge $n_{+-}=n_{-+}=d$, so every list separating the endpoints must have weight exactly $M$. Thus every list of smaller weight is constant on each component and there are at most sixteen such lists.

To bound the number at weight $M$, use the matrix with rows
```math
 \sqrt{w_x}\,(1,\sqrt{(m-1)/m}\,x).
```
The moment identities make the product of its transpose with itself the orthogonal projection onto $\mathbb R\oplus\mathbf 1^\perp$. The product in the other order is therefore also a projection. Take its complementary projection as a Gram matrix and scale its vectors by $1/\sqrt{w_x}$. The resulting vectors $y_x$ satisfy
```math
 \|y_x\|^2=1/w_x-m,\qquad
 y_x\cdot y_z=-1-\frac{m-1}{m}x\cdot z\qquad(x\ne z).
```
For lists of weight $M$ the squared norm is $3-4/m$. For any two such lists $x,z$, equality in the bound from $Z(Z+4)$ forces $x\cdot z=0$ or $-4$. The latter gives identical $y$ vectors, while distinct $y$ vectors have inner product $-1$. Summing one representative of each of $t$ distinct vectors gives squared norm $t(4-4/m-t)\ge0$, hence $t\le3$.

Within a class of $h$ lists sharing a common $y$, the sum of the lists has squared norm $h(m+4-4h)\ge0$. The case $h=m/4+1$ would make an odd number of signs sum to zero in each coordinate since $8$ divides $m$. Thus $h\le m/4$. At most $3m/4$ lists have weight $M$, leaving at least $m/4+6>16$ smaller lists. This contradicts the component count.

## Excluding one more level

Still with $m\ge64$, suppose $N=m+7$. The lower bounds on both positive and negative counts from pairs force every coordinate to have either $m/2+3$ or $m/2+4$ positive lists. Both groups have size $m/2$ since the overall average is $N/2$.

Let $X$ now denote the unweighted matrix with one sign list per row. Define columns $v_i$ by
```math
 v_i(x)=\sqrt{1-w_x/M}\,x_i.
```
The moment identities give
```math
 v_i\cdot v_j=(X^{\mathsf T}X)_{ij}-(m+4)(\delta_{ij}-1/m),
 \qquad \|v_i\|^2=4+4/m.
```
For coordinates in the same group choose as positive the less frequent sign of that group, negating both columns if necessary. Each of these two columns then has $m/2+3$ positive entries. The previous pair bounds put $n_{++}$ at $d$ or $d+1$. Their unweighted dot product is $N-4(m/2+3)+4n_{++}$, hence $-1$ or $3$. Therefore distinct vectors $v_i,v_j$ in this group have dot product $4/m$, since the other value $4+4/m$ gives identical vectors.

Across the two groups, using the original signs, the unweighted dot product is $N-2N+4n_{++}\equiv1\pmod4$. The only possibilities compatible with $|v_i\cdot v_j|\le4+4/m$ are $-3$ and $1$. Thus $|v_i\cdot v_j|\ge2-4/m$.

If five distinct vectors occur in one group, choose any $v_j$ from the other. Form a sum $u$ of the five vectors, each signed to have positive inner product with $v_j$. Then
```math
 25(2-4/m)^2\le (u\cdot v_j)^2\le(20+100/m)(4+4/m).
```
This fails already at $m=64$ and the discrepancy increases thereafter. Thus the matrix of $v_i$ has rank at most eight. Its rank equals that of the sign rows of weight strictly less than $M$. The other rows number at most $3m/4$ by the preceding argument, independent of $N$. Yet $X$ has rank $m-1$ by the second moment identity. This requires $m-1\le8+3m/4$, impossible. Hence $N\ge m+8$.

The [control-covariant problem](orbit448.md) has a different answer because every sign pattern then comes with its whole orbit. The [stability estimate](robustodd.md#stability-of-the-fourteen-level-threshold) bounds the effects of small errors at eight answers.
