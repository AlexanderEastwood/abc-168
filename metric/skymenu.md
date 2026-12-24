# Exactly nine choices for the last direction

Fix two meridians in the [short-beam experiment](skyrecord.md). On the first we read the intensity of a complex polynomial $p$ of degree at most four at nine distinct real positions. Only then do we pick **one** extra position $`z=\zeta t`$ on the second meridian, $t>0$, from a menu set up in advance. Use $`\zeta=c+is=(5+12i)/13`$. Recovery means finding $p$ up to a common phase for every input, including repeated roots.

**The smallest menu has nine entries.** Almost every list of nine works, and we give an explicit construction. Every list of eight fails for some input. Thus four feedback bits suffice and three cannot suffice in this exact two-stage experiment with a fixed-length binary instruction to choose the last beam at an actuator without other information. This counts the choices for one beam. The controller also needs access to the first nine readings.

We assume ideal leading area coefficients. There is no bound on the precision needed to set the directions or resolve intensities.

## 1. Why nine suffice

The initial intensities determine the polynomial $`p(z)\overline{p(\bar z)}`$ by interpolation. In the nonzero case fix its positive leading scale and list the at most sixteen candidate phase classes by splitting conjugate roots, as in [the two-meridian inverse](skyrecord.md#2-exactly-when-two-sets-of-eight-work). Each nonreal conjugate pair of multiplicity $m$ gives $`m+1\le2^m`$ choices. The sum of these $m$ is at most four. In the zero case we are done.

For a fixed list of candidates call a slope **bad** if it gives equal intensities for any two different classes. The feedback rule simply compares the predictions and picks the first slope that is not bad. If every option is bad, no decision based solely on the initial readings can guarantee recovery. Different options may have different colliding pairs.

The real and imaginary parts of the four roots, padded with real zeros if needed, generate a field $K$ over $`\mathbb Q`$ of transcendence degree at most eight. Monic representatives suffice here since the leading modulus is common. For a colliding pair $`p_1,p_2`$ the difference
```math
 |p_1(\zeta t)|^2-|p_2(\zeta t)|^2
```
is a polynomial over $K$ in real $t$. It cannot vanish identically by [reflection on the two lines](skyrecord.md#2-exactly-when-two-sets-of-eight-work). See also [Bodmann and Hammen, section 2](https://arxiv.org/pdf/1302.5487#page=3) for this reflection method in fixed-frame phase retrieval. Every bad slope is therefore algebraic over $K$. If all nine were bad they would be algebraically dependent over $`\mathbb Q`$. Choosing nine algebraically independent positive slopes suffices. This holds for almost every list in any open positive box because there are countably many nonzero rational polynomials, each with zero set of measure zero.

### One explicit menu

For $`j=1,\ldots,9`$ take
```math
 t_j=1+\sum_{k=1}^\infty 2^{-(9k+j)!}.
```
Here is a proof of algebraic independence that also specifies these numbers without a random choice. Truncate all series just after each successive term in order of increasing factorial argument $n$. Write $`x_n`$ for the resulting nine-vector. Every coordinate has denominator dividing $2^{n!}$, while the distance from the limit is $O(2^{-(n+1)!})$.

Suppose a nonzero polynomial with integer coefficients vanishes at the limit and choose one of smallest total degree $d$. By bounded first derivatives its values at $`x_n`$ are $O(2^{-(n+1)!})$. Any nonzero value has absolute value at least $2^{-d n!}$, so all sufficiently late values vanish. In each coordinate there are infinitely many consecutive truncations differing just in that coordinate. The corresponding difference quotients give zero partial derivatives at the limit. Some partial derivative is a nonzero polynomial of smaller degree, a contradiction. An invertible rational affine rescaling of each coordinate preserves independence and can put each slope into any prescribed open interval.

### Integer and rational menus

Algebraic independence was a sufficient condition. There are even menus with nine positive **integer** slopes. Here is a finite proof giving a loose size bound. For any set of $N$ positive rational numbers, choosing nine independent uniform entries with replacement has probability of failure at most
```math
 \frac{720^9\cdot9\cdot 2^{60}}{N}.
```
In particular $N=2^{150}$ suffices for existence. Affine rescaling of the **grid before choosing** allows all these rationals to be in a prescribed open interval. This argument says nothing about noise.

To verify the bound, pad the monic candidates to degree four with common roots at zero. Every candidate then chooses one of each of four pairs $`x_l\pm i y_l`$, with the eight real variables collectively denoted by $X$. The $`\binom{16}2=120`$ possible pairwise intensity differences on the rotated line have coefficients polynomial in $X$ of degree at most eight over $`\mathbb Q`$. Their constant and degree-eight terms cancel. Divide each by $t$, giving degree at most six in $t$.

For an unsuccessful menu, at each position $j$ fix one colliding pair of inequivalent candidates and its actual polynomial degree $`d_j`$ after specialization to $X$. This degree lies between one and six. There are at most $720^9$ patterns of such choices. For a fixed pattern truncate the polynomials to the given degrees. Every true failure of that pattern obeys the truncated equations with nonzero leading coefficients $`a_j(X)`$.

We exhibit a single nonzero polynomial relation of total degree at most $9m$ on all nine-tuples of that pattern, with $m=2^{60}$. Take each monomial $`\prod_j t_j^{k_j}`$ for $`0\le k_j\le m`$ and multiply by the same $`\prod_j a_j(X)^m`$. Using the truncated equations reduce each $`t_j`$ exponent to less than $`d_j`$. More explicitly, each step uses one factor of $`a_j`$ to replace $`a_j t_j^{d_j}`$ by the negative sum of lower terms. At most $m$ steps per position are needed on any resulting term. All remaining coefficients have total degree at most $72m$ in $X$, counting unused leading factors too.

There are at most $`6^9\binom{72m+8}{8}`$ possible reduced monomials including powers of $X$. This is less than $(m+1)^9$. Hence a nontrivial rational linear combination of the reductions vanishes identically. Dividing out the common nonzero factor gives the desired relation on the original menu coordinates. It is a nonzero polynomial because the original monomials are distinct.

A nonzero polynomial of total degree $d$ vanishes on at most a fraction $d/N$ of the grid. This follows by induction on the number of variables. For degree $k$ in the last variable the leading coefficient vanishes on at most a fraction $(d-k)/N$ of the smaller grid. At other points there are at most $k$ last-coordinate roots. Summing the bound over patterns proves the claim. The linear dependence construction also defines a finite, very expensive selection method by avoiding all these polynomial zero sets.

## 2. A geometric way to make slopes bad

For a root $r=x+iy$ in the upper half-plane use the polynomial
```math
 Q_r(t)=\frac{t^2-2cxt+x^2+y^2}{y}.
```
Then $`|\zeta t-r|^2=y(Q_r(t)-2st)`$ and $`|\zeta t-\bar r|^2=y(Q_r(t)+2st)`$. If two distinct upper roots $r,u$ give $`Q_r(t)=Q_u(t)`$, then
```math
 |(\zeta t-r)(\zeta t-\bar u)|^2
 =|(\zeta t-\bar r)(\zeta t-u)|^2 .
```
Take four distinct upper roots. With one choice from each conjugate pair, every product has the same real-line intensity. Consequently **any equality between two of the four $Q$ values makes the slope bad** by flipping that pair and keeping the other factors fixed. The candidates differ as monic polynomials. This construction does not require dividing by a value that might vanish.

On coefficient triples of quadratics $Q=At^2+Bt+C$ use the symmetric form
```math
 [Q,Q']=\tfrac12(AC'+CA')-BB'/(4c^2).
```
The $`Q_r`$ are precisely the points with $[Q,Q]=1$ and $A>0$. Indeed $y=1/A$ and $x=-B/(2cA)$. For positive $`a\lt b`$ put $D=(t-a)(t-b)$. Its square $[D,D]=ab-(a+b)^2/(4c^2)$ is negative. Reflect by
```math
 Q\longmapsto Q+\lambda D,\qquad
 \lambda=-2[Q,D]/[D,D].
```
The norm is unchanged. The reflected polynomial still has positive leading coefficient. It agrees with $Q$ at $a,b$, and every norm-one quadratic has no real zeros, since $`B^2-4AC<0`$. Thus both quadratics are positive everywhere. If $`\lambda\ne0`$ this generates another root with equal readings of $Q$ at both selected slopes.

## 3. Why every eight-entry menu fails

Take eight distinct positive slopes in ascending order $`t_1,\ldots,t_8`$. A shorter list or one with repeats can be extended to this case. Use three pairs $`(a_i,b_i)`$ in one of these two arrangements, with indices referring to that order.

| Arrangement | Pair 1 | Pair 2 | Pair 3 | Spare slopes |
|---|---|---|---|---|
| I | 1, 6 | 3, 7 | 5, 8 | 2, 4 |
| II | 1, 6 | 3, 7 | 4, 8 | 2, 5 |

We seek one quadratic $Q$ and its three reflections $`Q_i=Q+\lambda_iD_i`$, where $`D_i=(t-a_i)(t-b_i)`$. The six paired slopes are then bad. We can make both spare slopes bad as well.

### Choosing three lines

Use planar coordinates $X=-B/(2c^2 A)$, $Y=C/A$ on the norm-one sheet. They range over $Y>c^2 X^2$, with $A=(Y-c^2X^2)^{-1/2}$. In these coordinates
```math
 2[Q,D_i]/A=\ell_i(X,Y)=Y-(a_i+b_i)X+a_i b_i .
```
The line $`\ell_i=0`$ joins $`(a_i,a_i^2)`$ and $`(b_i,b_i^2)`$ on the parabola. Each pair of segments crosses in its interior because their endpoints interlace on this strictly convex curve. The crossings are inside the convex region $Y>c^2 X^2$. At least one of the two arrangements is nonconcurrent. The first two lines are fixed, whereas the two choices for the third intersect only at $`(t_8,t_8^2)`$, which is off the first two lines. Use a nonconcurrent arrangement.

At the three vertices of the triangle of lines the three respective nonzero values of $`\ell_i`$ have alternating signs in the order $1,2,3$. Indeed, at the intersection of lines $j,k$ the value of $`\ell_i`$ is the determinant of the coefficient rows $`(1,-a_l-b_l,a_l b_l)`$ in order $j,k,i$, divided by $`(a_j+b_j)-(a_k+b_k)`$ when $`j\lt k`$. The denominators have the same sign by the ordering. The determinants alternate. Inside the triangle, any ratio of absolute values of the three nonzero $`\ell_i`$ is possible. Each value is the value at its opposite vertex times the corresponding positive barycentric weight. Since $`\lambda_i=A\ell_i/(-[D_i,D_i])`$, we can likewise prescribe **arbitrary positive ratios of $`|\lambda_i|`$**, with signs alternating.

### Using the spare slopes

In either arrangement, at $`t_2`$ the signs of the three $`D_i`$ are $(-,+,+)$. Make $`Q_1(t_2)=Q_2(t_2)`$ by choosing the magnitude ratio so that $`\lambda_1D_1(t_2)=\lambda_2D_2(t_2)`$. This is compatible with the alternating signs.

* In I, the signs at $`t_4`$ are $(-,-,+)$. Set $`Q_2(t_4)=Q_3(t_4)`$.
* In II, the signs at $`t_5`$ are $(-,-,-)$. Set $`Q_1(t_5)=Q_3(t_5)`$.

Either second condition fixes the remaining ratio compatibly. The triangle construction gives an interior $Q$ with these ratios. Its reflections are all distinct from it and from each other because each $`\lambda_i`$ is nonzero and the monic $`D_i`$ are distinct. Thus four distinct upper roots exist and section 2 defeats all eight possible final choices on a single initial transcript.

**Example.** For the menu $`1,2,\ldots,8`$ use arrangement I and start with
```math
 Q=\frac{2}{\sqrt{96415591311}}
 \left(28811t^2-\frac{616625}{13}t+968594\right).
```
For $i=1,2,3$ the respective reflection increments are $`D_i`$ times $250,-200,150$ with the same common factor $`2/\sqrt{96415591311}`$. Denote $Q$ by $`Q_0`$. The colliding indices for slopes one through eight in order are
```math
 (0,1),\ (1,2),\ (0,2),\ (2,3),\ (0,3),\ (0,1),\ (0,2),\ (0,3).
```
The checker verifies that slope nine separates all sixteen candidates **for this example**. This does not certify the menu of the first nine integers for all inputs.

The lower bound pertains to **one fixed rotated meridian** for the final beam. It does not assume all initial readings are equally spaced.

## 4. If the last direction may be anywhere

For an unrestricted off-line menu the same proof gives a narrower conclusion. **At least eight entries are necessary and nine suffice.** A [separate proof](freemenu.md) rules out eight unrestricted positions as well.

To see the lower bound, fold the off-line positions into the upper half-plane. A collision at a reflected position gives a collision at the original position by conjugating both polynomials' coefficients. For a root $r=u+iv$ with $v>0$ now use $q=(1,-2u,u^2+v^2)/v$, and use the bilinear form of section 2 with $c=1$. At a sample $z=x+iy$ define
```math
 U_z(q)=A|z|^2+Bx+C.
```
The same flip argument works since $`|z-r|^2=v(U_z(q)-2y)`$ and $`|z-\bar r|^2=v(U_z(q)+2y)`$. Identify a menu position with $`(x,|z|^2)`$ in the open region above the parabola $Y=X^2$.

For any line $`D_A Y+D_B X+D_C=0`$ through two such positions the triple $`D=(D_A,D_B,D_C)`$ has negative square. Indeed $`D_A D_C-D_B^2/4=-(D_A x+D_B/2)^2-D_A^2 y^2`$ on the line. Reflection as in section 2 preserves $`U_z`$ at all positions on the line and preserves the positive sheet. For the latter fact, a norm-one triple satisfies $`A\ne0`$ and $`A U_z(q)=(Ax+B/2)^2+A^2y^2+1`$, so the sign cannot change. A root is fixed precisely when its own projected position belongs to the line.

It suffices to defeat seven distinct positions, since we can enlarge smaller menus. If three are collinear, use their line and the two lines through pairs of the remaining four. Reflect a common root off each distinct line, choosing its projected position outside the lines. Each reflected root differs from the starting one, and distinct lines give different reflected roots since the difference vector determines the line up to scale. These at most four roots give a collision at each position.

If no three are collinear, put the first root exactly at the seventh position. Reflect it off three lines through pairs of the first six. This defeats the first six as before. At the seventh position at least two inequivalent candidates keep the first root and hence both vanish.

**An additional obstruction at eight.** The triangle argument extends to any eight folded positions whose projected points $`(x,|z|^2)`$ are the vertices of a strictly convex octagon. Number them counterclockwise and use the same index table. For each line oriented from its first to its second listed vertex choose $`D_i`$ so that $`U_z(D_i)`$ is positive to the left and negative to the right. As before the three segments cross pairwise, and at least one arrangement is nonconcurrent. The three crossings are in the convex region above the parabola.

The sign table survives. At a spare vertex $`U_z(D_i)`$ is negative precisely when its index is strictly between the two endpoint indices. At the three triangle vertices the opposite nonzero entries again alternate in sign. Indeed the two by two determinants of the ordered line gradients all have the same sign, since for $`i\lt j`$ the arrow of chord $j$ crosses chord $i$ from right to left. Expanding the three by three determinant with rows the two line coefficients and constant term as in section 3 gives the alternation. At the projected position of the initial root one has $`2[q,D_i]/A=U_r(D_i)`$. Thus the same barycentric choice and reflections work. An eight-entry menu that could ever succeed would need at least one projected point outside the set of extreme vertices.

Run **python3 -I -B metric/check_skymenu.py** for [exact tests](check_skymenu.py) and [results](skymenu_results.txt). The proof covers arbitrary positive slopes. No priority is claimed.
