# A uniform transition off the reciprocal axis

[Exact polynomial check](oblique.py) · [Output](oblique_results.txt) · [Axial result](blockloss.md)

For the [unscaled slice matrix](smooth.md) on the full doubled input, fix
```math
 X=I,\quad E=\operatorname{diag}(1/2,1,2),\quad k=(x,n,z),\quad r=\sqrt{x^2+z^2}.
```
Use Euclidean norms on all 36 inputs and 50 outputs, including gauge residuals. Denote the inverse norm on the left below by $\kappa(x,n,z)$. For each finite $R$, uniformly over $0\le r\le R$ and real $n\ge1$,
```math
 \boxed{\displaystyle
 \sup_{u\ne0}\frac{\|u\|}{\|M(k)u\|}\asymp
 \frac{n^5}{1+n^3r}.}
```
This includes arbitrarily curved paths and varying transverse directions. For $r$ comparable to $n^{-q}$ with $q\ge0$ the sharp exponent is $\min(2+q,5)$. On the aligned lattice with period $2\pi$, the bounded transverse offsets away from the axis have $r\ge1$, hence exponent two. The transition at $r\asymp n^{-3}$ is a statement about real covectors. The estimate does not cover unbounded transverse offsets, other backgrounds or restrictions imposed in advance on the input.

## Polynomial reduction

Put $t=1/n$. The program builds $A=t^4M$ using [the two-sector recurrence](ranks.py), with clock gradient and common harmonic divergence. Signs of the diffeomorphism and reality rows agree with [the general recurrence](noncommuting.py). Its entries are polynomials in $t,x,z$. Number rows and columns from zero and let $e_j$ denote a standard output coordinate vector.

Perform bounded elementary column operations on $A$, retaining Taylor coefficients through order nine. For each pivot column of order $p$ in its designated row, its leading coefficient there is a nonzero rational constant. The program checks that every remaining column in that row vanishes through order $p-1$. Subtract multiples of the pivot column from those columns to clear this row through order nine, proceeding from power $p$ to nine. Only nonnegative powers of $t$ enter these operations. The resulting transformation $T$ and its inverse are uniformly bounded for bounded $x,z$ and $0\lt t\le1$. Truncation amounts to an $O(t^{10})$ error in the final columns, since there are finitely many operations with polynomial coefficients.

There are $3,3,4,11,8,5$ pivots of orders $0,1,2,3,4,5$ respectively. In every pivot column of order $p$, the only possible terms below that order occur in rows 33 and 36, at order $p-1$, with coefficients vanishing at $x=z=0$. Neither of those rows is a pivot row.

For the remaining pair, add $3t/4$ times column 33 to column 22, including this operation in $T$. The resulting columns $B,C$ of $AT$, numbered 33 and 22 respectively, satisfy
```math
\begin{aligned}
 B&=t^3(2z e_{33}/3-4x e_{36}/3)+16t^6e_{22}
       +O(t^5r+t^7),\\
 C&=t^6(35x e_{30}/6-35z e_{27}/12+
        985x e_{36}/72-2035z e_{33}/144)\\
 &\qquad -t^9(35e_{16}/6+325e_{22}/12)+O(t^7r+t^{10}).
\end{aligned}
```
All six indicated rows are outside the pivot set. The remainders are uniform since polynomial coefficients vanishing at the origin are $O(r)$ on this disk.

## A bounded rescaling for the lower singular-value bound

For this estimate only, apply a contraction $W$ to the output by multiplying rows 33 and 36 by $w=t/(t+r)$. Divide each column of $WAT$ by the corresponding diagonal entry of $D$, where the entries are
```math
 t^p\quad\text{for each pivot},\qquad
 d_B=t^6+w t^3 r,\qquad d_C=t^9+t^6r .
```
The normalized columns stay bounded. For the pivots use $wr\le t$. For $B$ use $t^5r/d_B\le t(t+r)$ and $t^7/d_B\le t$. For $C$ the remainder divided by $d_C$ is $O(t)$.

Allow $(x,z)$ to vary arbitrarily in the disk along the sequence. Every subsequential limit as $t\to0$ of $WATD^{-1}$ has full column rank. After ordering pivot columns and rows by elimination order, its pivot submatrix is lower triangular with fixed nonzero diagonal. In the last two columns the pivot rows vanish in the limit. The normalized $B$ has a nonzero limit supported on rows 33, 36 and 22, since the two leading terms have disjoint support and combined norm comparable to $d_B$ after applying $W$. The normalized $C$ has a projection bounded away from zero onto rows 30, 27 and 16, since those leading coefficients have combined norm comparable to $d_C$ and are untouched by $W$. This proves independence for all relative scales and angles.

By compactness the normalized matrices have smallest singular value uniformly bounded below for sufficiently small $t$. Every entry of the diagonal of $D$ is at least a positive constant times $d_C$ on this disk. Since $T^{-1}$ is bounded below and $WA=(WATD^{-1})DT^{-1}$, we get $\|Au\|\ge\|WAu\|\ge c d_C\|u\|$. Conversely, the uncontracted column $C$ is already $O(d_C)$ and its corresponding input $Te_{22}$ has norm bounded below, now using the input coordinate vector. Dividing by $t^4$ yields the claimed comparison. The remaining bounded range follows by continuity and full injectivity at every such frequency.

The [weighted estimate](offset.md) and [fixed cone theorem](cone.md) show what replaces this formula as the transverse radius grows.

## Why the transverse bound matters

The comparison cannot hold with constants independent of $R$, even on an arbitrarily narrow fixed cone about the middle axis. Write $P_i$ for column $i$ of $AT$ after the polynomial reduction above. Take
```math
 C-\frac{35t^2}{264}(4P_9+P_{27})+\frac{305t^3}{32}B .
```
The corresponding input still has component 22 equal to one. Indeed this column was never a pivot or a source for another column. At $z=0$ all terms below degree six vanish, and the degree-six coefficient is $35(e_6+e_{13})/22$, independent of $x$. Thus for every fixed positive integer $x$, the lower limit of $\kappa(x,n,0)/n^2$ as the integer $n$ goes to infinity is at least $22/(35\sqrt2)$. An upper comparison constant independent of $R$ would make this lower limit at most a fixed constant divided by $x$, a contradiction as $x$ increases. Taking sufficiently large $n$ for each successive $x$ produces a sequence with $x\to\infty$ and $x/n\to0$.
