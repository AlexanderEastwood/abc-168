# Counting runs when each clock reads two tidal numbers

The second tidal direction has a useful interpretation. It measures the **slope of the first reading as the wave strength changes**, even though the strength stays constant during each fall.

Use the [positive finite profiles and normalization](curvecount.md). Let $N$ be the cap on occupied labels among $`K\ge N`$ available ones, possibly $`K=\infty`$. Each run reports both [limiting tidal numbers](stretch.md#1-two-readings) at one known strength. Both are ideal limits. The target is the normalized profile $J(1)=1$, up to the [scale ambiguity](curve.md).

| How strengths are chosen | Fewest runs guaranteeing exact identification |
|---|---:|
| Fixed in advance or with continuous feedback | $`\lceil(\min(K,2N)-1)/2\rceil`$ |
| With arbitrary deterministic feedback between runs | $`\min(\lceil(K-1)/2\rceil,\lceil(N+1)/2\rceil)`$ |

Thus on the full ladder three unknown labels take three fixed runs or two adaptive runs. Four unknown labels take four fixed runs or three adaptive runs. The two channels must be taken together at the same strength.

## 1. What the second reading adds

Write $`x=\log A`$, $`y=\log s_*`$, $`z=AJ(\exp y)`$ and let $m$ and $V$ be the mean and variance of the weights at this limiting radius. The [endpoint formulas](stretch.md#1-two-readings) at boost one give
```math
 I=1/(2c^2),\quad z=3/2-c^2,\quad
 m=c(1-z)/z,\quad
 -\lim_{\Delta\to0}\Delta^2 E_{YY}
 =\frac{z(V+m^2)+cmz+(z^2-2z)/2}{c^2}.
```
Thus the pair gives $(m,V)$ with a smooth inverse on physical values. Write $z=Z(m)$ as in [the agreement count](curvecount.md#1-counting-agreements-by-removing-labels). Since $dm/dy=V$,
```math
 \frac{dm}{dx}
 =\frac{V}{Z'(m)V/Z(m)-m}.
```
At fixed $m$ this has strictly negative derivative in $V$, even at zero. The pair therefore gives $(I,dI/dx)$ and conversely, with smooth conversions. In particular this derivative needs no additional run.

## 2. Fixed strengths, continuous choices and the upper bounds

Any $r$ distinct fixed strengths give a total of $2r$ conditions counted with multiplicity. Apply [the crossing proof](curvecount.md#1-counting-agreements-by-removing-labels) to obtain the fixed upper bound. Its [linearized proof](curvecount.md#2-sensitivity-on-a-fixed-list) counts the same multiplicities, since the divided changes of variable there have nonzero derivatives and coefficient differentiation commutes with $x$ differentiation. Hence on $k$ labels any $k-1$ conditions formed from values and first derivatives at distinct strengths, with each derivative accompanied by its value, give full derivative rank even on the boundary. Shorter such lists give independent rows by completion. This implies a Lipschitz inverse for the fixed design on any finite dictionary, as in the scalar case.

For the lower bound, suppose $`2r\le\min(K,2N)-2`$. Choose $2r+2$ labels. Use the [topological Radon argument](curvecount.md#3-why-fewer-fixed-strengths-always-fail) with each log strength entered twice consecutively into the Newton coefficients. Equality of these coefficients gives equal actual pairs along the path, including any repeated strengths, and at least $2r$ coincidences with multiplicity. The same proof forces disjoint supports alternating on all $2r+2$ labels. Both have size $`r+1\le N`$. This handles continuous choices by the same extension argument.

For arbitrary feedback, $`\lceil(N-1)/2\rceil`$ distinct strengths first give at least $N-1$ conditions. There is at most one candidate per support, so one further strength can separate the countable list by its first channel alone as in [the scalar argument](curvecount.md#4-how-one-final-choice-helps). Alternatively use the fixed design. This proves both upper bounds.

The [finite-menu error theorem](curvemenu.md) applies to the adaptive construction too. Keep the first $N-1$ scalar conditions from the prefix pairs in value-then-derivative order, discarding a spare derivative when present. They have full rank on each padded support by section 2 and are algebraic in strengths and coefficients by section 1. Conversion of the raw pair to this form is smooth on the compact feasible set for a fixed finite dictionary. Thus the same menu of $N$ strengths and one final value retain linear accuracy there. The exact-data conclusion on the full ladder also holds.

## 3. Why the final pair cannot always replace two separate decisions

For $K=N$ or $K=N+1$ the scalar adaptive lower bound already suffices. So too for odd $N$ with any $K$. Indeed a pair of readings amounts to two scalar conditions. To justify the lower bound for paired data, repeat [the rank and sign argument](curvecount.md#5-why-even-unrestricted-feedback-needs-that-many) with values and derivatives. On a specified list, fewer than $N-1$ conditions leave a positive-dimensional set of matching profiles by full row rank. With extra labels and precisely $N-1$ conditions, freeze the path on an interior profile on the first $N-1$ labels. Keeping the first $N-2$ conditions fixed leaves the final derivative free to move when an additional label is introduced. This last change has nonzero derivative of constant sign as the extra exponent varies above the list, by the full rank just proved. Two different added labels give overlapping one-sided ranges and hence identical transcripts. The singleton case just distinguishes pure labels. Throughout, a repeated run can be simulated internally and the list padded at the end by unused strengths.

Now take even $N=2r$ with $`K\ge N+2`$. If $r=1$, one run has no previous data and the fixed lower bound applies. Suppose $`r\ge2`$. A proposed $r$-run policy must handle a case where the profiles still possible before the final run contain a whole graph on four vertices with all six edges. We show its last pair of readings cannot draw this graph in the plane with the required orientations.

**Building the graph.** Take an interior profile on the lowest $N-2$ labels, called the base. Run the policy there for the first $r-1$ distinct strengths. This gives $N-2$ scalar conditions. Preserve the first $N-3$ of them, including the first channel of run $r-1$. Change only the last derivative slightly. All prefix strengths stay fixed since their choices use only preceding pairs. We will choose the direction of this change so four additional labels above the base can each enter separately.

Use the base coefficients except the lowest as free variables, adjusting the lowest for normalization. For an added label, the derivative of the prefix with respect to those $N-3$ variables and one new coefficient is invertible by section 2. The derivative on the first $N-3$ conditions with respect to the base variables alone is also invertible. Holding these conditions fixed, the response of the last derivative to the new coefficient therefore has nonzero slope. This slope has the same sign for all four labels, by moving the extra exponent continuously above the base as in the scalar proof.

For any pair of extra labels $i,j$ in increasing order among the four, introduce a total new coefficient $t$ split in proportions $`1-\theta,\theta`$ between them. At $t=0$ the new column of the prefix derivative is the convex combination of the two individual columns. The same sign test shows this derivative remains invertible for all $`0\le\theta\le1`$. Thus the same sufficiently small one-sided change of the last derivative yields solutions smooth in $`\theta`$, with $t>0$ and positive base coefficients, simultaneously on all six edges. This uses the implicit function theorem uniformly over the compact parameter intervals, with the local branches agreeing near the base by uniqueness. The endpoint profiles agree between incident edges for the same reason. The interiors of different edges are distinct by their supports. Every profile has at most $N$ labels and produces the same changed prefix. The last strength is therefore fixed, however discontinuous the rule.

**Orientations forced by the measurements.** Suppose the final two outputs separate this graph. Their image is an embedded graph in the plane. Each edge has a nonzero tangent, since varying the split is nonstationary in coefficient space and the full derivative on its $N$ labels has rank $N-1$ under all $N$ conditions. Denote by $`v_{ij}`$ the outgoing tangent at vertex $i$ toward vertex $j$.

Order the scalar rows as prefix then final value and derivative. At vertex $i$, take coefficient columns in the order base variables, $i,j,k$ for three different extra labels. Write $D$ for this square derivative and $`D_0`$ for its prefix block on base variables and $i$. The other columns in the bottom two rows after eliminating prefix entries are positive multiples of $`v_{ij},v_{ik}`$ respectively. Indeed the entering coefficient along each edge increases with positive derivative and the other coefficients adjust uniquely to keep the prefix fixed. Hence
```math
 \mathrm{sign}\det(v_{ij},v_{ik})
 =\mathrm{sign}(\det D/\det D_0).
```
For increasing label columns both determinants separately have constant nonzero signs, even as the vertex and set of labels vary. Full rank holds for arbitrary ordered real exponents at least three and for the whole closed coefficient simplex by section 2. These parameter spaces are connected. Permuting the last three columns of $D$ therefore gives the pattern
```math
 \mathrm{sign}\det(v_{ij},v_{ik})=\sigma\,\mathrm{sign}(i,j,k),
```
where $`\sigma`$ is fixed and the final sign is the parity of the sorting permutation.

**Contradiction in the plane.** Reflect the plane if necessary to make $`\sigma=+1`$. Orient the triangle $`1\to2\to3\to1`$. At vertex 1 the counterclockwise sector from $`v_{12}`$ to $`v_{13}`$ has angle less than $`\pi`$ and lies locally on the left of the oriented triangle. The vector $`v_{14}`$ is outside this sector since $`\det(v_{13},v_{14})>0`$. At vertex 2 the corresponding sector from $`v_{23}`$ to $`v_{21}`$ contains $`v_{24}`$, by the two positive determinants with those bounding vectors. Thus edges from 1 and 2 toward 4 start on opposite sides. They cannot meet at 4 without meeting the triangle again.

For an elementary justification of the side test, the total change of argument of the triangle about a point off it, divided by $`2\pi`$, is an integer continuous along any path avoiding the triangle. Along a smooth embedded arc the value on the left exceeds that on the right by one. Locally isolate a small segment written as an oriented graph over the horizontal coordinate. For points just above and below its center the argument changes along the rest of the triangle tend to the same limit. Along the segment they differ in the limit by $`2\pi`$, by following the continuous argument through the downward or upward vertical ray respectively. At each noncollinear corner the two sides continue through their corresponding angular sectors since the arcs have distinct tangents. Hence these two edges would require different integers at vertex 4. This proves the contradiction and completes the even case.

Run **python3 -I -B metric/check_curvepair.py** for [checks](check_curvepair.py) and [recorded output](curvepair_results.txt). The graph obstruction is a proof for all even $`N\ge4`$.
