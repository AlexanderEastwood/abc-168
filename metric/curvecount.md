# How many strengths identify the wave?

One ideal limiting tidal number per run is enough. The number of runs depends on whether we choose the last wave strength in response to earlier results.

Use the [variable-strength experiment](curve.md) with a positive finite sum $`J(s)=\sum b_q s^q`$ on the Pell weights. All coefficients are nonnegative and at least one is positive. The measurement is $I(A)$ at a known $A>0$. The target is the profile up to a dilation $`J(s)\mapsto J(\lambda s)`$, with unique representative $J(1)=1$. Recovering an absolute scale requires separate information.

**For at most $N$ unknown labels, $2N-1$ fixed strengths are necessary and sufficient. With a final choice based on earlier readings, $N$ suffice and fewer cannot work.** The strengths may be confined to any open interval of positive values. The count assumes exact data and a deterministic guarantee for every eligible wave.

| Allowed labels | Fixed strengths or continuous feedback | Unrestricted feedback |
|---|---:|---:|
| A specified list of $N$ | $N-1$ | $N-1$ |
| At most $N$ from a list of $K>N$ | $`\min(K,2N)-1`$ | $N$ |
| At most $N$ on the full ladder | $2N-1$ | $N$ |

Every set of distinct strengths of the stated fixed size works. For a finite list this gives a Lipschitz inverse in normalized coefficients, even when some coefficients vanish. Constants can depend on the labels and the strengths. Section 6 explains the precision limit on the full ladder. For two unknown labels on the full ladder, the table gives three fixed readings or two adaptive ones. Each reading is a **limit** along a separate fall.

## 1. Counting agreements by removing labels

Write $`F_i(y)=J_i(\exp y)`$ for two candidate profiles and use
```math
 u=\log F_i(y),\qquad m_i(u)=F_i'(y)/F_i(y).
```
Each change of variable is an increasing analytic bijection of the line. By [the endpoint equations](curve.md#1-the-curve-is-a-radial-scan), if $Z(m)$ solves $`m=\sqrt{3/2-Z}(1-Z)/Z`$ with $`0\lt Z<1/2`$, then
```math
 x_i(u)=\log A_i=\log Z(m_i(u))-u .
```
Here $`Z'<0`$ and $`m_i'\ge0`$. The function $`x_i`$ is a decreasing analytic bijection with derivative at most $-1$, and $`I_i`$ is a function of $Z$ alone with strictly positive derivative.

Equal readings at a common $`x=\log A`$ give common $Z$ and hence common $u$. Conversely equal $`m_i`$ at a common $u$ give a shared reading. Multiplicities agree as well. Indeed $`x_1-x_2`$ is $`m_1-m_2`$ times a nonvanishing analytic factor, by the nonzero derivative of $`\log Z`$. Passing to the two inverses preserves the order of any coincidence by the nonzero derivatives. At fixed $x$, $`Z_i=\exp(u_i(x)+x)`$, which proves the assertion about $`I_i`$.

Take $y$ from the second wave and define $d(y)$ by
```math
 G(y,d)=F_1(y+d)-F_2(y)=0 .
```
Then $`1+d'=m_2/m_1`$ at the shared $u$. A constant $d$ means the profiles are dilations. Otherwise we count the zeros of $d'$ with multiplicity.

Let $k$ be the size of the union of occupied labels. We claim **at most $k-2$ zeros** for distinct normalized profiles. There is no distinct pair for $k=1$. At fixed $d$ apply $`\partial_y-q_{\min}`$ to $G$, deleting the lowest weight and multiplying the others by positive factors. Denote the new function by $`G_1`$. If one sum disappears, $`G_1`$ has strict sign, so $`d'=-G_1(y,d(y))/G_d(y,d(y))`$ has no zeros. Otherwise let $e(y)$ be the zero graph of $`G_1`$. Since both functions are strictly increasing in their second argument with positive derivatives,
```math
 d'=a(y)(e-d),\qquad a(y)>0
```
with $a$ analytic, by the divided difference in that argument. Multiplying by $`B=\exp(\int_0^y a(v)\,dv)`$ gives
```math
 (B(e-d))'=B e' .
```
If $e$ is constant there are no zeros unless $d$ is constant. Otherwise Rolle's theorem, counting multiplicities, gives at most one more zero than for $e'$. Induction proves the claim, including $k=2$.

### Why the extremal disjoint lists have to alternate

Suppose the lists are disjoint. Mark each increasing label $+$ for the first list and $-$ for the second. With $v$ sign changes, there are at most **$v-1$** zeros. To see this, $d'$ has the first sign near $`-\infty`$ because each $`m_i`$ approaches the least occupied weight of its own list. If the first two signs differ, the preceding induction step adds at most one zero and removes one sign change. If they agree, $e'$ and $d'$ have the same initial sign. The function $B(e-d)$ and its derivative then have the same strict sign sufficiently far to the left. If this function has a first zero, its derivative must have an extra zero strictly before that one. Thus this step adds no zero. The case where one sum disappears gives the base. Consequently $k-2$ coincidences of disjoint lists force strict alternation.

## 2. Sensitivity on a fixed list

On the closed coefficient simplex $`\sum b_q=1`$ with $K$ possible labels, the readings depend analytically on the coefficients in a neighborhood of each point, by the nonzero implicit derivatives above. This includes extension to small signed perturbations locally at the finitely many observations.

For a variation $`H(y)=\sum h_q\exp(qy)`$ of $F(y)$ with $`\sum h_q=0`$, at fixed $u$,
```math
 \delta m=m\, (H/F')' .
```
This follows from $`\delta y=-H/F'`$. At a fixed strength the variation of the reading vanishes exactly where $`\delta m`$ vanishes, by the same change of variables as section 1. The ratio $H/F'$ is nonconstant for every nonzero variation since $H(0)=0$ and $F'(0)>0$.

Its derivative has at most $K-2$ zeros with multiplicity. Here is the linear version of the induction. For $R=H/D$ with positive exponential sum $D=F'$, delete an extreme label $q$ by applying $`\partial_y-q`$ to both sums. Choose the lower extreme unless $D$ is supported there alone, in which case choose the upper extreme. The resulting denominator $`D_1`$ has strict sign. With $`R_1`$ the new ratio,
```math
 R'=(D_1/D)(R_1-R).
```
The integrating factor argument is unchanged, since $`D_1/D`$ never vanishes. A constant reduced ratio ends the induction.

Thus any $K-1$ distinct strengths give a nonsingular derivative on the coefficient hyperplane. Fewer distinct strengths give independent rows by completion. Section 1 also proves injectivity. This gives two-sided Lipschitz estimates on the entire simplex. The upper bound uses bounded derivatives. A failure of the lower bound along a sequence of pairs would force a common limit by compactness and injectivity. Dividing by the coefficient distance and taking a subsequence of unit directions then contradicts the nonsingular derivative there. For a finite dictionary and at most $N$ occupied labels apply this result on each possible union of two supports and take the worst of finitely many bounds.

## 3. Why fewer fixed strengths always fail

Take $k$ available labels, $`2\le k\le 2N`$, and any $k-2$ distinct strengths. Apply the [topological Radon theorem, Proposition 2](https://users.renyi.hu/~barany/cikkek/5.pdf#page=1) to the continuous measurement map from the coefficient simplex to $`\mathbb R^{k-2}`$. It gives two profiles on disjoint supports that agree at every reading. Section 1 forces them to use **all** $k$ labels between them and to alternate. In particular both are allowed under the $N$-label cap. This works for any prescribed set of $2N$ labels, however widely separated.

For completeness, the topological step takes a unit vector $v$ in $`\sum v_i=0`$ in $`\mathbb R^k`$ and normalizes its positive part to have sum one. The opposite vector gives the other disjoint face. By [Borsuk–Ulam](https://users.renyi.hu/~barany/cikkek/4.pdf#page=1) some opposite pair has the same output.

Here is a short parity proof of the required antipodal fact, using alternating labels as in [Fan's lemma and the hemisphere construction](https://arxiv.org/abs/math/0310444). For a continuous map from the $n$-sphere to $`\mathbb R^n`$, subtract its value at the antipode. If this difference never vanishes, it is odd and its maximum coordinate magnitude has a positive lower bound. The case $n=0$ is immediate. Triangulate the sphere symmetrically by repeated barycentric subdivision of the boundary of the cross-polytope $`\sum|v_i|\le1`$, projected radially. This gives arbitrarily small mesh since a subdivision reduces simplex diameters by a factor at most $n/(n+1)$ before projection. Coordinate hemispheres and their successive equators are subcomplexes. Label each vertex by the signed index of a largest coordinate in the difference, breaking ties by least index. Antipodes get opposite labels. Uniform continuity excludes an edge with opposite labels for fine enough mesh.

Call a simplex alternating if absolute labels are distinct with alternating signs in increasing absolute order, and positive if the sequence starts positive. In each $j$-simplex for $`j\ge1`$, the parity of the number of positive alternating facets equals the indicator of alternation of the simplex. For alternating labels only deletion of one end works with a positive start. With a repetition, any successful deletions come in pairs. With distinct absolute labels and a sign repetition, only deleting one of the adjacent equal signs could work, and then either choice works. Summing modulo two on a $j$-hemisphere cancels interior facets. Positive alternating facets on the boundary count all alternating simplices of dimension $j-1$ on one equatorial half by antipodal pairing. Starting at a single vertex, the number of alternating top simplices on each successive hemisphere is odd. At dimension $n$ this is impossible with only $n$ absolute labels. This proves the antipodal fact.

### Continuous feedback does not lower this bound

Allow the next positive strength to depend continuously on the earlier readings. Apply the same topological argument, with one modification for repeated strengths. Use the log strengths $`x_j`$ in their actual observation order. In place of the ordinary transcript use as coordinates the successive Newton interpolation coefficients of the function $`I(\exp x)`$ at $`x_1,\ldots,x_j`$, for $`j=1,\ldots,k-2`$. They are continuous including repeated nodes. Indeed after taking the value of a smooth function $f$ at a node $a$, the new function is
```math
 \frac{f(x)-f(a)}{x-a}=\int_0^1 f'(a+t(x-a))\,dt .
```
Iterate this rule. Equal coefficients determine equal actual readings and strengths successively, since each earlier reading fixes the next choice together with its predecessors. The two functions then differ by a smooth multiple of $`\prod_j(x-x_j)`$. Thus the same multiplicity count forces all labels and alternation. The extra derivatives at repeated nodes are used only to construct the collision.

If a continuous policy is defined only on attainable histories, extend its log-strength choices to all real histories before using the full simplex. At each stage the eligible inputs on these $k$ labels form a compact union of faces, so attainable histories are compact. To extend a continuous scalar function bounded by $M>0$ on that compact set, approximate within $M/2$ by averaging values at centers of a finite open ball cover on which oscillations are below $M/2$. Use weights equal to distance to the complements and include a zero-valued term weighted by distance to the compact set. This defines a continuous function everywhere bounded by $M$. Repeat on the residual and sum the uniformly convergent series. The case $M=0$ is immediate.

## 4. How one final choice helps

For $K>N$, including the full countable ladder, take $N-1$ distinct fixed strengths. Each candidate support of size at most $N$ yields at most one normalized profile by section 1. There are at most countably many possibilities. Every distinct pair agrees at only finitely many further strengths, so some strength in any prescribed open interval separates all candidates. Choose such a strength depending on the prefix. This is an existence proof. It does not claim an efficient search of an infinite dictionary.

## 5. Why even unrestricted feedback needs that many

For a specified list of $N$ weights, run a proposed rule using fewer than $N-1$ readings on an interior profile. Freeze the chosen strengths. After dropping duplicates the derivative there has full row rank by section 2, so the implicit function theorem yields a positive-dimensional set of nearby profiles with the same transcript. Since the actual responses agree, the rule makes the same choices on them. This covers arbitrary deterministic feedback.

Now let $K>N$. For $N=1$ two pure labels require at least one reading. For $`N\ge2`$ suppose only $N-1$ readings are allowed. We can assume they are distinct by internally simulating repetitions and padding with unused strengths at the end. Follow the rule on an interior profile on the lowest $N-1$ labels and freeze all strengths on that path. Add a new label $p$ above these with small coefficient $t>0$. The first $N-2$ results can be held fixed by adjusting the original coefficients smoothly subject to normalization, by section 2. All original coefficients remain positive. The derivative of the last result with respect to $t$ at zero cannot vanish by the full rank for $N$ labels.

Crucially this derivative has the same sign for the two different additional labels available. For this argument vary $p$ continuously between them as a real exponent. The analytic formulas and both rank proofs apply to every such exponent, so this derivative is continuous and never zero. Only the endpoints need to be physical labels. Thus the last results cover overlapping one-sided intervals. Two different eligible profiles give exactly the same transcript. This proves the adaptive lower bound.

## 6. What can go wrong with precision?

For any fixed finite strengths and $`N\ge2`$, there is no uniform inverse modulus on the full ladder in normalized coefficient distance. Choose a weight $p$ so large that the pure label gives $`Z(p)<\min A_j/2`$. Compare the pure profile $s^p$ with $(s^p+s^q)/2$ as $`q\to\infty`$. On the latter wave $`m\ge p`$, hence the limiting radius satisfies
```math
 s_*^p\le 2Z(p)/A_j<1 .
```
Thus $`q s_*^{q-p}\to0`$ uniformly over these strengths. Its measured mean tends to $p$ at every reading. The normalized coefficient vectors remain a unit distance apart in the sum norm. This is a restriction of this measurement design. It does not preclude other observables.

Run **python3 -I -B metric/check_curvecount.py** for [exact checks](check_curvecount.py) and [output](curvecount_results.txt). The general guarantees follow from the proofs above.
