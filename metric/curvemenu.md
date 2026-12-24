# One last choice retains linear accuracy

In the [variable-strength experiment](curvecount.md) suppose at most $N$ labels are occupied. Take $N-1$ distinct fixed strengths, then choose **one** of $N$ specified further strengths. With a suitable menu, these $N$ observations give exact identification up to dilation on the entire ladder.

On every fixed finite dictionary the same design also has **worst-case coefficient error at most $`C\varepsilon`$** for reading errors bounded by $`\varepsilon`$. This holds all the way to vanishing coefficients. The constant depends on the dictionary and the strengths. We give no practical estimate for it. The result concerns error in the limiting tidal numbers at known strengths.

For example when $N=2$, one measurement followed by one binary decision suffices. Any two fixed strengths fail when at least four labels are available. With a fixed prefix of $N-1$ strengths and at least $2N$ available labels, the menu size $N$ is optimal. A smaller menu would let us take all its readings as a fixed list of at most $2N-2$ total strengths, contradicting the fixed lower bound.

## 1. The menu

Work with $J(1)=1$. Write $F$ for the field generated over the rationals by the first $N-1$ strengths. Take further positive strengths $`t_1,\ldots,t_N`$ algebraically independent over $F$. That means no nonzero polynomial in $N$ variables with coefficients in $F$ vanishes at this tuple. Almost every menu in any open box works. Indeed $F$ is countable, and a nonzero polynomial has a null set of zeros by induction on variables, taking one-variable slices away from the common zero set of its coefficients.

Here is an explicit choice with rational first strengths. Let $`B_1=2`$ and $`B_{n+1}=B_n^{N+1}`$. Take
```math
 t_j=1+\sum_{n=1}^\infty 2^{-B_n^j},\qquad 1\le j\le N .
```
Separate rational affine maps with nonzero slopes can place each strength in any desired open interval while preserving independence.

To prove independence suppose an integer polynomial $P$ of degree $d$ vanishes at the tuple. Truncate each strength after $n$ terms. In coordinate $j$ the omitted tail is asymptotic to $`2^{-B_{n+1}^j}`$. Expand $P$ exactly about the full tuple. Among its nonzero Taylor monomials the one with lexicographically least exponent vector read from coordinate $N$ down to 1 dominates at the truncations. Indeed the exponents in the denominators have the form $`\sum_j a_j B_{n+1}^j`$ and differences between distinct such polynomials tend to signed infinity. Hence the values at the truncations are eventually nonzero. In absolute value they must then be at least $`2^{-d B_n^N}`$ by the common denominator, yet are $`O(2^{-B_{n+1}})`$ since the constant Taylor term vanishes. This is impossible.

## 2. Why algebraic information counts

For integer weights the curve at a strength $A$ is given by a nonsingular system of polynomial equations in the positive radius $s$, $z,c$ and the reading $I$,
```math
 A J(s)=z,\qquad A s J'(s)=c(1-z),\qquad c^2+z=3/2,\qquad 2I c^2=1 .
```
Nonsingularity follows by first expressing $z,c$ using $s$. The ratio $sJ'/J$ is nondecreasing while $c(1-z)/z$ has strictly negative derivative in $s$. This uses the [positive limiting branch](curve.md#1-the-curve-is-a-radial-scan). The derivative of $I$ in any coefficient direction is obtained by solving a nonsingular linear system as well.

Pad each support to $N$ labels if necessary. For a fixed padded support the first $N-1$ readings, denoted by the vector $Y$, have an invertible derivative on the coefficient hyperplane by [the rank proof](curvecount.md#2-sensitivity-on-a-fixed-list). Thus near any admissible prefix they specify a local analytic inverse $p(Y)$ taking values in that hyperplane. This includes boundary inputs by allowing signed coefficients locally. Its defining equations consist of the system above at each strength with the measured $I$ given and $N-1$ coefficients left unknown, the last fixed by the sum. The full square Jacobian is nonsingular. Indeed a vector in its kernel would give a coefficient variation leaving the prefix unchanged, hence zero, and then the implicit variations are zero too.

We use two elementary algebra facts and include details for precision.

* In characteristic zero a solution of a square polynomial system with invertible Jacobian has coordinates algebraic over the field of coefficients. Otherwise take a maximal algebraically independent subset of those coordinates. Differentiate formally with respect to one chosen member, keeping the others and the base field fixed. This differentiation extends to the field of all the coordinates. For an algebraic element $`\alpha`$ with minimal polynomial $P$, use $`D\alpha=-(DP)(\alpha)/P'(\alpha)`$ with $D$ acting on the coefficients in $DP$. The denominator is nonzero by irreducibility and characteristic zero. The rule respects the relation $`P(\alpha)=0`$ and hence every multiple of it, so it defines the derivative on the extension. Repeat for the finitely many remaining coordinates. Differentiating the equations gives a kernel vector for the Jacobian with a component equal to one, impossible.
* A field algebraic over one generated by $r$ elements over $F$ cannot contain $r+1$ algebraically independent elements over $F$. For a direct count, those $r+1$ proposed elements lie in a finite extension of the generated field. In a vector space basis containing 1, represent multiplication by them by matrices of rational functions of the $r$ generators. Clear a common denominator. Products of length at most $m$ applied to 1 then have a common denominator to power $m$ and numerator degrees $O(m)$. Their span over $F$ has dimension $O((m+1)^r)$, smaller than the number of formal monomials in $r+1$ variables for large $m$.

These facts apply also in the fraction field of local real analytic functions, understood as germs at a point. This is a field because a product of two nonzero power series is nonzero. Thus the local inverse coordinates are algebraic over $F(Y)$, with $Y$ now variable. At a fixed feasible prefix the actual solutions are algebraic over the field generated by its numerical entries and $F$.

## 3. Exact data on any dictionary

A distinct pair of normalized waves agreeing at the prefix can share a final reading only at a strength algebraic over the field generated by $F$ and the entries of $Y$, up to algebraic extension. Indeed their coefficients are algebraic over that field. Their reading difference is a nonzero analytic function of $A$ by [the crossing bound](curvecount.md#1-counting-agreements-by-removing-labels), and is algebraic over the coefficient field with $A$ adjoined by section 2. At an alleged zero use its nonzero analytic germ. Clear denominators in its minimal polynomial, whose constant term is nonzero as a polynomial in $A$. The zero would force this constant term to vanish there. The same argument applies to a nonzero coefficient variation of sum zero at a profile, since its reading derivative is algebraic and not identically zero by the rank calculation.

If each menu option left some distinct candidate pair indistinguishable, all $N$ strengths would therefore be algebraic over the field generated by $F$ and just $N-1$ readings. Different pairs may be responsible at different strengths. Section 2 excludes this possibility. Select a menu entry separating all candidates. This is an existence result, with no assumption of a fast algorithm to enumerate every possibility on the infinite ladder.

## 4. Bounded errors on a finite dictionary

We may suppose the dictionary has at least $N$ labels. Smaller ones can be padded. Use the maximum norm on readings and coefficient vectors. Retain all eligible profiles matching the observed prefix within $`\varepsilon`$. For each final option, take the largest coefficient distance of a retained pair whose predicted final readings differ by at most $`2\varepsilon`$. These maxima exist by compactness when data are consistent with the error bound. Choose the option with the smallest maximum, then return any eligible fit to all readings within tolerance. The true profile is such a fit, so it suffices to bound the chosen maximum.

Suppose the required $`O(\varepsilon)`$ bound fails. Along a sequence with errors tending to zero, each menu option $j$ has a bad pair $`p_j,q_j`$ whose distance $`d_j`$ satisfies $`\varepsilon=o(d_j)`$ and whose final readings differ by at most $`2\varepsilon`$. All pairs at that stage match the same measured prefix $Y$ to tolerance. Pass to subsequences so all padded supports are fixed, profiles and prefixes converge and the coordinates attaining the largest absolute difference are fixed. Write $`r_j`$ for the signed difference in that coordinate and $`h_j=(p_j-q_j)/r_j`$. Take limits of these bounded vectors as well.

**Crucial point.** The joint limiting tuple of all profiles and $`h_j`$ has at most $N-1$ algebraically independent coordinates over $F$. To see why, let $`Y_0`$ be the common limiting prefix. Use the local inverses around $`Y_0`$ on the respective padded supports to replace all profiles by exact local fits at $Y$. These signed fits are only $`O(\varepsilon)`$ away by bounded local derivatives. The new signed denominators remain nonzero eventually since $`|r_j|=d_j`$. Thus all normalized differences change by $o(1)$. Each denominator is a nonzero analytic germ since it is nonzero along the sequence arbitrarily close to $`Y_0`$.

The replacement profiles and normalized differences are now algebraic over $F(Y)$ as functions, including those with a denominator tending to zero. Every choice of $N$ coordinates satisfies some fixed nonzero polynomial over $F$ by section 2. Fix these relations for the chosen germs. After clearing the analytic denominators the identities hold on connected neighborhoods of $`Y_0`$, so the polynomial relations hold on the sequence wherever the expressions are defined and pass to the finite limits. This proves the point. It would be insufficient simply to specialize a polynomial with coefficients depending on $Y$, since they might all vanish at $`Y_0`$.

For each option with distinct limiting profiles, the limiting reading difference vanishes at $`t_j`$. For coincident limiting profiles the derivative along the corresponding limiting $`h_j`$ vanishes there, by division by $`r_j`$ and smoothness. This variation has sum zero and one component equal to 1. In either case the nonzero analytic function argument in section 3 makes $`t_j`$ algebraic over the field of the limiting tuple and $F$. This contradicts independence of the menu. It proves the linear bound.

For a fixed finite dictionary the bound even holds uniformly on some neighborhood of the specified menu, assuming the chosen strengths are accurately known. Otherwise repeat the contradiction with menus converging to that menu. Limits and divided differences of the final observations are unchanged. Thus nearby rational options can work, although this proof does not bound how close they should be.

With at least two available labels and $`N\ge2`$ linear error order is sharp even with additional readings restricted to a compact range of strengths. Along a small normalized perturbation on two fixed positive labels the whole record changes at most linearly by smooth dependence, uniformly on this range. Two profiles separated by a sufficiently small constant times $`\varepsilon`$ can give the same noisy record by taking their pointwise midpoint. For $N=1$ a finite dictionary is discrete and sufficiently small errors permit exact classification.

Run **python3 -I -B metric/check_curvemenu.py** for [rational checks](check_curvemenu.py) and [output](curvemenu_results.txt). The independence and stability assertions rely on the proof.
