# How fragile is the 49-station mean?

The [49-station inverse](orbit49.md) recovers the entire wave from exact data. Here we quantify the worst-case error when **only the first two modes are allowed**, both with arbitrary complex amplitudes. Even with that restriction, the precision requirement can be extreme.

Use the [bounded-error experiment](mean_noise.md#1-experiment-and-result) with 49 equally spaced observers. Each of the two unknown coefficients has modulus at most $M>0$. Each complex mean has additive error of modulus at most $`\varepsilon`$. The loss is maximum coefficient error after a single cyclic relabeling of the stations. The optimal worst-case error during $`0\le\tau\le T`$ satisfies
```math
 \boxed{\displaystyle E\asymp\min\left(M,\left(\frac{\varepsilon}{T^{831}}\right)^{1/49}\right).}
```
Any 18 distinct fixed positive fractions of $T$ suffice for this rate. Almost every choice of eight fractions also suffices. These counts are upper bounds. [Four carefully spaced readings](four49.md) suffice and attain the minimum for fixed times. The constants and short-duration threshold can depend on $M$ and the schedule.

For fixed short duration, halving the error **scale** below saturation takes a factor $`2^{49}=562\,949\,953\,421\,312`$ in precision. In the [seven-station version](mean_noise.md) the corresponding factor is 128. These numbers describe the powers in the bounds. They are not exact finite-noise performance guarantees.

## 1. Eighteen different weights

Scale the physical amplitudes to $`x=T^3 z_1,\ y=T^{17}z_2`$, put $`\mu=T^2`$ and multiply the mean by $T^2$. By [time rescaling](ring.md#2-the-grading-of-the-nonlinear-signal) the result at time $Tt$ equals the rescaled experiment at fraction $t$. Shifting the stations acts by $`(x,y)\mapsto(\omega x,\omega^6 y)`$ for all 49th roots $`\omega`$.

Every invariant monomial is a product of invariant monomials that cannot be factored further into two nonconstant invariants. These indivisible products have degree at most 49. Indeed, write their factors in any order, labeled by charges $`\pm1,\pm6`$. If there are more than 49 factors, two of the first 50 partial sums, starting with the empty sum, agree modulo 49. The intervening nonempty proper block is invariant.

Two indivisible products are $`|x|^2,|y|^2`$. The rest cannot contain any conjugate pair. Up to conjugation they have the form $x^{[a]}y^b$ with $`b\ge0`$, where $x^{[a]}=x^a$ for $`a\ge0`$ and $`x^{[a]}=\bar x^{-a}`$ otherwise. Require $`a+6b=0\bmod 49`$ and $a>0$ if $b=0$. Enumerate $`|a|+b\le49`$, rejecting any pair admitting a nonempty proper invariant subproduct. This gives 16 complex monomials. The two real and 16 complex entries of the resulting invariant vector $I(x,y)$ have **distinct** weights
```math
 6,\ 34,\ 35,\ 139,\ 140,\ 141,\ 142,\ 143,\ 144,\ 145,\ 146,\ 147,\ 168,\ 301,\ 434,\ 567,\ 700,\ 833 .
```
Here each $x$ factor costs three and each $y$ factor costs 17, unchanged by conjugation.

The scaled mean is real analytic in $`\mu`$ and the entries of $I$ near zero. As in the [smaller-ring proof](mean_noise.md#2-an-explicit-sufficient-number-of-samples), the geodesic equations give a convergent expansion in the original amplitudes. Average and group every surviving monomial into the listed generators, fixing a grouping for each monomial. On a sufficiently small ball in the independent entries the resulting expansion still converges absolutely, because each generator has degree at most 49.

At $`\mu=0`$, the derivative in each entry at zero is a fixed real-linear map times $t^{W-2}$ for its own weight $W$. Indivisibility ensures no regrouping choice affects this term. Each such map is injective. For the squared magnitudes and pure 49th powers use the [quadratic](ring.md#3-quadratic-terms-reveal-complex-products) and [pure-power](ring.md#4-a-pure-harmonic-cannot-lose-its-phase-forever) calculations. For the 14 mixed entries the [script](check_noise49.py) verifies nonzero determinants modulo 4663 by the [coefficient recurrence](orbit49.md#4-exact-coefficient-certificates).

## 2. Bounding the invariant differences

Put $`D=\|I(x,y)-I(x',y')\|`$ using the Euclidean norm. The difference of scaled readings at the chosen times controls $D$ up to a constant. Indeed, if this fails along $`T\to0`$, take a subsequence on which the invariant differences divided by $D>0$ converge to a unit vector $v$. Both scaled inputs tend to zero. By the analytic expansion the derivative at $`\mu=0,I=0`$ on $v$ must vanish at every selected fraction. The resulting time polynomial $`P_v(t)`$ has at most 18 distinct powers. It cannot vanish identically, since the maps in section 1 are injective and their powers distinct. Thus by the [positive-root argument](tidal.md#5-error-bounds-and-minimum-sample-counts) any 18 distinct positive fractions exclude this possibility.

Here is a shorter generic bound. Work over the countable real field $K$ generated over the rationals by the finitely many real coefficients in the derivative maps. Choose eight positive fractions algebraically independent over $K$. Almost every tuple qualifies because there are only countably many polynomial relations and a nonzero polynomial has a null zero set by induction and integration along lines.

Choose a nonzero real component of $v$ and divide $v$ by it. Every resulting coordinate is a limit of ratios of real polynomial differences in the **eight** real input coordinates of the two scaled waves, all of which tend to zero. At most seven of the resulting coordinates can be algebraically independent over $K$. To prove this, take any eight of the rational functions giving the ratios and adjoin the first input coordinate. Nine rational functions of eight variables obey a nonzero polynomial relation. For example the monomials in nine functions up to total degree $d$ number on the order of $d^9$, while after clearing a common denominator their degrees in eight variables are $O(d)$, a space of dimension $O(d^8)$. Remove all common powers of the last formal variable in the relation, which is legal because that input coordinate is nonzero as a rational function. It may vanish on the sequence, but the divided identity still holds wherever the original denominators are nonzero. In the limit we obtain a nonzero polynomial relation among the eight ratios, as claimed.

The nonzero polynomial after normalization has coefficients in the field generated by these limiting ratios over $K$. Some real component is nonzero. Each of the eight fractions where it vanishes would therefore be algebraic over a field with at most seven algebraically independent generators over $K$, a contradiction. This proves the bound for almost every eight-tuple.

## 3. Returning to one common shift

Write $X=(x,y)$, $Y=(x',y')$, and let $G$ be the 49 station shifts. For each unit complex linear functional $f$ consider
```math
 p_Y(t)=\prod_{g\in G}\big(t-f(gY)\big).
```
Its coefficients are invariant polynomials in $Y$ and hence polynomials in the listed entries. On the unit ball their differences between $X$ and $Y$ are bounded by $C D$ uniformly in $f$, by finite degree and compactness. Since $`p_X(f(X))=0`$,
```math
 \prod_{g\in G}|f(X-gY)|=|p_Y(f(X))|\le C D.
```
When none of the differences vanishes, one can choose $f$ so that the left side is bounded below by a fixed positive constant times the product of their norms. Normalize all 49 vectors. The maximum product of absolute evaluations over unit functionals is continuous in the unit vectors and positive, since a finite product of nonzero linear forms cannot vanish identically. Compactness gives a positive minimum. This proves
```math
 \min_{g\in G}\|X-gY\|^{49}\le C' D ,
```
also true when one difference is zero.

For two fits within the noise budget, $`D=O(T^2\varepsilon)`$ by section 2. Undoing the scaling costs at most $T^{-17}$ for short durations. A consistent fit and the alternative of guessing zero give the stated upper bound. The [single-mode lower bound](ring.md#two-samples-and-a-sharp-error-law-for-a-single-mode) applied to the second mode alone has $q=17$, charge order 49 and $49q-2=831$. It proves the matching obstruction even with the continuous mean history.

The theorem assumes exact clocks and errors on the final means. Adding a third mode allows different products at the same weight, so the argument based on 18 distinct powers does not extend directly.

Run `python3 -I -B metric/check_noise49.py` for [checks](check_noise49.py) and [results](noise49_results.txt).
