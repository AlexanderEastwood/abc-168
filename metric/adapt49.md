# Three adaptive readings suffice at 49 stations

Use the [49-station mean experiment](noise49.md) with just the first two unknown modes, bounded complex amplitudes and exact data. [Any three fixed times can miss a wave](four49.md). Is a fourth reading unavoidable?

**Three adaptive readings are necessary and sufficient on every sufficiently short interval.** Read at $T/4$ and $T/2$. The last time may be selected from a menu of six fixed fractions of $T$ in the second half. Almost every such menu works simultaneously for all sufficiently short durations. Without a menu restriction one may simply enumerate rational fractions in the second half until finding one that separates the remaining possibilities.

There are two main steps. The first two means leave only finitely many candidates. The third can then separate them. The lower bound, the uniform finite menu and the limitations concerning noise are in section 3.

A [sharper result with noise](menu49.md) needs only two possible final times. Its coefficient tests use section 1 below.

## 1. Complexifying two readings

Write $`\lambda=T/4`$. At times $`\lambda t`$ for $t=1,2$, multiply the complex mean by $`(\lambda t)^2`$ and take twice its real part and $2i$ times its imaginary part. In the [scaled coordinates](noise49.md#1-eighteen-different-weights) set
```math
 \lambda^3 z_1=iX,\quad \lambda^3\bar z_1=-iU,\quad
 \lambda^{17} z_2=iY,\quad \lambda^{17}\bar z_2=-iV.
```
Physical inputs have $`U=\bar X,V=\bar Y`$. Allow the four variables to vary independently and complexify the four real measurements, with their indicated constant multipliers. The resulting map is holomorphic near zero. The invertible scaling of the data matters only for the argument.

The [analytic invariant expansion](noise49.md#1-eighteen-different-weights) applies with speed parameter $`\mu=\lambda^2`$ on the fixed rescaled interval $[0,4]$ by the same analytic dependence along the zero solution. The generators in these coordinates are
```math
 XU,\quad YV,\qquad
 B_i=X^{1+6i}Y^{8-i}\ (0\le i\le8),\qquad
 C_j=U^{6-j}Y^{1+8j}\ (0\le j\le6),
```
and the partners of $`B_i,C_j`$ under $`(X,U,Y,V)\leftrightarrow(U,X,V,Y)`$, indicated by a star. Put $`A=C_0`$, $`B=B_0`$. At $`\mu=0`$ the derivative on a generator $M$ has the two components
```math
 R_M(t)=r_M t^{w(M)},\qquad I_M(t)=i_M t^{w(M)},
```
where $w$ counts weights $3,3,17,17$ respectively. If $M=X^a U^b Y^c V^d$, the [coefficient recurrence](orbit49.md#4-exact-coefficient-certificates) gives
```math
 (r_M,i_M)=(-1)^{b+d}(C_++(-1)^n C_-,C_+-(-1)^n C_-).
```
Here $n=a+b+c+d$, $`C_+`$ uses the signed frequencies belonging to the factors of $M$, and $`C_-`$ reverses all of them. The signs account for the $-i$ inputs and the reversal of all $n$ input signs in the partner term. This formula follows by summing or subtracting the complexified mean and its formal conjugate. For $XU,YV$ the two equal contributions are doubled in the real channel and cancel in the imaginary channel.

## 2. The zero fiber is isolated uniformly

Suppose there is a sequence of nonzero complexified solutions giving all zero data, tending to the origin with $`\mu\to0`$. Divide every generator by the largest generator modulus $D$. This is positive since all pure 49th powers occur. Take limiting values along a subsequence, at least one of modulus one. Since the outputs are analytic in the generators with zero constant term, the four derivative equations from section 1 annihilate these limiting values.

### No pure power survives

If all normalized pure powers tend to zero, then every interior $`B_i,C_j`$ and their partners vanish in the limit. Indeed their magnitudes interpolate geometrically between the respective endpoints. Among $`A,A^*,B,B^*`$ at most one survives. To see this, $`AA^*=(XU)^6 YV`$ and $`BB^*=XU(YV)^8`$ are $o(D^2)$. So are $`AB=XU C_1`$, $`A^*B=YV B_1`$ and their partners, by the preceding vanishing. Each of the four has a nonzero imaginary multiplier by the check below. The first imaginary equation thus kills any survivor. The two real equations then force the remaining normalized $XU,YV$ to vanish, since their powers are distinct and both multipliers are nonzero. This is impossible.

### A pure power survives

Interchanging all variables with their partners preserves the zero equations. It leaves the real channel fixed and negates the imaginary one. Thus it suffices to consider $X^{49}$ or $Y^{49}$. In the following table $Z$ is that base variable.

| $Z$ | $a$ | $b$ | $m$ | $L$ | $N$ | $O$ | $`M_j`$ |
|---|---|---|---|---|---|---|---|
| $X$ | $Y/X^6$ | $V/X^{43}$ | $U/X^{48}$ | $`A^*`$ | $XU$ | $YV$ | $`B_{8-j}`$, $`0\le j\le8`$ |
| $Y$ | $U/Y^8$ | $X/Y^{41}$ | $V/Y^{48}$ | $B$ | $YV$ | $XU$ | $`C_{6-j}`$, $`0\le j\le6`$ |

Since $`|Z|^{49}`$ is comparable to $D$, the three ratios are bounded. Indeed after division by $Z^{49}$ the generators $`M_1,L,N`$ equal $a,b,m$. Pass to limits denoted by the same letters. Substituting the table gives the full possible list of nonvanishing contributions after division by $`Z^{49}`$:
```math
 M_j/Z^{49}=a^j,\qquad L/Z^{49}=b,\qquad
 N/Z^{49}=m,\qquad O/Z^{49}=ab .
```
Every other generator has strictly higher power of $Z$. This can be checked just by dotting each exponent vector with $(1,48,6,43)$ or $(41,8,1,48)$, respectively.

Write $`R_t(a)=\sum_j R_{M_j}(t)a^j`$ and likewise $`I_t(a)`$. The four equations become
```math
 \begin{aligned}
 R_t(a)+b R_L(t)+m R_N(t)+ab R_O(t)&=0,\\
 I_t(a)+b I_L(t)&=0\qquad(t=1,2).
 \end{aligned}
```
Set $`E=I_L(1)\ne0`$. Eliminate $`b=-I_1(a)/E`$, and eliminate $m$ by writing $`\mathcal D F=R_N(1)F_2-R_N(2)F_1`$ for each pair of real-channel entries. Hence
```math
 E I_2-I_L(2) I_1=0,\qquad
 E\mathcal D R-I_1(\mathcal D R_L+a\mathcal D R_O)=0.
```
The two polynomials have degrees 8 and 9 for $Z=X$, 6 and 7 for $Z=Y$. In each case the [exact check](check_adapt49.py) reduces the coefficients modulo the prime 4663 with $`\sqrt 2\mapsto676`$, using the same recurrence and invertible divisors as in the [49-station proof](orbit49.md#4-exact-coefficient-certificates). The degrees are preserved and the Euclidean algorithm gives a constant gcd in both cases. Thus each resultant is nonzero already in characteristic zero, excluding any common complex root.

This exhausts the possibilities and proves uniform isolation on a fixed small complex ball for small $`\mu`$, including zero.

## 3. Choosing the final time

On the sphere bounding that ball, the norm of the four outputs is bounded below uniformly by a positive constant by compactness. The physical scaled inputs shrink to zero as $`T\to0`$, as do their outputs. Thus the complex fiber of any physical pair of readings, restricted to the closed ball, is compact and misses the boundary. A compact complex analytic subset of complex Euclidean space is finite, as proved by [projection onto fewer coordinates](few.md#three-adaptive-samples-suffice-for-exact-data). The physical fiber is therefore finite as well.

By [full-history recovery](orbit49.md), two candidates inequivalent under station shifts have different analytic histories. Their coincidence times in the last half of the interval form a finite set, since the histories extend analytically past both ends for short durations. It follows that one rational fraction in the last half separates every inequivalent pair.

**A fixed finite menu.** Choose the duration threshold small enough that all preceding results hold. A menu of six fractions is unusable at some physical prefix only if for every fraction there is a pair of distinct orbits compatible with that same prefix whose means agree at that fraction. The pairs may differ among fractions.

Consider this incidence set in real variables consisting of the duration, the two complex prefix readings, the six fractions and the six pairs of complex coefficient lists. It is locally given by real analytic equalities and strict inequalities, splitting non-strict inequalities into cases if needed. Shift inequivalence can be expressed by positivity of the squared differences for each of the finitely many shifts. The set has finite fibers over its first five real coordinates, since the candidate lists at a fixed duration and prefix are finite and then so are the coincidence times.

For clarity, such an incidence set is a countable union of real analytic manifold pieces. To prove this, use induction on the number of coordinates. On open charts where the equalities vanish identically we are done. At any other point in the set, some defining analytic function has a first nonzero partial derivative of positive total order. A derivative one order lower vanishes there and has nonzero gradient. Use its zero hypersurface as an analytic chart, and impose all the original conditions there by induction. Countably many derivative choices and charts suffice by second countability, taking a countable chart cover for each regular hypersurface. No disjointness is required.

Each such manifold piece has dimension at most five. Otherwise in a neighborhood of maximal projection rank, the constant rank theorem would give an infinite fiber over the first five coordinates. The projection of each piece onto the six fractions thus has measure zero. Indeed a smooth map on compact coordinate cubes is Lipschitz, and a grid of side $h$ in at most five dimensions needs $O(h^{-5})$ cubes whose images have total six-dimensional volume $O(h)$. Take the countable union. This proves that almost every ordered menu of six last-half fractions works for all sufficiently short durations. Given the first two measurements, choose the first entry of the menu separating all remaining candidate orbits.

**Why two readings cannot suffice.** On the real sine slice $`z_1=i u,z_2=i v`$ the two mean components reduce to one real scalar by reflection. At any fixed sufficiently short positive first time its quadratic form is negative definite, since the two squared-magnitude responses are negative and the mixed quadratic vanishes by the charge rule. The [small-level circle argument](few.md#7-what-if-the-next-sample-time-depends-on-the-data) applies directly. On a small nonzero level of this reading the next time is fixed and its continuous real output cannot separate the whole circle. Different points are inequivalent since both charges are units and the group has odd order. A zero first time gives no information.

This is an exact-data result, with a menu existence proof. The constants and short-time threshold are not a numerical calibration procedure. See [the four fixed times](four49.md) for a design that also attains the full-history noise rate.

Run `python3 -I -B metric/check_adapt49.py` for [the checks](check_adapt49.py) and [output](adapt49_results.txt).
