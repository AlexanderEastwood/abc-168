# Four snapshots recover the first two modes

Take seven stations and keep their **mean** stretch and shear at each chosen time. The first two wave modes each have an unknown amplitude and phase. How many times must we look?

For sufficiently short durations **four fixed times suffice and every fixed choice of three fails**, even with perfect readings. Sampling at $T/4,T/2,3T/4,T$ also achieves the [sharp error law](mean_noise.md), up to constants. The price of averaging remains severe. An error of order $T^{117}$ can still hide a fixed change of phase.

For sharp adaptive counts and bounded readout errors see [one timing decision](binary.md).

## 1. Result and scope

Use the [same experiment, disks and error metric](mean_noise.md#1-experiment-and-result). Each sample is one complex mean. Times are fixed before the data arrive. We allow any known finite subset of the ladder. Let $s$ count its neutral modes and $h$ its charged modes, as defined for $L=3,5,7$ stations in the [ring calculation](ring.md). Suppose $`h\ge 1`$.

For all sufficiently short durations $T>0$, the minimum number $N$ of samples for exact determination up to a common cyclic shift satisfies
```math
 N=s+2\quad(h=1),\qquad N=s+4\quad(h=2).
```
In general we prove
```math
 N\le s+\min\left\{h(h+1)/2+1,\ 4h-1\right\}.
```
Both upper bounds admit fixed positive fractions of $T$ and attain the same worst-case error **orders** as the full history. For a subset with gaps, retain both terms of the [error formula](mean_noise.md#1-experiment-and-result) when neutral modes occur. Its simplification at seven uses consecutive coverage. The constants can depend strongly on the fractions. The constructions give no guarantee of practical conditioning. The lower bounds allow the times to depend on $T$ and even approach one another. [Three adaptive readings](#7-what-if-the-next-sample-time-depends-on-the-data) are necessary and sufficient for exact data in the first two modes at seven.

For seven stations the first two or three modes admit equally spaced schedules and almost every choice of the indicated number of fractions, by the exact certificate in section 6. Here is the comparison with the [schedule using all weights](mean_noise.md#2-an-explicit-sufficient-number-of-samples).

| First modes allowed | Neutral | Charged | All weights | Sufficient here | Proven minimum |
|---|---:|---:|---:|---:|---:|
| 1 | 0 | 1 | 2 | 2 | 2 |
| 2 | 0 | 2 | 11 | 4 | 4 |
| 3 | 1 | 2 | 12 | 5 | 5 |

## 2. Which differences can actually occur?

Use the [scaled variables and invariants](mean_noise.md#3-why-the-invariants-remain-stable) $`u,x,P=xx^*,H=x^{\otimes L}`$ and $`D=\max(\|\Delta u\|,\|\Delta P\|,\|\Delta H\|)`$. The goal is to bound $D$ by a constant times the maximum scaled sample discrepancy. If this fails uniformly as $`T\to0`$, a subsequence of differences divided by $D$ tends to $(U,Q,G)$ with maximum norm one. As in the linked proof, the derivative at zero in the invariant variables with squared-speed parameter zero must annihilate this triple at each selected fraction. That proof applies unchanged to a finite subset.

Here are two extra restrictions.

* $Q$ is Hermitian of rank at most two, by passage to the limit of differences of rank-one matrices.
* When $`G\ne0`$, write $`G=\gamma v^{\otimes L}`$ with $`\|v\|=1`$. Then
```math
 (I-vv^*)Q(I-vv^*)=0.
```

For the second assertion choose the larger scaled charged vector $x$ of norm $r$, interchanging the two inputs along a subsequence if necessary. Take $`x/r\to v`$. The [phase alignment estimate](mean_noise.md#3-why-the-invariants-remain-stable) gives the stated form of $G$ and bounds the component of the other vector perpendicular to $x$ by $O(D/r)$. Also $D=O(r^L)$ since $`\|\Delta H\|\le2r^L`$ and $`G\ne0`$. Compressing $`\Delta P/D`$ to the orthogonal complement of $x$ therefore gives norm $`O(D/r^2)\to0`$.

Equivalently $`Q=vz^*+zv^*`$ for some complex vector $z$. Indeed take $`z=Qv-(v^*Qv)v/2`$. This is the tangent space to the rank-one cone at $`vv^*`$. We can divide the entire triple by $`|\gamma|`$ and absorb the remaining phase into $v$, so that $`G=v^{\otimes L}`$.

Write $`p_1<\cdots\lt p_h`$ for the charged ladder weights $`q_i`$. Multiply the derivative output at fraction $t>0$ by $t^2$. It is a polynomial of the form
```math
 F(t)=\sum_{b\in B} a_b t^b
 +\sum_{i\le j} A_{ij}(Q_{ij})t^{p_i+p_j}
 +\sum_{|\alpha|=L} C_\alpha(v^\alpha)t^{\alpha\cdot p}.
```
Here $B$ starts as the set of neutral weights and $`a_b`$ are arbitrary complex coefficients, by the [invertible linear response](tidal.md#2-exact-electric-tensor-and-linear-response). Omit the last sum when $G=0$. All maps are real linear. Each $`A_{ij}`$ is injective on its domain, real on the diagonal and complex off it, by the [quadratic calculation](ring.md#3-quadratic-terms-reveal-complex-products). The [pure maps](ring.md#4-a-pure-harmonic-cannot-lose-its-phase-forever) $`C_{Le_i}`$ are invertible. We need no nonvanishing assumption on mixed terms.

All pair weights are distinct, even and separate from $B$. No $`Lp_i`$ equals a pair weight or a neutral weight, by parity and the gaps between ladder weights. Thus $F$ is never the zero polynomial for a nonzero triple. If $`G\ne0`$, look at the largest $i$ with $`v_i\ne0`$ and the weight $`Lp_i`$.

## 3. A short schedule by induction

Allow $B$ to include any additional distinct positive integer weights disjoint from the pair and pure weights. Set $`k=|B|+h(h+1)/2`$. We can choose $k+1$ distinct fractions in $(0,1]$ so that no nonzero triple above gives a polynomial vanishing at all the chosen points.

If $G=0$, any $k$ distinct positive points already work by [independence of distinct powers](tidal.md#5-error-bounds-and-minimum-sample-counts). For $h=1$ any $k+1$ work since the last sum has just one power.

For $h>1$ prepare a reduced problem with count $k-1$.

* If some $`b>L p_h`$, remove the largest $b$ from $B$.
* Otherwise remove mode $h$ and add all $h-1$ weights $`p_i+p_h`$, $`i\lt h`$, to $B$. This allows those mixed quadratic coefficients to vary freely.

Choose $k$ fractions $`t_j`$ for that problem by induction. Use $`\delta t_j`$ and $1$ for the original problem. To prove this works for all sufficiently small $`\delta>0`$, suppose there are counterexamples along $`\delta\to0`$. Necessarily $`G\ne0`$. Put
```math
 R=\mathrm{diag}(\delta^{p_i}),\qquad
 m=\|Rv\|,\qquad
 w=Rv/m,\qquad
 Q'=RQR/m^L,\qquad a_b'=\delta^b a_b/m^L .
```
Then $`F(\delta t)/m^L`$ has exactly the same form with $w,Q',a'$ in place of $v,Q,a$. In particular $Q'$ is tangent at $`ww^*`$ by the vector formula in section 2.

At the $k$ points $`t_j`$, the last sum is bounded since $`\|w\|=1`$. Inverting the fixed $k$-power evaluation matrix for the other two sums bounds all $`a_b'`$ and $Q'$. Pass to limits. The extra equation at $`t=1/\delta`$ in the rescaled polynomial, divided by its highest possible time power, forces the coefficient of that power to tend to zero.

In the first case this removes exactly the largest $b$. In the second case it gives $`C_{Le_h}(w_h^L)\to0`$, so the limiting direction has $`w_h=0`$. Tangency then gives $`Q'_{hh}=0`$ in the limit. The principal block is tangent at the remaining direction, which still has norm one. In either case we now have a forbidden nonzero solution of the reduced problem at all $k$ points. This proves the induction. For $p=(3,17)$ and $L=7$ the reduced problem has weights $6,20,21$, so its three fractions can be $1/3,2/3,1$.

## 4. A linear bound for large mode lists

Almost every choice of $s+4h-1$ fractions works. Here is a parameter count that accounts for the possibility of just one real constraint per time.

Work over the countable real field generated over the rationals by the finitely many response coefficients, taking real and imaginary parts. Choose the fractions algebraically independent over this field. Almost every tuple qualifies since the zero set of each nonzero polynomial has measure zero by induction in the number of variables and integration along lines.

For $`G\ne0`$ the normalized $v$ contributes at most $2h-1$ algebraically independent real coordinates, using $`\|v\|=1`$. The vector $z$ chosen in section 2 has $`\mathrm{Im}(v^*z)=0`$, so contributes at most $2h-1$ more. For $G=0$, a spectral decomposition writes $Q$ as the sum of at most two signed outer products. Each vector can have one nonzero entry made real by removing its phase, again needing at most $2h-1$ real coordinates.

The first $s$ fractions determine all the $`a_b`$ from these parameters by an invertible power matrix if $F$ vanishes there. Each further fraction where $F$ vanishes is algebraic over the field generated by the parameters and the first $s$ fractions, since some real component of $F$ is a nonzero polynomial. Consequently at most $s+4h-2$ fractions could be algebraically independent, a contradiction.

Rational schedules also exist. Take the closure of the possible normalized limiting triples of section 2 before absorbing $`\gamma`$, keeping maximum norm one. This set is compact and retains the two restrictions there, since directions have convergent subsequences and the rank condition is closed. At a successful independent tuple the maximum sample magnitude has a strictly positive minimum over this set. Nearby fractions therefore work too.

Both upper-bound proofs exclude all normalized limiting counterexamples. This gives the claimed uniform control of $D$ and hence the [same deterministic error rates](mean_noise.md#4-passing-back-to-amplitudes) by the same lifting argument and full-history lower bounds.

## 5. Why three times cannot suffice for two charged modes

Restrict every original coefficient to $`z_j=i r_j`$ with $`r_j`$ real. These are pure sine profiles. The [reflection](phase.md#1-what-is-fixed-and-what-is-recovered) $`Y\mapsto-Y`$ fixes such a profile and permutes the stations. It reverses the second marked axis, conjugating the shear. Each mean is therefore real. Distinct points on this slice remain distinct modulo shifts, since an odd-order root of unity is real only when it is one.

Consider the real sample functions at fixed physical times near launch. At zero amplitudes take the $s$ linear coefficient functions for neutral variables and the three coefficient functions of $u^2,uv,v^2$ for the two real charged variables $u,v$. By the ring formulas each is
```math
 c\tau^{e}(1+O(\tau^2)),\qquad c\ne0,
```
analytic with distinct exponents $e=b-2$ or $`p_i+p_j-2`$. In particular the surviving cross product on this slice is real up to its fixed sign and the quadratic map does not kill it.

These $s+3$ columns are independent at **any** $s+3$ distinct positive times in a sufficiently short interval. To see this, order the functions by increasing leading exponent, divide by the first and differentiate the others. The resulting functions have distinct leading exponents $`e_j-e_1-1`$ and nonzero coefficients. Induction and Rolle's theorem bound the number of distinct positive zeros of a nontrivial linear combination by the number of columns minus one. The interval can be chosen before the sample times.

Apply an invertible real change of output coordinates to these readings so the neutral linear columns occupy the first $s$ positions and the three charged quadratic monomials give, in the last three positions,
```math
 (u^2-v^2,\ 2uv,\ u^2+v^2).
```
Hold the first $s$ transformed outputs at their zero-input values by solving for the neutral variables near zero. The implicit function theorem gives analytic functions of $u,v$ vanishing to at least second order since charged linear terms vanish. Thus the last three outputs after subtracting constants retain the displayed quadratic part, with remainders of order three.

Write $`u+iv=r e^{i\theta}`$. The first two remaining outputs together are $`r^2(e^{2i\theta}+O(r))`$ with the expansion smooth in $`r,\theta`$. For small $`\rho>0`$ fix their modulus to be $`\rho^2`$ by solving for $`r=\rho(1+O(\rho))`$. This follows by setting $`r=\rho R`$ and solving near $R=1$. The lifted argument $`\psi(\theta)=2\theta+O(\rho)`$ has derivative $`2+O(\rho)>0`$ and increases by $`4\pi`$ per turn. Thus
```math
 \theta'=\psi^{-1}(\psi(\theta)+2\pi)
```
gives a different point with the same first two readings. Applying the operation twice gives $`\theta+2\pi`$. The difference of the third readings at these paired points is continuous and changes sign under pairing, so it vanishes somewhere. This is an exact collision inside arbitrarily small disks. Repeated or zero times give no extra information and shorter lists can be padded to $s+3$ distinct positive times.

With only one charged mode, use the same argument through the elimination step with $s+1$ columns. The remaining scalar output is $u^2+O(u^3)$ after normalization, taking the same small positive value on opposite sides of zero. This proves the other sharp lower bound.

## 6. Certifying equally spaced samples

For the first two or three modes at seven stations, use $m=4$ or $5$ samples respectively. We certify the fractions $`1/m,2/m,\ldots,1`$. We test the derivative polynomials in section 2. Their uniform bound passes to the exact nonlinear records by the same limit argument. Both certificates use exact arithmetic in [the accompanying script](check_few.py).

We can use $`t=1,\ldots,m`$ in place of the fractions. Absorb $`m^{-p_i}`$ into each charged coordinate, scaling the rows and columns of $Q$ accordingly, and $m^{-99}$ into the possible neutral coefficient. This preserves tangency. The direction vector need only be nonzero. If $G=0$ the ordinary power matrix already settles the claim, so take $`G=v^{\otimes 7}`$.

### The coefficient calculation

Write $v=(ia,ib)$ in the charged coordinates corresponding to the first signed harmonic and the conjugate of the second. At squared-speed parameter zero, compute the shear for these two signed inputs alone, with their opposite harmonics formally set to zero. The degree-seven part of $t^2 Z$ is
```math
 \sum_{j=0}^7 c_j a^{7-j}b^j t^{21+14j}, \qquad c_j\in\mathbb Q(\sqrt{2}).
```
Reversing both frequencies replaces $`\sqrt{2}`$ by $`-\sqrt{2}`$ in the coefficients, denoted by $`\sigma`$. The opposite amplitudes are $`-i\bar a,-i\bar b`$, so the other contribution has coefficients $`-\sigma(c_j)`$ on the conjugate monomials. At degree seven these two choices of signs exhaust the surviving terms involving only charged modes. Their charges have to sum to $7$ or $-7$.

For reproducibility, the script substitutes the [geodesic equations](phase.md#2-the-geodesic-and-the-proper-time-powers) into the [angular tidal formula](tidal.md#2-exact-electric-tensor-and-linear-response). It uses $U=u/t$, $W=w$, $`H=twv_{\rm null}`$ with $`v_{\rm null}`$ the second null coordinate, and angular velocity $P=(X,iY)/t$. The two spatial exponentials and the rotation factor for the shear start at one. Store each series through degree seven in $a,b$, suppressing the known time factors. Then $`t\,d/dt`$ acts on each scaled monomial $a^i b^j$ by $3i+17j$. For example $`t\,dU/dt+U=W`$, so the coefficient of $U$ is that of $W$ divided by $3i+17j+1$. The script also checks the lower-order terms against the ring formulas.

### Eliminating the quadratic and neutral coefficients

The real sample equations have columns $A t^6,B t^{20},C t^{34}$ on $`Q_{11},\mathrm{Re}Q_{12},Q_{22}`$ from the [quadratic formula](ring.md#3-quadratic-terms-reveal-complex-products). Here $A=-634/3$, $B=-610760/51$ and $C=-5340976/17$. The imaginary equations have a nonzero multiple of $t^{20}$ on $`\mathrm{Im}Q_{12}`$. For three modes there is also a column $t^{99}$ on an independent scalar in each part. In the real part append the eight columns
```math
 (c_j-\sigma(c_j))t^{21+14j}
```
on the real parts of the monomials. In the imaginary part append $`(c_j+\sigma(c_j))t^{21+14j}`$ on their imaginary parts.

Reduce each leading block to identity above zeros by row operations. Read the last eight entries of every row as coefficients of a homogeneous degree-seven polynomial in $p=(a,b)$. Let $`R_1,R_2,R_3`$ be those in the first three real rows and $R$ in the last real row. Let $`F_1,F_2,F_3`$ be those in the last three imaginary rows. All these forms have real coefficients. A kernel requires
```math
 (Q_{11},\mathrm{Re}Q_{12},Q_{22})=-\mathrm{Re}(R_1,R_2,R_3)(p),
 \qquad \mathrm{Re} R(p)=0,\qquad
 \mathrm{Im} F_i(p)=0.
```

### Two rank tests

Introduce a second pair $q=(c,d)$, eventually $`q=\bar p`$. For distinct projective directions $`[p]\ne[q]`$ the following six forms must vanish at a kernel with $`q=\bar p`$.
```math
 \frac{F_i(p)F_j(q)-F_j(p)F_i(q)}{bc-ad}\quad(i\lt j),
 \qquad F_i(p)R(q)+R(p)F_i(q)\quad(1\le i\le3).
```
The first three are polynomials of degree six in each pair, by factoring differences of powers. The rest have degree seven in each pair. Multiply each by every monomial needed to reach degree eleven in each pair. The resulting coefficient matrix has rank $144=12^2$, so the products span **all** forms of that bidegree. At least one monomial is nonzero whenever both pairs are nonzero. This excludes distinct directions. It also rules out a common projective zero of the $`F_i`$. At such a zero take $p=q$, where the divided expressions vanish too, since each involves a first derivative times a vanishing value.

For coincident directions write $`p=e^{i\phi}(r,s)`$ for real $r,s$. Some $`F_i(r,s)`$ is nonzero, so $`e^{7i\phi}=\pm1`$. The remaining real equation gives $R(r,s)=0$. Compressing $Q$ to the direction $(-s,r)$ by tangency gives
```math
 s^2 R_1(r,s)-2rs R_2(r,s)+r^2 R_3(r,s)=0.
```
Multiply these two forms of degrees seven and nine by all monomials bringing each to degree fifteen. The coefficient matrix has rank $16$, excluding any common nonzero solution.

The script verifies both ranks for both schedules modulo $3137$ with $`\sqrt{2}\mapsto842`$, checking primality, the square relation and all required inverses. A nonzero minor after reduction proves it was nonzero before reduction. The same minors and elimination pivots are rational functions of the sample fractions. Since they succeed here, failure is confined to a set of measure zero. This proves the equally spaced and generic claims in section 1.

## 7. What if the next sample time depends on the data?

For the first two modes at seven stations, two samples still fail even if the second time can be chosen arbitrarily from the first reading. Restrict again to the real sine slice, choosing coordinates $`z_1=iu`$, $`\bar z_2=iv`$. For a fixed positive first time $`\tau`$ the first output is real. Its quadratic part, multiplied by $`\tau^2`$ and written in $`x=\tau^3 u`$, $`y=\tau^{17} v`$, is
```math
 (A+O(\tau^2))x^2+(B+O(\tau^2))xy+(C+O(\tau^2))y^2.
```
This is negative definite for short times since $`A<0`$ and $4AC-B^2>0$. A small negative level of the exact output relative to its zero-input value therefore contains a circle. Indeed in each direction the radial derivative is strictly negative for small positive radius, uniformly in angle at the chosen time. The level can be taken small enough to stay in the allowed disks. On this circle the second time is fixed, and the second mean is a continuous real function. It takes the same value somewhere at two opposite angular parameters by the sign change of their difference under a half turn. If the first time is zero it provides no information. Thus at least three and at most four adaptive samples are required.

### Three adaptive samples suffice for exact data

Use $T/3,2T/3$ first. The key is that **only finitely many candidates** can give any pair of readings, counting station shifts separately. Once this is shown, take any two of the candidates that are inequivalent. Their exact mean histories are different by [ring recovery](ring.md#5-recovering-a-mixture-at-seven). They are real analytic, so their coincidence set in the last third of the interval has empty interior. A finite union of these closed sets cannot cover that interval. Pick the first rational fraction in a fixed enumeration in the last third separating every such pair. This existential choice uses exact data and gives no stability bound.

The analytic dependence argument works on any fixed compact time interval, in particular $[0,3]$, by the same finite subdivision about the zero wave. Here is the finiteness argument. Scale by $T/3$ instead of $T$, so sample at $t=1,2$ and use speed parameter $`\mu=(T/3)^2`$. Complexify the scaled charged coordinates and their conjugates as independent variables $x=i(a,b)$ and $y=-i(c,d)$ near zero. Take the holomorphic extensions of twice the real part and $2i$ times the imaginary part of the scaled mean times $t^2$ at both times. We show the simultaneous zero is isolated on a fixed complex ball, uniformly as $`\mu\to0`$.

If this fails, take nonzero solutions tending to zero with $`\mu\to0`$. Use conjugation symmetry to assume $`\|x\|\ge\|y\|`$, and divide by
```math
 D=\max(\|x\|\|y\|,\|x\|^7,\|y\|^7).
```
As in section 2, only the derivative in the invariant entries at zero can survive. The normalized matrix $`xy^\top/D`$ and the two seventh tensors divided by $D$ have limits on a subsequence. The tensor of $y$ tends to zero after division since $`\|y\|^7/D\le\|y\|^5`$.

If both tensors disappear, a nonzero rank-one matrix $Q$ remains. The imaginary equation forces $`Q_{12}=Q_{21}`$ since the difference coefficient $E$ below is nonzero. Then
```math
 A Q_{11}+B Q_{12} u+C Q_{22}u^2=0,\qquad u=1,2^{14}.
```
Rank one would require $B^2 2^{14}=AC(1+2^{14})^2$, excluded by the script.

Otherwise pass to limits of $(a,b)/D^{1/7}$ and $(c,d)/D^{6/7}$, denoting them again by $(a,b),(c,d)$. The first pair is nonzero and the second bounded because $`\|x\|\|y\|\le D`$. Write $`R_t,I_t`$ for the forms with coefficients $`(c_j-\sigma(c_j))t^{21+14j}`$ and $`(c_j+\sigma(c_j))t^{21+14j}`$ respectively, in order of increasing exponent of $b$. The remaining equations are
```math
 \begin{aligned}
 (2Aa t^6+B b t^{20})c+(B a t^{20}+2C b t^{34})d+R_t(a,b)&=0,\\
 E(ad-bc)t^{20}+I_t(a,b)&=0 .
 \end{aligned}
```
Here $E$ is the difference of the [quadratic multipliers](ring.md#3-quadratic-terms-reveal-complex-products) at $`(2\sqrt2,12\sqrt2)`$ and its simultaneous negative. The sum is $B$. These equations use only the $x$ tensor, explaining the absence of a conjugate term.

Subtract the second equations after dividing by $t^{20}$ to get a degree-seven binary form. Use both first equations and the second at $t=1$ to form a three-by-three determinant on $(c,d,1)$, a degree-nine binary form. Both must vanish. The last rank test in the script spans all degree-fifteen forms as in section 6, excluding any nonzero $(a,b)$. This proves uniform isolation.

On the boundary of a sufficiently small closed ball the output norm is therefore bounded below by a positive constant, by compactness including $`\mu=0`$. Physical inputs shrink to zero in these scaled variables as $`T\to0`$, so their outputs tend uniformly to zero. Each corresponding complex fiber inside the ball is compact, misses its boundary and is locally a common holomorphic zero set. Hence it is finite.

For completeness, the last fact follows by induction on ambient dimension. In one variable use the identity theorem. For a compact analytic subset of complex Euclidean space each vertical line meets it finitely by the same one-variable fact. Project away the last coordinate. Near any base point take disjoint small vertical disks about its finitely many fiber points. Compactness excludes other points above nearby base points. In each disk choose one local defining function $f$ not identically zero along the line, with no zeros on the boundary. For nearby parameters take the product over its zeros inside, with multiplicities, of a formal linear combination of all local defining functions evaluated there. This polynomial in the formal coefficients has holomorphic coefficients in the base variables. Indeed the power sums are contour integrals of powers of the combination times $`(\partial_z f)/f`$ divided by $`2\pi i`$, and Newton's identities give the product. The polynomial vanishes identically exactly when some root is a common zero. Thus each local projection is analytic, as is their finite union by multiplying their defining equations across sets. The projected set is compact and hence finite by induction. Its finite fibers finish the proof.

These statements concern sampling of a prescribed gravitational model. The calculation assumes the dynamics, clock and array geometry throughout.

Run `python3 -I -B metric/check_few.py` for [finite checks](check_few.py) and [results](few_results.txt).
