# The small oscillation that distinguishes a pure wave from its imitation

A [pure wave and a four-mode mixture](impostor.md) can have exactly the same clock lifetime, leading tidal readings, focusing ratios and gyroscope drift. **The first correction to the pair of tidal signals distinguishes them.** In this example its size relative to the leading divergence is of order the square root of the remaining time. The oscillation can carry information about both the wave near the limiting orbit and the route taken to get there.

We give an exact reconstruction from these successively smaller terms. A scalar reading alone is enough if one allows more orders. The result includes mixed signs at a common node. The [more general argument without a common node](contact.md) uses different hypotheses.

## 1. The observation and result

Use the [fixed Pell equations and normal launch](barrier.md#1-the-scope-of-the-result) at $Y=0$ with shared zero and known launch normalization. The physical profile is
```math
 C(s,Y)=-\sum_q \frac{b_q}{k_q}s^{q-1}\sin(k_qY),\qquad
 k_q^2=q^2-1,\qquad j(s)=\sum_q b_q s^q.
```
Assume a smooth global profile, allowing a finite sum or infinitely many terms. All signs are allowed. We impose conditions on the fall in section 2. They hold for the common negative slopes in [the two-moment calculation](stretch.md) in this fixed model and for the nearby mixtures in [the matching construction](impostor.md).

Use $`\Delta=\tau_*-\tau`$ and read the trace of the tidal tensor, optionally also its component on the parallel unit axis $`\partial_Y`$. For convenience transform the readings to
```math
 F=\Delta\sqrt{2\mathrm{Ric}(T,T)-1},\qquad H=-\Delta^2 E_{YY}.
```
We use exact asymptotic data in $`\Delta`$ in the fixed units. We initially assume this remaining-time variable is available. [Section 7](#7-using-the-tide-itself-to-set-the-times) replaces it by timed crossings of known trace levels. No measurements at launch or on any macroscopic interval are inputs to the recovery.

The data through relative order $r$ mean the coefficients of all terms of real order at most $r$ in $F$ or in $F,H$. A term $`\Delta^{a+i b}`$ means $`\Delta^a\exp(i b\log\Delta)`$ and has real order $a$. Coefficients at conjugate exponents are paired to give real functions. The expansions exist to every finite order. Equivalently two records through $r$ agree if their differences are $`o(\Delta^r)`$.

There are two possible rates.

* **Oscillatory approach** has $`\delta=1/2`$. This includes the [large-amplitude matched examples](impostor.md#2-a-scaling-that-matches-actual-lifetimes).
* If the leading oscillation vanishes, use $`\delta=2`$. We include this case to avoid a genericity assumption. We do not require that a launch of this exceptional kind exists.

For a known list of $N$ allowed weights, the following orders **suffice** to determine all physical coefficients $`b_q`$.

| Readings | Relative order |
|---|---:|
| Trace alone | $`\delta\max(1,N-2)`$ |
| Trace and transverse component | $`\delta\max(1,N-3)`$ |

When at most $N$ weights are occupied but their labels are unknown, replace $N$ in this table by $2N$. With no cutoff, the complete asymptotic expansion of the trace determines the full profile. We do not claim optimal orders, a stable inversion or practical access to arbitrarily small corrections. The metric and its gravitational equations are inputs to the proof.

## 2. Which falls are included?

Along the node put $`\xi=\log u`$, $`e=u/\dot u=d\tau/d\xi`$ and $c=uv/2-1$ as in [the launch equations](escape.md#3-the-observer-launched-from-the-central-torus). Use primes for derivatives in $`\xi`$. Assume a finite future end with
```math
 \xi\to\infty,\qquad s\to s_*>0,\qquad
 W=(\log s)'\to0,\qquad e\to0,\qquad c\to c_*>1/\sqrt2 .
```
Write $`y=\log(s/s_*)`$ and use the translated profile
```math
 J(y)=j(s_*\exp y)=\sum_q a_q\exp(qy),\qquad a_q=b_q s_*^q .
```
Denote its $l$-th derivative by $`J_l(y)`$ and its signed moment at the limit by $`M_l=J_l(0)=\sum_q a_q q^l`$. In particular $`J_0=J`$. These functions are analytic by the [global convergence estimate](barrier.md#1-the-scope-of-the-result). The exact equations are
```math
 \begin{aligned}
 y'&=W,\qquad e'=-ce,\qquad W'=-J_1+c(1-J-W),\\
 2c'&=e^2+W^2-W(1-J),\qquad
 2c^2=3-2J-W^2-e^2.
 \end{aligned}
```
Thus $`M_0=3/2-c_*^2`$ and $`M_1=c_*(1-M_0)`$ since the limiting state is stationary. Set
```math
 K=M_2+c_*M_1+\frac{M_0^2-2M_0}{2},\qquad
 \omega^2=\frac{K+1/2}{c_*^2}-\frac14 .
```
The final hypothesis is $`\omega^2>0`$. This gives a decaying oscillation in the linearized radial motion. For negative slopes the [stability calculation](stability.md#2-the-full-equations-near-the-orbit) gives $`c_*>1`$ and $`K>2c_*^2`$. The matched examples preserve these constants. The frequency $`\omega>0`$ is also the one in the [focusing law](focus.md#3-why-the-oscillation-has-this-frequency) at a nodal orbit.

## 3. The expansion and the two rates

At late times $e$ decreases strictly, so use it as coordinate. Denote $`Z=(y,W)^\top`$. Choosing the positive root for $c$ gives the analytic system
```math
 e\frac{d Z}{de}
 =\binom{-W/c}{J_1/c-1+J+W}
 = A Z+G(Z,e^2),\qquad
 A=\begin{pmatrix}0&-1/c_*\\ (K+1/2)/c_*&1\end{pmatrix},
```
where $`G=O(|Z|^2+e^2)`$. For the lower left entry use $`\partial_y c=-M_1/(2c_*)`$ at the limit. The two eigenvalues of $A$ are $`\lambda=1/2+i\omega`$ and $`\bar\lambda`$.

Here are details ensuring that no unmeasured, arbitrarily fast decaying contribution is lost. Put $`t=-\log e`$. Then $dZ/dt=-AZ-G$. The norm of $`\exp(-At)`$ is bounded by $`C\exp(-t/2)`$ for $`t\ge0`$ by diagonalization. Starting sufficiently late, use $`|G|\le\eta |Z|+C\exp(-2t)`$ with arbitrarily small $`\eta`$. Variation of constants and the integral inequality after multiplication by $`\exp(t/2)`$ give $`Z=O(\exp(-t/3))`$ by taking $`C\eta<1/6`$. Hence $`\exp(At)G`$ is integrable and $`\exp(At)Z`$ tends to a vector $v$. Integrating the tail first gives $`Z=O(\exp(-t/2))`$ and then
```math
 Z=\exp(-At)v+O(\exp(-t)).
```

The expansion continues in powers $`e^\nu`$ with $`\nu`$ a nonnegative integer combination of $`\lambda,\bar\lambda`$ of positive real part. Here $`e^\nu`$ is the proper-time rate raised to that power. At each real order $n/2$, $`n\ge2`$, substitute the lower terms into $G$. Each coefficient at exponent $`\nu`$ gives a coefficient of $Z$ by applying $`(\nu\mathbf 1-A)^{-1}`$. All these inverses exist since $`\Re\nu\ge1`$. Indeed an $O(e^{n/2})$ error in $Z$ changes $G$ by $O(e^{(n+1)/2})$, and integrating the resulting error from $t$ to infinity against the backward matrix exponential costs only a constant since $(n+1)/2>1/2$. This proves the expansion inductively. The differential equation gives the same remainder orders under each fixed number of applications of $`e\,d/de`$.

If $`v\ne0`$, the first component of $`\exp(-At)v`$ is a nonzero combination of the two conjugate powers, since neither eigenvector has zero first component. Thus $y$ has real leading order $1/2$. If $v=0$ the recurrence gives only even integer powers. At order two the forcing in the second equation is $`(1-M_0)/(4c_*^2)`$ from the $-e^2/2$ in $c^2$. Consequently
```math
 y=-\frac{1-M_0}{4c_*(2c_*^2+K+1/2)}e^2+O(e^4).
```
This coefficient is nonzero since $`M_0<1`$.

Changing from $e$ to $`\Delta`$ preserves the leading order of $y$, since
```math
 \Delta=\int_0^e\frac{dr}{c(r)}=\frac{e}{c_*}(1+O(e^\delta)).
```
The integral can be expanded term by term with the same relative remainder. To invert it write $`e=c_*\Delta(1+b)`$ with $`b=O(\Delta^\delta)`$. At each order substitute the known lower terms into the relative correction, which starts at positive order. The derivative of the integral in $e$ stays bounded away from zero, so the residual bounds the inversion error. Powers of $1+b$ expand by Taylor's formula. Euler differentiation remains valid by $`de/d\Delta=c`$. This gives the claimed expansions in $`\Delta`$. At each real order the coefficients are unique, since a finite sum of distinct exponentials in $`\log\Delta`$ tending to zero has every coefficient zero, by averaging against their individual conjugate frequencies.

**Why the matched examples oscillate.** In [the rescaled null argument](impostor.md#2-a-scaling-that-matches-actual-lifetimes) the sole change to the radial system is the replacement of $e^2$ in $c^2$ by $`\mu e^2`$. At $`\mu=0`$ the identically zero radial solution is available. Two solutions with the same $v$ must coincide by the uniqueness proof of section 5 below, which works unchanged for this parameter. The reference null launch has $s$ starting at zero, so cannot be the identically stationary radial trajectory. Its $v$ is therefore nonzero. This vector varies continuously for nearby rescaled launches. Start them at a fixed small common $e$ on its decreasing branch by smooth dependence and transversality, then use the uniformly convergent integral for $v$ above. The uniform bounds follow by taking the initial state small, since the linear matrices are identical for the matching perturbations and the analytic remainders have common local bounds. Hence $`v\ne0`$ for the sufficiently small parameters used there. The final physical rescaling multiplies the time and rate by the same positive constant and cannot cancel that oscillation.

## 4. Extracting the moments from the measurements

Write $`D=\Delta\,d/d\Delta`$ and $`B=e/\Delta`$. The leading trace gives $`F(0)=1/c_*`$ using the [Ricci formula](escape.md#3-the-observer-launched-from-the-central-torus). Indeed at late times $`W<1`$ and $F=(1-W)/B$. We have the identities
```math
 \begin{aligned}
 W&=1-BF,\qquad c=(1+D)B,\qquad
 J=3/2-c^2-(W^2+\Delta^2B^2)/2,\\
 2B D c&=W(1-J)-W^2-\Delta^2 B^2 .
 \end{aligned}
```
In particular the last equation recovers the coefficients of $B$ one order at a time from $F$, starting at $`B(0)=c_*`$. At exponent $`\nu`$ with positive real part, the multiplier of the new unknown $`B_\nu`$ on bringing everything to the left is
```math
 2c_*\nu(1+\nu)+(1-M_0)/c_* .
```
It is nonzero because both roots have negative real part. All remaining terms involve the observed $F$ and earlier coefficients of $B$. Thus the recovery costs no asymptotic order. The same computation shows that the order-$`1/2`$ oscillation is visible in $F$ exactly when $`v\ne0`$. Otherwise zero $F$ coefficients there would force the corresponding $B,W,y$ coefficients to vanish as well. Consequently the frequency in the oscillatory case is read directly from the trace.

Now use
```math
 Dy=-W/B,\qquad J_1=c(1-J-W)+B D W,\qquad
 J_2=B^2H-c J_1-\frac{J^2-2J(1-W)}2 .
```
The first two follow from the equations of motion and the third is the [transverse tidal formula](stretch.md#1-two-readings), which uses no sign assumption in its derivation. The integration for $y$ fixes its constant to zero and divides by the nonzero exponent at every later term.

Through real order $`k\delta`$ for $`k\ge1`$, the scalar data now give $`y,J_1(y)`$ through that order. They determine $`M_0,\ldots,M_{k+1}`$. With the second reading, $`J_2(y)`$ gives through $`M_{k+2}`$. Indeed subtract the previously determined Taylor terms of $`J_l(y)`$ at zero. At order $`r\delta`$ the next term is $`M_{l+r}/r!`$ times the $r$-th power of the leading part of $y$, which is not identically zero. One can use its highest frequency coefficient in the oscillatory case. There is no division by a time-dependent oscillation at any of its zeros.

In particular, the four-mode perturbation in [the matched example](impostor.md#1-matching-the-endpoint) changes $`M_3`$ by exactly $`\theta`$. If its first trace correction agrees with the pure wave, the first correction in the reconstructed $`J_2`$ differs by $`\theta`$ times the common leading part of $y$. Thus at least one of $F,H$ distinguishes the two by relative order $1/2$. More generally the [longer matching lists](impostor.md#4-matching-geometry-to-arbitrary-finite-order-at-both-ends-of-the-experiment) that first differ in $`M_{d+1}`$ separate by order $(d-1)/2$ in the pair, or $d/2$ from the trace alone. These are sufficient orders, since the rates of approach may already differ earlier.

## 5. From signed moments to physical amplitudes

On $N$ known weights the first $N$ moments starting at zero give all $`a_q`$ by the Vandermonde matrix. Two lists of at most $N$ weights have a union of size at most $2N$, so $2N$ moments give uniqueness without knowing the labels. All moments for an infinite profile determine the analytic function $J(y)$ near zero and hence along the negative real axis. Its coefficients as a power series in $`\exp(y)`$ are the $`a_q`$. Thus the orders in section 1 suffice for the translated profile. They also provide the radial leading vector $v$ by section 4, using $`e\sim c_*\Delta`$ and $W=1-BF$. In the exceptional branch it is zero.

To see why the scale $`s_*`$ is determined too, compare two solutions for the same translated profile and vector $v$. In $`t=-\log e`$ use the notation of section 3. The difference $`L=\exp(At)(Z-\widetilde Z)`$ tends to zero and obeys a linear equation with coefficient norm $`O(\exp(-t/2))`$. Indeed the difference of the nonlinear remainders is bounded by $`C(|Z|+|\widetilde Z|+\exp(-2t))|Z-\widetilde Z|`$, and the product of the two opposite matrix exponential norms is bounded. An integrable coefficient cannot drive a nonzero vector to zero, by the reverse integral inequality. Hence $L=0$ and both radial trajectories agree at the same $e$. Integrating $1/c$ gives equality in remaining time as well.

Continue backward by the full system of section 2 divided by $e$ to use proper time, keeping $c$ as a variable so no positive-root choice is needed away from the end. Uniqueness holds at each interior point since $e>0$. At launch $`e\to0`$ and $`s/\tau\to1`$. The elapsed lifetimes must be equal, as otherwise one reaches $e=0$ while the other is interior. Finally
```math
 s_*=\lim_{\tau\downarrow0}\tau\exp(-y(\tau)),\qquad b_q=a_q/s_*^q .
```
Thus absolute amplitudes are unique in the prescribed launch units. This last step is an identifiability argument by continuation. It gives no guarantee of stable backward integration.

Run `python3 -I -B metric/check_subleading.py` for [rational checks](check_subleading.py) and [results](subleading_results.txt). They exercise the multiscale recurrences and inverse formulas. The existence and uniqueness arguments are analytic.

## 6. A fixed set of late readings with no frequency bound

The expansion also gives a test using only finitely many **values**, even when no upper bound on the weights is supplied. Use the same assumptions as above. Suppose each wave has at most $N$ occupied weights, with labels unknown. Set
```math
 k=\max(1,2N-2),\qquad m=\max(10,k+4)=\max(10,2N+2).
```
We prescribe $m$ offsets $d$ in $[0,1]$. At remaining time $`\Delta`$, use the trace reading $F$ at each $`\Delta\exp(-d)`$. For **each fixed pair** of different physical waves,
```math
 \boxed{\displaystyle
 \max_d|F_1(\Delta\exp(-d))-F_2(\Delta\exp(-d))|
 \ge C_{12}\Delta^{2k}}
```
for all sufficiently small $`\Delta>0`$, with $`C_{12}>0`$. If at least one fall oscillates, the exponent can be replaced by $k/2$. A known common list of $N$ allowed weights permits $`k=\max(1,N-2)`$ and $`m=\max(10,k+4)`$ throughout.

The schedule is independent of the pair, while the constant and the point from which the estimate holds can depend on it. This gives separation of any fixed alternatives sufficiently late. It does not supply a single finite window known to work simultaneously for every pair. Compare the [uniform result on bounded sets](contact.md). The estimate assumes exact offsets and exact knowledge of remaining time.

### The schedule

Put $`L=m-7\ge3`$ and $a=2^{1/L}$. Use the offsets
```math
 0,\qquad h_i=a^{i-1}/6\quad(1\le i\le L),\qquad
 2h_i,\ 3h_i\quad(1\le i\le3).
```
All are less than one. The $`h_i`$ are linearly independent over the rationals since $x^L-2$ is irreducible by Eisenstein at 2. The three reciprocals $`1/h_i`$ for $`i\le3`$ are also rationally independent, as multiplication by $`h_3`$ gives $a^2,a,1$.

### Why the oscillation cannot disappear at all the readings

Consider the first real order $r$ at which the expansions of $F$ differ. It exists by sections 4 and 5. If both falls have the even expansion then $`r\le2k`$ and the leading difference has a nonzero constant coefficient. When only one oscillates, either the constant terms differ or that oscillation is visible at $r=1/2$. For two oscillating falls $`r\le k/2`$. At nonconstant leading difference the relevant terms are
```math
 \Delta^r\sum_{b\in S} A_b\exp(i b\log\Delta)
```
for distinct real frequencies $b$ with nonzero coefficients. The offset measurements, divided by $`\Delta^r`$, have leading vector given by the matrix
```math
 T_{db}=\exp(-r d)\exp(-i b d)
```
applied to the vector of $`A_b\exp(i b\log\Delta)`$. The latter has fixed positive norm. Full column rank of this fixed matrix therefore proves the bound, since the remaining vector tends to zero. The real row factors do not affect rank.

* At $r=1/2$ there are at most four frequencies from $`\pm\omega_1,\pm\omega_2`$, allowing also the case of just one oscillating fall. They span a space over the rationals of dimension at most two. On at least one of the three grids $`0,h_i,2h_i,3h_i`$ the numbers $`\exp(-i b h_i)`$ are distinct as $b$ varies. Indeed a collision would put $`2\pi/h_i`$ in the rational span of the frequencies. This cannot hold for all three reciprocals. The corresponding Vandermonde matrix has full column rank.
* At a later first difference of two oscillating falls the frequencies of their first oscillations must agree by section 4. Write this frequency as $`\omega`$. By the expansion of section 3 the possible frequencies at order $r=n/2$ belong to $`(-n+2j)\omega`$, $`0\le j\le n\le k`$. After a further common phase is removed from each row, the columns are powers of the nodes $`\exp(-2i\omega d)`$. We show that there are at least $`m-3\ge k+1`$ distinct nodes. This suffices even if some intermediate powers are missing.

For this last count, represent each offset by its integer coefficient vector in the independent list $`h_i`$. These vectors are zero and points on positive coordinate axes, with at most three points per axis. Equal nodes require the difference of offsets to be an integer multiple of $`\pi/\omega`$. Hence all nonzero differences giving collisions are rational multiples of each other, and the same holds for the coefficient vectors of those differences. If their common direction has one nonzero coordinate, only the origin and points on that axis can collide, losing at most three nodes. If it has two nonzero coordinates, each such collision joins a point of one fixed axis to a point of the other, in a fixed ratio of coordinates. These are disjoint pairs and there are at most three. No other direction occurs. This completes the count.

The [checker](check_subleading.py) also tests this count on the offset vectors. The asymptotic separation bound follows from the proof.

## 7. Using the tide itself to set the times

The preceding tests use remaining time. There is also a version using only the tidal trace and **elapsed** proper times, with no advance knowledge of the lifetime. Use a positive threshold $x$ and record the event when
```math
 (2\mathrm{Ric}(T,T)-1)^{-1/2}=x .
```
For sufficiently small $x$ there is a unique such event. Indeed $`x=\Delta/F(\Delta)\sim c_*\Delta`$ and $`dx/d\Delta\to c_*>0`$ by the differentiated expansion. The trace is bounded on each earlier compact time interval. Equivalently use the first crossing of the trace level $(1+x^{-2})/2$.

Take the elapsed time between the events at $x$ and $x/2$, in units of $x$. Calling the event time $`\tau(x)`$, this gives the dimensionless observation
```math
 A(x)=\frac{\tau(x/2)-\tau(x)}x
     =P(x)-\tfrac12 P(x/2),\qquad P(x)=\frac{\Delta(x)}x .
```
At the first event one can optionally also take $`V(x)=-x^2 E_{YY}`$. Then $`H(\Delta(x))=P(x)^2V(x)`$.

These observations replace $F,H$ with **exactly the same sufficient orders** in section 1, now in powers of $x$. To see this, the change of variable and its inverse have the expansions of section 3 by the same reversion argument there. In particular $P(x)=F(xP(x))$, with $`P(0)=1/c_*`$. The multiplier taking the coefficient of $P$ at exponent $`\nu`$ to that of $A$ is
```math
 1-2^{-1-\nu}.
```
Its modulus is at least $1/2$ for $`\Re\nu\ge0`$. Thus $A$ gives $P$ order for order, including the constant. Inverting $`\Delta=xP(x)`$ gives back $F$ and, if measured, $H$ to the same order. In particular the leading oscillation remains visible, since a nonzero term of $F$ at order $1/2$ contributes its coefficient times $`P(0)^\nu`$ to $P$ at that exponent before applying the multiplier.

Consequently section 6 applies verbatim to the **interval measurements** $`A(x\exp(-d))`$ with base threshold $x$ in place of $`\Delta`$. Indeed the harmonic lists are preserved by reversion, and the same order bounds hold for the first difference. This version uses at most $2m$ threshold crossings for $m$ intervals. It needs no tidal derivatives. The pair-dependent bounds and need for precise measurements at increasingly high trace levels remain. The [checker](check_subleading.py) verifies the formal time change and its inverse in both branches.

## 8. Exact recovery can be unstable even for two modes

Use the reference $j(s)=256s^3$ and perturb it to
```math
 j_q(s)=256s^3+(2s)^q
```
for allowed weights $`q\to\infty`$. All occupied slopes are negative. Both falls stay at $`s<1/4`$ by the [barrier](barrier.md#2-a-sufficient-condition-in-one-direction). Even on $`0\le s\le3/8`$ the added profile and all its derivatives of any fixed order go uniformly to zero, since each derivative costs at most a polynomial in $q$ against a factor $(3/4)^q$. This holds also for the corresponding angular wave and its derivatives. Yet at $s=1$ the supremum over angle of the wave difference is $`2^q/k_q\to\infty`$.

Even if given the lifetime and the **whole** records of $F,H$ indexed by the fraction of elapsed lifetime, the inverse to the wave at $s=1$ is discontinuous in the uniform norm. Here are details that address the singular tail. The limiting orbits converge by the simple root of $`J_1-c(1-J)=0`$ in $`\log s`$ with $`c=\sqrt{3/2-J}`$, since its derivative is $K+1/2>0$ at the reference orbit. Uniqueness for the negative slopes identifies each root with the orbit reached. On any fixed finite section of the reference fall the trajectories and tidal readings converge by continuous dependence in the smooth geodesic equations. In particular they enter the same small attracting neighborhood at a common late $u$.

In $`\xi`$ the positive-root equations for $`(\log s,W,e)`$ have a stable linearization there by section 3, with eigenvalues $`-c_*,-c_*/2\pm i c_*\omega`$. After recentering at each equilibrium the uniform quadratic remainder and uniformly decaying linear exponential give uniform exponential convergence by variation of constants, shrinking the neighborhood as in section 3. Thus the lifetimes converge by integrating $e$ with an integrable common bound. Also
```math
 \frac{\Delta}{e}=\int_0^\infty
 \exp\!\left(-\int_0^v c(\xi+w)\,dw\right)dv
```
approaches $`1/c_*`$ uniformly over the family on the tail, by squeezing $c$ between its own limiting value plus and minus the uniform tail error. The formulas in section 4 therefore give uniform approach of $F,H$ to their respective limits, which converge to the reference limits. For any fixed late section its elapsed fraction converges to the reference fraction strictly below one. Beyond a slightly larger fraction use the uniform tail estimate, and on the preceding compact fraction interval use ordinary continuous dependence. This proves uniform convergence of the normalized records. The instability concerns extrapolating beyond the visited region and allowing unbounded weights. It does not address a fixed finite band or the unscaled divergent readings in an absolute error norm.
