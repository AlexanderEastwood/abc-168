# Which boost best preserves information on a short fall?

Which of these spacetimes makes wave amplitudes easiest to recover? In the fixed square family below, minimizing the worst amplification of measurement errors **selects the middle recurrence**. Here a design means a model geometry together with a measurement protocol. The boost is a property of the geometry. There is no assumption that an observer can adjust it. The optimization specifies no exponents or triangle state count.

## 1. What is optimized

Use the [primitive Clifford square](early.md) at squared radius $p=1$ and fixed coupling $Kp=1/2$. Allow every boost length and direction. Use the central leaf, the positive nonuniform curl powers and zero harmonic profile. Use physical angular axes along and perpendicular to the known boost on the cover. Normalize the launch as in the [two-component experiment](flight.md), including $`ds/d\tau=1`$, and give all designs the same short proper-time budget $T$.

Rank the available powers by increasing order. Fix any $`n\ge2`$ and consider designs admitting at least $n$ powers. In each, allow independent cosine and sine amplitudes $`\theta_i`$ of Euclidean norm at most $M>0$ for ranks $`i=1,\ldots,n`$. These are the coefficients of the physical curl profile $C$ with powers of $s$ in the launch normalization, measured at a common unit of the transverse coordinate. Equivalently a mode in isolation has peak size $`|\theta_i|`$ at $s=1$. Take every higher amplitude to be zero. We compare the same number of unknown real parameters with the same amplitude bound. A different normalization of inputs would define a different experiment.

Measure $`R_a=2\mathrm{Ric}(V,F_a)`$, $a=1,2$, for velocity $V$ and the two parallel transported angular axes $`F_a`$. For each design define its inverse amplification
```math
 L=\sup_{\theta\ne\theta'}
 \frac{\max_{1\le i\le n}|\theta_i-\theta_i'|}
 {\sup_{0\le\tau\le T}|R_\theta(\tau)-R_{\theta'}(\tau)|}.
```
Use infinity if a pair cannot be distinguished. Only compare designs defined for every allowed input over the observation interval. Failure to supply a full record for these inputs cannot improve the guarantee.

**Theorem.** For every $M>0$ there is a $`T_0(M)>0`$ such that for all $`0\lt T\lt T_0(M)`$ and every $`n\ge2`$, the axial unit boost uniquely minimizes $L$ up to symmetries of the square. Even replacing the denominator in that design by the maximum over just [its $n$ scheduled readings](flight.md#1-experiment-and-sharp-error-rate) beats every competing boost with a continuous record. The ratio of its amplification to any competitor's tends to zero uniformly in $n$ and in the competing boost.

## 2. High angular frequency cannot compensate for late onset

Let $`q\lt Q`$ be the first and last allowed labels within the first $n$ powers of a competing design. Write $`a=|\eta|^2`$, and $N$ for the squared length of the primitive integer frequency direction. Let $m,m'$ be their positive spatial labels. The [two-power identity](early.md#2-optimizing-over-the-boost) gives
```math
 N\delta(2Qm+\delta)=(Q^2-q^2)/2,\qquad \delta=qm'-Qm\ge1 .
```
Hence $`Nm\lt Q/4`$, and $`a=(1+2Nm^2)/q^2\le Q^2`$. The physical frequency $k$ of the last mode obeys
```math
 k=\sqrt{aQ^2-1}\lt Q^2 .
```
Here $`\alpha=\sqrt a`$ also satisfies $`\alpha Q\le Q^2`$. This estimate matters because there is no prior upper bound on the boost or the frequencies.

At the zero wave the geodesic is the same for all designs on the cover. It has angular velocity zero and $X=Y=0$. Write $`u_0(\tau)`$ for its null coordinate and $`w_0=\dot u_0`$. The [cover equations](phase.md#2-the-geodesic-and-the-proper-time-powers) have the explicit background solution
```math
 z=\tan(\tau/\sqrt8),\qquad u_0=\sqrt8\, z,\qquad w_0=1+z^2,\qquad v_0=\sqrt2\,z/(1+z^2).
```
Indeed $`\dot z=(1+z^2)/\sqrt8`$ verifies both the null-coordinate equations and the unit-speed condition. In particular $`u_0=\tau+O(\tau^3)`$ and $`w_0=1+O(\tau^2)`$. Perturb only the last sine coefficient, with infinitesimal size one. Along the background the angular momentum $P+wA$ is conserved to linear order, since the profile enters the angular derivative of the Lagrangian quadratically there. The mixed Ricci record is $`B^\top P`$ with $B=I$ on the background. Thus the variation has norm
```math
 w_0(\tau) k\,u_0(\tau)^{Q-1}.
```
Indeed at general boost length $`\alpha=\sqrt a`$ the linear angular one-form on the cover is $`e^{\alpha X}s^{Q-1}(-f'(Y),\alpha Q f(Y))`$ for $`f=\sin(kY)`$, and $`s=e^{\alpha X}u`$. It vanishes initially. Smooth dependence of the flow on this coefficient for each fixed design justifies the directional derivative of the full record in the supremum norm. Taking arbitrarily small perturbations inside the amplitude disk therefore gives
```math
 L_{\rm other}\ \ge\ \frac1{2Q^2(2T)^{Q-1}}
```
for all small $T$, using $`w_0\le2`$, $`0\le u_0\le2T`$. No uniform control of the nonlinear remainder across boosts is needed.

## 3. Uniform comparison

For the unit axial design let $`b=b_n`$ be the $n$-th positive label $`3,17,99,577,\ldots`$. The [sample comparison bound](flight.md#3-a-bound-that-survives-unknown-lower-and-higher-modes) with $`\rho=1`$ gives
```math
 L_{\rm axial,sampled}\le \frac{C_M}{b T^{b-1}} .
```
Indeed $`H=s_\theta(T)=T+T^3/24+O(T^4)\ge T`$ uniformly in the input and cutoff, and $iT^{i-1}$ is decreasing for integer $`i\ge1`$ when $`T<1/2`$.

The [ordering theorem](order.md#2-the-simultaneous-minimum) gives $`Q\ge (18/17)b`$ for every competitor. A rescaling multiplies $b$ by at least two. Outside that family the competing label is at least $`2\cdot9^{n-1}`$, starting at 18 for $n=2$ and growing faster than $`b_n`$. Thus $`Q-b\ge Q/18`$ and
```math
 \frac{L_{\rm axial,sampled}}{L_{\rm other}}
 \le 2 C_M Q^2\,2^{Q-1}T^{Q-b}
 \le C_M Q^2(2T^{1/18})^Q .
```
For $`2T^{1/18}\le1/2`$ the last bound decreases in integer $`Q\ge18`$, hence is at most $`18^2\,2^{18} C_M T`$. This proves uniform strict optimality for sufficiently short falls. The bound is conservative. This last sufficient restriction alone requires $`T\le4^{-18}`$ in the chosen units. The proof does not locate the largest useful duration.

For a bounded measurement error $`\varepsilon`$, any consistent fit has error at most $`2L\varepsilon`$. Conversely a pair with nearly extremal ratio gives a common midpoint record at half its record separation. This criterion assesses the worst amplification across all error scales. At a fixed nonzero noise floor several designs may simply lose the last mode altogether.

## 4. An exact comparison at every noise level

Let $`E(\varepsilon)`$ be the smallest deterministic worst-case error in the maximum coefficient-pair norm, allowing noise of Euclidean norm at most $`\varepsilon`$ at each time. Returning zero without looking always gives error at most $M$.

**For all sufficiently short falls the scheduled unit axial design matches or beats every other boost with continuous data simultaneously for all $`\varepsilon\ge0`$.** For each positive $`\varepsilon`$ the comparison with every other boost, even with a continuous record, is strict unless the scheduled design itself has error $M$. In that case all designs have error $M$. This holds for all $`n\ge2`$ with a common short-time threshold depending on $M$. We compare within the class in section 1. We make no assertion that the particular schedule is best among all schedules for the same boost.

An infinitesimal calculation alone would leave open whether large amplitudes can defeat the comparison. We bound actual nonlinear solutions. In any competing design set only the last sine amplitude to $`\pm d`$ with $`0\lt d\le M`$. Reflection symmetry leaves the trajectory in $Y=0$. Here $c=0$, $`P_Y=0`$, and
```math
 A_X=\mp d k\, e^{\alpha Q X}u^{Q-1},\qquad A_Y=0,\qquad
 \dot P_X=-w^2\partial_u A_X-\dot w A_X .
```
The [equations on the cover](phase.md#2-the-geodesic-and-the-proper-time-powers) are unchanged in the rotated axes. A reflection on the cover suffices, even if it is not a symmetry of the global lattice. We claim
```math
 \sup_{0\le\tau\le T}|R(\tau)|=\sup |P_X(\tau)|
 \le 8d Q^2(2T)^{Q-1}.
```

To prove this, assume temporarily $`1/2\le w\le2`$, $`|v|\le2T`$, $`|P_X|\le1/4`$ and $`|\alpha QX|\le1`$. These hold strictly at launch. Let $`T\le1/10`$. Then $`u\le2T`$, $`|\dot w|\le4T`$ and
```math
 |A_X|\le e d Q^2(2T)^{Q-1},\qquad
 |P_X|\le (2+4T^2)e d Q^2(2T)^{Q-1}.
```
The second bound follows by integrating the force, using $`du=w\,d\tau`$ on the first term. In particular $`|\alpha QX|\le8dT Q^4(2T)^{Q-1}`$. Choose $T$ small enough that $`8M\cdot18^4(2T)^{17}<1/4`$. This condition works for all $`Q\ge18`$ since $Q^4(2T)^{Q-1}$ decreases there. The bounds on $`P_X`$ and $`\alpha QX`$ are now strict, and $`|A_X|<1/4`$. The speed equation gives
```math
 |\dot v|\le 1+1/16+8T^2+1/4<2,\qquad
 |w-1|\le4T^2 .
```
Thus every temporary bound stays strict, proving the claim by continuation. The mixed Ricci identity holds for these waves as in the [moving-frame calculation](flight.md#2-what-the-moving-frame-measures).

Choose $`d=\min(M,\varepsilon/[8Q^2(2T)^{Q-1}])`$ for positive noise. A zero record is allowed for **both signs**, so even an adaptive observer cannot guarantee error below $d$. Conversely, fitting any compatible input in the axial design gives an upper bound by section 3. We obtain
```math
 \begin{aligned}
 E_{\rm other,continuous}(\varepsilon)
 &\ge \min\left(M,\frac{\varepsilon}{8Q^2(2T)^{Q-1}}\right),\\
 E_{\rm axial,sampled}(\varepsilon)
 &\le \min\left(M,\frac{2C_M\varepsilon}{b T^{b-1}}\right).
 \end{aligned}
```
For small enough $T$, the second linear slope is strictly smaller than the first, uniformly since the ratio is at most $`8 C_M Q^2(2T^{1/18})^Q`$ by section 3. Below saturation this proves strict improvement. If the competitor's lower bound already equals $M$, only an axial design with the same error can tie. At zero error the scheduled design gives exact recovery.

**When does even the winning experiment lose the last mode?** The infimum of noise levels giving error exactly $M$ in the axial experiment is of order
```math
 M b\,h(T)^{b-1}
```
uniformly in $n$. Use $h(T)$ from the [precision theorem](flight.md#1-experiment-and-sharp-error-rate) on the first $n$ modes with $`\rho=1`$. The lower bound follows from the same fit with $h(T)$ in place of $T$, as $`H\ge h(T)`$. For the upper bound start with a profile minimizing the span. Replace only its last coefficient pair by each endpoint of a diameter of that disk. Each change has size at most $2M$. By the [single-coefficient comparison](flight.md#4-why-no-estimator-can-improve-the-order) both histories are within $`O(M b\,h(T)^{b-1})`$ of the original one, which can therefore serve as a common noisy record. The comparison integrates an absolute difference and works up to the full diameter. The two possible inputs are $2M$ apart.

The [array comparison](fleet.md) considers observers who can measure the full curvature and vary their launch velocities.

Changing the [allowed couplings](coupling.md) or the [number of sheets of the torus](degree.md) can change the winner. The comparison uses a [sharp short-time error constant](condition.md) when powers tie.

## 5. Limits

* For one mode, $a=3/4$ admits power one, earlier than power two in the axial unit model. For either fixed single-mode design the response at $T$ is $`-T^j(-k b_1,\alpha q a_1)+O(T^{j+1})`$, with $`(a_1,b_1)`$ the mode coefficients. The remainder is also $O(T^{j+1})$ in the first coefficient derivatives, by smooth dependence on the closed disk and the leading force. Thus the inverse amplification is of order $T^{-j}$, using the leading invertible linear map for the upper bound and the zero-wave derivative for the lower. The order-one design wins this comparison.
* With $Kp=1/3$ a different recurrence can give earlier powers. The coupling, torus, launch, error norm, frame and gravity equations are inputs. No argument here equates a design objective with a dynamical law.
* This selects a wave recurrence in a specified inference problem. It provides no physical operation on the triangle labels and selects no modulus.

Run `python3 -I -B metric/check_select.py` for [checks](check_select.py) and [results](select_results.txt).
