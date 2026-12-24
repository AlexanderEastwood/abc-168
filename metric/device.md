# What a moving reference buys the detector

A ring of identical observers passes its individual readings to a common instrument. Imagine a ripple already traveling around a second ring inside that instrument. The instrument compares the readings with its own ripple. Rotate **both** rings by one station and the answer stays the same.

For the [seven-station tidal experiment](ring.md), the comparison can change a seventh-root error law into a linear one. The crucial resource for smooth readout is a prepared reference. Free motion of an initially symmetric instrument alone cannot do it under the assumptions below. A second way around the limit uses a continuous readout with a sharp corner at zero.

This is a classical model with cyclic symmetry. The instrument processes stored records, so it needs no instantaneous communication over the falling array. We allow reciprocal interaction inside the instrument. We neglect any gravitational effect of measuring the wave. The analysis supplies neither gauge dynamics nor a quantum theory of measurement.

## 1. What is being compared?

Use the same first $n$ [modes and disks](mean_noise.md#1-experiment-and-result), $L=3,5,7$ stations, exact launch and clock conventions, and a sufficiently short duration $`0\lt T\le1`$. The task is to recover the wave up to one common station shift. Let $a$ be the largest weight $`q_i`$ among the charged modes and $b$ the largest among the neutral modes, omitting the $b$ term if none. These names refer to transformation under station shifts. Let $`\chi=\exp(4\pi i/L)`$.

* The instrument can use individual readings before combining them. A reference of strength $`0\le\rho\le1`$ has unknown initial phase $`\xi=\rho\chi^{r_0}`$ for an integer $`r_0`$. Shifting the station origin multiplies $`\xi`$ by $`\chi`$. The recorded output must be unchanged by a simultaneous shift.
* Allow finite real vector outputs, with Euclidean error at most $`\varepsilon`$ **after** combination. Fix bounds independent of duration and strength on the derivatives through order $L$ of the readout as a function of the raw readings and complex reference. Require the bounds near zero readings on a common neighborhood, including the disk of reference values. The rule may know $`T,\rho`$ and must obey joint symmetry also at zero reference. This excludes amplifying tiny inputs by arbitrarily large gains.
* Allow a general estimator after that error. The loss is the maximum coefficient error after the best common shift, in the worst case over inputs, reference origins and allowed errors. Constants can depend on the derivative bounds, $n,L,M$ and the chosen instrument.

Every such smooth instrument has a lower bound of the following order, and one fixed design attains it up to constants.
```math
 \boxed{\displaystyle
 \min\left(M,\max\left\{
 \frac{\varepsilon}{T^{b-2}},
 \frac{1}{T^{a-2}}\min\left(\varepsilon^{1/L},\frac{\varepsilon}{\rho}\right)
 \right\}\right)}
```
At $`\rho=0`$ use the root term. Thus the two regimes meet at $`\rho=\varepsilon^{1-1/L}`$ on the scale of powers.

For the first two modes at seven, compare the error scales before saturation.

| What reaches the noisy readout | Worst-case scale |
|---|---|
| [Just the mean](mean_noise.md) | $`\varepsilon^{1/7}/T^{117/7}`$ |
| Smooth joint processing, no reference | $`\varepsilon^{1/7}/T^{15}`$ |
| Smooth joint processing, unit reference | $`\varepsilon/T^{15}`$ |
| Lipschitz processing with a corner, no reference | $`\varepsilon/T^{15}`$ |

The mean throws away access to the differences between stations. Changing the processing and changing the reference are separate interventions. There is no assertion of equal costs or equal numbers of output channels.

## 2. Why these powers cannot be beaten smoothly

Scale the coefficients to $`s_i=T^{q_i-2}z_i`$. The entire raw array at fractions of $T$ is uniformly analytic near $s=0$ with bounded derivatives there. Indeed by [time rescaling](ring.md#2-the-grading-of-the-nonlinear-signal) it equals
```math
 T^{-2}F(T^2,T^2s),
```
with $`F(\mu,w)`$ the rescaled array at fixed fractions, analytic near zero uniformly on the unit interval and zero at $w=0$. The division cancels by expansion. This uses the same finite-mode [analytic dependence](mean_noise.md#2-an-explicit-sufficient-number-of-samples) as for the mean, before averaging. Thus even a smooth processor acting on continuous histories with uniform derivative bounds in the supremum norm has the needed bounds after composition.

Use only the last charged coefficient, conjugated if needed so its scaled value transforms by $`\chi`$. At zero reference, its output Taylor polynomial through degree $L-1$ depends only on its modulus. Indeed averaging each monomial over the group kills it unless the two exponents differ by a multiple of $L$. Compare phases zero and $`\pi/L`$ at scaled radius $r$. The output difference is at most $C r^L$. Changing the common reference from zero to strength $`\rho`$ adds at most $`C\rho r`$ by integrating a bounded mixed derivative. Their physical orbit distance is $`2\sin(\pi/(2L))r/T^{a-2}`$. Choose $r$ a small constant times
```math
 \min(MT^{a-2},\varepsilon^{1/L},\varepsilon/\rho).
```
The midpoint output fits both inputs within the noise budget. For the last neutral coefficient use opposite signs at scaled radius a small constant times $`\min(MT^{b-2},\varepsilon)`$. A first derivative bound suffices there. The triangle inequality in orbit distance proves both lower bounds.

## 3. A reciprocal instrument

Use $n$ distinct positive fractions of $T$ ending at $T$. Write $`y_{rj}`$ for one of the two real components at station $r$ and time $`t_j`$. Use the station mean and the complex Fourier coefficient
```math
 U_j=L^{-1}\sum_r y_{rj},\qquad X_j=L^{-1}\sum_r \chi^{-r}y_{rj}.
```
Stack both components and all times into vectors $U,X$. Under $`y_r\mapsto y_{r+1}`$, $U$ stays fixed and $`X\mapsto\chi X`$.

In a replay of the records let one ring of canonical coordinates $`Q_r,p_r`$ evolve with Hamiltonian
```math
 \tfrac12\sum_r[p_r^2+\Omega^2 Q_r^2+\kappa(Q_{r+1}-Q_r)^2],
 \qquad \Omega>0,\quad\kappa\ge0.
```
Set $`Q_r=0`$, $`p_r=2\mathrm{Re}(\xi\chi^r)`$ at the start. The $`\chi`$ coefficient $c$ of $`p+i\nu Q`$ starts at $`\xi`$ and satisfies $`\dot c=i\nu c`$, where $`\nu^2=\Omega^2+4\kappa\sin^2(2\pi/L)`$. At each $`t_j`$ use the **first** component held in memory positions $`y_{rj}`$ with conjugate momenta $`\pi_{rj}`$. Apply the unit pulse generated by $`-\sum_r Q_r y_{rj}`$. The momenta change by $`p_r\mapsto p_r+y_{rj}`$ and $`\pi_{rj}\mapsto\pi_{rj}+Q_r`$, leaving the two positions unchanged. This canonical interaction is shift invariant. Write $`X_{j,1}`$ for the driven component. Then
```math
 c_f=e^{i\nu T}\xi+\sum_j e^{i\nu(T-t_j)}X_{j,1}.
```
Output the real and imaginary parts as appropriate of
```math
 U,\qquad P=XX^*,\qquad H=X^{\otimes L},\qquad \bar c_f X.
```
All are jointly invariant and smooth with the required bounds. Subtracting the driven terms using the corresponding columns of $P$ and undoing a known phase gives $`\bar\xi X`$ with error $`O(\varepsilon)`$. The interaction changes the reference. Its effect on this statistic can be removed using the recorded correlations.

## 4. Why the outputs suffice

At $T=0$ the extended scaled raw map is exactly linear in $s$. At each station the [leading two components](tidal.md#2-exact-electric-tensor-and-linear-response) of mode $i$ are an invertible real map of its rotated coefficient times the fraction raised to $`q_i-2`$. The $n$ distinct powers at $n$ positive fractions separate them by [Rolle's theorem](tidal.md#5-error-bounds-and-minimum-sample-counts). Only the zero and $`\pm2`$ station frequencies occur in this limit, so $U,X$ retain it all by real Fourier inversion.

Choose a fixed linear left inverse of this limiting map into $(U,X)$, averaging the inverse over the cyclic group to make it equivariant. Apply it to the exact pair. The resulting analytic map of $s$ is the identity at $T=0$. The inverse function theorem with parameter $T$ therefore recovers $s$ from $(U,X)$ by an equivariant analytic function on a common small ball with bounded derivatives. Shrinking $T$ places all allowed inputs there because $`q_i\ge3`$.

For two consistent fits, the three discrepancies in $U,P,H$ are $`O(\varepsilon)`$. Each neutral component of the inverse is an analytic function of these invariants near zero. To see this, expand in $`U,X,\bar X`$ and average over the group. Pair opposite factors into entries of $P$ and group leftover factors in blocks of $L$ into entries of $H$ or its conjugate. Absolute convergence holds on a smaller polydisk, as in the [mean proof](mean_noise.md#2-an-explicit-sufficient-number-of-samples). Thus neutral scaled errors are $`O(\varepsilon)`$.

The [tensor bound](mean_noise.md#4-passing-back-to-amplitudes) gives an $`O(\varepsilon^{1/L})`$ discrepancy in $X$ after one shift. Alternatively, align the two initial reference phases by a shift. Then $`\bar\xi X`$ gives $`O(\varepsilon/\rho)`$ for $`\rho>0`$. Choose the better alignment and apply the Lipschitz inverse. Neutral coordinates are independent of this choice. Undo the scaling and allow the estimate zero to obtain the asserted upper bound.

## 5. What if smoothness is dropped?

For $`X\ne0`$ set $`\Phi(X)=X^{\otimes L}/\|X\|^{L-1}`$ and set $`\Phi(0)=0`$. With Hilbert tensor norm and cyclic orbit distance $d$,
```math
 d(X,Y)\le\|\Phi(X)-\Phi(Y)\|\le Ld(X,Y).
```
Indeed align the unit vectors so their inner product is $`c e^{i\delta}`$ with $`0\le c\le1`$ and $`|\delta|\le\pi/L`$. The squared distances have the same radial term $`(\|X\|-\|Y\|)^2`$. The rest is $`2\|X\|\|Y\|`$ times $`1-c\cos\delta`$ or $`1-c^L\cos(L\delta)`$ respectively. The latter is at least the former since $`\cos\delta\ge0`$ and $`\cos(L\delta)\le\cos\delta`$. For the upper bound use $`1-c^L\le L(1-c)`$ and $`1-\cos(L\delta)\le L^2(1-\cos\delta)`$. Cases with zero vectors follow directly.

Now $`U,\Phi(X)`$ give error of order $`\min(M,\varepsilon/T^{q_n-2})`$ without a reference. The lower bound follows by comparing the last mode alone to zero for any uniformly Lipschitz rule. This same order holds for bounded errors on the **raw samples** with exact subsequent processing, by Lipschitz continuity and the same raw comparison. If errors occur only before an exact invariant readout, even $U,P,H$ suffice by fitting the orbit of the noisy samples.

The normalized tensor is Lipschitz but fails to be differentiable at the origin. The general obstruction to differentiable invariants preserving distances near a fixed point is known. See [Cahill, Iverson and Mixon, Theorem 21](https://arxiv.org/abs/2305.17241). Here the higher smoothness assumption, duration, noise location and reference strength specify a quantitative experiment.

Run `python3 -I -B metric/check_device.py` for [checks](check_device.py) and [results](device_results.txt). The checks illustrate the finite algebra, while the uniform estimates use the proof above.
