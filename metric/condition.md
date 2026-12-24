# A sharp short-time precision constant

Two candidate detectors can expose their last unknown mode at the same power of time. Which can still read it more accurately? There is a precise penalty for confusion with earlier modes. It comes from approximating **one power by the other powers**. The result also gives a schedule using just one two-component sample per unknown mode.

## 1. Experiment and result

Use the [free-fall protocol](select.md#1-what-is-optimized) on the primitive square at $p=1$, now allowing a known coupling $S=Kp>0$ and a known boost of length $`\alpha>0`$. Keep the zero harmonic profile and a central leaf. Use the axes parallel and perpendicular to the boost on the cover. Measure $`R_a=2\mathrm{Ric}(V,F_a)`$ in the two initially angular gyroscope axes $`F_a`$ with unit velocity $V$. The initial proper-time derivative of $s$ is one.

Take any fixed finite list of allowed positive nonuniform powers $`j_1<\cdots\lt j_n`$, setting all others to zero. The profile is
```math
 C(s,Y)=\sum_i s^{j_i}(a_i\cos(k_iY)+b_i\sin(k_iY)),
 \qquad k_i^2=\alpha^2(j_i+1)^2-2S>0.
```
Each unknown coefficient pair $`\theta_i=(a_i,b_i)`$ lies in a closed disk of radius $M>0$. Use maximum Euclidean norm across pairs for estimation error. Allow arbitrary additive readout errors of Euclidean norm at most $`\varepsilon`$ at each proper time on $[0,T]$. Let $E$ be the smallest deterministic worst-case estimation error, taking an infimum if necessary. Let $L$ be the [inverse amplification](select.md#1-what-is-optimized) from the exact record.

Put $`b=j_n`$ and
```math
 D=\min_{c_1,\ldots,c_{n-1}}\max_{0\le t\le1}
 \left|t^b+\sum_{i\lt n}c_i t^{j_i}\right|.
```
For $n=1$ put $D=1$. The answer for this fixed design is
```math
 L=\frac{1+O(T)}{k_n D\,T^b},\qquad
 E=(1+O(T))\min\left(M,\frac{\varepsilon}{k_n D\,T^b}\right).
```
These formulas hold both for continuous observations and for a specific schedule of $n$ samples. The relative error bounds for positive noise are uniform in $`\varepsilon`$, including when the error saturates at $M$. At zero noise the recovery is exact for small $T$. Constants may depend on the fixed design, cutoff and amplitude bound. The [uniform estimates for the middle recurrence](flight.md) address a separate issue of letting the number of modes grow.

## 2. Finding the times

Let $`v(t)=(t^{j_1},\ldots,t^{j_n})`$ and take the convex hull $H$ of $`\pm v(t)`$ over $`0\le t\le1`$. A combination of $h$ distinct positive powers, unless identically zero, has at most $h-1$ distinct positive roots. Divide by the lowest power, differentiate and apply Rolle's theorem inductively. Thus evaluation at any $n$ distinct positive times gives an invertible matrix. In particular the maximum norm of the polynomial controls its coefficient norm. The displayed minimum is attained and positive, and $H$ contains a neighborhood of zero.

Any point of $H$ is a combination of at most $n+1$ of its generators with nonnegative weights summing to one. Indeed if there are more, an affine dependence allows moving the weights without changing their sum or the point until one positive weight vanishes. This also proves compactness by parametrizing those combinations.

The point $`D e_n`$ belongs to $H$, where $`e_n`$ is the last coordinate vector. For any vector $u$,
```math
 D u_n\le\max_t|v(t)\cdot u|.
```
For $`u_n>0`$ divide by it and use the definition of $D$. If $`D e_n`$ were outside, its difference from a nearest point in $H$ would give a vector violating the inequality, by minimizing squared distance along segments in $H$.

For a minimizing polynomial with last coefficient one the inequality is an equality. Hence every generator in a convex representation of $`D e_n`$ with positive weight lies on the same supporting hyperplane. The affine reduction now uses at most $n$ points. None can be at zero, and repeated times can be combined because only one sign at each time can give the positive maximum. Fewer than $n$ distinct times cannot annihilate the first $n-1$ powers, by the same root argument. We have exactly $n$ times $`t_l`$ with
```math
 \sum_l\lambda_l v(t_l)=e_n,\qquad \sum_l|\lambda_l|=1/D .
```
Sample at proper times $`Tt_l`$. The $`\lambda_l`$ form the last row of the inverse evaluation matrix.

## 3. Why the nonlinear motion preserves the constant

In the [curl metric](pell.md#1-the-mass-term-in-the-mode-equation) at general $K=S$, the angular one-form is $`A=(-c_Y,c_X)/(2S)`$ in cover coordinates. The [Ricci formula](null.md#2-the-affine-coordinate) becomes $-S(g-dX^2-dY^2)$, so the [transported frame formula](flight.md#2-what-the-moving-frame-measures) gives $`R=2S B^\top P`$ with $`P=(\dot X,\dot Y)`$ and $B$ orthogonal. Indeed the null direction $`\partial_v`$ is recurrent with rate $`S v\dot u`$, keeping $`F_a`$ orthogonal to it. Define
```math
 U_i(a_i,b_i)=(k_i b_i,-\alpha(j_i+1)a_i).
```
The partial derivative of the record with respect to pair $i$, evaluated at **any** coefficient vector in the disks, is
```math
 \partial_{\theta_i}R(\tau)=\tau^{j_i}U_i+O(\tau^{j_i+1}).
```
To check the leading term, write $`w=\dot u`$. The [angular geodesic equation](phase.md#2-the-geodesic-and-the-proper-time-powers) contains $`-w^2 A_u`$ and terms involving $A,c$ and the velocities without $u$ derivatives of the profile. Here $`\dot w=S v w^2`$. At launch $w=1$, $`u=\tau+O(\tau^2)`$, $`X,Y=O(\tau)`$ and $`B=I+O(\tau)`$. Differentiating the force in pair $i$ at fixed trajectory gives $`j_i\tau^{j_i-1} U_i/(2S)`$ from $`-w^2 A_u`$, with all other direct terms $`O(\tau^{j_i})`$. The other first-order equations for the trajectory and angular frame have direct terms of order at least $`j_i`$. Integrating the linear variation system with bounded coefficients therefore gives the stated derivative. All estimates hold uniformly on the input disks by smoothness on a common short interval. In particular the factor $2S$ cancels the one in $A$.

Write $`y_i=T^{j_i}\theta_i`$. On the product of these rescaled disks the complete record at $`\tau=Tt`$ has the form
```math
 R(Tt)=\sum_i t^{j_i}U_i y_i+G_t(y),\qquad
 \|G(y)-G(y')\|_\infty\le C T\|y-y'\|_\infty.
```
This follows from the derivative bound and convexity. Each $`U_i`$ has smaller singular value $`k_i`$.

## 4. Upper and lower bounds

At the selected times write the sampled linear part as $`\mathcal A`$. The last block row of its inverse has norm $`1/(k_nD)`$ by section 2. Given noisy samples $Z$, solve
```math
 \widehat y=\Pi\mathcal A^{-1}(Z-G(\widehat y))
```
where $`\Pi`$ projects each pair separately to its rescaled disk. These Euclidean projections do not increase distances. For small $T$ the right side is a contraction and iteration converges to a unique fixed point. Comparing with the noiseless equation gives $`\|\widehat y-y\|_\infty=O(\varepsilon)`$, and in the last pair the bound improves to
```math
 |\widehat y_n-y_n|\le (1+O(T))\varepsilon/(k_nD).
```
Restoring the original coordinates costs $T^{-b}$ in that pair. Every earlier pair costs at most $T^{1-b}$. Returning zero instead when advantageous caps the bound at $M$. Comparing any two noiseless inputs by this same estimate gives the upper bound for $L$.

For the converse let $`c_n=1`$ and choose $`c_i`$ from a minimizing polynomial. For any $`0\lt d\le M`$ take sine coefficients only, with
```math
 b_i=\pm d\,(k_n/k_i)c_i T^{b-j_i}
```
using the same sign for all $i$. Earlier coefficients are admissible for small $T$ and the distance between the inputs is $2d$. The complete record separation is at most $`2d\,T^b(k_n D+C'T)`$ by the rescaled estimate. This proves the lower bound for $L$. Choosing
```math
 d=\min\left(M,\frac{\varepsilon}{T^b(k_nD+C'T)}\right)
```
makes the midpoint record compatible with both inputs. No deterministic procedure, even with adaptive access to the full record, can guarantee error below $d$. This proves the assertion.

The [coupling comparison](coupling.md) applies the formula to two models tied at the same last power. Run `python3 -I -B metric/check_coupling.py` for [checks](check_coupling.py) and [results](coupling_results.txt).
