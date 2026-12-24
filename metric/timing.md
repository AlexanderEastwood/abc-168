# What an imperfect clock costs in free fall

Imagine that the detector measures curvature perfectly, but the timestamps are slightly wrong. Even a complete record can then give the wrong wave. The danger comes from a special family in which the two recorded components reduce to one monotone curve. This gives a worst-case obstruction. There is also a [criterion for a wave to reveal its own clock](selftime.md).

We allow bounded errors both in elapsed time and in clock rate. Below, a bound on clock rate buys a full factor of the power $j$ in the high-mode error. The comparison uses the nonlinear geodesic and the full set of unknown wave modes.

## 1. Experiment and answer

Use the [two-component free-fall experiment](flight.md#1-experiment-and-sharp-error-rate), with the same normalized launch, exact frame transport and coefficient disks $`|\theta_j|\le m_j^*=M\rho^{-j}`$ for $`\theta_j=(a_j,b_j)`$. Allow all powers $`j=2,16,98,\ldots`$, or just the first $`N\ge1`$ powers. Fix $`M,\rho>0`$. Write $`q_j=j+1`$ and $`k_j=\sqrt{q_j^2-1}`$. For a nominal time $`t\in[0,T]`$ observe
```math
 R_\theta(\phi(t))+\xi(t),\qquad |\xi(t)|\le\varepsilon .
```
Here $R$ is the pair of mixed Ricci components. The common clock $`\phi`$ is smooth, strictly increasing, maps into $[0,T]$, and satisfies
```math
 \phi(0)=0,\qquad |\phi(t)-t|\le\delta,\qquad
 |\phi'(t)-1|\le\eta .
```
Either bound alone is allowed by taking the other infinite. We may cap $`\delta`$ at $T$. Either $`\eta=0`$ or $`\delta=0`$ means exact timestamps. No clock-rate uncertainty is applied to the values of the curvature components themselves.

Put $`h(T)=\min_\theta s_\theta(T)`$ as in the exact-clock experiment. For all sufficiently short $T>0$ the deterministic minimax error for coefficient pair $j$ is
```math
 \boxed{\displaystyle
 \mathcal E_j\asymp \min\left(m_j^*,\
 \frac{\varepsilon+\min(T\delta,T^2\eta/j)}{q_j h(T)^j}\right).}
```
The constants and the smallness threshold depend only on $`M,\rho`$. With nonzero timing uncertainty the upper bounds hold simultaneously, using three nominal times per included power. With exact timestamps the [original schedule](flight.md) uses one time per included power. Exact recovery of infinitely many unknowns carries no finite-sample guarantee here. The lower bounds hold with the entire nominal history available.

**If both endpoints are calibrated**, also impose $`\phi(T)=T`$. Every rate for $`j\ge16`$ stays the same. At $j=2$ replace the timing term $`\min(T\delta,T^2\eta/2)`$ by its minimum with $T^{16}$, or by zero if only the first power is allowed. Use one extra sample at $T$.

In particular the first mode can serve as a timing reference that hides the second, even when the flight duration is known. These are worst-case errors over the coefficient disks. Saturation at the disk radius means a mode may be lost entirely.

## 2. Which wave attains the minimum span?

For small $T$ the minimizer of $s(T)$ is unique. It has
```math
 a_i=0,\qquad b_i=-m_i^*
```
for **all** allowed powers. We prove this because changing the reference span by a small fixed factor could change the high-power bound by an arbitrarily large factor.

Use the [geodesic equations](phase.md#2-the-geodesic-and-the-proper-time-powers) in proper time with $`\mu=1`$. Write $`P=(P_X,P_Y)`$. Put a star on the proposed minimizing solution. It has $`Y=P_Y=c=A_2=0`$ throughout and the frame rotation $B$ is the identity. For any comparison profile define
```math
 p_i=-k_i b_i,\quad d_i=k_i m_i^*-p_i\ge0,\qquad
 D(t)=\sum_i d_i\,s_*(t)^i,\qquad I(t)=\int_0^t D(z)\,dz .
```
The disks give $`a_i^2\le2m_i^*d_i/k_i`$. All fixed field derivatives are uniformly bounded near the launch by normal convergence. The trajectories exist there on a common time interval and $`s_*`$ is increasing.

Write $`z=(u,v,w,X,P_X,Y,P_Y)`$. Call the first five variables even and the last two odd, using reflection in $Y$. Evaluate the comparison vector field at $`z_*(t)`$. The difference from the starred vector field there has the following bounds.
* In the $`P_X`$ equation it is $b(t)D'(t)+O(D(t))$, where $`b=e^{2X_*}w_*^2/\dot s_*=1+O(t)`$ has bounded derivative.
* In the other even equations it is $O(D)$. In the odd equations it is $`O(\sqrt D)`$. The derivatives of the even equations with respect to odd variables at $`z_*`$ are $`O(\sqrt D)`$ for the comparison profile.

For the first assertion the change in $`A_1`$ is $`-e^{X_*}D`$, and the partial $u$ derivative gives the $D'$ term. The remaining assertions follow by substitution. In detail, $`c,A_2`$ and the $Y$ derivative of $`A_1`$ on the reference path are linear in the $`a_i`$. The same is true of $`(A_2)_u`$ and $`(A_1)_{uY}`$. For any fixed nonnegative integer $l$,
```math
 \sum_i q_i^l |a_i|s_*^{i-1}
 \le \sqrt D\left(\sum_i 2q_i^{2l}\frac{m_i^*}{k_i}s_*^{i-2}\right)^{1/2}
 \lesssim \sqrt D.
```
The first power is two. Products such as $`cA_2`$ and $c^2$ are therefore $O(D)$, while each term in the odd derivative of an even equation contains at least one such cosine factor.

Subtract $bD$ from the $`P_X`$ difference and call the resulting vector of differences $Z$. Uniform Lipschitz bounds and integration give
```math
 |Z(t)|\lesssim \int_0^t\sqrt{D(z)}\,dz .
```
Indeed the forcing after subtraction is $`O(D+\sqrt D)`$ and the original difference in the state is bounded by $`|Z|+O(D)`$. Use the integral Gronwall inequality. For the even components expand in the odd variables at the reference state, bounding changes of even variables by Lipschitz continuity. The even remainder is bounded by a constant times
```math
 \int_0^t (D+|Z_{\rm even}|+\sqrt D\,|Z_{\rm odd}|+|Z_{\rm odd}|^2)\,dz .
```
Since $`(\int_0^t\sqrt D)^2\le t I(t)`$, another application of the same inequality gives $`|Z_{\rm even}(t)|\lesssim I(t)`$. Consequently
```math
 P_X-P_{X*}=bD+O(I),\qquad X-X_*=(1+O(t))I(t).
```
The $v$ difference is $O(I)$, so $`\dot w=vw^2/2`$ gives $`w-w_*=O(t I)`$ and $`u-u_*=O(t^2 I)`$. Since $`u_*\sim t`$ and $s=e^X u$, we obtain
```math
 \log(s(t)/s_*(t))=(1+O(t))I(t).
```
This is positive for every other profile at every sufficiently small positive time. Indeed $D$ vanishes identically only if every $`p_i`$ is maximal, forcing every $`a_i=0`$. This proves the minimum claim with $`h=s_*(T)`$.

## 3. Why a clock error can hide a coefficient

Reduce the magnitude of just one starred sine coefficient by $`d\le m_i^*/2`$. Write $`P_i(t)`$ for the perturbed $X$ velocity, $`P_*(t)`$ for the original $X$ velocity. Both records are exactly $(P(t),0)$. All these velocities are strictly decreasing with $`-P'(t)\asymp t`$ uniformly, by the nonzero second-power coefficient and bounded higher derivatives. Section 2 gives
```math
 P_i(t)-P_*(t)\asymp k_i d\, s_*(t)^i,\qquad
 |P_i'(t)-P_*'(t)|\lesssim i k_i d\, s_*(t)^i/t .
```
For the derivative use the $bD'$ formula, the even difference bound and $`I\le tD`$. The ratio $`s_*(t)^i/t^2`$ increases on the short interval, since $`s_*(t)=t+t^3/24+O(t^4)`$ with the differentiated expansion as well.

If the terminal time is unknown, use the identity clock for $`P_i`$ and $`\phi=P_*^{-1}\circ P_i`$ for the starred wave. These give identical observations. Both curves have a quadratic zero at launch, so the inverse composition is smooth there by first taking the positive square roots of $-P$ on $`t\ge0`$. Set $`D_T=k_i d\,h^i`$. Then
```math
 \|\phi-\mathrm{id}\|_\infty\lesssim D_T/T,\qquad
 \|\phi'-1\|_\infty\lesssim iD_T/T^2 .
```
Indeed $`\phi(t)\asymp t`$, and the mean value theorem divides the velocity discrepancy by a quantity comparable to $t$. For the rate differentiate the matching equation, use the derivative bound above and the bounded second derivative of $`P_*`$. This proves the two estimates also for $i=2$. Choose $d$ a sufficiently small constant times the claimed rate with $`\varepsilon=0`$.

For calibrated endpoints and $`i\ge16`$, keep the same perturbed wave. For the second wave reduce just the starred power-two coefficient by $`d_2`$ chosen to give the same terminal velocity. Continuity and the displayed comparison guarantee such a choice with
```math
 k_2 d_2 h^2\asymp D_T,\qquad 0\le d_2\le m_2^*/2 .
```
For existence, the high-mode endpoint displacement is at most $O(T^{16})$ uniformly in $i$ by the disk envelope, while the available power-two displacement is of order $T^2$. The case of zero displacement is immediate. Match the two curves by inverse composition. The same estimates hold by adding their discrepancies from the starred wave. This time $`\phi(T)=T`$. This proves the high-mode lower bound. Taking $i=16$ in the construction also gives the calibrated power-two lower bound, because $`d_2`$ is of order $`D_T/h^2`$.

Finally, the [exact-clock noise lower bound](flight.md#4-why-no-estimator-can-improve-the-order) remains valid. Taking the larger of the noise and timing lower bounds loses at most a fixed factor compared with their sum capped at the disk radius.

## 4. A schedule that tolerates both sources of error

Set
```math
 e_i=\varepsilon+\min(T\delta,T^2\eta/i),\quad
 a=3/4,\quad d=3/5,\qquad
 t_{i,l}=T\exp(-(a+ld)/i),\quad l=0,1,2 .
```
When the timing term vanishes, use the [exact-clock theorem](flight.md) directly. Otherwise compare any two profiles and clocks consistent with the same samples. Put $`\Delta R=R_1-R_2`$ in **true** proper time. For any two of the three times at $i$, the change in $`\Delta R`$ between them is $`O(e_i)`$. Indeed $R'=O(T)$ and $R''=O(1)$ uniformly. The error $`R(\phi(t))-R(t)`$ is $`O(T\delta)`$ and has derivative $`O(T\eta)`$ since $`|\phi(t)-t|\le T\eta`$. The time interval has length $O(T/i)$. Use the better bound for each clock and add the reading errors.

Write $`H=s_1(T)`$ and
```math
 D_*=\max_i q_i H^i|\theta_{1i}-\theta_{2i}|/e_i .
```
The maximum exists since the envelope is exponential and $`e_i\ge e_2/i`$. Assume $`D_*>0`$ and a maximizing power $j$ was sampled. Write $`U(s,Y)=\sum s^i U_i(Y)`$ as in the [exact-clock comparison](flight.md#3-a-bound-that-survives-unknown-lower-and-higher-modes), and $`\Delta U`$ for the difference at a common argument. Let $y=(u,v,w,X,Y,B)$. We first justify the reduction of the data to a second difference of powers.

**Trajectory estimates.** The integrated estimates there with the unweighted maximum bounded by $`e_2D_*`$ give
```math
 \|y_1-y_2\|_\infty+\int_0^T|P_1-P_2|\,dt\lesssim H e_2D_*.
```
At times up to $`t_{j,0}`$ we also have $`|P_1-P_2|\lesssim j e_jD_*`$. In fact $`s_1/H\le \exp(-a/(2j))`$ there by $`\dot s_1=1+O(H)`$. The integrated difference of the leading forces involving $`\Delta U_s`$ costs at most
```math
 C D_* \sum_i e_i \exp(-a i/(2j))\lesssim j e_jD_* .
```
For $`i\lt j`$ use $`e_i/e_j\le j/i`$ and summability of $1/i$. For $`i\ge j`$ use $`e_i/e_j\le1`$ and the geometric gaps. The other integrated terms cost $`O(H e_2 D_*)`$ by the exact-clock estimates. The same sum bounds pointwise differences of $U,C$ at common arguments on this interval.

At the three sample times, differences between successive values of $`\Delta P=P_1-P_2`$ are $`O(e_j+H e_jD_*)`$. To see this use
```math
 \Delta P=B_1\Delta R+(B_1-B_2)R_2 .
```
We have the bound on differences of $`\Delta R`$ above, $`\Delta R=O(j e_jD_*)`$ locally, and $`(B_1-B_2)'=O(j e_jD_*)`$ from the rotation equation. Multiply the derivative bounds for the other factors by the interval length $O(H/j)$.

**Reduction to powers.** Integrate the two angular force equations over each of the two adjacent sample intervals separately. All lower terms and argument shifts in the second model cost $`O(H e_jD_*)`$, using the local bounds, smoothness of that model and the interval length. In the leading term use $`s=s_1(t)`$. Thus on each interval,
```math
 \left|\int_{s_-}^{s_+} b(s)\Delta U_s(s,Y_1(s))\,ds\right|
 \lesssim e_j+H e_jD_*,
 \qquad b=e^{2X_1}w_1^2/\dot s_1 .
```
Freeze $b$ at $H$ and $`Y_1`$ at $`Y_1(T)`$. The error in freezing $b$ costs at most $O(H/j)$ times the preceding integrated force sum. For the angular argument use $`|\partial_Y\Delta U_i|\le k_i q_i|\Delta\theta_i|`$. Integration in the variable $s/H$ spans a width $O(1/j)$ and stays below $`\exp(-a/(2j))`$. Thus the freezing error for $`Y_1`$ is bounded by
```math
 C D_* (H/j) \sum_i e_i (i^2/j)\exp(-a i/(4j))
 \ \lesssim\ H e_jD_* .
```
For the small powers this uses $`\sum_{i\lt j} i=O(j)`$ and for the large ones exponential decay.

Write $`\lambda=T\dot s_1(T)/H`$, which is in $[0.99,1.01]$ for small $T$. Uniformly for the three endpoints,
```math
 \log(s_1(t_{j,l})/H)=-\lambda (a+ld)/j+O(H/j^2).
```
This follows by integrating $`t\dot s_1(t)/s_1(t)`$ against $`d\log t`$, since that ratio has bounded derivative. Inserting the leading expressions for these logarithms changes the endpoint values of $`\Delta U`$ by at most
```math
 C D_*(H/j^2)\sum_i e_i i\exp(-a i/(4j))\lesssim H e_j D_*.
```
Here the small-power sum after division by $`e_j`$ is at most $j$ times the number of smaller powers, and the large-power sum is $O(j)$.

Subtract the two adjacent increments and divide by $b(H)$, bounded away from zero. The result is
```math
 \left|\sum_i H^i\Delta U_i(Y_1(T))\,\psi(\lambda i/j)\right|
 \lesssim e_j+H e_j D_*,
 \qquad \psi(x)=e^{-ax}(1-e^{-dx})^2 .
```

**Separation.** Divide by $`e_jD_*`$. The main term has norm at least
```math
 \frac{\sqrt8}{3}e^{-1.01a}(1-e^{-0.99d})^2>0.088 ,
```
by the singular values $`k_j,q_j`$ of the coefficient map. Put $`R_0=29/5`$, a lower bound on successive power ratios. The sum of all other norms is at most
```math
 (1.01d)^2\left(\frac{e^{-0.99a/R_0}}{R_0}+
 \frac1{R_0(R_0-1)}\right)
 +\frac{e^{-0.99aR_0}}{1-e^{-0.99aR_0(R_0-1)}}<0.083 .
```
For smaller powers use $`e_i/e_j\le j/i`$ and $`1-e^{-x}\le x`$. For the immediate predecessor retain the exponential factor, since $x e^{-0.99ax}$ increases through $`1/R_0`$. Sum the remaining smaller ratios geometrically. For larger powers use $`e_i/e_j\le1`$ and $`R_0^n\ge R_0+(n-1)R_0(R_0-1)`$. The strict gap absorbs $O(H)$, proving $`D_*\lesssim1`$.

Use a consistent fit, with the same fit for every coefficient. In an infinite class it suffices to include the initial segment through the last power with $`2M q_i(2T/\rho)^i>e_i`$. A maximizing power omitted by this rule gives $`D_*\le1`$ immediately. Since $`H\ge h(T)`$, this proves the asserted upper bounds, also using the disk radii.

For a known terminal time there is an additional estimate at power two. Truncating to the first power changes $R(T)$ by $O(T^{16})$ uniformly by integration of the omitted force and smooth dependence. For first-power profiles alone the map $`\theta_2\mapsto R(T)`$ has derivative $T^2$ times an invertible constant matrix plus $O(T^3)$ uniformly on the disk, by the leading jet and smooth dependence. Integrating this derivative on a straight segment bounds the inverse error by $`O((\varepsilon+T^{16})/T^2)`$, with no truncation term for a single allowed mode. Take the better of the two bounds.

Run `python3 -I -B metric/check_timing.py` for [checks](check_timing.py) and [results](timing_results.txt). The all-mode bounds are analytical.
