# Infinitely many focusing events before a clock runs out

Imagine a falling observer releasing a tiny cloud of test particles in slightly different directions from a single event. Measure their separations to first order in the initial velocity differences. In the [finite fall](escape.md) one direction stretches violently. Does that prevent the cloud from focusing?

**An infinitesimal cloud started late enough focuses in one direction infinitely often in finite proper time.** Between these events its volume reaches arbitrarily large values. The times of successive events follow a geometric law. The result survives the profile perturbations and launch adjustments of [the stability theorem](stability.md).

A slightly mistuned clock still sees a finite number of such events in the region we control. This number grows in proportion to the number of bits of precision in the launch angle. We also find a relation between the focusing times, the growth of the tidal trace and the wave's curl.

## 1. Experiment and statements

Use the fixed finite-mode model, tuned timelike launch, clock $T$, limiting constants $`c_*,\lambda`$, exponent $`p=\lambda/c_*>1`$ and departure threshold of [the stability calculation](stability.md#1-experiment-and-estimates). The same global continuation and prescribed gravitational dynamics are assumed throughout. Write
```math
 \Delta=\tau_*-\tau,\qquad I=\lim_{\tau\uparrow\tau_*}\Delta^2\mathrm{Ric}(T,T)=\frac{1}{2c_*^2},
 \qquad Q_*=\lim_{\tau\uparrow\tau_*}s C(s,Y).
```
For the original common-node launch $`Q_*=0`$. The perturbed orbit can have $`Q_*\ne0`$.

At a fixed sufficiently late section $`\xi=\xi_0`$ start three Jacobi fields. Their initial separations are zero. Their covariant proper-time derivatives there form an orthonormal basis of the observer's rest space. They remain perpendicular to $T$, though they need not remain mutually perpendicular. Write $`\mathcal V`$ for their signed volume in an oriented parallel rest frame. A zero after emission is a point **conjugate** to the emission event. Indeed the determinant vanishes exactly when some nontrivial linear combination of these fields vanishes. Every Jacobi field vanishing at both ends arises this way, as its tangent component is affine in proper time. For background on conjugate points and Jacobi propagators see [Harte and Drivas](https://arxiv.org/abs/1202.0540). Our calculation concerns timelike geodesics in the present family.

**Tuned clock.** Define $`\omega>0`$ by
```math
 \boxed{\displaystyle \omega^2=p(p+1)+I(1+Q_*^2)-\tfrac14.}
```
Then
```math
 \mathcal V=\Delta^{1/2-p}
 \left[A\cos(\omega\log\Delta)+B\sin(\omega\log\Delta)+o(1)\right],
 \qquad A^2+B^2>0.
```
The error inside the brackets tends to zero also after differentiation with respect to $`\log\Delta`$. Consequently the late zeros are simple, so one independent direction focuses at each. In order of increasing proper time their remaining times satisfy
```math
 \lim_{n\to\infty}\frac{\Delta_{n+1}}{\Delta_n}=\exp(-\pi/\omega).
```
For example, in the first pure mode the next late focusing event leaves about **14.63%** of the time left at the previous one. The [rational bounds](focus_results.txt) for this asymptotic ratio give the following comparison.

| Pure weight | Fraction of remaining time retained, in the limit |
|---|---|
| 3 | between 0.14630 and 0.14631 |
| 17 | between 0.43507 and 0.43508 |
| 99 | between 0.70571 and 0.70572 |
| 577 | between 0.86530 and 0.86531 |

The signed volume changes sign at each such event. The absolute volume has lower limit zero and upper limit infinity.

**Clock missing the tuned angle by $`\delta`$.** Start a new cloud at the same late section along this clock. Count conjugate events until the [first local departure](stability.md#4-timing-a-miss). For sufficiently small fixed departure threshold,
```math
 N(\delta)=\frac{\omega}{\pi p}\log\frac1{|\delta|}+O(1),\qquad
 \max_{\rm section\ to\ exit}|\mathcal V|\asymp |\delta|^{-1+1/(2p)}.
```
In particular, $b$ bits of angular accuracy with $`|\delta|`$ comparable to $2^{-b}$ give $`b\,\omega\log(2)/(\pi p)+O(1)`$ events. We make no assertion about finite particle separations or the motion beyond departure.

## 2. The three tidal equations

Use $`\xi=\log u`$ as time with prime denoting differentiation. Write $`e=d\tau/d\xi=u/\dot u`$ as before, $e'=-ce$, and use $`\exp`$ for exponentials. Define
```math
 v_a=(W-1,P)^\top,\qquad
 M=(j,b)^\top=R\nabla Q,\qquad
 R=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad d=v_a+M.
```
Here $`x=\log s`$, $`Q=\sum_q\exp(qx)f_q(Y)`$ and derivatives in $`\nabla`$ are in $(x,Y)$. Thus $`Q_{xx}+Q_{YY}=Q`$. Write $`G=\mathrm{sym}(DM)`$ for the symmetric part of the Jacobian, with $DM$ acting on column vectors. Put
```math
 H=G_x+cG-\tfrac14\nabla^2(Q^2)
    +\tfrac14 Q^2\mathbf 1+\tfrac12dd^\top
    +\mathrm{sym}\big((\nabla Q)(Rv_a)^\top\big).
```
Here $`\mathbf 1`$ is the identity matrix. In the parallel two-axis frame from the [angular tidal formula](tidal.md#2-exact-electric-tensor-and-linear-response), the angular tidal block is $`e^{-2}U^\top H U`$, where $U$ is a rotation with $U'=-(Q/2)R U$. In this expression $e^{-2}$ means the inverse square of the rate $e$. Indeed the curl and angular one-form in the cover are $Q/u$ and $M/u$, and $`u\partial_u`$ at fixed cover angles acts on their numerators by $`\partial_x`$. The trace identity gives $`\mathrm{tr} H=|v_a|^2/2`$.

A third parallel unit axis is $`N=\partial_v/\dot u-T`$, by the [parallel transport equation](flight.md#2-what-the-moving-frame-measures). The only independent curvature component involving $`\partial_v`$ is $`R_{vuvu}=1/2`$. The other entries of the tidal matrix are accordingly
```math
 E_{\rm angular,N}=U^\top d/(2e),\qquad E_{NN}=1/2 .
```
In fact the angular parallel axes have $v$ components $`U^\top d/u`$ and zero $u$ components. Contracting $`R_{vuvu}`$ gives the displayed entries.

The geodesic deviation equation is $`\ddot y=-Ey`$ in a parallel rest frame, where $E$ is the whole tidal matrix. Rotate the angular components by $U$ into a pair $a$ and keep the third component $n$. This preserves signed volume. Since $e'/e=-c$, the equations become
```math
 \begin{aligned}
 0={}&a''+(c\mathbf 1+QR)a'
 +\left[H-\tfrac14 Q^2\mathbf 1+\tfrac12(Q'+cQ)R\right]a+e\,dn/2,\\
 0={}&n''+cn'+e^2 n/2+e\,d^\top a/2.
 \end{aligned}
```
In the first line $dn$ denotes multiplication of the vector $d$ by the scalar $n$.

## 3. Why the oscillation has this frequency

At the limiting orbit $e=W=P=0$ and $Q'=0$. In this section evaluate coefficients at that orbit and suppress stars except on $`c_*,Q_*`$. The last scalar equation has exponents $`0,-c_*`$. We first verify that the four angular exponents are exactly those of the reduced $(x,Y,W,P)$ variations at fixed $e=0$ in [the stability proof](stability.md#2-the-full-equations-near-the-orbit).

At fixed $e=0$ the reduced acceleration is
```math
 F=-c(v_a+M)-M_x-Q R(v_a+M/2).
```
The constraint gives $`\nabla c=(-\nabla j+Q\nabla Q/2)/(2c_*)=d/2`$ at the orbit. The last equality follows from $F=0$, $`v_a=(-1,0)^\top`$ and $`j_Y=b_x-Q`$. Differentiation at fixed velocity now gives
```math
 -D_{x,Y}F
 =c_* DM+(DM)_x+\tfrac12dd^\top
 +(Rv_a+RM/2)(\nabla Q)^\top+\tfrac12Q_* R DM
 =H-\tfrac14Q_*^2\mathbf 1+\tfrac12 c_*Q_*R.
```
For the second equality use $DM=G+QR/2$, $`RM=-\nabla Q`$ and $`RDM=-\nabla^2 Q`$. The skew term $`Q_xR/2`$ cancels the skew part of $`(Rv_a)(\nabla Q)^\top`$. The negative velocity derivative is $`c_*\mathbf 1+Q_*R`$ because $c$ has zero velocity derivatives at $W=P=0$. These are precisely the limiting angular coefficients.

For an exponent $r$ put $`z=r(r+c_*)`$. The angular characteristic polynomial is
```math
 \det\left(z\mathbf 1+H-\tfrac14 Q_*^2\mathbf 1+Q_*(r+c_*/2)R\right)
 =z^2+\frac{1+Q_*^2}{2}z+\text{constant}.
```
Indeed adding a skew matrix $hR$ to a real symmetric two-by-two matrix adds $h^2$ to its determinant, and $`\mathrm{tr}H=1/2`$. One root in $z$ is $`\lambda(\lambda+c_*)`$ by the expanding direction of the reduced dynamics. This fixes the other root. Thus the four angular exponents are
```math
 \lambda,\quad -\lambda-c_*,\quad
 -c_*/2+i\sigma,\quad -c_*/2-i\sigma,
 \qquad \sigma=c_*\omega.
```
The formula in section 1 follows using $`p=\lambda/c_*`$ and $`I=1/(2c_*^2)`$.

## 4. From exponents to actual zeros

Set $`t=\xi-\xi_0`$. The first-order system on $(a,n,a',n')$ has dimension six and matrix $`A_0+B(t)`$, where $`A_0`$ is the constant limiting matrix in section 3. The stability estimates give the following controls.

* Along the tuned trajectory $B(t)$ decays exponentially. Its integral norm can be made as small as desired by taking the starting section late.
* Along a departing clock, up to its exit time, $`\int\|B(t)\|\,dt`$ and $`\sup\|B(t)\|`$ can both be made uniformly small. Indeed the coefficients are smooth in the reduced variables, the stable coordinate is bounded by exponential decay plus the convolution of a decaying kernel with the squared expanding coordinate, and the latter coordinate grows to a small threshold at logarithmic rate at least $`\lambda/2`$. The limiting matrix is the same for both clocks because the fixed profile is the same.

We may set the three initial derivatives with respect to $t$ to the coordinate basis. This changes the signed volume only by a constant nonzero factor from the rotation and initial proper-time rate. This factor stays bounded above and away from zero as $`\delta\to0`$ for a fixed starting section. Take the exterior product of the three six-dimensional solutions. Its coordinates are their three-row minors, including the desired signed volume. By the product rule it solves a linear system whose constant part acts by applying $`A_0`$ to one factor at a time and summing, and whose error is $`O(\|B(t)\|)`$.

The six exponents are distinct, so wedges of three eigenvectors diagonalize this constant part. Their eigenvalues are sums of three exponents. The largest real part is $`\gamma=\lambda-c_*/2`$, attained only by taking $`\lambda,0`$ and one of the complex pair. Divide the wedge by $`\exp(\gamma t)`$. The constant generator now has the simple pair $`\pm i\sigma`$ and all other eigenvalues have strictly negative real part. Its forward exponential is uniformly bounded for profiles near the original, since the six eigenvectors can be chosen continuously there.

Variation of constants and the integral inequality for a linear system bound this normalized wedge by $`C\exp(C\int\|B\|)`$. Its difference from the normalized constant-coefficient solution is therefore $`O(\int\|B\|)`$ uniformly, with derivative difference $`O(\int\|B\|+\sup\|B\|)`$. On the infinite tuned trajectory the projections on the leading eigenvectors, after their respective phase factors are removed, have limits by integrability. The other projections tend to zero by convolution with a decaying exponential. The same estimates in the differential equation give the oscillatory expansion with a vanishing error and derivative.

To check that the leading terms survive projection to the volume, first freeze at the original common node. The two angular equations decouple there. For the stated coordinate derivative basis the normalized constant-coefficient volume is
```math
 \frac{\sin(\sigma t)}{\sigma}\,
 \frac{1-\exp(-(2\lambda+c_*)t)}{2\lambda+c_*}\,
 \frac{1-\exp(-c_*t)}{c_*}.
```
Its leading oscillatory amplitude is nonzero. For nearby profiles the corresponding constant-coefficient amplitude remains nonzero by continuity of the two leading spectral projections. The integral error can be taken smaller than half this amplitude. Hence the actual tuned leading amplitude is nonzero as well. Since $`\Delta`$ is asymptotic to a positive constant times $`\exp(-c_*t)`$ and $`d\log\Delta/dt\to-c_*`$, this yields exactly the expansion of section 1 including the derivative statement.

For the departing case the same normalized volume is uniformly close in value and first derivative to the leading sinusoid for the current fixed profile, after a fixed transient. To see the zero count choose equal small disjoint intervals about the sinusoid's zeros. On each the derivative has constant sign bounded away from zero in magnitude. Outside them the sinusoid itself is bounded away from zero. Sufficiently small errors preserve both properties. This gives one simple zero per full interval and none in the gaps. The initial transient contributes a bounded count. Near zero the position matrix is $`t\mathbf 1_3+O(t^2)`$ uniformly by the bounded system, and on a remaining fixed compact interval the unperturbed frozen zeros are all simple, so the same comparison applies by continuous dependence. For the tuned case the error tends to zero and the late zero displacements tend to zero, proving the geometric ratio.

By [the departure time estimate](stability.md#4-timing-a-miss),
```math
 t_{\rm exit}=\lambda^{-1}\log(1/|\delta|)+O(1).
```
The number of oscillatory zeros is $`\sigma t_{\rm exit}/\pi+O(1)`$. The normalized volume stays bounded and reaches a value bounded away from zero within the last full period before exit. Thus the maximum absolute volume is comparable to $`\exp(\gamma t_{\rm exit})`$, proving both claims.

## 5. A way to measure a phase perturbation

The observations in this experiment satisfy
```math
 Q_*^2=\frac{\omega^2+1/4-p(p+1)}{I}-1 .
```
Here $I$ comes from the tidal trace, $p$ from the departure law or volume envelope and $`\omega`$ from the ratio of remaining times. Only the squared scaled curl is recovered from this combination.

For a concrete change, start with a single negative-slope sine of weight $q$. Add a cosine of another allowed weight $r$, scaled so its contribution to $`Q(x_*,0)`$ at the old orbit is $`\epsilon`$. At the original orbit define $`D_l=l(l+c_*)-1+j/2`$. Linearizing the equation $`F_Y=0`$ for the second component of the acceleration gives
```math
 0=K\,\delta Y_*-D_r\epsilon,\qquad K=jD_q.
```
Indeed $`Q,b,b_x`$ change directly by $`\epsilon,r\epsilon,r^2\epsilon`$ and the old cross derivative in $x$ vanishes by reflection. Because $`Q_x=0`$ and $`Q_Y=-j`$ at the old orbit, the scaled curl along the displaced equilibrium is
```math
 Q_*^{\rm new}=(1-D_r/D_q)\epsilon+O(\epsilon^2).
```
The multiplier cannot vanish for $`r\ne q`$. Thus the squared-curl reading detects this sufficiently small nonzero perturbation on the retuned fall. This is a model calculation assuming the stated gravitational equations, ideal infinitesimal clouds and limiting measurements.

### Knowing the endpoint time is unnecessary

In this ideal limiting experiment the observer need only compare successive intervals. Let $`d_n=\tau_{n+1}-\tau_n`$ for the conjugate times, and let $`V_n`$ be the maximum of $`|\mathcal V|`$ on this interval. With $`r=\exp(-\pi/\omega)`$,
```math
 \frac{d_{n+1}}{d_n}\longrightarrow r,\qquad
 \frac{V_{n+1}}{V_n}\longrightarrow r^{1/2-p},\qquad
 \frac{d_n^2\mathrm{Ric}(T,T)(\tau_n)}{(1-r)^2}\longrightarrow I .
```
The first and last limits follow from $`d_n/\Delta_n\to 1-r`$. For the middle one, set $`\Delta=\Delta_n u`$ within the interval. After division by $`\Delta_n^{1/2-p}`$ the absolute volume converges uniformly there to a fixed positive multiple of $`u^{1/2-p}|\sin(\omega\log u)|`$, since the starting phase tends to a zero modulo $`\pi`$. The rescaled interval tends to $[r,1]$ and the limiting maximum is positive. This proves the ratio formula. Thus three limits of data recorded before the endpoint suffice to recover $`Q_*^2`$ without supplying $`\tau_*`$ in advance.

If a single negative-slope mode is promised, even the first ratio identifies its weight. At the pure nodal orbit, $`j_*=c_* /(q+c_*)=3/2-c_*^2`$ and
```math
 \omega^2=\frac{1-j_*}{j_*}
          +\frac12\left(c_*-\frac1{2c_*}\right)^2-\frac14 .
```
This follows by inserting $`K=q c_*+j_*^2/2-j_*`$ into the frequency formula. Since $`c_*>1`$ increases strictly with $q$ and $`j_*`$ decreases, both $`\omega`$ and $r$ increase strictly. This uses an infinite sequence of ideal events. Resolving them requires arbitrarily fine timing.

### Earlier emission times

On any one tuned clock, the infinite asymptotic volume and spacing laws also hold for all but at most finitely many choices of an earlier emission time between the launch and the late section. To see this, keep a sufficiently late section fixed. The complex leading coefficient of the normalized signed volume is a linear functional of the threefold exterior product there, by linearity of the exterior system and the convergent projection in section 4. For emissions at variable earlier times, this product at the section depends real analytically on the emission time. Indeed the metric is analytic along the compact portion of the geodesic, and a fundamental solution matrix in a parallel frame transports the fixed initial position and derivative columns by the inverse matrix at emission and the forward one at the section. The leading coefficient is nonzero at the late section. Its squared modulus is therefore a nonzero real analytic function on a neighborhood of the compact time interval, with only finitely many zeros there. The late-section argument applies unchanged at every nonexceptional emission. This does not by itself rule out an exceptional emission exactly at the initial launch.

### A separate gyroscope test, including the sign

In an oriented parallel angular frame use the [mixed Ricci vector](flight.md#2-what-the-moving-frame-measures)
```math
 \mathcal R=(2\mathrm{Ric}(T,F_a))_{a=1,2}
           = U^\top v_a/e .
```
The identity follows directly from the Ricci formula and the angular components of the frame. Let $`\theta`$ be its unwrapped angle in this frame. Near the limiting orbit $`v_a\to(-1,0)^\top`$, so the vector is nonzero and $`\arg v_a`$ has a bounded local branch. Since $U'=-(Q/2)R U$,
```math
 \theta'=Q/2+(\arg v_a)',\qquad
 \boxed{\displaystyle \lim_{\tau\uparrow\tau_*}\frac{2\dot\theta}{\|\mathcal R\|}=Q_* .}
```
Indeed $`(\arg v_a)'\to0`$ by convergence to the fixed point, and multiplication of the numerator and denominator by $e$ cancels the proper-time rate. A constant initial rotation of the frame does not affect this limit. Reversing the orientation reverses its sign.

The convergence in $`\xi`$ is exponential. Consequently
```math
 \theta=-\beta\log\Delta+\theta_0+o(1),\qquad
 \beta=Q_* /(2c_*).
```
For $`Q_*\ne0`$ the mixed tidal vector turns through infinitely many revolutions relative to the gyroscopes. When $`Q_*=0`$ the angle converges. In the departing experiment, the signed number of turns between the late section and exit equals
```math
 \frac{\theta_{\rm exit}-\theta_{\rm section}}{2\pi}
 =\frac{Q_*}{4\pi\lambda}\log\frac1{|\delta|}+O(1).
```
Here the integral of $`Q-Q_*`$ up to departure stays bounded by the same stable and expanding coordinate estimates as in section 4.

This gives a consistency check across instruments. The angular advance between consecutive late conjugate events tends to $`\pi\beta/\omega`$. The spacing frequency, volume exponent, trace and gyroscope drift must obey
```math
 \omega^2+\tfrac14=p(p+1)+I+2\beta^2.
```
This relation is conditional on the metric, launch and ideal measurements above. Agreement alone would not identify a unique theory of gravity.

## 6. Finite-angle accuracy of the consistency check

The formulas above use ideal limits. Here is an error bound when the launch is slightly off target. Use one fixed sufficiently late emission section as in section 4. Keep the same profile and other launch data. Along that clock write $`t_n`$ for the **section time** $`\xi-\xi_0`$ of a focusing event, and continue to use $`d_n`$ for the **proper time** between events. Define
```math
 \mathcal E(t)=(1+t)\exp(-c_*t/2)+|\delta|\exp(\lambda t).
```
Consider late events with $`\mathcal E(t_n)`$ sufficiently small that the next two events still precede local departure. Then each of
```math
 \frac{d_{n+1}}{d_n},\qquad
 \frac{V_{n+1}}{V_n},\qquad
 \frac{d_n^2\mathrm{Ric}(T,T)(\tau_n)}{(1-r)^2},\qquad
 \theta(\tau_{n+1})-\theta(\tau_n)
```
differs from its tuned limiting value by $`O(\mathcal E(t_n))`$. Here the angle is unwrapped and $`V_n`$ is the peak absolute infinitesimal volume in the indicated interval. Substituting the observed first ratio for $r$ in the third expression preserves the order, since the fixed $r$ is strictly below one. The constants are local to the profile and the chosen section.

**Proof.** The slowest stable real part of the reduced linearization is $`-c_*/2`$ by section 3. The stable eigenvalues are distinct. The tuned trajectory on the stable graph therefore decays at least as fast as $`\exp(-c_*t/2)`$. Indeed apply variation of constants in the stable coordinates, multiply by $`\exp(c_*t/2)`$ and use the integral inequality with the already integrable stable norm multiplying the rescaled unknown. The nonlinear term is quadratic. Hence the perturbation matrix in the tuned exterior system has this same decay. The spectral gap from the leading pair of the normalized exterior system to its remaining exponents is $`c_*/2`$. The convolution bound in section 4 thus gives a tuned remainder $`O((1+t)\exp(-c_*t/2))`$ in normalized volume and its first derivative. The factor $1+t$ allows for equal decay rates.

The proof of [the departure law](stability.md#4-timing-a-miss) bounds the difference of reduced trajectories by $`O(|\delta|\exp(\lambda t))`$. All the matrix entries are smooth in those variables and the conserved momentum. The integral of this difference up to $t$ has the same bound. By variation of constants with the bounded normalized propagator from section 4, the normalized exterior solutions and their first derivatives differ by that order, including the smooth dependence of the initial normalization. Thus the observed normalized volume has the tuned leading sinusoid with error $`O(\mathcal E(t))`$ in value and first derivative. All these bounds persist over the next two oscillations up to fixed factors, shrinking the error threshold to keep the clock inside the departure region.

Each late zero is within $`O(\mathcal E(t_n))`$ of a zero of that sinusoid by its nonzero slope. In particular two successive sections are separated by $`\pi/\sigma+O(\mathcal E(t_n))`$. Over bounded forward shifts $v$ from $`t_n`$ the proper-time rate is
```math
 e(t_n+v)=C\exp(-c_*(t_n+v))(1+O(\mathcal E(t_n)))
```
with the tuned constant $C>0$. This follows by integrating the logarithmic rate equation on the tuned trajectory and using the same integral difference bound for the mistuned one. Integrating over the interval gives $`d_n=C\exp(-c_*t_n)((1-r)/c_*+O(\mathcal E(t_n)))`$. The Ricci numerator $`|v_a|^2`$ is $`1+O(\mathcal E(t_n))`$ and $`\theta'=Q_*/2+O(\mathcal E(t_n))`$. Finally the absolute volume on one interval divided by $`\exp(\gamma t_n)`$ is within $`O(\mathcal E(t_n))`$ of a fixed positive multiple of $`\exp(\gamma v)|\sin(\sigma v)|`$ on that shifted interval. Moving its endpoints by the same order changes the maximum by at most that order. These estimates prove all four claims.

For example, as $`|\delta|\to0`$ choose a zero within one full period of
```math
 t=\frac{\log(1/|\delta|)}{\lambda+c_*/2}.
```
The departure law gives ample time for the next two events since $`t_{\rm exit}-t\to\infty`$. All four errors here are at most of order
```math
 (1+\log(1/|\delta|))\,|\delta|^{1/(2p+1)}.
```
Equivalently one may target event number $`\omega\log(1/|\delta|)/(\pi(p+1/2))`$ up to a bounded integer offset, by the zero count. This is an existence and scaling result with the exponents given. It is not an optimality claim or a bound on observation noise.

### Choosing the window from readings with timing error

Here is a version that does not require the clock to know $p$ in order to select events. Give the observer a target gap $h$ in the fixed time units. **Start with the first observed gap at most $h$ and keep the following gap as well.** This uses three consecutive focusing events.

Assume that the events are identified and correctly ordered, with absolute time errors at most $`\eta`$. Suppose the peak volumes on the two actual intervals and the tidal trace at the first event have relative errors at most $`\epsilon`$, and the unwrapped angular increment between the first two events has absolute error at most $`\epsilon`$. These are bounds on the supplied quantities. They do not model locating a zero or tracking a complete turn from a noisy stream. Assume
```math
 h\to0,\qquad \eta/h\to0,\qquad |\delta|/h^p\to0,\qquad\epsilon\to0.
```
Then the selected intervals occur before departure. All four dimensionless readings above, with the measured ratio substituted for $r$ in the trace statistic, have error
```math
 O\left(\sqrt h(1+|\log h|)+|\delta|h^{-p}+\eta/h+\epsilon\right).
```

Indeed for large fixed $t$ up through $`c_*^{-1}\log(1/h)+C_1`$ with any fixed $`C_1`$, the departure threshold has not been reached and the error terms stay small. On this range there is one zero near each successive zero of the leading sinusoid. The true gaps are comparable to $`\exp(-c_* t_n)`$ and consecutive gaps have a ratio bounded away from zero and one. Choose $`C_1`$ large enough to get a true gap below $h/2$ with a further event still in range. The finitely many initial gaps are bounded below uniformly by the simple-zero argument of section 4. As each measured gap has absolute error at most $`2\eta`$, the first selected true gap lies between a fixed positive multiple of $h$ and $`h+2\eta`$. Thus $`\exp(-c_*t_n)\asymp h`$. Substitution in the previous estimates and ordinary quotient bounds give the stated error.

In particular let $`\hat r`$ be the observed gap ratio, $`\hat v`$ the observed peak ratio, $`\hat I`$ the trace statistic and $`\hat a`$ the angular increment. Compute
```math
 \hat\omega=-\frac{\pi}{\log\hat r},\qquad
 \hat p=\frac12-\frac{\log\hat v}{\log\hat r},\qquad
 \hat\beta=\frac{\hat a\hat\omega}{\pi},\qquad
 \widehat Q=\frac{2\hat\beta}{\sqrt{2\hat I}} .
```
All four estimates have the same error bound, since the transformations are smooth at the limiting values. The consistency residual $`\hat\omega^2+1/4-\hat p(\hat p+1)-\hat I-2\hat\beta^2`$ must vanish at least this fast up to constants. For a known upper bound $`p\le P`$ and launch tolerance $`|\delta|\le d`$, one possible choice is $`h=\max(\eta^{2/3},d^{2/(2P+1)})`$ when at least one tolerance is positive. These are local asymptotic guarantees. They give no uniform constants across all allowed frequencies.

The checks include nine synthetic examples of the window rule and signed inversion. They also evaluate the angular matrix identities on rational jets, and enclose the pure-mode ratios by bisection, integer square roots, the alternating series for $`\arctan`$ and Taylor bounds on the exponential. They use $`\pi/4=4\arctan(1/5)-\arctan(1/239)`$, verifying the tangent and angle range by rational inequalities. The focusing and zero-count assertions rely on the proof above.

Run `python3 -I -B metric/check_focus.py` for [checks](check_focus.py) and [results](focus_results.txt).
