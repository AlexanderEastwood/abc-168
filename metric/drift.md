# Reading the gravitational history from a moving observer

**Any freely falling timelike observer crossing the front can do the experiment.** Even an observer moving around the torus can recover the angle relative to the shear, the two effective couplings, the cosmological constant, the background integration constant, and the radius when the pulse was launched. The data are proper time and the Ricci tensor in a parallel orthonormal frame along that one worldline, with the time axis tangent to the observer.

This is an exact inverse in the [one-front experiment](edge.md), with two extensions. We drop the restriction on observer velocity and allow an unknown constant $`\Lambda`$ of either sign. The observer does not need to know which way the pulse is coming, the launch time, its amplitude or shape. The choice of a rectangular lattice axis for the initial shear is still needed to identify a global class. An [unknown shear polarization](edge.md#4-a-reference-that-cannot-be-removed) leaves only a relative angle.

We require a smooth regular solution, an expanding homogeneous background from launch to contact, a single first arriving front of one sign near its edge, and $`\cos 2\theta\ne0`$ in shear coordinates. The latter holds for the original compact examples. We use ideal history on open intervals immediately before and after contact. Signals may vanish to every order at the contact itself. There is no uniform noise guarantee.

For background see the [related Einstein–Skyrme torus solution](https://arxiv.org/pdf/1805.12252#page=7) and [Krongos and Torre on recovering sources geometrically](https://arxiv.org/abs/1503.06311). The inference here presumes the classical equations and matter content of this model.

## 1. The homogeneous record

Put $`A_0=\kappa\sigma`$, $`\ell^2=\gamma/\sigma`$, $`K=\ell^2/A_0`$. In the [warped solution](mass.md) write
```math
f(a)=A_0+\mu/a-A_0\ell^2/(2a^2)+\Lambda a^2/3>0,
\qquad g=-da^2/f+f\,dz^2+a^2(dx^2+dy^2).
```
The Einstein source for Ricci gains $`\Lambda g`$. In the [initial shear data](tilt.md#1-a-constraint-preserving-change), use $`H_i=\sqrt{f_i}/a_i`$ at launch radius $`a_i`$ with $`f_i=f(a_i)`$. The three expansion rates are
```math
H_i+e,\quad H_i-e,\quad
(\kappa\rho_i+\Lambda-H_i^2+e^2)/(2H_i),\qquad
\rho_i=\sigma/a_i^2+\gamma/(2a_i^4).
```
Their pairwise products sum to $`\kappa\rho_i+\Lambda`$, and the only possible momentum constraint is the spatial derivative of $`2H_i`$, hence zero. The $e=0$ third rate is $`f'(a_i)/(2\sqrt{f_i})`$. The extra source has no derivative terms, so the [reduced evolution](remote.md#2-the-reduced-evolution-and-its-validity) and characteristic argument are unchanged apart from algebraic source terms. The leading shear transport is unchanged as well.

Let $R$ be scalar curvature and $`\lambda_1`$ the repeated lower mixed Ricci eigenvalue before arrival. By substitution,
```math
\lambda_1=\Lambda-\frac K8(R-4\Lambda)^2,\qquad
P=(R-4\Lambda)/2=A_0/a^2.
```
Three distinct pre-contact readings determine the quadratic, hence $K$ and $`\Lambda`$. Distinct radii occur since $a$ is an increasing time coordinate. Subtract $`\Lambda g`$ from Ricci and use $K$ to recover $`\bar Q=\ell^2 Q`$ by the [regular positive branch](scalar.md#1-recovering-a-scale-from-gravity), including immediately after arrival. Its eigenvalue separation from the branch singularity is strict at the homogeneous limit.

Let $T$ be the unit velocity and $`\Pi`$ the projector onto the two highest eigendirections of mixed Ricci. They span the angular plane even across first arrival by the block equations and the pre-contact spectral gap. Set
```math
W=\Pi T,\qquad \omega=\sqrt{1+|W|^2},\qquad
U=(T-W)/\omega,\qquad d\tau=\omega\,ds
```
with $s$ proper time. This is just the unit tangent and proper time of the projected base curve. On the homogeneous side $`p=f\,dz/ds`$ and the two angular momenta are conserved. Thus $`\omega^2=1+L^2/a^2`$ for their squared sum $L^2$, and $`(da/ds)^2=f\omega^2+p^2`$. With $`H=d\log a/d\tau=-(d\log P/d\tau)/2`$,
```math
\frac{H^2-P+KP^2/2-\Lambda/3}{P}
=\frac{\mu}{A_0^{3/2}}\sqrt P+\frac{p^2}{A_0\omega^2}.
```
Two distinct pre-contact radii determine both coefficients since $`\sqrt P\,\omega^2`$ increases strictly with $P$. In particular the history determines $`f/A_0`$, $`z_f=af'(a)/(2f)`$ and
```math
|\beta|=\frac{|p|}{\sqrt{f\omega^2+p^2}}.
```
Here $`z_f`$ is one half the logarithmic derivative of $`f/A_0`$ with respect to $a$. All those expressions use $P$ and the recovered ratios alone. Choose $`Z=\sqrt{f_i}\,z`$ increasing toward the incoming pulse. The sign in $`\beta=p/\sqrt{f\omega^2+p^2}`$ refers to this convention.

## 2. What changes in the clock experiment?

Use [the clock construction](clock.md#1-what-to-record) with $`U,\tau`$ replacing $T,s$ and transport the angular axes by $`\Pi\nabla_T F=0`$, keeping $F$ angular. The projector history suffices to do this in the parallel frame. Since angular translations are isometries and the metric is block diagonal, the angular frame in translation coordinates satisfies exactly $`dF/d\tau=-h^{-1}(dh/d\tau)F/2`$, as on a base path. The projected base curve need not be geodesic.

In detail, $d$ is half the gap of the two angular eigenvalues of $`\bar Q`$ in an orthonormal frame, and $w$ is its off-diagonal entry in the limiting eigenaxes at onset, transported by the preceding rule. Contact $`\tau_*`$ is the onset of $d$. In the base take $`n_\pm=(U\pm N)/2`$ with $N$ unit spacelike and orthogonal to $U$. Choose its sign continuously so that $`\bar Q(n_+,n_+)`$ is larger just after contact. Set
```math
b_+=\sqrt{\bar Q(n_+,n_+)},\qquad
b_-=\bar Q(n_+,n_-)/b_+.
```
Write $`\int`$ for integration in $`\tau`$ from contact to the current event. Starred coefficients below are contact values. Use $`q=KP_*=\ell^2/a_*^2`$, $`c_*=1/(1+2q)`$ and
```math
\eta=\tfrac12 c_* H_*(1-\beta_*).
```
With the sign of $`\beta_*`$ determined as below, the two answers are
```math
X=\lim_{\tau\downarrow\tau_*}
\frac{2|b_-+\eta\int b_+|}{c_*\int d}
=\frac{|\cos 2\theta|}{\ell},\qquad
Y=\lim_{\tau\downarrow\tau_*}
\frac{|w|}{2q\int\sqrt{\bar Q(U,U)}}
=\frac{|\sin 2\theta|}{\ell}.
```
Indeed the [angular proof](clock.md#2-angular-response) uses only the angular frame equation and a smooth timelike base path. For the [base proof](clock.md#3-base-response) write $u=t-Z$, $v=t+Z$, $`n_-=k\partial_u`$, $`n_+=l\partial_v`$. In the homogeneous region $`a_t=f/\sqrt{f_i}`$, $`e^{2A}=f/f_i`$, and
```math
kl=e^{-2A},\qquad
\frac{l-k}{l+k}=\beta,\qquad
k\partial_u\log a=H(1-\beta)/2 .
```
These equalities hold at the front by continuity. Consequently the corrected $`\eta`$ is exactly $`k(\log(VC))_u/2`$ there. This is the only velocity dependence that needed modification in the two limits.

We now have $`\cos^2 2\theta=X^2/(X^2+Y^2)`$, $`\ell^2=1/(X^2+Y^2)`$ and $`A_0=\ell^2/K`$. In particular $`\mu`$ itself follows from section 1 in this normalization.

## 3. Determining which way the observer is moving

If $`|\beta_*|=0`$ no choice is needed. If $`W\ne0`$, a pre-contact limit from the same measured Ricci history supplies
```math
(\nabla_T\Pi)W=-|W|^2\mathrm{grad}\log a .
```
Indeed this is the base projection of $`\nabla_T W`$, obtained directly from the warped metric. Divide the measured left side by $`-|W|^2`$ and lower the index. Evaluate the resulting covector on $`n_-`$ at contact to get $`H_*(1-\beta_*)/2`$. Nonzero angular momentum ensures $W$ stays nonzero. In this case no additional small-signal slopes are needed.

The remaining case is a base observer with nonzero drift. Define the background time $`x=\log(a/a_*)`$, now using $x$ only as a time variable. Continue the homogeneous pre-contact functions into the short interval after onset by solving $`dx/d\tau=H(x)>0`$ using section 1 and $`\omega=1`$. Actual and continued trajectories agree to every order at onset by smoothness and equality to the left. Write $`c=1/(1+2\ell^2/a^2)`$ along this continued curve.

Let $`M=a_i a`$. The positive response coefficient $B$ of [the wavefront calculation](edge.md#3-the-matter-response-cannot-stay-zero), as a function of homogeneous time, solves
```math
B_x+cB=\frac{a_i c}{\sqrt{f_i}\,a^2},\qquad B(a_i)=0 .
```
This follows by dividing its equation in $u$ by $`x_u=f/(2a\sqrt{f_i})`$. For $`y=B_x/B`$ the differentiated equation gives
```math
y_x=-y^2-3cy-2c,\qquad \beta_x=-z_f\beta(1-\beta^2).
```
Indeed $`c_x=2c(1-c)`$ and the logarithmic derivative of $c/a^2$ is $-2c$. The second identity uses conservation of $p$ for the homogeneous base geodesic.

Measure the two functions
```math
\mathcal F=\frac{2 b_-}{H\int b_+},\qquad \mathcal C=\frac{b_+}{d}.
```
Section 4 gives a sequence of times approaching contact from above along which
```math
\mathcal F=(1-\beta)y+o(x),\qquad
\mathcal C=\frac{|\cos2\theta|}{\ell}\frac{l B a^3}{a_i}+o(x).
```
On the right use homogeneous functions at time $x$. Since $`l=\sqrt{f_i}/(\sqrt{f+p^2}-p)`$ in this case, $`(\log l)_x=-z_f(1+\beta)`$. Thus the observed intercept $F$, slope $`F_1`$ of $`\mathcal F`$ and slope $`L_1`$ of $`\log\mathcal C`$ minus three satisfy, at contact,
```math
\begin{aligned}
F&=(1-\beta)y,\\
L_1&=-z_f(1+\beta)+F/(1-\beta),\\
F_1&=z_f\beta(1+\beta)F-F^2/(1-\beta)-3cF-2c(1-\beta).
\end{aligned}
```
Here each slope is the limit of the difference from the intercept divided by $x$ along the sequence. There is no differentiation of an uncontrolled remainder.

Test both signs $`\pm b`$ of the known magnitude $`b=|\beta_*|>0`$. If the two predictions for $`L_1`$ agree, $`F=z_f(1-b^2)`$. Substituting this into the two predictions for $`F_1`$ gives a difference of $4bc>0$. Hence exactly one sign fits the data.

## 4. Why the slopes can be measured even at a flat edge

Use the [one-sign pulse estimates](edge.md#2-why-the-initial-shear-dominates-at-first-contact) with front at $`v=v_0`$. Put $`I(v)=\int_{v_0}^v e`$, $`E=|I|`$, $`J=\int_{v_0}^v I`$, $`E_1=|J|`$, $`E_2=\int_{v_0}^v E_1`$. Denote by $`\mathcal R`$ a bound tending to zero faster than every power of $`v-v_0`$. Its value may change between estimates. On the thin strip $`-v\le u\le u_{\max}`$ up to a fixed point beyond the observer's crossing but before any competing front, all differences of the fields and their first derivatives from the homogeneous solution are bounded by $`\mathcal R`$. For $`u\ge-v_0`$ this follows from smooth matching across the front on a compact segment. In the small remaining triangle it follows by Taylor expansion at the smooth initial corner, or by the pulse estimates. Consequently coefficients in the linearized difference equation differ from their homogeneous counterparts at the running event by $`O(\mathcal R)`$.

In the transport calculation for $`h_v`$, compare to the homogeneous transport along the line of **current** $v$, starting at $u=-v$. Its shear factor is $`M(t)=a_i a(t)`$ because the homogeneous data are translation invariant. The [variation-of-constants estimate](edge.md#2-why-the-initial-shear-dominates-at-first-contact) sharpens to
```math
h_v-h_v^0=e(v)M(t)D+O(E+\mathcal R|e(v)|).
```
Indeed the homogeneous and actual coefficient transports differ by $`O(\mathcal R)`$ on a bounded segment, and $`e^2\le\mathcal R|e|`$. For $`v_b=\max(v_0,-u)`$ integration at fixed $u$ yields
```math
h-h^0=M(t)D[I(v)-I(v_b)]+O(E_1+\mathcal R E).
```
The error from freezing $M$ at the endpoint is bounded by a constant times $`\int_{v_0}^v(v-w)|e(w)|\,dw=E_1`$. This estimate keeps the triangular initial part, which matters for slopes.

The scalar equation and its first estimates $`|\chi_u|+|\chi-\pi/4|=O(E_1)`$ and $`\chi_v=O(E)`$ now give
```math
\chi_{uv}+\tfrac12(\log(VC))_u^{0}\chi_v
=-\frac{e^{2A^0}\sigma M(t)}{2C^0 a^4}\cos2\theta\, I(v)
+O(E(v_b)+E_1+\mathcal R E).
```
The superscript zero means the homogeneous field. Here the potential derivative is expanded in $h-h^0$ as in the [front proof](edge.md#3-the-matter-response-cannot-stay-zero). The integral of $`E(v_b)`$ over the $u$ segment is at most $`E_1`$. Solving the linear equation from $u=-v$, where the perturbation and $B$ both vanish, gives
```math
\chi_v=-\cos2\theta\, B(t) I(v)+O(E_1+\mathcal R E).
```
For $`u\ge-v_0`$ substitute back and integrate in $v$ to obtain
```math
\chi_u=-\cos2\theta\, B_u(t) J(v)+O(E_2+\mathcal R E_1).
```
Freezing the smooth coefficient again costs at most a constant times $`E_2`$.

Along the observer $`d\tau=dv/l`$ with $l$ positive and bounded away from zero. The eigenvalue gap and the two null readings therefore give
```math
\begin{aligned}
d&=\ell^2 M E/a^4+O(E_1+\mathcal R E),\\
b_+&=\ell l |\cos2\theta| B E+O(E_1+\mathcal R E),\\
b_-&=\ell k |\cos2\theta| B_u E_1+O(E_2+\mathcal R E_1),\\
\int b_+&=\ell |\cos2\theta| B E_1+O(E_2+\mathcal R E_1).
\end{aligned}
```
For the first line use $`P_{\rm ang}=I_2+O(E_1)`$ in the setting tensor and the eigenvalues of $`h^{-1}P_{\rm ang}`$. All coefficients are evaluated on the homogeneous continuation since the replacement costs only flat relative errors.

Choose a sequence from the observed data with
```math
\frac{\int\int d}{(\tau-\tau_*)\int d}\longrightarrow0 .
```
Such a sequence exists. Otherwise the positive flat function $`D_2=\int\int d`$ would satisfy $`D_2'/D_2\le C/(\tau-\tau_*)`$, forcing a lower bound by a fixed power after integration. The integrals $`\int d`$ and $`\int\int d`$ are comparable respectively to $`E_1,E_2`$. Thus $`E_2/E_1=o(x)`$ on this sequence, and the inequality $`E_1^2\le2 E E_2`$ obtained by using nondecreasing $E$ and integrating $`(E_1^2)'=2E_1 E`$ gives $`E_1/E=o(x)`$ as well. Division in the four estimates proves the expansions used in section 3.

## 5. Recovering the launch radius

The sequence is unnecessary for the intercept $`\mathcal C_*=\lim b_+/d`$, which exists for every observer here. Once section 2 has recovered $X$, $`\ell`$ and $`A_0`$, the formula for $`\mathcal C_*`$ determines $`B_0=B\sqrt{f_i}/a_i`$ at contact because
```math
\mathcal C_*=X a_*^3 B_0(a_*)
\frac{\sqrt{f_*+p^2/\omega_*^2}+p/\omega_*}{f_*}.
```
The signed $p$ is known from $`\beta_*`$ and $`f_*`$. The integrating factor in section 3 yields
```math
\sqrt{a_*^2+2\ell^2}\,B_0(a_*)=
\int_{a_i}^{a_*}\frac{da}{a\sqrt{a^2+2\ell^2}} .
```
Its right side decreases strictly as the lower endpoint increases. Thus the launch radius is unique. In the initial proper distance coordinate the front propagated a distance $`\sqrt{f_i}\int_{a_i}^{a_*}da/f(a)`$ on the cover. This does not determine the pulse shape far beyond the portion seen.

The [profile inverse](pulse.md) recovers more of the incoming pulse after this calibration. [Simultaneous arrivals](both.md) require a different argument and assume a given calibration.

Run `python3 -I -B metric/check_drift.py` for the [algebraic checks](check_drift.py) and [recorded results](drift_results.txt). The estimates for arbitrary smooth fronts are analytical.
