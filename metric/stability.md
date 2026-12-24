# What happens if the clock misses the node?

A normal launch in the [negative-slope direction](escape.md#3-the-observer-launched-from-the-central-torus) encounters unbounded tides in finite time. Does the entire result disappear if we change one of the waves, so that the sinusoids no longer vanish together?

**The launch can be retuned.** For every sufficiently small profile change there is one nearby launch angle that tracks the perturbed singular orbit after a specified late time. This holds even if the perturbed profile has no common node. The same adjustment works under small changes of the other launch data, including the velocity. It takes one real condition on the initial data.

There is also a consequence for clocks missing that angle. A known exponent controls how fast tidal forces grow as the launch angle approaches the tuned value. We give two-sided estimates at departure. We leave open the ultimate fate of a clock after it leaves the neighborhood, including whether it ever returns.

For the focusing times and gyroscope drift on these trajectories see [the conjugate-point calculation](focus.md).

## 1. Experiment and estimates

Work in the [fixed Pell model](pell.md#2-one-fixed-model-with-unbounded-orders) with $`\alpha=1`$, a fixed finite set of positive modes and no harmonic term in the metric. Use the full continuation of the profiles as in [the finite fall](escape.md), including the same qualifications concerning causality and the supplied gravitational dynamics. The starting profile is nonzero. Its occupied modes all vanish at $Y=0$ with negative slopes. The reference clock is the normal launch at that node.

Vary both coefficients of each sinusoid, allowing previously absent modes on the fixed list. Vary the launch point and initial unit timelike velocity in a small neighborhood of the reference data. A convenient parametrization in the cover uses $u,v,X,Y$ and the initial $`\dot u,\dot X,\dot Y`$, solving for $`\dot v`$ by normalization. In particular normal launches on the central torus remain an available choice. All angles are local coordinates. Here and below a dot means differentiation in proper time.

For each choice of the profile and of the launch parameters **other than the initial $Y$**, there is a smooth choice $`Y_{\rm tune}`$ close to zero and a corresponding finite proper-time limit $`\tau_*`$. Along this launch
```math
 \lim_{\tau\uparrow\tau_*}(\tau_*-\tau)^2\mathrm{Ric}(T,T)
   =\frac1{2c_*^2},\qquad T=\frac{d}{d\tau}.
```
Here $T$ denotes the unit tangent. Two positive constants $`c_*,\lambda`$ depend on the profile through the limiting reduced orbit in section 2. Put $`p=\lambda/c_*>1`$. For the original wave,
```math
 p=\frac{\sqrt{1+4J}-1}{2},
```
where $J$ is the [transverse tidal limit](stretch.md#1-two-readings).

Now change the angle by $`\delta=Y_{\rm launch}-Y_{\rm tune}`$ while keeping all other parameters fixed. At a fixed late section of the trajectory both clocks are near the reduced orbit. For every sufficiently small nonzero $`\delta`$ the perturbed clock exits a fixed local neighborhood. Define departure by reaching the small threshold in section 4. At that time,
```math
 \boxed{\displaystyle
 \tau_*-\tau_{\rm exit}\asymp |\delta|^{1/p},\qquad
 \mathrm{Ric}(T,T)_{\rm exit}\asymp |\delta|^{-2/p}.}
```
For the first pure mode $q=3$, the [rational check](stability_results.txt) gives $`1.1628\lt p<1.1629`$. For $q=17$ it gives $`3.2948\lt p<3.2949`$.

The ratios to the powers are bounded above and below by positive constants for the chosen threshold. In particular arbitrarily large finite tidal traces can be observed in this idealized model without hitting the tuned angle exactly. The estimates concern finite angle differences. An infinitesimal growth law alone would not imply them.

## 2. The full equations near the orbit

Put $`\xi=\log u`$ once $u>0$ and use primes for $`d/d\xi`$. Write
```math
 x=\log s=X+\xi,\quad Q=s C=\sum_q \exp(qx)f_q(Y),\quad
 j=-Q_Y,\qquad b=Q_x .
```
In [cover coordinates](phase.md#2-the-geodesic-and-the-proper-time-powers) the curl is $Q/u$ and the angular one-form has components $(j,b)/u$. Write $e$ for the positive proper-time rate and use $`\exp`$ for the exponential function from now on.
```math
 e=\frac{u}{\dot u}=\frac{d\tau}{d\xi},\qquad
 W=x',\qquad P=Y',\qquad c=uv/2-1.
```
The Killing momentum $`L=g(\partial_X-u\partial_u+v\partial_v,T)`$ is constant and equals zero on the normal central launches. In terms of it the equations near the limiting orbit are
```math
 \begin{aligned}
 2c^2&=3-2j+Q^2/2-W^2-P^2-e^2+2Le,\\
 x'&=W,\qquad Y'=P,\qquad e'=-ce,\\
 W'&=-c(W-1+j)-j_x+Q(P+b/2),\\
 P'&=-c(P+b)-b_x-Q(W-1+j/2).
 \end{aligned}
```
In the display, $c$ is the **positive** root on this late neighborhood. To obtain the constraint, multiply $L$ by $2e$ and eliminate $`\dot v`$ using normalization. The velocity equation for $`(W-1,P)=e(\dot X,\dot Y)`$ follows directly by differentiation using the cover equations. Thus these reduced equations extend smoothly to $e=0$. For finite $`\xi`$ in the neighborhood the original trajectory continues since $e$ stays positive, $`u=\exp\xi`$, $`X=x-\xi`$ and $v=2(c+1)/u$. The [Ricci identity](null.md#2-the-affine-coordinate) gives
```math
 \mathrm{Ric}(T,T)=\tfrac12\left(1+\frac{(W-1)^2+P^2}{e^2}\right).
```

For the reference wave the clock tends to $`x=x_*`$, $Y=W=P=e=0$ by [the nodal analysis](escape.md#3-the-observer-launched-from-the-central-torus). In the rest of this paragraph evaluate the following quantities at that point.
```math
 j_q=-\exp(qx_*) f'_q(0),\quad
 j=\sum_q j_q,\quad m=\sum_q qj_q,\quad n_2=\sum_q q^2j_q,\quad
 K=n_2+c_*m+(j^2-2j)/2 .
```
We have $`c_*^2=3/2-j`$, $`m=c_*(1-j)`$ and $`0\lt j<1/2`$, since $`c_*>1`$ as in the [two-moment calculation](stretch.md#2-which-readings-can-occur). This is a fixed point for each $L$. In the linearization the $e$ equation contributes eigenvalue $`-c_*`$. With $e$ variation zero, the position variations satisfy
```math
 (\delta x)''+c_*(\delta x)'+(K+1/2)\delta x=0,
 \qquad
 (\delta Y)''+c_*(\delta Y)'-K\delta Y=0 .
```
Indeed the nodal derivatives of $c$ are $`c_x=-m/(2c_*)`$ and $`c_Y=0`$. In the first equation the positional coefficient is $`n_2+c_*m+(1-j)m/(2c_*)=K+1/2`$. In the second use $`b_Y=-m`$, $`b_{xY}=-n_2`$, $`Q_Y=-j`$. All cross derivatives between the two blocks vanish by reflection.

In fact $`K>2c_*^2`$. By nonnegativity of the variance, $`n_2+c_*m\ge c_*m/j\ge3c_*`$. Also $`j-j^2/2<1/2`$ and $`c_*(3-2c_*)>1/2`$ for $`1\lt c_*<\sqrt{3/2}`$. Thus there are four eigenvalues with negative real part and one simple positive eigenvalue $`\lambda`$ with $`\lambda(\lambda+c_*)=K`$ and $`\lambda>c_*`$. This gives the asserted formula for $p$.

By the implicit function theorem this fixed point continues uniquely under small profile changes. It still has $e=W=P=0$ and is independent of $L$ since all appearances of $L$ in the equations multiply $e$. Denote the continued positive root and expanding eigenvalue by $`c_*,\lambda`$ as before. The eigenvalues are independent of $L$ by the triangular linearization. The strict inequalities and counts persist by continuity.

## 3. Why adjusting the angle suffices

For clarity we give the local stable graph argument and the estimates used below. In smooth linear coordinates centered at the fixed point write the equations as
```math
 h'=Ah+f(h,r),\qquad r'=\lambda r+g(h,r).
```
Here $h$ has four components, $r$ is real, all eigenvalues of $A$ have negative real part, and $f,g$ vanish to second order. One can choose the coordinates smoothly in the parameters by continuing the simple positive right and left eigenvectors and taking the stable subspace as the kernel of the left eigenvector. Write $`t=\xi-\xi_0`$ with a sufficiently late fixed $`\xi_0`$.

For small $`h_0`$ the forward trajectory staying near zero is characterized by
```math
 h(t)=\exp(At)h_0+\int_0^t \exp(A(t-v)) f(h(v),r(v))\,dv,
 \qquad
 r(t)=-\int_t^\infty \exp(\lambda(t-v))g(h(v),r(v))\,dv.
```
The right sides give a contraction on a small ball in the uniform norm because the two kernels are integrable and the nonlinear terms have arbitrarily small Lipschitz constants there. The same argument works with weight $`\exp(\eta t)`$ for some small $`\eta>0`$ by exponential decay of the stable semigroup. Constants may be chosen locally uniform by using a fixed equivalent norm with strictly negative stable growth rate at the starting parameters, for example the norm whose square is $`\int_0^\infty |\exp(At)h|^2dt`$. Every small bounded forward solution satisfies the integral equations by variation of constants. Hence the graph $`r(0)=\psi(h_0)`$ so obtained contains every such solution, and its solutions decay exponentially. The weighted and unweighted solutions agree by uniqueness in the unweighted ball. The graph and decaying solutions are smooth in $`h_0`$ and parameters by the implicit function theorem on the weighted space. The derivative in the unknown functions is identity minus a contraction, and differentiated exponential kernels are still integrable with a slightly smaller decay rate. In particular $`\psi(0)=0`$, $`D\psi(0)=0`$.

Follow the reference launch to the section $`u=\exp\xi_0`$. Its state lies on the graph and can be taken arbitrarily close to the fixed point. Nearby launches reach the same section smoothly since $`\dot u>0`$ there and the elapsed proper time is finite. The signed graph displacement $`r-\psi(h)`$ at this section has **nonzero derivative with respect to the initial angle**. Otherwise the variation would be tangent to the graph, and its forward $Y$ variation at fixed $`\xi`$ would tend to zero by the weighted estimate. The profile and $L$ are fixed in this angle variation of normal central launches. Reflection about $Y=0$ makes the first variation of $u$ vanish, so the angle derivative at fixed $`\xi`$ coincides with that at fixed proper time. The [transverse Jacobi calculation](stretch.md#3-sensitivity-to-the-launch-point) shows this derivative grows without bound.

The ordinary implicit function theorem now gives the locally unique tuned angle for every small choice of the other data. This conclusion includes changes of $L$ induced by the data, since transversality was checked at the reference launch. Along the tuned trajectory $`c-c_*`$ decays exponentially in $t$, so $`e\sim C \exp(-c_*t)`$ with $C>0$. Integration gives a finite endpoint, with $`\tau_*-\tau\sim e/c_*`$. This proves the first Ricci limit. The endpoint time depends smoothly on the parameters by integration of the exponentially decaying proper-time rate.

## 4. Timing a miss

Straighten the stable graph by setting $`d=r-\psi(h)`$. Invariance and Taylor expansion give
```math
 d'=(\lambda+O(|h|+|d|))d,\qquad h'=Ah+O((|h|+|d|)^2).
```
At the section $`|d(0)|\asymp |\delta|`$ by transversality. In a small box, $`|d|`$ increases at logarithmic rate at least $`\lambda/2`$ whenever nonzero. Stop at the first $`|d|=\rho`$, for a small fixed $`\rho>0`$. This is the departure threshold. In the stable norm above there is a $`\beta>0`$ with
```math
 |h(t)|\le \exp(-\beta t)|h(0)|+C\int_0^t \exp(-\beta(t-v)) |d(v)|^2\,dv .
```
Indeed the small multiples of $`|h|`$ in the norm derivative are absorbed in the strict linear decay. Take the section late enough that the initial stable coordinate is small. This estimate keeps $h$ inside the box up to departure. Hence departure occurs in finite $t$ for nonzero $`\delta`$.

The integrals of $`|d|`$ and $`|d|^2`$ up to departure are $`O(\rho)`$ and $`O(\rho^2)`$ by the growth estimate, and the integral of $`|h|`$ is uniformly bounded. Therefore all the way to the exit
```math
 |d(t)|\asymp |\delta|\exp(\lambda t),\qquad
 e(t)\asymp \exp(-c_*t),\qquad
 t_{\rm exit}=\lambda^{-1}\log(\rho/|\delta|)+O(1).
```
This already proves the Ricci estimate as the numerator $(W-1)^2+P^2$ stays close to one.

It remains to compare the two clocks. Allow $L$ to differ between them by $`O(|\delta|)`$, using the smooth coordinates for their respective parameters. Subtract their stable equations. The same negative norm derivative for the stable difference, with forcing bounded by $`C(|d(t)|+|\delta|)`$, gives a difference of order $`O(|\delta|\exp(\lambda t))`$ in $h$ and hence also in $c$. The difference of initial proper times at the section and of initial logarithmic rates $`\log e`$ is $`O(|\delta|)`$. Integrating $`(\log e)'=-c`$ shows that the two rates differ by at most $`C |\delta|\exp((\lambda-c_*)t)`$. Thus at $`t=t_{\rm exit}`$ the difference of elapsed times is bounded by
```math
 C |\delta| \exp((\lambda-c_*)t_{\rm exit})\le C'\rho \exp(-c_*t_{\rm exit})
```
since $`\lambda>c_*`$. All constants here are uniform as the departure threshold decreases inside the fixed box. The tuned clock still has comparable remaining time to $`\exp(-c_*t_{\rm exit})`$, with a positive lower constant. Choose $`\rho`$ small enough so this remaining time dominates the comparison error. This proves the claimed positive gap and its power law. No continuation of the departing clock beyond that section is needed.

Run `python3 -I -B metric/check_stability.py` for [checks](check_stability.py) and [results](stability_results.txt). The finite checks test the reduction, linearization and spectral inequalities. The stable graph and exit estimates use the argument above.
