# The sharp time window for a falling clock

How much of a fall can one keep inside a globally hyperbolic open region of the model? Such a region has no closed causal curves and confines the possible paths between any two events to a compact causal diamond. The [one-tenth obstruction](diamond.md) gave an upper bound.

**The sharp limiting fraction is the same number that controls the spacing of successive focusing events.** For the lowest pure mode it is about **14.63%**. Start late enough, and a segment leaving 15% of the then-remaining proper time fits in a globally hyperbolic region. A segment leaving only 14% cannot fit in any such region.

This is a statement about open subsets of the specified continuation with their inherited metric. It does not impose global hyperbolicity on nature. It does not address changing the metric outside a laboratory. The comparison allows all causal paths within the region, without a resource or acceleration bound.

The [next two corrections](cutoff.md) locate the boundary more precisely. A [returning light ray](fold.md) connects the clock events at the exact cutoff for sufficiently late starts.

## 1. The threshold

Use the same [unit normal fall](barrier.md#1-the-scope-of-the-result) on a shared zero of a nonzero wave with all occupied slopes negative. Finite sums and positive entire series are allowed. Both the unwrapped cover and the angularly periodic quotient give the result. Put $`\xi=\log u`$, $`x=\log s`$, $h=uv$, and along the clock write
```math
 x=x_0,\quad W=x_0',\quad c=(h_0-2)/2,\quad e=d\tau/d\xi,\quad
 j(x)=\sum_q b_q\exp(qx).
```
Primes denote $`\xi`$ derivatives. By [convergence](barrier.md#2-a-sufficient-condition-in-one-direction), $`x_0\to x_*`$, $`W,e,c'\to0`$, $`c\to c_*`$, with $`1\lt c_*<\sqrt{3/2}`$ by the [positive moment equations](curve.md#1-the-curve-is-a-radial-scan). Define
```math
 a=W+j(x_0)-1,\quad k=j_{xx}(x_0)+c j_x(x_0),\quad
 \mu=k+a^2/2,\quad
 \Omega^2=\mu_*-c_*^2/4,\quad L_*=\pi/\Omega.
```
Stars denote limits, and $`k_*\ge3c_*`$ by [the variance bound](diamond.md#4-how-late-and-how-long). Thus $`0\lt L_*<2`$.

For each sufficiently late start $`\xi_0`$, take the supremum of spans $L$ for which the closed clock segment $`[\xi_0,\xi_0+L]`$ lies inside **some** globally hyperbolic open region. Then
```math
 \boxed{\displaystyle L_{\max}(\xi_0)\longrightarrow L_* .}
```
Indeed, any fixed $`L\lt L_*`$ works eventually and any fixed $`L>L_*`$ fails eventually. For the limiting null orbit $`x=x_*`$, $Y=0$, $`h=2+2c_*`$, the exact condition is $`L\lt L_*`$, including failure at equality.

In terms of the remaining proper time $`\Delta`$, the limiting cutoff for the ratio $`\Delta_{\rm end}/\Delta_{\rm start}`$ is $`\exp(-c_* L_*)`$. This follows from $e'=-ce$ and $`\Delta/e\to1/c_*`$ by comparing spans strictly on either side. Since $`\mu_*=K+1/2`$ for $K$ in the [angular linearization](stability.md#2-the-full-equations-near-the-orbit), $`\Omega=c_*\omega`$ in the [focusing law](focus.md#3-why-the-oscillation-has-this-frequency) for the common-node finite profiles. Thus the quoted fractions there have a second meaning. The proof below does not infer the causal conclusion merely from conjugate points.

## 2. Why shorter segments fit

Translate $`\xi`$ by the starting value and call the translated variable $t$. The metric coefficients in $(t,x,Y,h)$ are independent of $t$. With $Q=sC(s,Y)$ as in [the metric formula](escape.md#1-finding-an-escaping-orbit), the half squared speed for parameter $t$ is
```math
 E=\tfrac32+Q_Y+Q^2/4-\tfrac14(h-2)^2
 +\tfrac12(x'^2+Y'^2)+(-Q_Y-1)x'+Q_x Y'-h'.
```
Near the limiting null orbit put $`z=(x-x_*,Y)`$ and
```math
 P(x,Y)=\int_{x_*}^x (j(v)-1)\,dv-\tfrac12 j_x(x)Y^2,
 \qquad H=h-2-2c_*-P(x,Y).
```
On $Y=0$, $Q=0$, $`Q_Y=-j`$, $`Q_{YYY}=j_{xx}-j`$. The velocity coefficients after substitution differ from zero by $`O(|z|^2)`$ since $P$ matches the one-form through first order. The term linear in $`x-x_*`$ vanishes by $`j_x(x_*)=c_*(1-j(x_*))`$. Taylor expansion gives
```math
 E=-H'-c_*H+\tfrac12(|z'|^2-\mu_* z_1^2+(\mu_*-1/2)z_2^2)+R,
```
```math
 |R|\le C\rho(|z|^2+|z'|^2+|H|)
 \qquad (|z|,|H|<\rho).
```
In particular the squared linear part of $P$ contributes $`-a_*^2 z_1^2/4`$. All constants in this section can be fixed before shrinking $`\rho`$.

Choose $`A<0\lt L\lt B`$ with $`B-A\lt L_*`$. In a slightly longer open interval use the tube $`|z|,|H|<\rho`$, taking the interval shorter than 2. It embeds also on the periodic quotient. Indeed $`X=x-\xi`$ has range of width less than $`\sqrt2\pi`$ for small $`\rho`$, as does $Y$. The tube has a smooth time coordinate, for instance $t+H$ for small $`\rho`$. Its gradient is timelike at the central orbit by the displayed metric, and the future vertical tangent there points in increasing $H$.

Take events $`p=(A,0,-\delta)`$, $`q=(B,0,\delta)`$ in $(t,z,H)$ for sufficiently small $`\delta>0`$. The open region
```math
 D=I^+_{\rm tube}(p)\cap I^-_{\rm tube}(q)
```
contains the central null orbit for $`0\le t\le L`$. Indeed at $z=0$ the timelike inequality is $`H'+c_*H+H^2/4>0`$, so one can interpolate $`\exp(c_*t)H`$ with strictly positive slope to and from the indicated orbit points.

**Confinement inside the tube.** Consider any future causal path joining $p$ to $q$ inside it. Set $`b=\exp(c_*t)`$, $`M=\int_A^B b|z'|^2dt`$. The estimates below apply to locally Lipschitz causal paths. In any increasing parametrization $`dt\ge0`$. For $dt=0$ one has $dz=0$, $`dH\ge0`$. With another parameter $v$, the quadratic cost is $`b|dz/dv|^2/(dt/dv)`$ where the denominator is positive, zero otherwise. It is integrable by the causal inequality, absorbing the $`C\rho`$ cost term. By Cauchy–Schwarz on subintervals this defines an absolutely continuous $z(t)$ with square integrable derivative. Equivalently the sum of its variations over disjoint intervals is bounded by a constant times the square root of their total length times $`\sqrt M`$. The change of variables formula for the increasing $t$ gives the same cost. Vertical changes of $H$ only help the lower bound on $d(bH)$.

We have $`\sup |z|^2\le C M`$ by the zero endpoint values. Integrating the causal inequality for $d(bH)$ from either end gives
```math
 \sup |H|\le C(\delta+M+\rho\sup|H|)\le C'(\delta+M)
```
for small $`\rho`$. The decisive estimate is
```math
 \int_A^B b(|z'|^2-\mu_*|z|^2)\,dt\ \ge\ \kappa M,\qquad \kappa>0 .
```
Indeed the substitution $`f=\sqrt b\,z`$ gives $`M=\int(|f'|^2+c_*^2|f|^2/4)`$, and $`\int|f'|^2\ge(\pi/(B-A))^2\int |f|^2`$ by the sine series. This gives the strict margin precisely because $`B-A\lt L_*`$. Integrating the causal inequality over the whole path now yields
```math
 (b(A)+b(B))\delta\ge\kappa M/2-C\rho(M+\delta).
```
Fix $`\rho`$ small enough, then take $`\delta`$ small enough. All paths stay in $`|z|,|H|<\rho/2`$, since $`M=O(\delta)`$.

**Global hyperbolicity.** This confinement makes all intrinsic causal diamonds between points of $D$ compact. To see it, attach fixed timelike ends from $p$ and to $q$ and use the compact sub-tube just proved. Parametrizing by $t+H$ gives a uniform Lipschitz bound there, since the differential of that time function has a positive minimum on future causal unit vectors in the Euclidean coordinate norm. A uniformly converging subsequence has a causal limit. Indeed near each limit point the velocities lie in any slightly enlarged closed convex future cone there on sufficiently short intervals, so difference quotients do too. Shrink the enlargement at differentiability points. The limit of the middle piece stays in $D$ because a timelike end followed or preceded by a causal path gives a timelike relation. Thus each such diamond is compact. Together with the time coordinate this proves global hyperbolicity by [Bernal and Sánchez, Theorem 3.2](https://arxiv.org/pdf/gr-qc/0611138#page=3).

On the cover the same coordinate region can be translated to every starting time. Each translated copy embeds in the quotient as well. Since the limiting segment is compact in $D$ and the actual segments converge uniformly to it in the translated coordinates, all sufficiently late segments of this span fit.

## 3. Why longer segments fail

This time center at the actual clock on the node $Y=0$, or at the limiting null orbit for its assertion. Take the [exact deformation identity](diamond.md#2-a-deformation-on-the-node) with $`w=x-x_0\ge0`$ and
```math
 h=h_0+P(x,0)-P(x_0,0)+Ww+H .
```
Use $`R_f=f(x_0+w)-f(x_0)-f_x(x_0)w`$ and write $P$ for $`P(\cdot,0)`$. Then
```math
 E-E_0=\tfrac12(w')^2-H'-cH-R_j-cR_P-\tfrac14(aw+R_P+H)^2 ,
 \qquad E_0=-e^2/2 .
```
For the null orbit take $e=0$. The last square matters at the sharp threshold.

On the interval $`0\le t\le L`$ put
```math
 b(t)=\exp\int_0^t c(v)\,dv,\quad
 y=d\, b^{-1/2}\sin(\pi t/L),\quad
 w=y+y^2/4,\quad H=ww'/2,
```
where $`d\ge0`$. These paths have the original endpoints. Write
```math
 \lambda=\pi^2/L^2+c^2/4+c'/2,\qquad
 y''+cy'=-\lambda y .
```
For $`L>L_*`$, eventually $`\lambda\le\mu`$ uniformly. This also holds for the limiting null orbit at $`L=L_*`$. In either case we can assume $c>1$, $k>5/2$, $`|a|\le1`$. Now
```math
 \tfrac12(w')^2-H'-cH=-\tfrac12w(w''+cw')
 =\tfrac12\lambda w(y+y^2/2)-\tfrac14 w(y')^2 .
```
Since $`y+y^2/2\le w+w^2/4`$, and every occupied exponent is at least 3,
```math
 R_j+cR_P\ \ge\ k w^2/2+k w^3/2 .
```
This follows by keeping positive terms of degrees two and three. With $`B=aw+R_P+H`$ we obtain
```math
 E-E_0\le (\mu/8-k/2)w^3-w(y')^2/4+(a^2w^2-B^2)/4 .
```
For $`w\ge1`$ the last term is at most $w^3/4$.

For $`0\le w\le1`$ write $`R_P=j_x w^2/2+R_{P,3}`$. In the cubic bound above we need some slack to pay for $`wR_{P,3}/2`$. In fact the positive cubic term of $`R_j`$ alone is at least $`j_{xx} w^3/2`$, and that of $`R_P`$ at least $`j_x w^3/2`$. Therefore
```math
 R_j+cR_P-wR_{P,3}/2
 \ge k w^2/2+(k/2-j_x/4)w^3 .
```
Use
```math
 (a^2w^2-B^2)/4
 \le j_x w^3/4+wR_{P,3}/2+w^2\sqrt{1+w}\,|y'|/4
```
since $w'=(1+y/2)y'$ and $(1+y/2)^2=1+w$. Completing a square gives
```math
 w^2\sqrt{1+w}\,|y'|/4\le w(y')^2/8 + w^3/4 .
```
As $`j_x\le k/4`$ and $`\mu\le k+1/2`$, the estimates for both sizes imply
```math
 E-E_0\le -w^3/4-w(y')^2/8 .
```
Indeed $`\mu/8-k/2+j_x/2+1/4\le-k/4+5/16<-1/4`$.

Thus there is a continuous causal deformation from the clock segment to paths with unbounded midpoint $`s=\exp(x_0+w)`$. All are timelike for the original clock. For the limiting orbit they may have null tangents at the ends. The [compactness test](diamond.md#1-a-compactness-test) applies unchanged to continuous families of causal paths with fixed endpoints. It rules out every globally hyperbolic open region containing this segment. This finishes the proof.

Run **python3 -I -B metric/check_diameter.py** for [rational checks](check_diameter.py) and [output](diameter_results.txt). The existence and obstruction arguments are analytical.
