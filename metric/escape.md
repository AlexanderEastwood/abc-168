# A finite fall with unbounded tides

All the scalar polynomial curvature invariants in the [Pell family](pell.md) can agree with those of the product. Can a freely falling observer nevertheless encounter a genuine singularity? **Yes.** A light ray can keep going around the same angular orbit in ever shorter affine intervals. Nearby massive observers can make infinitely many turns in finite proper time with a diverging trace of their tidal tensor. The divergence persists on unwrapping the angles.

Here we take the [curl metric](pell.md#1-the-mass-term-in-the-mode-equation) with $K=1/2$, boost $`\alpha>0`$, $B=0$ and a nonzero **finite** sum on the full real $s,t$ chart
```math
 C(s,Y)=\sum_{q\ge2}s^{q-1}(a_q\cos k_q Y+b_q\sin k_q Y),
 \qquad k_q^2=\alpha^2 q^2-1>0.
```
Assume a common period $L$ in $Y$. The angular lattice may be skew with a translation along $X$, as on the [finite covers](degree.md) supporting these modes. The calculation on the unwrapped space needs only periodicity of the profiles.

**Result.** Every single mode and almost every mixture on any fixed finite set of allowed frequencies has both null and timelike geodesics reaching unbounded $`\mathrm{Ric}(T,T)`$ at finite affine parameter, with $T$ their affine tangent. For mixtures the precise sufficient condition is regularity of the level $V=0$ defined below. Almost every refers to Lebesgue measure in the real coefficient pairs. There is no $C^2$ Lorentzian extension continuing these geodesics through that endpoint, since in such an extension Ricci and the continued tangent would be continuous there.

**The [normal launch](phase.md) at one node of a single sinusoid has only finite proper time. At the next node it lasts forever.** At both starting points the wave profile vanishes. What differs is its slope. A negative slope gives the divergence and a positive slope gives infinite future proper time. Both results extend to mixtures with a shared node and all slopes of the stated sign. For general mixtures the existence proof allows other initial conditions.

Here we use the prescribed full chart, which contains closed timelike curves on the compact quotient. The result concerns a specified global continuation of the polynomial profiles. It gives no obstruction to using a small neighborhood as a local solution. It assumes the gravitational field equations of this model.

See [the causal structure of the cover](causal.md) and [a limit on globally hyperbolic regions](diamond.md).

For arbitrary signs and infinite lists see [when at least one end must be finite](barrier.md). For small perturbations that remove a shared zero see [retuning the launch](stability.md).

In the fixed Pell model [every nonzero wave without constant curl](degenerate.md) has some singular fall, even for a singular zero level of $V$. The [infinite series argument](global_wave.md) removes the finite cutoff under the regularity assumption on the zero level of $V$. The [lifetime calculation](lifetime.md) gives strong and weak wave limits.

## 1. Finding an escaping orbit

On $s>0$ write
```math
 x=\log(s)/\alpha,\qquad h=st,\qquad Q=\alpha s C,\qquad \theta=\alpha(dx-dX).
```
Then $`Q_{xx}+Q_{YY}=Q`$. By substitution the metric is
```math
 g=\left(2h-\frac{h^2}{2}+\frac{Q^2}{2\alpha^2}\right)\theta^2
 -2\theta\,dh+\frac{2\theta}{\alpha}(-Q_Y\,dX+Q_x\,dY)+dX^2+dY^2 .
```
Thus $`Z=\partial_X`$ at fixed $x,h,Y$ is Killing with
```math
 G=g(Z,Z)=V-\frac{\alpha^2}{2}(h-2)^2,
 \qquad V=1+2\alpha^2+\frac{Q^2}{2}+2Q_Y .
```
In particular large $`|h|`$ already gives closed timelike curves on the compact angular quotient, even with the wave turned off. To detect curvature blowup we need a more specific orbit.

Where $V>0$, set $`r=\sqrt{V/2}`$ and take $`h=2+2r/\alpha`$. At these points $G=0$ and
```math
 Z^\flat=(1+Q_Y)\,dx+\alpha\,dh-Q_x\,dY.
```
The condition $`dG=-2rZ^\flat`$ in the full chart is exactly the following pair on the $(x,Y)$ cylinder
```math
 \boxed{\quad H=(V_x+2r(1+Q_Y),\ V_Y-2rQ_x)=0.\quad}
```
At such a point the Killing identity gives $`\nabla_ZZ=-\mathrm{grad}(G)/2=rZ`$ all along its orbit. Hold $x,h,Y$ fixed and use
```math
 X(\tau)=X_0+\frac1r\log(1-r\tau),\qquad
 T=\frac{-Z}{1-r\tau}.
```
This is an affinely parametrized null geodesic. The [Ricci identity](null.md#2-the-affine-coordinate) gives
```math
 \mathrm{Ric}(T,T)=\frac{1}{2(1-r\tau)^2},
 \qquad \mathrm{Ric}=-\tfrac12(g-dX^2-dY^2).
```
At a fixed point on the quotient the tangent depends on how many turns the ray has made. Its affine speed increases by a factor $`e^{rL_X}`$ each lap of length $`L_X`$ in the $X$ coordinate.

## 2. One mode and the large covers

At a zero of the sinusoid with negative slope, let $`b=\sqrt{a_q^2+b_q^2}>0`$, $`k=k_q`$, $`\lambda=\alpha q`$ and $`a=\alpha k b s^q`$. There $`Q=Q_x=Q_{YY}=0`$, $`Q_Y=-a`$, $`Q_{xY}=-\lambda a`$. The second component of $H$ vanishes, and the first gives $`a=r/(\lambda+r)`$. Thus solve
```math
 1+2\alpha^2-2r^2-\frac{2r}{\lambda+r}=0,\qquad
 s_*=\left(\frac{r}{(\lambda+r)\alpha k b}\right)^{1/q},
 \qquad t_*=\frac{2+2r/\alpha}{s_*}.
```
The left side decreases strictly from a positive value at $`r=\alpha`$ to a negative one at $`\sqrt{\alpha^2+1/2}`$. This proves existence at every finite boost allowed by the mode, including every rung of the [fixed Pell model](pell.md#2-one-fixed-model-with-unbounded-orders).

On the large winning covers in the [degree table](degree.md), take only the $q=2$ input with fixed $b$. As the budget $D$ increases, $`\alpha\sim 5\sqrt2 D/96`$ by the last row. Then
```math
 r/\alpha\longrightarrow 1,\qquad
 \alpha s_*\longrightarrow (6b)^{-1/2},\qquad
 t_*/\alpha\longrightarrow 4\sqrt{6b}.
```
The affine interval $1/r$ for the stated normalization $`dX/d\tau=-1`$ initially scales as $1/D$. The starting $`t_*`$ grows with $D$, so this does **not** place an upper bound on the central observer's duration in the [joint budget experiment](joint_budget.md).

## 3. The observer launched from the central torus

For one mode there is a stronger statement. **The actual unit observer launched normally at a negative-slope node reaches this divergence in finite proper time.** The conclusion also holds for a finite mixture when all occupied sinusoids vanish at the same $Y$ with negative slopes. Choose that node as $Y=0$ and denote the sinusoids by $`f_q`$.

Use the [free-fall equations](phase.md#2-the-geodesic-and-the-proper-time-powers) with $`u=e^{-\alpha X}s`$, $`v=e^{\alpha X}t`$, $`w=\dot u`$, where dot means proper-time derivative. Launch at $u=v=X=Y=0$, $w=1$, $`\dot v=1/2`$, $`\dot X=\dot Y=0`$. By reflection symmetry $Y=0$ persists. Put $`P=\dot X`$ and
```math
 j_q=-\alpha f_q'(0)s^q,\qquad j=\sum_q j_q,\qquad m=\sum_q q j_q .
```
Here $`j=-Q_Y`$ on the node. In the cover metric the $du^2$ coefficient there is $-v^2/2$ and the $`du\,dX`$ cross term is $`2A\,du\,dX`$ with $`A=j/(\alpha u)`$. Thus
```math
 \dot w=vw^2/2,\quad
 \dot P=-w^2\partial_u A-vw^2 A/2,\quad
 2w\dot v=1+P^2-v^2w^2/2+2w A P ,
```
where $`\partial_u`$ holds $X$ fixed. The Killing field is $`Z=\partial_X-\alpha u\partial_u+\alpha v\partial_v`$ in these coordinates, and $g(Z,T)=0$ at launch and thereafter.

Once $u>0$, use $`\xi=\log u`$ as time and set
```math
 z=-\alpha u P/w,\qquad c=uv/2-1,\qquad D=\alpha^2(u/w)^2 .
```
Primes now mean differentiation in $`\xi`$. The Killing integral multiplied by $`\alpha u/w`$, after using normalization, gives
```math
 D=2(z-j)-z^2+2\alpha^2(1-c^2)
   =1+2\alpha^2-2j-(z-1)^2-2\alpha^2 c^2 .
```
The three geodesic equations give
```math
 (\log s)'=1-z,\qquad z'=m-c(z-j),\qquad D'=-2cD,\qquad
 2\alpha^2 c'=D+(z-1)(z-j).
```
For example $`2c'=1-c^2+(D+z^2-2jz)/(2\alpha^2)`$ before using the integral.

Since $D>0$ and every $`j_q>0`$, the constraint bounds $s,z,c,D$ above in magnitude. At every finite $`\xi`$ after launch, $D$ and $s$ stay positive by their logarithmic equations. The solution therefore continues to all increasing $`\xi`$. Indeed $`u=e^\xi`$, $`w=\alpha u/\sqrt D`$, $v=2(c+1)/u$ and $`X=(\log s-\xi)/\alpha`$ reconstruct the original variables without a finite-$`\xi`$ singularity.

The key monotone quantity is
```math
 \mathcal L=2\alpha^2 c+\log s-\sum_q j_q/q,\qquad
 \mathcal L'=D+(z-1)^2.
```
It is bounded above and prevents $s$ from tending to zero, since $`\mathcal L`$ stays above its value at any fixed positive $u$ thereafter. Both nonnegative terms in its derivative have finite integral and bounded derivatives, hence tend to zero. Thus $`D\to0`$ and $`z\to1`$.

Every accumulation point belongs to a trajectory with $D=0$ and $z=1$ identically, by taking limits of time translates on fixed short intervals in the smooth reduced equations. Thus at each such point
```math
 c(1-j)=m,\qquad 2\alpha^2c^2=1+2\alpha^2-2j .
```
We must have $`j<1`$. Equality contradicts $m>0$, and $j>1$ would imply $`|c|\ge2j/(j-1)>2`$ while the second equation gives $`c^2<1`$. For $`0\lt j<1`$ the positive value $c=m/(1-j)$ increases strictly with $s$ from zero to infinity while the positive square root from the second equation decreases wherever real. The accumulation point is unique, so the trajectory converges. Write $`c_*>0`$ for the limit and $`r=\alpha c_*`$. The limiting $s,h,Y$ give exactly the orbit equations in section 1, since $`Q=Q_x=Q_{YY}=0`$, $`Q_{xY}=-\alpha m`$ and $`h=2+2c_*`$.

Finally $`d\tau/d\xi=\sqrt D/\alpha`$ has logarithmic derivative $`-c\to-c_*<0`$. Thus the proper-time endpoint $`\tau_*`$ is finite and $`\tau_*-\tau\sim\sqrt D/(\alpha c_*)`$ by taking the ratio of the tail integral and its integrand. Since $`P=-z/\sqrt D`$,
```math
 \boxed{\displaystyle
 \lim_{\tau\uparrow\tau_*}(\tau_*-\tau)^2\mathrm{Ric}(T,T)
 =\lim_{\tau\uparrow\tau_*}(\tau_*-\tau)^2\frac{1+z^2/D}{2}
 =\frac1{2r^2}.}
```
On this launch $`X\to-\infty`$ while $s$ and $t$ approach the finite orbit values. The limiting orbit locates the singular behavior of this observer. Its own null affine interval $1/r$ does not determine the proper time from the torus.

### Reversing the slope changes the outcome

For the same normal launch at a common node, now with **all slopes positive**, the observer has **infinite future proper time** for every fixed finite $`\alpha`$. Thus even for one sinusoid the two types of nodes give different answers. Finite-time divergence in a formal large-boost limit alone would miss this distinction.

Keep the reduced equations, but set $J=-j>0$, $p=-m/J$ and $W=1-z$. Then $p$ is the weighted mean of the occupied labels $q$ with positive weights $`-j_q`$. Write $n$ for their largest label. We have
```math
 \begin{aligned}
 J'&=p W J,& W'&=(p+c)J-c(W-1),\\
 2\alpha^2c'&=D+W^2-W-JW,& D'&=-2cD,\\
 W^2+2\alpha^2 c^2+D&=1+2\alpha^2+2J,&
 \mathcal L'&=D+W^2 .
 \end{aligned}
```

First, $`\mathcal L`$ prevents $s$ from approaching zero after any fixed positive $u$. As $`s\to\infty`$, the constraint bounds $`|c|+|W|`$ by $`O(\sqrt J)`$ and hence $`\mathcal L\sim J/n`$. Since $`\mathcal L'\le1+2\alpha^2+2J`$, the monotone quantity cannot diverge at finite $`\xi`$ by the linear growth bound. As before the reduced solution therefore exists for all increasing $`\xi`$.

In fact $`\mathcal L\to\infty`$. Otherwise the trajectory would be bounded with $s$ bounded away from zero, $`D\to0`$ and $`W\to0`$ by the same integral argument as above. At every accumulation point $W'=0$ would give $c=-pJ/(1+J)$ uniformly below zero, contradicting $D'=-2cD$ and $`D\to0`$. Thus $`J\to\infty`$.

To decide proper time, it is essential to control cancellations. All following estimates are for large $J$ at fixed parameters. Differentiating and using $`|c|+|W|=O(\sqrt J)`$ gives
```math
 (W c/J)'=c^2-W^2/(2\alpha^2)+O(\sqrt J).
```
Consequently $`F=\mathcal L+\alpha^2Wc/J\sim J/n`$ satisfies
```math
 F'=J+D/2+O(\sqrt J).
```
In particular $`F'\ge(n/2)F`$ eventually, so every negative power of $J$ is integrable in $`\xi`$ on the tail.

For the second cancellation take $`\delta=1/n`$. From the polynomial weights $`p=n+O(J^{-\delta})`$. Direct differentiation yields
```math
 \begin{aligned}
 (W/J)' &= p+c-(cW+nW^2)/J + O(J^{-\delta}),\\
 (W^2/J^2)' &=2Wc/J+O(J^{-1/2}),\\
 (Wc/J^2)' &=(c^2-W^2/(2\alpha^2))/J+O(J^{-1/2}).
 \end{aligned}
```
Use the constraint to replace $W^2/J$ by
$`1-D/(2J)-\alpha^2(Wc/J^2)'+O(J^{-1/2})`$. With
```math
 B_0=W/J+W^2/(2J^2)-n\alpha^2 Wc/J^2
```
we obtain
```math
 c=B_0'-nD/(2J)+O(J^{-\delta}),\qquad
 (\log D+2B_0)'=nD/J+O(J^{-\delta}).
```
Since $`B_0\to0`$ and the error is absolutely integrable, $`\log D`$ is bounded below on the tail. Thus $`\int^\infty\sqrt D\,d\xi/\alpha=\infty`$ as asserted. This proves future completeness for this observer only. The negative-slope launch already proves incompleteness of the same single-mode spacetime.

### Time reversal and what the divergence measures

Replace $(s,t)$ by $(-s,-t)$. In the [metric formula](pell.md#1-the-mass-term-in-the-mode-equation) this sends $C(s,Y)$ to $-C(-s,Y)$, and reversing the tangent restores the normal launch. Thus the past fall is determined by multiplying each coefficient by $(-1)^q$. Each pure odd-$`q`$ nodal launch has one complete and one incomplete time direction. For even $q$ the positive-slope launch is complete both ways and the negative-slope launch has finite proper time both ways. All the fixed Pell weights are odd.

Even the *rate* of tidal divergence carries information. For the single negative-slope mode suppose we know the boost and can read $`I=\lim_{\tau\uparrow\tau_*}(\tau_*-\tau)^2\mathrm{Ric}(T,T)`$. Recover
```math
 r=(2I)^{-1/2},\qquad a=(1+2\alpha^2-2r^2)/2,\qquad
 q=\frac{r(1-a)}{\alpha a}
```
directly from section 2. The amplitude cancels. At $`\alpha=1`$ we have $`r=\sqrt{3/2}+O(q^{-1})`$, hence
```math
 I=\frac13+\frac{2\sqrt{3/2}}{9q}+O(q^{-2}).
```
Adjacent Pell weights have ratio tending to $`3+2\sqrt2`$. The gap in this ideal endpoint measurement thus shrinks in proportion to $1/q$. This uses the asymptotic limit at unbounded tides. It gives no finite-precision protocol for taking a measurement at the endpoint.

For a mixture the trace can imitate a single mode. [A second component](stretch.md) tests purity for common negative slopes.

### The large-boost limit reverses the impression

For a pure $q=2$ sine with coefficient $`b\ne0`$, use the [joint-budget scaling](joint_budget.md#1-uniform-control-for-the-two-earliest-powers), writing $`\sigma=\alpha\tau`$, $`\mathcal X=\alpha X`$, $`\mathcal U=\alpha u`$, $`\mathcal V=\alpha v`$. At $`1/\alpha=0`$ the nodal metric has zero $`d\mathcal U^2`$ coefficient and the angular one-form has $X$ component $`-2b\mathcal U e^{2\mathcal X}`$. Consequently $`\mathcal U=\sigma`$ and
```math
 \frac{d^2\mathcal X}{d\sigma^2}=2b e^{2\mathcal X},\qquad
 \mathcal X(0)=\mathcal X'(0)=0 .
```
The solution is $`-\log\cos(\sqrt{2b}\,\sigma)`$ for $b>0$ and $`-\log\cosh(\sqrt{2|b|}\,\sigma)`$ for $`b<0`$. Normalization recovers $`\mathcal V`$ by a smooth quadrature wherever these solutions are finite. The scaled equations depend smoothly on $`1/\alpha`$ there, so the finite-boost trajectories converge in position and velocity on each compact time interval before a limiting singularity.

* For $b>0$ the limiting trajectory diverges at $`\sigma_0=\pi/(2\sqrt{2b})`$. At each finite boost the observer is future complete, yet $`\sup_{0\le\tau\le\sigma_0/\alpha}|\dot X|\to\infty`$. Indeed choose a fixed $`\sigma<\sigma_0`$ with limiting speed above any desired bound and use convergence there, since $`\dot X=d\mathcal X/d\sigma`$.
* For $`b<0`$ the limiting trajectory exists for all positive scaled times. Every finite boost has a finite proper-time endpoint, but $`\alpha\tau_*\to\infty`$ by convergence on arbitrary fixed scaled intervals. In particular $`D_{\rm sheets}\tau_*\to\infty`$ along the large winning covers for a fixed coefficient. Their null affine interval from section 2 and the normal observer's lifetime have different scales.

Thus taking the large-boost limit before testing completeness gives the wrong answer for **both** signs in this experiment.

## 4. Why massive observers can fall into it

This alternative construction starts near the orbit and allows a different launch. It works at **any** zero of $H$ with $V>0$, including a degenerate zero. Write $`\xi=X_0-X`$ and $y=(x,h,Y)$. Let $W=(-1,y')$ in coordinates $(X,y)$, with prime denoting $`d/d\xi`$, and put
```math
 \phi=\Gamma^X(W,W),\qquad
 y''=-\Gamma^y(W,W)-\phi y'.
```
These smooth autonomous equations give $`\nabla_W W=-\phi W`$. The orbit from section 1 is a fixed point of the system for $(y,y')$ with $`\phi=r`$. Its squared speed $N=g(W,W)$ satisfies
```math
 N'=-2\phi N,\qquad N_*=0,\qquad (\partial_h N)_*=-2\alpha r\ne0 .
```
Consequently for the linearized matrix $A$, the nonzero row $`dN_*`$ is a left eigenvector for $-2r$. It vanishes on every generalized eigenspace other than the one for $-2r$. There is therefore a decaying direction with $`dN_*<0`$.

Here is the local existence argument to include possible zero or imaginary eigenvalues. Center the variables at the fixed point, writing $z'=Az+f(z)$ with $`f=O(|z|^2)`$. Pick $`0<\eta\lt r`$ with no eigenvalue on $`\Re z=-\eta`$. Let $P$ project spectrally onto the space of real parts below $`-\eta`$, and $R=I-P$. For small $`b_0`$ in the range of $P$ solve
```math
 z(\xi)=e^{A\xi} b_0
 +\int_0^\xi e^{A(\xi-u)}P f(z(u))\,du
 -\int_\xi^\infty e^{A(\xi-u)}R f(z(u))\,du .
```
In the norm $`\sup_{\xi\ge0} e^{\eta\xi}|z(\xi)|`$ the two integral operators acting on $f$ are bounded. Indeed $`e^{(A+\eta I)v}P`$ decays exponentially for $`v\ge0`$ and $`e^{(A+\eta I)v}R`$ for $`v\le0`$, by Jordan form. On a small ball the Lipschitz constant of $f$ is proportional to its radius. A ball of radius a sufficiently large constant times $`|b_0|`$ therefore maps into itself by contraction. Differentiating the fixed point gives the ODE, and $`z(0)=b_0+O(|b_0|^2)`$. Choose $`b_0`$ along the direction above. Then $`N(0)<0`$ and $N$ stays negative.

For proper time let $`a=d\xi/d\tau=(-N)^{-1/2}`$. Then $`a'=\phi a`$ and $T=aW$ is the unit geodesic tangent. Since $`\phi-r=O(e^{-\eta\xi})`$, $`a\sim c e^{r\xi}`$ for some $c>0$, so $`\tau_*-\tau=\int_\xi^\infty a^{-1}\,du\sim1/(ra)`$. Hence
```math
 \boxed{\quad
 \lim_{\tau\uparrow\tau_*}(\tau_*-\tau)^2\mathrm{Ric}(T,T)
 =\lim_{\tau\uparrow\tau_*}(\tau_*-\tau)^2
 \frac{1+a^2(1+(Y')^2)}2
 =\frac1{2r^2}.\quad}
```
These are specially selected nearby initial data. No open basin of attraction has been assumed or proved.

## 5. A winding argument for mixtures

Assume $`\nabla V\ne0`$ wherever $V=0$. We show that $H$ has a zero in $V>0$. The field extends continuously to $V=0$ as the inward gradient $`\nabla V`$. At the left end $`x\to-\infty`$ it converges uniformly to $`(\sqrt{2(1+2\alpha^2)},0)`$.

**Right edge.** Translate the phase of the highest occupied mode and write $`A=A_0 e^{\lambda x}`$, $`A_0>0`$, $`\lambda=\alpha q_{\max}`$, $`k=k_{q_{\max}}`$. As $`x\to+\infty`$ we have uniformly
```math
 Q/A=\sin(kY)+o(1),\quad Q_Y/A=k\cos(kY)+o(1),
 \quad Q_x/A=\lambda\sin(kY)+o(1).
```
The analogous derivative estimates hold at every fixed order by finiteness. For large $x$, $V$ is positive except near the negative-slope nodes of the leading sinusoid. Indeed away from all nodes $Q^2$ dominates, and near positive-slope nodes $`Q_Y`$ is positive. In a small fixed neighborhood of each negative-slope node $`Q_Y\le-cA`$ for some $c>0$. Here $Q$ crosses zero once with $`V<0`$ there. Where $`V\ge0`$ in that neighborhood, $`|Q|\ge c_1\sqrt A`$, and
```math
 V_Y=Q Q_Y+2Q_{YY}
```
has sign opposite to $Q$ because $`Q_{YY}=O(A)`$. Thus each such node contributes exactly one gap with two transverse endpoints. Along each remaining interval in the direction of increasing $Y$, the initial endpoint has $`V_Y>0`$ and the final one $`V_Y<0`$.

On this whole right edge with $`V\ge0`$, $H$ avoids the closed negative horizontal ray including the origin. To see uniformity, take any sequence with $`x\to+\infty`$ and pass to a limiting phase with sine $S$ and cosine $`C_0`$.

* For $`S\ne0`$, $H/A^2$ tends to $`(\lambda S^2+|S|k C_0,\ S k C_0-|S|\lambda S)`$. If the second entry is zero, the first is positive.
* For $`C_0=1`$, $`r\ge c_2(|Q|+\sqrt A)`$, $`1+Q_Y\ge c_3 A`$, $`Q_x=o(A)`$, $`Q_{xY}=O(A)`$. Thus $`2r(1+Q_Y)`$ dominates $`V_x=Q Q_x+2Q_{xY}`$ and the first component is positive.
* For $`C_0=-1`$, $`r=O(|Q|)`$, $`|Q|\ge c_1\sqrt A`$, $`Q_x=o(A)`$. The second component has the sign of $`Q Q_Y`$ and cannot vanish.

**A component joining both edges.** Cut at $`x=x_0`$ sufficiently negative and $x=R$ sufficiently positive. Let $D$ be the component of $`V\ge0`$ in this compact cylinder containing the whole left circle. It meets the right edge in at least one of the intervals just described. Otherwise extend $D$ to $`-\infty`$ on the left. Its only finite boundary has $V=0$, where $`Q_Y<0`$. But $`Q_Y`$ has mean zero and takes positive values on the left circles. It tends uniformly to zero at $`-\infty`$, so would attain a positive interior maximum. This contradicts $`\Delta Q_Y=Q_Y`$.

**Counting turns.** Orient the boundary with $D$ on the left. It is a finite union of piecewise smooth loops by regularity, compactness and transverse intersections. The total winding of the inward normal in the cylinder frame, taking the short turn at each convex corner, is at most zero. Indeed the embedding
```math
 (x,Y)\longmapsto e^x\big(\cos(2\pi Y/L),\sin(2\pi Y/L)\big)
```
gives a planar region with an outer boundary and at least one hole, the left circle. The tangent turns once positively on the outside and once negatively around each hole. Passing back to the cylinder frame preserves total turning, since the derivative is a positive scalar times a rotation through $`2\pi Y/L`$ times a fixed positive diagonal matrix. The total added rotation vanishes by $`\int_{\partial D}dY=0`$. The inward normal is a fixed quarter-turn of the tangent in the cylinder frame.

For completeness, the plane turning count follows by rounding corners locally by the short turn. For a smooth positively oriented simple plane loop $`\gamma`$ parametrized on $[0,1]$ starting at a leftmost point, the unit chord from $`\gamma(s)`$ to $`\gamma(t)`$ on $`0\le s\le t\le1`$ extends continuously to the tangent on the diagonal and the opposite initial tangent at $(0,1)$. It has a continuous angle lift on the triangle. On $s=0$ the chord points into the right half-plane, going from down to up through a half-turn. On $t=1$ with $s$ increasing the chords are the negatives of those on the first edge, giving another half-turn. The diagonal therefore gains $`2\pi`$. Reversing orientation reverses the sign.

Now compare $H$ with this inward normal. Along the left circle both wind zero times. On $V=0$ they agree in direction. Each interval on the right edge contributes **one turn less** for $H$. At its lower endpoint $H$ points upward in the sense $`H_Y>0`$, and at its upper endpoint $`H_Y<0`$. The normal turns through the leftward direction $(-1,0)$ at the two corners combined, while $H$ admits the continuous angle in $`(-\pi,\pi)`$ throughout the interval. Their angle changes differ by $`-2\pi`$. This proves that the total boundary winding of $H$ is strictly negative. A continuous nonvanishing field on $D$ has zero total boundary winding, as seen by summing the boundary turns of small triangles with a continuous angle on each. Hence there is an interior zero as claimed.

**Genericity.** Include the coefficient vector $p$ as a variable. At fixed $x,Y$, varying just one sine and cosine pair can vary $`(Q,Q_Y)`$ arbitrarily, since the corresponding matrix has determinant of magnitude $`k_q\alpha^2 e^{2\alpha qx}`$. Thus $V=0$ in the joint space is a smooth hypersurface. Its projection to $p$ has a critical point exactly when $`V_x=V_Y=0`$ there, by the tangent equation $dV=0$. [Sard's theorem](https://doi.org/10.1090/S0002-9904-1942-07811-6) applied in countably many charts makes the critical values a null set. This leaves exceptional mixtures with a singular zero level unresolved.

Here is also a direct justification in this dimension. On countably many small charts solve $V=0$ for one coefficient as a smooth function of $x,Y$ and the remaining coefficients. Fix the latter. The exceptional values of the solved coefficient are critical values of a smooth scalar function on a plane domain. Where its Hessian is nonzero, the critical set lies locally on a smooth curve by the implicit function theorem applied to one first derivative. On the curve the corresponding values have measure zero, since a smooth one-variable function maps its derivative-zero set to a null set. Indeed on compact subintervals cover that set by the open region where the derivative has magnitude less than any chosen positive bound and sum image lengths. Where gradient and Hessian both vanish, subdivide a compact rectangle into squares of side $d$. On each square meeting that set the function varies by $O(d^3)$ by Taylor expansion. The total image length is $O(d)$ and tends to zero. Exhaust the charts by compact boxes so the projected critical sets are measurable, then apply Fubini.

Run `python3 -I -B metric/check_escape.py` for [exact algebraic checks](check_escape.py) and [output](escape_results.txt). These check the metric reduction, orbit identities and sample parameters. The existence and winding arguments are analytic.
