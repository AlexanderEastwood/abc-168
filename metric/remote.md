# A signal from outside the observer's initial neighborhood

Can the [expansion test](tilt.md) reveal the hidden setting to someone **outside** the region where the expansion was changed? Yes. A smooth shear pulse starts on a separate arc of the third spatial circle. Before the signal arrives the observer sees exactly the original history. After arrival, two components of the Ricci residual at one event recover the entire angle modulo the target symmetry. The initial setting and its velocity are unchanged everywhere.

This is a short-distance, short-time theorem in the supplied classical Einstein model. It gives a nonzero separation for sufficiently small finite scales, with an explicit leading signal. It requires known initial geometry, a calibrated pulse and a labelled observation frame. It makes no claim about sensitivity at macroscopic distance.

## 1. The experiment

In [the torus geometry](torus.md) take an initial slice with $r=a^{-2}$ and $f>0$. Use initial proper distance $`Z=\sqrt f\,z`$ along the third circle. Write the two-dimensional base metric in conformal coordinates $(t,Z)$ with $t=0$ initially and unit lapse there. This differs from Gaussian coordinates away from the initial slice. Equivalently the two null coordinates are set by their intersections with the labelled initial slice. For the full metric use

```math
g=b+h_{ij}\,dx^i dx^j,\quad
b=e^{2A}(-dt^2+dZ^2),\quad (x^1,x^2)=(x,y).
```

Here $h$ is the positive two-by-two spatial block and $A,h$ depend on $t,Z$.

Let $p$ be a fixed nonnegative nonzero smooth function compactly supported in $(1,2)$. For a small scale $`\delta>0`$ put $`\epsilon(Z)=\epsilon_0 p(Z/\delta)`$, extending by zero on the rest of the circle. Take the constraint data of [section 1 of the expansion test](tilt.md#1-a-constraint-preserving-change), so

```math
A(0,Z)=0,\quad
A_t(0,Z)=\frac{\kappa\rho-H^2+\epsilon(Z)^2}{2H},\qquad
h(0,Z)=a^2 I,\quad
h_t(0,Z)=2a^2(HI+\epsilon(Z)D),\qquad
D=\mathrm{diag}(1,-1).
```

The observer stays at $Z=0$ with fixed $x,y$. This is a specified timelike curve, with no assumption of zero acceleration. The target profile has the same angle $`\theta`$ everywhere. In rotated coordinates $`(X,Y)^\top=R_\theta(x,y)^\top`$ it evolves as

```math
\Phi=(\cos\chi\,e^{i\sqrt2 X},\sin\chi\,e^{i\sqrt2 Y},0),\qquad
\chi(0,Z)=\pi/4,\qquad \chi_t(0,Z)=0 .
```

This ansatz respects the original windings. Continuous $`\theta`$ can be used for the analysis on a local chart or the universal cover. The compact examples use only the allowed angles.

No signal from the pulse can reach the observer for $`0\le t\le\delta`$, since the base light speed is one and $`\delta`$ is small relative to the circle size. We will read the signal at $`t=\delta\tau_*`$ with fixed $`\tau_*>2`$.

## 2. The reduced evolution and its validity

The two angular translations are accompanied by target phase rotations. Simultaneous reflection of $x,y$ with complex conjugation forces the complex amplitudes at $x=y=0$ to be real and forbids mixed base-angular metric terms. Reflection of the fifth target coordinate keeps that coordinate zero. These are symmetries of the [reduced Hopf action](winding.md). At $x=y=0$ the only tangent component of the setting equation fixed by the reflections is the $`\chi`$ direction. Translations give the equation everywhere. Thus it suffices to impose that scalar equation and the block Einstein equations.

Write $`Q=d\chi^2+P_{ij}dx^i dx^j`$, where

```math
P=R_\theta^\top\mathrm{diag}(2\cos^2\chi,2\sin^2\chi)R_\theta,\qquad
s=\mathrm{tr}(h^{-1}P),\quad C=\sigma+\gamma s,\quad
U=\tfrac{\sigma}{2}s+\tfrac{\gamma}{2}\det(h^{-1}P).
```

The matter Lagrangian is $`-C|\nabla_b\chi|^2/2-U`$, since $`d\chi^2`$ has rank at most one. Put $`V=\sqrt{\det h}`$. In conformal coordinates the scalar equation reads

```math
\partial_t(VC\chi_t)-\partial_Z(VC\chi_Z)
=\tfrac12 V C_\chi(\chi_t^2-\chi_Z^2)-e^{2A}V U_\chi .
```

Here $`C_\chi,U_\chi`$ are partial derivatives holding $h$ fixed. In particular $C>0$ and the principal wave speed is one.

For completeness let $`E=\mathrm{Ric}-\mathcal E(g,Q)`$ with the [specified source](tilt.md#3-two-numbers-from-gravity). Solve $`E_{ij}=0`$ and $`b^{ab}E_{ab}=0`$, using base indices $a,b$ and angular indices $i,j$. The Christoffel formulas give

```math
\begin{aligned}
\mathrm{Ric}_{ab}
 &=\mathrm{Ric}(b)_{ab}
 -\tfrac12\mathrm{tr}(h^{-1}\nabla^b_a\partial_b h)
 +\tfrac14\mathrm{tr}(h^{-1}\partial_a h\,h^{-1}\partial_b h),\\
\mathrm{Ric}_{ij}
 &=-\tfrac12\Delta_b h_{ij}
 -\tfrac14 b^{ab}\mathrm{tr}(h^{-1}\partial_a h)\,\partial_b h_{ij}
 +\tfrac12 b^{ab}(\partial_a h\,h^{-1}\partial_b h)_{ij}.
\end{aligned}
```

In the first line the superscript on the connection denotes the base metric. Here $`\Delta_b=e^{-2A}(-\partial_t^2+\partial_Z^2)`$ on a scalar and $`\mathrm{Ric}(b)_{ab}=-b_{ab}\Delta_b A`$. Thus the angular equations solve for the wave operator on $h$ and the trace equation then solves for the wave operator on $A$. All sources are smooth in the fields and their first derivatives near the initial values. Mixed components vanish.

The remaining equations propagate. The solved equations give $`\mathrm{tr}_g E=0`$. By the scalar equation and the contracted Bianchi identity, $E$ is divergence-free. In base null coordinates $u=t-Z,v=t+Z$ only $`E_{uu},E_{vv}`$ can remain. In the divergence formula the metric-derivative term $`E^{\alpha\beta}\partial_\nu g_{\alpha\beta}`$ vanishes, so

```math
\partial_v(V E_{uu})=\partial_u(V E_{vv})=0.
```

Both vanish initially by the constraints. This proves the full equations, which lift by the [Hopf reduction](winding.md#1-the-consistent-four-dimensional-space-of-settings).

## 3. The travelling response

Set $`\tau=t/\delta,\ \zeta=Z/\delta`$. Define

```math
F(\tau,\zeta)=\tfrac12\int_{\zeta-\tau}^{\zeta+\tau}p(u)\,du,\qquad
G(\tau,\zeta)=\tfrac18\int_{\zeta-\tau}^{\zeta+\tau}
[\tau^2-(\zeta-u)^2]p(u)\,du .
```

For $`\Box=\partial_\tau^2-\partial_\zeta^2`$, direct differentiation gives $`\Box F=0`$ with $`F(0)=0,F_\tau(0)=p`$, and $`\Box G=F`$ with zero displacement and velocity.

Here is why a controlled expansion exists despite the short pulse. In physical coordinates the preceding system has form $`(\partial_t^2-\partial_Z^2)Y=\mathcal S(Y,\partial Y)`$ for the tuple $`Y=(A,h,\chi)`$. Set $`Y=Y_0+\delta W`$ using the constant initial values. The scaled system becomes

```math
\Box W=\delta\,\mathcal S(Y_0+\delta W,\partial_{\tau,\zeta} W),
```

with zero initial displacement and smooth bounded scaled velocities independent of $`\delta`$. On any fixed bounded time interval in scaled coordinates the free solution stays bounded with its first derivatives. The one-dimensional retarded integral for the source bounds the solution and its first derivatives by a fixed interval-dependent constant times the source supremum norm. Therefore on a fixed $C^1$ ball around the free solution the integral equation is a contraction for small $`\delta`$. One may work on the real line, since the initial segment influencing the observation is shorter than the circle. Differentiation in the parameters $`\delta,\theta,\epsilon_0`$ gives smooth dependence by the same contraction estimate for the linearization. Smoothness in spacetime follows by differentiating the wave equation and the integral formula successively. All estimates below are uniform for bounded $`\epsilon_0`$ and include one $`\theta`$ derivative.

The free solution gives $`A=O(\delta)`$ and

```math
h=a^2 I+2\delta a^2(H\tau I+\epsilon_0 D F)+O(\delta^2).
```

The scalar begins at $`\chi=\pi/4`$. At this value and $h=a^2 I$ one has $`U_\chi=0`$, so the terms in $`\chi-\pi/4`$ of orders one and two vanish. To get the first nonzero term, note that $`\det P=\sin^2(2\chi)`$ is stationary there and

```math
U_\chi\big|_{\chi=\pi/4}
=\sigma\left[(R_\theta h^{-1}R_\theta^\top)_{22}
 -(R_\theta h^{-1}R_\theta^\top)_{11}\right]
=4\delta r\sigma\epsilon_0 F\cos 2\theta+O(\delta^2).
```

At order three the terms involving coefficients times derivatives of $`\chi`$ contribute only the constant-coefficient principal part. The scalar equation gives

```math
\chi-\pi/4=-\delta^3 c\,\epsilon_0\cos 2\theta\,G
 +O(|\epsilon_0|\delta^4),\qquad
c=\frac{4r\sigma}{\sigma+2\gamma r}.
```

The remainder gains the factor $`|\epsilon_0|`$ because the zero-amplitude solution has $`\chi\equiv\pi/4`$ for all $`\delta`$, and the parameter derivative of the fourth-order remainder is uniformly bounded. This estimate holds also for first derivatives in scaled coordinates. Thus physical derivatives of $`\chi`$ are $`O(|\epsilon_0|\delta^2)`$. The strict observer condition holds for the normal observer at small scale.

## 4. Reading the answer outside the initial support

At the observer define the Ricci residual $`\mathcal Z=\mathrm{Ric}(g)-\mathcal E(g,Q_0)`$ for $`Q_0=dx^2+dy^2`$. Its evaluation requires only the metric, curvature, known constants and initial spatial axes. In $`Q-Q_0`$ the base part $`d\chi^2`$ is $`O(\epsilon_0^2\delta^4)`$. The leading angular part is trace-free at the initial isotropic $h$ and equals

```math
P-I=2(\chi-\pi/4)R_\theta^\top\mathrm{diag}(-1,1)R_\theta
    +O((\chi-\pi/4)^2).
```

As in the [initial derivative test](tilt.md#3-two-numbers-from-gravity), the linearization of the angular Ricci source on this trace-free change is just $`\kappa\sigma`$ times the change. Hence for $`0<|\epsilon_0|`$ in the chosen bounded range,

```math
\frac{(\mathcal Z_{xx},\mathcal Z_{xy})(\delta\tau_*,0)}
{\kappa\sigma c\,\epsilon_0\delta^3 G(\tau_*,0)}
=(1+\cos 4\theta,-\sin 4\theta)+O_{C^1(\theta)}(\delta).
```

The denominator is nonzero since the whole pulse lies strictly inside the past cone. In fact the same result holds for any fixed observation with $G>0$.

The leading pair parametrizes a unit circle once as $`\theta`$ varies modulo $`\pi/2`$. The exact metric response has this period by the target symmetry. The shorter angular arc has length at most $`\pi/2`$ times its chord. The derivative bound on the error therefore makes the exact normalized pair injective for sufficiently small $`\delta`$, with separation at least half the corresponding unit-circle chord. This is an exact finite-parameter conclusion. The leading circle formula alone gives only an approximate inverse.

The raw readout weakens like $`|\epsilon_0|\delta^3`$. Keeping the amplitude fixed as the pulse narrows can produce large curvature from its spatial gradients. One can instead choose $`\epsilon_0=\delta^2`$ in fixed units. The scaled solution minus the homogeneous one is then $`O(\delta^3)`$ with two scaled derivatives, by smooth parameter dependence. Its physical first and second derivatives differ by $`O(\delta^2)`$ and $`O(\delta)`$, respectively, so the curvature perturbation tends to zero as well. The orientation signal now scales as $`\delta^5`$. This gain in control costs precision.

[A frame-independent alternative](scalar.md) needs the metric, Ricci and its first derivative. [One calibrated directional reading](gap.md) separates the global classes. [One gauge band](angle.md) determines the labelled angle without knowing the amplitude.

## 5. Reproduction

Run `python3 -I -B metric/check_remote.py`. The [script](check_remote.py) checks the Ricci reduction against direct differentiation, the propagation kernel and the limiting angular response using rational arithmetic. See the [recorded output](remote_results.txt). The finite-parameter conclusion uses the estimates above. The script does not simulate an Einstein spacetime numerically.
