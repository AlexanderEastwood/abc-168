# The lifetime of the falling clock detects a weak wave

The [leading tidal divergence](escape.md#time-reversal-and-what-the-divergence-measures) at a negative-slope node determines a single wave's label but loses its amplitude. Can the clock's elapsed time see that missing number?

**Yes, at both ends of the amplitude range.** A very weak wave shortens the fall by a fractional power of its amplitude. The power is the reciprocal of the label. At the opposite end, a strong wave gives a short lifetime governed by the same power. The two constants come from different limiting light rays.

For mixtures see [which frequencies a lifetime can miss](lifetail.md).

## 1. Experiment and result

Use the full [fixed Pell model](pell.md#2-one-fixed-model-with-unbounded-orders) and the unit normal launch at the negative-slope node of a single wave. Write
```math
 C(s,Y)=-\frac{A}{k}s^{q-1}\sin(kY),\qquad k=\sqrt{q^2-1},\qquad A>0 .
```
Thus $j(s)=A s^q$ in the [nodal equations](escape.md#3-the-observer-launched-from-the-central-torus). Fix the initial $`\dot u=1`$, since changing that normalization can imitate a change of amplitude. Use the same prescribed metric, its global extension and the same qualifications about causality as there. The positive labels here start at $q=3$.

Let $`\tau_*(A)`$ be the proper time from launch to the singular end. For every fixed allowed $q$ there are strictly positive numbers $`C_q,L_q`$ such that
```math
 \begin{aligned}
 \tau_*(A)&=\pi\sqrt2-C_q A^{1/q}+o(A^{1/q}),&
 \tau_*'(A)&\sim-\frac{C_q}q A^{1/q-1} &&(A\downarrow0),\\
 \tau_*(A)&=L_q A^{-1/q}+O(A^{-3/q}),&
 \tau_*'(A)&\sim-\frac{L_q}q A^{-1/q-1} &&(A\to\infty).
 \end{aligned}
```
Here $`\pi\sqrt2`$ is the time to the edge of the specified coordinate chart on the wave-free trajectory. There is **no** singular Ricci divergence on that zero-wave trajectory. The approach to this time is singular in the amplitude parameter. The exponents of the first correction are $`1/3,1/17,1/99,\ldots`$. No uniform threshold over $q$ is claimed.

The lifetime is smooth at each positive amplitude. Indeed one can use the stable orbit and late-section integration argument of [the matched-lifetimes construction](impostor.md#2-a-scaling-that-matches-actual-lifetimes), centered at any such fall. The large-amplitude formula and its derivative follow directly there by differentiating $`a\,\mathcal T(0,a^2)`$ at $`a=A^{-1/q}\to0`$. In particular the lifetime decreases strictly on some interval near zero and some interval near infinity. This does not establish monotonicity in between.

## 2. Why the small-amplitude limit needs a different light ray

Set $h=A^{1/q}$ and $r=h u$. Use prime for differentiation in $`\log r`$ and put
```math
 X=\log(s/u),\quad j=r^q\exp(qX),\quad
 z=-X',\quad \delta=z-j,\quad c=uv/2-1,\quad
 p=\frac{u}{8h\dot u}.
```
Here the dot uses physical proper time. Thus $`d\tau/d\log r=8hp`$. The [exact equations](escape.md#3-the-observer-launched-from-the-central-torus) give
```math
 \begin{aligned}
 X'&=-z, & \delta'&=qjz-c\delta, & p'&=-cp,\\
 c'&=1-c^2+(\delta-jz)/2,\qquad&
 (8hp)^2&=2\delta-z^2+2(1-c^2).
 \end{aligned}
```
Equivalently $`2c'=(8hp)^2+\delta(z-1)`$. With the wave turned off the corresponding functions are
```math
 c_b=\frac{r^2-8h^2}{r^2+8h^2},\qquad
 p_b=\frac{r}{r^2+8h^2},\qquad X=\delta=0.
```
Indeed $`c_b'=1-c_b^2`$ and $`p_b'=-c_b p_b`$, with the prescribed initial normalization. The integral of $`8h p_b`$ over $`d\log r`$ is $`\pi\sqrt2`$. Therefore
```math
 \tau_*(A)=\pi\sqrt2+8h I(h),\qquad
 I(h)=\int_0^\infty(p-p_b)\,\frac{dr}{r}.
```
At $h=0$ the constraint becomes null. At the incoming end $`r\downarrow0`$ this limiting trajectory has $`c\to+1`$ and $`rp\to1`$, since $`c_b=1`$, $`p_b=1/r`$ at $h=0$. The strong-wave limit instead starts with $`c\to-1`$. The incoming conditions and the integral limit at this singular change of parameters require justification.

## 3. Uniform control at the incoming end

Let $`b=c-c_b`$. For a small fixed $`r_0>0`$ the following integral equations on $`0\lt r\le r_0`$ include $h=0$. Write $`K_h(r,t)=p_b(r)/p_b(t)`$.
```math
 \begin{aligned}
 X(r)&=-\int_0^r z(t)\,\frac{dt}{t},\\
 \delta(r)&=\int_0^r K_h(r,t)\big(qjz-b\delta\big)(t)\,\frac{dt}{t},\\
 b(r)&=\int_0^r K_h(r,t)^2\left((\delta-jz)/2-b^2\right)(t)\,\frac{dt}{t},\\
 p(r)&=p_b(r)\exp\left(-\int_0^r b(t)\,\frac{dt}{t}\right).
 \end{aligned}
```
For $h>0$ these follow by integrating the differential equations. The homogeneous terms vanish. In fact at fixed $h>0$, the smooth launch has $X(0)=0$, $`\dot X(0)=0`$, $`\dot u(0)=1`$, $`\dot v(0)=1/2`$, so $`\delta=o(r)`$, $b=o(r^2)$ and $`p/p_b\to1`$. Conversely the solutions of the integral equations obey these initial conditions. For $h>0$ they reconstruct the original geodesic by setting $u=r/h$, $v=2(c+1)/u$ and integrating $8hp$ in $`\log r`$. The constraint propagates since $`2\delta-z^2+2(1-c^2)`$ has logarithmic derivative $-2c$ wherever positive and its leading ratio to $(8hp)^2$ is one.

Here are the bounds establishing existence and convergence:
```math
 X=O(r^q),\qquad \delta,b=O(r^{2q}),\qquad
 p-p_b=O(r^{2q-1}).
```
They are uniform for $`h\ge0`$. The first three integral operators give a contraction on a ball for the weighted suprema of $`X/r^q,\delta/r^{2q},b/r^{2q}`$. Indeed $`K_h(r,t)\le r/t`$, so on a ball of radius $B$ the first two output norms are bounded by $1/q+o(1)$ and $q/(2q-1)+o(1)$ as $`r_0\to0`$. The third is bounded by $(B+1)/(2(2q-2))+o(1)$. Fix $B=4$. For differences on the same ball all Lipschitz constants tend to zero except the direct $`\delta`$ term in the third equation, bounded by $`1/(2(2q-2))<1`$. These estimates follow using $j=r^q(1+O(r^q))$ and a variation $O(r^{2q})$ of $j$ per unit change in the weighted norm. The last bound uses $`p_b\le 1/r`$.

At fixed $r>0$ the solutions converge to the $h=0$ solution, and their derivatives under $`h\partial_h`$ tend to zero. To see this, the kernels converge pointwise, their logarithmic parameter derivatives tend to zero for fixed $r,t>0$ and satisfy $`|h\partial_h K_h|\le2K_h`$. Dominated convergence at every finite iteration from zero and the uniform geometric remainder prove the first claim. For the derivative, at $h>0$ differentiate the fixed point equations. This is valid in the weighted norm by the contraction and the kernel bounds, also valid with fixed constants for two logarithmic derivatives since $`h\partial_h\log K_h`$ is a difference of two terms of the form $16h^2/(t^2+8h^2)$ with bounded logarithmic derivatives. The resulting linear operator on the derivatives has the same strict contraction bound. Its source, from differentiated kernels, is uniformly bounded in that norm and tends to zero pointwise. Iterating this linear equation proves the derivative claim. In particular $`h\partial_h(p-p_b)=O(r^{2q-1})`$ uniformly by the last integral formula. The constraint at $h=0$ follows by taking the pointwise limit.

## 4. The limiting orbit and the sign of the correction

In this section use $h=0$. At $`r\downarrow0`$ the integral equations with $`K_0=t/r`$ give
```math
 j\sim r^q,\qquad \delta\sim\frac{q}{2q+1}r^{2q},\qquad
 c-1\sim-\frac{1}{4(2q+1)}r^{2q}.
```
Since $`\delta'=(qj-c)\delta+qj^2`$, we have $`\delta>0`$. We claim
```math
 c-1+\delta/4>0,\qquad 3/4\lt c\le\sqrt{3/2}.
```
The first expression starts positive. At any first zero its derivative times $`4/\delta`$ equals $`2(z-1)+qjz/\delta-c`$. There $`c<1`$. If $z>3/2$ the derivative is positive. Otherwise $`\delta\le z^2/2`$ by the constraint once $`|c|\le1`$, so $`jz/\delta=z^2/\delta-z\ge2-z`$ and again the derivative is positive. To justify the range simultaneously, at a first contact $c=3/4$ with the first expression nonnegative we have $`\delta\ge1`$, hence $z>1$ and $`2c'=\delta(z-1)>0`$. The upper bound follows from $2c^2+(1-z)^2=3-2j$.

The null trajectory now continues through every finite $`\log r`$. The bounds on $j,z,c$ and $p'=-cp$ suffice. Moreover with $`x=\log r+X`$ (the shifted logarithmic radius) we have $(2c+x-j/q)'=(1-z)^2$. The left-hand primitive is bounded above and prevents $x$ from tending to minus infinity on the tail. The same accumulation-point argument as in [the other null limit](impostor.md#2-a-scaling-that-matches-actual-lifetimes) gives convergence to $z=1$, $`c=c_*>1`$, $`j=c_* /(q+c_*)`$, $p=0$.

To evaluate the sign define $`\langle f\rangle=\int_0^\infty p f\,d\log r`$. For $f=j,z,c-1$ integration by parts gives $`\langle f'\rangle=\langle cf\rangle`$. All boundary terms vanish by the incoming estimates and the decay of $p$. Since $`z'=qj-c\delta`$, $j'=qj(1-z)$,
```math
 \langle j(1-c/q)\rangle=\langle 2c\delta/q\rangle,\qquad
 \langle jz\rangle=\langle j(1-c/q)\rangle .
```
Use $`2c'=\delta(z-1)`$ and $`z^2=2\delta-2(c^2-1)`$ to conclude
```math
 \langle(4c+2)(c-1)\rangle
 =\langle\delta(1-2c/q)\rangle .
```
Pointwise the right integrand strictly exceeds $(4c+2-69/10)(c-1)$ before weighting. For $`c\ge1`$ this follows from $`4\sqrt{3/2}+2<69/10`$. For $`3/4\lt c<1`$, the latter expression is
```math
 (9/10+4(1-c))(1-c)\le (9/40+1-c)\delta
 <(1-2c/q)\delta .
```
Thus $`\langle c-1\rangle>0`$. Since $`(p-p_b)'=-(p-p_b)-p(c-1)`$ and the difference vanishes at both ends, $`I(0)=-\langle c-1\rangle<0`$.

## 5. Passing the estimates through the endpoint

For every finite $`r\ge r_0`$ ordinary smooth dependence propagates the limits of section 3, including the vanishing logarithmic derivatives. Take a sufficiently large fixed $`r_1`$. Beyond it use $(x,1-z,p)$ with $c$ given by the positive root of the constraint. The system has exactly the stable linearization from [the strong-wave proof](impostor.md#2-a-scaling-that-matches-actual-lifetimes), replacing its speed parameter by $64h^2$. The limiting orbit is unchanged and the linearization has strictly negative real parts. The integral of $p$ from $`r_1`$ to infinity in $`d\log r`$ is therefore smooth in the arrival state and $h^2$ near the limiting trajectory, by the same weighted contraction proof. The corresponding tail of $`p_b`$ is smooth directly. Together with the integrable bounds at zero this proves $`I(h)\to I(0)`$ and $`hI'(h)\to0`$.

The formula in section 2 and the chain rule now prove the weak-wave estimates with $`C_q=-8I(0)>0`$. In particular if the label and weak-amplitude regime are known, then $`((\pi\sqrt2-\tau_*)/C_q)^q`$ estimates $A$ with relative error tending to zero in the ideal experiment. This estimate requires the actual endpoint time.

Run `python3 -I -B metric/check_lifetime.py` for [exact identity checks](check_lifetime.py) and [output](lifetime_results.txt). The asymptotic and sign estimates use the proof above.
