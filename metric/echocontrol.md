# Can an unrelated spacetime imitate the returning ray?

**Yes, including both timing ratios and an arbitrary limiting frequency gain.** Even one complete clock can see these limits in a smooth, geodesically complete, globally hyperbolic spacetime with no arithmetic in its construction.

Use the ideal measurements of [the returning ray](flash.md) and [its first conjugate event](rayfocus.md). For any two prescribed numbers $`F_0>0`$ and $`J_0>0`$ we can arrange
```math
 F\to F_0,\qquad \Theta^3/T\to J_0,\qquad
 (1+\sqrt F)^2\frac{G}{T\Theta^2}\to\frac34,\qquad
 F\frac{\lambda_{\rm rec}-\lambda_{\rm foc}}{T}\to\frac32 .
```
Here $F$ is the frequency gain, $`\Theta`$ the angle in a parallel frame, $T$ the elapsed proper time to reception and $G$ the additional proper time to first clock focusing. The affine tangent of the light ray has unit emitted frequency. The limits can be taken along a sequence of emissions by one observer at **unbounded** proper times with $`T\to0`$. The experiment is arranged by choosing a sequence of spacetime profiles. It matches these leading data, without matching the full histories or a finite lifetime.

This control changes the geometry. No Einstein–detector field equations or energy condition are imposed. In particular it shows why the ratios alone cannot diagnose a singularity, a loss of global hyperbolicity or arithmetic selection.

The construction here compares single returns. It leaves the [three consecutive returns](flash.md#4-three-consecutive-returns) for a separate test.

## 1. One model pulse

In coordinates on $`\mathbb R^4`$ take
```math
 g=-2\,du\,dv+dx^2+dy^2+H(u,x,y)\,du^2 .
```
Choose a fixed $L>0$, $`r=\sqrt{F_0}>0`$, $`b=\pi/L`$. We want first focusing at $L$ on the central clock and an adjustable slope at that time. Set
```math
 h(u)=(\log r)(1-\cos(bu))/2,\qquad
 f(u)=\exp(h(u))\sin(bu)/b,\qquad
 k=b^2-2b h'\cot(bu)-h''-(h')^2 .
```
The apparent singularities are removable since $h'$ is proportional to $`\sin(bu)`$. Thus $f''+kf=0$, with $f(0)=f(L)=0$, $f'(0)=1$, $f'(L)=-r$ and $f>0$ inside. Let
```math
 I=\int_0^L f^3\,du>0,\qquad H=-k(u)x^2-2\beta x^3
```
for $`\beta>0`$ to be chosen. Use this expression near the whole central segment. Multiply by smooth cutoffs equal to one on a neighborhood of $`[0,L]\times\{(0,0)\}`$ and compactly supported in $(u,x,y)$.

Take the clock $x=y=0$, $`v=\epsilon^2 u/2`$ for $`\epsilon>0`$. The coordinate frame is parallel there since $H$ and its first derivatives vanish. Its elapsed proper time from $u=0$ is $`\epsilon u`$. Geodesics have affine $u$ because the metric is independent of $v$ with $`g_{uv}=-1`$. For nonconstant $u$, nearby geodesics parametrized by $u$ satisfy
```math
 x''+kx+3\beta x^2=0,\qquad y''=0 .
```
The clock's first conjugate event occurs at $u=L$ by the linearized equation for $x$. Indeed a Jacobi field vanishing at both ends has zero $u$ component by linearity, the $y$ component vanishes the same way, and the $v$ component is zero by orthogonality to the tangent. Such orthogonality follows because pairing with the tangent is affine and vanishes twice. Varying the initial transverse velocity supplies the $x$ variation $f$ with the required zero $v$ variation.

## 2. A light ray that returns before first clock focusing

Emit at $u=0$ along a null geodesic with $x'(0)=a>0$ small and $y'=0$. Smooth dependence on $a$ gives on a fixed slightly extended interval
```math
 x(u,a)=a f(u)+a^2 q(u)+O(a^3),\qquad
 q''+kq=-3\beta f^2,\qquad q(0)=q'(0)=0 .
```
The expansion holds with derivatives from the smooth ordinary differential equation. Integrating $`(fq'-f'q)'=-3\beta f^3`$ gives $`q(L)=-3\beta I/r`$. Hence the first positive zero of $x$ and that of $`\partial_a x`$ occur respectively at
```math
 L_a=L-\frac{3\beta I}{r^2}a+O(a^2),\qquad
 L_{\rm ray}=L-\frac{6\beta I}{r^2}a+O(a^2).
```
Apply the implicit function theorem to $x/a$ and $`\partial_a x`$ at the simple zero of $f$. Both are positive up to near that zero by convergence, including just after launch since both have initial derivative one.

The second zero time is the ray's own first conjugate event. As for the clock, any Jacobi field vanishing twice has zero $u$ and $y$ components and is orthogonal to the tangent, so its $v$ component equals $x'$ times its $x$ component. The $x$ component must be a multiple of $`\partial_a x`$ by its linear equation. Differentiating the actual null family at fixed $u$ supplies precisely this field. In fact $`\partial_a v=x'\partial_a x`$ by differentiating the null condition $2v'=(x')^2+H$ and using $`x''=H_x/2`$.

For a return to the clock at $`L_a`$ we must match $v$. Integration by parts using the transverse equation gives
```math
 2v(L_a)=\int_0^{L_a}\big((x')^2-kx^2-2\beta x^3\big)\,du
       =\beta\int_0^{L_a}x^3\,du .
```
Thus set $`\epsilon^2=\beta\int_0^{L_a}x^3\,du/L_a\sim\beta I a^3/L`$. This gives a small positive $`\epsilon`$ for each small positive $a$ and an exact return. The ray stays inside the unmodified part of the pulse by uniform convergence.

## 3. The four limits

The clock four-velocity is $`V=\epsilon^{-1}\partial_u+(\epsilon/2)\partial_v`$. Use the parallel rest axis $`\epsilon\partial_v-V`$. At emission and reception the ray has $H=0$ and its affine tangent has constant $`p=du/d\lambda`$. The frequency is $`p(\epsilon^2+(x')^2)/(2\epsilon)`$ and the angle to the axis has half-angle tangent $`\epsilon/|x'|`$ by direct contraction. The final slope is $-ra+O(a^2)$. The two transverse directions are opposite. Hence
```math
 F\to r^2,\qquad \Theta\sim (2\epsilon/a)(1+1/r),\qquad
 p=\frac{2\epsilon}{\epsilon^2+a^2}.
```
Since $`T=\epsilon L_a`$ and $`G=\epsilon(L-L_a)`$, this gives
```math
 \frac{\Theta^3}{T}\longrightarrow
 \frac{8\beta I}{L^2}(1+1/r)^3,\qquad
 (1+\sqrt F)^2\frac{G}{T\Theta^2}
 \sim\frac{3\beta I a^3}{4L\epsilon^2}\longrightarrow\frac34 .
```
Choose $`\beta`$ to set the first limit to $`J_0`$. Also
```math
 F\frac{L_a-L_{\rm ray}}{pT}\sim
 \frac{3\beta I a^3}{2L\epsilon^2}\longrightarrow\frac32 .
```

## 4. A single complete observer

So far the clock velocity varies. Choose $`a_n\downarrow0`$ and the corresponding $`\epsilon_n`$. In a single metric of the same form on $`(U,V_0,x,y)`$ use the profile
```math
 H_{\rm all}(U,x,y)=\sum_{n\ge1}\epsilon_n^{-2}
             H\big((U-n)/\epsilon_n,x,y\big).
```
Take all $`\epsilon_n`$ small enough that the supports in $U$ are disjoint. This is smooth by local finiteness. In the $n$th pulse use
```math
 U=n+\epsilon_n u,\qquad V_0=n/2+v/\epsilon_n .
```
The metric becomes exactly that of section 1. The single unit-speed geodesic $`x=y=0,\ V_0=U/2`$ becomes exactly the required clock in every pulse. Emission occurs at proper time $U=n$.

The transverse plane is complete. The profile, though not uniformly bounded over all $U$, is bounded in absolute value by a continuous function of $U$ alone, by summing the corresponding scaled suprema with smooth time cutoffs on slightly larger locally finite supports. The metric is therefore globally hyperbolic by [Flores and Sánchez, Theorem 4.1](https://arxiv.org/pdf/gr-qc/0211086#page=9), changing the sign of the second null coordinate to match their convention. Geodesic completeness follows directly. On any finite affine interval $U$ stays bounded since it is affine, so only finitely many pulses occur and the transverse acceleration is bounded. The remaining coordinate continues by the conserved squared speed for nonconstant $U$. For constant $U$ all geodesic equations are free. Compare [Candela, Flores and Sánchez, Theorem 3.2](https://arxiv.org/pdf/gr-qc/0211017#page=7).

## 5. What the clock can still establish

If the clock reaches a conjugate event after a proper interval $l=T+G$, its tidal matrix $K$ in a parallel rest frame must satisfy
```math
 \sup_{[0,l]}\lambda_{\max}(K)\ \ge\
 \frac{\int_0^l|j'|^2\,dt}{\int_0^l|j|^2\,dt}
 \ \ge\ \frac{\pi^2}{l^2}.
```
Indeed there is a nonzero Jacobi field $j$ vanishing at both ends, orthogonal to the velocity by the affine pairing argument in section 1. Integrate $j''+Kj=0$ against $j$ and use the first Dirichlet eigenvalue on the interval, component by component. Equality is possible for constant radial coefficient $`\pi^2/l^2`$ with a sine field and no larger transverse eigenvalue.

Here $`G/T\to0`$ and $`T\to0`$, so the observed tidal forces must become arbitrarily strong somewhere in those segments. If the experiments accumulated at a finite proper time along one geodesic, a smooth continuation of that geodesic through that time would be impossible, since the parallel-frame tides would be bounded on a compact interval. Sending the emissions to unbounded proper times avoids precisely that obstruction.

Run **python3 -I -B metric/check_echocontrol.py** for [exact checks](check_echocontrol.py) and [output](echocontrol_results.txt). The argument for a continuum of gains and timing coefficients is analytical.
