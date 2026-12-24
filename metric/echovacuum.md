# The imitating experiment can lie entirely in vacuum

The [complete control spacetime](echocontrol.md) can be chosen to satisfy Einstein's equation with zero cosmological constant and a nonnegative null dust source **outside a fixed vacuum tube**. The clock, the returning rays and the infinitesimal focusing calculations are entirely inside that tube. The metric is smooth, geodesically complete and globally hyperbolic. The four limits remain
```math
 F\to F_0,\quad \frac{\Theta^3}{T}\to J_0,\quad
 (1+\sqrt F)^2\frac{G}{T\Theta^2}\to\frac34,\quad
 F\frac{\lambda_{\rm rec}-\lambda_{\rm foc}}{T}\to\frac32
```
for any $`F_0,J_0>0`$. Use the same definitions, normalization and repeated late emissions at unbounded clock times as there.

This restriction is significant because even the dominant energy condition and a locally vacuum light path leave the interpretation ambiguous. The control prescribes a specially chosen train of waves. It has no dynamical Hopf detector, and it makes no claim to imitate the **complete** curvature or clock histories in the original model.

For an extension that matches all five readings exactly on arbitrarily long finite chains see [the fitting proof](fit.md). [Recording directions across legs](axis.md) distinguishes even those examples.

## 1. A vacuum pulse with the required gain

Set $`r=\sqrt{F_0}`$, $`b=\pi/L`$ as in [the original pulse](echocontrol.md#1-one-model-pulse). We need a strictly positive coefficient $k$ so that the second transverse direction will defocus in vacuum. Near $[0,L]$ put
```math
 D(u)=r+(1-r)u/L,\qquad P(u)=u/D(u),\qquad
 k(u)=b^2(P'(u))^2,\qquad f(u)=\frac{D(u)}{b}\sin(bP(u)).
```
Indeed $P'=r/D^2$, so $2D'P'+DP''=0$. Hence $f''+kf=0$ identically. At the ends $f=0$ with slopes $1,-r$, respectively. It is positive in between since $P$ increases from zero to $L$. All functions are smooth in a slightly larger interval with $D>0$.

Use the same metric $`g=-2\,du\,dv+dx^2+dy^2+H\,du^2`$ with
```math
 H_{\rm in}=-k(u)(x^2-y^2)-2\beta(x^3-3xy^2).
```
This polynomial is harmonic in $(x,y)$. The axis $y=0$ is invariant for the transverse equations because $`H_y`$ vanishes there. Along that axis both $H$ and the entire radial equation agree with [the calculation for the return](echocontrol.md#2-a-light-ray-that-returns-before-first-clock-focusing) using the new $k$ and $f$. That argument only needs the prescribed endpoint slopes, positivity of $f$ and its differential equation. Keep $`I=\int_0^L f^3\,du`$ and take $`\beta=J_0L^2/(8I(1+1/r)^3)`$.

The only change to the conjugate point test is the equation of an infinitesimal transverse displacement $Y$ in the second direction. On the axis $`H_{xy}=0`$, so this equation reduces to
```math
 Y''=(k+6\beta x)Y .
```
On the central clock $x=0$ and on the light ray $`x\ge0`$ up to reception. This equation has no nontrivial solution vanishing twice on those intervals, by multiplying by $Y$ and integrating by parts. The clock interval here includes its first radial focus at $L$. The light ray's first radial focus precedes reception. Hence the stated conjugate events, [angles and timing ratios](echocontrol.md#3-the-four-limits) all follow. The coordinate frame still transports in parallel along the clock since $H$ and its first derivatives vanish there.

## 2. Extending the pulse with a nonnegative source

Write $`\rho=\sqrt{x^2+y^2}`$. Choose a smooth radial cutoff $`\chi`$ equal to one up to radius 2 and zero from radius 3 onwards. Let $`\psi(\rho)`$ be smooth and nonnegative, supported in $`1<\rho<4`$ and at least one throughout $[2,3]$. Put
```math
 B(\rho)=-\int_0^\rho \frac1s\int_0^s t\psi(t)\,dt\,ds .
```
This vanishes near the origin, has bounded radial derivative, equals a constant minus a positive multiple of $`\log\rho`$ for $`\rho\ge4`$, and satisfies $`\Delta_{x,y} B=-\psi`$. Use a smooth nonnegative time cutoff $`\zeta`$, equal to one on a neighborhood of $[0,L]$ and compactly supported in the enlarged interval of section 1. Extend by zero beyond its support. Set
```math
 H=\zeta(u)\big(\chi(\rho)H_{\rm in}+M B(\rho)\big).
```
The transverse Laplacian of $`\chi H_{\rm in}`$ is supported in $`2\le\rho\le3`$ because $`H_{\rm in}`$ is harmonic. Choose $M>0$ larger than its absolute maximum on that annulus during the time support. Thus $`\Delta_{x,y}H\le0`$ everywhere, with equality on $`\rho<1`$ and outside $`\rho\le4`$. Every sufficiently small-amplitude returning ray stays at $`\rho<1`$ by uniform convergence to the clock.

Use the same [disjoint rescalings](echocontrol.md#4-a-single-complete-observer) in $U$ as in the control, with one pulse per integer and all amplitudes sufficiently small. The positive scale factors preserve the Laplacian sign and the common vacuum tube. The full spacetime satisfies
```math
 \mathrm{Ric}=-\tfrac12\Delta_{x,y} H_{\rm all}\,dU\otimes dU,\qquad
 \mathcal R=0 ,
```
where $`\mathcal R`$ is the scalar curvature. Thus for $`G_{ab}=8\pi T_{ab}`$ the stress is that of a null dust of density $`-\Delta_{x,y}H_{\rm all}/(16\pi)`$ in the displayed normalization. It is conserved since the null direction $`\partial_{V_0}`$ is parallel and the density is independent of $`V_0`$. In particular its energy flux for a future timelike observer is zero or future null. See [Flores and Sánchez, equation (5.2) and Proposition 5.1](https://arxiv.org/pdf/gr-qc/0211086#page=10).

The transverse gradient is bounded on each bounded $U$ interval, so the same geodesic continuation proof applies. Although the new profile need not be bounded over each transverse plane, its absolute value is bounded by $`C(U)(1+\log(1+\rho))`$ with $C$ continuous by local finiteness. This is subquadratic. Hence [global hyperbolicity](https://arxiv.org/pdf/gr-qc/0211086#page=9) persists. No uniform bound on the strength of arbitrarily late pulses is asserted.

Run **python3 -I -B metric/check_echovacuum.py** for [algebraic checks](check_echovacuum.py) and [results](echovacuum_results.txt). Positivity, continuation and the limiting comparisons are analytical.
