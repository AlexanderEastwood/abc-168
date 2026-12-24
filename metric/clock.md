# One falling clock and its Ricci history

Can one discard the Weyl curvature from the [single-observer experiment](edge.md)? Yes, for an observer comoving with the expanding torus before contact. Use **only Ricci in a parallel orthonormal frame along this one geodesic** and its proper time. The two ratios below recover the angle up to relabelling and both effective action constants under the same model assumptions. No spatial curvature sampling, pulse shape, launch time, distance or angular axis is supplied to the decoder.

We require a smooth regular first arrival as in the [wavefront proof](edge.md), ideal data on both sides, and a non-diagonal angle. These include all the allowed compact examples. Choosing a comoving observer is an extra preparation condition. The ratios use ever smaller quantities near the front. This is an exact limit in the model and can be extremely sensitive to noise.

A [generalization](drift.md) drops the comoving assumption, allows motion in the angular directions and recovers a possibly nonzero cosmological constant.

## 1. What to record

Use proper time $s$, velocity $T$ and first contact $`s_*`$. Recover $`\bar Q=\ell^2 Q`$ with $`\ell^2=\gamma/\sigma`$ using $`K=\gamma/(\kappa\sigma^2)`$ from the pre-contact history as in [the previous construction](edge.md#1-the-observers-construction). No value of $`\ell`$ is needed for that step.

Before contact the two highest Ricci eigenvalues identify a spacelike plane. Parallel transport this plane and its orthogonal complement. They stay the angular and base planes since the metric has two blocks independent of the angular coordinates. Put
```math
q=\tfrac12\mathrm{tr}(\bar Q_{\rm ang})\big|_{s_*},
\qquad H_*=-\frac{\dot R}{2R}\bigg|_{s_*},
\qquad \eta=\frac{H_*}{2(1+2q)}.
```
Here the angular components are in an orthonormal pair, and $R$ is the scalar curvature. At contact $`q=\ell^2/a_b^2`$ with background radius $`a_b`$ there. The pre-contact history fixes $`H_*`$.

Let $d(s)$ be half the eigenvalue gap of $`\bar Q_{\rm ang}`$, a positive number immediately after first arrival, with onset at $`s_*`$. Choose the **limiting** eigenaxes at onset, holding them parallel in time. Record the off-diagonal component $w(s)$ of $`\bar Q_{\rm ang}`$ in those axes. Using the instantaneous eigenaxes would give a zero component regardless of angle. A small error $`\omega`$ in the chosen axes can contaminate $w$ by order $`d|\omega|`$. In the notation of section 2, $`\omega=o(|J|/E)`$ suffices to make that contribution negligible. This is a stringent accuracy requirement near contact.

The two future null directions in the base have representatives $`n_\pm=(T\pm N)/2`$ with $N$ a parallel unit spacelike vector in the base orthogonal to $T$. Label the direction with larger $`\bar Q(n,n)`$ just after arrival by $+$. Define
```math
b_+(s)=\sqrt{\bar Q(n_+,n_+)},\qquad
b_-(s)=\bar Q(n_+,n_-)/b_+(s).
```
Write $`\int f`$ for $`\int_{s_*}^s f(r)\,dr`$. The two answers are
```math
\begin{aligned}
X&=\lim_{s\downarrow s_*}
2(1+2q)\frac{\left|b_-(s)+\eta\int b_+\right|}{\int d}
=\frac{|\cos 2\theta|}{\ell},\\
Y&=\lim_{s\downarrow s_*}
\frac{|w(s)|}{2q\int\sqrt{\bar Q(T,T)}}
=\frac{|\sin 2\theta|}{\ell}.
\end{aligned}
```
Consequently $`\cos^2(2\theta)=X^2/(X^2+Y^2)`$ and $`\ell^2=1/(X^2+Y^2)`$. The second effective constant is $`\kappa\sigma=\ell^2/K`$. This procedure uses no derivatives of the small arriving signals.

The comoving assumption can itself be tested in the pre-contact record. First check that $T$ is orthogonal to the top eigenplane. Then in the [background metric](torus.md#2-an-exact-expanding-solution), $`p=f\,dz/ds`$ is conserved and $`\dot a^2=f+p^2`$. Write $`H=-\dot R/(2R)`$ and $`\lambda_1=-\kappa\gamma/(2a^4)`$ for the repeated lower eigenvalue. It follows that

```math
\frac{H^2-R/2-\lambda_1}{R/2}
=\frac{\mu}{(\kappa\sigma)^{3/2}}\sqrt{R/2}
+\frac{p^2}{\kappa\sigma}.
```

Two distinct pre-contact radii determine the intercept from measured quantities alone. It vanishes exactly for a comoving base geodesic.

The [rotated shear counterexample](edge.md#4-a-reference-that-cannot-be-removed) applies here too. The angle is measured relative to the shear polarization.

## 2. Angular response

Use [the wavefront notation](edge.md#2-why-the-initial-shear-dominates-at-first-contact) with $u=t-Z$, $v=t+Z$. The one-sign pulse has signed integrals $`I(v),J(v)=\int_d^v I(w)\,dw`$ where here $d$ without an argument is the initial coordinate of the edge. Write $`E=|I|`$. Near contact,
```math
h=a_b^2 I_2+M I(v)D+o(E),\qquad
\chi-\pi/4=-\cos2\theta\,B J(v)+o(|J|).
```
Coefficients multiplying leading perturbations below may be evaluated at contact. The smooth isotropic background in the first term of $h$ is evaluated at the running event. Both $M,B$ are strictly positive.

We need one refinement of the off-diagonal error in $h$. If $`h,h_u,h_v`$ are diagonal, the derivative terms of the [angular equation](edge.md#2-why-the-initial-shear-dominates-at-first-contact) are diagonal. Its source is diagonal as well when $P$ is diagonal, even for nonzero $`d\chi`$. Since $`P_{12}=O(|J|)`$, the off-diagonal component $`g=h_{12}`$ obeys
```math
g_{uv}=c_0 g+c_1 g_u+c_2 g_v+O(|J|)
```
with bounded coefficients by smoothness, and has zero initial data. The two integrations used for the scalar response in [the front calculation](edge.md#3-the-matter-response-cannot-stay-zero) now give $`g_v=O(|J|)`$ and $`g,g_u=O(\int_d^v |J(w)|\,dw)`$. The latter bound is $`o(|J|)`$.

Use the parallel angular frame $F$ coinciding with $`\partial_x/a_b,\partial_y/a_b`$ before contact, written as two columns in translation coordinates. Along the geodesic it satisfies $`\dot F=-\tfrac12 h^{-1}\dot h F`$. The off-diagonal generator entries are $`O(|J|)`$ and $`\dot v`$ is bounded away from zero. Thus the off-diagonal entries of $F$ are $`o(|J|)`$ by integration. The diagonal entries equal $`h_{ii}^{-1/2}+o(|J|)`$ by orthonormality and continuity. Now $`\bar Q_{\rm ang}=\ell^2 F^\top(I_2+\cos2\chi\,D_\theta)F`$. Consequently the trace-free part has leading term $`-\ell^2 M I(v)D/a_b^4`$. This proves existence of the limiting axes up to signs and order, and gives
```math
d(s)=\frac{\ell^2 M}{a_b^4}E(v)+o(E),\qquad
|w(s)|=2q|\sin2\theta|\,|\chi-\pi/4|+o(|J|).
```
The angular basis ambiguity does not affect the absolute value. Since $`\chi_v\sim-\cos2\theta\,B I(v)`$ and $`\chi_u=O(|J|)`$, the derivative along the observer has fixed nonzero sign just after contact. Hence $`\int\sqrt{\bar Q(T,T)}=\ell|\chi-\pi/4|`$, proving the formula for $Y$.

## 3. Base response

Near contact write $`n_+=l\partial_v`$, $`n_-=k\partial_u`$ with $k,l>0$, $kl=e^{-2A}$. This assignment follows from $`\chi_u=o(\chi_v)`$, and $`\dot v=l`$. Then for $`\varepsilon=\mathrm{sign}(\chi_v)`$ constant just after contact,
```math
b_+=\varepsilon\ell l\chi_v,\qquad b_-=\varepsilon\ell k\chi_u .
```
The [linear equation at the front](edge.md#3-the-matter-response-cannot-stay-zero) gives
```math
\chi_{uv}/I(v)\to-\cos2\theta\, B'(u).
```
Indeed substitute the proved limits of $`\chi_v/I`$, $`\chi_u/I`$ and $`U_\chi/I`$ into that equation. Integrating in $v$ at fixed $u$ yields $`\chi_u=-\cos2\theta\,B'(u)J(v)+o(|J|)`$ uniformly near contact. Therefore
```math
\begin{aligned}
b_-&=-\varepsilon\ell k\cos2\theta\,B'J+o(|J|),\\
\int b_+&=-\varepsilon\ell\cos2\theta\,B J+o(|J|),\\
\int d&=\frac{\ell^2 M}{l a_b^4}|J|+o(|J|).
\end{aligned}
```
These expressions use the edge values of the coefficients. In particular $k=l=e^{-A}$ there because the observer is initially comoving. With $`V=a_b^2`$ and $`C=\sigma+2\gamma/a_b^2`$ on the homogeneous front, we have
```math
\frac k2(\log(VC))_u
=\frac{k\,\partial_u\log a_b}{1+2q}
=\frac{H_*}{2(1+2q)}=\eta.
```
This is where comoving motion matters. Thus the positive integrating-factor equation for $B$ gives
```math
k B'+\eta B=\frac{k e^{2A} M}{2(1+2q)a_b^4}.
```
Substitution and $kl=e^{-2A}$ give the formula for $X$. The analysis uses only continuity at the front and a fixed sign of the incoming shear near the edge. Its proof does not require a specified order of vanishing there.

Run `python3 -I -B metric/check_clock.py` for [algebraic checks](check_clock.py) and [recorded output](clock_results.txt).
