# Can one observer recover the pulse itself?

The [moving observer](drift.md) can infer more than the hidden angle and the launch conditions. **The Ricci history determines the initial shear as a function on a nonempty interval from its leading edge.** After calibration even the derivative of one scalar along the observer suffices for this local recovery. Under additional regularity and observability hypotheses we can continue the inverse, including a change of shear direction after that initial interval.

This is an inverse of the supplied Einstein–Hopf equations for a restricted preparation. No assumption of a time-independent observer, analytic pulse, weak field or known pulse shape enters the local uniqueness argument. Timing and orientation are relative to the calibration below. Noise can still spoil that calibration.

For related active inverse problems with measurements in a neighborhood of a worldline see [Kurylev, Lassas, Oksanen and Uhlmann](https://arxiv.org/abs/1406.4776). Here the initial data have two translation symmetries and we infer an incoming profile from a single history on a curve.

## 1. Data and conventions

Use the [remote geometry](remote.md#1-the-experiment) in the conditions of [the moving clock theorem](drift.md). Write $s$ for measured proper time. Translate the initial proper distance coordinate $Z$ to put the first edge at zero, with the pulse on the positive side. In $u=t-Z,v=t+Z$ the observer crosses $v=0$ at $`u_*=2t_*>0`$. The launch calculation gives $`t_*`$ in this normalization. The new initial datum can be written as a trace-free symmetric matrix
```math
S(Z)=\begin{pmatrix}e_1&e_2\\e_2&-e_1\end{pmatrix}.
```
Take $S=e D$, $`D=\mathrm{diag}(1,-1)`$, in the leading interval with $e$ of one sign. Later it may have both components. The angular expansion is $`H_i I+S`$ and the third expansion changes from the homogeneous value by $`(e_1^2+e_2^2)/(2H_i)`$. Its constraints follow from the same trace and determinant test as in [the homogeneous calibration](drift.md#1-the-homogeneous-record). Angular translations and simultaneous reflection of both axes remain symmetries with the same target actions, so the reduced system still applies.

The observer determines the sign convention as follows. Use the rectangular axes locally, ordering them to make $`e\ge0`$ initially, and use target symmetries and coordinate reflections to take $`0\le\theta<\pi/4`$. These are choices of representative on the angular cover. A quarter turn switches the sign of $e$. It shifts $`\theta`$ by a multiple of $`\pi/2`$, which can be absorbed by interchanging or conjugating target components with the corresponding change of latitude. This procedure cannot declare which axis is globally shortest without further information. A relative sign of the ordered axes is fixed for $`\theta>0`$ by the sign of $w$ in [the angular response](clock.md#2-angular-response). Indeed $`\cos(2\chi)>0`$ just behind the front in this convention and $`(D_\theta)_{12}=-\sin 2\theta`$. If $`\theta=0`$, a relative reflection remains available, also reflecting $`e_2`$. The simultaneous reversal of both axes makes no change to $S$.

Set $s=0$ at the crossing. Let $F$ denote the orthonormal angular frame transported as in [the moving experiment](drift.md#2-what-changes-in-the-clock-experiment), starting along the limiting axes. With columns in translated coordinates, $`F(0)=I/a_*`$. The ordered axes put the smaller of the two just-arriving angular strains first. Write
```math
P=I+\cos(2\chi)D_\theta,\qquad
C(s)=\ell^2 F^\top P F,\qquad
A_{\rm obs}(s)=(C_{22}-C_{11})/2.
```
The matrix $C$ is observed from the angular part of $`\bar Q`$. The pre-contact position can be fixed by translations. Its tangent in the chosen coordinates at arrival is known from the signed boost, the homogeneous metric and the measured angular velocities in the limiting frame. Thus in comparing two candidate pulses we can fix the contact event, velocity, frame and all background constants. In particular, no unknown change of variable $v(s)$ is assumed to be measured.

## 2. A characteristic estimate

Compare two smooth candidate solutions on a compact strip
```math
0\le v\le V_0,\qquad -v\le u\le u_{\max},
```
containing the observer segments, with $`u_*>0`$. The initial line is $u=-v$. Data on $v=0$ are identical, with no extra incoming changes from the other side. Write $`Y=(A,h,\chi)`$ for the [reduced fields](remote.md#2-the-reduced-evolution-and-its-validity), $`Z_Y`$ for their difference and
```math
D_0(v)=\int_0^v |\Delta S(w)|\,dw .
```
This $`D_0`$ is an accumulated difference, unrelated to the period factor. As in [the wavefront estimate](edge.md#2-why-the-initial-shear-dominates-at-first-contact), the difference equation is linear with bounded matrix coefficients,
```math
(Z_Y)_{uv}=B_0 Z_Y+B_1 (Z_Y)_u+B_2 (Z_Y)_v .
```
On the initial line $`Z_Y=0`$ and
```math
(Z_Y)_u=(Z_Y)_v=
\left(\frac{\Delta(e_1^2+e_2^2)}{4H_i},\ a_i^2\Delta S(v),\ 0\right).
```
Integrating first in $v$ at fixed $u$ starting at $`\max(0,-u)`$, then in $u$ at fixed $v$, gives
```math
\begin{aligned}
|Z_Y|&\le C_0 D_0(v),\\
|(Z_Y)_u|&\le C_0\left(D_0(v)+\mathbf1_{u<0}|\Delta S(-u)|\right),\\
|(Z_Y)_v|&\le C_0\left(D_0(v)+|\Delta S(v)|\right).
\end{aligned}
```
For details let $N$ be the integral from zero to $v$ of the supremum of $`|(Z_Y)_v|`$ at each intermediate value. The first two bounds hold initially with $N$ in place of $`D_0`$ by integration and Gronwall. The second integration then costs $`O(D_0+N)`$ plus the initial value because the reflected initial term integrates to $`O(D_0)`$. Gronwall again gives $`N=O(D_0)`$. No one-sign condition on the difference is needed.

There is an important extra fact about $`B_2`$. The equations for $`h_{uv}`$ and $`\chi_{uv}`$ contain **no $`A_v`$**. The first follows from the [angular Ricci equation](edge.md#2-why-the-initial-shear-dominates-at-first-contact) and its algebraic source. The second follows from conformal coordinates on the base. Thus the subsystem for the difference of $`(h_v,\chi_v)`$ has its own square transport matrix $`\mathcal T`$ in $u$, initialized to identity at $u=-v$. Variation of constants gives
```math
\Delta(h_v,\chi_v)(u,v)
=\mathcal T(u,v)(a_i^2\Delta S(v),0)+O(D_0(v)).
```
The error is controlled by the first two estimates. The matrix $`\mathcal T`$ is invertible with inverse bounded on this compact strip, by the linear evolution and its reverse. The quadratic change in the third initial expansion is absent from the direct term.

Use $v$ as observer parameter, since $dv/ds>0$. Denote the crossing curves by $`(u_j(v),v)`$ with proper times $`s_j(v)`$, $j=1,2$. Differences of their coordinates, four-velocities, $`s_j`$, and transported frames are all $`O(D_0(v))`$. Indeed the geodesic and transport equations involve the fields and first derivatives with smooth dependence as $dv/ds$ stays positive. Here $`u_j(v)>0`$, so the reflected term is absent. At equal arguments the forcing difference is bounded by $`C_1(D_0+|\Delta S(v)|)`$, while the position difference costs a bounded Lipschitz constant by smoothness. Integrate from the identical initial values and apply Gronwall. Consequently the direct transport formula above still holds on the respective observer curves, using $`\mathcal T(u_1(v),v)`$ and adding the change of position to the error.

## 3. Local identification, including an infinitely flat edge

Near contact $`\mathcal T`$ tends to the homogeneous transport, which maps $`(a_i^2D,0)`$ to $`(a_i a_*D,0)`$ by [the shear calculation](edge.md#2-why-the-initial-shear-dominates-at-first-contact). The angular frame obeys $`\dot F=-h^{-1}\dot h F/2`$ with the dot now denoting measured proper time. Thus on either observer
```math
\dot C=\ell^2 F^\top
\left[\dot P-\tfrac12(\dot h h^{-1}P+P h^{-1}\dot h)\right]F .
```
In subtracting these equations the only direct differences are those of $`h_v,\chi_v`$, each multiplied by $dv/ds$. Every other term is $`O(D_0)`$ or a bounded coefficient times one of the direct differences. Evaluating the coefficient of $`\Delta e(v)`$ at contact, where $P=I$, gives
```math
\dot A_{{\rm obs},1}(s_1(v))-\dot A_{{\rm obs},2}(s_2(v))
=\left[\left.\frac{dv}{ds}\right|_*\frac{\ell^2 a_i}{a_*^3}
 +o(1)\right]\Delta e(v)+O(D_0(v)).
```
The bracket stays positive on some interval. The two arguments on the left differ by $`O(D_0)`$, so replacing the second by the first costs $`O(D_0)`$ using the bounded second derivative of the second record. Gronwall now gives on a sufficiently short common interval
```math
\|\Delta e\|_\infty\le C_2 \|\Delta\dot A_{\rm obs}\|_\infty .
```
Use a proper-time record covering both trajectories up to the selected $v$. This proves uniqueness of the pulse on a nonempty initial interval without dividing by the unknown pulse or imposing any power law of onset. The conditional estimate is uniform in a sufficiently small smooth neighborhood with fixed calibration and common bounds on the coefficients, second derivatives and timelike margin. There is no such stability claim for inferring the calibration or the limiting angular axes.

## 4. When the inverse continues beyond the first interval

Suppose along both observer arcs the angular and base spectral planes stay distinguishable, the regular Ricci inverse still applies, $P$ remains positive definite and $`d\chi`$ on the base has no zero flat to all orders as a function of the observer's time **after** the leading interval. The latter condition holds, for example, if $`d\chi`$ never vanishes there. These are sufficient conditions for continuation. Allow both components of $S$ after the common initial interval.

First extract the covector $`d\chi`$ on the base in the observed frame $(U,N)$. Its square times $`\ell^2`$ is exactly $`\bar Q`$ on that plane. The initial sign is fixed by $`\chi_v<0`$ in the conventions above. Two smooth lifts differing only by sign away from a zero must keep their relative sign across any finite-order zero by matching the first nonzero derivative. Thus identical records give identical lifted covectors throughout. In particular $`\dot\chi=\omega\,d\chi(U)`$ and integration from $`\chi=\pi/4`$ determines $P(s)$.

The records now determine $h(s)$ in the fixed translation coordinates. To see this set $`L=F^\top\dot h F`$, which is symmetric. Then
```math
\frac{LC+CL}{2}=\ell^2 F^\top\dot P F-\dot C,\qquad
\dot F=-F L/2 .
```
The first equation solves for $L$ uniquely because the positive eigenvalues of $C$ have positive pairwise sums. The second is a smooth ordinary differential equation starting at known $F(0)$. This yields $`h=F^{-\top}F^{-1}`$ and its first time derivative.

Compare at the two proper times $`s_j(v)`$ as before. Identical measured histories imply differences $`O(D_0)`$ in $`\dot h`$ and the measured $`d\chi`$ components, by smoothness. The observer velocities and base frames differ by $`O(D_0)`$ in coordinates. Since $dv/ds$ is bounded away from zero and $`\Delta h_u=O(D_0)`$ along these curves, it follows that
```math
\Delta(h_v,\chi_v)=O(D_0(v)).
```
The invertible direct transport of section 2 gives $`|\Delta S(v)|\le C_3 D_0(v)`$. With $`D_0(0)=0`$, Gronwall forces equality of **both** shear profiles on the whole sampled initial arc. This is uniqueness for records arising from the stipulated solutions. Data outside the sampled causal region remain free.

## 5. Motion around the torus removes the zero condition

For **nonzero angular momentum**, omit the condition on zeros of $`d\chi`$ entirely. We can even bound the two-component shear difference on a compact regular sampled arc by a constant times the $C^1$ difference of Ricci histories, for fixed identical calibration, a common initial observer frame and uniform smoothness and spectral margins. This is conditional stability with respect to the measured tensor and its time derivative. It does not control the preceding calibration steps.

The key is the angular trace equation. Write $`\alpha=\mathrm{tr}(h^{-1}h_u)`$, $`\delta=\mathrm{tr}(h^{-1}h_v)`$ and $`p=\mathrm{tr}(h^{-1}P)`$. Taking the trace of [the angular equation](edge.md#2-why-the-initial-shear-dominates-at-first-contact) and differentiating $h^{-1}$ gives
```math
\partial_u\delta=-\alpha\delta/2+
\tfrac12 e^{2A}\left[2\Lambda+\kappa(\sigma p+\gamma\det(h^{-1}P))\right].
```
Indeed the terms with $`\mathrm{tr}(h^{-1}h_u h^{-1}h_v)`$ cancel, and so do the terms with the base contraction of $`d\chi`$ in the angular source trace. Thus the source in brackets contains neither $`\chi_v`$ nor $`A_v`$. At $u=-v$ we have $`\delta=2H_i`$ for all shears. From section 2 the difference in $`\alpha`$ is bounded by a constant times $`D_0(v)+\mathbf1_{u<0}|\Delta S(-u)|`$. Integrating in $u$ gives $`\Delta\delta=O(D_0(v))`$ even on the respective observer curves. Equivalently
```math
\mathrm{tr}(h_1^{-1}\Delta h_v)=O(D_0(v)).
```

Let $`W=\Pi T`$ be the angular velocity vector. It never vanishes by angular momentum conservation and positive definite $h$. The moving eigenplane measures an additional pair of numbers. Use the base direction $`n_+=l\partial_v`$ with its continuous choice from the leading interval, $l>0$. Then
```math
-2g((\nabla_T\Pi)F_j,n_+)=l h_v(W,F_j).
```
This follows from the base part of the Christoffel symbol with two angular indices, $`-b^{ab}\partial_b h_{ij}/2`$. The left side uses only the tensor history in the parallel observer frame. Write $`\varepsilon`$ for the $C^1$ difference of the measured Ricci histories on a common proper-time interval covering the two arcs. The spectral projector and recovered $`\bar Q`$ are smooth functions of the measured tensor on the specified regular branch. The measured frame components at equal proper times therefore differ by $`O(\varepsilon)`$, using the projected transport equation and the common initial frame. Comparison at $`s_1(v),s_2(v)`$ adds $`O(D_0(v))`$. The coefficients $`l,W,F_j`$ in translation coordinates differ by $`O(D_0(v))`$ by section 2. Thus
```math
|\Delta h_v(W_1,F_{1j})|\le C_4(\varepsilon+D_0(v)).
```
A symmetric matrix on an orthonormal two-plane is determined by its trace and its action on one nonzero vector. In a basis starting along that vector the action gives the first column and the trace gives the remaining diagonal entry. Consequently $`|\Delta h_v|=O(\varepsilon+D_0(v))`$.

In the derivative formula for $C$ in section 3, the only remaining direct term is now
```math
\ell^2\frac{dv}{ds} F^\top(-2\sin(2\chi)D_\theta)F\,\Delta\chi_v
```
with coefficients of the first solution. Its matrix coefficient has norm bounded away from zero on the compact arc because $P$ is positive definite. The observed derivative difference therefore bounds $`|\Delta\chi_v|`$ by the same order even if the base gradient vanishes. Inverting the transport in section 2 and applying Gronwall gives
```math
\|\Delta S\|_\infty\le C_5\varepsilon .
```
The constant can deteriorate as the angular momentum goes to zero. The extra information here comes from observing the change of the angular plane along a path that moves through that plane.

The [two-front test](both.md) addresses two independent waves arriving simultaneously.

Run `python3 -I -B metric/check_pulse.py` for the [algebraic checks](check_pulse.py) and [recorded results](pulse_results.txt). The characteristic bounds are analytical.
