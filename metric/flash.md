# A returning ray, an angle and a time ratio

Take the [null geodesic at the precise cutoff](fold.md), emitted by a falling clock and received by that same clock. Release an infinitesimal cloud at emission as in [the focusing experiment](cutoff.md#7-the-first-focusing-event-always-comes-too-late). Write $T$ for the elapsed proper time to the ray's return, and $G$ for the **additional** proper time from reception to the first conjugate event on the clock. Let $F$ be the ray frequency at reception divided by that at emission. Measure the angle $`\Theta`$ in radians between the outgoing and incoming **propagation** directions in a parallel rest frame carried by the clock.

**In the late-launch limit,**
```math
 \boxed{\displaystyle
 (1+\sqrt F)^2\frac{G}{T\Theta^2}\longrightarrow\frac34 .}
```
No measurement of the remaining lifetime or of the profile enters the expression. Both directions refer to the ray's forward travel, so the received direction is opposite the apparent direction to the source. This is an ideal geometric optics calculation in the prescribed continuation. It assumes the particular returning ray can be selected, the rest frame maintained and infinitesimal focusing recorded. No globally hyperbolic open region in this model contains even the clock segment from emission through reception. These local readings along the paths do not establish that a real experiment is possible or that the same ratio holds for unrelated waves.

## 1. Direction of the ray at the two events

Use the hypotheses and notation of [the cutoff expansion](cutoff.md#1-the-expansion). Put
```math
 R=\exp(-C L_*),\qquad d=v_*\epsilon^{2/3},\qquad v_*=SB/(3D),
 \qquad \varphi_*(t)=\exp(-Ct/2)\sin(\Omega t).
```
Here $`\epsilon`$ is the initial proper-time rate in the logarithmic coordinate $t$, and $`v_*`$ is from [the reduced maximum](fold.md#1-the-reduced-arrival-height). Denote the endpoint span by $`L=L_{\max}`$, so $`L\to L_*`$. The transverse path $z=(w,Y)$ of the light ray and its null lift $H$ satisfy
```math
 z/d\longrightarrow(\varphi_*,0)\quad\text{in } C^1,\qquad H=O(d^2).
```
For comparisons of varying intervals, rescale each linearly to the limiting interval. The convergence in derivative norm and uniformly follows from the reduced maximum. The height bound follows from the [null lift estimate](cutoff.md#2-measuring-the-cost-of-a-transverse-path), since $`\epsilon^2=O(d^2)`$.

For the stronger derivative convergence write the lift equation as $`H'=\mathcal L(t,z,z',H)`$ and put $p>0$ for the integrating factor in [the variational argument](fold.md#4-the-critical-null-path), so
```math
 p'/p=-\mathcal L_H=c+(U+H)/2,\qquad
 \big(p(z'+M)\big)'=p\mathcal L_z .
```
The second equation is stationarity. Here $M$ is the residual velocity coefficient with $`M=O(|z|^2)`$, $`M_t=O(|z|^2)`$ at fixed $z$ and $`M_z=O(|z|)`$ by the moving-node expansion. Also $`\mathcal L_z=O(|z|+|H|+|z||z'|)`$ because the squared derivative term has a constant coefficient. Therefore $`\|z''\|_{L^2}=O(d)`$, since $`\|z'\|_{L^2}=O(d)`$ and $p'/p$ is bounded. The derivatives of $z/d$ are uniformly bounded and equicontinuous by Cauchy–Schwarz, proving the assertion. In particular the two transverse derivatives divided by $d$ at emission and reception tend respectively to $`(\Omega,0)`$ and $`(-\Omega\sqrt R,0)`$.

## 2. Frequency and angles

Write $V$ for the clock four-velocity. Along it, in the moving coordinates $(t,w,Y,H)$, a parallel orthonormal rest frame is
```math
 E_1=\partial_w,\qquad E_2=\partial_Y,\qquad N=e\partial_H-V.
```
Indeed $`e\partial_H=\partial_v/\dot u`$ with the dot denoting proper time in the original chart. On the shared node $`E_1=\partial_X+(a/u)\partial_v`$ and $`E_2`$ is the original angular $Y$ vector. These are the [parallel axes](focus.md#2-the-three-tidal-equations) since the rotation coefficient $Q$ vanishes. At the clock, $`\partial_t=eV`$.

The future affine tangent to the ray is $`K=p(\partial_t+z'_1 E_1+z'_2 E_2+H'\partial_H)`$ at each endpoint. The frequency scale $`\omega=-g(K,V)`$ can use any common positive affine normalization. See [Sereno, page 3](https://arxiv.org/pdf/0807.5123#page=3) for the reciprocal redshift convention. At these endpoints $`H'=(|z'|^2-e^2)/2`$ by nullness, and $`g(\partial_H,V)=-1/e`$. Thus
```math
 \omega=p\frac{e^2+|z'|^2}{2e},\qquad
 g(K,N)=\omega-pe,\qquad
 \tan(\theta/2)=\frac{e}{|z'|}.
```
Here $`\theta`$ is the angle of propagation to $N$, defined by $`\cos\theta=g(K,N)/\omega`$. The transverse direction is that of $z'$.

The final $e$ divided by the initial $e$ tends to $R$ by $e'=-ce$. Likewise $`p(L)/p(0)\to 1/R`$ by its equation. The ratio of the final and initial $`|z'|^2`$ tends to $R$, with $e^2$ negligible compared with either. Hence
```math
 F\longrightarrow R^{-1},\qquad
 \theta_{\rm out}\sim\frac{2\epsilon^{1/3}}{v_*\Omega},\qquad
 \theta_{\rm in}\sim\sqrt R\,\theta_{\rm out}.
```
For the lowest pure label this gives a frequency gain of about $6.835$ in the limit, from [the limiting ratio](focus.md#1-experiment-and-statements). The two transverse directions tend to opposites by section 1. By the Euclidean chord formula on the rest-frame unit sphere this implies $`\Theta\sim\theta_{\rm out}+\theta_{\rm in}`$, so $`\Theta/\theta_{\rm in}\to 1+\lim\sqrt F`$.

## 3. Eliminating the profile

By integrating the proper-time rate and using [the first focus estimate](cutoff.md#7-the-first-focusing-event-always-comes-too-late),
```math
 T\sim 2A\epsilon,\qquad
 G\sim R\frac{BS}{\Omega^2}\epsilon^{5/3}.
```
Consequently
```math
 \frac{G}{T\theta_{\rm in}^2}\longrightarrow
 \frac{BSv_*^2}{8A}=\frac34 .
```
The last step uses $S^3 B^3=54D^2 A$. This proves the stated formula after elimination of the reference axis $N$. The same cubic coefficient that can [distinguish certain mixtures](cutoff.md#9-distinguishing-mixtures-with-the-same-lifetime-and-leading-tides) drops out here. This consistency check leaves the choice of profile open.

## 4. Three consecutive returns

There is a second way to find the frequency gain. Move the emission point along one clock and track the return point. The derivative of this map gives the **reciprocal** gain. Keeping its first two corrections gives a test using three frequency gains and one angle, without a cloud of falling particles.

### The return map

Use the smooth branch from [the reduced maximum](fold.md#1-the-reduced-arrival-height). For each launch parametrize its ray affinely on the same unit interval. The energy integral vanishes identically. Its first variation in the family is the boundary term
```math
 0=-\omega_{\rm rec}\,d\tau_{\rm rec}+\omega_{\rm emit}\,d\tau_{\rm emit}.
```
The interior term vanishes by the geodesic equation, including when there is an earlier conjugate point. Thus with $`L=L_{\max}(\xi_0)`$,
```math
 U_0:=F^{-1}=\frac{d\tau_{\rm rec}}{d\tau_{\rm emit}}
 =\exp\left(-\int_0^L c\,dt\right)\left(1+\frac{dL}{d\xi_0}\right).
```
This agrees with the usual $`1+z=\omega_{\rm emit}/\omega_{\rm rec}`$ convention in [Sereno, page 3](https://arxiv.org/pdf/0807.5123#page=3). It compares neighboring rays on the same branch.

### Differentiating the cutoff

Put $`\ell=BS/\Omega^2`$, $`y=x_0(0)-x_*`$, $`r=-C/2+i\Omega`$ and
```math
 \zeta=\frac{W(0)-\bar r y}{r-\bar r},\qquad
 \mathcal H=\frac{2(\exp(rL_*)-1)(D_1+3a_*r/4)}{r(r^2+4\Omega^2)},
 \qquad
 \mathcal M=(C-r)\mathcal H-\frac{a_*(\exp(rL_*)-1)}{2r}.
```
Here $`D_1`$ is from [the oscillatory correction](cutoff.md#6-alternation-at-exactly-the-limiting-fraction). We claim
```math
 U_0=R\left[1+2\Re(\mathcal M\zeta)+
                    \frac53 C\ell\epsilon^{2/3}+O(\epsilon)\right].
```

First we justify the derivative precision. In the [scaled parameters](fold.md#1-the-reduced-arrival-height) $`h=\epsilon^{1/6}`$, $X=y/h^3$, $Z=W(0)/h^3$, the reduced height divided by $h^{12}$ differs from its limiting cubic by $O(h^2)$, smoothly for bounded parameters near the peak. Indeed eliminating the complement costs $O((h^7)^2)$ before division. The constant, quadratic and cubic coefficients $`A_L,B_L,D_L`$ differ from their limits by $O(h^3)$ by smoothness and $`L-L_*=O(h^3)`$, where $`-D_L`$ denotes the cubic evaluated on the first mode before reduction. The other [lift errors](cutoff.md#2-measuring-the-cost-of-a-transverse-path) are $O(h^{16})$. Smoothness through zero then gives the same $O(h^2)$ bound after differentiation in the scaled amplitude. The implicit peak equations give $`u_0=S+O(h^2)`$ and $`\sigma=S h^4+O(h^6)`$.

On bounded intervals the linearized clock motion is $`x_0(t)-x_*=2\Re(\zeta\exp(rt))+O(\epsilon)`$ with one derivative. This follows from the radial equation since its nonlinear remainder is $`O(\epsilon)`$. Substitute in the potential integral of [section 6 of the cutoff proof](cutoff.md#6-alternation-at-exactly-the-limiting-fraction) and expand $`\sigma`$ in $L$. This gives
```math
 L=L_*-2\Re(\mathcal H\zeta)-\ell\epsilon^{2/3}+O(\epsilon).
```
The remainder equals $h^6$ times a smooth function of $h,X,Z$ by Taylor's formula. Its derivative in $`\xi_0`$ remains $`O(\epsilon)`$ since $`dh/d\xi_0=-c(0)h/6`$ and $`dX/d\xi_0,dZ/d\xi_0`$ are bounded by the clock equations. This regularity is needed to differentiate the expansion.

Now $`d\zeta/d\xi_0=r\zeta+O(\epsilon)`$ by the same linearization. Also $`c(t)=C+a_*(x_0(t)-x_*)/2+O(\epsilon)`$ by the constraint. Therefore
```math
 \begin{aligned}
 \frac{dL}{d\xi_0}
    &=-2\Re(r\mathcal H\zeta)+\tfrac23 C\ell\epsilon^{2/3}+O(\epsilon),\\
 \int_0^L c\,dt
    &=CL_*+2\Re\left[\left(\frac{a_*(\exp(rL_*)-1)}{2r}
                     -C\mathcal H\right)\zeta\right]
       -C\ell\epsilon^{2/3}+O(\epsilon).
 \end{aligned}
```
Multiplication in the return map proves the claim. In particular the two contributions to the nonoscillating correction have relative coefficients $1$ and $2/3$.

### Eliminating the oscillation

At each return, immediately launch the next ray on this branch. For the three successive legs $i=0,1,2$ write $`F_i`$ for the gain and $`U_i=1/F_i`$. Let $`\Theta_0`$ be the angle for the first leg alone. Then
```math
 \boxed{\displaystyle
 \frac{(1+\sqrt{F_0})^2}{\Theta_0^2}
 \frac{U_1-U_2+\sqrt{U_0}(U_0-U_1)}
 {(1-U_0)(1-U_0^{2/3})(U_0^{2/3}+\sqrt{U_0})}
 \longrightarrow\frac54 .}
```

Indeed the next launch has $`\zeta_{\rm next}=-\sqrt R\,\zeta+O(\epsilon)`$ because $`\exp(rL_*)=-\sqrt R`$. Its initial proper-time rate is $`R\epsilon(1+O(\sqrt\epsilon))`$. For this fixed number of legs it follows that
```math
 U_i=R+2R\Re(\mathcal M\zeta)(-\sqrt R)^i
      +\tfrac53 RC\ell\epsilon^{2/3}(R^{2/3})^i+O(\epsilon).
```
The differences cancel the constant. Their weighted sum with weight $`\sqrt R`$ cancels the oscillation. Using $`\sqrt{U_0}`$ instead changes the sum by $`O(\epsilon)`$ since each difference is $`O(\sqrt\epsilon)`$. The remaining leading term is
```math
 \tfrac53 RC\ell\epsilon^{2/3}(1-R^{2/3})(R^{2/3}+\sqrt R).
```
By section 3, $`G/T\sim R\ell\epsilon^{2/3}/(2A)`$ and $`(1+\sqrt{F_0})^2 G/(T\Theta_0^2)\to3/4`$. Using $2CA=1-R$ gives the result since $`0\lt R<1`$. The cancellation uses the same clock throughout. The small differences require increasingly precise readings, and the assumptions about ray selection and the continuation still apply.

Run **python3 -I -B metric/check_flash.py** for [exact algebraic checks](check_flash.py) and [output](flash_results.txt). The limits use the analytical arguments above. See also the [numerical comparison](rayfocus.md#6-three-returns-with-an-oscillating-clock), the [exact fit in a complete spacetime](fit.md) and [a way to tell the two geometries apart](axis.md).
