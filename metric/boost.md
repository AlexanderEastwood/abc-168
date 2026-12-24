# A periodic torus with hidden waves and a resonance condition

Smooth periodicity kills the [constant-radius gravitational waves](rigid_base.md#3-the-local-alternative) in a **global orthogonal product chart**. What if the same orthogonal coordinates exist only locally? A lap of the torus can act on the two remaining coordinates by a Lorentz boost. The metric is then periodic in a chart with cross terms. We get an exact alternative.

* In the family below nonzero smooth waves through a neighborhood of the compact leaf exist **if and only if** $`\alpha L_y/(2\pi)`$ is rational. Here $`\alpha`$ is the boost per unit coordinate length around the $x$ cycle.
* For any prescribed finite order, a wave solution and a locally product solution can have identical metric derivatives through that order on an entire compact torus. Yet no neighborhood of it has the same geometry.
* The complete setting and gauge histories agree, as do joint scalar polynomial contractions of every finite order. An observer measuring the mixed tidal tensor away from the torus can see the difference.

The result requires $`\Lambda<0`$. It uses a compact angular leaf. The third spatial direction is local. The resonance concerns the specified family of metrics and boundary conditions, without a selection claim for the arithmetic matrices.

If the angular planes need only form a surface at the central torus, [curl modes can occur even at an irrational boost ratio](pell.md).

## 1. One global periodic chart

Keep the [Clifford setting](torus.md#2-an-exact-expanding-solution) at angle zero, positive couplings, and take $x,y$ periodic with lengths $`L_x,L_y`$ that are integer multiples of $`\sqrt2\pi`$. Choose the unique $p>0$ with
```math
\Lambda+\frac{\kappa\sigma}{p}+\frac{\kappa\gamma}{2p^2}=0,\qquad
K=\kappa(\sigma/p+\gamma/p^2)>0 .
```
Fix $`\alpha>0`$. Take $(s,t)$ on a small square centered at zero, and a real smooth periodic function $B(s,x,y)$ independent of $t$. Define
```math
\eta=ds-\alpha s\,dx,\qquad \zeta=dt+\alpha t\,dx,\qquad
g=-2\eta\zeta+(-Kt^2+B)\eta^2+p(dx^2+dy^2).
```
The setting is fixed along the Lorentzian $(s,t)$ planes, so timelike observers preserving the setting exist. Also $s+t$ is a time function on a sufficiently small common neighborhood when $`|B(0,x,y)|\le1`$. On the central torus its differential has inverse-metric norm squared $`-2-B<0`$, and compactness gives the neighborhood.

On the angular cover put $`u=e^{-\alpha x}s`$, $`v=e^{\alpha x}t`$. Then
```math
g=-2\,du\,dv+(-Kv^2+h)\,du^2+p(dx^2+dy^2),\qquad
h(u,x,y)=e^{2\alpha x}B(e^{\alpha x}u,x,y).
```
Translation of $x$ by $`L_x`$ at fixed global coordinates scales $(u,v)$ by $`(e^{-\alpha L_x},e^{\alpha L_x})`$. The function $h$ need not be periodic at fixed $u$. In these local coordinates the [Ricci calculation](rigid_base.md#3-the-local-alternative) shows that all field equations hold precisely when $`h_{xx}+h_{yy}=0`$ with $u$ fixed. Indeed $`L_b=-K`$, $`L_s=0`$, and the angular flux factor is constant. Equivalently
```math
\boxed{\left[(\partial_x+\alpha(2+s\partial_s))^2+\partial_y^2\right]B=0.}
```

The angular plane is integrable, spanned by
```math
E_x=\partial_x+\alpha s\partial_s-\alpha t\partial_t,\qquad E_y=\partial_y .
```
This is the upper Ricci eigenspace and hence intrinsic. Its leaf $s=t=0$ is a compact torus. There are no other compact leaves in this chart. On one, the maxima of $s^2,t^2$ would have to be stationary along $`E_x`$, forcing both to vanish. Following the angular plane around the $x$ cycle on the compact leaf acts on a small transverse section by
```math
(s,t)\longmapsto(e^{\alpha L_x}s,e^{-\alpha L_x}t).
```
This is the return map of nearby leaves, with domain taken small enough for one trip. The $y$ cycle acts trivially. The derivatives of return maps are conjugated by changes of transverse coordinates, and relabelling cycles preserves the image group. Thus the smallest positive logarithm of a growing eigenvalue, $`\alpha L_x`$, is intrinsic. A product foliation has identity return maps, so the global orthogonal product assumption cannot be reinstated by changing coordinates.

## 2. Why a rational number appears

Take the angular Fourier mode of $B$ of frequency $`(k,l)=(2\pi n/L_x,2\pi m/L_y)`$ and denote its coefficient by $b(s)$. The wave equation for this coefficient is
```math
[(ik+2\alpha+\alpha s\partial_s)^2-l^2]b=0.
```
On each side of zero put $`\xi=\log|s|`$. This gives a constant coefficient ODE. When $`l\ne0`$ the two powers of $`|s|`$ have exponents
```math
-2-ik/\alpha\ \pm\ |l|/\alpha .
```
The minus exponent is unbounded at zero in the sense that the corresponding solution diverges, so its coefficient vanishes. For $l=0$ the repeated power and its logarithmic partner also cannot occur. Smoothness of the remaining power at zero requires $k=0$ and $`j=|l|/\alpha-2`$ a nonnegative integer. Indeed a nonintegral real part leads to divergence upon sufficient differentiation, and an integral real part with nonzero imaginary part still oscillates at the corresponding derivative. Matching both sides gives a single multiple of $s^j$. Thus the only allowed modes are real combinations of
```math
s^j\cos(2\pi m y/L_y),\qquad s^j\sin(2\pi m y/L_y),\qquad
m\ge1,\quad j\ge0,\quad \alpha(j+2)=2\pi m/L_y.
```
This proof treats every smooth Fourier coefficient directly. No analyticity assumption or interchange of an infinite Taylor expansion is required.

If $`\alpha L_y/(2\pi)`$ is irrational every coefficient vanishes. If it is $P/Q$ in lowest terms then every $`j\ge0`$ with $Q$ dividing $j+2$ supplies a wave at $m=P(j+2)/Q$. Conversely every individual mode, or finite linear combination of such modes, solves the equations. Even for **one fixed rational rate**, admissible orders $j$ are unbounded.

## 3. Infinite scalar agreement and arbitrarily long agreement of metric derivatives

Compare $B=0$ with
```math
B=s^j\cos(2\pi m y/L_y)
```
at the same allowed rate and periods. For any specified order $N$, choose $j>N$. Since the difference of the metrics is $`B\eta^2`$, all their derivatives through order $N$ coincide on the compact torus, in fact on $s=0$. For a fixed rational rate the entire metric jet at $s=0$ does distinguish profiles in this family. If all derivatives agree there, each smooth Fourier coefficient of the difference vanishes to every order, and the preceding mode argument makes it zero.

For $`s\ne0`$ write $`l=2\pi m/L_y`$. Then $`h=u^j e^{lx}\cos(ly)`$. The angular Hessian at fixed $u$ has eigenvalues $`\pm l^2 |u|^j e^{lx}`$, so by the [tidal formula](rigid_base.md#4-what-the-waves-can-hide) the block $`R_{uiuj}=-h_{ij}/2`$ is nonzero. The product has zero mixed curvature between its two Ricci eigenspaces. In the wave an observer with unit timelike velocity in the lower eigenspace measures a nonzero angular tidal block because its $u$ component cannot vanish. Thus there is no isometry of any open neighborhood to the product.

The setting and both gauge connections depend only on the same $x,y$ in every solution, including along noncontractible loops. The [local boost limit](rigid_base.md#4-what-the-waves-can-hide) at each event shows that all joint scalar polynomial contractions of the gravity and gauge tensors and their covariant derivatives agree with the product values. These scalar data remain insufficient even off $s=0$. This is compatible with finite-order propagation results in a global orthogonal product and gives no failure of uniqueness from full gravitational Cauchy data.

Run `python3 -I -B metric/check_boost.py` for [the checks](check_boost.py) and [saved output](boost_results.txt).
