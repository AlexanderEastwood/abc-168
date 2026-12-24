# Two independent gravitational parameters behind the same detector history

In the [Clifford torus family](torus.md), even the complete setting and both gauge transports can leave gravity undetermined. Here the surrounding geometry can also **twist**. The two transverse directions measured by the setting fail to form tangent planes to any family of surfaces. This occurs with positive couplings, zero cosmological constant and compact spatial slices.

**Even specifying the initial spatial metric and the total rate of volume expansion can leave two possibilities.** Both have the same initial spacetime Ricci tensor and the same setting at every proper time on the common interval. They have different directional expansion rates. The free gravitational initial data explain the ambiguity. The Einstein equations are still an input.

## 1. The metric and the field

Use the [Einstein–Hopf equations](silent.md#1-field-equations) with $`\kappa,\sigma,\gamma>0`$. We allow an extra term $`\Lambda g`$ on the right of the trace-reversed Einstein equation, including $`\Lambda=0`$. Write
```math
\eta=du+2n x\,dy,\qquad p=v^2+n^2,\qquad Q=dx^2+dy^2,
```
```math
g=F(v)\eta^2-2\eta\,dv+pQ,\qquad
F=\frac{\Lambda(v^4/3+2n^2v^2-n^4)+\kappa\sigma(v^2-n^2)-\kappa\gamma/2+\mu v}{p}.
```
Take $v>0$, $`n\ge0`$. The domain $F>0$ is the region with increasing transverse area used below. At $`\Lambda=0`$ it includes all sufficiently large $v$ for each $`n,\mu`$. For $n=0$ this reduces to the [expanding torus metric](torus.md#2-an-exact-expanding-solution) at $`\Lambda=0`$ after shifting $u$ by a function of $v$. A close precedent is [Giacomini and Ortaggio, equations 44–46](https://arxiv.org/pdf/1907.02563#page=9) for a flat-base NUT spacetime with a nonlinear sigma model. Their model omits the quartic term. Here that term contributes $`-\kappa\gamma/(2p)`$ to $F$. We make no priority claim for the underlying geometry.

Use any rotated Clifford map
```math
\Phi_\theta=2^{-1/2}(e^{i\sqrt2 X},e^{i\sqrt2 Y},0),
\qquad (X,Y)^\top=R_\theta(x,y)^\top .
```
The pullback metric is $Q$. The inverse metric on $dx,dy$ is $p^{-1}I$, and $`g^{-1}dx=p^{-1}\partial_x`$, $`g^{-1}dy=p^{-1}(\partial_y-2nx\partial_u)`$. The volume density is $p$. Hence the setting equation reduces to tangent projection of $`(\sigma+\gamma/p)p^{-1}(\partial_x^2+\partial_y^2)\Phi_\theta`$, zero because the Laplacian equals $`-2\Phi_\theta`$. The strict observer condition holds for the normal to $`v=\mathrm{const}`$ where $F>0$, as the setting is constant along it.

Put $b=g-pQ$. For arbitrary $F$, direct differentiation gives
```math
\mathrm{Ric}
=\left(\frac{F''}{2}+\frac{v F'}p+\frac{2n^2F}{p^2}\right)b
 +\left(vF'+\frac{v^2-n^2}{p}F\right)Q .
```
For instance use $`g^{-1}=-2\partial_u\partial_v-F\partial_v^2+p^{-1}[\partial_x^2+(\partial_y-2nx\partial_u)^2]`$ as a symmetric tensor and $`\Gamma^\lambda_{\lambda i}=\partial_i\log p`$. The required coefficients of $b,Q$ are $`\Lambda-\kappa\gamma/(2p^2)`$ and $`S=\Lambda p+\kappa\sigma+\kappa\gamma/(2p)`$ because $g^{-1}Q$ has two eigenvalues $1/p$ and two zeros. The angular equation is $v(pF)'-(pF)=pS$, with exactly the solution above. Differentiating the angular coefficient gives $2v$ times the first coefficient, so the remaining equation holds too.

One can also [derive this twisting family](geodesic.md) from the equations on a patch with an aligned twisting null geodesic congruence.

## 2. Local discrimination by gravity

For fixed model constants a local observer can recover $`n,\mu`$ from the metric, Ricci tensor and its first covariant derivative. Scalar curvature $`\mathcal R=4\Lambda+2\kappa\sigma/p`$ determines $p$. The larger mixed Ricci eigenvalue singles out the spacelike plane $`\mathcal H`$ spanned by
```math
E_1=p^{-1/2}\partial_x,\qquad E_2=p^{-1/2}(\partial_y-2nx\partial_u).
```
The eigenvalue gap is $`\kappa(\sigma+\gamma/p)/p>0`$. Project the bracket of an orthonormal pair spanning $`\mathcal H`$ to its orthogonal complement. The projection removes derivatives of the choice of basis within the plane. Its value is intrinsic up to orientation, and only first derivatives of the spectral projector are needed. With the indicated axes it equals $`-2n\partial_u/p`$. Thus at $n>0$ this plane is nonintegrable, ruling out an aligned warped product even locally.

Let $B^2$ denote its squared norm, $4n^2 F/p^2$. Since $`|\nabla p|_g^2=-4v^2F`$, on the expanding region
```math
F=\frac{p^2 B^2-|\nabla p|_g^2}{4p},\qquad
n^2=\frac{p^2 B^2}{4F},\qquad v=\sqrt{p-n^2}.
```
The formula for $F$ then gives $`\mu`$. In particular these parameters are genuine local geometric distinctions. For $n>0$ neither null direction in $`\ker Q`$ is hypersurface orthogonal on this region. Their normal forms can be taken as $`\eta`$ and $`dv-F\eta/2`$, and wedging each with its exterior derivative gives a nonzero three-form.

A second option uses [nine readings along one freely falling observer](nine.md) without assuming known couplings or measuring curvature derivatives.

## 3. One compact manifold for every positive twist parameter

See the [null foliation theorem](null.md) for a condition that excludes twist at zero cosmological constant.

For $n>0$ put $`z=(u-\int dv/F)/n`$ and $`ds=dv/\sqrt F`$. Then
```math
g=-ds^2+n^2 F(dz+2x\,dy)^2+pQ .
```
Fix $`L_x=\sqrt2\pi D_0`$, $`L_y=M L_x`$ for integers $`D_0\ge1`$, $`M\ge2`$, and $`L_z>0`$ with $`2L_xL_y/L_z`$ an integer. Identify
```math
(x,y,z)\ \sim\
\begin{cases}
(x+L_x,y,z-2L_x y),\\
(x,y+L_y,z),\\
(x,y,z+L_z).
\end{cases}
```
Here the three maps applied to the original point generate the identifications. They preserve $`dz+2x\,dy`$, and the commutator of the first two is a permitted central translation. Reducing $x,y$ and then $z$ gives a compact fundamental box. The action is free and properly discontinuous because the displacement of each of $x,y$ is an integer multiple of its period and only a discrete central translation remains when both vanish. This is a circle bundle over the rectangular two-torus.

The projection onto that two-torus is the same for all $`n>0,\mu`$. So are the setting and both block connections, which pull back along this projection. Every base winding can be lifted to a closed path by joining the endpoints inside a fiber. Thus at fixed periods the [spin identifications](torus.md#4-compact-spatial-slices-and-the-spin-signs) apply on all paths, including the central cycle whose projected path is constant. All allowed angles $`D_0 e^{i\theta}\in\mathbb Z[i]`$ give the same paired transport up to corresponding frames. For fixed $`\theta`$ even the maps themselves coincide across the gravitational family on a common proper-time interval.

The image subgroup of the map into the target Clifford torus is unchanged by the pullback because all base windings are attained. Consequently the [count up to relabelling](torus.md#5-counting-the-unseen-alternatives) survives. The reflection $`y\mapsto-y`$ used there now also reverses $z$, preserving the identifications and metric. For example $`D_0=5^j`$ gives $j+1$ inequivalent choices under relabelling for each member of this two-parameter family.

## 4. Matching the initial volume expansion too

Set $`\Lambda=0`$. Fix any $`p_0,L>0`$. For each $`n\in(0,\sqrt{p_0})`$ take $`v_0=\sqrt{p_0-n^2}`$ and choose the unique $`\mu`$ making $`F(v_0)=L^2/n^2`$. Take $s=0$ on that slice. All initial spatial metrics are $`L^2(dz+2x\,dy)^2+p_0 Q`$. The setting velocity vanishes and the entire spacetime Ricci tensor agrees there by section 1. The setting and gauge histories stay identical. Geometry measurements are additional information.

Write $`t=v_0/n>0`$, $`S_0=\kappa\sigma+\kappa\gamma/(2p_0)`$. The two equal expansion rates transverse to the circle fibers are $`H=Lt/p_0`$, and the fiber rate is $`F'(v_0)/(2\sqrt{F(v_0)})`$. Thus the logarithmic volume rate is
```math
\Theta=2H+\frac{F'(v_0)}{2\sqrt{F(v_0)}}
=\frac{3L}{2p_0}\,t+\frac{S_0+L^2/p_0}{2L\,t}.
```
Its minimum occurs at $`t^2=(p_0 S_0+L^2)/(3L^2)`$. Every larger value gives exactly two positive $t$ in this family with different directional expansion. The minimum itself gives one. At the minimum the three directional rates agree, and the two alternatives for a larger value have opposite signs of the trace-free expansion. Specifying the full initial expansion tensor distinguishes them. There is no violation of uniqueness for complete Einstein initial data.

Run `python3 -I -B metric/check_nut.py` for the [algebra checks](check_nut.py) and [results](nut_results.txt).
