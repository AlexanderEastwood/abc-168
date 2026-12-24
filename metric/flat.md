# How much of a sphere can a sharing cost recover?

Suppose the detector can point anywhere on the unit four-sphere. Calibrate small motions at one unit of cost per radian. **An opposite setting then costs at most two units. If it costs exactly two, the cost of every pair is its straight chord length.** In a complete geodesic spectral extension the convex hull is then a flat five-dimensional ball.

For example, one reading of $1.98$ between opposite settings guarantees that **every** pair costs at least 98 percent of its straight chord length, under the hypotheses below. A reading equal to the full chord at even one nonzero angle determines all pair costs exactly.

The four-sphere is the space of Hopf settings. The ball describes information costs. Its dimension gives no spacetime dimension or gravitational field equation. The assumptions on the cost and on how the three moves rotate the settings matter.

## 1. Assumptions and result

Use the [dense rotation assignment](densehopf.md#2-a-rational-assignment-with-dense-image) for A, B and C. Let $`p:S^4\to X`$ assign a site in a spectral space to each setting. Write $d(x,y)$ for the cost of one binary wire between $p(x)$ and $p(y)$, namely their distance. This is a two-site cost. It imposes no formula for sharing among three sites outside a Euclidean flat. Assume that the sites are distinct, that simultaneous application of any of the three rotations preserves $d$, and that
```math
 L=\sup_{x\ne y}\frac{d(x,y)}{\arccos(x\cdot y)}<\infty .
```
One can equivalently use a uniform bound for sufficiently small angular separations and subdivide arcs. By continuity and density, $d$ is invariant under $SO(5)$. This group is transitive on ordered pairs of fixed angle, by matching orthonormal frames and choosing the orientation on the complement. Accordingly write $`d(\theta)`$ for the distance at angle $`\theta`$ and $`D=d(\pi)`$.

We use the [spectral extension and squared midpoint results in ATG](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L708-L723). They allow the distance to be measured in a complete geodesic $`\mathrm{CAT}(0)`$ extension, meaning that geodesic triangles admit the Euclidean upper comparison on distances. See also the [original curvature theorem](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/curvature.tex#L174-L179). This is an assumption about the *kind* of cost. The three matrices alone do not imply it.

With $`C(\theta)=2\sin(\theta/2)=|x-y|`$ the unit chord, the bounds are
```math
 \boxed{\max(0,D-L)C(\theta)\le d(\theta)\le L C(\theta).}
```
In particular $`D\le 2L`$. If the fractional shortfall $`\epsilon=1-D/(2L)`$ is small, **every chord** has cost between $`(1-2\epsilon)L C(\theta)`$ and $`L C(\theta)`$. The upper bound is the circular Wirtinger comparison. For context see [Gromov on Wirtinger inequalities](https://www.ihes.fr/~gromov/wp-content/uploads/2018/08/6110.pdf#page=7). We give a derivation and a separate quantitative converse.

## 2. The chord upper bound

Here is a proof using only the squared comparison. Put
```math
 g(\theta)=L^2 C(\theta)^2-d(\theta)^2,\qquad 0\le\theta\le\pi.
```
We first derive a crossing inequality for $g$, without assuming that it is nonnegative.

Take unit-circle points $`A,B,C_1,D_1`$ at angles $`0,\alpha,\theta,\theta+\alpha`$ with $`0<\alpha<\theta\le\pi`$. The chords $`AC_1`$ and $`BD_1`$ intersect at respective fractions $t,1-t$ from their first endpoints, by reflection. Equating the two interpolants, or taking their components perpendicular to the angle bisector at $`(\theta+\alpha)/2`$, gives
```math
 \frac{t}{1-t}
 =\frac{\sin((\theta+\alpha)/2)}{\sin((\theta-\alpha)/2)} .
```
Put $`\beta=\arccos(\cos(\theta+\alpha))`$. In the target, take the same fractions along the two geodesics between the corresponding sites. Their squared distance is nonnegative. Applying squared distance comparison first on one segment and then on the other bounds it above by
```math
 2t(1-t)d(\alpha)^2+(1-t)^2d(\beta)^2+t^2d(\theta-\alpha)^2
 -2t(1-t)d(\theta)^2.
```
The comparison at any fraction follows from midpoint comparison by dyadic subdivision. For Euclidean chords scaled by $L$ this expression is zero since the chords intersect. Subtracting yields
```math
 g(\alpha)+\frac{1-t}{2t}g(\beta)
 +\frac{t}{2(1-t)}g(\theta-\alpha)\le g(\theta).
```

For a regular polygon with $2m$ sides put $`h=\pi/m`$, $`s_i=\sin(ih/2)`$ and
```math
 u_i=\frac{g(ih)}{s_i^2},\qquad 1\le i\le m,\quad m\ge2.
```
Use $`\theta=ih`$, $`\alpha=h`$ in the crossing inequality. Since $`s_{i+1}s_{i-1}=s_i^2-s_1^2`$, it becomes
```math
 u_i\ \ge\ \frac{s_1^2}{s_i^2}u_1+
 \left(1-\frac{s_1^2}{s_i^2}\right)\frac{u_{i-1}+u_{i+1}}2
 \qquad (2\le i\le m),
```
where $`u_{m+1}=u_{m-1}`$ by reflection. A minimum strictly below $`u_1`$ is impossible since every right side gives $`u_1`$ positive weight. Thus
```math
 \frac{d(ih)}{s_i}\le\frac{d(h)}{s_1}\le \frac{Lh}{\sin(h/2)} .
```
Let $`m\to\infty`$ approximating any chosen angle by grid points. This proves $`d(\theta)\le L C(\theta)`$ by continuity. In particular $g$ is nonnegative. The crossing inequality now gives $`g(\alpha)\le g(\theta)`$, so the squared shortfall is nondecreasing.

## 3. From antipodes to all short distances

Now use a geodesic polygon with possibly unequal sides. Choose any positive increments $`t_1,\ldots,t_n`$ summing to $`\pi`$. Starting at angle zero mark them successively around a great circle, then repeat them on its opposite half. Join the corresponding sites by geodesics. [Reshetnyak's majorization theorem, 9.56](https://anton-petrunin.github.io/book/arXiv.pdf#page=137) gives planar points $`z_0,\ldots,z_{2n}=z_0`$ with successive distances equal to the prescribed side lengths and all diagonals at least their original lengths. Indeed an arc corresponding to a geodesic side has the same length as that side and cannot have any shorter chord.

Set $`w_i=(z_i-z_{i+n})/2`$ for $`0\le i\le n`$. Then
```math
 |w_i|\ge D/2,\qquad w_n=-w_0,\qquad
 |w_i-w_{i-1}|\le d(t_i).
```
Two vectors of length at least $D/2$ making angle $`\alpha`$ have distance at least $`D\sin(\alpha/2)`$ by the cosine rule. The angles between successive directions must add to at least $`\pi`$ since the first and last are opposite. Thus
```math
 \pi\le 2\sum_i\arcsin\left(\min\{1,d(t_i)/D\}\right).
```

For $`0<\theta<\pi`$ take $`m=\lfloor\pi/\theta\rfloor`$ increments equal to $`\theta`$. Divide the remainder $`r=\pi-m\theta`$ into $N$ equal increments, omitting them if $r=0$. Since $`d(r/N)\le Lr/N`$, letting $N$ grow gives
```math
 \pi\le 2m\arcsin\left(\min\{1,d(\theta)/D\}\right)+2Lr/D.
```
In particular $`d(\pi/m)\ge D\sin(\pi/(2m))`$ for $`m\ge2`$. More generally, put $`a=D/(2L)\le1`$. For $a>1/2$ we obtain
```math
 d(\theta)\ge D\sin\left(\frac{\theta-(r/m)(1/a-1)}{2}\right)
 \ge D(2-1/a)\sin(\theta/2).
```
Indeed $`0\le r/m\le\theta`$ and sine is concave from zero to $`\pi/2`$. This is the claimed lower bound. For $`a\le1/2`$ it is enough to use nonnegativity. Both endpoints follow by continuity.

### Equality at a single angle is enough

Even if the experiment cannot compare antipodes directly, one angular step can constrain the entire geometry. For $`t=\theta/2`$ and $`0<\theta\le\pi`$ we have
```math
 \boxed{
 g(\pi)\,\sin^2 t\, (1-t\cot t)\ \le\ g(\theta)\ \le\ g(\pi).
 }
```
The factor on the left is strictly positive. Thus matching the chord upper bound at **any one nonzero angle** forces equality at all angles.

For the proof put $`v_i=u_i-u_1`$ in the polygon recurrence from section 2. Then $`v_1=0`$, $`v_m\ge0`$, and
```math
 v_i\ge \left(1-\frac{s_1^2}{s_i^2}\right)
             \frac{v_{i-1}+v_{i+1}}2
 \qquad(2\le i\lt m).
```
The sequence $`b_i=1-i\tan(h/2)\cot(ih/2)`$ has endpoints $`b_1=0,b_m=1`$ and satisfies the same recurrence with equality. Indeed for $`c_i=\cot(ih/2)`$, elementary angle addition gives
```math
 \left(1-\frac{s_1^2}{s_i^2}\right)
 \frac{(i-1)c_{i-1}+(i+1)c_{i+1}}2
 =i c_i-\frac{\sin h}{2s_i^2}.
```
The difference $`v_i-v_m b_i`$ vanishes at the endpoints and cannot have a negative minimum because the two neighbor weights sum to strictly less than one. Consequently
```math
 u_i\ge b_i u_m+(1-b_i)u_1 .
```
As $`ih\to\theta>0`$ with $`m\to\infty`$, $`b_i\to1-t\cot t`$. Since $`u_1\ge0`$, $`b_i\le1`$ and $`u_m=g(\pi)`$ this proves the claimed lower bound. The upper bound follows from monotonicity in section 2. As $`\theta\downarrow0`$ the factor multiplying $`g(\pi)`$ is asymptotic to $`\theta^4/48`$. Section 5 gives a family showing that the fourth power cannot be replaced by a smaller exponent in a uniform lower bound.

## 4. A quantitative filling and the equality case

Rescale the unit ball in $`\mathbb R^5`$ by $L$ for the domain metric. The chord upper bound makes $p$ on its boundary 1-Lipschitz. [Kirszbraun's extension theorem for curvature-bounded spaces, Theorem 5.1](https://arxiv.org/pdf/1012.5636#page=9) extends it to the whole ball, since the domain is Euclidean and the target is complete $`\mathrm{CAT}(0)`$. We may take the target to be the closed convex hull of the sites, itself complete and $`\mathrm{CAT}(0)`$.

For **every** such extension $F$ and all points $u,v$ of the unscaled unit ball,
```math
 0\le L|u-v|-d_X(F(u),F(v))\le 2(2L-D).
```
For $`u\ne v`$ extend their straight segment to a full chord with endpoints $x,y$ in the order $x,u,v,y$. Subtract the upper bounds on the two outer pieces from the lower bound on the full chord. The deficit is at most $`(2L-D)|x-y|\le 2(2L-D)`$, as required. This is an additive bound on a filling. At positive deficit we make no claim that its image is convex or exhausts the hull.

If $D=2L$, every distance in the ball is preserved after scaling. The image of the ball is compact and convex by uniqueness of geodesics. Each point lies on a chord joining two setting sites, so the image equals their convex hull. The extension is unique for the same reason. In particular the induced distance comes from the straight chords of the radius-$`L`$ sphere inside Euclidean five-space.

A direct radial construction is also possible. For $u=t x$ with $`0\le t\le1`$, $x$ unit, place $R(u)$ at fraction $(1+t)/2$ along the geodesic from $p(-x)$ to $p(x)$, choosing one axis at the origin. The squared distance comparison on that segment gives
```math
 d_X(R(u),F(u))^2\le(1-t^2)(L^2-D^2/4).
```
Indeed $F(u)$ is at distances at most $L(1+t)$ and $L(1-t)$ from the two ends. Interpolate their squares with weights $(1-t)/2,(1+t)/2$, then subtract $(1-t^2)D^2/4$. Thus the radial construction agrees with the filling at equality.

## 5. A control against overinterpretation

The [existence theorem for Euclidean prices](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex#L39-L58) allows any real Hilbert space. For $`0\lt a\le1`$, take the sites
```math
 p_a(x)=L\left(a x,\sqrt{\frac{1-a^2}{2}}\,x x^{\mathsf T}\right)
```
using the Euclidean and Frobenius norms in an orthogonal sum. Direct subtraction yields
```math
 d_a(\theta)=L C(\theta)\sqrt{a^2+(1-a^2)\cos^2(\theta/2)}.
```
Thus $`g(\theta)=4L^2(1-a^2)\sin^4(\theta/2)`$. Every member has the same best local calibration $L$ and every prescribed rotation is an isometry. Yet $D=2La$ can take any positive value up to $2L$. The linear dependence of the uniform additive error on the antipodal deficit has the correct order, since the boundary itself already incurs that deficit.

For this example an explicit extension in the convex hull is $`F_a(tx)=t p_a(x)+(1-t)c_a`$ for $`0\le t\le1`$, where $`c_a`$ is the average of the ten sites of the positive and negative coordinate axes. Its two components are zero and $`L\sqrt{(1-a^2)/2}\,I/5`$. Put $`P_x=xx^{\mathsf T}-I/5`$. For unit $x,y$ and $`s,t\in[0,1]`$,
```math
 \|t P_x-s P_y\|_F^2
 =\tfrac45(t-s)^2+2ts(1-(x\cdot y)^2)\le 2|t x-s y|^2.
```
This proves the required Lipschitz bound. In contrast, the radial geodesics between opposite sites have distinct midpoints for different axes when $`a<1`$. An exact common center cannot in general be inferred from near equality.

Thus maximizing opposite-setting separation at fixed local calibration selects the chord geometry in this model. The maximization is an extra physical hypothesis. Pure angular distance fails even the four-point test $`D\le\sqrt2\,d(\pi/2)`$, but a sphere of settings inside a spectral space is consistent. No curved spacetime has been derived.

Run **python3 -I -B metric/check_flat.py** for [finite consistency checks](check_flat.py) and [output](flat_results.txt). The extension and all-angle arguments use the proof above.
