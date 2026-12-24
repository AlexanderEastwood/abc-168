# How accurately can a finite clock experiment measure tides?

A [finite set of return times](optical.md#6-a-gravity-test-from-the-averages-alone) can miss arbitrarily large tidal forces if the geometry is allowed to change arbitrarily rapidly. What happens under quantitative smoothness bounds?

In three spatial dimensions **45 stations suffice for an error of order $`\eta^{2/5}`$** in the entire tidal matrix at the central station, when each normalized timing reading has absolute error at most $`\eta`$. Station placements may depend on the error bound. The coordinates are known exactly. The optical metric, clock rates, bending field and geodesics are unknown. For the smoothness class below, no fixed number of readings can improve the exponent, even allowing adaptive placement and distant stations. The constants in the lower bound can depend strongly on that number.

**Keeping both travel times separately improves the exponent to $1/2$.** One additional fixed clock suffices. In [section 6](#6-keeping-the-direction-improves-the-sharp-exponent) the lower bound applies even to unlimited oriented readings with bounded, potentially systematic errors.

## 1. Experiment and uniformity

Use the [stationary optical model](optical.md#3-the-stationary-geometry-assumption), with the [magnetic description of Gibbons et al.](https://arxiv.org/pdf/0811.2877#page=9), in a coordinate ball of radius one about $0$, with propagation in that ball. Use clocks inside the concentric ball of radius $1/4$. Write

```math
 g=N^2[-(dt-\beta)^2+a],\quad u=\log N,\quad
 a(Yv,z)=d\beta(z,v),\quad K(v,w)=a(Yv,Yw).
```

Choose coordinate time with $N(0)=1$. Assume smooth fields with a fixed common bound on

```math
 \|a\|_{C^6},\quad \|a^{-1}\|_{C^0},\quad
 \|u\|_{C^4},\quad\|\beta\|_{C^2},\quad\|K\|_{C^2},
 \qquad |\beta|_a\le 1-\sigma
```

for fixed $`\sigma>0`$. Use ordinary coordinate derivatives. For the lower bound take bounds allowing small perturbations of the flat unit model, with $`\sigma<1`$. A bound on $K$ and its first two derivatives is imposed directly. No uniform third derivative bound on $`\beta`$ is imposed. This distinction matters for sharpness.

One reading is the average around a triangle, in the [label normalization](optical.md#2-a-clock-at-only-one-end-of-each-trip) for known $b>0$,

```math
 \frac{W_x(y,z)}b
 =\frac{N(x)}{2}\,[S(x,y)+S(y,z)+S(z,x)] ,
```

where $S$ is the mean of the two directed travel times. Errors may have arbitrary signs. Define the target in the coordinate basis at $0$ by

```math
 \mathcal E=\nabla_a^2 u-du\otimes du+|du|_a^2 a+K/4.
```

It is the [stationary tidal form](optical.md#6-a-gravity-test-from-the-averages-alone) from [Costa and Natário, equation (120)](https://arxiv.org/pdf/1207.0465#page=36). The corresponding orthonormal frame is obtained with the inverse square root of $a(0)$. Uniform ellipticity makes this conversion locally Lipschitz. All constants below may depend on the stated bounds. No field equation is assumed.

## 2. The coordinate correction

For a fixed coordinate direction $v$ from the list below let $`\nu=\sqrt{a(v,v)}`$, $`G=\Gamma_a(v,v)`$ in these coordinates, and $`G_\perp=G-a(G,v)v/\nu^2`$. At midpoint $p$ define
```math
 B(p,v)=\nu K(v,v)+\frac{|G_\perp|_a^2}{\nu}.
```

For small $t>0$ the uniform short-leg expansion is
```math
 S(p-tv/2,p+tv/2)
 =\int_{-t/2}^{t/2}\nu(p+sv)\,ds-\frac{t^3}{24}B(p,v)+O(t^5).
```

Section 4 proves the error order. Add the two short legs and subtract the long one. The integral cancels, and the linear variation of $B$ cancels by symmetry. Thus

```math
 \begin{aligned}
 D_v(h)&=S(-hv,0)+S(0,hv)-S(-hv,hv),\\
 4D_v(h)/h^3&= B(0,v)+O(h^2),\\
 \boxed{K(v,v)}&=\frac{4D_v(h)}{\nu h^3}
 -\frac{|G_\perp|_a^2}{\nu^2}+O(h^2).
 \end{aligned}
```

Even flat Euclidean space in nonlinear coordinates can have $`G_\perp\ne0`$. Ignoring the second term would mistake a curved coordinate line for a physical bending effect.

## 3. A finite reconstruction

Let $`e_i`$ be the three coordinate vectors. Set

```math
 V=\{e_i\}\cup\{e_i+e_j:i\lt j\},\qquad
 M=\{0,\pm e_1,\pm e_2,\pm e_3\}.
```

Use the union of $hM$ and all $`h(m\pm v)`$ with $`m\in M,v\in V`$. There are 45 distinct sites. The checker uses 375 distinct clock-weighted averages, reusing each when it occurs again. For small $h$ each nontrivial triangle of distinct sites has semiperimeter between constant multiples of $h$ by the uniform speed bounds. The following procedure uses only a fixed number of readings.

1. For each noncentral site compare the readings based there and at $0$ on one triangle containing both. Take the log ratio to get $u$ at that site with error $`O(\eta/h)`$. At the center use zero. Divide triangle readings by the estimated rates. The resulting semiperimeters have error $`O(\eta)`$. Use [the five-site linear inversion](costsphere.md#3-why-five-stations-suffice) with any three extra sites per required pair to obtain $S$ with error $`O(\eta)`$. Only the needed triangles have to be read.
2. At $p=hm$, estimate $`a_p(v,v)`$ by $[S(p-hv,p+hv)/(2h)]^2$. This is $`a_p(v,v)+h^2 L(p,v)+O(h^4+\eta/h)`$ with $L$ uniformly $C^1$ by section 2, in the regime $`\eta\ll h`$. Polarize on $V$. Estimate first coordinate derivatives of $a$ at zero by centered differences of these estimates at $`\pm he_i`$. The $h^2 L$ term changes by $O(h^3)$ between opposite sites, so the derivative errors are $`O(h^2+\eta/h^2)`$. The usual Christoffel formula gives $G$ to that accuracy. Explicitly, $`a(G,e_k)=\partial_v a(v,e_k)-\frac12\partial_k a(v,v)`$ for constant coordinate vectors.
3. Compute $K(v,v)$ by section 2 and polarize. The defect divides absolute timing errors by $h^3$. Under the uniform bounds the remaining operations have bounded sensitivity if the metric estimate is sufficiently close.
4. Use centered first and second differences of $u$ at $`\pm hv`$ with the center. Polarize the directional second derivatives. Convert to the covariant Hessian by subtracting $du(G)$ in each direction. The errors in these second derivatives are $`O(h^2+\eta/h^3)`$. Insert all estimates into the tidal formula.

For any sufficiently small $h$ and $`\eta/h^3`$ this proves

```math
 \boxed{\|\widehat{\mathcal E}-\mathcal E\|
 \le C\left(h^2+\eta/h^3\right).}
```

Choosing $`h=\eta^{1/5}`$ in these units gives the claimed exponent. With exact readings one may take $h$ arbitrarily small, subject to the assumed smoothness and placement accuracy.

## 4. Why the expansion is uniform

Here all estimates are local on a compact interior ball. Uniform ellipticity and the speed gap localize short minimizing paths, because their lengths are at most a fixed multiple of endpoint separation. Smooth positive Randers length admits minimizing arcs there, by compactness of bounded-speed paths and convexity in velocity, followed by the usual smooth geodesic equation. Equivalently one minimizes its squared speed integral with fixed parameter interval, obtaining constant Randers speed and the regular Euler equation away from zero speed. In the fixed-interval argument the momentum has bounded weak derivative by the Euler equation. The positive definite velocity Hessian of half the squared Randers speed off zero gives smooth ordinary dynamics there, and the constant nonzero speed keeps the momentum away from zero. In the $a$-arc parameter we obtain the [magnetic equation](optical.md#derivation). We detail the expansion because Taylor bounds involving uncontrolled higher derivatives of $`\beta`$ could give a different claim.

### From magnetic lengths to Riemannian chords

Write $r$ for the Riemannian distance between the two endpoints. Use Fermi coordinates along the short unit-speed $a$-geodesic $c(s)$, $`0\le s\le r`$, made from a parallel orthonormal frame and the normal exponential map. The metric is identity on $c$, with first derivatives zero there. Indeed all connection coefficients vanish on the line by parallel transport, symmetry of the connection and the radial geodesic equation in normal directions. These coordinates can be taken on a uniform small tube with bounded metric derivatives up to second order. The geodesic and frame equations and their first three variations have bounded coefficients on a fixed short interval by the assumed bounds on $a$. The initial coordinate Jacobian is uniformly invertible, so shrinking the tube gives uniform inverse bounds.

Parameterize a minimizing magnetic arc $`\gamma=c+w`$ with constant $a$-speed $`\ell/r`$, where $`\ell`$ is its Riemannian length. Its speed is bounded. The equation in this parameter is $`\nabla_{\gamma'}\gamma'=(\ell/r)Y\gamma'`$. With endpoint displacement zero, the bounded coordinate acceleration from the magnetic equation gives $`\|w'\|_\infty=O(r)`$ and $`\|w\|_\infty=O(r^2)`$. In the frame along $c$ put $`f(s)=Y_{c(s)}c'(s)`$. The equation first gives $`\ell/r=1+O(r)`$ from the velocity estimate, then
```math
 w''=f(s)+O(r)=f(0)+O(r).
```

In fact $`\ell-r=O(r^3)`$, since $`\ell^2/r=\int|\gamma'|_a^2=r+\int |w'|^2+O(r^5)`$ by the Fermi metric and the endpoint conditions. Consequently $`\ell-r=\tfrac12\int |w'|^2+O(r^5)`$. All unmarked integrals in this calculation are from $0$ to $r$.

Vary the line through $c+q w$, $`0\le q\le1`$. The change in one-form integral equals

```math
 \int\langle f,w\rangle\,ds
 +\tfrac12\int (d\beta)_c(w,w')\,ds + O(r^5).
```

The error uses only the Lipschitz bound on $`d\beta`$ and $`\int |w|^2=O(r^5)`$. The second integral is itself $O(r^5)$. Indeed $w(s)=s(s-r)f(0)/2+O(r^3)$ and $w'(s)=(s-r/2)f(0)+O(r^2)$, so the leading parallel terms vanish in the alternating form.

Let $`J(s,t)=\min(s,t)-st/r`$ be the Dirichlet inverse kernel of $-d^2/ds^2$ on the interval. The quadratic functional $`\tfrac12\int|w'|^2+\int\langle f,w\rangle`$ is minimized at $`w_*=-J f`$. Since $`(w-w_*)''=O(r)`$, its excess at $w$ is $`\tfrac12\int|w'-w_*'|^2=O(r^5)`$. Average the two directed lengths, equivalently use both signs of the one-form. The line integrals cancel and
```math
 S=r-\frac12\int\!\!\int J(s,t)\langle f(s),f(t)\rangle\,ds\,dt+O(r^5).
```

Now $`|f(s)|^2=K_{c(s)}(c',c')`$ has two bounded derivatives. Replace the dot product by the average of the two squared norms with $O(r^2)$ error, using $`|f(s)-f(t)|=O(r)`$. The first-order terms about $r/2$ integrate to zero by reflection. Since $`\int\!\!\int J=r^3/12`$, this yields
```math
 S=r-\frac{r^3}{24}K_{c(r/2)}(c',c')+O(r^5).
```

### From Riemannian chords to coordinate lines

For a short $a$-unit-speed curve of length $l$, its chord has length $`l-l^3\kappa^2/24+O(l^4)`$, with $`\kappa`$ its initial covariant acceleration norm. To see this expand the endpoint in normal coordinates about its start. The tangent has unit norm, the acceleration is perpendicular, and the third derivative has tangential component $`-\kappa^2`$ by differentiating the unit-speed condition. The derivative of the connection contracted three times with the tangent vanishes along radial geodesics. Squaring the displacement gives $`l^2-l^4\kappa^2/12+O(l^5)`$.

For the coordinate segment in section 2, $`\kappa=|G_\perp|_a/\nu^2`$ at its midpoint, which can replace the initial point at this accuracy. The remainder improves to $O(t^5)$ after replacing $l^3$ by $`t^3\nu^3`$ with midpoint speed. Indeed the segment length and the chord length divided by $`|t|`$ extend as even functions of $t$ with uniformly bounded fourth derivatives. For the chord use the norm at the initial endpoint of the inverse exponential vector divided by signed $t$. This vector is smooth through zero by integration of the first derivative, using the bounded first five variations of the geodesic equation from the $C^6$ bounds. Its limit is $`v\ne0`$. The geodesic midpoint and its oriented unit tangent in coordinates are $p+O(t^2)$ and $`v/\nu+O(t^2)`$ respectively, by the same smooth dependence and symmetry under exchanging endpoints, with the tangent taken in the direction of increasing coordinate parameter. Substitution in the magnetic formula proves section 2.

## 5. Why a fixed number of long trips cannot improve the exponent

A simple obstruction for a single scale is the lapse change $`u(x)=\lambda(x^1)^2`$ in a flat optical metric with $`\beta=0`$. Within distance $O(h)$ its effect on the readings is $`O(|\lambda|h^3)`$, though it changes the central tidal matrix by $`2\lambda e_1e_1^{\mathsf T}`$. Distant clock comparisons could reveal this change. To handle arbitrary placement we construct a different obstruction, with the lapse identically one.

For each fixed number $q$ of readings, every deterministic strategy, including one that chooses the next triangle from earlier answers, has worst-case error at least $`c_q\eta^{2/5}`$ for all sufficiently small $`\eta`$. This bound applies even with the Euclidean optical metric $a=I$ and $N=1$ given in advance. It concerns the symmetric readings, with the two circuit orientations averaged. The constant below deteriorates exponentially in $q$.

### A localized field with a gap in its line integrals

Choose a smooth nonnegative, nonzero function $A$ supported strictly inside $(1/4,1)$. Define for $`s\ge0`$
```math
 \psi(s)=-\frac1\pi\int_0^\infty A'(s+t)\frac{dt}{\sqrt t}.
```

This is smooth by differentiation under the integral, vanishes for $`s\ge1`$ and satisfies $`\psi(0)\ne0`$ by integration by parts. This elementary Abel inversion gives
```math
 \int_{\mathbb R}\psi(|p+\tau v|^2)\,d\tau=A(|p|^2)
 \quad\text{for }|v|=1,\quad p\perp v .
```
Indeed substitute $`z=\tau^2`$ and use $`\int_0^w [z(w-z)]^{-1/2}dz=\pi`$ in the double integral.

Set $`\alpha_x(v)=\psi(|x|^2)(x^1v^2-x^2v^1)`$, with superscripts denoting components. Its full line integral is $`(p^1 v^2-p^2 v^1)A(|p|^2)`$. In particular that integral and its translation derivatives vanish for lines at distance at most $1/2$ or at least $1$ from zero. For any constant vector $z$ a translation derivative is the integral of $`d\alpha(z,v)`$, since the endpoint term vanishes by compact support.

Take the one-form $`\beta_x(v)=\lambda h^2\alpha_{x/h}(v)`$ with fixed small $`\lambda>0`$. Its support lies in the ball of radius $h$. Its $C^2$ norm stays bounded and $K$ is $h^2$ times a fixed smooth matrix function of $x/h$, so the $C^2$ bound on $K$ also holds. Yet
```math
 \mathcal E(0)=\lambda^2 h^2\psi(0)^2\mathrm{diag}(1,1,0).
```

### Control of the minimizing paths

Take any nonzero Euclidean leg of length $`l\le1/2`$ whose **supporting line** has distance outside $(h/2,h)$ from zero. Write $c(s)=x+s v$ on $[0,l]$. We claim
```math
 |S(x,x+lv)-l|\le C h^5
```
uniformly, even if $l$ is much greater than $h$. It is important to account for the change of the fastest path itself.

Consider any competing path $`\gamma=c+w`$ no more costly for $`|dx|+\beta`$ than the segment, at constant Euclidean speed $L/l$. Put $`E=L-l\ge0`$. Since $`|\beta|\le C h^2`$,
```math
 E\le C h^2 l,\quad \int |w'|^2=(L^2-l^2)/l\le 3E,\quad
 \|w\|_\infty\le\sqrt{3lE}\le C h .
```
Write $`\Omega=d\beta`$. In the variation through $c+t w$ the integrand $`\Omega_{c+t w}(w,v+t w')`$ can be nonzero only on an interval of length at most $C h$, since $c$ must be within $C h$ of zero. Using $`|\Omega|\le C h`$ and $`|\partial\Omega|\le C`$ gives
```math
 \left|\int_\gamma\beta-\int_c\beta-\int_0^l\Omega_c(w,v)\,ds\right|
 \le C h E .
```
Here the term involving $w'$ uses $`h\|w\|_\infty\int|w'|\le C h l E`$ and the change in the form uses $`C h\|w\|_\infty^2`$.

The remaining linear term has absolute value at most $`C h^{5/2}\sqrt E`$. If the segment includes the full intersection of its line with the support ball, the full-line translation identity makes the integral of $`\Omega_c(z,v)`$ zero for every constant $z$. Subtract the value of $w$ at any point of the intersection. The oscillation there is at most $`\sqrt{6h E}`$. If the intersection is truncated, one endpoint of the segment belongs to the ball. Use $w=0$ at that endpoint for the same estimate. A segment missing the ball has zero linear term. Therefore the cost relative to the segment is at least
```math
 (1-C h)E-C h^{5/2}\sqrt E \ge -C' h^5 .
```
The same calculation works with $`-\beta`$. Averaging cancels the two line integrals, proving the claim.

### Defeating adaptive placement

Answer every query with the unperturbed flat reading. This fixes at most $3q$ supporting lines. Consider $3q+1$ scales $`h_j=h_0 2^{-j}`$ for $`j=0,\ldots,3q`$ with $`h_0=c\eta^{1/5}`$. Their open exceptional intervals $`(h_j/2,h_j)`$ are disjoint, so at least one scale avoids every line distance. At that scale every normalized reading changes by at most $`3C h^5/2\le\eta`$ for fixed small enough $c$. Thus the same replies are allowed in both geometries. Half their tidal separation is a worst-case lower bound, of order at least $`2^{-6q}\eta^{2/5}`$ with constants independent of $`\eta`$.

**Random placements.** The same exponent holds in worst-case expected error for randomized strategies. Use $6q+1$ scales, from $j=0$ through $6q$. On the flat replies each random seed excludes at most $3q$ scales. Averaging over the seeds, some single scale avoids all the queried line distances with probability at least $1/2$. Fix the corresponding perturbed geometry in advance. Use an error rule returning the flat answer whenever it is within tolerance and the true answer otherwise. With the same random seed the two experiments then have identical transcripts on that event. The sum of the two expected errors is at least half the tidal separation by the triangle inequality. Thus the larger expected error is at least a quarter of that separation, of order at least $`2^{-12q}\eta^{2/5}`$.

This proves the exponent for a fixed, sufficiently large reading budget. For symmetric averages alone it makes no sharpness claim for a budget increasing with precision, stronger derivative bounds or a class satisfying field equations. The construction deliberately exploits loss of orientation.

## 6. Keeping the direction improves the sharp exponent

Suppose the two circuit times around each triangle are kept separately, with error at most $`\eta`$ each in clock units. Then **46 stations give error $`O(\eta^{1/2})`$** on the same class. Even allowing arbitrarily many such readings cannot improve this exponent for the full tidal matrix under adversarial absolute errors.

Add one fixed station at $`e_1/8`$ to the shrinking 45-site pattern. Calibrate $u$ at each nearby site $`x\ne0`$ by comparing the two cyclic starts at $0$ and $x$ of a circuit through this anchor. These trips have durations bounded away from zero, so the error in each $u$ is $`O(\eta)`$. Estimate $`a,\Gamma`$ from nearby symmetric readings exactly as before. The errors in the Hessian and the connection are now at most $`O(h^2+\eta/h^2)`$. To achieve that accuracy for $K$, bypass the cubic defect.

Write $`T_h(l,m)`$ for the forward minus reverse clock time based at zero around $0,hl,hm$. Form
```math
 Z_h(l,m)=\frac{T_h(l,m)+T_h(-l,-m)}{2h^2}.
```
For each $`v\in V`$, choose $l,m$ with ordinary coordinate cross product $`l\times m=v`$. For cyclic $(i,j,k)$ take $`l=e_j,m=e_k`$ for $`v=e_i`$, and $`l=e_k,m=e_i-e_j`$ for $`v=e_i+e_j`$. The required signed sites belong to the pattern. We claim

```math
 Z_h(l,m)^2=[(d\beta)_0(l,m)]^2+O(h^2+\eta/h^2).
```

To see it, work first with exact data. In section 4 the individual directed leg length equals its Riemannian chord length plus the line integral along that chord and a quadratic correction independent of the sign of the one-form, with error $O(h^5)$. Hence the directed difference is twice that line integral up to $O(h^5)$. Replacing the chord by the straight coordinate segment changes the integral by a cubic term that cancels between the two triangles, up to $O(h^4)$. Indeed for a leg with displacement $h w$ and endpoints $O(h)$ from zero, the affine-parameter geodesic on $[0,1]$ differs from the segment by
```math
 \tfrac12 h^2 t(1-t)\Gamma_0(w,w)+O(h^3)
```
also in first derivative, by the geodesic equation. Vary between the paths as in section 4. The leading integral difference is $`h^3(d\beta)_0(\Gamma_0(w,w),w)/12`$, odd under $`w\mapsto-w`$. The error uses only a Lipschitz bound on $`d\beta`$.

Stokes' theorem now makes $`Z_h`$ the mean of $`\Omega_x(l,m)=(d\beta)_x(l,m)`$ over the two coordinate triangles, with uniform parameter area and error $O(h^2)$. The mean of the square differs from the square of the mean by $O(h^2)$ because $`\Omega`$ is Lipschitz. Crucially, **the square** has two uniformly bounded derivatives. In an oriented $a$-orthonormal frame the [three-dimensional identity](optical.md#what-the-coefficient-determines-in-three-spatial-dimensions) expresses $`BB^{\mathsf T}`$ by $K$. Every product of two components of $`\Omega`$ is then a linear combination of entries of this matrix with smooth metric coefficients. One may obtain the frame by Gram–Schmidt under uniform ellipticity. The two triangles are negatives of each other, so averaging the squared quantity cancels its linear terms. This proves the claim, adding $`O(\eta/h^2)`$ for timing errors when $`\eta/h^2`$ is small.

Polarize these six squared readings to obtain the outer product of $`(\Omega_{23},\Omega_{31},\Omega_{12})`$ in the coordinate frame. Compute $`K_{ij}=\sum_{k,l}\Omega_{ik}a^{kl}\Omega_{jl}`$ directly from those products. This avoids a sign choice or division by a possibly vanishing field. Taking $`h=\eta^{1/4}`$ gives the stated upper bound. The checker uses 690 individual oriented trips.

For the matching lower bound, keep $a=I$, $`\beta=0`$ and compare $u=0$ to
```math
 u(x)=c h^4 \phi(x/h),\qquad h=\eta^{1/4},
```
where $`\phi`$ is smooth, compactly supported, and equal to $(x^1)^2$ near zero. This has uniformly bounded fourth derivatives and changes the central tidal matrix by $`2c h^2 e_1e_1^{\mathsf T}`$. Every coordinate light time remains identical. All clock rate changes are at most $C c h^4$ for small $c$, so every oriented reading changes by at most $`\eta`$ by fixing $c>0$ sufficiently small. This last obstruction also applies to symmetric data.

Run **python3 -I -B metric/check_finiteclock.py** for [the finite checks](check_finiteclock.py) and [output](finiteclock_results.txt). The checker uses nonlinear coordinates on Euclidean space with a constant field, where the fastest arcs are circular helices. For arc length $s$, axial separation $z$, angular speed $w>0$ and $p^2=1-(z/s)^2$, the transverse chord has length $`2p\sin(ws/2)/w`$. The symmetric time is $`s-p^2(ws-\sin(ws))/(2w)`$ by the circular segment formula on the transverse projection. The code selects the short solution. These tests illustrate both estimators and the obstruction. The uniform estimates follow from the proof. These are deterministic error bounds within a chosen stationary model. No optimality of the station counts or priority is claimed.
