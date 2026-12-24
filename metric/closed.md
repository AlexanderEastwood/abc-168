# Which closed surfaces permit the ambiguity?

Within one class of compact preparations we can derive the **Clifford surface type** without choosing it in advance. This does not determine the periods or select a particular number of windings.

Take a connected closed surface $`\Sigma`$ with Riemannian metric $q$, isometrically immersed in $S^4$ by a minimal map $`\Phi`$. Use it as the setting on a product of a Lorentzian base and $`\Sigma`$, independent of the base variables $z$. Consider the [Einstein–Hopf equations](rigid_base.md#1-assumptions-and-the-missing-symmetry) with positive couplings and arbitrary constant $`\Lambda`$. Suppose
```math
g=b_{AB}(z,x)\,dz^A dz^B + a(z)^2 q_{ij}(x)\,dx^i dx^j,
```
where $x$ denotes points on $`\Sigma`$. Assume the orthogonal product chart on the base extends across the full surface, with a uniform angular scale at each base point. The base block is allowed to depend on the surface position.

We show that $q$ has constant Gaussian curvature and $b$ is independent of $x$. Consequently the only possible case here with **inequivalent associated settings** from the [paired transport argument](torus.md#1-what-the-data-leave-open-locally) has a Clifford torus as image, possibly covered multiple times.

## 1. How the field equations restrict the surface

The pullback is $Q=q$ extended by zero on the base. The coefficients $`L_b,L_s`$ of the Ricci sources are unchanged from [the flat angular case](rigid_base.md#1-assumptions-and-the-missing-symmetry). In the setting equation the angular Laplacian is replaced by the Laplacian of $q$. Minimality makes the Laplacian of the immersion radial, and the tangential terms still require $`\partial_i\det b=0`$.

Write $K$ for the Gaussian curvature of $q$ and $`\Delta_q`$ for its divergence-of-gradient Laplacian. The [null-line argument](rigid_base.md#2-a-null-direction-emerges-from-the-equations) applies unchanged. At any point use normal coordinates for $q$. The only extra curvature term is $`Kq_{ij}`$ in angular Ricci. This term is pure trace. Thus wherever the angular derivative of $b$ is nonzero, we can choose base coordinates such that $`b=-2du\,dv+Hdu^2`$. In [the resulting Ricci equations](rigid_base.md#3-the-local-alternative) replace $`\delta_{ij}`$ by $`q_{ij}`$, add $`Kq_{ij}`$ to angular Ricci, and replace the angular Laplacian by $`\Delta_q`$. The $vv$ and $ui$ equations still imply $`a_{vv}=H_{iv}=0`$.

If $`a_v`$ vanishes on an open set, the angular trace equation there is $`K=a^2 L_s`$. Thus $K$ is locally constant in the angles. If $`a_v\ne0`$ we may choose $a$ itself as the second null-chart coordinate. Indeed $a=c(u)v+d(u)$ with $`c\ne0`$, and replacing the first coordinate by a primitive of $du/c(u)$ restores the mixed coefficient $-1$. Renaming the first coordinate $u$, the equations become
```math
K+H+a H_a=\Lambda a^2+\kappa\sigma+\frac{\kappa\gamma}{2a^2},\qquad H_{ia}=0 .
```
Consequently
```math
H=\frac{\Lambda a^2}{3}+\kappa\sigma+\frac{\mu(u)}a
    -\frac{\kappa\gamma}{2a^2}-K(x).
```
The $ua$ equation holds directly. In the $uu$ equation, subtract $`H L_b`$ to obtain
```math
-\frac{H_u}{a}-\frac{\Delta_q H}{2a^2}=0,\qquad
\Delta_q K=2\mu'(u).
```
The two sides depend on different coordinates, so $`\Delta_q K`$ is locally constant. This calculation is related to the Robinson–Trautman reductions of [Giacomini and Ortaggio, §§4.3 and 5.3](https://arxiv.org/pdf/1907.02563#page=10). Here the surface metric is also the pullback of the chosen immersion and the quartic coupling is positive.

On the interior where $b$ has zero angular derivative, the angular Einstein equation makes $K$ locally constant directly. The open sets treated so far have dense union, by taking the nonzero sets and interiors of zero sets at each split. Thus $`d_\Sigma\Delta_q K=0`$ everywhere by continuity. Since the surface is closed and connected, integration first gives $`\Delta_q K=0`$ and then constant $K$.

Wherever $b$ varies in the angular directions the angular derivative of its trace equation now gives $`a_v^2 H_i=0`$, hence $`a_v=0`$. Consequently $`K=a^2L_s`$ throughout this patch and $a$ is constant, since $`\Lambda a^2+\kappa\sigma+\kappa\gamma/(2a^2)=K`$ has only finitely many positive roots. As in the flat angular calculation, $`\Delta_q H=0`$. Thus each original component of $b$ is harmonic in the surface coordinates on this open set, and trivially so on the interior of its complement. By continuity and compactness it is independent of $x$. The [warped calculation](mass.md) now applies with $`\kappa\sigma`$ replaced by $`\kappa\sigma-K`$ in the angular equation and the formula for $f$.

## 2. Which settings remain?

[Kenmotsu's classification, Theorem 1](https://doi.org/10.1090/S0002-9939-1983-0706526-5) gives the local possibilities for minimal immersions of constant Gaussian curvature into the round unit four-sphere. There is the totally geodesic case $K=1$, the Veronese case $K=1/3$ and the Clifford case $K=0$.

The first two give no inequivalent associated angle. The totally geodesic case has zero second fundamental form. The Veronese immersion has circular curvature ellipse. For example represent it by the trace-free symmetric matrix $`\sqrt{3/2}(pp^\top-I/3)`$ for a unit vector $p$ in three dimensions. Rotations fixing $p$ act transitively on tangent directions and preserve normal lengths. The curvature ellipse therefore has constant radius. Apply [the parallel normal rotation argument](surface_probe.md#1-the-family). Local congruence by a constant target isometry on one patch extends to the connected surface by analytic continuation. Indeed in local constant-curvature coordinates the immersion coordinates solve $`\Delta_q \Phi=-2\Phi`$ and are analytic, also apparent from the explicit local models and the analyticity of local isometries of constant-curvature surfaces.

In the remaining case every open patch is locally Clifford. After a fixed target rotation the image lies in a single Clifford torus on one patch and therefore everywhere by analytic continuation of its defining polynomial equations. The immersion is a local diffeomorphism onto the torus. Compactness makes it a surjective finite covering. Thus among these compact preparations a nontrivial associated ambiguity requires this particular surface type. The [rectangular examples](torus.md#5-counting-the-unseen-alternatives) exhibit such ambiguities. Other scales, cross terms and noncompact surfaces lie outside the deduction.

Run `python3 -I -B metric/check_closed.py` for [curvature and model checks](check_closed.py) and the [saved output](closed_results.txt).
