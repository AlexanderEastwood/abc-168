# When are the translations forced?

The [expanding torus](torus.md) uses two spatial translations. **Within a larger orthogonal class, the field equations force those translations** when the cosmological constant is zero or positive. For negative cosmological constant there is a local exception. Two freely chosen gravitational wave polarizations can leave the entire setting, both gauge connections and all their joint scalar invariants with gravity unchanged. Smooth periodicity on the angular torus removes that exception in a global product chart.

This is a restriction on solutions of given Einstein and Hopf equations. It leaves open more general metrics with cross terms or angle-dependent transverse scale.

With angular variation of the scale, see the [sign tests](tests.md) and [local rigidity near warped solutions](near.md).

An [alternative theorem](null.md) allows angular variation of the scale and cross terms in exchange for a hypothesis on one family of light fronts.

## 1. Assumptions and the missing symmetry

Take the [Clifford setting](torus.md#2-an-exact-expanding-solution) with $Q=dx^2+dy^2$, and write $x^1=x,x^2=y$. The other two coordinates $z^A$ form a Lorentzian base. Consider
```math
g=b_{AB}(z,x,y)\,dz^A dz^B + a(z)^2(dx^2+dy^2),\qquad a>0.
```
At the outset any smooth base coefficients of Lorentzian signature are allowed. The angular scale $a$ is constant on the angular slices. This last condition is an assumption. The equal orthogonal scales themselves are natural in the [paired ambiguity](torus.md#what-the-dynamical-equations-add), where nontrivial associated angles require equal nonzero strains.

Use the [Einstein and setting equations](silent.md#1-field-equations) with positive $`\kappa,\sigma,\gamma`$, adding $`\Lambda g`$ to the Ricci source. On the two orthogonal blocks we require
```math
\mathrm{Ric}_{AB}=L_b b_{AB},\qquad
\mathrm{Ric}_{ij}=L_s a^2\delta_{ij},\qquad
\mathrm{Ric}_{Ai}=0,\qquad
L_b=\Lambda-\frac{\kappa\gamma}{2a^4},\quad
L_s=\Lambda+\frac{\kappa\sigma}{a^2}+\frac{\kappa\gamma}{2a^4}.
```
The angular flux density of the setting is $`\sqrt{-\det b}(\sigma+\gamma/a^2)\partial_i\Phi`$. Its divergence has a term proportional to the Euclidean Laplacian of $`\Phi`$, which is radial in the ambient five-space. The two first derivatives of $`\Phi`$ are independent. Tangential projection therefore gives exactly $`\partial_i\det b=0`$.

## 2. A null direction emerges from the equations

Put $`U_i=b^{-1}\partial_i b`$. These matrices are trace-free by the determinant condition and self-adjoint for $b$. The trace-free angular Ricci equation gives
```math
\mathrm{tf}_{ij}\mathrm{tr}(U_i U_j)=0 .
```
Here $`\mathrm{tf}`$ removes the Euclidean angular trace. Indeed the Christoffel symbols mixing the two distributions are
```math
\Gamma^A_{Bi}=\tfrac12(U_i)^A{}_B,\quad
\Gamma^i_{AB}=-\frac{\partial_i b_{AB}}{2a^2},\quad
\Gamma^A_{ij}=-a b^{AB}a_B\delta_{ij},\quad
\Gamma^i_{Aj}=\frac{a_A}{a}\delta^i_j .
```
The purely angular Christoffel symbols vanish. In $`\mathrm{Ric}_{ij}`$ the traced angular derivative term vanishes by $`\mathrm{tr}U_i=0`$. Apart from multiples of $`\delta_{ij}`$ only $`-\mathrm{tr}(U_i U_j)/4`$ remains.

In a $b$-orthonormal basis these matrices have the form $`\left(\begin{smallmatrix}p&q\\-q&-p\end{smallmatrix}\right)`$, with squared trace pairing $2(p^2-q^2)$. Two vectors in this Lorentzian two-plane of the same norm squared and orthogonal to one another must lie on one null line unless both are zero. Thus wherever some $`\partial_i b\ne0`$, both derivatives are multiples of $`\ell\otimes\ell`$ for a common null covector $`\ell`$ on the base. This follows also by taking $`p=\pm q`$ and lowering the first index with $b$.

Work locally on that open set. Choose $`\ell`$ smoothly by using a nonzero row of a nonzero derivative. Differentiating $`b^{-1}(\ell,\ell)=0`$ in $x$ and $y$ gives $`b^{-1}(\partial_i\ell,\ell)=0`$ since the derivative of $b$ is proportional to $`\ell\otimes\ell`$. Thus $`\partial_i\ell`$ is proportional to $`\ell`$. Its line is independent of the angles. A coordinate $u$ on the two-dimensional base may be chosen with $du$ in this line by integrating its one-dimensional kernel. With any complementary base coordinate the base metric now has zero second diagonal component, and the mixed component is nonzero and independent of the angles. Integrating that component along each constant-$`u`$ curve gives a new base coordinate $v$ in which
```math
b=-2\,du\,dv+H(u,v,x,y)\,du^2 .
```
These changes use only base coordinates.

## 3. The local alternative

In these coordinates direct substitution gives, with angular Laplacian $`\Delta`$,
```math
\begin{aligned}
\mathrm{Ric}_{vv}&=-2a_{vv}/a,\qquad
\mathrm{Ric}_{vi}=0,\qquad
\mathrm{Ric}_{ui}=-H_{iv}/2,\\
\mathrm{Ric}_{ij}
&=\big[2a_u a_v+H a_v^2+a(2a_{uv}+H_v a_v+H a_{vv})\big]\delta_{ij},\\
\mathrm{Ric}_{uv}&=-H_{vv}/2-(2a_{uv}+H_v a_v)/a,\\
\mathrm{Ric}_{uu}&=H H_{vv}/2+
(H_v a_u+(H H_v-H_u)a_v-2a_{uu})/a-\Delta H/(2a^2).
\end{aligned}
```
The $vv$ and $ui$ equations imply $`a_{vv}=H_{iv}=0`$. An angular derivative of either angular diagonal equation gives $`a_v^2 H_i=0`$. By definition of this patch at least one $`H_i`$ is nonzero. Hence $`a_v=0`$ throughout it. The angular equation now requires
```math
\Lambda+\kappa\sigma/a^2+\kappa\gamma/(2a^4)=0.
```
For $`\Lambda\ge0`$ this is impossible. Therefore the angular derivatives of $b$ all vanish and the [warped classification](mass.md) applies.

For $`\Lambda<0`$ there is exactly one positive radius solving this equation. Thus $a$ is constant on the patch. The remaining equations require exactly
```math
H=L_b v^2+l(u)v+h(u,x,y),\qquad \Delta h=0 .
```
Conversely any such functions give solutions with the same fixed setting, including the case of no angular dependence. This wave geometry has known precedents in direct-product Kundt waves on Plebański–Hacyan backgrounds. See [Kadlecová et al., §III C, equation 3.12](https://arxiv.org/pdf/0905.2476#page=10). Here the source and the deduction of this local alternative come from the specified Einstein–Hopf system.

For any $`\Lambda`$ each component of $b$ in the original chart is harmonic in $x,y$. This holds on the varying patches by the formula for $H$ and because the coordinate transformations used only the base. It holds trivially in the interior of the zero-derivative set. These two open sets have dense union and the angular Laplacian is continuous. Consequently if the base components are smooth periodic functions on a full angular torus in a product chart, they are independent of the angles by integration by parts. The same holds on the entire angular plane if the components are bounded there, by the Liouville theorem for harmonic functions.

A [boost around one cycle](boost.md) illustrates why a global orthogonal chart matters for the periodic result.

## 4. What the waves can hide

For a local example choose
```math
l=0,\qquad h=P(u)(x^2-y^2)+2S(u)xy
```
for arbitrary smooth real functions $P,S$. In the convention $`R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}+\cdots`$, one has $`R_{uiuj}=-\partial_i\partial_j h/2`$. This is an arbitrary symmetric trace-free tidal block. At $x=y=v=0$ an observer with velocity $`(\partial_u+\partial_v)/\sqrt2`$ and transverse orthonormal axes reads that block divided by $2a^2$. The product solution has zero mixed tidal block. Indeed its two Ricci eigenspaces are parallel, whereas in the wave solution $`(\nabla_u Q)_{ui}=H_i/(2a^2)`$, which is nonzero wherever $`H_i\ne0`$. The eigenspaces are intrinsic since $`L_b<0=L_s`$.

Nevertheless the setting and gauge connections agree in fixed coordinates for every profile, and even **all joint scalar contractions** with gravity agree. Center on any event and set $`u=u_0+\epsilon U`$, $`v=v_0+V/\epsilon`$ with $`\epsilon>0`$, keeping $x,y$ fixed. Each finite metric jet in the new coordinates converges at the event as $`\epsilon\to0`$ to that of
```math
-2\,dU\,dV+L_b V^2dU^2+a^2(dx^2+dy^2).
```
The angular setting and its pulled-back connections are unchanged by this transformation. Every continuous natural scalar built from finitely many of these jets and defined also at the limiting product has the same value before the transformation and hence the product value. In particular this includes polynomial contractions of curvature, gauge curvature and their covariant derivatives to any finite order. As in the [null-wave calculation](silent.md), a labelled observer retains information that scalar contractions can lose. The wave exception requires negative $`\Lambda`$ and does not give smooth nonconstant periodic waves on the stated torus.

Run `python3 -I -B metric/check_rigid_base.py` for the [exact tests](check_rigid_base.py) and [saved output](rigid_base_results.txt). They check the local Ricci formulas, angular projection, exceptional wave source and tidal tensor on rational jets. The symmetry and compactness arguments above are analytical.
