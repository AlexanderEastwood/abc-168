# Five beams, four blind rays and a spinor quartic

**If five initially parallel beams leave one event in distinct directions and all keep their launch area, the Weyl tensor vanishes at that event.** Assume a smooth four-dimensional Einstein spacetime, geometric optics, infinitesimal beams and no focal point on the measured segments. The geometry can vary in time. The beams can travel different distances. Their affine lengths need not be known for this zero test.

**Four directions can fail even along entire rays.** [Section 4](#4-four-blind-rays-in-an-exact-vacuum) constructs a local analytic vacuum with a nonzero tide at the source and four distinct outgoing beams whose entire transverse Jacobi matrices stay equal to the identity. Even a finite row of freely falling clocks can miss an independently prescribed tidal component at each clock when all their links include such beams.

Here directions are points on the observer's sky. Opposite spatial directions count separately. The [three-line test](invisible.md#6-three-more-readings-that-can-expose-a-hidden-tide) assumes a static vacuum and counts *unoriented* spatial lines. There is no conflict. The five-beam result is a guarantee for **any** five distinct directions. The static example uses two pairs of opposite directions. [Section 6](#6-any-four-rays-in-a-one-sided-vacuum) gives failure for **any** four directions in a one-sided vacuum. It also shows how two genuinely different Weyl tensors can give identical area histories over the entire sky.

The one-beam equality and the four principal null directions are classical. See [Korzyński and Serbenta, Theorem III.1](https://arxiv.org/pdf/2111.12789#page=8) on area and [Chrobok and Perlick, equations (17)–(18)](https://arxiv.org/pdf/gr-qc/0012088#page=8) on the sky distortion field. We give the calculation in the conventions of this experiment, a conditioning bound and exact finite-path examples. No priority claim is intended.

## 1. What a short beam measures

Use signature $(-,+,+,+)$ and $`R(X,Y)=[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}`$. Choose a future unit velocity $V$ at the launch event, a unit spatial direction $n$ and initial affine tangent $k=V+n$. Write $W(X,Y,Z,T)$ for the Weyl part of $g(R(X,Y)T,Z)$. For $`\mathrm{Ric}=\lambda g`$, the constant-curvature part makes no contribution to
```math
 S(X,Z)=g(R(X,k)k,Z)=W(X,k,Z,k),\qquad X,Z\perp V,n .
```
Transport the two-dimensional screen parallel along the central ray, modulo $k$. The matrix $S$ is symmetric and trace-free.

For an initially parallel beam, the transverse Jacobi matrix satisfies $J''=-SJ$, $J(0)=I$ and $J'(0)=0$. Before a focus, $B=J'J^{-1}$ stays symmetric and $B'=-B^2-S$. At positive affine length $L$ the [log area deficit](invisible.md#from-one-area-ratio-to-a-transverse-curvature) is
```math
 d(L)=-\log\det J(L)=\int_0^L(L-s)\|B(s)\|_F^2\,ds .
```
Hence $d(L)=0$ forces $B$ and $S$ to vanish throughout the segment. Conversely $S=0$ along the segment gives $J=I$. Since $B(s)=-s S(0)+O(s^2)$,
```math
 d(L)=\frac{L^4}{12}\|S(0)\|_F^2+O(L^5).
```
The coefficient is a short-distance limit. It need not be the result of dividing one finite reading by $L^4$.

## 2. The sky as a spinor

Identify the observer's rest frame with oriented Euclidean three-space. Introduce real matrices $E,H$ by
```math
 E(X,Z)=W(X,V,Z,V),\qquad
 H(X\times Y,Z)=W(X,Y,Z,V),\qquad Q=E+iH .
```
Both are symmetric and trace-free. For $H$ its trace vanishes by the first Bianchi identity and its antisymmetric part vanishes by the three mixed trace equations for $W$. The purely spatial part is
```math
 W(X,Y,Z,T)=-E(X\times Y,Z\times T).
```
Indeed, a spatial algebraic curvature tensor is a symmetric form on pairs of cross products. Its spatial Ricci contraction equals its matrix trace times the identity minus that matrix. The Weyl trace equations make this contraction $E$, giving the identity. Thus $Q$ specifies the whole Weyl tensor. Conversely these formulas for any such $E,H$ satisfy the curvature symmetries and trace equations.

For a nonzero complex pair $u=(a,b)$ write
```math
 N=|a|^2+|b|^2,\qquad
 n=\frac{(2\mathrm{Re}(\bar a b),2\mathrm{Im}(\bar a b), |a|^2-|b|^2)}{N},
 \qquad
 w=(a^2-b^2,\ i(a^2+b^2),\ -2ab).
```
The first map is the standard complex Hopf map. Each sky direction corresponds to one complex projective point $[a:b]$. Directly, $`m=w/N=A+iB_0`$ has $`m\cdot m=0`$, $`m\cdot\bar m=2`$ and $`m\times n=i m`$. Hence $`A,B_0`$ are an oriented orthonormal screen. Complex contractions below are bilinear.

Since $`S(m,m)=2E(m,m)+2H(m\times n,m)`$, the *binary quartic* in the spinor coordinates is
```math
 P(a,b)=w^{\mathsf T}Qw,\qquad
 \boxed{\ S(A,A)+iS(A,B_0)=\frac{P(a,b)}{N^2},\qquad
 \lim_{L\downarrow0}\frac{d(L)}{L^4}=\frac{|P(a,b)|^2}{6N^4}\ } .
```
Indeed $`S(m,m)=2(S(A,A)+iS(A,B_0))`$ and $`\|S\|_F^2=2|P|^2/N^4`$. A common spinor phase $`e^{i\theta}`$ multiplies $m$ by $`e^{2i\theta}`$ and $P$ by $`e^{4i\theta}`$. This coordinate change leaves the area invariant. Even the complex screen component is unchanged by $`u\mapsto-u`$. A [sign correction for internal spinors](spinlift.md) therefore cannot be read off from this beam. The sky here is a two-sphere. An identification of internal detector states with physical sky directions would require additional input.

Writing $`P=\sum_{j=0}^4 c_j a^{4-j}b^j`$, one obtains
```math
 \begin{aligned}
 c_0 &=Q_{11}-Q_{22}+2iQ_{12},& c_4 &=Q_{11}-Q_{22}-2iQ_{12},\\
 c_1 &=-4(Q_{13}+iQ_{23}),& c_3 &=4(Q_{13}-iQ_{23}),\\
 c_2 &=6Q_{33}.
 \end{aligned}
```
These five numbers determine $Q$. In particular a nonzero Weyl tensor has at most four distinct zeros on the sky, counting the possible point $[0:1]$. Every area-preserving beam gives one zero. This proves the five-beam assertion.

Only in Ricci-flat vacuum does vanishing Weyl here imply vanishing of the full curvature at launch. For example, a spacetime of nonzero constant curvature passes all the area tests. The result gives no assertion of flatness on an open set and assumes a field equation.

## 3. How close directions affect the test

For unit spinors $`u_j`$ representing five distinct sky directions let $`\theta_{ij}`$ be their angular separations. Put $`[u,v]=u_1v_2-u_2v_1`$. The Hopf formula gives $`|[u_i,u_j]|=\sin(\theta_{ij}/2)`$. Then
```math
 \|Q\|_F\le\frac12\sum_{j=1}^5
 \frac{|P(u_j)|}{\prod_{i\ne j}\sin(\theta_{ij}/2)} .
```
To see this, interpolate the quartic as
```math
 P(u)=\sum_j P(u_j)\prod_{i\ne j}\frac{[u,u_i]}{[u_j,u_i]} .
```
The expression agrees at five points, so the quartics coincide. Give polynomials the norm $`\|P\|_*^2=\sum_j |c_j|^2/\binom4j`$. The displayed coefficients give $`\|P\|_*^2=4\|Q\|_F^2`$. This is the squared Euclidean norm of the symmetric coefficient tensor, with $`\binom4j`$ entries of value $`c_j/\binom4j`$ for each $j$. A product of four unit linear forms has norm at most one since symmetrization averages permutations of a unit tensor. The triangle inequality finishes the estimate.

The moduli in this bound can be obtained from the short-distance coefficients. For finite paths use instead $`|P(u_j)|=\|S_j(0)\|_F/\sqrt2`$ and the [single-beam derivative bound](invisible.md#a-stability-estimate), provided its hypotheses hold. The bound worsens as directions coalesce.

## 4. Four blind rays in an exact vacuum

Use the [analytic static vacuum construction](invisible.md#2-a-family-of-exact-static-vacua). We change only its initial data. On the plane $z=0$ choose a positive real analytic harmonic function $F(x,y)$ near one and set
```math
 u=f=2\log F,\qquad v=4\log F,\qquad
 h=dz^2+q,\qquad q|_{z=0}=e^{2v}(dx^2+dy^2),\qquad
 u_z=q_z=0 .
```
Indeed $`\Delta v=-4|\nabla F|^2/F^2=-|\nabla f|^2`$ in the Euclidean plane. This is exactly the initial constraint. The analytic Cauchy argument and constraint propagation apply without requiring polynomial data. We get
```math
 g=-e^{2u}dt^2+e^{-2u}h=e^{2u}(-dt^2+\gamma),
 \qquad \gamma=e^{-4u}h,\qquad \mathrm{Ric}_g=0 .
```
Uniqueness makes reflection $`z\mapsto-z`$ an isometry. The optical plane is totally geodesic with induced metric $dx^2+dy^2$. Its straight lines lift to null geodesics. Locally their coordinate travel times and endpoint angles are Euclidean.

For any unit straight line in this plane write $r$ for Euclidean arclength, $`T=\partial_t+\partial_r`$, and let $U$ be the in-plane unit transverse vector in the optical metric. Set $`w_0=e^{-f}`$. The null screen component with unscaled arguments is
```math
 e^{-2f}g(R(U,T)T,U)=-f''+(f')^2=\frac{w_0''}{w_0},
```
where primes mean $r$ derivatives. To verify it, the induced spacetime on the reflection plane is $e^{2f}(-dt^2+dx^2+dy^2)$ and is totally geodesic. Its connection differs from the flat one by $`X(f)Y+Y(f)X-\langle X,Y\rangle_{\rm flat}\nabla_{\rm flat} f`$. Insert the constant fields $U,T$ with $T$ null and orthogonal to $U$. The coefficient of $U$ in $R(U,T)T$ is $-T(Tf)+(Tf)^2$ as asserted. Rescaling to affine tangent and unit screen preserves vanishing. Reflection makes the cross term with the normal zero. Vacuum makes the normal diagonal entry the negative of the tangential one.

Now take $`F=1+\epsilon xy`$ near the origin with $`\epsilon\ne0`$. On both coordinate axes $`w_0=1`$. Thus all four outgoing rays along $`\pm e_1,\pm e_2`$ have **zero screen curvature at every point** and $J=I$ for every sufficiently short length. At the origin $du=0$ and the spatial frame is orthonormal. The static tide there is the Hessian of $u$ by the [tidal formula](optical.md#6-a-gravity-test-from-the-averages-alone). Its only nonzero entries are $`E_{12}=E_{21}=2\epsilon`$, using reflection and zero trace. Thus full curvature is present at the common launch event.

## 5. An entire line of clocks with undistorted links

Place finitely many distinct clocks at $`(x_j,0,0)`$. Choose arbitrary sufficiently small real numbers $`t_j`$. The same construction can realize $`E_{12}=E_{21}=t_j`$ independently at each clock, all other entries zero. Keep all clocks stationary, freely falling and at unit rate, and keep every first arrival time, endpoint direction and parallel-beam Jacobi matrix the same as in flat space.

Indeed take $`F=1+\mathrm{Im}\,p(x+iy)`$ for a real-coefficient polynomial $p$ such that
```math
 p'(x_j)=0,\qquad p''(x_j)=t_j/2 .
```
For example set $`p'(x)=\prod_j(x-x_j)\,D(x)`$ and interpolate the values $`D(x_j)=t_j/(2\prod_{i\ne j}(x_j-x_i))`$. Along the entire axis $F=1$. At the clocks $dF=0$, $`F_{xx}=F_{yy}=0`$ and $`F_{xy}=t_j/2`$, giving the stated tides. Each axial ray has $`w_0''=0`$ identically. The optical transverse axes are parallel along the ray since the plane is flat and totally geodesic. The conformal correction to transport of either transverse axis is a multiple of the null tangent since $f$ is constant along the ray. Thus the screen comparison even agrees in the fixed endpoint axes.

For a given finite layout, scale the sites into a common small analytic ball and undo the scaling as in [the earlier construction](invisible.md#5-from-linear-measurements-to-exact-equality). To justify the order, first fix the degree of the polynomial space needed, at most twice the number of sites. The local analytic family near zero polynomial has a common ball. In that ball the straight optical segments between sufficiently central sites are unique minimizers for small coefficients by the same normal-neighborhood estimate. After shrinking, the interpolation still works since the sites are distinct. The required smallness can depend on the layout. Neither a complete spacetime nor an extension to arbitrary graphs of links is claimed.

A triangle gives a useful contrast **inside this harmonic family**. Put three noncollinear unit-rate stations in the optical plane with the closed triangle in the coordinate patch. Suppose an initially parallel beam keeps its area without a focus on each straight side. Then $`w_0''=0`$ on each side. The endpoint values $`w_0=1`$ make $F=1$ on the whole boundary. Harmonicity makes $F=1$ throughout the triangle by the maximum principle, and analyticity extends that equality on the connected patch. Uniqueness for the analytic initial value problem gives a flat neighborhood. This conclusion exploits the particular plane data above.

Allowing a curved optical plane changes the conclusion. [A full triangle of links](beamtriangle.md) can then be indistinguishable from flat space in all of these beam tests.

## 6. Any four rays in a one-sided vacuum

A stronger counterexample uses a characteristic initial value theorem. Its domain matters. We obtain a smooth metric near the vertex that is Ricci-flat **on and inside the local future null cone**. Vacuum outside that region is not asserted. The static examples above hold in a full open vacuum neighborhood.

**Prescribe any algebraic Weyl tensor $`W_*`$ at the vertex.** In a suitable one-sided vacuum its screen curvature along *every* outgoing ray is constant in a parallel screen, equal to the prescribed initial matrix
```math
 S_*(X,Z)=W_*(X,k,Z,k).
```
Here constancy is along each individual ray. Different directions in general have different matrices.

### Building admissible cone data

Work first on Minkowski space with metric $`\eta`$ and vertex zero. For a position vector $x$ define the self-adjoint map $`A_x`$ and entire function $`F_0`$ by
```math
 \eta(A_x X,Z)=W_*(X,x,Z,x),\qquad
 F_0(t)=\sum_{j=0}^{\infty}\frac{(-1)^j t^j}{(2j+1)!}.
```
Use an auxiliary smooth Lorentzian metric near zero
```math
 C_x(X,Z)=\eta(F_0(A_x)X,F_0(A_x)Z).
```
Indeed $`A_0=0`$, and $`A_x x=0`$ gives $`C_x(x,\cdot)=\eta(x,\cdot)`$. This radial identity puts $C$ in normal coordinates. Differentiating $`C_{ij}(x)x^j=\eta_{ij}x^j`$ gives $`\partial_k C_{ij}\,x^j=\eta_{ik}-C_{ik}`$, hence $`\Gamma^i_{jk}x^jx^k=0`$. Thus $x=rk$ is a null geodesic with affine parameter $r$.

At $x=rk$ the operator $`A_x`$ preserves $`k^\perp`$ and acts by $`r^2 S_*`$ on its Euclidean screen quotient. An angular derivative of $rk$ gives $r$ times an initial screen vector. The induced angular metric at this direction in an initially orthonormal angular basis is therefore
```math
 \gamma(r)=D_*(r)^{\mathsf T}D_*(r),\qquad
 D_*(r)=rF_0(r^2 S_*).
```
In particular $`D_*''=-S_*D_*`$, $`D_*(0)=0`$, $`D_*'(0)=I`$. This is a beam from a **point** used to set the cone data. The measurement will still use an initially parallel beam.

### Why the vacuum solution realizes the whole matrix

Apply [Chruściel, Theorem 1.2](https://arxiv.org/pdf/1209.1971#page=2) to $C$, also [published in Forum of Mathematics, Sigma](https://doi.org/10.1017/fms.2013.8). The theorem gives a smooth metric solving vacuum in the local causal future with the same cone, the same affine parameter $r$, and angular metric $`\Omega^2\gamma`$, for a positive smooth factor $`\Omega`$. At the vertex the new metric is a positive multiple of $`\eta`$ because it has the same null cone. By constant rescaling arrange equality there, hence $`\Omega(0)=1`$ from the leading angular term.

In a parallel screen starting at the given basis, let $D$ be the actual angular Jacobi matrix. It has $D(0)=0$, $D'(0)=I$ and $`D^{\mathsf T}D=\Omega^2D_*^{\mathsf T}D_*`$. For sufficiently small positive $r$ this implies $`D=O\Omega D_*`$ with $O$ orthogonal and $`O\to I`$. The matrix $D'D^{-1}$ is symmetric since the Jacobi equation preserves $`D^{\mathsf T}D'-D'^{\mathsf T}D=0`$. Also $`D_*'D_*^{-1}`$ is symmetric by its construction. Thus the skew term $O'O^{-1}$ vanishes and $O=I$.

Vacuum implies $`\mathrm{tr}(D''D^{-1})=0`$ and $`\mathrm{tr}(D_*''D_*^{-1})=0`$. Subtracting with $`D=\Omega D_*`$ gives
```math
 \Omega''+\Omega'\,\mathrm{tr}(D_*'D_*^{-1})=0,\qquad
 (\Omega'\det D_*)'=0 .
```
Since $`\det D_*\sim r^2`$ and $`\Omega'`$ is bounded, the constant is zero. Hence $`\Omega=1`$, and the actual screen curvature $-D''D^{-1}$ is exactly $`S_*`$. Continuity and section 2 identify the Weyl tensor at launch with $`W_*`$. This construction only prescribes the screen contraction on the cone. It does not assert that the full spacetime curvature is parallel.

### Two consequences for actual optical paths

* Given four distinct directions $`u_1,\ldots,u_4`$, choose the nonzero quartic $`P(u)=\prod_{j=1}^4[u,u_j]`$ and recover $Q$ from section 2. The corresponding $`W_*`$ now gives four entire curvature-free screens, hence four identity Jacobi matrices for initially parallel beams. This works for all sufficiently short segments and any smaller set of directions as well.
* Write the eigenvalues of $`S_*`$ as $`\pm\sigma`$, with $`\sigma=|P|/N^2`$. For the **initially parallel** experiment the two principal factors of $J$ are $`\cos(\sqrt\sigma\,r)`$ and $`\cosh(\sqrt\sigma\,r)`$. The product gives the exact area ratio up to the first focus. For known positive length this product determines $`\sigma`$ within this family, since $`\cos x\cosh x`$ decreases strictly for $`0\lt x<\pi/2`$ by $`\tan x>\tanh x`$. Still, replacing $Q$ by $`e^{i\alpha}Q`$ gives identical area histories on the whole sky on a common short interval. This change in $Q$ is distinct from choosing a spinor representative. The resulting spacetimes can differ even as pointed geometries. Take a real nonzero trace-free symmetric $Q$ and multiply by $i$. In the conventions of section 2, contracting the spatial, mixed and temporal parts gives $`W_{abcd}W^{abcd}=8(\|E\|_F^2-\|H\|_F^2)`$, which switches from positive to negative. Screen shape in fixed axes can reveal differences that area alone misses.

Both constructions compare ideal screen data exactly along the specified central rays. The initially parallel measurements on the cone are computed from the Jacobi equation there. A finite-width apparatus would probe surrounding points too.

Run **python3 -I -B metric/check_nullsky.py** for the [algebraic and numerical checks](check_nullsky.py) and [output](nullsky_results.txt). The local analytic existence and finite-length conclusions rest on the proof.
