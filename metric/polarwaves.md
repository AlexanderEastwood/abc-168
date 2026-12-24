# What beam areas remember about a gravitational wave

A light beam can keep its area history while its shape changes. [The three-beam test](invisible.md#6-three-more-readings-that-can-expose-a-hidden-tide) compares a static vacuum with flat space. How much more can be recovered when neither candidate is flat and the gravitational field can change in time?

* **One launch event.** Two nonisometric analytic vacuum plane waves give identical areas of initially parallel beams in **every** direction at **every** affine distance in the tested interval. The curvature profiles differ even arbitrarily close to the launch.
* **Two beam preparations.** Along a given ray in analytic vacuum, also measuring the area from a point source at that event determines the transverse curvature history up to a single orthogonal change of screen axes.
* **Smooth fields.** Even finitely many launch times and all isotropic initial expansions can miss relative polarization. We construct smooth vacuum pulses with identical transfer of positions and velocities through the pulses.
* **All subintervals.** Along any affinely parametrized null geodesic in four spacetime dimensions, the areas of initially parallel beams launched at every parameter value determine the full transverse curvature history up to one constant orthogonal change of screen axes. Areas from point sources alone give the same conclusion. **Four controlled preparations** with known reference axes also suffice at one event for smooth fields, if three use anisotropic expansion. This last result assumes no Einstein equation.

These are ideal measurements along labelled rays. The affine parameter is calibrated. The data exclude the orientation of beam images. Recovering the two-dimensional curvature on one ray does not align different rays in a common physical frame. No priority or experimental claim is intended.

## 1. Recovering a matrix history from scalar areas

Work along a null geodesic in a smooth Lorentzian spacetime with a parallel orthonormal screen. Let $s$ be the launch parameter and $t$ the current parameter. Write the Jacobi equation as
```math
 J''=H(t)J,\qquad H=-\mathcal R=\kappa I+S(h),\qquad
 S(h)=\begin{pmatrix}h_1&h_2\\h_2&-h_1\end{pmatrix}.
```
Here $`\mathcal R`$ uses the [curvature convention of the beam test](invisible.md#6-three-more-readings-that-can-expose-a-hidden-tide), and primes differentiate in $t$. The trace component satisfies $`2\kappa=-\mathrm{Ric}(k,k)`$ for affine tangent $k$. The two-vector $h$ represents the trace-free part. In vacuum $`\kappa=0`$.

Use either initial condition
```math
 \begin{array}{c|cc}
 & J(s,s)&J'(s,s)\\\hline
 \text{parallel}&I&0\\
 \text{point source}&0&I
 \end{array}
```
and let $`D(t,s)=\det J(t,s)`$. For parallel rays this is the signed area ratio. For a point source it gives signed area per initial angular area with the specified affine normalization. Before a focus, $D$ is positive for $t>s$.

**Even unsigned exact areas suffice.** At a zero of $D$, a nonzero initial vector in the kernel of $J$ cannot be in the kernel of $J'$ by uniqueness. Moreover $`J^\mathsf{T}J'=(J')^\mathsf{T}J`$ by symmetry of $H$ and the initial conditions. Thus $J'$ maps the kernel of $J$ injectively into the orthogonal complement of $`\mathrm{im}\,J`$. Expanding the determinant in a basis adapted to that kernel shows that the order of vanishing is exactly the dimension of the kernel, either one or two. The zero is isolated. Restore the sign by switching it at every simple zero. The stability estimate below uses signed data.

### An area identity through focal points

Let $`Z=J'\,\mathrm{adj}(J)`$. The two-dimensional adjugate is linear, so
```math
 Z'=DH+(\det J')I,\qquad
 Z=\tfrac12 D'I+S(P),\qquad
 P(t,s)=\int_s^t D(r,s)h(r)\,dr .
```
Indeed $Z(s,s)=0$ and $`\mathrm{tr}\,Z=D'`$. Taking traces gives $`D''=2\kappa D+2\det J'`$. Differentiating $`\det J'`$ gives $`\mathrm{tr}(H\,\mathrm{adj}(Z))=\kappa D'-2h\cdot P`$. Consequently the area satisfies
```math
 \boxed{F(t,s):=\frac{2\kappa'(t)D(t,s)+4\kappa(t)D'(t,s)-D'''(t,s)}4
 =\int_s^t D(r,s)\,G(t,r)\,dr,\qquad G(t,r)=h(t)\cdot h(r).}
```
No inverse of $J$ occurs. The trace component is measured too. For parallel launches $`\kappa(s)=D''(s,s)/2`$. For point sources, writing $z=t-s$ gives $J=zI+z^3H(s)/6+O(z^4)$, so $`D=z^2+\kappa(s)z^4/3+O(z^5)`$.

### Inverting the measurements

For a parallel launch differentiate the boxed equation in $s$ at fixed $t$. This gives
```math
 G(t,s)=-\partial_s F(t,s)+\int_s^t \partial_s D(r,s)\,G(t,r)\,dr .
```
For a point source the kernel $D(r,s)$ vanishes to order two at the lower endpoint, with $`\partial_s^2 D(r,s)|_{r=s}=2`$. Three differentiations instead give
```math
 G(t,s)=-\tfrac12\partial_s^3 F(t,s)+\tfrac12\int_s^t\partial_s^3 D(r,s)\,G(t,r)\,dr .
```
Both equations uniquely determine $G$ backwards from $t$ on any compact subinterval. Iterating an integral operator with kernel bounded by $C$ on an interval of length $L$ gives operator norm at most $(CL)^j/j!$ at step $j$, so the series for the solution converges. Symmetry supplies the other half of the Gram matrix.

A Gram matrix determines the entire vector family up to a common orthogonal map. Indeed send every finite linear combination to the corresponding combination in the second family. Equality of squared norms makes this map well defined and isometric on the span. Extend it orthogonally. Every orthogonal map of the $h$ plane comes from a fixed change of screen basis, since a rotation of screen axes induces twice its angle up to sign, and a reflection gives a reflection. Such a basis change preserves every measured area. This proves the exact ambiguity.

### How well conditioned is the recovery?

On a fixed compact interval consider two physical area functions with uniformly bounded derivatives through order four for parallel experiments or six for point sources. If their signed functions and all partial derivatives through those respective orders differ by at most $`\epsilon`$, then
```math
 \|\Delta\kappa\|_\infty+\|\Delta G\|_\infty\le C\epsilon,
 \qquad \inf_{O\in O(2)}\|\widetilde h-Oh\|_\infty\le C\sqrt{\epsilon}
 \quad (0<\epsilon\le 1).
```
Indeed the diagonal formulas bound $`\kappa`$ and $`\kappa'`$ and their differences. The integral equations have bounded kernels and right sides, with differences $`O(\epsilon)`$. Subtract the equations and use the same convergent series.

For the second estimate, if $h$ spans two dimensions choose two times maximizing the absolute determinant of the column matrix $X$ of their vectors. Every $h(t)=Xc$ then has both coefficients at most one in absolute value by Cramer's rule. For the matching columns $`\widetilde X`$ the Gram estimate gives $`|\widetilde h(t)-\widetilde X c|^2\le 9\|\Delta G\|_\infty`$. Align the two column matrices by their orthogonal polar factors, extending partial isometries as needed. Their positive factors differ in Frobenius norm by $`O(\sqrt\epsilon)`$. To see this, diagonalize the two factors separately with eigenvalues $`a_i,b_j\ge0`$. The squared Frobenius difference is the sum of $`(a_i-b_j)^2`$ times squared overlaps of their unit eigenvectors. Bound by $`|a_i^2-b_j^2|`$ with the same weights and apply Cauchy–Schwarz, using the Gram estimate on the squares of the factors. In rank one choose a longest vector and align that single column, and in rank zero use the diagonal bound directly.

The square root cannot generally be improved near zero. For $`\kappa=0`$ and constant $`h=(\delta,0)`$ the two area functions at separation $z$ are $`\cosh(\sqrt\delta z)\cos(\sqrt\delta z)`$ and $`\sinh(\sqrt\delta z)\sin(\sqrt\delta z)/\delta`$ for $`\delta>0`$. Both differ from their flat values by $`O(\delta^2)`$ through every fixed derivative order on a bounded interval. These bounds require control of the derivatives. Section 5 gives a rate with errors on the raw areas in a different experiment.

## 2. How one event can miss a changing polarization

Use a plane wave on a slab of $u$ values,
```math
 g=-2\,du\,dv+dx^\mathsf{T}dx+x^\mathsf{T}H(u)x\,du^2 ,
 \qquad x\in\mathbb R^2,\quad H=S(h).
```
These are exact vacuum metrics for every smooth $h$. See [Harte, equations (1)–(5)](https://arxiv.org/pdf/1210.1449#page=3) and the [two Jacobi propagators, equations (9)–(11)](https://arxiv.org/pdf/1210.1449#page=5).

The only independent curvature components in these coordinates are $`g(R(\partial_i,\partial_u)\partial_u,\partial_j)=-H_{ij}`$. Thus $`\mathrm{Ric}_{uu}=-\mathrm{tr}\,H=0`$. The vector $`\partial_v`$ is parallel, so $`c=du/d\lambda`$ is constant on any affinely parametrized light ray. For $`c\ne0`$ use $u$ itself as parameter. The transverse geodesic equation is $x''=Hx$. The vectors
```math
 e_i=\partial_{x^i}+(dx^i/du)\partial_v
```
are orthonormal, transverse to the ray and parallel along it, since $`\nabla_{d/du}\partial_{x^i}=-(Hx)_i\partial_v`$. The screen Jacobi equation is exactly the one in section 1, independent of $x$. In parameter $`\lambda`$ its driving matrix is $c^2 H$. A ray with $c=0$ is parallel to $`\partial_v`$ and has zero screen curvature.

### An analytic pair with identical parallel-beam areas

Fix the launch event $`u=v=0,\ x=0`$. The same initial observer and frame in these coordinates identify directions and affine normalizations in all the examples. For $`|u|<1`$ choose any real analytic angle $`\phi`$ and put
```math
 a=-u^3/3,\qquad w=u\sqrt{1-u^4/9}\,(\cos\phi,\sin\phi),\qquad
 h=w'+2aw .
```
Solve $J'=(aI+S(w))J$, $J(0)=I$. Since $`S(w)^2=|w|^2 I`$ and $`a'+a^2+|w|^2=0`$, we have $J''=S(h)J$ and $J'(0)=0$. It follows exactly that
```math
 \boxed{\det J(u,0)=\exp(-u^4/6).}
```
All initially parallel area histories therefore agree, even over every initial direction, by substituting $`u=c\lambda`$. Launch positions anywhere on the same wavefront give the same function of $u$. Positions of arrival in a common chart, image axes and light travel times to prescribed receivers are separate observables.

Take $`\phi=0`$ and $`\phi=u`$. For both, $h(0)=(1,0)$. For the first, $h$ stays on one line. For the second, $h'(0)=(0,2)$, so the span is two-dimensional on arbitrarily short intervals. Along **every** null ray of the first metric the transverse curvature matrices in a parallel screen span at most one dimension. The second has rays for which they span two. This dimension is invariant under isometries, constant frame changes and affine rescaling. Thus these analytic metrics are not locally isometric about the launch event. Measuring full area histories at this one event leaves more freedom than a constant polarization angle.

## 3. Two preparations at one event in analytic vacuum

Consider a single ray with real analytic trace-free $H$. Take $`D_1,D_2`$ to be its parallel and point-source determinant functions from $s=0$. Define
```math
 P_i(t)=\int_0^t D_i(r)h(r)\,dr .
```
The identity in section 1 gives $`P_i\cdot h=-D_i'''/4`$. Hence the **two by two** Gram matrix of $`P_1(t),P_2(t)`$ is known for every $t$ by integration from zero,
```math
 (P_i\cdot P_j)'=-(D_iD_j'''+D_jD_i''')/4 .
```
If $h$ spans the plane, write its power series with first nonzero coefficient $a$ at order $m$ and first independent coefficient $b$ at order $n>m$. Because $`D_1=1+O(t)`$ and $`D_2=t^2+O(t^3)`$, the leading determinant of the two columns is
```math
 \det(P_1,P_2)=\det(a,b)t^{m+n+4}
 \left[\frac{1}{(m+1)(n+3)}-\frac{1}{(n+1)(m+3)}\right]
 +O(t^{m+n+5}).
```
It is nonzero for small $t>0$. For a second analytic solution with equal areas the two pairs of columns consequently differ by a differentiable orthogonal $O(t)$ there. Differentiate $`\widetilde P_i=O P_i`$ using $`P_i'=D_i h`$. Eliminate $`\widetilde h-Oh`$ to obtain
```math
 O'(D_2 P_1-D_1 P_2)=0 .
```
The vector in parentheses is nonzero. Since a nonzero skew matrix in two dimensions is invertible, $`O^\mathsf{T}O'=0`$. Thus $O$ is constant and $`\widetilde h=Oh`$ first near launch and then throughout the connected interval by analyticity.

If $h$ spans at most a line, the Gram matrix is singular throughout. The preceding expansion rules out a second profile spanning the plane. For collinear profiles $`|P_1|^2`$ fixes their signed scalar primitives up to one common sign by analyticity. Differentiate near zero where $`D_1\ne0`$ and use continuation. This includes the zero case. No assumption about knowing the spatial orientation of either beam has been made.

## 4. Smooth pulses that hide even from many isotropic preparations

There exist smooth, compactly supported, nonzero real functions $f$ on $(0,1)$, arbitrarily small with all fixed derivatives, for which
```math
 y''=f y\quad\text{and}\quad y''=-f y
```
have **identical transfer matrices** for $(y,y')$ from zero to one. To see this impose $f(1-u)=-f(u)$. The first matrix $T$ has determinant one by the Wronskian. Reversing the interval, the second matrix is
```math
 \mathrm{diag}(1,-1)\,T^{-1}\,\mathrm{diag}(1,-1)
 =\begin{pmatrix}T_{22}&T_{12}\\T_{21}&T_{11}\end{pmatrix}.
```
It suffices to set $`T_{11}-T_{22}=0`$. At zero field the derivative of that difference in direction $g$ is $`\int_0^1(1-2u)g(u)\,du`$, by integrating the linearized scalar equation. Choose two independent smooth antisymmetric test functions $`g_1,g_2`$ supported in the interval, the first with nonzero integral against $1-2u$. For instance take two disjoint bumps in the first half and subtract their respective reflections. In $`f=a g_1+b g_2`$ solve for $a$ as a smooth function of $b$ by the implicit function theorem. Every sufficiently small nonzero $b$ works.

Put $H=fS(p)$ for a constant unit vector $p$ in the polarization plane. Diagonalization shows that the transfer through the entire pulse on $(x,x')$ has four blocks $`T_{ij} I_2`$, independent of $p$. This matrix can differ from propagation through flat space. The test hides polarization, even when the pulse itself is detectable.

Insert two such pulses on disjoint successive intervals, with translations and rescalings $`f((u-u_0)/l)/l^2`$ for lengths $l>0$. Take one wave with the same polarization on both, and another with a different line of polarization on the second. Then the following statements hold.

1. The two spacetimes on a slab containing both pulses are not isometric. A transverse ray through both has curvature span two in the second and at most one on every ray in the first. No common rotation or reflection identifies the profiles.
2. For any prescribed finite set of launch values of $u$, choose the two pulse intervals to avoid all those values. For **every** launch outside the intervals and **every** reception parameter, the two waves give identical beam areas for all initial data $`J=\alpha I,\ J'=\beta I`$ with common known scalars. This includes point sources and parallel beams. Before entering a pulse the two matrices still have that scalar form because the preceding complete transfers and free intervals have scalar blocks. While inside the pulse the solutions for different $p$ differ by orthogonal conjugation and therefore have equal determinants. Exiting restores equality of both matrices. The argument works in reverse as well. In particular there is no smooth counterpart of section 3 without further conditions.
3. Even general transverse position and velocity data at both ends agree for propagation with both endpoints outside the intervals. For a null ray with $u$ as parameter, $`2v'=|x'|^2+x^\mathsf{T}Hx=(x^\mathsf{T}x')'`$. Thus $v$ also agrees at an exterior receiver for the same exterior launch. This does not apply to arrivals inside a pulse, where generally the transverse positions differ. The exact matching concerns transfers across **whole** pulses.

## 5. Four controlled launches recover the missing axes

There is a way to read out the full curvature history on a smooth ray, including the polarization in a specified parallel frame, using only area as output. Give the incident beams calibrated **anisotropic** expansions. This introduces extra physical reference axes. It does not follow from the cost of sharing a label.

Use one initial event. Write $C,B$ for its parallel and point-source matrices of section 1. Prepare $`J=I,\ J'=K`$ at launch so $J(t)=C(t)+B(t)K$. Measure the signed determinants as functions of $t$ for just
```math
 K=0,\qquad K=zz^\mathsf{T}\quad (z=e_1,\ e_2,\ e_1+e_2)
```
in fixed units. The initial derivative matrices are symmetric, so the unsigned-to-signed rule in section 1 applies here too. These four histories determine $H(t)$ exactly for **any smooth symmetric** $H$. No field equation or analyticity is needed.

Where $C$ is invertible, $M=C^{-1}B$ is symmetric. Indeed the full transfer with block rows $(C,B)$ and $(C',B')$ preserves the standard symplectic form by the Jacobi equation and symmetry of $H$. Writing $U$ for this transfer and $W$ for the standard symplectic form, $`U^\mathsf{T}WU=W`$ implies $`UWU^\mathsf{T}=W`$ by inversion since $W^{-1}=-W$, giving $`CB^\mathsf{T}=BC^\mathsf{T}`$. The rank-one determinant formula gives
```math
 \frac{\det(C+Bzz^\mathsf{T})}{\det C}-1=z^\mathsf{T}Mz .
```
The three values on the right recover all three entries of $M$. Differentiating $B=CM$ and using $`C^\mathsf{T}B'-(C')^\mathsf{T}B=I`$ and $`C^\mathsf{T}C'=(C')^\mathsf{T}C`$ now gives
```math
 G_C:=C^\mathsf{T}C=(M')^{-1},\qquad
 C'=\tfrac12 C^{-\mathsf{T}}G_C',\qquad H=C''C^{-1}.
```
The initial $C=I$ fixes the reconstruction before the first focus. On any other interval of invertibility two solutions with equal readings differ by a left orthogonal factor $O(t)$ on $C$. The equation for $C'$ makes that factor constant. Across an isolated focal parameter continuity matches the two factors on the images of both $C$ and $C'$. These images together span the screen by the kernel argument in section 1. Hence the factors agree everywhere. Continuity fixes $H$ at each singular parameter too.

In particular the four controlled preparations can distinguish the second pulse **during its passage**, even though the full exterior transfer cannot do so. The result requires area histories in the interior. Four endpoint readings alone are insufficient. Section 6 proves minimality among fixed twist-free preparations for unrestricted smooth vacuum profiles.

### Sharp precision for the controlled vacuum experiment

There is a quantitative difference between measuring these four area curves and directly measuring the transverse distortion. On $[0,1]$ assume trace-free $H$ with $`\|H\|_{C^r}\le A`$ for a fixed integer $`r\ge1`$ and $A>0$. Require the four determinants to stay above a fixed $`0\lt d<1`$. Each area may have arbitrary absolute error at most $`\eta`$ at every parameter value. For these four preparations, the optimal worst-case uniform error in $H$ is of order
```math
 \boxed{\eta^{r/(r+3)}}.
```
Constants can depend on $A,d,r$. The lower bound allows access to the entire four noisy curves.

**Upper bound.** The four exact $D$ have bounded derivatives through order $r+3$. Indeed the Jacobi equation gives uniform bounds on $J,J'$ by the linear system estimate and then higher derivatives through order $r+2$ by differentiation. The adjugate calculation in section 1 now has
```math
 D'''=-4h\cdot P,\qquad S(P)=Z-\tfrac12 D'I ,
```
valid also with symmetric initial derivative $K$, since $Z$ starts symmetric. This gains a derivative because the driving matrix is trace-free. Finite difference formulas exact on polynomials through degree $r+2$ with mesh spacing $l$ recover each derivative through order three with error at most $`C(l^r+\eta/l^3)`$ by Taylor's theorem. Use one-sided stencils near endpoints. A common sample grid suffices by interpolation on nearby nodes. Take $l$ comparable to $`\eta^{1/(r+3)}`$.

The observed derivatives determine $M,M',M'',M'''$ with the same error because the denominator stays above $d$. The eigenvalues of $`G_C=C^\mathsf{T}C`$ and its inverse are bounded above and away from zero by the bound on $C$ and determinant lower bound. Inverting $M'$ and differentiating therefore gives $`G_C,G_C',G_C''`$ at the same accuracy. Put $`L=G_C^{-1}G_C'/2`$. Solve $C'=CL$ from $C(0)=I$, then use $H=C(L'+L^2)C^{-1}$. The linear system estimate and the displayed formulas preserve the error bound. One can compute $L'$ algebraically from the estimated derivatives, avoiding differentiation of the noisy estimates themselves.

**Lower bound.** Choose a nonzero smooth function $`\rho`$ supported in $(0,1)$ whose first three moments vanish, for example the third derivative of a bump. Compare the flat profile with
```math
 H_l(t)=a l^r \rho((t-1/3)/l)\,S(e_1),
```
for small fixed $a>0$ and small $l$. These are exact vacuum plane waves satisfying the derivative bound. The separation of the matrices is proportional to $l^r$. For each preparation the unperturbed solution is $`J_0(t)=I+tK`$. The linear change is
```math
 V(t)=\int_0^t(t-z)H_l(z)J_0(z)\,dz .
```
It vanishes outside the pulse by the three moment conditions. Inside, it has size $O(l^{r+2})$. In the linear determinant variation $`\mathrm{tr}(\mathrm{adj}(J_0(t))V(t))`$ one may replace $`J_0(z)`$ under the integral by $`J_0(z)-J_0(t)`$ since $`\mathrm{tr}\,H_l=0`$. This gains one factor of $l$, giving $O(l^{r+3})$.

The exact integral equation with $J$ in place of $`J_0`$ under the integral first gives $`J-J_0=O(l^{r+2})`$ inside the pulse by boundedness. Inserting this estimate in the integral gives $`J-J_0-V=O(l^{2r+3})`$ on the entire interval. The quadratic determinant remainder is also $O(l^{r+3})$ or smaller. Thus each area changes by at most $C l^{r+3}$, and the determinant lower bound holds since the flat values are at least one. Taking $l$ to be a sufficiently small multiple of $`\eta^{1/(r+3)}`$, the flat replies are admissible for both profiles. This proves the lower bound in a fixed, calibrated frame.


## 6. Why three fixed twist-free preparations can fail

In a calibrated frame, the four launches in section 5 are minimal for the class of **arbitrary smooth vacuum profiles**, with focal points allowed. Fix any three initial pairs $(J,J')$ satisfying $`J^\mathsf{T}J'=(J')^\mathsf{T}J`$. Even knowing their entire signed area histories on a given positive time interval need not determine $H$. There is no common bound on curvature in this claim. In particular this does not prove minimality in the no-focus class of the precision estimate.

Use the area identity of section 1 with $`\kappa=0`$. Write $x=(D,b,c,P)$ where $b=D'$, $c=D''$ and $S(P)$ is the trace-free part of $`J'\mathrm{adj}(J)`$. This matrix product is symmetric by the twist-free condition, including for singular $J$ by the two-by-two adjugate identities. Then
```math
 D'=b,\qquad b'=c,\qquad c'=-4h\cdot P,\qquad P'=Dh .
```
The linear system preserves the quadratic form
```math
 q(x)=b^2-2Dc-4|P|^2
```
of signature $(2,3)$, and therefore preserves its associated bilinear form on pairs of solutions. Each actual launch has $q=0$ since $`b^2/4-|P|^2=\det(J'\mathrm{adj}(J))=Dc/2`$.

**A direction missed by the three launches.** There is an auxiliary vector $`x_*`$ orthogonal in this bilinear form to the three initial states, with $`q(x_*)=-4`$. Indeed if their span has dimension less than three, its orthogonal complement has dimension greater than two and contains a negative vector. In dimension three, a nonnegative two-dimensional complement would be maximal nonnegative, forcing the original span to be nonpositive. Otherwise a positive vector in the span could be added to enlarge the complement to a nonnegative three-space. In a nonpositive space every null vector is orthogonal to the whole space by the quadratic inequality. The three null generators would give a totally null three-space, impossible in signature $(2,3)$. Rescale the negative vector. It serves only as an auxiliary solution of the linear system.

**Steering the auxiliary vector.** We can choose a smooth common profile $h$ in the first part of the interval that brings $`x_*`$ to $(0,0,0,p)$ for some unit two-vector $p$. If the first three components already vanish, nothing is needed. Otherwise run freely for a short time until the quadratic $D$ is nonzero. If $P=0$ there, use a short smooth pulse in a fixed direction to make $`\int D h`$ nonzero while $D$ retains its sign. Leave a short free interval before the next step.

At the new start let $`D=d_0\ne0`$ and let $p$ point along the current nonzero $P$. Choose a smooth scalar function $D$ agreeing initially with the current free quadratic and ending identically zero. Provided the displayed radicand is positive, the definitions
```math
 R=\sqrt{1+(D'^2-2DD'')/4},\qquad P=R p,\qquad
 h=-D'''p/(4R)
```
solve the system exactly and match the starting state by $q=-4$. They give the required endpoint with a zero profile near both ends of this step.

For positivity set $`D=d_0 f^2`$. Then $`R^2=1-d_0^2 f^3 f''`$. Start $f$ as $`\sqrt{D_{\rm free}/d_0}`$ for the current free quadratic $`D_{\rm free}`$. Initially $R^2>0$. Smoothly cut its second derivative to zero over a sufficiently short interval, integrating twice with the starting data. Positivity persists because $f$ remains close to one and the cutoff only scales the free second derivative by a factor in $[0,1]$. Next use a smooth nonpositive second derivative to reach a large negative slope $-M$ while $f$ is still positive. A bump with the required integral can be made arbitrarily short. Continue linearly toward zero. Near the crossing replace the positive part of the line by its convolution with an even nonnegative smooth mollifier supported in $`[-\epsilon,\epsilon]`$ of integral one. This agrees with the line and with zero on the respective outer sides. In the smoothing region $`f=O(M\epsilon)`$ and $`f''=O(M/\epsilon)`$, making $f^3 f''$ arbitrarily small for fixed $M$ and sufficiently small $`\epsilon`$. All steps fit strictly inside the interval by choosing $M$ large and the transition widths small.

**Two indistinguishable endings.** Each of the three actual states now has $`P_i\perp p`$ by conserved orthogonality. Append either of two different profiles $`h=\pm g p`$ for a nonzero smooth compactly supported scalar pulse $g$ in the remaining time. Reflection across $`p^\perp`$ exchanges the profiles while fixing all three current $`P_i`$. The system is equivariant under this reflection on $P,h$ with $D,b,c$ unchanged. Thus all three entire signed histories agree. Both profiles are realized by the vacuum waves in section 2. The assertion is failure of recovery in specified axes, without any requirement that the two alternatives be nonisometric.

## 7. Checks

Run **python3 -I -B metric/check_polarwaves.py** for the [checks](check_polarwaves.py) and [results](polarwaves_results.txt). They use exact truncated power series, rank-one initial expansions and a reversible transfer example. They also test the moment cancellation in the noise lower bound. They verify the preserved quadratic form and the reflection used against three preparations. The smooth existence arguments are separate from the finite computations.
