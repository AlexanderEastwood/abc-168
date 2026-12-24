# A triangle of clocks can miss a separate tide at every corner

**For any nondegenerate Euclidean triangle, even the entire transverse behavior of initially parallel beams on all three sides can agree with flat space in a curved static vacuum.** The three clocks can be stationary and freely falling. Their rates, first arrival times and incoming and outgoing directions can match exactly. There is one independent small tidal parameter at each vertex. This exhausts the pointwise tidal freedom there.

The construction fills an open neighborhood of the **whole closed triangle**, including its interior. It uses an analytic static vacuum with reflection symmetry. The optical metric on the symmetry plane is allowed to curve. This explains why the [flat optical plane obstruction](nullsky.md#5-an-entire-line-of-clocks-with-undistorted-links) does not apply.

The affine lengths also match, so point sources and arbitrary transverse launch data have the flat transverse evolution. [Section 6](#6-even-the-full-parallel-transport-can-match) extends the result to the full spacetime parallel transport along each link. The comparison leaves out clock rates along the interiors of sides and repeated launches in new directions. Compare the [five-direction test](nullsky.md). All propagation is in a local spacetime domain. No global completion, dynamical principle or priority is claimed.

## 1. What can be hidden at a corner?

Use the curvature conventions of the [static test](invisible.md#6-three-more-readings-that-can-expose-a-hidden-tide). At a vertex write $a,b$ for the unit spatial directions toward the two other vertices, $`c=a\cdot b`$, $`s=\sqrt{1-c^2}`$. In the plane use the basis $a,n$ with $b=ca+sn$, and append its unit normal. For any sufficiently small real $r$, prescribe the electric tidal matrix
```math
 E=r\begin{pmatrix}
 4c&3s&0\\
 3s&-2c&0\\
 0&0&-2c
 \end{pmatrix}.
```
Each vertex has its own $r$. Equivalently $`E=3r(ab^{\mathsf T}+ba^{\mathsf T})-2rcI_3`$.

This line is the largest possible ambiguity when both outgoing rays preserve area up to reception without a focus in static Ricci-flat spacetime. The restriction of $E$ to either transverse plane must be scalar by the [area identity](invisible.md#6-three-more-readings-that-can-expose-a-hidden-tide). The scalars agree on the intersection. Subtracting their common multiple of the identity gives a quadratic form vanishing on both planes, hence proportional to $`(a\cdot x)(b\cdot x)`$. Trace zero gives exactly the line above. With three different unoriented lines at a vertex, the same argument forces zero. In particular a nondegenerate tetrahedron with matching beam areas on every side cannot hide a nonzero tide at a vertex under these assumptions.

## 2. An optical boundary problem

Use the [local analytic construction and constraint propagation](invisible.md#2-a-family-of-exact-static-vacua), with the static reduction of [Anderson, equations (2.1)–(2.4)](https://arxiv.org/pdf/gr-qc/0001091#page=8). In three spatial dimensions set
```math
 g=-e^{2u}dt^2+e^{-2u}h,\qquad h=dz^2+q(z),\qquad
 \mathrm{Ric}_h=2du\otimes du,\quad \Delta_hu=0.
```
On $z=0$ take $u=f(x,y)$, $q=e^{2v(x,y)}(dx^2+dy^2)$, $`u_z=q_z=0`$. The sole constraint is
```math
 \Delta v=-|\nabla f|^2
```
in the flat plane. Real analytic data give a local analytic vacuum with $`z\mapsto-z`$ symmetry. On the plane the optical metric is $e^{2w}(dx^2+dy^2)$ with $w=v-2f$. In the following boundary conditions $l$ is the flat unit coordinate along a side and $n$ its flat normal.

A straight side is an optical geodesic if $`w_n=0`$. Its light time is $`\int e^w\,dl`$. For one transverse screen axis in the plane, vanishing null curvature is equivalent to
```math
 -\Delta w-f_{ll}+w_l f_l+f_l^2=0
 \quad\text{along that side}.
```
Indeed on the totally geodesic reflection plane the spacetime metric is conformal by $e^{2f}$ to the product of time with the optical plane. For the sum of the unit time vector and optical unit tangent in the product, the screen curvature after removing the common conformal factor is the optical Gaussian curvature minus the optical Hessian of $f$ along the tangent plus the squared tangent derivative. This follows by substituting the connection change $`df(X)Y+df(Y)X-\langle X,Y\rangle\nabla f`$ in the curvature. The three terms are $e^{-2w}$ times $`-\Delta w`$, $`-f_{ll}+w_l f_l`$ and $`f_l^2`$, using $`w_n=0`$. Rescaling the tangent to an affine normalization does not affect vanishing. Reflection kills the off-diagonal component and vacuum kills the trace, so this is the entire screen test.

Using the constraint, the two boundary equations become
```math
 \boxed{ f_n=v_n/2,\qquad
 f_{nn}=-\tfrac12(f_{ll}+f_n^2+v_l f_l). }
```
Only a finite number of derivatives must match where two such prescriptions cross. We next construct the data solving the equations on all three edges simultaneously.

## 3. Corner compatibility and travel times

Throughout the construction $f$ has zero value and gradient at each vertex, and flat Hessian $F$ equal to the upper two-by-two block of its prescribed $E$. These are the desired tidal conditions, since when also $v=0$ the planar part of the static tidal matrix is precisely this Hessian by the [stationary formula](optical.md#6-a-gravity-test-from-the-averages-alone). Reflection and vacuum fix the other entries.

Given such an $f$, solve the planar constraint for $v$, fixing its Taylor polynomial through degree four at each vertex. In coordinates $X$ centered there, choose
```math
 v_{\le4}(X)=\tfrac12 X^{\mathsf T}(2F-(\mathrm{tr}F)I_2)X
 -\frac{|X|^2X^{\mathsf T}F^2X}{12}
 +\frac{\mathrm{tr}(F^2)|X|^4}{96}.
```
Its Laplacian is $`-X^{\mathsf T}F^2X`$, exactly the required expansion through degree two. The difference from the corresponding polynomial of any particular solution is harmonic. Those three differences can be added by **one harmonic polynomial**. Represent each as the real part of a complex polynomial in $x+iy$, then use complex Hermite interpolation through order four at the three distinct vertices.

**Matching affine lengths.** In the spacetime metric, the null tangent normalized to unit energy at the source is $e^{-2f}$ times the product tangent normalized to unit coordinate time. Thus the affine length of each side is $`\int e^{2f+w}\,dl=\int e^v\,dl`$. Add three harmonic polynomials to $v$ with adjustable coefficients and zero Taylor jets through degree four at the corners. We can arrange
```math
 \int_0^L e^v\,dl=L
```
on all three sides simultaneously. Indeed use functions $`\mathrm{Re}\,P'(x+iy)`$ where $P$ is a complex polynomial with arbitrary complex values at the three vertices and derivatives of orders one through five zero there, by Hermite interpolation. Along a side directed from $A$ to $B$ with complex unit tangent $`\tau`$ the integral of this function is $`\mathrm{Re}((P(B)-P(A))/\tau)`$. The three such linear forms on the three complex values are independent. In a relation, the coefficient vector at each vertex is the sum of two multiples of nonparallel incident tangents, so both multiples vanish. Choose polynomials giving the three coordinate vectors of integrals. The derivative of the affine length conditions with respect to their coefficients is the identity at zero, giving the required small analytic adjustment by the implicit function theorem.

From this $v$ prescribe a new function $`\widehat f`$ by specifying on every side its value polynomial $p(l)$ and two normal derivatives
```math
 \widehat f|_{\rm side}=p,\quad
 \widehat f_n=v_n/2,\quad
 \widehat f_{nn}=-\tfrac12(p''+v_n^2/4+v_l p').
```
Choose the endpoint derivatives of $p$ through order four in order as $0,0,4cr,0,0$ with the parameters local to each endpoint. Use Hermite interpolation plus a multiple of $l^5(L-l)^5$ on the side of Euclidean length $L$ with $l=0$ at one end. Fix that multiple near zero by
```math
 \int_0^L e^{v-2p}\,dl=L .
```
At zero parameters and zero data the derivative with respect to the multiple is $`-2\int_0^L l^5(L-l)^5dl\ne0`$, so the choice exists uniquely and analytically nearby.

At a vertex the above prescriptions agree through the required orders. The zero and first derivatives vanish. The side along $a$ prescribes $`\widehat f_{aa}=4cr`$, $`\widehat f_{an}=F_{an}`$ and $`\widehat f_{nn}=-2cr`$, precisely $F$. The side along $b$ gives the same Hessian since $F$ is unchanged by the reflection exchanging $a,b$. For higher orders, use oblique axes $a,b$. The derivative $`\partial_a^i\partial_b^j`$ is specified from the first side when $`j\le2`$ and from the second when $`i\le2`$. Among orders above two the only overlaps are $(2,1),(1,2),(2,2)$. The cubic expressions vanish since $v$ has no cubic term, $p'''=0$ there and all products in the last boundary equation are quadratic in vanishing first derivatives. For $(2,2)$ reflection exchanging the sides fixes the entire prescribed Taylor polynomial of $v$ and exchanges the two endpoint jets of $p$. It leaves this mixed derivative invariant. The two values therefore agree.

## 4. Analytic extension without losing derivatives

We supply a common function space for the construction. This step avoids assuming that formal series along three crossing sides extend to a convergent solution on the triangle.

Complexify the plane coordinates, using the ordinary Hermitian norm on $`\mathbb C^2`$. On each supporting line use coordinates $`l_i,n_i`$ as above, now centering $`l_i`$ at the foot of the perpendicular from the origin. All normal offsets of the lines are fixed. Let $U$ be the convex hull of the open ball of radius $0.9R$ and the three complex disks $`n_i=0,\ |l_i|\lt R`$ in their respective lines. Take its interior. For all sufficiently large fixed $R$ it contains the triangle, and also every one of the three open disks. Indeed each disk point is an interior convex combination of a point farther out in the disk and its center in the ball.

Two properties are useful.

* On $U$, $`|l_i|\lt R`$ and $`|n_i|\le C(R-|l_i|)`$. On the other disks, $`|l_i|\le|\cos\theta_{ij}|R+O(1)`$ where $`\theta_{ij}`$ is the angle between lines. This leaves a fixed positive gap to $R$ there and on the ball. Since $`n_i`$ is bounded and is zero on its own disk, the inequalities extend by convexity.
* In the independent complex coordinates $`\xi=x+iy`$, $`\eta=x-iy`$, resetting either coordinate to zero preserves $U$. Such a projection takes the ball into itself. On each disk it gives a norm at most $`(R+O(1))/\sqrt2`$ since a real unit tangent has both complex components of modulus one and $`|\xi|^2+|\eta|^2=2\|(x,y)\|^2`$. Convexity now permits independent contractions of the two coordinates by real factors in $[0,1]$.

Use the Banach space of holomorphic functions on $U$ bounded together with their first derivatives, real on the real slice, with the sum of these supremum norms. The particular solution
```math
 v_0(\xi,\eta)=-\int_0^\xi\int_0^\eta f_\xi(\alpha,\beta)f_\eta(\alpha,\beta)\,d\beta\,d\alpha
```
is a continuous quadratic map in this space, bounded on bounded subsets. Both integrations are on straight segments in the independent coordinates. The domain properties justify the formula and its first derivatives, and $`\Delta=4\partial_\xi\partial_\eta`$ gives the constraint. Conjugation on the original real plane interchanges the two coordinates with complex conjugation, giving the required reality. Taylor evaluations at the three interior vertices are continuous by Cauchy estimates. The harmonic adjustment in section 3 is therefore bounded and real analytic in $f$ and the parameters. The triples of boundary functions are bounded holomorphic functions of $`l_i`$ on the full disks, depending real analytically on the same variables.

**Extension lemma.** Three compatible triples of bounded holomorphic functions describing value, first and second normal derivative, with the values also bounded in first derivative, extend by a bounded linear operation into the chosen Banach space. Use the indicated supremum norms on the input.

For the proof work one side at a time starting from zero. On side $i$ let $M$ be the product of $`n_j^3`$ over the previously treated sides. Correct the current extension by
```math
 M\left(A_0(l_i)+n_i A_1(l_i)+\tfrac12 n_i^2 A_2(l_i)\right).
```
Find the coefficients $A$ by dividing the residual Taylor polynomial in $`n_i`$ by $M$ through order two. Away from the intersections this is triangular division with nonzero diagonal. At a previous side $j$ use independent affine coordinates $`(n_j,n_i)`$ centered at the intersection. Through order two in $`n_i`$, the residual has coefficients divisible by $`n_j^3`$, since the previously matched triple makes all nine overlapping derivatives zero. This follows by changing coordinates in the prescribed jet, which is well defined modulo $`n_i^3`$. Other factors of $M$ are units at this corner. Thus the quotient is holomorphic through this intersection as a jet, and changing back gives removable singularities for all coefficients $A$.

At each step the residual functions on a new side are bounded because the old functions there are evaluated strictly inside their original disks by the first domain property. Cauchy estimates control their derivatives through order two. Division is bounded on the outer part of the parameter disk, away from the finitely many interior intersections. The maximum principle gives the same bound inside. Finally $`A_0`$ would need a derivative bound to extend simply by $`A_0(l_i)`$. By the derivative hypothesis on the prescribed values, the residual **value** has bounded first derivative too. In our application the prescribed values are polynomials of bounded degree. Dividing by $`M|_{n_i=0}`$ preserves that bound near the outer circle and the maximum principle extends it inside. For the other two terms, Cauchy's estimate bounds $`|A_j'|`$ by a constant times $`\|A_j\|_\infty/(R-|l_i|)`$, absorbed by the factor $`n_i`$. The resulting extension is bounded in our space and preserves all earlier jets.

## 5. Closing the equations

Choose any polynomial initial representative $`f_*(r)`$ of the required vertex jets through order two, linear in the three parameters collectively written $r$. For example, for each vertex multiply its centered quadratic by the product of cubed affine functions equal to one at that vertex and zero at a respective other vertex, then sum. Write $`f=f_*(r)+b`$ where $b$ has zero jets through order two at all three vertices.

The map $`b\mapsto\widehat f-f_*(r)`$ of sections 3–4 preserves this closed subspace and depends real analytically on $b,r$. At $b=r=0$ the map is zero and its derivative in $b$ is zero. Indeed the particular $`v_0`$ starts quadratically, and at fixed $r$ the harmonic adjustment depends on $b$ only through $`v_0`$. The remaining steps depend on $b$ only through $v$. The implicit function theorem in Banach spaces therefore supplies a small fixed point for every sufficiently small $r$. This gives exact analytic data on the full triangle.

The analytic static construction extends the data to a common neighborhood of the triangle, with metrics converging there to the flat one. More explicitly, apply the Cauchy–Kowalevski theorem with the small parameters included as tangential variables on local patches, and glue by uniqueness on overlaps. The Banach analytic dependence and holomorphy on $U$ give joint real analyticity on the real slice. Compactness permits a common thinner slab over a convex planar neighborhood. The clocks have unit lapse and zero acceleration, and their axes agree with the Euclidean ones since $f=v=0$ there.

Each straight side is a stationary optical geodesic as an unparametrized curve, with the required length. It is the unique first arrival for small parameters. To check this, parametrize the side at constant optical speed on $[0,1]$ and compare its energy with a competing curve differing by $Y$ with zero endpoints. The first variation vanishes. The quadratic velocity term at the competing curve is bounded below by uniform ellipticity times $`\int|Y'|^2`$. The remaining terms are bounded by $`o(1)\int(|Y|^2+|Y||Y'|)`$ by convergence of the first two metric derivatives to their Euclidean values and bounded speed of the side. Poincaré's inequality absorbs them. Constant-speed parametrization converts the result to length minimality in the slab.

On each side the entire screen curvature is zero by section 2. The Jacobi equation gives $`J(\lambda)=J(0)+\lambda J^\prime(0)`$ for affine parameter $`\lambda`$, including the identity from parallel launches. The final parameter matches the flat length. In endpoint screens identified by the in-plane perpendicular and the normal, transport agrees with the flat comparison. The optical plane is totally geodesic so the perpendicular and normal are parallel along the optical geodesic. Under the spacetime conformal change the rescaled transverse vectors are parallel modulo the null tangent, with scale one at both ends.

## 6. Even the full parallel transport can match

There is a longitudinal effect not measured by the transverse Jacobi matrix. We can cancel it too. Take $n$ on each edge to be the outward unit normal in the Euclidean plane. Let $T$ be the null tangent parametrized by optical arclength, $k=e^{-2f}T$ the affine tangent and $U=e^{-w}n$. In the product metric the transverse $U$ is parallel along the side. The conformal connection gives
```math
 \nabla^g_T(e^{-f}U)=e^f U(f) k.
```
Consequently the in-plane axis transported to the next corner differs from the expected one by $`-Q_i k`$, where on side $i$
```math
 Q_i=\tfrac12\int e^p v_n\,dl.
```
The normal to the reflection plane already has zero shift. If all $`Q_i=0`$, then transport fixes the expected endpoint tangent and both transverse axes. The complementary null vector is determined by its inner products with these three and the condition of being null. This gives the full flat comparison in the chosen endpoint frames. For the reverse traversal the outward $n$ and the scalar integral are unchanged.

### Two linear conditions and a quadratic remainder

We describe extra parameters in the preceding construction, always using small values. Add two more independent harmonic controls to $v$ before imposing the three affine lengths. Use the same type $`\mathrm{Re}\,P'`$ with $P$ zero at all vertices, $P'$ purely imaginary there with arbitrary imaginary part, and derivatives two through five zero. These controls preserve the vertex jets and have zero flat line integrals. The integrals of their outward normal derivatives on cyclically oriented sides are differences of the imaginary values of $P'$ by the Cauchy–Riemann equations, using counterclockwise orientation. They span the plane of triples summing to zero. Thus two controls can impose $`Q_1=Q_2=0`$ by the implicit function theorem **after** solving the analytic fixed point. The derivative of $`Q_i`$ at flat data is just half the normal integral of the variation of $v$. The particular solution starts quadratically and the affine adjustment has zero first variation for these controls. No derivative of the slope of $p$ enters this linear test.

The remaining exact equation, by the divergence theorem in the Euclidean triangle $`\mathcal T`$, is
```math
 2\sum_i Q_i=-\int_{\mathcal T}|\nabla f|^2\,dx\,dy+
 \sum_i\int_i (e^p-1)v_n\,dl=0 .
```
It has no linear term. For first variations $`F_1,V_1`$ of the planar functions $f,v$, the quadratic coefficient is
```math
 \mathcal B(F_1,V_1)=-\int_{\mathcal T}|\nabla F_1|^2+
 \int_{\partial\mathcal T} F_1\partial_n V_1 .
```

### Free parameters of both signs

We construct two directions of variation at zero target tides, satisfying all the linear conditions, on which this coefficient has opposite signs. A negative choice is $`V_1=0`$ and $`F_1=D=\prod_i n_i^3`$. It has zero boundary data through order two.

For a positive choice let $`z_j`$ be the three complex positions, set $`P(z)=\prod_j(z-z_j)^{10}`$, $`\Phi=\mathrm{Re}\,P'`$, and use $`V_1=\Phi`$. This harmonic function has zero side integrals and normal integrals and vanishes through order eight at the vertices. The choice $`F_1=\Phi/2`$ would give the positive coefficient $`\tfrac14\int_{\mathcal T}|\nabla\Phi|^2`$ by Green's identity. It meets the first-order time and first normal conditions. We still have to correct the second normal derivative from $`-\Phi_{ll}/2`$ to $`-\Phi_{ll}/4`$ along each side. Put
```math
 G_i=n_i^2 e^{-M n_i^2}\prod_{j\ne i}n_j^3\,
 \frac{\Phi_{ll}(l_i,0)}{8\prod_{j\ne i}n_j(l_i,0)^3},
 \qquad F_1=\Phi/2+\sum_i G_i=:A .
```
The quotient is a polynomial in $`l_i`$ because the two zeros of the denominator are the corners on that side and the numerator vanishes there to order at least seven. Each term corrects its own second normal derivative by $`\Phi_{ll}/4`$ and has zero jet through order two on the other sides. The corrections converge to zero in the real $C^1$ norm on the triangle as $M$ grows, by the Gaussian factor. Fix one finite $M$ large enough that $`\mathcal B(A,\Phi)>0`$. All these functions have bounded holomorphic first derivatives on the bounded domain $U$ for this fixed $M$.

For clarity, both directions are derivatives of actual families in the preceding proof, with the last scalar equation still to be imposed. Add $`\alpha\Phi`$ to the harmonic part of $v$ before adjusting the affine lengths. Add $`\alpha\Phi/2`$ to the side values in the polynomial prescription before adjusting travel times. The two length adjustments have zero derivative along this parameter because the relevant side integrals vanish. At linear order the resulting boundary triples are exactly the jets of $A$. Let $`\mathcal L`$ denote the linear extension of section 4 and $`\mathrm{jet}`$ the three side triples. Add
```math
 \alpha(A-\mathcal L(\mathrm{jet}\,A))+\beta D
```
to the output $`\widehat f`$. These additions have zero side triples. The fixed point theorem is unchanged, as is the adjustment imposing $`Q_1=Q_2=0`$. The latter adjustment has zero first derivative in $`\alpha,\beta`$ by the normal integrals. Thus the derivatives in these parameters are exactly $`(A,\Phi)`$ and $(D,0)$.

### The final equation

Write the three target parameters as $`r=\delta \rho`$, and take $`\alpha=\delta`$, $`\beta=\delta b_0`$. Divide $`2\sum_i Q_i`$ by $`\delta^2`$. This extends analytically to $`\delta=0`$ because its expansion has no constant or linear term. At $`\delta=0,\rho=0`$ the quotient is $`\mathcal B(A+b_0D,\Phi)`$. This quadratic in $`b_0`$ is positive at zero with strictly negative leading coefficient, so it has a simple real root. The implicit function theorem supplies an exact solution near that root for $`\delta,\rho`$ sufficiently small. In particular we can first fix a small nonzero $`\delta`$ and then reach a whole neighborhood of zero target tides. If convergence to flat space as $`r\to0`$ is desired, take $`\delta=\sqrt{\|r\|}`$ for nonzero $r$. The analytic construction of the spacetime applies with the extended parameters before this last substitution.

**Even zero tides at all three vertices do not force flatness inside.** Take $`\rho=0`$ and keep a small nonzero $`\delta`$ in the construction above. On the boundary, the first variation of $f$ in $`\delta`$ is $`\Phi/2`$, since all the remaining corrections there vanish. This cannot vanish identically by harmonicity and the nonconstant choice of $`\Phi`$. The lapse therefore varies even though its gradient vanishes at all three corners. In a flat static metric the spatial Hessian of the lapse with respect to the physical spatial metric is zero, by the time-space components of curvature. Its gradient would then be parallel and everywhere zero on this connected region, a contradiction.

Run **python3 -I -B metric/check_beamtriangle.py** for the [algebra checks](check_beamtriangle.py) and [results](beamtriangle_results.txt). These tests cover corner compatibility, the screen identity and the linear controls. The existence proof uses the analytic construction above.
