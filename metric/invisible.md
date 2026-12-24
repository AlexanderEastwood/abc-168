# Even a vacuum can hide tides from every link of a finite array

Suppose a finite array of clocks exchanges light pulses. Every clock runs at its flat-space rate. Every pair records exactly its flat-space light time. The directions of departure and arrival match as well. All the clocks are freely falling and stay at rest in the chosen coordinates. Could they still measure different tides?

**Yes, even if the vacuum Einstein equation is imposed exactly.** The following construction is local, static and real analytic. There is also a way to expose a hidden tide. [Three beam areas](#6-three-more-readings-that-can-expose-a-hidden-tide) suffice to rule out any nonzero tidal matrix at their common launch site when all three measurements agree with flat space under the conditions below. It strengthens the [finite-station example](optical.md#6-a-gravity-test-from-the-averages-alone), which left the field equation open.

## 1. Statement and limits

Choose any finite set of distinct points $`p_i`$ in Euclidean three-space. Fix parallel orthonormal axes in the flat reference model. At each site independently prescribe a sufficiently small real symmetric trace-free $`3\times3`$ matrix $`E_i`$. There is a spacetime on $`\mathbb R`$ times an open spatial ball containing the entire array with these properties.

* $`\mathrm{Ric}_g=0`$. The stationary worldlines through the sites are geodesics, their proper time is $t$ up to offsets, and their spatial orthonormal frames can be chosen parallel along the worldlines.
* The earliest coordinate light time in either direction between $`p_i`$ and $`p_j`$ is $`|p_i-p_j|`$. In the chosen frames the ray has its Euclidean direction at both endpoints.
* For the unit stationary velocity $V$, the matrix of $g(R(X,V)V,Z)$ on the spatial frames at $`p_i`$ is exactly $`E_i`$. A nonzero matrix witnesses genuine curvature at that site.

There is no general-position assumption, even on collinear sites. The smallness neighborhood may depend on the array. The metrics tend to Minkowski space on the observing region as the prescribed matrices tend to zero. All propagation is inside the domain. We make no claim about asymptotic flatness, a complete exterior or a horizon. Indeed [Anderson's rigidity theorem](https://arxiv.org/abs/gr-qc/0001091) concerns geodesically complete stationary vacua.

Every [clock-weighted sharing cost](optical.md#2-a-clock-at-only-one-end-of-each-trip), oriented return and repeated route through this same array therefore agrees exactly with the flat model. An observer could distinguish the models by testing relative accelerations of nearby free masses. The assertion concerns the listed point and link data, excluding beam focusing, observations at intermediate points or active changes to the geometry. For comparison, [Lassas, Uhlmann and Wang](https://arxiv.org/abs/1703.10704) use active measurements on a neighborhood.

## 2. A family of exact static vacua

We first construct a finite-dimensional analytic family for each degree bound $D$. Use the static reduction
```math
 g=-e^{2u}dt^2+e^{-2u}h,\qquad
 \mathrm{Ric}_h=2\,du\otimes du,\qquad \Delta_h u=0 .
```
The last two equations are equivalent to vacuum for this ansatz. See [Anderson, equations (2.1)–(2.4)](https://arxiv.org/pdf/gr-qc/0001091#page=8) with zero twist. The optical metric for light time is $a=e^{-4u}h$. Let the parameters be the coefficients of an arbitrary polynomial $f(x,y)$ of degree at most $D$, near zero.

Take spatial normal form $h=dz^2+q(z)$, where $q$ is a two-dimensional metric depending also on $x,y$. On $z=0$ set
```math
 u=f,\quad \partial_z u=0,\quad
 q=e^{2v}(dx^2+dy^2),\quad \partial_z q=0,\quad
 (\partial_x^2+\partial_y^2)v=-f_x^2-f_y^2.
```
We can choose $v$ polynomial, quadratic in the parameters. Apply a fixed linear polynomial right inverse of the planar Laplacian to the right side. Integrate a monomial twice in $x$, then cancel the resulting $y$-derivative error by the same procedure until its degree in $y$ runs out.

Put $`K=\partial_z q/2`$, $`H=\mathrm{tr}_q K`$. The tangential Ricci equations and the harmonic equation are
```math
 \partial_z K_{ab}=\mathrm{Ric}(q)_{ab}-HK_{ab}
 +2K_{ac}K^c{}_b-2u_a u_b,\qquad
 \partial_z^2 u=-H\partial_z u-\Delta_q u .
```
Together with $`\partial_z q=2K`$, these are in analytic Cauchy–Kowalevski form for the second normal derivatives of $q,u$. They give analytic solutions on a common neighborhood of $(x,y,z)=(0,0,0)$ for small parameters, jointly analytic by including the parameters as additional tangential variables. This is analytic local existence. It does not require well-posedness in a smooth norm. For the related Gaussian-coordinate method see [Ammann, Andrei Moroianu and Sergiu Moroianu, section 2](https://arxiv.org/pdf/1106.2066#page=6).

### Checking the constraints

Write $`B=\mathrm{Ric}_h-2du\otimes du`$ and $`C=B-(\mathrm{tr}_h B)h/2`$. The contracted Bianchi identity and $`\Delta_h u=0`$ give $`\mathrm{div}_h C=0`$. On the initial surface $K=0$ and $`u_z=0`$, so $`C_{za}=0`$ by Codazzi. The Gauss equation gives
```math
 C_{zz}=-R(q)/2+|df|_q^2=0
```
by the prescribed equation for $v$. Throughout the solution $`B_{ab}=0`$ by construction, hence $`C_{ab}=-C_{zz}q_{ab}`$. The divergence equations are now a homogeneous linear first-order system solved for $`\partial_z C_{zj}`$, with only tangential derivatives and lower-order terms on the right. Analytic uniqueness from zero data makes $C$ and therefore $B$ vanish.

At zero parameters $u=0$ and $h$ is Euclidean. Its first variation $`\dot h`$ is zero because the forcing in the Ricci equation and the initial metric changes are quadratic. The variation $`\dot u`$ ranges over **all harmonic polynomials of degree at most $D$ even in $z$**. Indeed the linearized equation is the Euclidean Laplace equation with the given polynomial trace and zero normal derivative. Its solution is the finite series
```math
 P(x,y,z)=\sum_{j\ge0}\frac{(-1)^j z^{2j}}{(2j)!}
 (\partial_x^2+\partial_y^2)^j\dot f(x,y).
```

## 3. Which data to vary

First put all stations strictly above the plane $z=0$. We may translate the reference array. Use as segments the pairs whose open straight segment contains no other station. On each line through several sites these are the consecutive intervals. Distinct such segments have no overlapping interiors of positive length.

For each site use as measured quantities $u$, its three first spatial derivatives and the five independent entries of the trace-free tidal matrix in an orthonormal frame. Choose frames using the positive inverse square root of the spatial metric matrix in the fixed coordinates. A fixed spatial frame on a static worldline with $du=0$ is parallel along that worldline. Static vacuum makes the tidal trace zero. The linearized measurements are
```math
 P(p_i),\qquad \nabla P(p_i),\qquad \nabla^2P(p_i)
```
with the last entry already trace-free. This follows also from the [stationary tidal formula](optical.md#6-a-gravity-test-from-the-averages-alone) linearized at $u=0$ and zero shift.

For each segment of length $l$ from $p$ to $q$ choose a direction $e=(q-p)/l$. Measure its light time and the two transverse components of the ray direction at each endpoint, using the travel orientation at both ends. For small perturbations the missing component is fixed by unit length and its positive sign. The optical and physical spatial frames differ by a scalar and give identical unit direction components.

At the flat solution the first variation of the optical metric is $-4P$ times the identity. The length variation on the line $x(s)=p+se$ is therefore
```math
 \dot d(p,q)=-2\int_0^l P(x(s))\,ds .
```
Endpoint gradients of the distance are the negative initial and positive final unit covectors. Differentiate the preceding formula in transverse endpoint directions. The first variations of length of the straight reference interval and transverse changes from frame normalization are both zero. Thus the two transverse direction variations, projected by $`\Pi_e=I-ee^{\mathsf T}`$, are
```math
 2\int_0^l(1-s/l)\Pi_e\nabla P(x(s))\,ds,\qquad
 -2\int_0^l(s/l)\Pi_e\nabla P(x(s))\,ds .
```
These are independent transverse moments. No variation of the ray's interior is needed for the first length derivative.

## 4. Independence on harmonic functions

We show that the measurements in section 3 have independent differentials on the space of even harmonic polynomials, with degree allowed to grow. This step is specific to a three-dimensional spatial measurement problem.

Let $L$ be a real linear combination of the functionals there, zero on every such polynomial. Write $`\rho`$ for reflection across $z=0$. For a test function $`\phi`$ let
```math
 L_+(\phi)=L(\phi+\phi\circ\rho).
```
This symmetrized distribution annihilates all harmonic polynomials. Its support is contained in the array, the segments and their mirror images. For $y$ outside this finite graph, consider
```math
 V(y)=L_{+,x}\big(|x-y|^{-1}\big).
```

For $`|y|`$ sufficiently large the Taylor series of the kernel in $x$ about zero converges with two derivatives on a neighborhood of the support. Each homogeneous part is harmonic since the kernel is harmonic there. Thus $V$ vanishes outside a large ball. It is harmonic off the graph. The complement of finitely many segments and points in three-space is connected, as one can join any two exterior points by two straight segments via a generic intermediate point. Analytic continuation gives $V=0$ throughout the complement.

Consider a subinterval of one original segment away from the endpoints, all crossings and the mirror graph. Its contribution, apart from terms bounded near an interior point $`x(s_0)`$, has the form
```math
 \int\left[A\,|x(s)-y|^{-1}
 +B(s)\cdot\nabla_x |x(s)-y|^{-1}\right]ds ,
 \quad B(s)\perp e,
```
with $A$ constant and $B$ affine. Put $`y=x(s_0)+\epsilon n`$ for a transverse unit vector $n$ and integrate over a short symmetric interval about $`s_0`$. The first term is $`2A\log(1/\epsilon)+O(1)`$. The second is
```math
 \int_{-\delta}^{\delta}
 \frac{\epsilon B(s_0+t)\cdot n}{(t^2+\epsilon^2)^{3/2}}\,dt
 =\frac{2 B(s_0)\cdot n}{\epsilon}+O(1).
```
The odd term vanishes. Since $V=0$, first $`B(s_0)=0`$ in both transverse directions, then $A=0$. Varying $`s_0`$ kills both affine coefficients. This removes all segment terms.

At each site the remaining singularities are point monopole, dipole and trace-free quadrupole terms. On a small sphere centered there they are proportional to $r^{-1}$, $r^{-2}$ times a linear form in the unit direction, and $r^{-3}$ times a trace-free quadratic form, respectively. The terms are recovered successively from most to least singular. For the last derivative order use $`\nabla^2 |x|^{-1}=(3nn^{\mathsf T}-I)/r^3`$. Every coefficient must vanish. The mirror contributions are separated because all original sites are above the plane. Thus $L=0$.

## 5. From linear measurements to exact equality

Independence into a finite-dimensional data space implies surjectivity for some **finite** degree $D$. First choose that degree for the translated reference array. This rank persists if the whole array is shrunk about the origin by any factor $`\lambda>0`$. Indeed $`P(X)\mapsto P(X/\lambda)`$ is a bijection on the same finite polynomial space, and each measurement just picks up a nonzero scale factor. This order of choices matters since the common existence neighborhood in section 2 can depend on $D$.

Shrink the array into a small ball inside that neighborhood. For all sufficiently small parameters the optical rays used here are unique short minimizing arcs varying smoothly with the parameters. One justification is to fix a larger closed ball inside the existence domain, on which the optical metrics converge in $C^2$ to the Euclidean metric. The endpoint exponential maps for initial points near the center, on a fixed small velocity ball, are uniformly $C^1$-close to translation. They are injective there, with images covering a fixed smaller ball. The Gauss lemma gives minimality inside these normal neighborhoods. A path escaping the smaller region cannot compete if the array was placed sufficiently far inside, by uniform comparison with Euclidean length. We can take all segment chains along any one line to have total length well inside the same normal radius.

The ordinary finite-dimensional implicit function theorem now gives exact solutions. Restrict the parameters to any subspace on which the derivative onto the listed measurements is an isomorphism. Keep all values $`u(p_i)`$ and gradients at zero, all segment times and directions at their flat values, and vary the five tidal entries independently at each station. The perturbed line segments joining consecutive collinear stations have matching unit tangent at each common endpoint, so concatenate to a single geodesic by uniqueness. It is minimizing by the same short-length bound. Nonconsecutive times add and directions also match. This proves the full pairwise assertion.

Undo the shrinkage by pulling the spacetime back under $`(t,X)\mapsto(\lambda t,\lambda X)`$ and multiplying the metric by $`\lambda^{-2}`$. This preserves vacuum, restores the target lengths and clock rates, and multiplies the unit-frame tidal components by $`\lambda^2`$, leaving a nonempty neighborhood of zero available. Translate the coordinates back. This completes a local existence proof for **exactly equal observations**, beyond agreement to first order.

The argument also applies to an adaptive deterministic procedure that terminates on flat data using only these measurements among finitely many stationary sites. Keep the entire flat transcript fixed using the construction on its union of sites. This does not cover direct tidal observations or an infinite sequence of new stations.

## 6. Three more readings that can expose a hidden tide

Replace a single ray by an **infinitesimal initially parallel beam**. Measure its final transverse area relative to its launch area. The timing experiment above contains no such measurement. Use geometric optics and exclude focal points along each beam through reception. For any fixed finite array the construction can be taken close enough to flat to meet that condition, by continuous dependence of the Jacobi equation.

**If three such beams leave a site along three distinct spatial lines and all three keep their area at reception, the static vacuum tidal matrix at that site is zero.** A return along the same line does not count as another line. This provides a test against the flat model. It need not recover a general nonzero matrix or determine the geometry between beams.

### From one area ratio to a transverse curvature

The single-beam equality is a known focusing result. See [Korzyński and Serbenta, Theorem III.1](https://arxiv.org/pdf/2111.12789#page=8) on distance slip. Here is a direct version in our convention. Normalize the initial affine tangent to $k=V+n$ for the unit launch direction $n$. In a parallel orthonormal screen along the ray let $`\mathcal R_{ij}=g(R(e_i,k)k,e_j)`$. For the transverse Jacobi matrix $J$ and deformation matrix $B$,
```math
 J''=-\mathcal R J,\quad J(0)=I,\quad J'(0)=0,\qquad
 B=J'J^{-1},\qquad B'=-B^2-\mathcal R.
```
The screen represents transverse vectors modulo $k$. The area ratio is $`\det J`$, positive until the first focus. Symmetry of $B$ follows from its equation and initial value. In vacuum $`\mathrm{tr}\,\mathcal R=0`$, so $`(\log\det J)''=-\|B\|_F^2`$ with Frobenius norm. At affine length $L$ this gives
```math
 d=-\log(A_{\rm end}/A_{\rm start})
   =\int_0^L (L-s)\|B(s)\|_F^2\,ds .
```
Thus $d=0$ forces $B=0$ and then $`\mathcal R=0`$ on the entire segment. This argument never identifies clock time with affine distance.

### From three transverse curvatures to the tide

In a static vacuum the time slices have zero second fundamental form. The mixed curvature with one time index vanishes by Codazzi. The spatial Ricci tensor equals $E$ by Gauss and spacetime vacuum, with scalar curvature zero. The three-dimensional Riemann tensor is determined by Ricci. In particular on $`X,Z\perp n`$ its sectional form in the $n$ direction is $`E(X,Z)+E(n,n)\langle X,Z\rangle`$. Adding the time part gives
```math
 \mathcal R_n(0)=2E|_{n^\perp}+E(n,n)I_2 .
```
Vanishing means the restriction of $E$ to the transverse plane is a scalar form. Any two such planes intersect along a line, so all three scalars must be the same $c$. The polynomial $`x^{\mathsf T}(E-cI)x`$ then vanishes on three distinct planes. Each defining linear form divides it. Its degree is only two, hence it vanishes identically. Finally $`\mathrm{tr}\,E=0`$ forces $c=0$.

Two directions do not suffice for this **pointwise linear algebra**. A pure off-diagonal $`E_{12}=E_{21}\ne0`$ is invisible at launch along axes one and two. This example makes no assertion that the full area ratios along both paths must remain one.

### A stability estimate

Suppose an upper bound on $d$ is available and the screen curvature varies at most $M$ per unit affine length in Frobenius norm. For $`0\lt h\le L/2`$, put $`I_h=\int_0^h\|B\|_F^2\,ds\le 2d/L`$. Integrate the equation for $B'$ against $1-s/h$ on $[0,h]$. Integration by parts on the left gives $`h^{-1}\int_0^h B\,ds`$, of norm at most $`\sqrt{I_h/h}`$. The quadratic term costs at most $`I_h`$ and replacing the curvature by its initial value costs at most $Mh^2/6$. Consequently
```math
 \|\mathcal R_n(0)\|_F
 \le 2\sqrt{\frac{2d}{Lh^3}}+\frac{4d}{Lh}+\frac{Mh}{3}.
```
A common positive lower bound on $L$ suffices. If the three launch directions are orthonormal,
```math
 \sum_{i=1}^3\|\mathcal R_{e_i}(0)\|_F^2
 =6\sum_i E_{ii}^2+8\sum_{i\lt j}E_{ij}^2\ \ge\ 4\|E\|_F^2.
```
For fixed bounds, taking $h$ proportional to the fifth root of a common small area log deficit gives a tidal bound of order $d^{1/5}$. For any three fixed distinct lines, the linear map from trace-free tides to the three screens is injective by the plane argument above. Its inverse on the range is bounded, with a constant that may deteriorate as directions coalesce. We make no sharpness claim. The exact zero test requires neither the derivative bound nor knowledge of $L$.

See also [five directions in a changing geometry](nullsky.md), [the arithmetic scanner](skyrecord.md) and [the information in beam histories](polarwaves.md).

## 7. Checks

Run **python3 -I -B metric/check_invisible.py** for [finite checks](check_invisible.py) and [results](invisible_results.txt). The script verifies full row rank for sample arrays using modular arithmetic on rational derivatives, a polynomial right inverse of the planar Laplacian, and the three-axis identity. Analytic existence and nonlinear matching rely on the proof. No priority claim is made.
