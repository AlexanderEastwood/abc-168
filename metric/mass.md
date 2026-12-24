# How much of gravity is missing from the complete setting?

**Even if we specify every value of the setting, the two gauge connections and their transports around every cycle, one continuous gravitational parameter is still free in the simplest expanding torus family.** In the opposite direction, fixing the geometry as well as the gauge data can still leave [arbitrarily many different settings](torus.md).

We first classify the local freedom under a warped metric assumption. Then we show how it affects a light experiment. The Einstein equation is supplied, and a cosmological constant is optional. The setting and gauge data in the comparison are fields on the same differentiable manifold. Access to proper times, known null trajectories or a list of which paths are timelike would supply **extra** metric information.

This calculation has close precedents. See [Schmidt on plane-symmetric Birkhoff theorems](https://arxiv.org/abs/gr-qc/9712034), [Astorino et al. on toroidal Einstein–Skyrme black holes](https://arxiv.org/pdf/1805.12252#page=7) and [Giacomini and Ortaggio on related sigma-model solutions](https://arxiv.org/abs/1907.02563). The radial solution and the existence of an integration constant have precedents in those settings. Our question concerns the ambiguity left by the particular paired transport record, including its global identifications.

## 1. What is assumed

Use the [Hopf reduction](winding.md) with positive $`\kappa,\sigma,\gamma`$. Add $`\Lambda g`$ to the trace-reversed Ricci source, with $`\Lambda=0`$ as in the original experiment unless explicitly varied. Set $`C=\kappa\sigma`$, $`D=\kappa\gamma/2`$. Use a Lorentzian base metric $b$ in two dimensions and a smooth positive function $a$ on the base. The ansatz is

```math
g=b+a^2(dx^2+dy^2),\qquad
\Phi=2^{-1/2}(e^{i\sqrt2 X},e^{i\sqrt2 Y},0),
\qquad (X,Y)^\top=R_\theta(x,y)^\top .
```

The angle is constant. The setting has $Q=dx^2+dy^2$ and solves its equation for every such $b,a$. Indeed only angular derivatives enter the flux, the weights depend only on the base, and the angular Laplacian of $`\Phi`$ is $`-2\Phi`$, normal to the sphere. The [source formula](silent.md#1-field-equations) gives the two mixed Ricci eigenvalues, each twice,

```math
\lambda_b=\Lambda-D/a^4,\qquad
\lambda_{\rm ang}=\Lambda+C/a^2+D/a^4,\qquad
R=4\Lambda+2C/a^2 .
```

All conclusions in the next section are local. A [translation theorem](rigid_base.md) gives conditions under which the angular independence follows from the field equations. The ansatz prescribes an orthogonal product with a flat angular metric scaled by a function on the base. We have assumed neither a static solution nor homogeneity of the base.

## 2. One integration constant and an exceptional product

Put $`s=|da|_b^2`$ with its Lorentzian sign and $`\Delta_b a=\mathrm{tr}_b\nabla^2 a`$. Directly, the extra Christoffel symbols are $`\Gamma^i_{Aj}=a_A\delta^i_j/a`$ and $`\Gamma^A_{ij}=-a\nabla^A a\,\delta_{ij}`$, with capitals on the base. Accordingly
```math
\mathrm{Ric}(g)_{AB}=\mathrm{Ric}(b)_{AB}-2a^{-1}\nabla_A\nabla_B a,\qquad
\mathrm{Ric}(g)_{ij}=-(a\Delta_b a+s)\delta_{ij}.
```
The mixed components vanish. In two dimensions the base Ricci tensor is pure trace. Thus
```math
\nabla^2 a=\tfrac12(\Delta_b a)b,\qquad
a\Delta_b a+s=-C-D/a^2-\Lambda a^2.
```
In particular $`ds=(\Delta_b a)\,da`$. Integration on a connected patch gives
```math
\boxed{\mu=-a(s+C-D/a^2+\Lambda a^2/3)},\qquad
s=-f(a),\qquad
f(a)=C+\mu/a-D/a^2+\Lambda a^2/3 .
```
There was no division by $da$. Substitution gives $`\nabla^2a=-f'(a)b/2`$. The oriented dual of the gradient is Killing since the area form is parallel and the Hessian is pure trace. Its squared norm is $f$.

Where $`da\ne0`$, use $a$ and a coordinate along this Killing field. One may choose the transverse coordinate lines to be null, by propagating one null section transverse to the Killing field along its flow. In these coordinates the mixed coefficient has absolute value one by the definition of the dual, giving after a possible sign reversal
```math
b=2\,da\,dz+f(a)\,dz^2.
```
This form is regular even at a zero of $f$ when $`da\ne0`$. Its Gaussian curvature is $f''/2$, and $`f''/2+f'/a=\Lambda-D/a^4`$ verifies the remaining Einstein equation. These formulas also prove sufficiency. Where $`f\ne0`$, completing the square gives the equivalent form $`-da^2/f+f\,d\widetilde z^2`$. In particular $f>0$ gives an expanding or contracting branch with spacelike Killing field.

If $a$ is constant, the angular equation requires
```math
\Lambda=-C/a^2-D/a^4<0.
```
Then $b$ has constant Gaussian curvature $`\Lambda-D/a^4`$ and any such product works. There is no patch with nonzero everywhere-null $da$, since $f$ cannot vanish on an interval of radii.

**Critical points.** If $da=0$ at a point and $f'=0$ there, along each base geodesic of constant squared speed $e$ one has $a''=-ef'(a)/2$ with zero initial derivative. Uniqueness forces the constant solution in a normal neighborhood, then on the connected patch. Otherwise the critical point has nondegenerate Hessian and is isolated. No additional local freedom enters at that point. In base normal coordinates the same ODE fixes the radius along each geodesic. The Gaussian curvature is $f''(a)/2$ by continuity, so the Jacobi equation with fixed initial data determines the normal-coordinate metric as well. In detail, compare two such points by a linear isometry between the tangent planes. The geodesics have matching speeds and radii, hence identical curvature matrices in corresponding parallel frames. The Jacobi fields with zero initial value and prescribed initial derivative give corresponding differentials of the exponential maps. Their inner products coincide. This proves local equivalence for any two such germs at the same radius.

## 3. Two independent failures of reconstruction

Fix $`C,D,\Lambda`$ and a common radius interval with $f>0$ for an open interval of $`\mu`$. Compactify $x,y$ as in [the torus construction](torus.md#4-compact-spatial-slices-and-the-spin-signs) and $`\widetilde z`$ with a fixed period. For instance take $`\Lambda=0`$, $`\mu\ge0`$ and $`a>\sqrt{D/C}`$. For the same angle, $`\Phi`$ as a function of these coordinates is literally the same for all $`\mu`$. The block projectors and their connections are pulled back by this same function. Their transports on **every** prescribed path agree, with the same spin transitions. These are spatially compact examples.

Nevertheless different $`\mu`$ are inequivalent even locally under arbitrary spacetime relabelling. The scalar curvature determines $`a=\sqrt{2C/(R-4\Lambda)}`$. The norm of its derivative gives $s$ and the displayed formula gives $`\mu`$. On the expanding branch the invariant expansion of the angular scale along the future normal to a radius slice is $`\sqrt f/a`$. Even with $`\Lambda=0`$ it changes continuously while the full setting and gauge record stays fixed. At a fixed value of $a$ all algebraic Ricci eigenvalues still agree.

For the reverse comparison hold $`\mu`$ fixed and change the winding. With the rectangular periods for $`D_0=5^m`$ the [count of distinct compact classes](torus.md#5-counting-the-unseen-alternatives) is $m+1$ even after spacetime relabelling. All have the same metric and paired gauge transports up to frame choice. Thus a single paired transport record allows both an interval of metric choices and arbitrarily many choices of the global setting as the period is varied. Even allowing a **fixed unitary** change of all five internal levels does not identify the latter classes. The rank-two Hopf projector obeys $`\mathrm{tr}(P(X)P(Y))=1+X\cdot Y`$ for $`X,Y\in S^4`$. Indeed on the four active complex dimensions $`P=(I+X\cdot\Gamma)/2`$ with traceless Clifford matrices satisfying $`\{\Gamma_i,\Gamma_j\}=2\delta_{ij}I`$, and it vanishes on the spectator. A common unitary identification preserves all these inner products, hence extends on the real spans to an orthogonal target identification by matching Gram matrices. The torus classification already allows these.

In a [different compact family](nut.md) two continuous geometric parameters remain free, and fixing even the initial spatial metric and its volume rate can leave two branches.

## 4. When the direction of the periods stays out of reach

Consider only classical test signals on the prescribed homogeneous geometry, launched and received by one comoving observer after some $`a_0`$ on the expanding branch, with no information brought from elsewhere. Write $`L=\sqrt2\pi D_0`$ for the shortest angular period. The [causal-diamond proof](compass.md#4-why-no-shorter-preparation-suffices-in-a-causal-diamond) works for every $f>0$ here. The maximum angular travel between radii $`a_0,a_1`$ is
```math
\Delta(a_0,a_1)=\int_{a_0}^{a_1}\frac{da}{a\sqrt{f(a)}} .
```
A return marking the shortest direction is possible exactly when $`\Delta\ge L`$. At $`\Lambda=0`$ the budget grows without bound at late radius. Increasing $`\mu`$ strictly decreases the budget over any fixed nonempty common interval, although the setting and all its gauge transports are unchanged. The set of usable paths supplies independent information.

With $`\Lambda>0`$ the budget to infinite future radius is finite. For example take $`\mu\ge0`$ and $`a_0>\sqrt{D/C}`$. Then
```math
\Delta(a_0,\infty)<\frac{\sqrt{3/\Lambda}}{a_0}.
```
When the right side is at most $L$, **no amount of waiting** enables a return around an angular period. The observer has infinite future proper time since $`\int^\infty da/\sqrt{f(a)}`$ diverges. Every finite causal diamond still lifts in angle, and all such lifted records are consistent by choosing the same origin. The simultaneous angular rotation relating two allowed settings therefore identifies all of these local classical observations in corresponding frames. With sufficiently large $`D_0=5^m`$ this hides arbitrarily many inequivalent global settings even across this observer's entire campaign. This statement excludes external reference marks, topology-dependent preparations and operations changing the geometry. For context see [cosmic topology and horizon depth](https://arxiv.org/pdf/gr-qc/0105002#page=10).

Run `python3 -I -B metric/check_mass.py` for [checks](check_mass.py) and [recorded results](mass_results.txt). The reconstruction and global comparisons use the arguments above.
