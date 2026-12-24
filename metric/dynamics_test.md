# Can even perfect agreement on Einstein histories identify the law?

Suppose we had the entire spacetime metric, every setting of the detector and every gauge transport for **every** local solution of the proposed Einstein model. Could a different action pass every one of those tests?

**Yes. We can classify the ambiguity in a broad class of actions.** If curvature enters only through the Ricci scalar, the extra freedom consists of a term at least quadratic in one specific equation, plus a topological term and an overall normalization. We give an exact theory in this class with an extra propagating scalar of positive kinetic energy. It admits two histories with identical detector fields and even the same light paths, but different clock rates. We also give histories that share the entire initial curvature tensor and later diverge.

In the examples, the internal connection is specified as a differential form. Contracting it against a physical orthonormal frame, measuring redshifts or reading clock intervals would supply extra metric information.

The question is whether a theory **admits** every observed solution. The competitor can admit extra solutions. We do not require that the two solution sets coincide.

For the converse, see [section 8](#8-what-if-we-insist-on-exactly-the-same-solutions) on analytic actions and second-order equations, followed by the smooth results in sections 9 and 10. A [separate test](branch.md) explains why even perturbations to every order can miss a different law.

The [Ricci tensor extension](riccilaw.md) allows all ten Ricci components in the first classification and the restriction on fourth derivatives. The detailed scalar dynamics below use the narrower hypotheses here.

## 1. Precise classification

Use the [coupled model](beam.md#1-the-coupled-model) with positive $`\kappa,\sigma,\gamma`$ and a fixed cosmological constant $`\Lambda`$. Work locally in four oriented dimensions with signature $(-+++)$ and vary both the metric and the settings. The internal Lie algebra has a positive invariant inner product. The target is a connected analytic Riemannian manifold with an analytic metric-compatible internal connection. This includes the [Hopf model](winding.md) and the [36 settings](../geometry/README.md#1-what-we-add) in their analytic formulation. The theorem is applied separately to a chosen target, with **all** of its original local analytic solutions as tests.

Write $q$ for the map into that target, $X=dq$, $Q$ for the pullback metric and $F$ for the curvature of the pulled-back connection. In particular $F$ is a prescribed function of $q,X$. Write
```math
 T=g^{ij}Q_{ij},\qquad I=\langle F_{ij},F^{ij}\rangle,\qquad
 L_0=R-2\Lambda-\kappa\sigma T-\kappa\gamma I/2,\qquad
 E=R-4\Lambda-\kappa\sigma T.
```
Use the action $`\int L_0\,dV_g/(2\kappa)`$, with $R$ the Ricci scalar. Its metric equation has trace $-E=0$ since the gauge stress is traceless.

Allow any smooth local scalar $P(R,g,q,X)$ in place of $`L_0`$, defined on the entire space of these arguments. It is invariant under oriented coordinate changes, with no background spacetime objects. In particular it may use all algebraic contractions of the internal fields, including parity-sensitive ones. It may depend nonlinearly on $R$ but has no other metric derivatives, no higher derivatives of $q$ and no independent extra fields.

**Theorem.** Every original solution remains a solution exactly when
```math
 \boxed{\quad P\,dV_g=(cL_0+E^2 A(R,g,q,X))\,dV_g+q^*\omega .\quad}
```
Here $c$ is constant, $A$ is a smooth scalar of the allowed arguments and $`\omega`$ is a smooth closed four-form on the target. Any required internal symmetries must still be respected. The test permits degenerate competitors such as the zero action. One may separately fix the normalization $c=1$.

For example, with the detector part held fixed, a change solely to the gravity term $`R-2\Lambda`$ by a smooth function of $R$ must vanish. Indeed, the proof gives $`P_R=c`$ whenever $E=0$. For a positive-dimensional target, $T$ spans the real line since a rank-one gradient can be spacelike or timelike. Thus the change is affine in $R$. Its derivative times the trace-free Ricci tensor must vanish even at a nonzero spacelike rank-one gradient, where that tensor is nonzero. Its constant part then also vanishes. This conclusion needs the full range of test data. The [Pell waves](pell.md) alone have fixed $`R=R_*`$ and would admit the pure gravity correction $`\beta(R-R_*)^2`$ for any constant $`\beta`$.

## 2. Why the required initial data exist

At an event choose Gaussian time $t$ and a spatial slice with flat initial metric $`h_{ij}=\delta_{ij}`$ in local Cartesian coordinates. We can prescribe **arbitrary analytic** initial settings $q$ and initial normal velocities $`v=q_t`$ locally. Only a finite list of their derivatives at the event will be used, so polynomials in a target chart suffice. Here are details of the gravitational constraints, since free variations of those derivatives are essential.

Let $`K=\partial_t h/2`$ be the initial expansion tensor. The constraints are
```math
 (\mathrm{tr} K)^2-\mathrm{tr}(K^2)=2\Lambda+2\kappa\rho,
 \qquad
 \partial_i K_{ij}-\partial_j\mathrm{tr}K=\kappa S_{0j}.
```
Here $`\rho,S_{0j}`$ are the energy and mixed entries of the original matter stress, analytic in the setting data through $X$. These identities follow from $`G_{00},G_{0j}`$ in Gaussian time, using $`\Gamma^0_{ij}=K_{ij},\ \Gamma^i_{0j}=K^i{}_j`$.

Choose $`K_{22}+K_{33}\ne0`$ and solve the first equation algebraically for $`K_{11}`$. Prescribe $`K_{33},K_{23}`$ freely. In the three remaining equations the coefficients of the derivatives in direction 1 of $`(K_{22},K_{12},K_{13})`$ are $`\mathrm{diag}(-1,1,1)`$. In fact $`K_{11}`$ occurs only via tangential derivatives after cancellation in the first momentum equation. Thus the [Cauchy–Kowalevski theorem](https://doi.org/10.1515/crll.1875.80.1) gives analytic solutions with the remaining data free on $x^1=0$. In particular $K$ at the event can be held fixed when $q,X$ are fixed, even as higher setting derivatives vary.

Evolve by the spatial trace-reversed Einstein equations and the setting equations. The spatial Ricci components of spacetime contain $`\partial_t K_{ij}`$ with coefficient one and no other second time derivatives. In the setting equation the time matrix, up to sign, has quadratic form
```math
 \sigma |w|^2+\gamma\sum_{i=1}^3|B_q(w,X_i)|^2
```
in a spatial orthonormal frame, where $B$ is the curvature of the target's internal connection. This is the velocity Hessian of the matter Lagrangian and is positive definite. Neither system needs the other's second time derivatives. Analytic evolution therefore exists locally by the same theorem. To see constraint propagation, write $D$ for the Einstein equation residual before trace reversal. Its divergence vanishes by the Bianchi identity and setting equation, the latter giving stress conservation by varying under compactly supported coordinate changes. The solved equations give $`D_{ij}=h_{ij}D_{00}`$. Thus divergence gives a homogeneous first-order system solved for the time derivatives of $`D_{0\mu}`$, with zero analytic data. Uniqueness gives $D=0$.

This use of analytic solutions does not assert stable evolution for arbitrarily large data. If one requires strict hyperbolicity estimates and tests only a smaller open set, the argument about derivatives below applies there. Extending a smooth result from a restricted set to arbitrary gradients would need additional justification.

## 3. Necessity

The metric variation of the new integrand gives
```math
 P_R\mathrm{Ric}_{ij}
 +(g_{ij}\Box-\nabla_i\nabla_j)P_R
 +P_{g^{ij}}-\tfrac12P g_{ij}=0 .
```
The partial derivative in $g^{ij}$ holds $R,q,X$ fixed. This follows by integrating the two derivatives in $`\delta R`$ by parts. On every original solution substitute
```math
 R_E=4\Lambda+\kappa\sigma T,\qquad U(g,q,X)=P_R(R_E,g,q,X).
```
This substitution holds as a spacetime identity, so it is valid **inside** the Hessian. The Ricci tensor is algebraically fixed by $g,q,X$. Taking the difference of diagonal spatial entries $ii,jj$ with $`i\ne j`$ at the event thus fixes $`\nabla_i\nabla_i U-\nabla_j\nabla_j U`$ using those arguments alone.

**First remove gradients.** On the initial surface the ordinary spatial derivatives of $U$ see only the constant metric components and $`q,\partial_i q,v`$. The connection correction to its spatial Hessian is $`-K_{ij}\partial_t U`$. With $K$ and the second setting derivatives fixed, $`\partial_t U`$ is fixed. In particular $`q_{tt}`$ is determined by the setting equation from the initial data through second order and the metric through first order. Now vary one pure spatial third derivative $`q_{iii}`$ by an arbitrary target vector. The difference of the Hessian entries changes by precisely $`U_{X_i}`$ on that vector. Similarly varying $`v_{ii}`$ changes it by $`U_{X_0}`$. All these derivatives can be varied separately by section 2. Hence every $X$ derivative of $U$ vanishes for all initial values of $q,X$.

**Then remove the setting.** Coordinate invariance makes a scalar depending only on $g,q$ a function of $q$ alone, since all Lorentzian metric values are related by oriented linear transformations. Vary $`q_{ii}`$ while holding $q,X,K$ fixed. This time the difference changes by $`U_q`$ on the variation. Therefore $U=c$ is constant on the connected target.

**Finally remove the metric.** Set $`H=P-cL_0`$. Taylor expansion in $R$ gives
```math
 H=N(g,q,X)+E^2 A(R,g,q,X)
```
with a smooth remainder since $`H_R(R_E,g,q,X)=0`$. The squared term contributes zero first variation at every original solution. Thus $`N_{g^{ij}}-Ng_{ij}/2=0`$ there. Since all values of $q,X$ occur and oriented coordinate changes supply every metric value, the density $`N\,dV_g`$ is metric independent. The Lorentzian metrics at a point form a connected set, the image of the connected positive-determinant linear group.

In oriented coordinates let its coefficient be $n(q,X)$ with $X$ regarded as four columns. Then $`n(q,XM)=\det(M)n(q,X)`$ for any positive-determinant matrix $M$. Positive rescaling of one column and smoothness at a zero column show linearity in that column by differentiation at zero. Unit-determinant shears show vanishing on repeated columns, so this multilinear form is alternating. It is exactly the pullback of a target four-form $`\omega`$. Its compactly supported first variation in a target direction $w$ integrates the pullback of $`\iota_w d\omega`$ by the exterior derivative formula for a moving map. This must vanish for arbitrary variations around every test solution. The fundamental lemma and freedom of the four columns give $`d\omega=0`$. Conversely these calculations show that every displayed action passes the test. A closed term can still distinguish global topological sectors in the value of the action.

## 4. Is the squared term just a choice of variables?

It matters whether one is doing perturbation theory in a small coupling or solving a new exact system. Terms quadratic in the equations of motion can be removed order by order by a field redefinition under the usual perturbative hypotheses. See [Criado and Pérez-Victoria, section 3](https://arxiv.org/pdf/1811.09413#page=12). Here we compare **exact classical equations**, allowing independent initial data for any additional mode. We fix the metric $g$ read by an ideal minimally coupled test clock. Such a clock is an extra probe with negligible stress.

The following construction adapts the familiar curvature-to-scalar transformation. See [Whitt's quadratic-gravity example](https://doi.org/10.1016/0370-2693(84)90332-0). Introduce an auxiliary variable $`\phi>0`$ without derivatives. Define
```math
 \begin{aligned}
 Z&=R-\kappa\sigma T,\qquad \xi=\log\phi,\\
 P_{\rm aux}&=\phi Z-\kappa\gamma I/2-W(\phi),&
 W(\phi)&=\phi^2 V(\log\phi).
 \end{aligned}
```
Take a smooth $V$ with
```math
 V(0)=2\Lambda,\qquad V'(0)=0,\qquad
 V''(0)=3m^2>0,\qquad J_0=4\Lambda+3m^2>0.
```
These are choices of theory. The auxiliary equation $`Z=W'(\phi)`$ is algebraic, with $`W'(1)=4\Lambda`$ and $`W''(1)=J_0`$. It uniquely eliminates $`\phi`$ locally near $`\phi=1`$. Substitution into the action preserves the other equations since the coefficient of the induced $`\delta\phi`$ vanishes. The eliminated action has the permitted arguments, with
```math
 P=L_0+\frac{E^2}{2J_0}+O(E^3).
```
Indeed $`dP/dZ=\phi`$ at fixed $I$. One can extend $`P-L_0`$ smoothly to all $E$ by multiplying by a cutoff equal to one near zero and supported inside the inversion interval. Only that neighborhood is used in the examples.

To see the dynamics, instead set $`\widetilde g=\phi g`$ before eliminating the auxiliary variable. In four dimensions
```math
 dV_g=\phi^{-2}dV_{\widetilde g},\qquad
 T=\phi\widetilde T,\qquad I=\phi^2\widetilde I,\qquad
 R=\phi\big(\widetilde R+3\widetilde\Box\xi-\tfrac32|d\xi|^2_{\widetilde g}\big).
```
The last formula follows by subtracting the Christoffel symbols, with difference
$`-\tfrac12(\delta^i_j\xi_k+\delta^i_k\xi_j-\widetilde g_{jk}\xi^i)`$ for $g$ relative to $`\widetilde g`$. Dropping the divergence leaves
```math
 \big(\widetilde R-\kappa\sigma\widetilde T
 -\kappa\gamma\widetilde I/2
 -\tfrac32|d\xi|^2_{\widetilde g}-V(\xi)\big)dV_{\widetilde g}.
```
The factor of $`\phi`$ on the original setting term was crucial. **The detector now has no direct coupling to the new scalar.** Its only interaction with $`\xi`$ is through the metric in these variables. The scalar has the ordinary positive kinetic sign and obeys $`\widetilde\Box\xi=V'(\xi)/3`$. Its linearized mass squared about zero is $m^2$. This is a local statement about that mode, without a global stability claim.

Setting $`\xi=0`$ solves its equation for every original solution. At linear order one can hold $`\widetilde g,q`$ fixed and add any local solution of $`(\widetilde\Box-m^2)\delta\xi=0`$ because the scalar stress has zero first variation there. The clock metric changes by $`\delta g=-g\,\delta\xi`$ and $`\delta E=J_0\,\delta\xi`$. A coordinate change cannot create the latter since the background scalar $E$ vanishes identically. This perturbation preserves every composite internal transport and the conformal cone. It is an additional scalar polarization. It does not explain the origin of either Einstein tensor polarization.

## 5. Exact counterexamples with active gauge fields

Use the [Clifford setting](torus.md#2-an-exact-expanding-solution) at zero angle, so $Q=dx^2+dy^2$ and each block has nonzero curvature. Compactify $x,y$ with the indicated periods and $z$ with any fixed positive period. Use
```math
 \widetilde g=-du^2+r(u)^2(dx^2+dy^2)+b(u)^2dz^2,\qquad
 \xi=\xi(u).
```
The setting equation holds for any positive $r,b$. Its only flux is angular, proportional to the ordinary angular derivative with a factor depending on $u$, and the angular Laplacian of the setting is radial in the target embedding. The [Hopf reduction](winding.md#1-the-consistent-four-dimensional-space-of-settings) also verifies the unused setting directions in the full model.

Put $`C=\kappa\sigma,\ D=\kappa\gamma/2`$, and use primes for $u$ derivatives except on $V$. Write $`H=r'/r,\ B=b'/b,\ \theta=2H+B,\ p=\xi'`$. The spatial trace-reversed equations, scalar equation and constraint are
```math
 \begin{aligned}
 H'+\theta H&=V/2+C/r^2+D/r^4,\\
 B'+\theta B&=V/2-D/r^4,\\
 p'+\theta p&=-V'(\xi)/3,\\
 H^2+2HB&=V/2+C/r^2+D/r^4+3p^2/4 .
 \end{aligned}
```
Indeed the spatial Ricci eigenvalues are $`H'+\theta H`$ twice and $`B'+\theta B`$ once. Insert the [Hopf stress](silent.md#1-field-equations), with scalar contribution $`3d\xi\otimes d\xi/2+V\widetilde g/2`$ to the trace-reversed equation. Differentiating the last-line residual gives $`-2\theta`$ times itself. These smooth ordinary equations thus give genuine local solutions. In all comparisons below the complete map and both connections are identical on the same coordinate domain. The correspondence remains true after any time relabeling because the fields come entirely from $x,y$.

Choose the unit-radius couplings $`\Lambda=-C-D`$ including, for example, [the Pell values](pell.md#2-one-fixed-model-with-unbounded-orders), and set $K=C+2D>0$. Take
```math
 r(0)=b(0)=1,\qquad \xi(0)=0,\qquad
 p(0)=a,\qquad H(0)=B(0)=a/2 .
```
The constraint holds for every real $a$. All statements concern a sufficiently short common interval on which the inverse in section 4 is valid.

### Even the initial spacetime curvature agrees

Use clock proper time $`dt=e^{-\xi/2}du`$, $t(0)=0$. The physical scale factors are $`l=e^{-\xi/2}r`$ and $`d=e^{-\xi/2}b`$. Their expansion rates are
```math
 h=e^{\xi/2}(H-p/2),\qquad k=e^{\xi/2}(B-p/2).
```
Dots now denote $t$ derivatives. The equations give
```math
 l(0)=d(0)=1,\quad h(0)=k(0)=0,\quad
 \dot h(0)=0,\quad \dot k(0)=-K
```
independently of $a$. Indeed $H'(0)=-3a^2/4$, $B'(0)=-K-3a^2/4$ and $p'(0)=-3a^2/2$. Thus the clock metric and its entire second-order jet agree on the initial slice. At $a=0$ the original solution has $l=1$, $`d=\cos(\sqrt K t)`$. But $`E=W'(\phi)-4\Lambda`$ and $T=2/l^2$ imply
```math
 \dot R(0)=J_0 a.
```
An observer following the common initial normal can therefore distinguish these solutions by the rate of change of scalar curvature. The squared length of its gradient there is $`-J_0^2 a^2`$. The extra data belong to the new degree of freedom. There is no failure of uniqueness for complete initial data.

### Even all light paths can agree

Take the symmetric potential $`V=2\Lambda+3m^2\xi^2/2`$ and any solution above with $`a\ne0`$. Keep the **same** $`\widetilde g,q`$ and send $`\xi\mapsto-\xi`$. This solves the equations exactly, as the stress is unchanged. In this pair the initial $H,B$ are held fixed in the tilde variables. The two clock metrics are now $`e^{-\xi}\widetilde g`$ and $`e^\xi\widetilde g`$. Their causal relations and all unparametrized null geodesics agree. Indeed the conformal Christoffel correction on two copies of a null tangent is parallel to that tangent. In contrast the clock rates on the common normal threads are $`e^{-\xi/2}`$ and $`e^{\xi/2}`$ per unit $u$. These threads are geodesic since the lapse is spatially constant. Angular cycle lengths also differ on the corresponding slices. This comparison includes equal initial spatial metrics but **does not** assert equal initial expansions. The curvature-matched comparison above uses different initial tilde expansions.

## 6. Can observations ever reveal the extra law?

**Reciprocally, one observed trajectory can recover a whole function in the law, along the interval it visits.** We can do this even without knowing the initial scalar velocity $a$. It takes directional expansion data in addition to the internal measurements. The result applies to the following subclass of the actions in section 1,
```math
 P=f(Z)-\kappa\gamma I/2,\qquad
 f(4\Lambda)=2\Lambda,\qquad f'(4\Lambda)=1,
```
with $`Z=R-\kappa\sigma T`$. This includes the eliminated actions of section 4. Write $`\phi=f'(Z)`$, with no invertibility assumption here.

Consider histories of the same Clifford form in clock proper time, with the fixed initial physical scale factors, rates and rate derivatives in section 5. Put $s=h-k$. Then $`s(t)/t\to K>0`$ at launch. Subtracting the angular and $z$ components of the metric equation of section 3 gives
```math
 s\dot\phi+
 \left[\dot s+(2h+k)s-C/l^2\right]\phi
 =2D/l^4 .
```
Indeed the Ricci difference is $`\dot s+(2h+k)s`$. The difference of the mixed spatial Hessians of $`\phi`$ is $`-s\dot\phi`$. Only the gauge stress on the right survives after moving the kinetic term to the left.

**No extra scalar calibration is required.** Put $`y=l^2 d s\phi`$ and $c(t)=Ct/(l^2s)$. Then
```math
 \dot y=\frac{c(t)}{t}y+\frac{2D d}{l^2},\qquad
 c(0)=\frac{C}{K}<1.
```
The strict gap uses the active gauge term $D>0$. Work on a sufficiently short positive interval with $`0\lt c(t)\le c_*<1`$. Solving from a small positive time $v$ and taking $`v\to0`$, the initial term vanishes since $y(v)=O(v)$ and the growth factor is bounded by $`(t/v)^{c_*}`$. Hence
```math
 \boxed{\displaystyle
 \phi(t)=\frac{2D}{l(t)^2d(t)(s(t)/t)}
 \int_0^1\frac{d(tu)}{l(tu)^2}
 \exp\!\left(\int_u^1 c(tv)\frac{dv}{v}\right)du .}
```
This reconstructs $`\phi`$ from scale factors and rates without differentiating them. It is Lipschitz in the uniform norm on $l,d,s/t$ when these three inputs lie between fixed positive bounds and $`c\le c_*<1`$. Indeed differences of the exponential are at most $`u^{-c_*}|\log u|`$ times the uniform difference in $c$, and both $`u^{-c_*}`$ and $`u^{-c_*}|\log u|`$ are integrable. The bound asks for control of the rate difference divided by $t$, a stronger demand than fixed absolute precision at launch.

Measure also $R$, so that $Z=R-2C/l^2$ is known. Equivalently $R$ can be computed with one more derivative of the rates. Then the pairs $`(Z(t),\phi(t))`$ give $f'$ on the whole traversed interval. Integrating from $`4\Lambda`$ fixes $f$ there. For $`a\ne0`$ in section 5 the interval is nontrivial since $`\dot Z(0)=J_0 a`$. The estimate above concerns $`\phi`$, with no uniform guarantee for differentiating noisy measurements or extrapolating the law.

### A common past for two smooth laws

Take $a>0$. Start with the quadratic potential and select a sufficiently small $`\xi_*>0`$ reached on this interval. Add to the potential a function zero for $`\xi\le\xi_*`$ and equal to
```math
 \epsilon\exp\big(-1/(\xi-\xi_*)^2\big)
```
for $`\xi>\xi_*`$, with $`\epsilon>0`$ small. This is smooth. Both theories obey the same elimination condition throughout a common neighborhood of the crossing by continuity and smallness in two derivatives. They give identical solutions on a common interval before the crossing, with all derivatives agreeing at it. Their clock metrics cannot remain equal on any interval immediately after it. Otherwise the preceding reconstruction would give the same $`f,\phi`$ on the traversed interval. Since $`W(\phi)=\phi Z-f(Z)`$, that would force the potentials to agree just above $`\xi_*`$. Throughout, both detectors still have the very same fields.

## 7. Even analytic laws can hide beyond any finite derivative order

For analytic potentials, their values on an open interval fix them by continuation on their common connected domain. A finite set of initial derivatives has a different limitation. Take any integer $`N\ge3`$. Compare the quadratic potential with the same potential plus $`\nu\xi^N`$, $`\nu\ne0`$. Both locally eliminated actions are analytic near $E=0$. Use the same nonzero $a$ and all the same initial data in section 5.

Let $`\delta`$ denote the second solution minus the first. Then in proper time,
```math
 \delta R(t)=N\nu a^{N-1}t^{N-1}+O(t^N),\qquad
 \delta l(t)=\delta d(t)+O(t^{N+2})
  =\frac{\nu a^{N-1}}{6(N+1)}t^{N+1}+O(t^{N+2}).
```
In particular the two physical metrics agree through order $N$ on the entire initial slice, and the scalar curvatures agree through order $N-2$.

Indeed $`\xi=au+O(u^2)`$, so the earliest changed forcing in the first-order system is $`-N\nu a^{N-1}u^{N-1}/3`$ in $p'$. Integration, or recursion of Taylor coefficients, gives
```math
 \delta p=-\nu a^{N-1}u^N/3+O(u^{N+1}),\qquad
 \delta\xi=-\nu a^{N-1}u^{N+1}/(3(N+1))+O(u^{N+2}).
```
The two tilde rates first change at order at least $N+1$ since their explicit potential forcing starts at $N$. Therefore $`\delta r,\delta b,\delta t`$ are $O(u^{N+2})$. Inverting the two proper-time functions costs no order as they start with unit slope. The physical scale factors pick up the leading term from $`-\delta\xi/2`$. Finally $`R=\phi(2V+V')+2C/l^2`$ gives the scalar claim from the explicit change in $V'$. This is a comparison between two laws that agree in their small-signal mass as well as on every original Einstein history.

None of these results singles out Einstein gravity from the ABC moves. The classification uses the original field equations as its test set and restricts which derivatives the competing law may use.

Run **python3 -I -B metric/check_dynamics_test.py** for [rational checks](check_dynamics_test.py) and [output](dynamics_test_results.txt). The calculations check the local algebra and sample evolutions. The action classification uses the analytic argument above.

## 8. What if we insist on exactly the same solutions?

**For real analytic actions in section 1, equality of the local analytic solution sets forces $`P\,dV_g=cL_0\,dV_g+q^*\omega`$ with $`c\ne0`$.** There can be no squared remainder. This is stronger evidence than observing arbitrarily many original solutions. It requires ruling out every additional solution, including extra initial data the original theory never allowed.

First $c=0$ cannot work. Every history with $E=0$ would then solve the competing equations. For example, take constant settings and the product of two surfaces of unequal constant curvatures summing to $`2\Lambda`$, one Lorentzian and one Riemannian. It has $`R=4\Lambda`$ but is not Einstein. Such local analytic surfaces of curvature $k$ are given by $`\varepsilon\,du^2+f(u)^2dv^2`$ with $`f''=-\varepsilon kf`$, $f(0)=1$, $`\varepsilon=\pm1`$.

Normalize $c=1$ and remove the closed term, which is analytic by the construction in section 3. Write $w=(g,q,X)$, $`L_m=L_0-R`$ and
```math
 P=R+L_m(w)+G(E,w).
```
Suppose $G$ is not identically zero. By analyticity there is a first power $`p\ge2`$ whose Taylor coefficient in $E$ at zero does not vanish identically as a function of $w$. Otherwise $G$ would vanish on every entire real $E$ line. Choose an event value $`w_0`$ where that coefficient is nonzero. Nearby we have $G=E^p A(E,w)$ with analytic $A$, $`A(0,w_0)\ne0`$.

Choose a small nonzero $E$ at $`w_0`$. There $`\phi=P_R=1+G_E>0`$ and $`G_{EE}\ne0`$. In a neighborhood of this new point solve for $E$ in terms of $`\phi,w`$ and use
```math
 P_{\rm aux}=\phi R+B(\phi,w),\qquad
 B=L_m+(1-\phi)R_E+G+(1-\phi)E .
```
Here $`R_E=4\Lambda+\kappa\sigma T`$ as before. The auxiliary equation $`R+B_\phi=0`$ restores precisely $`R=R_E+E`$. The transformed scalar and detector now need not decouple.

The crucial check is the detector velocity matrix **at fixed $`\phi`$**. Its full gradient Hessian in $B$ is
```math
 B_{XX}=(L_m)_{XX}+(1-\phi)(R_E)_{XX}
          +G_{XX}-G_{XE}G_{EX}/G_{EE},
```
where the partial derivatives of $G$ hold its other arguments fixed. This follows by differentiating $`G_E=\phi-1`$. The last two terms are both $`O(|E|^p)`$, since $`G_{XE}=O(|E|^{p-1})`$ and $`G_{EE}/E^{p-2}`$ has a nonzero limit. Thus the entire velocity matrix tends to that of the original detector even for $p=2$.

In the variables of section 4 the density becomes
```math
 \big(\widetilde R-\tfrac32|d\xi|^2_{\widetilde g}
 + e^{-2\xi} B(e^\xi,e^{-\xi}\widetilde g,q,X)\big)dV_{\widetilde g}.
```
The time matrix for the scalar $`\xi`$ is positive, without derivative mixing with the settings. The detector time matrix is invertible for sufficiently small chosen $E$ by the preceding limit and the positive matrix of section 2. Using a tilde-orthonormal frame does not affect this limit as $`\phi\to1`$.

Now repeat section 2 for the transformed metric, treating $`\xi`$ as one more analytic matter field. Its value and the detector gradient at the event may be chosen as above, using oriented coordinates making $`\widetilde g`$ Minkowski there. The stress is algebraic in the fields and their first derivatives, so the constraint argument is unchanged. The velocity matrix is invertible on a neighborhood. Analytic local evolution supplies a genuine solution, staying in the chosen inversion patch by shrinking the neighborhood. Transforming back gives a competitor solution with the chosen **nonzero** $E$ at the event. It cannot be an original solution. This proves necessity, and the converse follows immediately from variation.

### A second-order restriction for smooth actions

There is another route to uniqueness requiring no analyticity of the competitor. Require that its metric equation itself involve no fourth derivatives of the metric **on arbitrary field histories**, before any substitutions. This already forces $`P_{RR}=0`$ everywhere. At an event take oriented orthonormal coordinates and conformally rescale $g$ by $`\exp(2z)`$ with $`z=\lambda(x^1)^4/24`$ centered at the event and $x^1$ spacelike. The metric through third order stays fixed. By the conformal formula of section 4 the only change in the scalar curvature Hessian is $`\delta R_{,11}=-6\lambda`$. The $22$ metric equation of section 3 changes by $`-6\lambda P_{RR}`$. All $R$ values can be arranged independently of $g,q,X$ via a quadratic conformal change at the event. Hence $P$ is affine in $R$ and the $E^2 A$ remainder vanishes by section 1. Exclude $c=0$ if a nontrivial metric law is required. This restriction concerns the actual differential expression. An auxiliary formulation with extra fields is a different requirement.

The [checker](check_dynamics_test.py) also tests the Legendre Hessian cancellation at several vanishing orders.

## 9. Smooth equality on the domain of the observer test

There is a smooth version of the converse **without** imposing second-order equations on the competing metric. Now compare all local smooth solutions in both directions, with a smooth competitor as in section 1. At any $g,q,X$ where some orthonormal frame obeys the [strict observer test](characteristics.md#2-a-sufficient-condition-for-causal-evolution)
```math
 \gamma\|w\mapsto B_q(w,X_0)\|_{\rm op}^2<\sigma,
```
the squared remainder must vanish at **every** real $R$. Here $`B_q`$ is the internal curvature. Arbitrary spatial gradients with $`X_0=0`$ qualify. The proof does not settle regions of large time derivatives where the original setting equation may lose hyperbolicity.

Section 1 still applies since all original analytic solutions are included. Normalize and use $G(E,w)$ as in section 8. We need two replacements for analyticity. One is a way to expose an extra mode even when all Taylor coefficients of $G$ vanish at $E=0$. The other is smooth local evolution.

### Finding a usable inversion point

Work at Minkowski metric value in the given frame, treating $w$ here as the remaining coordinates $q,X$. Assume $G$ is nonzero somewhere in this open test domain. Take a closed ball inside the domain, in target and gradient coordinates, containing a point where $`G_E\ne0`$ for some $E$. This is possible since $G(0,w)=0$. It suffices to treat $E>0$, reversing the direction of the search for $`E<0`$.

Choose a smooth radial nonincreasing cutoff $`\chi`$ on that ball, positive in the interior, zero at the boundary and constant on a smaller central ball. Put
```math
 M(E)=\max_w\chi(w)|G_E(E,w)|.
```
Choose the ball so $M>0$ somewhere. Define the first onset by
```math
 E_0=\inf\{E>0:M(E)>0\}.
```
Then $`G(E_0,\cdot)=0`$ on the ball by integration from zero, and $`G_E(E_0,\cdot)=0`$. In particular $`G_{XX}`$ tends uniformly to zero there as $`E\to E_0`$.

There are differentiability points $`E_j\to E_0`$ with $M>0$ and $`|M'|/M\to\infty`$. Indeed $M$ is locally Lipschitz by compactness. An almost-everywhere bound on $`|M'|/M`$ where $M>0$ near $`E_0`$ would also give $`|M'|\le C M`$ at differentiable zeros, contradicting Gronwall's inequality from $`E_0`$. At any maximizer $`w_j`$ for such an $`E_j`$, the nonzero active smooth function touches $M$ from below, so
```math
 |M'|=\chi|G_{EE}|,\qquad M=\chi|G_E|.
```

At these maximizers $`|\nabla_w G_E|^2\le C|G_E|`$ with one uniform constant. In the central ball the gradient vanishes. Outside it the gradient is radial since $`\chi |G_E|`$ is stationary. Moving inward along that radius increases or preserves $`\chi`$, so $`|G_E|`$ at the new point is no larger than at the old one. Move by $`\delta=\sqrt{|G_E(E_j,w_j)|}`$, small enough since $`G_E`$ tends uniformly to zero. Taylor's estimate bounds the radial derivative by $`2|G_E|/\delta+C\delta`$ using the common bound on the second spatial derivatives in $w$. This proves the estimate.

Consequently $`|G_{XE}|^2/|G_{EE}|\le C M/|M'|\to0`$. We have $`G_{EE}\ne0`$, $`\phi=1+G_E\to1`$, and the Legendre Hessian of section 8 converges to the original gradient Hessian in the sense that its difference from $`(L_m)_{XX}`$ at those points tends to zero. This argument works even at a boundary where the correction is infinitely flat.

### Smooth constraints and evolution

Choose one such inversion point sufficiently far along the sequence and use the transformed system of section 8. The scalar has the ordinary wave equation at principal order. Its derivative does not enter the transformed detector Lagrangian. For the detector the positive time and spatial blocks in [the symmetric hyperbolic reduction](characteristics.md#2-a-sufficient-condition-for-causal-evolution) stay positive. Indeed the original strict margin is uniform on the compact ball. Add the small change in the spatial gradient Hessian of the negative matter Lagrangian to the original symmetric spatial block, the velocity change with the opposite sign to the time block, and symmetrize the mixed coefficients in the setting indices. This realizes the perturbed principal symbol and preserves positivity by openness. The conformal change to a tilde-orthonormal frame tends to the identity here. Only hyperbolicity near the selected point is needed. There is no uniform lower bound claimed on the duration of evolution or any claim about the new speeds relative to light.

For completeness the Einstein constraints themselves can be solved smoothly with arbitrary prescribed smooth setting data and scalar data near this point. In the flat initial spatial metric of section 2 write the Hamiltonian right side divided by two as $U$ and the momentum right sides as $`j_i`$. These functions are prescribed since the transformed matter uses no metric derivatives. Set
```math
 K_{22}=K_{33}=S/2,\qquad K_{23}=0,\qquad
 v=(K_{12},K_{13}),\qquad
 K_{11}=(U+|v|^2)/S-S/4 .
```
The momentum equations, with transverse gradient and divergence in coordinates 2 and 3, become
```math
 \partial_1 S=\mathrm{div}v-j_1,\qquad
 \partial_1 v=\nabla\big[(U+|v|^2)/S+S/4\big]+(j_2,j_3).
```
Start at $x^1=0$ with $S$ large positive and $v=0$. Write $`a=1/4-(U+|v|^2)/S^2>0`$ nearby, $b=2v/S$. The transverse symbol and a positive symmetrizer are
```math
 \begin{pmatrix}0&n^\top\\an&n b^\top\end{pmatrix},\qquad
 \begin{pmatrix}a&b^\top\\b&I+bb^\top/a\end{pmatrix}.
```
Their product with the symmetrizer on the left is symmetric for every $n$. Positivity follows by completing a square. Thus smooth constraint data exist locally by [symmetric hyperbolic existence](https://doi.org/10.1007/BF00280740).

For spacetime evolution use harmonic coordinates. The reduced Ricci operator subtracts $`\nabla_{(\mu}H_{\nu)}`$ with $`H^\lambda=g^{\mu\nu}\Gamma^\lambda_{\mu\nu}`$ in the transformed metric. Its principal part is $`-g^{\alpha\beta}\partial_{\alpha\beta}g_{\mu\nu}/2`$. Initial lapse one and shift zero allow the four initial time derivatives of the lapse and shift to enforce $H=0$, since their coefficients there are invertible. The reduced metric waves, scalar wave and detector system are coupled only by lower derivatives in their second-order equations. The standard wave reduction and the detector reduction give a joint symmetric hyperbolic system with the same time direction, so the same local existence theorem applies. The unsolved Einstein residual is now $`\nabla_{(\mu}H_{\nu)}-g_{\mu\nu}\nabla_\lambda H^\lambda/2`$. Its normal components vanish initially by the constraints, giving zero normal derivatives of $H$ as the spatial derivatives vanish already. Taking the divergence gives the homogeneous wave equation for $H$ with Ricci lower-order term by stress conservation. Hence $H=0$ throughout the local solution.

Restrict the neighborhood to the chosen inversion patch and undo the change of variables. This gives an extra smooth solution with $`E\ne0`$ at the event, contradicting equality. This proves the asserted smooth converse on the observer domain.

## 10. A smooth converse for all Hopf gradients with three scalar inputs

Use the unit Hopf sphere as the target. Suppose the competing law is any smooth function of $R,T,I$ alone. Then equality of the local smooth solution sets implies $`P=cL_0`$ for every realizable argument, **even outside the observer domain**. In this case a closed-form term in section 1 must vanish because changing the sign of a single column in orthonormal coordinates preserves $T,I$ but reverses any four-form value. We show why a homogeneous solution suffices to test every remaining possibility.

### The entire range in two variables

Use the [bivector identity](winding.md#2-which-part-of-the-curvature-does-gravity-see). Write $`M=Xg^{-1}X^\top`$ in orthonormal target coordinates. This symmetric matrix has at most three positive eigenvalues and at most one negative one. Write them as $`u_1,u_2,u_3,-b`$ padding by zeros, with all listed parameters nonnegative. Then $`T=\mathrm{tr}M`$ and
```math
 I=T^2-\mathrm{tr}(M^2)
 \le T^2-b^2-(T+b)^2/3
 \le 2\max(T,0)^2/3 .
```
The last bound uses $`b\ge\max(0,-T)`$. Every strict inequality below this upper envelope is realized with $`u_i=u>0`$, $b=3u-T>0$. Indeed $I=6u(T-2u)$ decreases from the envelope to minus infinity as $u$ increases from $`\max(T/3,0)`$ to infinity. This parameterization is smooth in the interior.

Suppose a nonzero squared correction remains. It must be nonzero somewhere in the interior by continuity. Apply the maximization argument of section 9 with $w=(T,I)$ on an interior ball. It gives inversion points with $`G_{EE}\ne0`$, $`\phi\to1`$ and $`G_{ww}-G_{wE}G_{Ew}/G_{EE}\to0`$. Also $`G_w\to0`$ since $G$ vanishes on the ball at the first onset. Consequently the full Legendre Hessian in $X$ still approaches the original Hessian on our bounded representatives by the chain rule. This ensures invertibility of the time matrix of the transformed system. We will need no spatial hyperbolicity condition.

### Homogeneous tests with freely adjustable expansion

Use the [round setting](crossing.md#1-a-round-evolving-solution) and permit three different spatial scale factors. Identify the unit three-sphere with unit quaternions. Let $`\alpha_i`$ be the left-invariant one-forms dual to the translates of the three unit imaginary basis quaternions. In the transformed variables take
```math
 \widetilde g=-dt^2+\sum_{i=1}^3 a_i(t)^2\alpha_i^2,\qquad
 q(t,x)=(\cos\chi(t),\sin\chi(t)\,x),\qquad
 \xi=\xi(t),\qquad x\in S^3 .
```
The equation for $q$ has only one independent component. Indeed left translations act equally on space and the last four target coordinates. Conjugation by each basis imaginary unit fixes the identity and flips two of the spatial axes, preserving the ansatz when also applied in the target. These are symmetries since the reduced setting terms use just $T,I$ from the target metric. At the identity the only tangent direction to the target fixed by all those flips is the $`\chi`$ direction. Likewise the transformed metric equations have no mixed time-space or off-diagonal spatial components. Left translation carries these assertions to every point.

At the chosen inversion point set initially
```math
 \xi=\log\phi,\quad \dot\xi=0,\quad
 \chi=\pi/2,\quad \dot\chi=\sqrt{b/\phi},\qquad
 a_i=\sqrt{\phi/u}.
```
These give the required eigenvalues in $`g=\widetilde g/\phi`$. The initial spatial metric in the tilde variables is round of radius $`a_1`$. The Hamiltonian constraint has left side
```math
 3/a_1^2+H_1H_2+H_2H_3+H_3H_1,\qquad H_i=\dot a_i/a_i .
```
Its right side is fixed by the fields independently of the $`H_i`$. It can take either sign without obstructing the test, since $`H_1=H_2=1`$ leaves a nonzero coefficient of $`H_3`$. This is why unequal expansion is allowed.

Spatial trace-reversed Ricci in each diagonal mixed component contains $`\dot H_i`$ with coefficient one, with all other terms depending only on the rates and the spatial geometry, by the Gaussian-time formula of section 2. The setting velocity coefficient for $`\chi`$ is positive by the original time matrix and the small Hessian change above. There is no velocity mixing with $`\xi`$. Thus the spatial equations and the two matter equations form smooth ordinary differential equations solved for the highest time derivatives. Local existence follows. As in section 2 the divergence identity propagates the one remaining constraint, now by ordinary differential equation uniqueness. Undoing the transformation gives a genuine competitor solution with nonzero $E$. This contradiction proves the claim.

This argument exploits the special Hopf identity for $I$ and the restriction to the three scalar inputs. It does not prove the same unrestricted smooth converse for more general actions depending on arbitrary internal tensors.
