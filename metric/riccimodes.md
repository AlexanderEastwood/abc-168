# Can a quadratic change hide even from every linear disturbance?

**Yes, if the action can see the whole Ricci tensor.** This is a difference from the [Ricci scalar test](branch.md). In the model of 36 settings there is a real analytic, symmetry-compatible action that has all four properties below.

* It differs from the original action already at **second** order in the Einstein equation residual, including at some backgrounds reached by original solutions.
* On **every** original smooth solution it gives exactly the original linearized solutions. The same holds for formal solutions to every order in disturbance amplitude.
* In a sufficiently small smooth neighborhood of each original solution, it gives exactly the same actual solutions. We specify the strong norm and local sense below.
* It also admits additional exact solutions, including a moving detector on a static spacetime with a different effective cosmological constant.

The construction is deliberately engineered. It uses high degree and very strong smoothness control. It supplies a counterexample to a selection rule based on small disturbances. It still uses the assumed gravitational theory to design the action. It does not obey the [off-shell restriction on fourth derivatives](riccilaw.md#4-forbidding-fourth-derivatives-only), and we make no general well-posedness claim about the additional solutions.

The [fully rotation-invariant Hopf model](blocks.md) has the opposite property. Every genuine analytic quadratic change in this Ricci class affects the linearized solutions somewhere.

## 1. The equation for an additional linear disturbance

Use the [Ricci tensor classification](riccilaw.md), normalized to $c=1$, dropping closed terms. All statements are local. The metric signature is $(-+++)$ and $w=(g,q,X)$ with $q$ the setting and $X=dq$. Suppress the common factor $`1/(2\kappa)`$ in the action. Write $`S_0`$ for the original action with scalar integrand $`L_0`$, and $`\mathcal E_{ij}=G_{ij}+\Lambda g_{ij}-\kappa S_{ij}`$ for its Einstein equation residual, where $`S_{ij}`$ is the matter stress. In particular its metric variation on arbitrary histories is
```math
 S_0'[(h,0)]=-\int \mathcal E^{ij}h_{ij}\,dV_g .
```
Indices on $`h=\delta g`$ here are **down**. The variation is compactly supported. Use local cutoffs whenever needed.

For any correction quadratic or higher in $`\mathcal E`$, let $B$ be its Hessian in $`\mathcal E`$ at zero residual, evaluated on an original solution. View $B$ as a self-adjoint map on covariant symmetric tensors by metric contraction. For a disturbance $`v=(\delta g,\delta q)`$, write $`e=\mathcal E'[v]`$. Then
```math
 v\text{ solves the competing linearized equations}
 \quad\Longleftrightarrow\quad
 v-(B e,0)\text{ solves the original linearized equations}.
```
Indeed the Hessian of the correction on $v$ and a test variation $u$ is $`\int (B e)^{ij}\mathcal E'[u]_{ij}\,dV_g`$. This is $`-S_0''[(B e,0),u]`$ since the residual vanishes on the background. This calculation includes the detector equation. Thus, modulo the original linearized solutions, the additional disturbances are precisely $(B e,0)$ with
```math
 e=\mathcal E'[(B e,0)].
```
Any nonzero such residual distinguishes the perturbation from a mere coordinate change because the background residual vanishes identically.

In particular suppose the quadratic term is a single square $a(w)F^2$ with $`F=z^{ij}\mathcal E_{ij}`$ and $`z_{ij}`$ a symmetric tensor depending on $w$. Then the extra metric perturbation is $`\psi z`$ where
```math
 \psi=2a\,\mathcal L\psi,\qquad
 \mathcal L\psi=z^{ij}\mathcal E'[(\psi z,0)]_{ij}.
```
On analytic backgrounds with analytic coefficients there is an immediate test. Where $`a\ne0`$ and the matrix $z$ has rank at least two, there are additional nonzero local analytic disturbances. Where $z$ has rank at most one throughout an open set, the equation for $`\psi`$ is algebraic. Here rank refers to the four-by-four tensor $z$, independent of the rank of the map $B$.

To see the distinction put $Z=g^{-1}z$ and $`t=\mathrm{tr} Z`$. Contracting the [Einstein symbol](riccilaw.md#1-remove-the-part-invisible-on-original-solutions) twice with $z$ gives the second derivative symbol of $`2\mathcal L`$ at covector $k$,
```math
 2g\big(k^\sharp,(Z^2-tZ)k^\sharp\big)
       +(t^2-\mathrm{tr} Z^2)g^{-1}(k,k).
```
If this vanishes for all $k$, take the trace to get $`t^2=\mathrm{tr}Z^2`$, hence $Z^2=t Z$. For $`t\ne0`$, $Z/t$ is a projection of trace one. For $t=0$, the image of $Z$ is totally null by self-adjointness, so has dimension at most one in Lorentzian signature. Conversely rank at most one gives the vanishing symbol directly.

When the symbol is nonzero, choose the normal to a local analytic surface to give a nonzero value. The scalar equation for $`\psi`$ admits nonzero local analytic solutions by [Cauchy–Kowalevski](https://doi.org/10.1515/crll.1875.80.1), without any inference about propagation speeds. When the rank never exceeds one $`\mathcal L`$ has order at most one and is formally self-adjoint by the action identity. A scalar first derivative changes sign in its formal adjoint, so the operator has order zero. Thus any extra smooth solution needs $`2a\,\mathcal L(1)=1`$ on an open set.

## 2. An exact scalar equation even away from the original solutions

Use a tensor with the special form
```math
 z_{ij}=v_i v_j,\qquad v=d(\Phi_1(q)).
```
Here $v$ now denotes the specified one-form. $`\Phi_1`$ is a scalar function on the target. It has no metric dependence. The contraction of an Einstein tensor with two scalar derivatives also occurs in [Sushkov's derivative coupling](https://arxiv.org/abs/0910.0980). Here we use a nonlinear function of a contraction of the **residual**, including detector stress.

On any smooth history, keep $q$ fixed and vary $g$ along $`\psi z`$. There is a local scalar $L$ such that
```math
 F'[(\psi z,0)]=L\psi,\qquad L=F'[(z,0)] .
```
Indeed mixed variations of $`S_0`$ along $f z$ and $`\psi z`$ commute since the two directions are metric independent. As $`S_0'[(f z,0)]=-\int f F\,dV_g`$, the operator $`\psi\mapsto F'[(\psi z,0)]`$ is formally self-adjoint. The volume variation only adds a multiplication term. The principal symbol just computed vanishes even off shell, because metric raising, cosmological and stress terms give only algebraic variations. Thus the same first derivative argument proves the identity. The function $L$ uses at most two derivatives of $g$ and three of $q$.

For an action $`P=L_0+H(w,F)`$ with $H=a(w)F^2+O(F^3)$, stationarity in these directions therefore requires
```math
 0=-F+H_F L+H_g[z]+\tfrac12(\mathrm{tr} Z)H
   = F\,R,\qquad R=-1+2a L+F U,
```
where $`H_g`$ holds $F,q,X$ fixed, and $U$ is smooth in the fields through the same derivative orders. This equation uses only a subset of the metric variations. If a solution has $F=0$ identically, every first variation of the added action vanishes there, so it is an original solution.

## 3. Preventing resonance on every original solution

Use the [36-setting system](../geometry/README.md#1-what-we-add). Let $h$ be the positive Hermitian form of determinant one and $`h_2,h_3`$ its diagonal blocks of sizes two and three in the reference split. Use four real analytic functions
```math
 \Phi=\left(\log\det h_2,\ \mathrm{tr}h_2,\
             \mathrm{tr}h_3,\ \mathrm{tr}(h_3^2)\right).
```
They preserve the constant $`U(2)\times U(3)`$ covariance, adapted-frame invariance and simultaneous branch symmetry of that model. We assume no invariance under arbitrary changes of the reference split. These functions have independent gradients on an open set. On positive diagonal matrices with distinct entries, at fixed determinant of the first block one can vary its trace if its entries differ. At fixed determinant of the second, the two remaining traces are independent by the three-by-three Vandermonde determinant. The product constraint leaves the first determinant free.

Set
```math
 D=\det\big(g^{-1}(d\Phi_i,d\Phi_j)\big)_{i,j=1}^4,\qquad
 a=D^2 p(\Phi),
```
where $p$ is a polynomial in four variables of degree at most $n=340$. For almost every such polynomial in the finite-dimensional coefficient space, on **no original solution at any point** does $`R_0=-1+2aL`$ have all derivatives through order $n$ zero. The choice of polynomial works simultaneously for every smooth original solution.

Here is the dimension argument, including the high derivative count. If all those derivatives vanish, then $`D L\ne0`$ at the event. Thus the $`\Phi_i`$ are local spacetime coordinates. In them all the Taylor data of $p$ at the event through order $n$ must be those of
```math
 (2D^2 L)^{-1}.
```
The point and these coefficients determine the entire polynomial. They are smooth functions of derivatives through order $n+3$ of $g,q$, using the inverse function rule.

Choose Gaussian coordinates near the event with a spacelike initial slice. The [spatial trace-reversed Einstein equations and setting equations](dynamics_test.md#2-why-the-required-initial-data-exist) solve for all second time derivatives of the six independent spatial metric entries and the 36 detector coordinates. The time matrix is invertible. Repeated differentiation determines every derivative through order $n+3$ from data with at most one time derivative. This statement uses the equations on a solution and does not require analytic continuation or well-posedness. Ignoring all constraints gives at most
```math
 d=42\left[\binom{n+6}{3}+\binom{n+5}{3}\right]=572393640
```
real inputs, compared with
```math
 M=\binom{n+4}{4}=573352626
```
polynomial coefficients. No coordinate-change functions are needed. The polynomial is read in the intrinsic $`\Phi`$ coordinates. We may center the Gaussian coordinates at the event, and a countable target atlas suffices. On each of the open data charts with the necessary inverses, the smooth map from the $d$ inputs to these $M$ outputs has image of measure zero. Indeed cover by countably many compact cubes with bounded derivative and subdivide each at scale $`\delta`$. The image is covered by $`O(\delta^{-d})`$ balls of radius $`O(\delta)`$, with total $M$-volume tending to zero. Taking the union proves the claim.

Choose such a polynomial. It is nonzero, so the correction is genuinely quadratic on some original solutions. In fact the independence of the four target functions and the freedom to prescribe $q,X$ in the [initial-data proof](dynamics_test.md#2-why-the-required-initial-data-exist) let us realize $`D\ne0`$ and $`p(\Phi)\ne0`$ together. The linear functional $`z^{ij}\mathcal E_{ij}`$ on residual tensors is then nonzero. The action also has genuine fourth metric derivatives off shell. At zero residual the Hessian in $G$ is nonzero there, so [the fourth derivative test](riccilaw.md#4-forbidding-fourth-derivatives-only) applies.

## 4. Why linear, formal and nearby exact tests all miss this correction

On an original history $`R=R_0`$. The set where $`R_0\ne0`$ is dense by section 3. Linearizing $F R=0$ thus forces $`\delta F=0`$ everywhere by continuity. Then the quadratic correction contributes nothing to the linearized equations. The same argument works for all orders of a formal solution around this background. The first nonzero coefficient of $F$ would have zero product with $`R_0`$, impossible. Every coefficient of $F$ therefore vanishes identically. This kills all extra variations, including terms differentiated in spacetime. The converse is immediate on original solutions. This is an expansion in **disturbance amplitude at a fixed law**. Perturbative field redefinitions in a coupling parameter, as in [Criado and Pérez-Victoria, section 3](https://arxiv.org/pdf/1811.09413#page=12), address a separate test.

On a compact coordinate ball in an original solution, the sum of squares of the derivatives of $`R_0`$ through order $n$, including its value, has a strictly positive minimum. By continuity the corresponding sum for $R$ remains positive for all histories sufficiently close on that ball through order $n+3=343$ in $g,q$. For any such solution of the new law, $`F\ne0`$ on any open subset would force $R$ and all its derivatives to vanish there. Thus $F=0$ throughout the interior, and the original equations hold. This is a strong smooth norm statement. It gives no lower bound on how close is sufficient and no guarantee for measurements of low derivatives alone.

## 5. Making the two exact laws distinguishable

The linear and neighborhood arguments allow any cubic and higher dependence on $F$ in $H$. Here is one choice that gives an additional exact solution with a different cosmological constant.

Take a constant $`\lambda>0`$ and the setting represented by the adapted matrix
```math
 b(t)=\exp(\lambda t\,\mathrm{diag}(3,3,-2,-2,-2)).
```
Then $`h=(b^{-1})^\dagger b^{-1}`$, $`\Phi_1=-12\lambda t`$ and $`Q=30\lambda^2dt^2`$ in the [target metric](../geometry/README.md). The map has only one active derivative, so the gauge curvature vanishes. Its trajectory is a target geodesic. Indeed a variation with adapted tangent $`W=b^{-1}\delta b`$ changes $`b^{-1}\dot b=J`$ by $`\dot W+[J,W]`$. Its real trace pairing with the constant Hermitian $J$ integrates to zero for compact support, by cyclicity and integration by parts. This also checks the kinetic equation for spatially varying test variations on the static product below. The gauge energy has zero first variation at zero curvature.

Choose $`\lambda`$ so that $`\Lambda_1=30\kappa\sigma\lambda^2\ne\Lambda`$. Use
```math
 g=-dt^2+\frac{2}{\Lambda_1}\,d\Omega_3^2 ,
```
with the unit round three-sphere. Its spatial Ricci tensor is $`\Lambda_1`$ times the spatial metric and its time entries vanish. Thus it solves the original equations with $`\Lambda_1`$ in place of $`\Lambda`$. In the original theory's notation
```math
 \mathcal E=(\Lambda-\Lambda_1)g,\qquad
 F=F_*=-144\lambda^2(\Lambda-\Lambda_1)\ne0 .
```

Use the real analytic action
```math
 P=L_0+(1-\chi(F/F_*))\,a F^2-2(\Lambda_1-\Lambda)\chi(F/F_*),
 \qquad \chi(s)=10s^3-15s^4+6s^5 .
```
At zero residual it has exactly the required quadratic part. At $`F=F_*`$ it has the same value and first variation as the shifted theory since $`\chi(1)=1,\ \chi'(1)=0`$. This proves existence of an additional solution. In fact $`\chi''(1)=0`$ too, so at this particular solution the linearized equations are those of the shifted theory. The setting and clock geometry here are prescribed mathematical data. The extra solution deliberately uses a zero-curvature internal connection. The agreement on the original branch includes active gauge fields.

## 6. An explicit polynomial if desired

For the [36-setting metric](../geometry/README.md) with its original connection or [the relative phase option](../geometry/local.md), the dimension argument can be converted into a specific mathematical example. This is an exact specification with impractically many coefficients.

Use $M$ coefficients in any fixed order of the monomials, taking
```math
 c_j=1+\sum_{\ell\ge1}2^{-B_\ell^j},\quad
 B_1=2,\quad B_{\ell+1}=B_\ell^{M+1},\qquad 1\le j\le M .
```
These numbers are algebraically independent over the rationals by the [binary-tail argument](curvemenu.md#1-the-menu). To see its application, suppose all derivatives of $`R_0`$ through order $n$ vanish somewhere. Every coefficient $`c_j`$ would be algebraic over a field generated by at most $d+105$ real numbers over the rationals, as follows.

* Include the $d$ initial data numbers. At the chosen target point take an adapted $`SL(5,\mathbb C)`$ representative $`b_0`$ and use a local section $`b_0\exp W`$ with $W$ a horizontal tangent matrix there in left-translated coordinates. The horizontal matrices are the traceless Hermitian and off-block anti-Hermitian matrices in [the adapted-frame decomposition](../geometry/README.md#1-what-we-add). Their real basis can be taken with rational real and imaginary parts. The derivative of the section projects isomorphically at zero, so these are local coordinates. Count the 50 real and imaginary entries of $`b_0`$ in addition to the initial data.
* Include the three couplings, $`\Lambda`$ and the optional phase coefficient. Taylor coefficients of the section at zero require only rational arithmetic with the entries of $`b_0`$. The setting metric, curvature of the internal connection and derivatives of these quantities there are algebraic over the generated field. They use matrix algebra, horizontal projection, and in the phase option the square root of a positive determinant and the **derivative** of its logarithm. All positive-order derivatives of $`\Phi`$ are algebraic by the same argument. Include $`\log\det h_2`$ separately to account for its value.
* The initial derivative recursion, coordinate inversion and Taylor reconstruction of the polynomial require just finite differentiation, arithmetic and solving invertible linear systems. In particular the occurrence of $L$ uses no data of $p$ itself. This accounts for fewer than 105 additional real inputs in total.

Since $`d+105\lt M`$, algebraic independence gives a contradiction. For an elementary dimension argument over a generated field see [the monomial count](curvemenu.md#2-why-algebraic-information-counts). This specification is unnecessary for the almost-everywhere result.

Run **python3 -I -B metric/check_riccimodes.py** for [exact checks](check_riccimodes.py) and [recorded results](riccimodes_results.txt). The checks cover the symbol, an off-shell variation, the parameter count, the two action branches and finite illustrations of the coefficient construction. The universal statements use the proofs above.
