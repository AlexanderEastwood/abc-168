# What if the law sees the whole Ricci tensor?

The [first action test](dynamics_test.md) restricted competing laws to a single curvature scalar. **We can give them the entire Ricci tensor and obtain an analogous classification.** In particular we can rule out an extra coupling of the Einstein tensor to the setting gradients. That coupling would evade a test based just on the differential order of the equations.

Keep the hypotheses and notation of [the original test](dynamics_test.md#1-precise-classification), except that now $P$ may depend smoothly and naturally on $`G=\mathrm{Ric}-Rg/2`$ in place of $R$. In four dimensions specifying $G$ is equivalent to specifying Ricci. Dependence on other components of the Riemann tensor or on derivatives of curvature is outside the test. Write $w=(g,q,X)$, $X=dq$. The original Einstein equation has the form
```math
 \mathcal E=G-Z(w)=0,\qquad Z=\kappa S-\Lambda g
```
with $S$ the original stress tensor.

**Theorem.** Every local analytic solution of the original coupled equations solves the competing equations if and only if
```math
 P\,dV_g=\left(c L_0+A(G,w)[\mathcal E,\mathcal E]\right)dV_g+q^*\omega
```
for some smooth natural family of bilinear forms $A$ on symmetric tensors, a constant $c$, and a closed target four-form $`\omega`$. If the metric equation on arbitrary histories has no fourth derivatives of the metric, the entire quadratic remainder must vanish. Requiring nontrivial metric dynamics then forces $`c\ne0`$.

The original detector and its field equations are inputs, including a positive time matrix in the setting equations. We do not require equality of the two solution sets, or any derivative-order restriction in the first assertion.

For context, [Sushkov, equations 7–10](https://arxiv.org/pdf/0910.0980#page=3) exhibits an Einstein tensor coupling to a scalar gradient with second-order equations. It is the test on the original solutions that excludes such a term here. [Criado and Pérez-Victoria](https://arxiv.org/pdf/1811.09413#page=13) discuss redefinitions in perturbation theory for terms quadratic in field equations. Here we compare the exact classical equations on the same fields.

A [full curvature test](riemannlaw.md) extends the derivative restriction. A [counterexample with 36 settings](riccimodes.md) shows what can go undetected when we test only the solutions of the linearized equations.

If we demand equality of the solution sets, an [exact test](exactlaw.md) eliminates the remainder for two classes of analytic corrections.

## 1. Remove the part invisible on original solutions

Taylor-expand in $G$ at $Z(w)$ using the integral remainder. This gives
```math
 P=U(w)+B^{ij}(w)G_{ij}+A(G,w)[\mathcal E,\mathcal E].
```
The bilinear remainder can be taken as the integral of the Hessian at $Z+t(G-Z)$ with weight $1-t$ on the unit interval. The last term has zero first variation whenever $`\mathcal E=0`$ identically. The pullback of a closed form also has zero local variation, proving sufficiency in the theorem. For necessity we can drop the remainder and test the affine expression alone. We will show $`B^{ij}=\lambda(q)g^{ij}`$, after which [the scalar classification](dynamics_test.md#3-necessity) applies since $`g^{ij}G_{ij}=-R`$. This reduced expression is affine in $R$, so its scalar quadratic remainder is identically zero.

At a point raise and lower indices using the metric. For a symmetric metric variation $h$ and a covector $k$, the linearized Einstein tensor has principal symbol
```math
 2(\mathcal D(k)h)_{ij}
 = k_i k^a h_{aj}+k_j k^a h_{ai}
 - k^2h_{ij}-k_i k_j\mathrm{tr}h
 - g_{ij}\left(k^a k^b h_{ab}-k^2\mathrm{tr}h\right).
```
This follows by retaining the two derivatives in the variation of the Ricci tensor. It is self-adjoint under metric contraction and $`k^i(\mathcal D(k)h)_{ij}=0`$. For timelike $k$ its kernel consists exactly of $`k_i v_j+k_j v_i`$. Indeed in an orthonormal frame with $k$ along the time axis its spatial part acts by a nonzero scalar times $`h_{ij}-\delta_{ij}\mathrm{tr}_{\rm space}h`$, invertible in three spatial dimensions, and its time entries vanish.

## 2. What third derivatives can tell us

In the metric variation of $`B^{ij}G_{ij}`$, the only third derivatives of the settings come from integrating the two derivatives of the metric variation by parts onto $B$. Thus the symbol on those third derivatives, acting on a target vector $a$, is
```math
 \mathcal L(k)a=\mathcal D(k)\big(B_X[a\otimes k]\big).
```
Here $B$ in the right side is lowered with the metric.

We cannot treat all third derivatives as independent on solutions. Let $`\mathcal M(k)`$ be the quadratic symbol of the original setting equations. **At fixed event data $`\mathcal L(k)`$ factors as $`N(k)\mathcal M(k)`$ with $N$ linear in $k$.** Use the [analytic initial data construction](dynamics_test.md#2-why-the-required-initial-data-exist). Keep the metric and settings through order two fixed. Prescribe arbitrary changes in the spatial third derivatives of $q$ and spatial second derivatives of $`q_t`$. Indeed the constraints determine the first derivatives of the initial expansion using at most second derivatives of the prescribed settings and the freely specified gravitational jets. Keep those free jets fixed. The spatial metric is initially flat, and its second time derivatives use no derivatives of the settings beyond the first. The value of $`q_{tt}`$ uses no third derivatives.

The remaining third derivatives are then determined by differentiating the setting equations once. Their principal map on symmetric third tensors sends $`a\otimes k^{\otimes3}`$ to $`\mathcal M(k)a\otimes k`$. Its kernel consists precisely of the attainable changes above. The derivative equations in spatial directions solve for the variations of $`q_{tti}`$, then the time derivative equation solves for that of $`q_{ttt}`$ using the invertible time matrix. There is no additional contribution from the fixed metric jet. Since the competing metric equation holds for all these solutions, its third derivative map annihilates that kernel. Factoring through the differentiated setting equations as linear maps proves the polynomial identity.

For every timelike $k$ the matrix $`\mathcal M(k)`$ is invertible since each such direction gives a positive velocity Hessian up to sign. Thus $`k^i N(k)_{ij}=0`$ on an open set and hence identically. For each target component write $`N(k)_{ij}=N_{ijb} k^b`$. This coefficient is symmetric in its first two indices and antisymmetric in the first and third. Cycling the symmetries gives $`N_{ijb}=-N_{ijb}`$, so it vanishes. Therefore $`\mathcal L(k)=0`$ identically.

## 3. What coefficients can remain?

For a target basis index $a$, the linear function $`B_X[e_a\otimes k]`$ therefore has the form $`k\otimes v+v\otimes k`$ for timelike $k$. The coefficients $v$ can be taken independent of $k$. To see this in a fixed basis write $`S_{ij}(k)`$ for that linear function. We have
```math
 2 k_i k_j S_{ij}(k)=k_i^2 S_{jj}(k)+k_j^2 S_{ii}(k)
```
without summation. This polynomial identity holds for every $k$. Setting $`k_i=0`$ shows $`S_{ii}=2v_i k_i`$ for a coefficient $`v_i`$, and substitution proves the assertion for all entries.

Consequently
```math
 \frac{\partial B_{ij}}{\partial X_r^a}
 =\delta_i^r v_{ja}+\delta_j^r v_{ia}.
```
The diagonal equation implies $`v_{ia}`$ depends only on the column $`X_i`$ at fixed $g,q$. Taking mixed partials of $`B_{ij}`$ for $`i\ne j`$ gives $`\partial_b v_{ja}(X_j)=\partial_a v_{ib}(X_i)`$. The columns are independent, so these derivatives are constant in $X$. Using at least three distinct indices makes the slope matrix common to every column and symmetric in $a,b$. At $X=0$ there is no natural spacetime covector from $g,q$ alone, and a symmetric invariant two-tensor there is a multiple of $g$. Invariance under spatial rotations and boosts gives both facts. Integration gives
```math
 B_{ij}=\lambda(q)g_{ij}+b_{ab}(q)X_i^a X_j^b,\qquad b_{ab}=b_{ba}.
```

Now set $X=0$ at the event. Prescribe a setting Hessian $`t a\,\mathrm{diag}(0,1,-1,0)`$ in orthonormal coordinates for arbitrary vector $a$ and real $t$. This is attainable because at zero gradient the setting equation is the ordinary trace condition, and one may choose the spatial Hessian and vanishing mixed derivatives freely. The coefficient of $t^2$ in the competing metric equation comes solely from the two derivatives falling on the two $X$ factors. Indeed the scalar coupling contributes at most linearly in $t$, the remaining algebraic terms depend only on $w,G$, and the term $`b_{ab}X_i^a X_j^b`$ and its first spacetime derivative vanish at the event.

This coefficient equals $b(a,a)$ times the linearized Einstein tensor on the flat test variation $`df\otimes df`$ with $f=((x^1)^2-(x^2)^2)/2$. This uses self-adjointness of the displayed symbol. Direct substitution gives the linearized Ricci tensor $`(\mathrm{tr}H)H-H^2`$ at the origin with $H$ the Hessian of $f$, so the 33 Einstein component is one. Thus $b(a,a)=0$ for all $a$, proving the reduction.

## 4. Forbidding fourth derivatives only

For the full competitor $P(G,w)$ the fourth metric derivative symbol in the metric equation is
```math
 \mathcal D(k)^* P_{GG}\,\mathcal D(k).
```
All point values of $G$ can be used off shell. A conformal metric change by $`\exp(2f)`$ with $f=df=0$ at the event shifts $G$ by $`2(g\mathrm{tr}H-H)`$, an invertible map of the Hessian $H$. If the displayed symbol vanishes, $`P_{GG}`$ pairs any two symmetric tensors annihilated by a common timelike vector to zero, by the range calculation in section 1. Apply this to $`v\otimes v`$ and $`w'\otimes w'`$ for any two covectors spanning a spacelike plane. This is an open set of pairs. The pairing is polynomial in those covectors, so it vanishes for every pair. Rank-one squares span the symmetric tensors. Hence $`P_{GG}=0`$ at every argument, proving the final assertion.

Run **python3 -I -B metric/check_riccilaw.py** for [rational checks](check_riccilaw.py) and [results](riccilaw_results.txt).
