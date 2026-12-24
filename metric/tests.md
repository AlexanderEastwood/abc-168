# Two tests on an entire angular torus

Allow the scale and **both** base light directions to turn with the angles. There are two ways the field equations can still force the translations, without a smallness assumption. The first test uses the area of the angular plane. The second uses its radius along light rays of the two-dimensional base.

Take a smooth solution of the [same equations and Clifford setting](rigid_base.md#1-assumptions-and-the-missing-symmetry) with positive couplings and arbitrary cosmological constant. Assume a product chart with a full flat angular torus and orthogonal metric
```math
g=b_{AB}(z,x,y)\,dz^A dz^B + p(z,x,y)(dx^2+dy^2),\qquad a=\sqrt p>0 .
```
At each angular position let $`\Box_b`$ be the divergence of the gradient for the Lorentzian block, acting only on $z$. Define
```math
S(p)=\Lambda p+\kappa\sigma+\frac{\kappa\gamma}{2p},\qquad
D=S(p)+\tfrac12\Box_b p.
```
The following statements concern a fixed base point and its entire angular torus.

* If $p$ varies over the torus, **$D$ must take both signs**. At any minimum of $p$ one has $`D\le0`$, and at any maximum $`D\ge0`$. If $D$ is a nonincreasing function of $p$ on that torus, variation is impossible.
* If a base null direction admits a single-valued real angle over the torus and changes with angular position, the null acceleration $`\nabla_b^2a(k,k)`$ for that direction must take both signs. Equivalently this is the second derivative of the radius along affinely parametrized null geodesics of $b$ at the prescribed angular positions. These curves need not be spacetime geodesics.

Thus if the first test forces constant $p$ on each torus, [the periodic orthogonal argument](rigid_base.md#3-the-local-alternative) gives angular independence of the **entire metric**. The second test has the same consequence when a smoothly selected branch on an open base patch has a real angle lift and one-sign acceleration on each torus. Indeed a line independent of angular position determines a base null direction, hence also a spacetime geodesic direction. Its acceleration in the angular directions vanishes by differentiating its null norm. Apply the [null foliation argument](null.md) and then periodicity. Equivalently the line is tangent to a local family of null hypersurfaces obtained by lifting the base null curves. The signs in the two tests can be chosen separately on each torus, and zero is allowed.

There is also an [integral restriction on the two null directions](turn.md) and a [continuation result from a single torus](one.md).

## 1. The angular area test

Write $`w=\log a`$, $`C=\sigma+\gamma/p`$, $r=C^{-1/2}$, $`c=\gamma/(\sigma p+\gamma)`$, $h=p(dx^2+dy^2)$. With angular indices $i,j$ set
```math
P_i=\tfrac12 b^{-1}\partial_i b,\qquad
U_i=P_i-\tfrac12\mathrm{tr}(P_i)I,\qquad
G_{ij}=\mathrm{tr}(U_i U_j).
```
The setting flux gives $`\partial_i(\sqrt{-\det b}\,C)=0`$, so $`\mathrm{tr}P_i=2\partial_i\log r`$. The angular Ricci formula is
```math
\mathrm{Ric}_{ij}
=-\left(\Delta w+\tfrac12\Box_b p\right)\delta_{ij}
-\frac2r(\nabla_h^2 r)_{ij}-G_{ij},
\qquad \Delta=\partial_x^2+\partial_y^2 .
```
Indeed the intrinsic angular Ricci is $`-(\Delta w)\delta_{ij}`$. The terms containing only base derivatives are $`-(a\Box_b a+|da|_b^2)\delta_{ij}`$. The terms from angular differentiation of the base block are $`-(\nabla^h_i\mathrm{tr}P)_j-\mathrm{tr}(P_iP_j)`$, giving the last two terms. These follow from $`\Gamma^A_{Bi}=(P_i)^A{}_B`$, $`\Gamma^i_{AB}=-(bP_i)_{AB}/p`$, $`\Gamma^A_{ij}=-b^{AB}p_B\delta_{ij}/2`$, $`\Gamma^i_{Aj}=w_A\delta^i_j`$.

The space of trace-free self-adjoint endomorphisms of the Lorentz plane has trace pairing of signature $(1,1)$. For example in a null frame these operators have only off-diagonal entries. Thus $G$ is never definite. At every point there exists a Euclidean unit direction $e$ with $G(e,e)=0$, including when $G$ has rank one or zero. Contract the equation $`\mathrm{Ric}_{ij}=S(p)\delta_{ij}`$ along such a direction. Using $`r_w=cr`$, $`c_w=-2c(1-c)`$ gives
```math
(\delta^{ij}+2c e^ie^j)w_{ij}
+2(3c^2-4c)(e\cdot\nabla w)^2+2c|\nabla w|^2=-D ,
```
where all displayed angular derivatives and norms are Euclidean. The matrix on the left has eigenvalues $1$ and $1+2c$, between 1 and 3. This gives the inequalities at the extrema immediately. If $D$ depends nonincreasingly on $p$, these inequalities force $D=0$ everywhere on that torus.

To include the one-sign case, treat the first-derivative terms as bounded drift times $`\nabla w`$. The strong minimum principle applies if $`D\ge0`$ and the strong maximum principle if $`D\le0`$. Here is a direct proof to avoid any regularity assumption about choosing $e$. In the minimum case subtract the minimum of $w$. If the resulting function $`v\ge0`$ has both zeros and positive values, take a small Euclidean open ball in its positive set tangent to its zero set. Such balls exist by taking points close to the boundary of the positive set and using distance to the zero set. In its outer half-annulus, with radial distance $s$ and outer radius $R$, the function
```math
B=\exp(-M s^2)-\exp(-M R^2)
```
has strictly positive image under the left-hand linear operator with the chosen drift for sufficiently large $M$. Indeed the positive quadratic term in $M$ dominates uniformly there by ellipticity. Then $`v-\epsilon B`$ is nonnegative on both boundary circles for small $`\epsilon>0`$, with strictly negative image, so it cannot have a negative interior minimum. At the tangent point this forces a strictly positive inward derivative of $v$, impossible at a smooth minimum. Negate $w$ with the drift kept fixed for the other sign. This is the classical Hopf barrier argument.

### Consequences for the dynamics

* The exact relation $`\Box_b p=-2S(p)`$ is sufficient. For instance this is what the [warped field equation](mass.md) gives. Assuming only this trace relation in the larger orthogonal class recovers the translations.
* A proposed alternative with $`\Box_b p=0`$ on the whole patch is impossible unless $p$ is constant **in all variables**. For $`\Lambda\ge0`$, $S>0$ rules it out at the angular minimum. For $`\Lambda<0`$, $S$ strictly decreases, so the angular test forces $p$ independent of angle and $S(p)=0$ on every torus. This equation has just one positive root. The metric then has the exceptional constant-radius product form. More generally, on a patch where $`\Lambda\le0`$ and $`\Box_b p`$ depends only on the base point, the same monotonicity forces the translations.
* In particular this covers any scale whose base gradient is everywhere null or zero. In local null coordinates for the base with the angles fixed, the null condition is $`p_u p_v=0`$. Thus $`p_{uv}=0`$ where either derivative is nonzero, and on the interior where both vanish. Continuity gives this identity everywhere, hence $`\Box_b p=0`$. No consistency of branch choices across angles is required.

## 2. The two base light directions

Fix a base coordinate chart. At a given base point choose a null line of $b$ over the torus with a single-valued real angle $`\theta`$ in the coordinate plane. This is automatic if the line misses one fixed direction, for instance when a common timelike vector exists at this point across all angular positions. The Euclidean structure here is just for describing a line by an angle. Put
```math
k=(\cos\theta,\sin\theta),\quad
\ell=(-\sin\theta,\cos\theta),\quad \beta=b(k,\ell).
```
Then $`\beta^2=-\det b`$, so $`\beta`$ has fixed nonzero sign. The base Ricci equations imply
```math
\Delta\theta+
\left(\nabla\log|\beta|-\frac{b(\ell,\ell)}{\beta}\nabla\theta\right)
\cdot\nabla\theta
=\frac{2a}{\beta}\nabla_b^2a(k,k).
```
Indeed the base Ricci block has intrinsic term $`K_b b`$, where $`K_b`$ is the base Gaussian curvature, plus
```math
-\frac2a\nabla_b^2 a
-\frac1p\sum_i b(\partial_iP_i+(\mathrm{tr}P_i)P_i)
```
in matrix notation, by the same mixed Christoffel symbols. Both the source and $`K_b b`$ vanish on $(k,k)$. Differentiating $b(k,k)=0$ gives $`b(k,P_i k)=-\beta\theta_i`$. Also $`b(P_i k,P_i k)=(\mathrm{tr}P_i)b(k,P_i k)`$ by the two-dimensional characteristic equation. Hence
```math
b(k,(\partial_iP_i+(\mathrm{tr}P_i)P_i)k)
=-\beta\theta_{ii}-2 b(\ell,P_i k)\theta_i ,
```
using $`\beta_i=\beta\mathrm{tr}P_i`$. Since $`2b(\ell,P_i k)=\beta_i-b(\ell,\ell)\theta_i`$, this proves the formula. The same barrier proof for a bounded drift forces constant $`\theta`$ for either sign of the right side. On an angular domain with boundary it instead gives the corresponding boundary extremum principle.

A line winding around the projective circle can have no single-valued real angle. The first test remains valid in that case. Neither result proves that arbitrary orthogonal solutions obey the extra sign conditions.

Run `python3 -I -B metric/check_tests.py` for [exact Ricci and projection checks](check_tests.py) and [results](tests_results.txt). The comparison arguments are analytical.
