# Removing the rank limit in the Hopf test

**On the round Hopf sphere, every nonzero analytic quadratic change permitted in the Ricci test creates a new linearized solution somewhere, provided the law preserves the full sphere rotation symmetry.** The [previous proof](riccihopf.md) needed at most six independent quadratic directions. A family of anisotropically expanding spheres lets us test two metric components in isolation, including one with no time derivative in the action. This removes the limit of six.

Keep exactly the [hypotheses and normalization](riccihopf.md#1-which-actions-and-disturbances) except for the rank bound. This is a test of all local linearized solutions around all original backgrounds. It assumes Einstein gravity, the chosen Hopf reduction, analyticity and target $SO(5)$ symmetry. It is compatible with [hidden cubic changes](riemannlaw.md#8-requiring-only-a-test-on-small-disturbances) and with the [quadratic counterexample on a different target](riccimodes.md).

All three couplings $`\kappa,\sigma,\gamma`$ are positive. The [same sequence of backgrounds](family.md) works for all these competitors. Requiring only a [finite group of rotations](finitehopf.md) leaves counterexamples.

## 1. Test one shift and one shear

Use the [block decomposition and analytic permutation argument](riccihopf.md#2-symmetry-blocks-and-the-role-of-analyticity). If all the paired blocks vanish, only the four diagonal directions remain, already covered. Otherwise the generic paired rank is one or two. Focus on the pair $(01,23)$.

As in the [homogeneous construction](dynamics_test.md#homogeneous-tests-with-freely-adjustable-expansion), take the unit quaternions with invariant coframe $`\alpha_i`$ and dual frame $`E_i`$ satisfying $`[E_1,E_2]=2E_3`$ and cyclic permutations. In the original Einstein theory take
```math
 g=-dt^2+\sum a_i(t)^2\alpha_i^2,\qquad
 q(t,p)=(\cos\chi(t),\sin\chi(t)\,p).
```
The orthonormal gradient entries are $`x_0=\dot\chi`$ and $`x_i=\sin\chi/a_i`$. Choose compatible orientations once. All $`x_i>0`$ for spatial $i$ and all $`x_0`$ are available at an event with any $`0<\chi<\pi`$. Indeed the constraint fixes only the sum of products of the three expansion rates once the spatial curvature and matter are given. Set two rates to one and solve for the third. Left translations and simultaneous conjugations by imaginary units enforce the remaining symmetries as in the linked construction. The spatial Einstein and setting evolution equations form analytic ordinary differential equations with invertible time matrix. The constraint propagates. In particular this gives an open set of diagonal gradients, and we can vary $`\chi`$ keeping those entries fixed.

On each such original history take a metric perturbation $h$ with orthonormal entries $`h_{01}=u(t), h_{23}=v(t)`$ and their symmetric partners only. Keep the setting unchanged. The linearized metric residual has the same pair of components only. Left translations make it homogeneous, and the two-axis flips preserve the character of the input. The Hessian $B$ of the competing term also preserves the block, with entries depending only on the diagonal $x$ by transitivity and covariance.

Use $`h_1,h_2`$ for tensors with respective entries $01,10$ and $23,32$ equal to one and all other entries zero. Define
```math
 r_j(h)=h_j^{ab}\mathcal E'[(h,0)]_{ab},\qquad
 B e=\sum_{i,j=1}^2 h_i C_{ij}\, h_j^{ab} e_{ab}
```
on this block, with $C$ a symmetric two-by-two matrix. Here $B$ maps tensor residuals to covariant tensors via metric contraction. In particular the sign and factor of two from contracting a shift are included in the definition. By the [linear reduction](riccimodes.md#1-the-equation-for-an-additional-linear-disturbance) it suffices to find a nonzero local solution of
```math
 (u,v)^\top=C r(h).
```
This guarantees both full linearized equations including the setting equation, with nonzero metric residual. No claim about stability follows.

## 2. A two-variable variational test

Write $`w=a_1a_2a_3`$. Let $J$ be half the second variation of the normalized original action on these perturbations, divided by the fixed unit spatial volume. For compactly supported tests, its derivative with respect to $(u,v)$ is $-wr(h)$, since the background satisfies the original equations. The coefficient of the quadratic term in the action can be evaluated along **any** curve giving the stated first variation.

Use unit lapse, spatial metric with additional off-diagonal entry $`a_2 a_3 v`$ in the invariant coframe, and shift $`u E_1/a_1`$. In particular $`g=-dt^2+g^{\rm sp}_{ij}(\alpha_i+N^i dt)(\alpha_j+N^j dt)`$ with $`N^1=u/a_1`$ and $N^2=N^3=0$. Up to time boundary terms,
```math
 J=\frac12\int w\left[(\dot v-\eta u)^2+M u^2+2Duv+Hv^2\right]dt,
 \quad
 \eta=\frac{2(a_2^2-a_3^2)}{a_1a_2a_3},
 \quad
 M=2\kappa x_1^2\left(\sigma+\gamma(x_2^2+x_3^2)\right)
```
for analytic $D,H$ not needed below. To check the derivative terms, the Einstein action with its divergence removed has kinetic term $`K_{ij}K^{ij}-(\mathrm{tr}K)^2`$ where $`2K=\dot g_{\rm sp}-\mathcal L_{\rm shift}g_{\rm sp}`$. See [Arnowitt, Deser and Misner, equations (3.13)–(3.15a)](https://arxiv.org/pdf/gr-qc/0405109#page=7) after eliminating the momentum and discarding boundary terms. The $23$ Lie derivative in the invariant coframe at $v=0$ is $`2u(a_2^2-a_3^2)/a_1`$. Only the off-diagonal part of $K$ contributes a square of velocities and shifts. Its normalized first variation is $`(\dot v-\eta u)/2`$ plus a multiple of $v$. Products with the background may contribute $`uv,v^2,v\dot v`$, the last removable by integration by parts. The intrinsic spatial curvature and volume have no shift dependence. In the [Hopf matter action](winding.md#2-which-part-of-the-curvature-does-gravity-see), the normal velocity changes from $`X_0`$ to $`X_0-uX_1`$. The sum of squared areas with the spatial derivatives changes at order $u^2$ by $`x_1^2(x_2^2+x_3^2)u^2`$. Including the ordinary kinetic term gives the displayed $M$.

## 3. The two ranks

For rank one write $`C=czz^\top`$ analytically on a maximal-rank neighborhood with $`c\ne0`$. The shear entry of $z$ is generically nonzero by [the axis permutation argument](riccihopf.md#3-generic-invertibility-for-the-time-covector). Set $`(u,v)^\top=z\psi`$. The equation for $`\psi`$ is stationarity of $J$ restricted to this line plus $`\int w\psi^2/(2c)\,dt`$. Its highest derivative has nonzero coefficient proportional to the square of the shear entry. This yields nonzero local analytic solutions.

For rank two add $`\tfrac12\int w (u,v)C^{-1}(u,v)^\top dt`$ to $J$. The resulting stationarity condition is exactly the required equation. Put
```math
 N=M+(C^{-1})_{11}.
```
If $`N\ne0`$ somewhere at rank two, arrange $`\eta^2+N\ne0`$ there as well. We may perturb to $`x_2\ne x_3`$, then vary $`\chi`$ at fixed $x$. The coefficient $`\eta`$ is a nonzero constant times $`1/\sin\chi`$, while $N$ is unchanged. Eliminate $u$ algebraically. Completing the square leaves the coefficient of $`\dot v^2`$ inside the brackets equal to $`N/(\eta^2+N)`$, again giving nonzero local analytic solutions.

Finally, if this test always failed we would have the real analytic identity
```math
 C_{22}+2\kappa x_1^2(\sigma+\gamma(x_2^2+x_3^2))\det C=0
```
on an open set, hence everywhere on the diagonal family. Apply the [complexified axis exchange](riccihopf.md#2-symmetry-blocks-and-the-role-of-analyticity) of axes zero and one to this identity. The shift tensor picks up a minus sign, the shear is unchanged and the two squared entries become $`-x_1^2,-x_0^2`$. Thus both $`C_{22}`$ and $`\det C`$ are unchanged. Subtracting forces
```math
 2\kappa(x_1^2+x_0^2)(\sigma+\gamma(x_2^2+x_3^2))\det C=0
```
identically, impossible at generic rank two. This proves the claim for all ranks up to ten. The required nonvanishing conditions hold on dense open sets of the gradient parameters. In particular we can choose the witness with $`\gamma x_0^2<\sigma`$, in the [regular regime of the original model](winding.md#2-which-part-of-the-curvature-does-gravity-see). This does not establish well-posedness for the competing law.

Run **python3 -I -B metric/check_blocks.py** for the [algebraic checks](check_blocks.py) and [recorded output](blocks_results.txt). The proof uses the local analytic histories and the second variation, independently of these examples.
