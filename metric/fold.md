# A null geodesic at the precise causal cutoff

There is a geometric event exactly at the [cutoff](cutoff.md), although the clock's first conjugate point lies later. **A light ray connects the same two clock events.** More precisely there is a future directed null geodesic connecting these timelike separated points, found as a saddle point of the arrival height. Its radial departure has leading size proportional to the two-thirds power of remaining proper time. This statement concerns a geodesic in the given continuation. It imposes no bound on resources for observing the path.

## 1. The reduced arrival height

Use all notation and hypotheses of [the expansion](cutoff.md#1-the-expansion), including the ordinary timelike clock. Write
```math
 h=\epsilon^{1/6},\quad x_0(0)=x_*+h^3 X,\quad W(0)=h^3 Z,\quad
 \sigma=h^4 u,\qquad d=h^4 v .
```
Here $X,Z$ are bounded and $u$ stays close to $S$. Use the constraint to set $c(0)>0$. Time is rescaled linearly to $[0,1]$ for comparing functions and spaces as $L$ varies. All coefficients, including $L$ from the implicit equation for $`\sigma`$, depend smoothly on these parameters at $h=0$. This follows from smooth dependence for the clock equations and the nonzero length derivative in section 1 of that proof.

Write $`z=d(\varphi,0)+r`$ with the same orthogonality condition as in [section 3](cutoff.md#3-the-one-direction-with-small-quadratic-cost). Use $`\sqrt b\,r`$ as the independent complement variable, so the Hilbert space of variations is fixed. The height $`\mathcal A(z)`$ is smooth on a small ball of endpoint-zero $H^1$ paths. Indeed the equation for $`bH_z`$ is a smooth integral equation in continuous functions, with derivative of the integral operator in the height variable zero at the limiting origin. This follows by bounded multiplication of continuous functions, the sup norm bound on transverse paths and the continuous product $`L^2\times L^2\to L^1`$. Apply the implicit function theorem there. The same argument gives smooth height for a prescribed small additive slack.

The Hessian on the complement at the limiting origin is bounded and strictly positive with a uniform lower bound by section 3. It is invertible as a map to the dual by the Hilbert space representation theorem with this equivalent inner product. Hence there is a smooth critical complement $r(d)$ near the origin by the implicit function theorem. It uniquely minimizes there by strict convexity, which persists on a small ball. Uniformly,
```math
 \|r(d)\|=O(\epsilon^2+\sqrt\epsilon |d|+d^2).
```
Indeed the first variation at $z=0$ is $`O(\epsilon^2)`$ from the lift equation. The mixed quadratic term has size $`O(\sqrt\epsilon)`$ by orthogonality and the potential estimate, including the order $`\epsilon^2`$ terms from the lift. The remaining terms have bounded third derivatives. The estimate follows by integrating the lower Hessian bound.

Write $`\Psi(d)=\mathcal A(d(\varphi,0)+r(d))`$. Then
```math
 h^{-12}\Psi(h^4 v)\longrightarrow G(u,v)=-A+uBv^2/2-Dv^3 .
```
Indeed the improvement by minimizing is of order at most $`O((\epsilon^2+\sqrt\epsilon|d|+d^2)^2)`$ by the bounded Hessian. Now apply sections 2 and 3. The convergence holds smoothly on compact parameter sets because the numerator is smooth in $h$ through zero and the bound forces its Taylor coefficients below degree twelve to vanish identically. Taylor's formula with integral remainder gives the smooth extension.

At $u=S$, $`v_*=SB/(3D)`$ we have $`G=G_v=0`$, $`G_u=Bv_*^2/2>0`$, $`G_{vv}=-SB<0`$. Consequently there are smooth parameters $`u_0,v_0`$ near these values with $`\Psi=\Psi'=0`$ at $`d=h^4v_0`$, uniquely on this branch. The critical point of $`\Psi`$ persists as $u$ varies nearby, and its height crosses zero strictly increasingly in $u$. These claims are uniform on the compact range of $X,Z$ by the implicit function theorem. We next prove that the corresponding $L$ at $`u_0`$ is exactly $`L_{\max}`$ for every sufficiently late start.

## 2. Escape for $`u\lt u_0`$

For every such nearby $u$, $`\Psi(d)<0`$ for all $`0\le d\le d_0`$ with a small fixed $`d_0`$. On bounded scaled intervals this follows from the unique peak near $`v_*`$ and strict negativity of $G(S,v)$ elsewhere for $`v\ge0`$. For $d/h^4$ large it follows already by comparison with $r=0$ since the negative cubic dominates, exactly as in [the escape estimate](cutoff.md#5-negative-peak-allows-escape).

Join the actual transverse path $z=0$ to the minimizing one at $d=0$ by linear interpolation. At $`d=d_0`$ join the minimizing path to the explicit bent sine with that same projection, which exists because the projection of the bent sine of amplitude $a$ is $a+O(a^2)$ with derivative one at zero. Both interpolations have strictly negative action by convexity at fixed projection and the negative arrival height of the explicit timelike deformation. For this last inequality compare the explicit height with the null lift by an integrating factor.

The transverse paths here can be taken smooth in time, continuously in the family. To check regularity, differentiate the lift equation for the first variation. Its integral form has leading term
```math
 \int_0^L g(t)(z'+M(t,z))\cdot \delta z'\,dt ,
```
where $g>0$ is the terminal integrating factor for the linearized height equation and $M$ is the residual one-form in $F$. The remaining term against $`\delta z`$ has continuous coefficients plus terms linear in $z'$. At a constrained critical point the variation equals a constant times the projection functional, whose density is smooth. Thus the weak derivative of $g(z'+M)$ lies in $L^2$, continuously in the parameters. Since $g$ is continuously differentiable, this gives continuous $z'$ with continuous dependence, and then smoothness in time by the differential equations. Interpolations preserve these properties.

Apply the positive slack interpolation of section 5 along this entire small family, with normalized densities interpolating between those of the actual clock and the explicit trajectory at its matching amplitude. The same uniform height bounds, derivative in slack and uniqueness give a continuous timelike deformation. Continue the explicit deformation to infinity. Thus no globally hyperbolic open region contains the segment.

## 3. Confinement for $`u>u_0`$

Here the critical path $`z_c=d_c(\varphi,0)+r(d_c)`$ at the nearby peak has strictly positive arrival height. It is an unconstrained critical point by stationarity in both variables. Its Hessian has a negative direction, so a pointwise barrier needs care.

Put $`m_0=\max\varphi`$, $`R=d_c m_0`$, and in the moving coordinates take the tube
```math
 |z|<2R,\qquad |H|<2R,\qquad
 w<\max(R/2,(z_c)_1(t)).
```
Extend the last boundary continuously to nearby exterior times, keeping it constant there. Consider causal paths from time $`-\delta`$ to $`L+\delta`$ with endpoint coordinates $z=0$, $`H=\mp\delta`$, respectively. We prove a strict interior margin for sufficiently small $`\delta>0`$, allowed to depend on the start and on $u$.

Use [the tube estimates](cutoff.md#4-positive-peak-gives-a-globally-hyperbolic-region) with $`\delta\le\epsilon^3`$. Rescale these paths linearly back to $[0,L]$. Their derivative norm is $O(h^4)$ and height $O(h^8)$. Their original-interval action after rescaling is at most $`O(\delta)`$ by scalar comparison and smooth dependence of the lift on interval endpoints on a bounded small ball. Their decomposition satisfies $`\|r\|=O(\epsilon)`$ and $`|d|=O(h^4)`$ by the same positive quadratic estimate. For negative $d$ we even have $`|d|<0.9d_c`$ after shrinking the parameter neighborhood and taking late starts. Indeed the lower bound divided by $h^{12}$ is at least $G(u,d/h^4)-o(1)$, and $`G(S,-0.9v_*)>0`$, with larger values further left. For positive $d$, evaluation at a maximum of $`\varphi`$ gives $`d\le d_c+o(h^4)`$ by the last tube boundary, since $`r(d_c)=o(h^4)`$ and the time shift is $`O(\delta)`$. Thus the two absolute bounds have strict margins. Any near contact with the upper boundary must have $`\varphi\ge m_0/3`$ for small $h$.

On this central time set the Hessian at the limiting origin is uniformly coercive on variations $p$ with $`p_1(t)=0`$ at the specified time. Indeed the complement is coercive and this zero bounds the first-mode coefficient by a constant times the complement norm because $`\varphi`$ is bounded below. This persists for the Hessian everywhere on a sufficiently small ball by continuity. Consequently every small path touching $`(z_c)_1`$ in its first component at such a time has action at least $`\mathcal A(z_c)>0`$ by Taylor expansion along the straight interpolation. The same bound holds up to a vanishing error for approximate equality, by subtracting a vanishing multiple of $`(\varphi,0)`$.

If strict confinement failed for arbitrarily small extensions, take $`\delta\downarrow0`$ at fixed start and fixed $u$ with paths approaching the boundary. Near upper contact the rescaled first component reaches or exceeds $`(z_c)_1`$ up to a vanishing error. At a maximum of $`\varphi`$ it is at most $`(z_c)_1`$ up to a vanishing error by the tube constraint. The central set is connected since $`(\log\varphi)''<0`$ in the interior for late starts. Continuity gives approximate equality somewhere on it. This contradicts the $`O(\delta)`$ action bound. Hence strict confinement holds. The extended chronological diamond now works as in [section 4 of the cutoff proof](cutoff.md#4-positive-peak-gives-a-globally-hyperbolic-region).

Since length decreases strictly with $u$ and containment is monotone in length, these two comparisons identify the exact supremum. The supremum itself cannot fit since an open region containing a closed segment contains a short extension.

## 4. The critical null path

At equality the critical path has a null lift to the actual endpoints since its terminal height vanishes. Stationarity makes this a null geodesic up to reparametrization. Indeed use the integrating factor $g$ of section 2, so $`g'/g=-E_H`$ because $`E_{H'}=-1`$. The Euler equations of the weighted energy $gE$ hold in height by this identity and in both transverse variables by stationarity. Equivalently, writing $T$ for the tangent, $`\nabla_T(gT)`$ is orthogonal to the three fixed-time directions. It is also orthogonal to the tangent by nullness. These span spacetime since the time derivative along the path is one. Thus the weighted tangent is parallel along the path. Its transverse departure is $`h^4(v_*\varphi,0)+o(h^4)`$ in derivative norm and uniformly. No assertion of uniqueness among distant null paths is required.

Run **python3 -I -B metric/check_fold.py** for [rational checks](check_fold.py) of the cubic peak identities. The functional and causal arguments are analytical.
