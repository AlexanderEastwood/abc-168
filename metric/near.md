# Do nearby torus geometries have to share the symmetry?

**Yes within the orthogonal class, near every warped solution whose radius is nonconstant.** Allow the radius and every coefficient of the two-dimensional base to vary with both angles. Even if the two base light directions turn with the angles, a sufficiently small smooth change that satisfies all the equations is forced back into the [warped classification](mass.md). The result includes neighborhoods of null horizons and isolated critical points of the radius.

Around a constant-radius background we prove the same conclusion with $C^9$ closeness. Section 5 gives a continuation result without a size restriction.

For the nonconstant background the closeness condition below is strong. It controls seven derivatives in a prescribed chart on a slightly larger base patch, and requires a full angular torus. We do not conclude stability in time, an estimate in a physical energy norm, or rigidity for metrics with cross terms.

For a [second-order test allowing cross terms](harmonic.md), the linearized solution space is strictly larger.

## 1. Precise statement

Use the same positive couplings, fixed $`\Lambda`$, [Clifford setting and field equations](rigid_base.md#1-assumptions-and-the-missing-symmetry). Fix a smooth warped solution $`b_*+a_*^2(dx^2+dy^2)`$ on a connected base patch times the angular torus, with $`a_*`$ nonconstant. This includes every such background at $`\Lambda\ge0`$. Take a compact set $K$ in the base and a larger relatively compact open neighborhood $U$ of $K$. Consider smooth exact solutions
```math
g=B_{AB}(z,x,y)\,dz^A dz^B + A(z,x,y)^2(dx^2+dy^2)
```
with a Lorentzian block $B$, positive $A$ and the same setting. If $(A,B)$ are sufficiently close to $`(a_*,b_*)`$ in $C^{7}$ on $U$ times the torus, then $A,B$ have **no angular dependence** over $K$. One may enlarge $K$ slightly to obtain the conclusion on a neighborhood. All norms use fixed local coordinates, on a chart containing the closure of $U$.

The proof has two parts. First, the field equations control the angular fluctuations by quantities quadratic in the fluctuations and their derivatives. Second, any nonzero fluctuation would contradict this estimate on its own small length scale.

## 2. Eliminate all terms linear in angular fluctuations

Write $a,b$ for the angular averages of $A,B$, and $`F=(\xi,T)=(A-a,B-b)`$ for the zero-average parts. The mean metric is Lorentzian for sufficiently close solutions. Use $`\nabla`$, $`\mathrm{div}`$ and raising of base indices for $b$. Write
```math
V=\nabla a,\quad s=b(V,V),\quad
\phi=\tfrac12\mathrm{tr}_b\nabla^2 a,\quad
t=\mathrm{tr}_b T,\quad \Delta=\partial_x^2+\partial_y^2 .
```

For clarity let $`M_j(z)`$ be the supremum over the angular torus of the absolute values of all coordinate derivatives of $F$ of total order at most $j$ at base point $z$, including order zero about the chosen mean. The error notation $`\mathcal E_{m,d}`$ means a bound by a fixed constant times $`Q_{j+d}(z)`$ for every derivative of order $`0\le j\le m`$ at that base point, where
```math
Q_k=\sum_{i+l\le k}M_i M_l.
```
Constants are uniform in a small $C^{7}$ neighborhood. We use derivative bounds only up to $`m+d\le 5`$.

Taylor-expand the field equations about their own mean $a,b$. Averaging projects out every linear term, since all coefficients of the linearization are independent of $x,y$. Thus the warped equations for $a,b$ hold up to $`\mathcal E_{m,2}`$. Subtracting the angular average shows that the linearized equations on $`(\xi,T)`$ have the same error bound. This follows directly from Taylor's formula in the metric components and their derivatives through order two. After differentiating $m$ times each remainder still contains at least two fluctuation factors, possibly differentiated. The total number of derivatives on these factors is at most $j+2$ after $j$ differentiations. Indeed the original second derivatives enter linearly with coefficients depending only on the undifferentiated fields, and the remaining derivative terms are at most quadratic in first derivatives. Differentiating coefficients costs at most one derivative per differentiation. This total count is used in the interpolation below. In particular, writing $`K_b`$ for Gaussian curvature and $`L_b=\Lambda-\kappa\gamma/(2a^4)`$, the [warped formulas](mass.md#2-one-integration-constant-and-an-exceptional-product) give
```math
\nabla^2 a=\phi b+\mathcal E_{m,2},\qquad
K_b-L_b=2\phi/a+\mathcal E_{m,2}.
```

**Trace and scale.** The exact setting equation says $`\log\sqrt{-\det B}+\log(\sigma+\gamma/A^2)`$ is independent of the angles. Therefore
```math
\tfrac12 t-\frac{2\gamma}{\sigma a^2+\gamma}\frac{\xi}{a}
=\mathcal E_{m,2}.
```
The angular Einstein equation with its Euclidean trace removed gives
```math
\mathrm{tf}_{ij}\partial_i\partial_j t=\mathcal E_{m,2}.
```
Indeed, for a general orthogonal metric of this form the only terms contributing to the angular trace-free part of Ricci are the trace-free part of
```math
-D_iD_j\log\sqrt{-\det B}
-\tfrac14\mathrm{tr}(B^{-1}\partial_iB\,B^{-1}\partial_j B),
```
where $D$ is the angular connection of $A^2(dx^2+dy^2)$. This follows by the [mixed Christoffel formulas](rigid_base.md#2-a-null-direction-emerges-from-the-equations) together with the angular Christoffel symbols. The intrinsic two-dimensional Ricci is pure trace. See also the [exact angular equation](tests.md#1-the-angular-area-test). At the mean only the first term contributes to first order and it gives $`-\partial_i\partial_jt/2`$.

On the torus both the Laplacian and the trace-free Hessian control the supremum of a mean-zero function by the supremum of the output. Indeed their Fourier symbols on a nonzero frequency $k$ have norm $`|k|^2`$ and $`|k|^2/\sqrt2`$, respectively. Use Cauchy–Schwarz, Parseval and $`\sum_{k\ne0}|k|^{-4}<\infty`$. Apply this also to derivatives, which are still mean-zero. Since the coefficient of $`\xi`$ above is bounded away from zero,
```math
\xi,t=\mathcal E_{m,2}.
```

**Mixed equations.** Any linearized term involving $`\xi,t`$ with at most two derivatives can now be included in $`\mathcal E_{m,4}`$. Thus we need only compute the remaining operators for a trace-free perturbation $T$ at fixed scale. Linearizing the mixed Ricci components gives $`\tfrac12\partial_i(\mathrm{div}T)_A`$ modulo the discarded terms. In detail, for $`P_i=B^{-1}\partial_iB/2`$ and $`w=\log A`$, the exact expression is
```math
\mathrm{Ric}_{Ai}=(\nabla^B_C P_i)^C{}_A-\partial_A\mathrm{tr}P_i-w_{Ai}+w_A\mathrm{tr}P_i ,
```
with $`\nabla^B`$ the connection of the Lorentzian block at fixed angular position. Thus
```math
\mathrm{div}T=\mathcal E_{m,4},\qquad
\nabla_A T_{BC}-\nabla_B T_{AC}=\mathcal E_{m,4}.
```
The first estimate follows by integrating the angular gradient using zero mean. For the second, in dimension two the alternating tensor on the left is determined by its contraction in the last two indices, $`dt-\mathrm{div}T`$. This is the approximate Codazzi identity.

**The other components.** Their remaining linear terms can be seen by holding $a$ fixed and varying only the base metric. In angular Ricci, apart from the angular derivatives of $t$ already treated, the coefficient of $`\delta_{ij}`$ varies as
```math
\delta[-a\Box_b a-s]
=a\langle T,\nabla^2a\rangle+a(\mathrm{div}T-\tfrac12 dt)(V)+T(V,V).
```
The first term reduces to $`a\phi t`$ up to quadratic error. Consequently
```math
T(V,V)=\mathcal E_{m,4}.
```
In base Ricci the angular term linear in $T$ is $`-\Delta T/(2a^2)`$, from $`\partial_i\Gamma^i_{AB}`$. The part without angular derivatives comes from $`K_b b-2\nabla^2 a/a`$. Its trace-free variation after subtracting the matter source is
```math
(K_b-L_b)T_{AB}
 +\frac{V^C}{a}(\nabla_A T_{BC}+\nabla_B T_{AC}-\nabla_C T_{AB})
```
up to base trace and the already controlled terms. By Codazzi the second term equals $`\nabla_V T_{AB}/a`$ to the required order. Its trace is controlled by $dt$. We obtain
```math
\nabla_V T+2\phi T-\frac{\Delta T}{2a}=\mathcal E_{0,4}.
```

Differentiate $T(V,V)$ once in the base. By Codazzi and the Hessian formula,
```math
(\nabla_V T+2\phi T)(V,\cdot)=\mathcal E_{0,5}.
```
Hence $`(\Delta T)(V,\cdot)=\mathcal E_{0,5}`$. For any symmetric trace-free tensor on a Lorentzian two-plane, contraction with $V$ is a two-by-two linear map of determinant $-s$ in an orthonormal frame. Indeed the independent entries of the tensor are its common diagonal and its off-diagonal coefficient. Multiplication by the adjugate controls $s$ times the tensor without division by $s$. The trace $`\Delta t`$ is already controlled. Using the torus Laplacian estimate componentwise gives
```math
\boxed{|s(z)|M_0(z)\le C Q_5(z).}
```
For the exact linearized problem at the original background every quadratic error in this argument is zero. Thus all angular perturbations vanish where $`s_*\ne0`$, hence everywhere by continuity for a nonconstant warped background.

## 3. Ruling out nonlinear fluctuations

At any zero of $`s_*=|da_*|_{b_*}^2`$ some first or second derivative of $`s_*`$ is nonzero. To see this, use the exact warped equations $`ds_*=2\phi_*da_*`$ and
```math
2a_*\phi_*=-s_*-\kappa\sigma-\frac{\kappa\gamma}{2a_*^2}-\Lambda a_*^2.
```
If $`da_*=0`$, then $`\phi_*\ne0`$ by [uniqueness along base geodesics](mass.md#2-one-integration-constant-and-an-exceptional-product), so $`\nabla^2s_*=2\phi_*^2 b_*`$. If $`da_*\ne0`$ and $`\phi_*=0`$ at the zero, then $`\Lambda<0`$ and the derivative of the right-hand side there is $`(\kappa\gamma/a_*^3-2\Lambda a_*)da_*`$, which is nonzero. Thus the Hessian of $`s_*`$ is again nonzero.

Suppose a sequence of exact solutions converges to the background in $C^{7}$ but each has $`M_0>0`$ somewhere in $K$. Suppress the sequence index. Put $`m=\sup_U M_0\to0`$ and $L=m^{-1/14}$. We can choose a point $`z_0`$ with $`A_0=M_0(z_0)>0`$ at which
```math
M_0(z)\le2A_0\quad\text{if } |z-z_0|\le L A_0^{1/7}.
```
Start at the given point of $K$. If this property fails, move to a point in the indicated ball with more than twice the amplitude. The sum of successive radii, including the last, is bounded by $C L m^{1/7}=o(1)$ by geometric growth. Thus the balls stay inside $U$ and the process must terminate. Pass to a subsequence with $`z_0`$ converging to a point of $K$.

Set $`h=A_0^{1/7}`$. On the base ball of radius $2h$ around $`z_0`$, uniformly over all angles, every derivative of $F$ of order $`1\le j\le5`$ is $`o(A_0 h^{-j})`$. Indeed rescale all four chart coordinates by $h$ around any such points, lifting the periodic coordinates, and divide $F$ by $`A_0`$. The rescaled functions are bounded by two on balls of radii tending to infinity, and their seventh derivatives tend uniformly to zero by $C^{7}$ convergence and $`h^{7}=A_0`$. For an elementary bound restrict to a line through the center and evaluate the Taylor polynomial of order six at seven fixed distinct multiples of a fixed $R$ in $[0,R]$. Inverting this fixed rescaled Vandermonde system bounds the $j$-th derivative by $`C_j(R^{-j}+R^{7-j}\sup|D^{7}F_{\rm rescaled}|)`$. Take the sequence limit and then $`R\to\infty`$. Polarization bounds all mixed derivatives.

It follows that on the ball of radius $h$ we have $`M_0\ge A_0/2`$ by the first derivative estimate, while $`Q_5=o(h^9)`$ since $`M_0=O(h^7)`$ and $`M_j=o(h^{7-j})`$ for $`1\le j\le5`$. The boxed estimate implies
```math
\sup_{|z-z_0|\le h}|s(z)|=o(A_0^{2/7})=o(h^2).
```
This is impossible. The mean quantities $s$ converge in $C^2$ to $`s_*`$. The bound forces $`s_*`$ to vanish at the limit point, and first and second directional finite differences with step $h$ force its first two derivatives to vanish there as well. This contradicts the order-of-vanishing result and proves the theorem.

## 4. Even near the exceptional product

The same local rigidity conclusion holds around a constant-radius background if we require $C^{9}$ closeness. Such a background requires $`\Lambda<0`$. This section still requires periodicity on the **full angular torus**. The [local gravitational waves](rigid_base.md#4-what-the-waves-can-hide) are consistent with this conclusion because their nonconstant harmonic profiles do not have that periodicity.

Keep the estimates in section 2. Repeat the selection and rescaling of section 3 using $`h=A_0^{1/9}`$, $L=m^{-1/18}$ and order nine in the interpolation argument. On the base ball of radius $h$ this gives
```math
M_0\ge A_0/2,\qquad M_j=o(h^{9-j})\quad (1\le j\le5),\qquad
|s|=o(h^4).
```
The last estimate uses $`Q_5=o(h^{13})`$. Since the limit has constant radius, $`V,\phi`$ converge uniformly to zero. The mean equations hold up to quadratic errors, so
```math
\begin{aligned}
ds&=2\phi\,da+\mathcal E_{1,2},\\
2a\phi&=-s-\kappa\sigma-\kappa\gamma/(2a^2)-\Lambda a^2+\mathcal E_{1,2},\\
\nabla^2s&=(\kappa\gamma/a^4-2\Lambda-4\phi/a)\,da\otimes da
       +2\phi^2 b+\mathcal E_{0,3}.
\end{aligned}
```
The last line follows by differentiating the first two and using $`\nabla^2 a=\phi b+\mathcal E_{0,2}`$. The coefficient of $`da\otimes da`$ is uniformly positive for large sequence index.

Suppose the coordinate norm of $V$ at the selected center is at least $h$. Of the two null directions of $b$ at that point, one has a coordinate unit representative $l$ with $`|da(l)|\ge c h`$ for a fixed $c>0$, because the null directions form a uniformly conditioned basis near the limiting metric. Follow the affinely parametrized null geodesic of the **mean** metric with that initial tangent. For a fixed small $`c_1>0`$ its segment $`[-c_1h,c_1h]`$ stays in the ball with bounded coordinate velocity, by the uniform Christoffel bounds. Along this geodesic the second derivative of $a$ is $`O(Q_2)`$ by nullness, so the magnitude of its first derivative stays at least $ch/2$. The formula for $`\nabla^2s`$ gives $`s''\ge c_2h^2`$ for some uniform $`c_2>0`$. The centered second difference on this segment is consequently at least $`c_2c_1^2h^4`$, contradicting $`|s|=o(h^4)`$.

Thus the center has $`|V|_{\rm coord}\lt h`$. There $`\nabla_V T=o(h^{9})`$ by the first derivative bound, and $`\phi T=o(h^{9})`$ since $`\phi\to0`$. The uncontracted base equation in section 2 gives $`\Delta T=o(h^{9})`$ uniformly over the angles. The torus inverse then gives $T=o(h^{9})$. Since $`\xi=\mathcal E_{0,2}=o(h^{9})`$ also, this contradicts $`M_0=A_0=h^{9}`$ at the center. This proves the additional assertion.

## 5. A finite-order continuation test without a size restriction

There is a global consequence in this class. Consider **any** smooth exact solution in the orthogonal form of section 1 over a connected base with the same full angular torus. It need not be close to a warped solution. If at one base point the angular fluctuations $F$ and all their base derivatives through order nine vanish on the whole torus, then the metric is warped throughout the connected patch. In particular an open region of exact translation symmetry cannot end inside a regular product chart of this kind.

The set of points with these vanishing derivatives is closed. This definition uses the fixed product decomposition. Under changes of base coordinates alone the vanishing through a specified order is invariant. To prove openness fix a point $`z_*`$ of that set. The mean base metric is Lorentzian there, hence also in a neighborhood. The estimates in section 2 hold in this neighborhood with fixed constants. Their derivation used local smooth bounds, invertibility and Taylor expansion about the angular means, which are valid here. The vanishing also applies to all mixed derivatives of total order through nine, since the base derivatives vanish identically in the angles.

Suppose there are points $`z_n\to z_*`$ with $`M_0(z_n)>0`$. Write $`r_n=|z_n-z_*|`$ and take $`m_n`$ to be the supremum of $`M_0`$ over the ball of radius $`2r_n`$ about $`z_*`$. By Taylor's theorem and compactness of the torus, $`m_n=o(r_n^{9})`$ and the supremum of all order-nine derivatives of $F$ on these balls tends to zero. Choose $`L_n\to\infty`$ slowly enough that $`L_n m_n^{1/9}=o(r_n)`$. Starting at $`z_n`$, apply the selection in section 3 with these $`L_n`$ and exponent $1/9$. All balls stay within radius $`2r_n`$. The same interpolation gives the section 4 estimates at the selected centers and on their balls of radii $`h=A_0^{1/9}`$.

In particular $`|s|=o(h^4)`$ there, so $`s,ds,\nabla^2s`$ all vanish at $`z_*`$ by the finite difference argument. The mean identities of section 4 hold exactly at this point since the fluctuation derivatives vanish. If $`da\ne0`$, then $ds=0$ gives $`\phi=0`$ and the angular equation gives $`\Lambda<0`$. But then the Hessian formula makes $`\nabla^2s\ne0`$. Hence $da=0$, and the same Hessian formula now forces $`\phi=0`$, again implying $`\Lambda<0`$. These are precisely the pointwise conditions used in section 4. By continuity $`V,\phi`$ tend uniformly to zero on the shrinking balls, and the coefficient of $`da\otimes da`$ stays positive. Applying the null-geodesic and uncontracted base estimates of section 4 gives the same contradiction. Thus $F$ vanishes in a neighborhood of $`z_*`$. This proves openness and hence the continuation claim.

The [Taylor coefficient argument](one.md) now allows one to drop the derivative hypotheses entirely in this same class.

The pointwise condition above includes a whole torus and several derivatives of the metric. It is stronger than observing a single worldline. A pulse that changes the two angular scale factors differently, as in [the remote experiment](remote.md), leaves the stipulated metric class and is consistent with this theorem.

Seven and nine are sufficient orders for the two neighborhood statements. We make no minimal regularity claim. Run `python3 -I -B metric/check_near.py` for the [local algebra checks](check_near.py) and [output](near_results.txt). The torus and small-scale arguments are analytical.
