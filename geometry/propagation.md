# Same initial field, different acceleration

Can a wave of detector settings reproduce a genuine source-free gauge field? Matching a few values at an event is a weak test. Here we match an entire open patch of **initial data**, including the vacuum constraint everywhere on the patch. Even then there are vacuum solutions that **no regular wave-map realization can follow**.

In the examples below the two fields also agree on all first covariant derivatives at the center of the patch. Their electric accelerations differ there. The gap has a fixed formula and can be detected in a scalar that does not depend on a choice of internal frame. The theorem uses special initial data and leaves singular realizations open.

## 1. The field test

Use Minkowski signature $(-+++)$ with time coordinate 0. For a connection $A$ with curvature $F$ write $D$ for its covariant derivative. In these conventions the electric components, spatial divergence of the magnetic field tensor and vacuum residual are

```math
E_i=F_{0i},\qquad L_i=\sum_{j=1}^3 D_j F_{ji},\qquad
J_\nu=D^\mu F_{\mu\nu}.
```

Thus $`J_i=L_i-D_0E_i`$ and Gauss's law is $`J_0=-\sum_i D_i E_i=0`$. Fix a single event on the initial slice. Consider a vacuum field having, there,

```math
E_i=0,\qquad D_jE_i=\lambda F_{ji},\qquad
\lambda\ne 0,\qquad (L_1,L_2,L_3)\ne0. \tag{1}
```

These are special data. The spatial field can be noncommuting. The conditions are covariant under gauge transformations and use a specified inertial observer.

A candidate realization uses a wave map $q$ and a fixed connection on its target, as in the [current calculation](current.md). Let $B$ be the target curvature, $`X_\mu=\partial_\mu q`$ and $`S_{\rho\mu}=\nabla_\rho X_\mu`$. Thus $`F_{\mu\nu}=B(X_\mu,X_\nu)`$ in a common frame, $S$ is symmetric and $`S_{00}=\sum_j S_{jj}`$. Call a realization **regular at the event** when

```math
v\longmapsto\big(B(X_\mu,v)\big)_{\mu=0}^3 \tag{2}
```

is injective. Equivalently no nonzero setting perturbation is invisible in all four contractions. This holds whenever the [three-direction matrix](local.md#2-a-rank-certificate) is invertible on any three directions. Injectivity itself does not depend on a choice of coordinates or frame.

**Theorem.** A source-free field satisfying (1) has no regular wave-map realization on a neighborhood of the event. The obstruction applies to any fixed pullback connection and any smooth wave-map target.

At $E=0$, regularity forces $`X_0=0`$ as shown below. The target dimension can then be at most three times the gauge algebra dimension. The modified five-level example reaches this limit of 36. In the original metric law with $c=0$, the relative scale tangent is always invisible, so this theorem alone gives no obstruction for that law.

More precisely, take a regular detector wave with the same spatial connection and electric field as that vacuum solution on the initial patch, up to a common choice of frame. Suppose $`J_i=0`$ for the detector at the center. Then the following difference is forced there,

```math
\boxed{\ (D_0^2 E_i)_{\rm detector}-(D_0^2 E_i)_{\rm vacuum}=2\lambda L_i.\ } \tag{3}
```

The two models share $F$ and $DF$ there. Spatial derivatives agree by matching the slice. The first electric time derivatives agree by $`J_i=0`$, and the first magnetic time derivatives by Bianchi. These assumptions are realizable in the five-level model with nonzero phase coefficient, as shown below.

## 2. Proof of the obstruction

Since $E=0$, the vector $`X_0`$ is in the kernel of (2). Hence $`X_0=0`$. Differentiating the electric components gives $`D_j E_i=B(S_{j0},X_i)`$. Applying injectivity again to (1) gives

```math
S_{j0}=\lambda X_j,\qquad Z:=S_{00},\qquad D_0E_i=B(Z,X_i)=L_i .
```

At any event with $E=0$, Bianchi and the curvature commutator imply

```math
D_0 J_i-D_i J_0=D^\mu D_\mu E_i .
```

Indeed commute $`D_0,D_i`$ past the contracted derivative. Every commutator contains an electric field and vanishes there. The remaining difference inside the derivative is $`D_0F_{\mu i}-D_iF_{\mu0}=D_\mu F_{0i}`$.

Now evaluate the right side on the wave map. One has $`\nabla^\mu\nabla_\mu X_0=0`$ at this event. Commute the derivatives using symmetry of $S$ and the wave equation. The remaining target-curvature terms contain $`X_0`$. Applying the product rule twice to $`E_i=B(X_0,X_i)`$ therefore leaves just

```math
\begin{aligned}
D^\mu D_\mu E_i
&=2(\nabla^\alpha_{X^\mu} B)(S_{\mu0},X_i)+2B(S^\mu{}_0,S_{\mu i})\\
&=2\lambda\left(\sum_j(\nabla^\alpha_{X_j}B)(X_j,X_i)
 +\sum_j B(X_j,S_{ji})-B(Z,X_i)\right)\\
&=2\lambda\big(J_i-B(Z,X_i)\big).
\end{aligned}
```

Here $`\nabla^\alpha`$ uses the target metric connection on inputs and the target gauge connection on outputs. In the last line the trace of $S$ vanishes in the formula for $`J_i`$. The term with minus sign comes from the time direction and is essential.

An exact vacuum realization would have $J=0$ throughout the neighborhood, forcing $`\lambda L_i=0`$ for all $i$, a contradiction. For a comparison of two evolutions, their spatial second derivatives of $`E_i`$ agree on the initial slice and the vacuum wave operator on $`E_i`$ vanishes at this event. Subtracting gives (3).

**Frame-independent consequence.** Along the central time line, use $`e(t)=-\sum_i\mathrm{tr}(E_i(t)^2)`$ in the unitary blocks. Use temporal gauge for the Taylor calculation. Since $`E_i(0)=0`$ and the shared slope is $`L_i`$,

```math
e_{\rm detector}(t)-e_{\rm vacuum}(t)
=2\lambda\sum_i\|L_i\|^2\, t^3+O(t^4),
\qquad \|L\|^2=-\mathrm{tr}(L^2).
```

This is a squared electric signal in the model. It does not require comparing color axes at later times.

## 3. Explicit vacuum fields passing the initial test

Choose three antisymmetric spatial values $`M_{ij}`$ for $`i\lt j`$, extend by antisymmetry, and choose any three Lie-algebra elements $`L_i`$. In spatial coordinates centered at zero, prescribe

```math
A_i(x)=\tfrac12\sum_j x^j M_{ji}+\tfrac14 |x|^2 L_i .
```

At the center $`A_i=0`$, $`F_{ij}=M_{ij}`$ and $`\sum_j D_j F_{ji}=L_i`$. The linear part gives the desired curl. The quadratic part gives $`(6-2)L_i/4`$ in the divergence of the curl. The commutator and its first derivatives vanish there.

Set $`E_i=\lambda\sum_j x^j M_{ji}`$ for $i=1,2$. Use the same formula for $`E_3`$ on $x^3=0$, then solve

```math
\partial_3 E_3+[A_3,E_3]=-D_1E_1-D_2E_2 .
```

This analytic ordinary differential equation enforces Gauss on the **entire patch** and gives the remaining derivative $`\partial_3 E_3(0)=0`$. In temporal gauge $`A_0=0`$, solve $`\partial_t A_i=E_i`$ and $`\partial_t E_i=L_i(A)`$ by analytic Cauchy evolution, equivalently the second-order equations for $`A_i`$. Gauss persists because $`D^\nu J_\nu=0`$ identically by antisymmetry and the curvature commutator. See [Tao, equations 1–3](https://arxiv.org/pdf/math/0005064#page=2) for the temporal equations and compatibility condition. We use local analytic existence, with no global small-data hypothesis.

For a concrete example take the three [certified magnetic values](local_results.txt), $`\lambda=1`$ and $`L=(0,M_{12},M_{13})`$. The [check](check_propagation.py) gives $`\|[M_{12},M_{13}]\|^2=30720`$ and a cubic coefficient of **1452** in the chosen units. The prescription also allows all 36 real entries of the acceleration difference to vary arbitrarily by varying $L$ at fixed $`M,\lambda`$. Once the spatial connection is fixed on a patch, it already fixes $L$.

## 4. Matching the patch with actual detector waves

We now justify the comparison in (3) for the [modified five-level connection](local.md) with any fixed nonzero phase coefficient. Take **any** analytic spatial connection and analytic electric data obeying Gauss and (1), provided $M$ is in the open set with the regular triple of the [local construction](local.md#3-which-targets-are-included). The certified example above is included. Pick that setting and its three spatial tangents. Denote the invertible stacked map by

```math
T(v)=\big(B(X_i,v)\big)_{i=1}^3.
```

**First fit the spatial Hessian.** Choose $Z$ by $T(Z)=-L$ so that $`B(Z,X_i)=L_i`$. The covariant magnetic derivatives should be the given ones. Write

```math
C_{k;ij}=D_k F_{ij}-(\nabla^\alpha_{X_k} B)(X_i,X_j),\qquad
U_{i;jk}=B(X_i,S_{jk}).
```

The tensor $C$ satisfies the cyclic identity by the two Bianchi identities. We need $`U_{i;jk}-U_{j;ik}=C_{k;ij}`$. A symmetric-in-$`j,k`$ solution is

```math
U_{i;jk}=\frac{C_{j;ik}+C_{k;ij}}{3}.
```

Change only the three diagonal slots $`U_{i;ii}`$ to impose $`\sum_a U_{i;aa}=-L_i`$. This leaves all differences unchanged. Invert $T$ on each symmetric pair to obtain $`S_{jk}`$, with $`\sum_j S_{jj}=Z`$.

**Then fit the whole spatial connection.** In the [successive analytic construction](local.md#4-from-one-point-to-analytic-connections-on-a-neighborhood) use just three spatial axes. Take the free components of $`\partial_k q`$ to be affine functions of $`x^1,\ldots,x^k`$, including the new coordinate. Choose their first derivatives to give the desired second derivatives in local chart coordinates, converting $S$ back to ordinary derivatives. The prescribed Hessian satisfies the differentiated curvature equations by the preceding calculation, including the frame terms through the covariant derivatives.

For clarity, at each new axis $k$ first differentiate the solved system in earlier directions. The earlier Hessians are known from the previous slice. The invertible minor now forces the specified mixed derivatives $`\partial_j\partial_k q`$, $`j\lt k`$. Differentiating in direction $k$ then fixes the remaining $`\partial_k^2 q`$ using those mixed derivatives and the chosen free slots. First derivatives of the frame are already fixed by equality of the connections. This proves the spatial lift can attain the chosen Hessian while matching $`A_i`$ on a patch.

**Finally fit the electric field.** In the common frame solve $`T(X_0)=-E`$ pointwise on the slice. This is analytic after shrinking the patch since $T$ stays invertible. Evolve the settings with their wave-map equation. At the center $`X_0=0`$ and $`S_{00}=Z`$ by construction, so $`J_i=0`$ there. The time-dependent frame can be put in temporal gauge while keeping its initial value.

Thus the regular detector can start with all the same gauge data as the vacuum, pass the vacuum equation at the center and still predict a different acceleration. The obstruction is specific to the wave dynamics and regularity. A singular choice, different setting equations or backreaction could change the conclusion. This proof does not claim that a generic vacuum field fails to have a lift.

## 5. A small independent check

For a separate two-scalar example take the flat target with connection $`u\,dv`$ in one commuting generator. Choose the waves

```math
u=x(1+\lambda t),\qquad
v=y(1+\lambda t)+\tfrac12(y^2+t^2)+\tfrac12\lambda t x^2+\tfrac16\lambda t^3 .
```

Both have zero wave operator. Compute $`F=du\wedge dv`$. Initially $`F_{xy}=1+y`$, $`E_x=-\lambda(y+x^2/2)`$ and $`E_y=\lambda x(1+y)`$. The divergence vanishes on the slice. At the origin $`L_x=-1`$ and the central detector signal is $`E_x(t)=-(1+\lambda t)(t+\lambda t^2/2)`$. Its acceleration is $`-3\lambda`$. Maxwell evolution gives the spatial Laplacian of the initial electric field, hence $`-\lambda`$. The gap is $`-2\lambda`$, exactly (3).

The [ray test](rays.md) uses the same matched initial data to distinguish instantaneous polarization counts from actual transport. It also proves that [any singular realization with at most 36 settings](rays.md#a-limit-even-for-singular-realizations) would lose at least one instantaneous polarization in almost every direction.

Run **python3 geometry/check_propagation.py** for the [exact checks](propagation_results.txt).
