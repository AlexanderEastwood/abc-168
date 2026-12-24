# Testing the vacuum equation without choosing a time orientation

In a stationary spacetime with three spatial dimensions, the clock averages in the [triangle experiment](optical.md) determine whether every component of a proposed vacuum equation vanishes. Here is a local calculation that works even where the rotation field passes through zero. Reversing time changes the sign of the mixed time-space equations, so we recover their **outer product**.

There is a dimensional caveat. With five spatial dimensions identical averaged clock readings **through cubic order** can give a vanishing mixed equation in one model and a nonzero one in another. We show how a higher-order observation helps and what remains unresolved.

## 1. Inputs and residuals

Assume the [smooth stationary model](optical.md#3-the-stationary-geometry-assumption) with $`n\ge2`$ spatial dimensions and dense, exact, clock-weighted averages on labelled sites. Write

```math
 g=N^2[-(dt-\beta)^2+a],\quad u=\log N,\quad
 \Omega=d\beta,\quad K_{ij}=\Omega_{ik}\Omega_j{}^k,\quad q=\mathrm{tr}_a K.
```

Here $`\log`$ is natural. Use $`R(X,Z)=[\nabla_X,\nabla_Z]-\nabla_{[X,Z]}`$, so the round sphere has positive Ricci curvature. The [first and third order terms](optical.md#4-what-survived-averaging) give $a,K$, and starting the same circuit at different sites gives $N$ after fixing time units. In particular the entire tidal matrix in [the earlier formula](optical.md#6-a-gravity-test-from-the-averages-alone) is available in every dimension. All derivatives, traces and norms below use $a$ unless specified, and $`\Delta=\nabla^i\nabla_i`$. A two-form's squared array norm counts both orders of every pair, so $`|\Omega|^2=q`$.

Fix an Einstein constant $`\lambda`$. In spacetime dimension $n+1$, the convention $`G+\Lambda g=0`$ corresponds to $`\lambda=2\Lambda/(n-1)`$. Set

```math
 J_i=\nabla^j\Omega_{ij},\quad
 H_i=J_i+(n-1)\Omega_{ij}\nabla^j u,\quad
 L=\Delta u+(n-1)|du|^2+\lambda N^2.
```

Use $`T=\partial_t`$ and horizontal lifts $`X^h=X+\beta(X)T`$ of an $a$-orthonormal frame. In these vectors, **before** dividing each by $N$, the residual $`\mathrm{Ric}_g-\lambda g`$ has blocks

```math
 \boxed{A=q/4+L,\qquad C_i=H_i/2,\qquad
 D=\mathrm{Ric}_a+K/2-(n-1)(\nabla^2u-du\otimes du)-La.}
```

These are the [stationary Ricci equations of Chen, (2.13)–(2.14)](https://arxiv.org/pdf/1606.00543#page=7) in optical variables. In that paper's notation substitute the horizontal metric $N^2a$, lapse $N$ and connection form $`-\beta`$. To check the signs directly, set $`g_0=N^{-2}g`$. The horizontal bracket gains $`\Omega(X,Z)T`$. The Koszul formula gives

```math
 \nabla^0_{X^h} Z^h=(\nabla_X Z)^h+\tfrac12\Omega(X,Z)T,\quad
 \nabla^0_{X^h} T=\nabla^0_T X^h=\tfrac12(\Omega(X,\cdot)^\sharp)^h,\quad
 \nabla_T^0 T=0.
```

Tracing curvature yields $`(q/4,J/2,\mathrm{Ric}_a+K/2)`$. Conformal rescaling subtracts $`(n-1)(\nabla_0^2u-du\otimes du)+(\Delta u+(n-1)|du|^2)g_0`$. The mixed Hessian entry is $`-\Omega(X,\nabla u)/2`$, giving the displayed blocks.

A nonnegative test is

```math
 \mathcal V=N^{-4}(A^2+2|C|^2+|D|^2).
```

It vanishes exactly at points satisfying the proposed equation. A useful consistency check is that $A=0$ alone fixes the **only possible** constant $`\lambda=-(q/4+\Delta u+(n-1)|du|^2)/N^2`$ pointwise. A spatially varying candidate rules out every constant. These tests assume stationarity, the light propagation rule and proper clocks. They do not explain why a particular field equation should hold.

### A global test requiring no higher-order data

Let the connected spatial manifold be compact without boundary, with a global stationary time coordinate and globally defined $`\beta`$. In **any** dimension covered here, the proposed vacuum equation holds everywhere exactly when

```math
 K=0,\qquad N=\mathrm{constant},\qquad \lambda=0,\qquad \mathrm{Ric}_a=0 .
```

There is even an observable lower bound on the size of the mixed residual. Use $w=N^{n-1}$, with integrals taken in the volume measure of $a$. Since $`wH_i=\nabla^j(w\Omega_{ij})`$, integration by parts gives

```math
 \tfrac12\int wq=\int w\langle\beta,H\rangle
 \le 2\int w|C|,\qquad
 \boxed{\sup |C|\ge\frac{\int wq}{4\int w}.}
```

The bound uses $`|\beta|_a<1`$ and involves only averaged timing data on its right. Thus any detected bending somewhere rules out an everywhere-vacuum solution on this compact model for every $`\lambda`$. When $C=0$ identically we have $K=0$. The time equation then becomes $`\Delta w=-(n-1)\lambda N^2 w`$. Integrating gives $`\lambda=0`$, and harmonicity on a compact connected space makes $w$ constant. The spatial equation now forces $`\mathrm{Ric}_a=0`$. The converse follows immediately. In three spatial dimensions the resulting space is locally flat. A closed one-form can still have nonzero periods around noncontractible loops.

The compactness and global splitting are essential to the integral argument. A boundary can carry a flux term. For a different rigidity theorem under geodesic completeness hypotheses see [Chen, Theorem 1.1](https://arxiv.org/pdf/1606.00543#page=1). No priority claim is made here.

## 2. Three spatial dimensions, including zeros

In a local oriented orthonormal frame let $`\Omega_{ij}=\varepsilon_{ijk}b_k`$. The data give

```math
 bb^{\mathsf T}=\tfrac12 q I-K,\qquad
 P_{ij,kl}=\Omega_{ij}\Omega_{kl}
 =\varepsilon_{ijr}\varepsilon_{kls}(\tfrac12 q\delta_{rs}-K_{rs}).
```

Orientation cancels. View $P$ as the outer product of the array $`w=(\Omega_{ij})`$ with itself. In normal frames all calculations below are pointwise. For a nonzero vector $w$ and any $`M=w z^{\mathsf T}+z w^{\mathsf T}`$, define

```math
 B(w,M)=\frac{Mw}{|w|^2}-\frac{w^{\mathsf T}Mw}{2|w|^4}w=z.
```

* If $`P\ne0`$, take either square root vector $w$ and set $`\nabla_i w=B(w,\nabla_i P)`$.
* If $P=0$, set $w=0$. Then $`\nabla_i\nabla_jP=w_i w_j^{\mathsf T}+w_j w_i^{\mathsf T}`$ with $`w_i=\nabla_i w`$. Find a diagonal block $`\nabla_i\nabla_i P`$ that is nonzero. Factor half of it as $`w_iw_i^{\mathsf T}`$ and recover every $`w_j`$ by $`B(w_i,\nabla_i\nabla_j P)`$. If none exists, all first derivatives vanish.

The two possible choices reverse all recovered arrays together, so $`H\otimes H`$ is fixed. In particular $`|C|^2`$ is known without taking a derivative of a discontinuous choice of sign. The same method works in two dimensions using the single independent entry of $`\Omega`$.

## 3. A projection test in any dimension

Closedness gives the stress identity

```math
 \nabla^i K_{ij}=\tfrac14\nabla_jq-\Omega_{jk}J^k .
```

Indeed contraction of $`d\Omega=0`$ with $`\Omega^{ik}`$ gives $`\Omega^{ik}\nabla_i\Omega_{jk}=\nabla_jq/4`$. Consequently

```math
 h=\tfrac14 dq-\mathrm{div}K-(n-1)K(\nabla u,\cdot)=\Omega H,\quad
 4|C|^2\ge h^{\mathsf T}K^+h ,
```

where $K^+$ inverts the positive eigenvalues and vanishes on the kernel. The right side is exactly the squared norm of the projection of $H$ onto the range of $`\Omega`$. This follows by putting a real skew matrix into two-dimensional blocks. Thus the scalar test is complete at full rank.

At the opposite extreme, wherever $K=0$ one has the exact identity

```math
 \boxed{4|C|^2=\mathrm{div}\,\mathrm{div}K-\tfrac14\Delta q.}
```

Take one more divergence in the stress identity. The term involving $`\Omega\nabla J`$ vanishes there, and $H=J$. No constant-rank neighborhood is needed. For rank two on an open set, one can also use $`P_{ij,kl}=2(K_{ik}K_{jl}-K_{il}K_{jk})/q`$, as seen in a frame of the nonzero two-plane. This gives section 2's reconstruction wherever the rank is two on that set.

**Four spatial dimensions.** These cases already suffice to recover $`|C|^2`$ everywhere in dimension four. On any open set, choose a point of maximal rank there. A nonzero minor remains nonzero nearby, so the rank is locally constant at that point. Rank zero is immediate if all minors vanish. Thus the constant-rank neighborhoods form a dense open set. In four dimensions their only possible ranks are zero, two and four. Extend the recovered scalar by continuity.

Even here the entire field need not follow from all symmetric distances. Take a sufficiently small convex normal neighborhood of the origin in Euclidean four-space with $N=1$ and
```math
 \beta_\pm=(x\,dy-y\,dx\pm(z\,dw-w\,dz))/2 .
```
Use stationary sites near the origin so all relevant arcs are short and minimizing for both choices. In each model $Y^2=-I$. A unit-speed magnetic arc therefore stays in an affine two-plane and has radius one. On its plane the oriented field has absolute strength one. The [circular-segment calculation](optical.md#5-a-solvable-example-and-a-limit) gives the same symmetric distance $`\theta+\sin\theta\cos\theta`$ in both models, with $`\theta=\arcsin(r/2)`$ for Euclidean separation $r$. The straight-chord one-form terms cancel. But $`d\beta_+`$ and $`d\beta_-`$ differ by more than a global sign, so synchronization and time reversal cannot identify them. The spatial reflection $`w\mapsto-w`$ relates the models if one permits relabelling of sites.

## 4. A counterexample to using only the cubic data

Use five spatial coordinates $x,y,z,w,s$ in a small ball. Put

```math
 p=x\,dy-y\,dx,\quad r=z\,dw-w\,dz,\quad
 \eta=ds+(p+r)/2,\quad
 a=dx^2+dy^2+dz^2+dw^2+\eta^2,\quad N=1,
 \qquad \beta_\pm=(p\pm r)/2 .
```

Both one-forms have norm below one near the origin. For either choice $`K=a-\eta^2`$ identically. Yet $`J_+=2\eta`$ and $`J_-=0`$.

Indeed in the dual orthonormal frame the brackets of the first and second, and of the third and fourth, equal minus the fifth vector. The other brackets vanish. With orientation $`dx\wedge dy\wedge dz\wedge dw\wedge\eta`$, one has $`J=*d*\Omega`$ in dimension five, and

```math
 *\Omega_\pm=(dz\wedge dw\pm dx\wedge dy)\wedge\eta,
 \qquad d\eta=dx\wedge dy+dz\wedge dw .
```

Thus even knowing the functions $a,N,K$ with all their derivatives need not determine the mixed equation. Here the two choices differ in the kernel component. This is an ambiguity in one block of the equation. Neither model is asserted to solve the vacuum equation, and their higher-order travel times differ. Adding flat spectator dimensions preserves the obstruction.

## 5. A higher-order test and its geometric limit

Additional information survives in the same averaged travel times. Here the fourth-order coefficient of a squared gradient uses the distance through fifth order. In particular there is a direct formula for $`|C|^2`$ in **any** spatial dimension with conformally flat optical metric $a$. Conformal flatness here concerns the spatial optical metric $a$. No assumption on the rank of the field is needed.

Fix a base point $x$ and an $a$-unit vector $v$. Derivatives with primes below are taken along $`y=\exp_x^a(rv)`$, parallel transporting vectors. Write $`k(r)=K_y(v,v)`$. Define $c(v)$ by the expansion

```math
 1-|d_y S(x,y)|_a^2
 =\tfrac14r^2 k(0)+\tfrac16r^3 k'(0)+r^4 c(v)+O(r^5).
```

Set $`\mathcal D(v)=72(k''(0)/16-c(v))`$, $`\overline{\mathcal D}`$ its mean over the unit sphere, and use $R$ for the curvature of $a$, with $`R_v w=R(w,v)v`$. Define

```math
 \mathcal R=\sum_{ijkl}\Omega_{ij}\Omega_{kl}\langle R(e_i,e_j)e_l,e_k\rangle .
```

Then the measured scalar combination satisfies

```math
 \boxed{4|J|^2-3\mathcal R=
 3\,\mathrm{div}\,\mathrm{div}K-\tfrac32\Delta q
 +6\,\mathrm{Ric}_a:K+n(n+2)\overline{\mathcal D} .}
```

The colon means full contraction. Once $`|J|^2`$ is available,

```math
 4|C|^2=|J|^2+
 2(n-1)\langle\mathrm{div}K-dq/4,du\rangle+
 (n-1)^2K(\nabla u,\nabla u).
```

For $`n\ge3`$ let $`P_a=(\mathrm{Ric}_a-\mathrm{Scal}_a\,a/(2(n-1)))/(n-2)`$ be the Schouten tensor. Substitution of the Ricci and scalar parts of curvature gives $`\mathcal R=4P_a:K`$ plus the contraction of the Weyl tensor with two copies of $`\Omega`$. When the Weyl tensor vanishes the formula closes. Otherwise the magnitude of this last contraction is at most the array norm of Weyl times $q$ by Cauchy–Schwarz. This gives an interval for $`|J|^2`$. We have not established general identifiability from the entire symmetric distance function in dimensions five and above.

### Why the fourth-order coefficient works

Use normal coordinates for $a$ at $x$ and short, unique minimizing arcs as in [the cubic calculation](optical.md#4-what-survived-averaging). Write $f=(d(x,y)-d(y,x))/2$ and $`A_1=d_y f-\beta_y`$. First variation in the endpoint for the two signs of $`\beta`$ gives $`|d_y S\pm A_1|=1`$. Consequently $`A_1`$ is orthogonal to $`d_y S`$ and has squared norm $`1-|d_y S|^2`$.

Use the radial primitive $B$ of $`-\Omega`$,

```math
 B_i(y)=\int_0^1 t\,\Omega_{ij}(ty)y^j\,dt .
```

It annihilates the radial vector, and $`A_1=B+d\psi`$ locally, since $`\beta+B`$ is closed. We claim $`d\psi=O(r^4)`$. The short-distance expansions are smooth in radius and direction down to $r=0$. Indeed for the magnetic unit-speed equation the displacement after time $s$ divided by $s$ equals the initial unit tangent plus $O(s)$ smoothly. The map from $`(s,\text{initial direction})`$ to endpoint polar coordinates therefore has invertible derivative at $s=0$. This justifies differentiating the expansions in polar variables.

The cubic formula gives

```math
 r\nabla S=y-\tfrac1{24}\left[y K_x(y,y)+2r^2 K_x^\sharp y\right]+O(r^4).
```

Here $`K_x^\sharp`$ is the endomorphism obtained by raising one index. With $`(Yv)_i=\Omega_{ij}v^j`$ in the orthonormal frame, $`K_x^\sharp=-Y^2`$. Thus $`B(r\nabla S)=O(r^5)`$ because the leading term $Yy/2$ is perpendicular to $`K_x^\sharp y`$. The equation $`(r\nabla S)\psi=-B(r\nabla S)`$ now gives $`\psi=\mathrm{const}+O(r^5)`$. In polar variables the left operator is $`r\partial_r`$ plus an $O(r^3)$ radial and an $O(r^2)$ angular coefficient. The constant term of $`\psi`$ is independent of direction by continuity, so its coefficients of degrees one through four vanish successively. This proves the claim.

Put $`Z_j=(\nabla_v^j Y)v`$ at $x$ for $j=0,1,2$. In the parallel frame along the radial geodesic, the differential of the exponential at $ty$ is $`I-t^2r^2R_v/6+O(r^3)`$ by the Jacobi equation. Insert this into the integral for $B$, then convert its coordinate covector at $y$ back to the parallel frame by the inverse transpose. This yields

```math
 A_1^\sharp=\tfrac r2 Z_0+\tfrac{r^2}3 Z_1+
 r^3(Z_2/8+R_v Z_0/24)+O(r^4).
```

In particular the curvature coefficient is $-1/24+1/12$. Squaring and using $`k''(0)=2|Z_1|^2+2\langle Z_0,Z_2\rangle`$ gives

```math
 \mathcal D(v)=|Z_1|^2-3\langle R_vYv,Yv\rangle.
```

### Eliminating the derivative norms

Put $`M=|\nabla\Omega|^2`$. The sphere's fourth moment multiplied by $n(n+2)$ is the sum of the three pairwise Kronecker contractions, by rotation invariance and normalization. For $`|Z_1|^2`$ these contractions give $`|J|^2,M,M/2`$, the last by $`d\Omega=0`$. For the curvature term they give $`\mathrm{Ric}_a:K,\mathcal R,\mathcal R/2`$, the last by the first Bianchi identity. Hence

```math
 n(n+2)\overline{\mathcal D}=|J|^2+3M/2-3\,\mathrm{Ric}_a:K-9\mathcal R/2 .
```

Taking one divergence of the stress identity gives $`\mathrm{div}\,\mathrm{div}K=\Delta q/4+|J|^2-\Omega_{ij}\nabla_iJ_j`$. In an orthonormal frame, differentiating $`d\Omega=0`$ and commuting the two derivatives gives

```math
 (dJ)_{ij}=-\Delta\Omega_{ij}
 +\mathrm{Ric}_{ik}\Omega_{kj}+\mathrm{Ric}_{jk}\Omega_{ik}
 -\sum_{kl}\langle R(e_i,e_j)e_l,e_k\rangle\Omega_{kl}.
```

Contract with $`\Omega_{ij}/2`$ to get $`\Omega_{ij}\nabla_iJ_j=-\Delta q/4+M/2+\mathrm{Ric}_a:K-\mathcal R/2`$. Eliminating $M$ proves the boxed formula.

As a check on what the higher-order test adds, return to section 4. For $`v=(e_1+e_3)/\sqrt2`$, the plus field has $`|Z_1|^2=1/4`$ and $`\langle R_vYv,Yv\rangle=-3/4`$, whereas both quantities vanish for the minus field. Thus $`\mathcal D(v)`$ takes values $5/2$ and zero. The symmetric distances distinguish those two examples beyond cubic order.

Run **python3 -I -B metric/check_vacuumtest.py** for [exact algebra checks and two numerical coefficient tests](check_vacuumtest.py) and [results](vacuumtest_results.txt). The identities here concern the assumed metric and possible observational tests. They do not establish a dynamical principle or a priority claim.
