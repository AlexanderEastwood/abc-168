# Can we prepare the waves separately before they meet?

**A sufficient physical assumption is weaker than a differentiable evolution law.** Put three small incoming pulses in mutually disjoint parts of one initial ball. Before they meet the combined fields are exact solutions of every candidate. Suppose arbitrarily weak copies can continue through the overlap with the fields converging smoothly back to the undisturbed background. Then the first curvature responses **must** add there. This uses the equations of the candidates and an estimate for light-speed propagation. We do not assume Einstein's equation for the implication.

In the [analytic class with a prescribed metric scale](waverigidity.md), this continuation principle picks out the Einstein action. The [conformal argument](conformalphase.md) removes the prescription for the scale if we test six suitably chosen profiles. Even a sequence of successful amplitudes for each chosen mixture suffices. Conversely the Einstein member meets this local test. The principle still requires a fixed spacetime region of evolution and control of derivatives. The arithmetic of recording information has not established it.

## 1. An incoming pulse with two independent polarizations

Use the [common exact wave](commonwave.md) with amplitude $t$ and replace its profile by

```math
 H=t[h(u)(x^2-y^2)+2b(u)xy],\qquad
 g=-2\,du\,dr+(r^2+2r H_u)du^2+r^2e^{-2H}(dx^2+dy^2).
```

Here $h,b$ are any two real smooth functions supported in a short interval of retarded time around zero. Both transverse quadratics are harmonic, as required in the [Robinson–Trautman solution, equation (18)](https://arxiv.org/pdf/gr-qc/9907048#page=10). This allows **several profiles of different polarization travelling in the same direction** in a single exact field. These are local pulses. They have no stipulated decay in the transverse coordinates.

For clarity put $D=hh'-bb'$, $J=hb'+bh'$. The metric has $`\mathrm{Ric}=3g`$ and its Weyl tensor has only the following components up to symmetries:

```math
 \begin{aligned}
 C_{uxux}=-C_{uyuy}&=-2rt h'-4rt^2[D(x^2-y^2)+2Jxy],\\
 C_{uxuy}&=-2rt b'-4rt^2[J(x^2-y^2)-2Dxy].
 \end{aligned}
```

These identities follow by substitution, with an [exact symbolic check](check_preparation.py). Thus the same rank-one calculation gives $U^2=0$ and, in that wave's coframe,

```math
 U=3X/\mathrm{tr}X-I,\qquad
 V=\left.\partial_t U\right|_{t=0}=\frac4r(h'-i b')M,
 \quad M=vv^{\mathsf T},\quad v=(1,i,0)^{\mathsf T}.
```

With $`X_{ij}=F_i\wedge F_j/(-2i\nu)`$ for curvature $F$ and a fixed volume $`\nu`$, every normalized spectral gradient $`P=f_X`$ in the [wave theorem](waverigidity.md#1-what-we-assume) satisfies $P=U$ on this nilpotent line. The chiral spin connection solves $`d_A(PF)=0`$ exactly. This verifies the incoming waves in each theory independently of the choice of nonlinear law. Any metric prescription used must admit those waves, as in the theorem.

Take the event $p=(0,1,0,0)$ in $(u,r,x,y)$ coordinates. A smooth cutoff identically one near zero times $u^{j+1}/(j+1)!$ gives zero derivatives of $V$ below order $j$ at $p$ and leading derivative $`4(du)^{\otimes j}\otimes M`$ when used for $h$. Using it for $-b$ gives $i$ times this derivative. We can use $`0\le j\le5`$ or any fixed higher order. This description concerns leading derivatives. Higher ones also involve the coframe and the factor $1/r$. Smooth cutoffs are important here. Nonzero real analytic profiles cannot have compact support inside a connected time interval.

## 2. Exact gluing before contact

Choose background normal coordinates $`(T,\mathbf X)`$ centered at $p$, and rotate the background waves by isometries fixing $p$. For each of the three spatial unit directions $d=+z,-z,+x$ the retarded time satisfies

```math
 u_d=T-d\cdot\mathbf X+O((|T|+|\mathbf X|)^2).
```

Use the slice $`T=-\tau`$, the ball $`|\mathbf X|\le 1.1\tau`$ and profiles supported in $`|u_d|\le0.05\tau`$. Take $`\tau>0`$ sufficiently small and then fix it before sending amplitudes to zero. On this ball the Taylor remainder is less than $`0.05\tau`$. An active pulse requires $`-d\cdot\mathbf X\ge0.9\tau`$. Two distinct active directions would imply

```math
 1.8\tau\le-(d+e)\cdot\mathbf X\le1.1\sqrt{2}\,\tau,
```

which is impossible. By strict separation this works in a collar of the initial ball. It generalizes to any finite list of distinct rays by choosing the radius factor closer to one and making the pulses and Taylor error narrower, since $`|d+e|<2`$ for distinct directions.

Outside its support each wave is precisely de Sitter. Use matching frames there, for example by smoothly orthonormalizing a common background coframe for each perturbed metric. The pulses thus patch with the background into **one exact smooth solution on the collar**, including all local constraints. No superposition of nonlinear solutions in their overlap has been assumed. The change to shared frames does not affect the leading variations after the fixed background rotation because $U$ is zero on the background.

The ball is large enough for a causally closed test. For example use the shrinking balls

```math
 |\mathbf X|\le 1.1\tau-1.05(T+\tau),\qquad -\tau\le T\le0.02\tau .
```

The final radius is $`0.029\tau`$. All metrics sufficiently close to the background on this small region have coordinate light speeds strictly below $1.05$. Thus the side of the region admits no incoming light-speed signals. The region includes a neighborhood of $p$.

For more than three rays the numerical factors must change together. Choose the initial radius $`\rho\tau`$ with $`\rho>1`$ sufficiently close to one and combined pulse width and Taylor error at most $`\epsilon\tau`$ so that $`\rho\max_{d\ne e}|d+e|<2(1-\epsilon)`$. Choose the shrinking speed $s$ with $`1\lt s<\rho`$ and the final time $`\delta\tau`$ with $`0<\delta<\rho/s-1`$. By reducing $`\tau`$ and taking sufficiently small amplitudes, the coordinate light speeds stay below $s$. This keeps a positive final radius and disjoint initial supports for any fixed finite list of distinct rays.

## 3. What continuation is needed

For each fixed mixture, assume there is a sequence of nonzero amplitudes $`t\to0`$ with smooth source-free continuations through this region satisfying the following conditions.

1. The connection $`A_t`$ satisfies $`d_{A_t}(P_t F_t)=0`$ and the curvature triple $`F_t`$ is chiral for a real Lorentzian metric $`g_t`$ as in the model.
2. In compatible coordinates and frames, $`A_t,g_t`$ converge in spacetime $C^{10}$ on the region to the de Sitter connection and metric. No rate is specified. For the propagation step alone a converging real conformal representative suffices.
3. On the initial ball the pullback of $`P_tF_t`$ agrees with the prepared data in the common frame. This holds in particular for extensions of the incoming fields up to a change of coordinates and gauge fixing the initial slice and its internal frame.

These are high regularity assumptions **in spacetime**. There is no differentiability or even a common choice of solutions as functions of amplitude. A local existence result whose lifetime may shrink before the pulses meet would not suffice.

## 4. The equations force the sum

Along each of these solutions consider the internal-vector-valued two-form

```math
 Q_t=\frac{P_tF_t}{t}.
```

Despite the nonlinear origin of its coefficients, it obeys a linear system for the given $`A_t,g_t`$. It is chiral since each $`F_t^i`$ is chiral, and $`d_{A_t}Q_t=0`$. Thus also $`\delta_{A_t,g_t}Q_t=0`$ by Hodge duality, where the codifferential uses the same complex connection and bilinear internal metric. In particular

```math
 L_t Q_t=0,\qquad
 L_t=d_{A_t}\delta_{A_t,g_t}+\delta_{A_t,g_t}d_{A_t}.
```

The principal symbol is scalar times the identity, up to sign the metric quadratic form, by anticommutation of exterior and interior multiplication. This is a normally hyperbolic equation. The curvature of $`A_t`$ only changes lower order terms. For background on these equations see [the differential-form wave operator](https://arxiv.org/pdf/0806.1036#page=40) and [Bär, Ginoux and Pfäffle, section 3.2](https://arxiv.org/pdf/0806.1036#page=91).

Write $`F_0`$ for the background triple and $`V_d`$ for the first variation of each individual pulse, extended alone throughout the region. The intended limiting solution is

```math
 Q_* = \left(\sum_d V_d\right) F_0 .
```

Each summand solves the background linear system by differentiating an individual exact wave at zero, since $`P_0=0`$ and $`dP_I`$ is the identity on traceless increments. On the initial ball the spatial components of $`Q_t`$ converge smoothly to those of $`Q_*`$ by the explicit glued data. The time-space components follow algebraically from chirality. In an orthonormal frame adapted to the slice, the three spatial components uniquely determine a chiral two-form. The equations $`(d_{A_t} Q_t)_{Tij}=0`$ then determine the time derivatives of the spatial components from spatial derivatives and lower order terms. Differentiating the algebraic relation gives the remaining time derivatives. Thus the initial wave data converge at least in $`H^8\times H^7`$.

**Estimate.** For $`W_t=Q_t-Q_*`$ the forcing is $`(L_0-L_t)Q_*`$, tending to zero through seven spacetime derivatives, since coefficients use at most two derivatives of $`g_t`$ and one of $`A_t`$. On the shrinking balls the ordinary wave energy estimate gives

```math
 \sup_T \big(\|W_t\|_{H^8}+\|\partial_T W_t\|_{H^7}\big)
 \le C\left(\|W_t\|_{H^8,\mathrm{init}}+
 \|\partial_T W_t\|_{H^7,\mathrm{init}}+
 \int \|(L_0-L_t)Q_*\|_{H^7}\,dT\right).
```

Indeed divide by the time-time principal coefficient. Commute up to seven spatial derivatives and apply the scalar multiplier $`\partial_T`$ componentwise to real and imaginary parts. The time-time coefficient is now constant, so commutators contain at most one time derivative, within the displayed norms. The spatial energy is uniformly positive near the flat metric, and adding the squared field controls zeroth order terms. The side flux is nonpositive for the energy in the shrinking balls by the strict speed margin, equivalently by continuity of the flat boundary inequality. Bounded coefficient derivatives and Grönwall give a uniform constant. The balls stay bounded away from zero radius for fixed $`\tau`$.

In three spatial dimensions Sobolev embedding gives convergence through five spatial derivatives, also for the first time derivative. Solving the wave equation for $`\partial_T^2 W_t`$ and differentiating successively gives all mixed derivatives of total order at most five. Thus $`Q_t\to Q_*`$ in $C^5$ near the event.

The three independent curvature forms have a smooth local right inverse when written as a three-by-six matrix, for example using their spatial block. Multiplying by it gives $`P_t/t\to\sum V_d`$. The traceless part of $P(I+U)$ has derivative the identity at zero, so it can be inverted locally. We conclude

```math
 \boxed{\quad U_t/t\longrightarrow\sum_d V_d\quad\text{in }C^5\text{ near }p.\quad}
```

This argument does not depend on the choice of the algebraic volume scale. It is specific to covariant closure and chirality. Neither the light cone alone nor mere existence of the individual waves gives the sum.

## 5. Consequences and limitations

The [rigidity proof](waverigidity.md#2-where-the-first-departure-would-enter) only needs the above convergence through two derivatives. For a leading correction $`T_n`$ of order $n$, one has $`T(U_t)/t^n\to T_n(\sum V_d)`$ through those derivatives. The algebraic equation determining the connection correction and the opposite-chirality curvature comparison pass to this limit exactly as before. All eight profiles there can be supplied by the three disjoint incoming caps here. No analytic continuation of a compact pulse is needed.

Consequently a competing law in that class fails continuation for at least one fixed mixture. The failure may involve existence, reality, or regular convergence in the stated gauges. This gives no claim that a specific singularity forms. For the [minimal polynomial pair test](wavepair.md) already the two opposite pulses rotated by $45$ degrees suffice.

**The positive case.** The Einstein member does admit these smooth local developments. Use the [generalized harmonic reduction](https://arxiv.org/pdf/1203.6443#page=35) with background de Sitter and the initial metric and second fundamental form of the glued collar. The cosmological term is algebraic and the contracted Bianchi identity still propagates the constraints. The reduced metric equations are quasilinear wave equations. For precision, write the system for the difference from the background and its first derivatives, using the usual symmetric hyperbolic first-order wave reduction near the flat metric. Extend the small reduced data off the ball with a smooth cutoff in a slightly larger collar, and extend coefficients outside the coordinate patch by cutting off to a constant hyperbolic system preserving the zero solution. The reduced data tend to zero in every fixed high Sobolev norm. The extended principal matrices are smooth compact perturbations of constant symmetric matrices. Constant spatial parts contribute only boundary flux in the energy estimate. By [Brauer and Karp, theorem 1 and remark 3](https://arxiv.org/pdf/1811.05279#page=10) and [their proposition 3 for smooth sources](https://arxiv.org/pdf/1811.05279#page=15), for sufficiently small amplitudes the solutions exist on the fixed short interval and converge in high regularity. Take the index sufficiently high to control the metric and its connection through ten derivatives, using the evolution equations for time derivatives.

Any constraint error outside the ball cannot enter the shrinking region by finite propagation. Inside, harmonic gauge data are chosen with zero gauge constraint, and the Einstein constraints give zero initial normal derivative of that constraint. Its homogeneous wave equation keeps it zero. The initial spatial chiral curvature is fixed by the spatial spin connection and second fundamental form. Chirality fixes the rest in a slice-adapted frame, so the prepared pullback of $PF$ agrees there. This uses the Einstein equations only to verify that this member passes the proposed test.

We have neither built physical wave sources nor shown that nature permits this preparation. The construction is local with free exterior data. It imposes no condition on a complete compact universe, and no claim of stationarity derived from finite records.

Run [the check](check_preparation.py) for the [results](preparation_results.txt). The smooth propagation estimate and nonlinear existence arguments are analytic.
