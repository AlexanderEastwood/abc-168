# A local test of whether a real spacetime can carry the signal

Start at a point where the curvature wedge matrix is scalar and nonzero. Measure how the **imaginary part of its normalized squared spread** grows along a spatial direction. In the one-parameter family left by the [wave test](nullscore.md), a nonzero second derivative of that imaginary part on a real vacuum solution singles out the Einstein member. This uses a spatial variation of the field instead of changing the brightness of detector modes. We give real Einstein initial data realizing the distinction. The [two-wave test](wavepair.md) uses waves that each competitor also admits individually.

The input is the [metric reality condition of Krasnov and Mitsou, equation (5.66)](https://arxiv.org/pdf/2012.05706#page=29). Their identity expresses a restriction on evolution, beyond checking reality at one instant. Here we extract a scalar readout and an explicit local example. We do not need a general claim about how many solutions survive the reality conditions.

## 1. What to measure

Use the analytic branch and Hessian normalization in [the wave calculation](nullscore.md#3-three-directions-make-the-gradient-surface-flat-in-invariant-coordinates). Its remaining candidate actions have gradient $`P=f_X`$ subject to

```math
 \Phi(P)=\mathrm{tr}P-\sigma_2(P)+c\det P=0,\qquad
 \Delta=4c-3.
```

Here $`\sigma_2`$ is the second elementary symmetric polynomial and $c$ is real. Require the source-free holomorphic stationary equations, a nondegenerate curvature triple and the real Lorentzian metric of the minimal polynomial formulation on a neighborhood. This specifies which metric is taken to be physical, including its volume. The choice matters.

Let $X$ be the matrix of curvature wedge products divided by a common nonzero volume factor. Work near a nonzero scalar matrix on the normalized branch. Define

```math
 U=\frac{3X}{\mathrm{tr}X}-I,\qquad
 C=\mathrm{tr}(U^2)=9\frac{\mathrm{tr}(X^2)}{(\mathrm{tr}X)^2}-3 .
```

The square is bilinear and can be complex. Both expressions ignore any common factor in $X$. The test requires $U=0$ at the central event. Equal eigenvalues alone would allow nontrivial Jordan blocks. At this event $C=dC=0$.

**Selection test.** For any two orthogonal unit spatial tangents $v,w$ at that event,

```math
 \boxed{\Delta\,\mathrm{Im}\big[\nabla^2 C(v,v)-\nabla^2 C(w,w)\big]=0.}
```

Thus even one real solution with a nonzero imaginary difference forces $c=3/4$. By [local uniqueness](nullscore.md#4-one-cubic-coefficient-fixes-the-remaining-parameter) this fixes the square-root action up to the original normalization and topological term. A zero difference alone selects nothing. Constant curvature gives zero in every member.

For ideal measurements use the [complex spinor readout](complexloops.md#3-from-one-number-to-a-bilinear-form) to recover $`G=L^{\mathsf T}L`$, where $L$ is the three-by-six curvature matrix and $J$ represents the wedge pairing. With $W=JG$ one can use $W$ in place of $X$ in the **trace formula** for $C$ since $X$ is proportional to $`LJL^{\mathsf T}`$. The central check is

```math
 W^2=(\mathrm{tr}W/3)W,\qquad \mathrm{tr}W\ne0 .
```

Indeed $`W^2=JL^{\mathsf T}(LJL^{\mathsf T})L`$ and the two outside factors have rank three. This tests the full scalar condition without diagonalizing. Since $dC=0$, twice the difference of $C$ sampled a parameter distance $s$ along the two directions, divided by $s^2$, converges to the Hessian difference on any two smooth curves with those initial tangents. There is no need to align internal frames at different points. The measurements require the phase convention, full complex readings and a real spatial calibration. Inferring a second derivative by this limit requires readout errors $o(s^2)$ in $C$. This is a criterion on ideal data.

## 2. Why a real metric imposes the test

To apply the published equations, set $`\psi=(P-2I)^{-1}`$, with entries $`\psi^{ij}`$ in the notation of Krasnov and Mitsou. The change subtracts a topological trace term. A common sign or real scale in the action leaves the vacuum equations unchanged. Indeed the action can be written on the constraint surface as $`\mathrm{tr}(PX)`$ by homogeneity. Varying $P$ tangentially there makes $X$ normal to the surface and locally recovers the gradient law. Replacing $P$ by $`2I+\psi^{-1}`$ therefore gives their [first-order form, equations (2.10)–(2.14)](https://arxiv.org/pdf/2012.05706#page=6), with a rescaled scalar multiplier. More explicitly, define

```math
 \widetilde H=\det(\psi)\Phi(2I+\psi^{-1}),\qquad
 H=\frac{\widetilde H}{\det(\partial_\psi\widetilde H)},\qquad
 M=\partial_\psi H.
```

Use the normalization of [equations (4.15)–(4.20)](https://arxiv.org/pdf/2012.05706#page=12). The coefficients of $`\widetilde H`$ in the order $`1,\mathrm{tr}\psi,\sigma_2(\psi),\det\psi`$ are $(c,2c-1,4c-3,8c-6)$. At $U=0$ one has

```math
 P=0,\quad \psi=-I/2,\quad \partial_\psi\widetilde H=I/2,\quad
 M=4I,\qquad D\psi=-\tfrac14 dU .
```

Here $D$ is the internal covariant derivative. The last equality follows because $dP=dU$ at isotropy by the Hessian normalization and homogeneity, and the connection commutes with a scalar matrix.

Equation (5.66) states that the imaginary part of the following tensor vanishes, with scalar potential $V$.

```math
 \frac{\Delta}{4}M_{ik}M_{jl}(D_\mu\psi^{ij})(D_\nu\psi^{kl})+g_{\mu\nu}V.
```

Subtract its values on $v,v$ and $w,w$. The metric term cancels. The first contraction at the center is $`\Delta\,\mathrm{tr}[(d_v U)^2]/4`$ on $v,v$, and $`\nabla^2 C(v,v)=2\,\mathrm{tr}[(d_v U)^2]`$. This proves the selection test. Equivalently the imaginary Hessian must be a multiple of the metric there for any $`\Delta\ne0`$.

**Near an isotropic event.** If $`\Delta\ne0`$, there is a local bound

```math
 \left|\mathrm{Im}\big[\nabla^2 C(v,v)-\nabla^2 C(w,w)\big]\right|
 \le K\|U\|\big(\|DU\|^2+\|D^2U\|\big).
```

Use component norms in fixed laboratory frames, including the indicated spacelike axes, with the combined spacetime and internal derivative in the last term. Indeed the potential cancels exactly and we can divide the imaginary equation by the nonzero real $`\Delta`$. Analyticity gives $`M=4I+O(\|U\|)`$ and $`D\psi=-DU/4+O(\|U\|\|DU\|)`$ by equivariance. This bounds the difference between the two first-derivative contractions and those at isotropy by $`O(\|U\|\|DU\|^2)`$. Differentiating $C$ twice adds terms $`2\,\mathrm{tr}(U D^2U)`$ with size $`O(\|U\|\|D^2U\|)`$. The constant is locally uniform on compact ranges of $c$ with a common regular neighborhood, by the analytic implicit function theorem. It is not a universal error bar and the derivative bounds are additional inputs.

The obstruction is quadratic in first derivatives. If an entire family of real solutions tends smoothly to a scalar background, write $`U=\epsilon U_1+O(\epsilon^2)`$ in first derivatives as well as values. Even if exact isotropy at the event holds only in the limit, an event with $`U_1=0`$ there gives the same test for $`\mathrm{tr}(U_1^2)`$ by taking the coefficient at order $`\epsilon^2`$. Use equal-length orthogonal tangents for each metric and take a smooth limit. In this argument the Hessian of $`\mathrm{tr}(U_1^2)`$ uses the limiting smooth first variation. Second-order corrections to the fields cannot remove the obstruction.

**One direction already suffices.** In this normalization the potential $V$ is real at the center. From [equation (4.20)](https://arxiv.org/pdf/2012.05706#page=12),

```math
 (\lambda_E,\lambda_S,\lambda_B)=(1-c,3-4c,3-4c).
```

Substitute $`\psi=-I/2`$, with invariants $(-3/2,3/4,-1/8)$, into the final fraction of [equation (4.57)](https://arxiv.org/pdf/2012.05706#page=16). The numerator before the overall minus sign is $-3/8$ and the denominator is $1/8$. Thus $V=3$ for every $c$. The full restriction at the center is

```math
 \boxed{\Delta\,\mathrm{Im}\nabla^2 C=0.}
```

It also holds for the first-variation test at an event with $`U_1=0`$. Indeed $V$ is analytic and invariant near that center, so its derivative in a traceless direction vanishes by rotation symmetry. At this particular event $`U=O(\epsilon^2)`$, hence $`V=3+O(\epsilon^4)`$. Reality of the metric removes the constant term in the imaginary equation.

This condition by itself cannot rule out every competing solution. On the [real homogeneous examples](onshell.md#check-against-the-minimal-polynomial-normalization) the entire spatial signal vanishes. It is the availability of a particular inhomogeneous signal that would select the law.

## 3. An explicit family realizing a nonzero reading

To show this extra requirement is consistent, construct actual local Einstein solutions on the $c=3/4$ branch. This uses the Einstein equations for the example only. In units with cosmological constant three, take the following spatial metric $q$ and extrinsic curvature $K$ with expanding sign on a small box.

```math
 q=a^2dx^2+b^2dy^2+dz^2,\qquad
 K=q+w(dx\otimes dy+dy\otimes dx),
```

```math
 a=e^{u+v},\quad b=e^{u-v},\quad
 v=\alpha z^3/6,\quad w=\beta z^2/2,\quad
 u''=-\tfrac32(u')^2-\tfrac12(v')^2-\tfrac12 e^{-4u}w^2,
 \qquad u(0)=u'(0)=0.
```

The functions $v,w$ here are profiles, independent of the earlier tangent notation. The equation has a local real analytic solution with $u=O(z^6)$. The trace of $K$ is three. The off-diagonal part is divergence free since only the $xy$ components occur, the metric is diagonal and all coefficients depend just on $z$. The spatial scalar curvature and squared norm are

```math
 R(q)=-2(a''/a+b''/b+a'b'/(ab))=-4u''-6(u')^2-2(v')^2,
 \quad |K|^2=3+2e^{-4u}w^2.
```

Thus $`R(q)+9-|K|^2=6`$ and the vacuum constraints hold. For clarity, in Gaussian time solve $`\dot q=2K`$ and

```math
 \dot K=3q-\mathrm{Ric}(q)-(\mathrm{tr}_q K)K+2Kq^{-1}K.
```

After substitution this is an analytic system solved for the second time derivatives of $q$, so [Cauchy–Kowalevski in this fixed gauge](https://arxiv.org/pdf/1410.3490#page=4) supplies a local solution. These are the spatial equations $`\mathrm{Ric}(g)_{ij}=3q_{ij}`$ for $g=-dt^2+q(t)$. The remaining equations propagate by contracted Bianchi. In detail, for $`Z=\mathrm{Ein}(g)+3g`$ the spatial equations give $`Z_{ij}=q_{ij}Z_{00}`$. Thus $`\nabla^\mu Z_{\mu\nu}=0`$ is a homogeneous linear first-order system solved for the time derivatives of $`Z_{0\nu}`$ with zero analytic initial data. Analytic uniqueness gives $Z=0$.

For the [chiral Einstein connection](https://arxiv.org/pdf/2012.05706#page=30), use the spatial coframe $`(a\,dx,b\,dy,dz)`$ and the orientation $xyz$. The spatial connection is the dualized Levi-Civita connection plus $iK$ in this frame. Its three components are

```math
 A^1=i a\,dx+(-b'+iw/a)\,dy,\qquad
 A^2=(a'+iw/b)\,dx+i b\,dy,\qquad
 A^3=i\,dz .
```

The Einstein curvature is chiral, as follows from vanishing of the trace-free Ricci block of the curvature operator. Thus the coefficients $N$ of the spatial curvature in the ordered orthonormal spatial bivectors $23,31,12$ determine the full two-forms. In an orthonormal spacetime coframe let $`\Sigma_i=-i e^0\wedge e^i+e^j\wedge e^k`$ in cyclic order. Then $`F=N\Sigma`$, with $N$ symmetric and $`\mathrm{tr}N=-3`$ by the Einstein curvature decomposition in these units.

To check the branch, $X$ is proportional to $`NN^{\mathsf T}`$. Divide wedges by $-2i$ times the metric volume, giving $X=N^2$. This overall sign convention agrees with [the phase clock](phaseaction.md#1-two-candidate-clocks) and leaves $U$ unchanged. Near $N=-I$ take $`\sqrt X=-N`$. The gradient of the normalized square-root law gives $P-2I=2N^{-1}$, so $`\psi=N/2`$ and $`\psi^{-1}F=2\Sigma`$ is covariantly closed. Here $`H=6+4\,\mathrm{tr}\psi=0`$ and $M=4I$. In particular these fields use a real metric with the required normalization.

On the central plane $z=0$ the frame is the identity with zero spatial first derivatives. Computing $`F^i=dA^i+A^j\wedge A^k`$ cyclically gives

```math
 N=-I,\qquad
 \partial_z N=(\alpha+i\beta)\,\mathrm{diag}(-1,1,0),\qquad
 \partial_x N=0.
```

Indeed the derivatives of the two diagonal entries come from $b'''-i w''$ and $a'''+i w''$ respectively. The product terms have zero first derivatives there. The common volume factor cancels in $U$, so $`\partial_z U=-2\partial_z N`$. The unit spatial directions $z$ and $x$ therefore give

```math
 \mathrm{Im}\big[\nabla^2 C(\partial_z,\partial_z)-
 \nabla^2 C(\partial_x,\partial_x)\big]=32\alpha\beta .
```

Changing handedness reverses the sign without affecting the test. Each profile alone misses the distinction. Both together can give a nonzero result even with arbitrarily small amplitudes. The exact family and its first variation thus give the two versions of the test above.

**A formulation in terms of combining weak disturbances.** Put $`T=\mathrm{diag}(1,-1,0)`$. At the same scalar background event, suppose the realizable first variations with $`U_1=0`$ include two preparations whose respective pairs $`(D_z U_1,D_x U_1)`$ are $(2T,0)$ and $(2iT,0)$ in a common frame. Require that their sum at the level of these derivatives is also tangent to a family of exact real solutions. The two separate readings vanish but their sum as a perturbation gives the imaginary Hessian difference $32$. Thus closure under this particular superposition forces $`\Delta=0`$ without a detector contrast postulate. The analytic example has exactly these first variations upon turning on $`\alpha`$ and $`\beta`$ separately. This asks for realizable disturbances. Formal solutions of a linearized equation alone would not justify the closure requirement.

**Scope.** The example uses the [reconstructed metric reality prescription](https://arxiv.org/pdf/2012.05706#page=31). An extra condition fixing the phase of the trace of the curvature wedge matrix on a neighborhood would **exclude** this particular test in Einstein gravity. In the convention where the central $X$ is positive, the reconstructed volume factor is real and

```math
 (\mathrm{tr}\sqrt X)^2=\tfrac13\mathrm{tr}X
 \left[9-\tfrac34 C+O(\|U\|^3)\right].
```

If $`\mathrm{tr}X`$ were real throughout, twice differentiating at $U=0$ would force the entire imaginary Hessian of $C$ to vanish. Here we explicitly allow the phase of that trace to vary. A different metric identification, additional matter or a different action family could change the reality argument. The extra physical postulate is that the theory allow this kind of mixed spatial signal. The wave count alone does not establish it, and no such reading is claimed as observed.

## 4. Measuring the size with real control matrices

Only one direction is needed once the scalar potential is evaluated. Even the orientation of the imaginary axis is unnecessary for the **magnitude**. Keep the [complex spinor filters](complexloops.md) but restrict the auxiliary controls to real matrices in the pairing basis. Prepare one two-level reference in $I/2$. On every trial needing a Pauli $y$ reading, use the projective measurement of

```math
 \sigma_y^{\mathrm{ref}}\otimes\sigma_y^{\mathrm{sample}}
```

and retain the reference. The projectors are real. For the analysis, decompose the initial reference into the equal mixture of the two $`\sigma_y`$ eigenstates. Conditional on one of these eigenstates, the reference is unchanged and all $y$ readings acquire its **same** sign. Ordinary $x,z$ measurements are real already. The data thus have exactly the distribution of a mixture of two entire tomography experiments, related by complex conjugation. The real linear reconstruction of the complex quadratic readings then gives $G$ or $`\bar G`$, up to sampling and short-path errors. Both give the same magnitude for the imaginary part of the statistic below. The sign remains inaccessible under this ambiguity.

For separated groups of readings one can instead supply the real density matrix

```math
 \tfrac12(R_+^{\otimes k}+R_-^{\otimes k}),\qquad R_\pm=(I\pm\sigma_y)/2.
```

Conjugation exchanges the summands. This state can be prepared jointly by real operations using spectral decomposition. It gives unit pair correlations in $y$, impossible for a mixture of products of real local states, each of which gives zero. The reference is thus an additional joint resource in this protocol. The [classical label cost](tourscore.md#4-a-sharing-cost-for-the-three-stations) does not price its preparation. See [McKague, Mosca and Gisin on real simulation](https://arxiv.org/abs/0810.1923) and the [real-state example of Caves, Fuchs and Schack](https://arxiv.org/pdf/quant-ph/0104088#page=21).

**Suppressing off-model noise.** Put $`Z=3W/\mathrm{tr}W`$ and use the statistic

```math
 A(Z)=\mathrm{tr}[(Z^2-Z)^2]
 =\mathrm{tr}(U^2)+2\mathrm{tr}(U^3)+\mathrm{tr}(U^4)
```

for exact readings. The second equality follows by cycling rectangular factors. At the promised scalar center $Z^2=Z$, so the polynomial on the left has zero derivative even for arbitrary errors outside the exact rank-three model. It has the same spatial Hessian there as $C$.

Move a parameter distance $s$ along a curve with initial tangent $v$. Let the error in $W$ be at most $`\delta`$, and normalize the noisy matrix to obtain $`\widehat Z`$. Assume smooth data on a fixed regular patch with trace bounded away from zero. Then $Z^2-Z=O(s)$ and the normalization is locally Lipschitz. Expanding the square shows that

```math
 \frac{2}{s^2}|\mathrm{Im}\,A(\widehat Z)|
 =|\mathrm{Im}\nabla^2 C(v,v)|+
 O\left(s+\frac{\delta}{s}+\frac{\delta^2}{s^2}\right).
```

In particular $o(s)$ error in $W$ suffices for consistency. The [independent accepted pairing probes](complexloops.md#6-what-precision-costs) give $`\delta=O(h+1/(h^4\sqrt N))`$ at fixed confidence with $N$ copies per setting and path scale $h$. For fixed absolute Hessian tolerance on a bounded smooth family, take sufficiently small $s$ and use $`h=\eta s`$ with sufficiently small fixed $`\eta`$ and $`N=\lceil K s^{-10}\rceil`$ with sufficiently large fixed $K$. This is a sufficient count conditional on successful filters and the scalar-center promise. It omits the cost of locating that center and gives no optimality guarantee.

Run [the exact checks](check_metricreality.py) for the [results](metricreality_results.txt). They verify the local algebra and spatial curvature derivatives. The field identity and the existence argument supply the continuum steps.
