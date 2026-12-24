# A Hopf four-sphere and a test for gravity

The [curvature reconstruction theorem](reconstruction.md) treats a different proposal, in which the measured internal curvature itself determines a candidate spacetime metric. It covers smooth formulas even when they are singular at zero field. The [first-order classification](first_order.md) then allows all the detector settings and their first derivatives as inputs, with a stronger restriction on the source.

**A curved solution exists. The detector by itself has no linear gravitational wave on this solution.** The distinction matters. A sphere can satisfy an Einstein equation even when the variables used to construct it cannot carry a propagating change of its metric.

Take the [five-dimensional joint space](../joint/README.md) from the ABC experiment. A chosen family of measurements gives its settings a round four-dimensional geometry. Two independent changes of scale then let the coarse and fine curvatures concentrate in different places, while their total topological charges still cancel. In this example the local trace sum changes from **zero to 45** at the center in the specified coordinates. That change comes from allowing independent connection fields. Varying the spacetime metric alone has no effect on the original identity, which uses exterior products without a metric.

| Construction | What follows | Added input |
|---|---|---|
| Projector and its natural metric | A positive or degenerate geometry | A family of settings |
| Quaternionic subfamily | A round Einstein four-sphere | A selected four-level subspace, quaternionic structure and radius |
| Two independent instanton scales | A local violation of the trace identity on a solution of Euclidean Einstein–Yang–Mills theory | Independent block connections and the chosen action |
| Independent Lorentzian metric varied without a kinetic term | The minimal positive matter model forces trivial covariant gradients and field strengths | Stationarity with respect to the metric |
| Twelve scalar quantum fluctuations | A possible Einstein–Hilbert term with an adjustable coefficient | Spacetime, a scalar field theory, a regulator and a curvature coupling |

## 1. A Hopf geometry in the five levels

The [dynamical Hopf test](winding.md) uses the same two natural bundle connections at equal scale in the Lorentzian composite theory. It proves that different winding numbers can give indistinguishable gravitational histories over a common time interval.

Select four complex levels, identify them with $`\mathbb H^2`$ and leave the fifth as a spectator. A quaternion is represented by a complex two-by-two matrix with $`\bar q=q^\dagger`$ and $`\mathrm{tr}q=2\mathrm{Re}q`$. Write

```math
q=x^0+x^1 i+x^2 j+x^3 k,\qquad r^2=\bar q q,\qquad s=1+r^2 .
```

Use a single quaternionic line for the coarse band. Its orthogonal quaternionic line and the spectator form the fine band. The columns in the active four levels are

```math
E_2=\frac{1}{\sqrt{s}}\binom{1}{q},
\qquad E_{3a}=\frac{1}{\sqrt{s}}\binom{-\bar q}{1}.
```

The projector $`P=E_2 E_2^\dagger`$ extends over $`q=\infty`$. This family is the quaternionic projective line $`\mathbb H P^1\simeq S^4`$, the base of the Hopf fibration $`S^7\to S^4`$. The projector construction of the basic instanton is classical. See [Landi](https://arxiv.org/abs/math-ph/9812004).

With $`\beta=E_{3a}^\dagger dE_2=dq/s`$, use the positive detector metric $`h_{\mu\nu}=\tfrac12\mathrm{tr}(\partial_\mu P\,\partial_\nu P)=\mathrm{Re}\mathrm{tr}(\beta_\mu^\dagger\beta_\nu)`$. Choose a length $L>0$ and set

```math
g=2 L^2 h=\frac{4 L^2}{(1+r^2)^2}\sum_{\mu=0}^3 (dx^\mu)^2 .
```

These are stereographic coordinates on the round sphere of radius $L$. It follows that $`\mathrm{Ric}=3g/L^2`$ and $R=12/L^2$. These statements also follow by differentiating the conformal factor. There is no time direction. Neither the sphere, its dimension nor $L$ is selected by the ABC moves.

## 2. What changes when each connection gets its own size?

In the original flat ambient model the two active curvatures are

```math
F_{2,1}=\frac{d\bar q\wedge dq}{s^2},\qquad
F_{3,1}=\frac{dq\wedge d\bar q}{s^2}.
```

Keep the same splitting. On each bundle introduce a separate positive scale by pulling the basic connection back along $`q\mapsto q/\lambda`$. In the original local frames take

```math
A_{2,\lambda}=\frac{\mathrm{Im}(\bar q\,dq)}{\lambda^2+r^2},
\qquad
A_{3,\lambda}=\frac{\mathrm{Im}(q\,d\bar q)}{\lambda^2+r^2}.
```

Here $`\mathrm{Im}`$ is the imaginary quaternion part. The spectator connection is zero. The change of frames to the patch at infinity multiplies the coarse column on the right by $`\bar q/r`$ and the active fine column by $-q/r$. These transition functions are unchanged by the dilation, so the formulas define connections on the same bundles for every size. Differentiating and adding $`A\wedge A`$ gives

```math
F_{2,\lambda}=\frac{\lambda^2\,d\bar q\wedge dq}{(\lambda^2+r^2)^2},
\qquad
F_{3,\lambda}=\frac{\lambda^2\,dq\wedge d\bar q}{(\lambda^2+r^2)^2}.
```

A common **ambient** connection on the trivial five-level bundle realizes both of these projected connections. Start with the flat derivative and add the globally defined difference of connections, block by block in the moving splitting,

```math
D=d+(A_{2,a}-A_{2,1})\oplus(A_{3,b}-A_{3,1}) .
```

The added one-form commutes with $P$, so $DP=dP$ as a derivative of the projector. The induced metric is unchanged. The difference is traceless and anti-Hermitian. Both the determinant constraint and inner products survive.

Orient the chart by $`dx^0\wedge dx^1\wedge dx^2\wedge dx^3=d^4x`$. The coarse curvature is anti-self-dual and the fine curvature is self-dual. For example, the $01$ and $23$ components of $`d\bar q\wedge dq`$ are $2i$ and $-2i$. For $`dq\wedge d\bar q`$ they are both $-2i$. The other pairs follow by cyclic permutation. The Hodge star on two-forms is unchanged by a conformal rescaling in four dimensions. Consequently

```math
\mathrm{tr}(F_{2,a}\wedge F_{2,a})+
\mathrm{tr}(F_{3,b}\wedge F_{3,b})
=48\left[
\frac{a^4}{(a^2+r^2)^4}-\frac{b^4}{(b^2+r^2)^4}
\right]d^4x .
```

At $(a,b)=(1,2)$ the density at $q=0$ is $48-3=45$ relative to $d^4x$. Nonvanishing is invariant. The number 45 depends on coordinates and sizes. Each integrated trace divided by $`8\pi^2`$ is respectively $+1$ and $-1$. Indeed $`\int_0^\infty u(1+u)^{-4}du=1/6`$ with $`u=r^2/\lambda^2`$ gives the result in polar coordinates. The combined bundle still has zero total second Chern number. One common dilation keeps the trace sum zero pointwise.

**Symmetry and information.** All operations act within the branch-invariant sector. A joint change of internal frame rotates the projector, the selected Hopf family and the connections together. Parallel transport with these connections is unitary in both bands, so pure states transported along a known path keep their inner products. This gives no extra ability to distinguish unknown input scales using an invariant blank. Ignoring detector outcomes can still erase coherence between the bands. A fixed Hopf family singles out a spectator and a quaternionic structure. Its curvatures span two $`\mathfrak{su}(2)`$ factors of total dimension six. The equations allow the larger block gauge symmetry, while this individual background realizes a smaller holonomy.

## 3. A solution of which equations?

Here is one explicit choice of dynamics. On the sphere use an independent positive metric and independent connections on the two bundles, with traceless combined connection and action

```math
S_E=-\frac{1}{16\pi G_N}\int (R-2\Lambda)\,d{\rm vol}_g
-\sum_{j=2,3}\frac{1}{2e_j^2}\int\mathrm{tr}(F_j\wedge *F_j).
```

Take positive constants $`G_N,e_j^2`$ and $`\Lambda=3/L^2`$. Each block obeys $`D_j *F_j=0`$ by the Bianchi identity and its duality. Each has zero stress separately since

```math
\mathrm{tr}(F_{\mu\rho}F_\nu{}^\rho)
=\tfrac14 g_{\mu\nu}\mathrm{tr}(F_{\rho\sigma}F^{\rho\sigma})
```

for a self-dual or anti-self-dual curvature. The round metric therefore solves the metric equation for every pair of sizes, including unequal sizes. All three field equations hold. This action is for the **projected block fields**. We make no claim that the full ambient derivative $D$ solves an independent five-level Yang–Mills equation. Adding a separate kinetic term for $DP$ also changes the metric equation.

One may substitute $g=2L^2h[P]$ into this action before varying $P$. The displayed configuration remains stationary by the chain rule, since the independent metric and connection variations already vanish there. The converse generally fails. Stationarity on a restricted set of metrics imposes fewer conditions.

## 4. Why this detector has no physical linear metric perturbation

There is a stronger obstruction at this Hopf background. The inclusion of the four-sphere in the detector Grassmannian is **totally geodesic**. Its second fundamental form vanishes. The proof uses two sets of fixed points.

1. The planes lying in the chosen $`\mathbb C^4`$ are a component of the fixed set of the isometry that changes the spectator's sign.
2. Inside that smaller Grassmannian the quaternionic lines are the planes fixed by an antiunitary $J$ with $J^2=-I$.

A geodesic with initial point and tangent fixed by an isometry stays fixed by uniqueness. Both inclusions are therefore totally geodesic.

For a smooth perturbation $`\delta P`$ of this immersion write its tangential part as $dP(X)$ and its normal part as $N$. The induced metric varies by

```math
\delta g=\mathcal L_X g-2\langle N,\mathrm{II}\rangle,
```

where the ambient metric includes the scale $2L^2$ and $`\mathrm{II}`$ is the second fundamental form. This follows by differentiating the pullback and using the orthogonality of $N$ to each tangent. Here the second term vanishes identically. The first is just an infinitesimal change of coordinates. **There are zero physical first-order metric changes from varying this embedding** at fixed radius and fixed ambient metric. This applies even if the perturbed projectors leave the Hopf family. Other embeddings may have nonzero second fundamental form. For related issues in embedding gravity see [Paston and Zaitseva](https://arxiv.org/abs/2111.04188).

For comparison, the four-dimensional Lorentzian linearized Einstein operator on flat space has two independent wave polarizations after coordinate freedom is removed. The [code](check_metric.py) takes a symmetric tensor $b$, a nonzero covector $k$, $`w_\mu=b_{\mu\nu} k^\nu`$ and $`t=b^\mu{}_\mu`$. Up to normalization its symbol is

```math
k^2 b_{\mu\nu}+k_\mu k_\nu t-k_\mu w_\nu-k_\nu w_\mu
-\eta_{\mu\nu}(k^2 t-k\cdot w).
```

For a null covector its rank is four. Four of the six kernel directions are coordinate changes $`b_{\mu\nu}=k_\mu v_\nu+k_\nu v_\mu`$. The remaining two are physical. For timelike and spacelike covectors the rank is six and no physical kernel remains. This is a separate benchmark. A Euclidean sphere has no real null covectors.

## 5. Why producing a time direction is hard

At the rest setting a detector tangent is a complex $`3\times2`$ matrix $Z$ with action $`Z\mapsto u_3Zu_2^\dagger`$. Any invariant real symmetric bilinear form on the twelve real components is a multiple of $`\mathrm{Re}\mathrm{tr}(Z^\dagger W)`$. Diagonal phases separate the entries and rotate their real and imaginary components. Row and column permutations force equal coefficients. The exact invariance equations have rank 77 on 78 unknowns. The same conclusion holds with the determinant constraint since a common scalar phase on both factors acts trivially.

Suppose a proposed spacetime metric at $`P=P_0`$ is a coordinate-covariant symmetric two-tensor built locally from $DP$ and curvature $F$ with no background spacetime tensor. Assume it is smooth at the zero jet $(DP,F)=(0,0)$ and respects the internal symmetry. Coordinate dilation forces the rule to obey

```math
g(t\,DP,t^2F)=t^2g(DP,F).
```

Taylor expansion at zero followed by division by $t^2$ leaves only a bilinear term in $DP$ and a linear term in $F$. The latter is antisymmetric in the available spacetime indices and cannot supply a symmetric tensor. More explicitly, diagonal coordinate rescalings allow only $`F_{\mu\nu}`$ in a component with indices $`\mu,\nu`$, and interchanging the two coordinates then forces its coefficient to vanish. The same rescalings and basis changes make the first term a pullback of an internal bilinear form. The uniqueness above thus forces a semidefinite metric of either overall sign. Nor can the irreducible twelve-dimensional tangent supply a preferred invariant four-plane for a spacetime coframe.

This argument concerns smooth rules at the symmetric setting. Extra fields, higher derivatives, backgrounds that break the symmetry or formulas singular at zero are outside it. For example, if $h$ is positive definite and $T$ is a supplied real clock field, $`h-\alpha\,dT\otimes dT`$ has Lorentzian signature wherever $`\alpha\lVert dT\rVert_h^2>1`$. This follows by aligning one orthonormal axis with $dT$. See [Kehayias, Mukohyama and Uzan](https://arxiv.org/abs/1403.0580) for a field-theory construction using a clock. A clock is additional input, and a common light cone for all matter would still require justification.

## 6. What if we simply vary an independent Lorentzian metric?

Use a conventional positive scalar kinetic term for the detector, positive compact Yang–Mills kinetic terms and a potential $V$, without curvature terms or derivatives of the metric. Varying the metric imposes $`T_{\mu\nu}=0`$. In a local orthonormal frame of signature $(-+++)$ take the six null vectors $`k=e_0\pm e_i`$, $i=1,2,3$. For each,

```math
0=T(k,k)= f^2 \lVert D_kP\rVert^2
+\sum_b e_b^{-2}\sum_{j\ne i,\ j=1,2,3}
\lVert F^b_{0j}\pm F^b_{ij}\rVert^2 .
```

Here $f^2>0$, the $b$ label runs over gauge factors and the norms use positive internal inner products. Terms proportional to the metric drop out. The time and longitudinal components of the contraction of each two-form with $k$ cancel in its norm. All remaining squares must vanish. Both signs give $DP=0$ and $F^b=0$ componentwise. The remaining equation requires the total potential to vanish at that point. Thus this minimal auxiliary-metric proposal eliminates the very field strengths we wanted. Nonminimal couplings, additional matter and a genuine gravitational kinetic term change this argument.

## 7. Could quantum fluctuations supply that term?

There is a conditional mechanism. Assume a four-dimensional Euclidean background, a constant resting detector and twelve independent, canonically normalized, real scalar fluctuations corresponding to its tangents. Assume a quadratic operator $`-\nabla^2+\xi R`$ per component and a proper-time cutoff $`\Lambda_{\rm UV}`$. All twelve are assumed to remain physical scalar modes. We compute only this sector's contribution.

The heat-kernel coefficient per field is $`(1/6-\xi)R`$. In the normalization of the Euclidean action above the leading local shift is

```math
\Delta\left(\frac{1}{G_N}\right)
=\frac{12\Lambda_{\rm UV}^2}{2\pi}\left(\frac16-\xi\right)
=\frac{\Lambda_{\rm UV}^2}{\pi}(1-6\xi).
```

See [Solodukhin, equations 2.3–2.7](https://arxiv.org/pdf/1502.03758#page=4). The same internal symmetry admits $`\xi=0,1/6,1/3`$, giving positive, zero or negative shifts. For example, $`R\mathrm{tr}[(P-P_0)^2]`$ is invariant under the block rotations fixing $`P_0`$ and supplies an adjustable quadratic term. The coefficient depends on the cutoff scheme and on allowed counterterms. The vacuum energy also receives a cutoff-sensitive contribution. A Euclidean effective action on an assumed background does not establish Lorentzian propagation or a measured value for Newton's constant. If the metric remains the Hopf pullback, adding such a term still leaves the first-order obstruction of section 4 intact.

## Reproduction

Run **python3 metric/check_metric.py** from the repository root and compare with the [expected output](results.txt). The standard-library checks use rational arithmetic, including the quaternionic derivatives, duality, stress, exact ranks and spin-two benchmark. The connection and Ricci formulas are tested at four chart points and three scales. The analytic arguments above supply the general statements.
