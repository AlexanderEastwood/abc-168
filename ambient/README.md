# What changes when the five-state geometry has its own curvature?

**The pointwise restriction can disappear, even in a finite-energy solution of field equations on flat spacetime.** Give the [five joint states](../joint/README.md) their own determinant-preserving connection. The measurement bands still have dimensions two and three. Their summed curvature density can now be nonzero. The same field can mark two paths perfectly while each of two entangled registers, examined alone, reveals nothing.

There are two costs. The connection is a new degree of freedom with an assumed dynamical law. And on a closed four-dimensional space a global constraint survives. Spacetime gravity can coexist with this construction. The model already works with a fixed Minkowski metric, so the construction does not force gravity.

The [built-in transport test](projector.md) derives a different way to break the restriction using a preferred resting split. The [varying inner product](../geometry/README.md) changes the internal metric. The [Hopf experiment](../metric/README.md) tests whether a spacetime geometry can be induced.

## Which geometry moves?

* **Changing the spacetime metric alone** leaves the original trace identity intact. Orthogonal projection in a fixed flat five-state bundle uses no spacetime metric in that identity. A change of basis throughout the five states also leaves the ambient connection flat.
* **Changing the rule for parallel transport of the five states** can produce genuine internal curvature. This is the extra freedom used here. It acts on the joint detector sector on which the three branch moves are trivial. It can be extended by the identity for transport on its orthogonal complement.
* **Making this new connection dynamical** requires equations. Section 3 gives a specific classical choice and solutions. The local identity in section 1 holds independently of this choice.

## 1. The replacement for the trace identity

On a four-dimensional base let $`E=E_2\oplus E_3`$ be Hermitian, with orthogonal projectors $P$ and $Q=I-P$. Choose a unitary connection that preserves a specified unit volume form in the determinant line. In an adapted orthonormal frame of determinant one write it as $d+A$, with

```math
A=a+B,\qquad
a=\begin{pmatrix}a_2&0\\0&a_3\end{pmatrix},\qquad
B=\begin{pmatrix}0&-\beta^\dagger\\ \beta&0\end{pmatrix}.
```

Here $A$ is anti-Hermitian and traceless. It includes the derivative of the chosen frame. In particular, $B$ measures how much parallel transport mixes the two bands. A vector in one band transported an infinitesimal distance and then projected back feels only the diagonal connection to first order. The two projected derivatives together give $d+a$. Their parallel transports are unitary in the continuous projection limit.

Write $`F=dA+A\wedge A`$ and $`R=da+a\wedge a=\mathrm{diag}(F_2,F_3)`$. Suppress wedge signs in products of forms below. Splitting into diagonal and off-diagonal parts gives

```math
F=R+D_aB+B^2,\qquad D_aB=dB+aB+Ba,
```

```math
F_2=F_{22}+\beta^\dagger\beta,\qquad
F_3=F_{33}+\beta\beta^\dagger,\qquad
F_{32}=d\beta+a_3\beta+\beta a_2.
```

The subscripts $22,33,32$ label blocks of the ambient curvature. The two projected curvatures have single subscripts. These are the Gauss and Codazzi equations in this convention. The first trace obeys $`\mathrm{tr}R=\mathrm{tr}F=0`$.

For the second trace, odd off-diagonal products have zero trace and $`\mathrm{tr}B^4=0`$ by graded cyclicity. Thus

```math
\mathrm{tr}F^2-\mathrm{tr}R^2
=2\mathrm{tr}(R B^2)+\mathrm{tr}((D_a B)^2)
=d\mathrm{tr}(B D_aB).
```

The last equality follows by differentiating the trace and using $`D_a^2B=RB-BR`$. In particular, moving the leading one-form in $`\mathrm{tr}(B R B)`$ past the following three degrees contributes a minus sign. In full,

```math
\boxed{\mathrm{tr}(F_2\wedge F_2)+\mathrm{tr}(F_3\wedge F_3)
=\mathrm{tr}(F\wedge F)-d\mathrm{tr}(B\wedge D_aB).}
```

This is a specialization of [Chern and Simons' transgression theory](https://www.jstor.org/stable/1971013). If $F=0$, its off-diagonal part $`D_aB`$ vanishes too, recovering the original pointwise cancellation. A nonzero $F$ permits violations without guaranteeing one. Even $`\mathrm{tr}F^2=0`$ at a point does not imply $`\mathrm{tr}R^2=0`$ there.

## 2. What survives

**Determinant.** The projected connection has the same determinant connection as the ambient one because $B$ has zero trace. The product of the two loop determinants therefore remains one. For a general $U(5)$ connection the product would be the ambient determinant holonomy. A vanishing trace of curvature alone could still allow flat determinant holonomy on a noncontractible loop. We assumed a parallel volume form to fix this globally.

**Allowed rotations.** The paired holonomy is contained in $`S(U(2)\times U(3))`$. Every connection for this subgroup is locally attainable by taking $B=0$ and choosing $a$ to be that connection. This observation imports the desired freedom directly. An individual solution can have a smaller loop group. If the original detector controls remain independently accessible at a fixed base point, with no new connection component along those controls in a fixed frame, the [original small loops](../joint/README.md) still generate the full paired group there.

**Joint symmetry.** The finite arithmetic branches act trivially on this five-dimensional sector. Constant $`U(2)\times U(3)`$ rotations act simultaneously on the state, projector and connection. For example $`P\mapsto kPk^\dagger`$ and $`A\mapsto kAk^\dagger`$ preserve the laws below. A particular background can single out directions. Allowing local $SU(5)$ changes of frame with the corresponding derivative term is an additional geometric assumption. No identification of those extra generators with observed particles follows from the arithmetic.

**Topology.** The three-form $`\mathrm{tr}(B D_aB)`$ is global since $B$ is the difference of two connections. On every closed oriented four-cycle $Z$,

```math
\frac{1}{8\pi^2}\int_Z\mathrm{tr}R^2
=\frac{1}{8\pi^2}\int_Z\mathrm{tr}F^2
=\langle c_2(E),[Z]\rangle.
```

The normalization uses skew-Hermitian curvature and $`c_1(E)=0`$. Multiplying the total Chern classes of the two summands gives $`c_2(E)=c_2(E_2)+c_2(E_3)-c_1(E_2)^2`$. If a single global five-state basis is retained, $E$ is trivial and the integrated sum is zero. A nonzero net value on a closed cycle requires accommodating the corresponding bundle topology. With boundary, the difference of the two integrals is given by the boundary integral of the three-form with the sign specified above.

## 3. A dynamical counterexample on flat spacetime

Take time $t$ and a flat spatial three-torus of finite volume, with metric signature $(-,+,+,+)$. Use a trivial bundle, $`D_\mu P=\partial_\mu P+[A_\mu,P]`$, and the following added Lagrangian density for a classical Yang–Mills field and a constrained projector,

```math
\mathcal L=\frac{1}{4g^2}\mathrm{tr}(F_{\mu\nu}F^{\mu\nu})
-\frac{v^2}{2}\mathrm{tr}(D_\mu P D^\mu P),
\qquad g,v>0.
```

The trace signs reflect $F$ anti-Hermitian and $P$ Hermitian. Set $m^2=g^2v^2$. Varying $A$ and varying $P$ through rank-two projectors gives

```math
D_\mu F^{\mu\nu}+m^2[P,D^\nu P]=0,\qquad
[P,D_\mu D^\mu P]=0 .
```

For the latter equation the variations have the form $`[\epsilon,P]`$ with $`\epsilon`$ anti-Hermitian. The examples below solve all components, including the time component of the gauge equation. They use the classical field as a background for an ideal test detector with negligible backreaction.

### A field inside the fine band

In slots 3 and 4 of the five states, embed $`T_i=-i\sigma_i`$ for the Pauli matrices, zero elsewhere. Then $`[T_1,T_2]=2T_3`$ and cyclically, and $`\mathrm{tr}(T_iT_j)=-2\delta_{ij}`$. Take

```math
P=\mathrm{diag}(1,1,0,0,0),\qquad A_0=0,\qquad A_i=f(t)T_i.
```

This homogeneous ansatz is adapted from the gauge-field solutions of [Bielefeld and Caldwell](https://arxiv.org/pdf/1412.6104#page=1), with generator normalization as specified above. Here $`D_\mu P=0`$, $B=0$, $`F_{0i}=f'T_i`$, and $`F_{jk}=2f^2 T_i`$ for cyclic $(i,j,k)$. The Gauss constraint holds since each $`A_i`$ commutes with its own time derivative. The spatial equations reduce to

```math
f''+8 f^3=0,\qquad f'^2+4 f^4=\mathrm{constant}.
```

Energy conservation bounds the solution and its velocity for all times. The energy density is $3(f'^2+4f^4)/g^2$. With volume form $`dt\wedge dx^1\wedge dx^2\wedge dx^3`$ the coefficient of the summed band density is

```math
2\sum_{\mathrm{cyclic}}\mathrm{tr}(F_{0i}F_{jk})
=-24 f^2 f'= -8(f^3)'.
```

At $f=f'=1$ it is $-24$. It stays nonzero on an open interval and integrates to zero over a period. These are noncommuting fields with a time-dependent signal on a fixed flat metric.

### A solution that really mixes the bands

Use a second commuting copy $`S_i=-i\sigma_i`$ in slots 1 and 5, straddling the two bands. Its first two generators are off diagonal with respect to $P$, its third is diagonal. This is a variant of using [multiple commuting gauge subgroups](https://arxiv.org/abs/1604.08939). Keep $`A_0=0`$ and take $`A_i=f T_i+u_i S_i`$ without summing over $i$.

The Gauss constraint again holds. Each $`[A_i,[A_i,P]]`$ is diagonal in the splitting, so the projector equation holds even with $`DP\ne0`$. The spatial equations retain the preceding $f$ equation and add

```math
u_i''+4 u_i\sum_{j\ne i} u_j^2 + m^2\,\mathbf 1_{i\le 2} u_i=0 .
```

Indeed $`[P,[A_i,P]]`$ is minus the off-diagonal part of $`A_i`$. These polynomial equations admit smooth solutions for arbitrary initial amplitudes and velocities. The additional energy density times $g^2$ is

```math
\sum_i (u_i')^2+4\sum_{i\lt j}u_i^2u_j^2+m^2(u_1^2+u_2^2).
```

It is conserved. The projected connection retains only the $`u_3 S_3\,dx^3`$ part of the second copy, whose curvature squares to zero. The ambient contribution from the second copy has coefficient $`-8(u_1u_2u_3)'`$. At the initial data $f=f'=1$ and all $`u_i=u_i'=-1`$, the three densities are

| Ambient trace square | Projected trace sum | Derivative of the transgression form |
|---:|---:|---:|
| 0 | −24 | 24 |

Thus even the vanishing of the ambient trace square **at that instant** fails to restore the old rule. The same example has real transport between the bands before projection, although their coordinate projectors are constant in this gauge.

## 4. An information test in the same curved field

Return to the aligned solution in section 3 with nonzero conserved energy. Let $L>0$ be its positive turning amplitude. Over the positive half of a period,

```math
\int_{f>0}f(t)\,dt
=2\int_0^L\frac{f\,df}{2\sqrt{L^4-f^4}}=\frac{\pi}{4}.
```

This follows by substituting $s=f^2/L^2$. Use two timelike arms from the same start to the same end, each with two legs. One goes along direction 1 then 2, the other along 2 then 1. Each leg lasts three full periods. Move only when $f>0$, with speeds $4/9$ along direction 1 and $2/3$ along direction 2. Stay at rest during the other half-periods. These are prescribed piecewise timelike test trajectories, with equal total travel time and identical displacements. The torus can be chosen large enough to avoid winding.

In the fine triplet the two leg transports are

```math
X=\exp(-\pi T_1/3),\qquad Y=\exp(-\pi T_2/2).
```

Use a coherent path superposition. Prepare the fine triplet and a conjugate partner in $`\Phi=\sum_{j=1}^3|j,\bar j\rangle/\sqrt3`$. The partner takes the first arm in either case, transforming with the conjugate connection. The two possible joint states at the endpoint are

```math
d_0=(YX\otimes\overline{YX})\Phi=\Phi,\qquad
d_1=(XY\otimes\overline{YX})\Phi .
```

On the active two slots, conjugation by $Y$ reverses $`T_1`$. On the spectator both transports are the identity. The relative unitary is

```math
C=(YX)^\dagger XY=X^{-2},\qquad
C^3=I_3,\qquad \mathrm{tr}_3 C=1+2\cos(2\pi/3)=0.
```

The subscript indicates the trace on the fine triplet only. It is invariant under endpoint frame changes because the relative matrix transforms by conjugation at the start. Thus $`\langle d_0|d_1\rangle=0`$. The joint test for $`\Phi`$ distinguishes the paths exactly while either register alone is $`I_3/3`$. The ordinary unsorted interference visibility vanishes. The phase remains in the pure state of both arms and registers if control is coherent. The field and the clocks have been assumed ideal. No deterministic readout of an unknown original scale follows, and quantizing a backreacting field would require an additional analysis.

## 5. Is gravity necessary?

The flat-spacetime solutions already answer the necessity question. There is also an explicit ambiguity. For the aligned solution on $`ds^2=a(t)^2(-dt^2+d\mathbf x^2)`$ with $t$ now conformal time, the Yang–Mills action in four dimensions loses its conformal factors. The projector term vanishes since $DP=0$. The same $f(t)$, curve transports and trace four-form work for **every** smooth positive $a(t)$ on the interval of interest. The gauge signal cannot select one expansion law from those backgrounds.

If one separately adds the Einstein equations, zero cosmological constant and no other matter, the homogeneous stress has $`p=\rho/3`$ with $`\rho=3(f'^2+4f^4)/(g^2 a^4)`$. These expressions follow from the equal orthogonal electric and magnetic components across the three spatial axes. The spatially flat Friedmann equation becomes

```math
(a')^2=\frac{8\pi G_{\mathrm N}}{g^2}(f'^2+4f^4).
```

That gives a linear scale factor in conformal time on the expanding branch. The new gravitational law and Newton constant entered separately. The calculation establishes compatibility and an explicit failure of uniqueness. It gives no mechanism producing a dynamical spacetime metric or universal gravitational coupling from the three arithmetic moves.

## Reproduction

Run **python3 ambient/check_ambient.py** from the repository root. The [expected results](results.txt) cover the block identities on 24 test connections and first derivatives, direct differentiation of the transgression term, all components of the proposed homogeneous field equations on sample data, energy conservation, the two density examples, and exact transport matrices with $`\sqrt3`$ kept formal. The general identities and periodic integrals follow analytically above. No external packages are required.
