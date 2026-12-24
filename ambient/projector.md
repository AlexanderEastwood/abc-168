# A change of transport using only the moving projector and its resting split

Can the [five-state detector](../joint/README.md) escape its pointwise curvature rule without adding a new propagating field? **Yes, if the law of transport remembers which split is at rest.** On exactly the same moving projector, two interactions give opposite signs of the previously vanishing density. Each preserves the 12-dimensional group of paired rotations in control space and leaves the original path-recording experiment unchanged. The arithmetic permits both interactions and fixes neither coefficient.

## An obstruction under a stronger symmetry

Consider an ambient connection $`d+\mathcal A`$ obtained by pulling back a matrix-valued one-form from the Grassmannian of rank-two projectors. This hypothesis makes the correction linear in the velocity of the projector. It rules out independent fields, higher derivatives and explicit spacetime tensors. Suppose the one-form is equivariant under all constant $SU(5)$ rotations of the five states.

At any projector $P$ the matrix $J=I-2P$ belongs to $SU(5)$ and stabilizes $P$. Every tangent $X$ is off diagonal for the splitting, so $JXJ=-X$. Equivariance and linearity give

```math
J\mathcal A_P(X)J=\mathcal A_P(-X)=-\mathcal A_P(X).
```

Thus both diagonal blocks of the correction vanish. Projecting the connection into each band gives precisely the original transport. Even a curved ambient connection of this kind cannot change the trace rule. This stabilizer argument is in the spirit of [Wang's theorem on invariant connections](https://doi.org/10.1017/S0027763000023461).

## The actual arithmetic symmetry permits more

The two coarse and three fine joint components already single out $`P_0=\mathrm{diag}(1,1,0,0,0)`$. The effective arithmetic commutant $`K'=U(2)\times U(3)`$ fixes it. At a generic $P$, its stabilizer need no longer contain $I-2P$. For a matrix $H$ define its traceless coarse block by

```math
\Pi_P^0 H=PHP-\tfrac12\mathrm{tr}(PH)P .
```

Consider the family with real constants $`\lambda,\mu`$,

```math
\mathcal A=\lambda(5P-2I)\mathrm{tr}(P_0[P,dP])
+\mu\,\Pi_P^0 [P-P_0,dP].
```

Each term commutes with $P$, is traceless and anti-Hermitian, and transforms by conjugation under $K'$. This uses a fixed flat comparison and the resting projector. The first term shifts opposite scalar phases. The second acts only through the traceless coarse block. This is an extra interaction during transport. Varying $P$ with the original projection rule alone would retain the original identity.

In the following formulas all repeated differential forms are multiplied by the wedge product. At $`P=P_0`$, $`\mathcal A=0`$. Write the original projected curvature at rest as $`R=dP\wedge dP=R_2\oplus R_3`$, $`\tau=\mathrm{tr}R_2=-\mathrm{tr}R_3`$ and $`R_2^0=R_2-\tau I_2/2`$. Since $`d[P,dP]=2dP\wedge dP`$, the corrected projected curvatures **at rest** are

```math
\widetilde R_2=R_2+6\lambda\tau I_2+2\mu R_2^0,
\qquad \widetilde R_3=R_3-4\lambda\tau I_3.
```

The relative central direction has been scaled by $`1+12\lambda`$, the three traceless coarse directions by $`1+2\mu`$, and the eight traceless fine directions by one. For nonzero scale factors the [original small-loop argument](../joint/README.md) still gives exactly $`S(U(2)\times U(3))`$ when a neighborhood of controls is available. The ordinary first-trace cancellation survives. The second-trace sum at rest becomes

```math
\mathrm{tr}\widetilde R_2^2+\mathrm{tr}\widetilde R_3^2
=20\lambda(1+6\lambda)\tau^2
+4\mu(1+\mu)\mathrm{tr}((R_2^0)^2).
```

This uses $`\mathrm{tr}R_2^2+\mathrm{tr}R_3^2=0`$. The result concerns the full control space evaluated at rest. The physical histories available to a single solution can be much more limited.

## One moving projector, both signs on shell

To ensure the example solves an equation, prescribe the classical projector action with density $`-\mathrm{tr}(\partial_\nu P\,\partial^\nu P)/2`$ on flat $`\mathbb R\times T^3`$ of signature $(-,+,+,+)$. The equation is $`[P,\Box P]=0`$. Use the chosen $`\mathcal A`$ for ideal test transport without backreaction. No independent gauge or gravitational dynamics have been supplied.

Construct $P$ from rank-one projectors on the disjoint slot pairs $(1,3)$ and $(2,4)$, leaving slot 5 empty. Each line has projector $`(I+\mathbf n\cdot\boldsymbol\sigma)/2`$, with Pauli matrices $`\boldsymbol\sigma`$ and unit vector

```math
\mathbf n=(\sin\theta\cos\varphi,\sin\theta\sin\varphi,\cos\theta).
```

For the two lines take $`(\theta,\varphi)=(\theta_1(t),x)`$ and $`(\theta_2(y),z)`$. In each pair choose the same fixed rotation sending the first Cartesian axis to the third, the third to minus the first and fixing the second. The equation for each rotated vector is $`\mathbf n\times\Box\mathbf n=0`$. Its polar and azimuthal components reduce to

```math
\theta_1''+\sin\theta_1\cos\theta_1=0,\qquad
\theta_2''-\sin\theta_2\cos\theta_2=0
```

with the azimuthal equations automatic. At argument zero take $`\theta_1=\theta_2=\pi/2`$, $`\theta_1'=1`$ and $`\theta_2'=2`$. The conserved quantities are $`(\theta_1')^2+\sin^2\theta_1=2`$ and $`(\theta_2')^2-\sin^2\theta_2=3`$. These give smooth winding solutions with bounded derivatives. Use periods $`2\pi`$ in $x,z$ and $`\int_0^{2\pi}(3+\sin^2 s)^{-1/2}ds`$ in $y$. The resulting projector is smooth, has finite energy on each spatial slice and returns periodically in time.

At the spacetime origin $`P=P_0`$. The two entries of $`R_2`$ are $`i\,dt\wedge dx/2`$ and $`i\,dy\wedge dz`$. Indeed each line gives $`i\sin\theta\,d\theta\wedge d\varphi/2`$ by the Pauli commutator. In units of $`dt\wedge dx\wedge dy\wedge dz`$ this gives $`\tau^2=-1`$ and $`\mathrm{tr}((R_2^0)^2)=1/2`$.

| $`\lambda`$ | $`\mu`$ | Density at the origin | Curvature span at rest in the full control space |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 12 |
| 1 | 0 | −140 | 12 |
| 0 | 1 | 4 | 12 |
| 1 | 1 | −136 | 12 |

Nonzero density persists near the origin by continuity. The integrated sum on a closed four-cycle remains zero since the ambient five states are globally trivial. See [the transgression constraint](README.md). The rank-two projector has only 12 real coordinates and this built-in transport law gives no freely adjustable Yang–Mills connection.

## Why the earlier information test survives

In the [two-path control experiment](../joint/interferometer.md), one real coarse vector moves and the other is a fixed real spectator. All projectors along the prescribed arcs are real. The trace in the first interaction is zero because a real symmetric matrix is paired with a real skew matrix. In the second interaction $`[P-P_0,dP]`$ is real skew and kills the common spectator. Its coarse compression therefore vanishes on the entire two-plane. The added connection is zero all along those paths, also after a constant simultaneous $K'$ rotation.

Consequently the path states and their distinguishability survive even with the original finite-step flags. These paths require separate programming. The periodic spacetime solution serves as an independent test of curvature. The unknown scale readout still faces the [same conservation constraint](../paths/README.md).

Run **python3 ambient/check_projector.py** from the repository root. The script uses the local matrix helpers from **check_ambient.py**. It verifies the table directly from the four tangent matrices and checks the curvature span by rational elimination. It also checks the two rank losses at $`\lambda=-1/12`$ alone and $`\mu=-1/2`$ alone. These are ranks at rest only. The [output](projector_results.txt) records the results.
