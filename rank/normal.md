# Which homogeneous solutions remain?

[Smooth rigidity](smooth.md) · [Covariant conventions](formal.md) · [Algebra checks](normal.py) · [Output](normal_results.txt)

Fix the trivial internal bundle and mark the three periods of the torus. Count classes having at least one representative in the [smooth theorem's neighborhood](smooth.md) on a fixed larger cylinder. Restrict to germs along the **whole** interior clock slice $\tau=\tau_*$, so representatives need agree up to the permitted changes only on a neighborhood of that slice. Allow smooth spacetime coordinate changes preserving the marking and local internal frame changes. We impose no boundary coordinates, internal frame or endpoint data.

**Consequence of smooth rigidity.** Nearby solutions modulo those changes have a local chart of ten real constants. On one clock slice $\tau=\tau_*$ take positive definite real symmetric three-by-three matrices $P,q$ satisfying

```math
 \det q=(\det P)^2,\qquad
 -(\det P)\operatorname{tr}(q^{-1}P^{-1})=\tau_* .
```

The constants describe entire homogeneous solutions on the marked torus. This count does not give the number of propagating modes in an unrestricted theory.

## Evolution and the clock

Apply [smooth rigidity](smooth.md), including its description of the constant zero set. On each normalized slice write $P=XX^T$, $m=\sqrt{\det P}=\det X$, $q=mEX^{-1}$. Recover the fields in the positive symmetric electric frame by

```math
 E=(qPq/m^2)^{1/2},\qquad X=mq^{-1}E .
```

Use a time-dependent spatial translation to remove the homogeneous shift. The densitized lapse $N$ remains real and positive. Internal rotations cancel in the [homogeneous equations](ranks-review.md), giving

```math
 R=q^{-1}P^{-1},\quad T=\operatorname{tr}R,\qquad
 \dot P=2Nm^3 q^{-1},\qquad
 \dot q=Nm^3(P^{-1}+Tq).
```

The logarithmic derivatives of $\det P$ and $\det q$ are respectively $2Nm^3 T$ and $4Nm^3 T$, so the determinant relation persists. From $\psi=-m^2 X^{-1}q^{-1}X^{-T}$ one obtains

```math
 \tau=-m^2T,\quad \dot R=-Nm^3(3R^2+TR),\qquad
 \dot\tau=Nc,\qquad
 c=m^5\big(3\operatorname{tr}(R^2)-T^2\big).
```

The matrix $R$ is similar to a positive definite symmetric matrix, and the bracket is the sum of the three squared pairwise eigenvalue differences. It is positive near the anisotropic reference point, even with two equal eigenvalues. Thus on the determinant hypersurface the clock has nonzero differential, since its derivative in the unit lapse direction is positive. The determinant relation itself is regular by scaling $q$. This proves the count $12-1-1=10$. Prescribe the reference clock $\tau=\tau_0(t)$ by taking $N=\dot\tau_0/c$. This is a smooth ordinary differential equation giving a unique local solution for each nearby pair. Shrink the patch of initial pairs so these solutions exist on the full larger cylinder and their reconstructed fields are in the given finite-norm neighborhood. This follows by smooth dependence on initial data along the compact reference interval. Conversely the normalization is continuous there in the finite norms needed to evaluate the pair. These two local directions justify the chart near the reference class.

## Reconstructing a covariant solution

Conversely recover $X,E$ along this evolution. Set

```math
 H=X^{-1}(\dot X-N\operatorname{cof}E).
```

The equation for $\dot P$ gives $H+H^T=0$, since $(\operatorname{cof}E)X^T=m^3q^{-1}$. Differentiating $E=qX/m$ gives $\dot E=2Nm^2X^{-T}+EH$. Put $[A_0]_\times=H$, $A=iX$ on spatial rows, $B=-\operatorname{cof}X$ and $\psi=E^{-1}B$. The latter matrix is symmetric of determinant $-1$. Use $f=N\det E$ for the coefficient of the multiplier four-form. Then

```math
 F_0=iN\operatorname{cof}E,\qquad
 \Sigma=F\psi^{-1},\qquad \Sigma_0=-iN\operatorname{cof}B .
```

Indeed $D_a A_0$ is row $a$ of $iXH$. The two wedge equations follow from $F_0 B^{-1}=-ifq^{-1}$ and symmetry of $q$. Gauss follows from symmetry of $X^T E$. The temporal closure equation is precisely the displayed evolution of $E$, since $J(X)\operatorname{cof}B=2m^2X^{-T}$ with $J$ the cofactor derivative. Conversely the spatial connection equation with zero shift forces this same $H=[A_0]_\times$, since $X$ is invertible. Thus the homogeneous construction gives actual solutions of the [specified equations](formal.md). The fields are constant in the spatial coordinates and descend directly to the original torus.

## Uniqueness on the marked torus

An equivalence between normalized representatives must preserve time by the clock condition. On each spatial slice it preserves the harmonic coordinate condition by covariance of the density $K$. Since the periods are marked, the spatial map lifts to the identity plus a periodic vector. Each component of that vector is harmonic for the same positive elliptic operator, since both the source coordinates and the pulled-back target coordinates are harmonic. Integration against the component gives zero gradient. Only time-dependent translations remain. These preserve the homogeneous spatial data. The positive symmetric internal frame is unique because $EE^T$ is unchanged by an internal rotation and its positive square root is unique. The shift transforms by adding the translation velocity, so zero shift in both representatives leaves just a constant translation acting trivially.

This explains why the real linear changes of spatial frame in a Fourier-symbol proof do not remove continuous parameters here. They need not preserve the lattice. Allowing changes of marking would introduce additional discrete identifications.
