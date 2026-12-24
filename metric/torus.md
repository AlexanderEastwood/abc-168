# Different settings with identical gravity and gauge transport

**Can the entire metric and both gauge connections together miss the setting?** Yes. An expanding spacetime with compact spatial sections can carry arbitrarily many inequivalent settings with exactly those same data. All loops, including loops that go around the universe, give the same paired gauge observations. Both gauge curvatures are nonzero. The ambiguity survives even after allowing relabellings of spacetime.

This uses the [Hopf four-sphere](winding.md) and its supplied Einstein action with positive $`\kappa,\sigma,\gamma`$, zero cosmological constant and no other matter. We compare connections up to changes of frame inside each labelled block. The unknown is the map into $S^4$ up to a constant target isometry. We distinguish an observed block connection from an embedded band projector in a known ambient frame. The latter could directly specify the setting.

The example exploits rank two. Compare the [higher-rank rigidity argument](rigidity.md) and [waves with matching scalar invariants](silent.md). In the present experiment even measuring every component of both gauge fields in corresponding frames fails.

## 1. What the data leave open locally

Take two smooth solutions $`\Phi,\Psi`$ of constant rank two on a small connected contractible patch. The paired gauge connections and spacetime metric agree under the specified identifications. The pullback metrics agree too. Indeed the measured curvatures fix the gauge stress, and subtracting its contribution from Einstein's trace-reversed equation leaves $`\kappa\sigma Q`$, where $`Q=\Phi^*g_{S^4}`$.

We can compare the pulled-back oriented tangent bundles by a parallel isometry $U$. In the Hopf frames the fine spectator is the kernel of any nonzero fine curvature value, because the active traceless skew-Hermitian two-by-two block is then invertible. Such a value exists at rank two by the [bivector norms](winding.md#2-which-part-of-the-curvature-does-gravity-see). Thus the comparison preserves the active pair of two-dimensional bundles. Their connection matrices are traceless, so the determinants of their identifying unitaries are constant and can be removed locally by constant phases. The resulting $`\mathrm{SU}(2)\times\mathrm{SU}(2)`$ identification acts on the quaternionic tangent space by left and right multiplication. This is the spin covering of $`\mathrm{SO}(4)`$. It preserves the tangent connection, which is Levi-Civita by the torsion-free Maurer–Cartan equation and metric compatibility.

Write $`e=d\Phi`$ and $`\widehat e=U^{-1}d\Psi`$. Matching the two curvature blocks implies

```math
\widehat e(X)\wedge\widehat e(Y)=e(X)\wedge e(Y).
```

Indeed the two equivariant Hopf curvature maps together are injective on bivectors. Their nonzero common area determines the oriented image plane $P$. The common $Q$ now gives

```math
\widehat e=R_\alpha e,\qquad R_\alpha=\cos\alpha\,I+\sin\alpha\,J
```

on $P$, where $J$ is a quarter turn and $`\alpha`$ is defined modulo $`2\pi`$.

By constant rank, locally $`\Phi`$ maps onto an immersed surface. Let $`\beta`$ be its second fundamental form inside $S^4$. The tangential connection on $P$ preserves $J$. The covariant exterior derivatives of both $e$ and $`\widehat e`$ vanish by torsion freeness. For $`\widehat e`$ the tangential part gives $`d\alpha\wedge J R_\alpha e=0`$. The two independent component one-forms force $`d\alpha=0`$. The normal part says

```math
\beta(eX,R_\alpha eY)=\beta(eY,R_\alpha eX).
```

Testing an oriented orthonormal basis of the plane gives $`\sin\alpha\,\mathrm{tr}\,\beta=0`$. If $`\sin\alpha=0`$, the maps agree up to a target isometry. In fact $U$ or $-U$ then intertwines both the connections and the differentials. Extending by $`\Phi\mapsto\Psi`$ gives a constant ambient orthogonal matrix, by differentiating in $`\mathbb R^5`$.

Thus **a nontrivial alternative requires a minimal surface**. Rotating the differential in this way is closely related to the classical associated family. See [Vlachos, §3](https://arxiv.org/pdf/1202.6503#page=7). A rotation can sometimes give a congruent surface, so this condition alone does not certify an ambiguity.

### What the dynamical equations add

Define the symmetric endomorphism $`S=e g^{-1}e^\top`$ on the Euclidean plane $P$. In an orthonormal basis the normal part of the setting equation is the contraction of $`\beta`$ with

```math
W=(\sigma+\gamma\mathrm{tr}S)S-\gamma S^2
  =\sigma S+\gamma\det(S)I .
```

This follows by projecting the divergence of $`[(\sigma+\gamma\mathrm{tr}S)g^{\mu\nu}-\gamma Q^{\mu\nu}]e_\nu`$ onto the surface normals. For the second solution the same computation uses $`\beta(\cdot,R_\alpha\cdot)`$ in the common bundle. Diagonalize $S$ in an oriented orthonormal basis. If $`\sin\alpha\ne0`$, minimality gives $`\beta_{22}=-\beta_{11}`$. The two normal equations reduce to

```math
\sigma(s_1-s_2)\beta_{11}=0,\qquad
\sigma(s_1-s_2)(\cos\alpha\,\beta_{11}+\sin\alpha\,\beta_{12})=0.
```

At every point where the surface bends, $S$ must therefore be scalar. Its scalar is positive because a Lorentzian form cannot be negative definite or totally null on a two-plane. In particular the two transverse gradients there are spacelike, orthogonal and equally long.

Conversely, suppose the original solution has minimal image and $S$ is scalar wherever $`\beta`$ is nonzero. Every constant rotation gives a local solution with the same data. To see this, write the tangent connection in an adapted frame as $`\Omega`$. In the moving frame of $`\mathbb R^5`$ the matrix of one-forms

```math
\begin{pmatrix}0&-e^\top\\ e&\Omega\end{pmatrix}
```

is flat. Replacing $e$ by $`R_\alpha e`$ preserves the off-diagonal flatness equations by the tangential and normal calculation above. The other equations are unchanged because $`e\wedge e^\top`$ is unchanged. Integrating the resulting flat system gives the new map and frame. The common $`\Omega`$ lifts locally to the same two spin connections. Its pullback metric is unchanged, the tangential setting equation is simply rotated, and the normal equation vanishes by the displayed test. Thus the common spacetime metric still solves Einstein's equations. Global descent is an additional issue.

A [compact-surface argument](closed.md) identifies a class of preparations in which an inequivalent associated pair forces the Clifford image used below.

## 2. An exact expanding solution

See the [warped classification](mass.md) for the free gravitational parameter and the [translation theorem](rigid_base.md) for a wider class.

Use time coordinate $a$ on an interval where $f>0$, and three spatial coordinates $x,y,z$. Put

```math
f(a)=\kappa\sigma+\frac{\mu}{a}-\frac{\kappa\gamma}{2a^2},\qquad
g=-\frac{da^2}{f(a)}+a^2(dx^2+dy^2)+f(a)\,dz^2 .
```

For instance, $`\mu=0`$ gives expansion in all three spatial directions for $`a>\sqrt{\gamma/(2\sigma)}`$. For general $`\mu`$ the $z$ direction may contract. Let $`(X,Y)^\top=R_\theta(x,y)^\top`$ for any constant planar rotation, and set

```math
\Phi_\theta=2^{-1/2}(e^{i\sqrt2 X},e^{i\sqrt2 Y},0)
\in S^4\subset\mathbb C^2\oplus\mathbb R .
```

These maps cover a Clifford torus. Each has $Q=dx^2+dy^2$, $S=a^{-2}I$ and zero setting velocity along the normal time observer, so the strict observer condition holds. The angular Laplacian is $`(\partial_x^2+\partial_y^2)\Phi_\theta=-2\Phi_\theta`$, which is normal to $S^4$. The setting equation follows because the angular flux coefficient $`(\sigma+\gamma/a^2)/a^2`$ is constant along both spatial derivatives. Each gauge block has contracted intensity $a^{-4}$.

For expansion rates $`\sqrt f/a,\sqrt f/a,f'/(2\sqrt f)`$ in proper time, the mixed Ricci tensor is diagonal with

```math
\mathrm{Ric}^x{}_x=\mathrm{Ric}^y{}_y
 =f/a^2+f'/a=\kappa(\sigma/a^2+\gamma/(2a^4)),
```

```math
\mathrm{Ric}^a{}_a=\mathrm{Ric}^z{}_z
 =f''/2+f'/a=-\kappa\gamma/(2a^4).
```

These are exactly the [Einstein source terms](inverse.md#1-exact-algebraic-inverse) with strains $(0,a^{-2},a^{-2},0)$ before dimensionless rescaling. Toroidal solutions of related Einstein–Skyrme equations are known, including [this flat-horizon construction, §§III–IV](https://arxiv.org/pdf/1805.12252#page=5). Here we use a time-dependent region and compare the two Hopf connections across different coverings.

## 3. Equality of the entire gauge pair

Write $`A=e^{i\sqrt2 X}, B=e^{i\sqrt2 Y}`$ in their two separate complex planes, so $`\Phi_\theta=(A+B)/\sqrt2`$. Take tangent frame

```math
T_1=iA,\qquad T_2=iB,\qquad N=(A-B)/\sqrt2,\qquad L=\text{constant fifth axis},
```

choosing the sign of $L$ for orientation. The sphere connection in this frame has

```math
\nabla T_1=-N\,dX,\qquad \nabla T_2=N\,dY,\qquad
\nabla N=T_1\,dX-T_2\,dY,\qquad \nabla L=0 .
```

Since $`\mathrm{diag}(1,-1)R_\theta=R_{-\theta}\mathrm{diag}(1,-1)`$, the connection is conjugated from that for $`\theta=0`$ by the constant rotation $`D=\mathrm{diag}(R_{-\theta},1,1)`$. Its two spin blocks are conjugated by a constant lift of $D$. In the common frame the differential has rotated by $`2\theta`$.

For a labelled local comparison the second fundamental form in the $(x,y)$ directions is the matrix $`R_\theta^\top\mathrm{diag}(-1,1)R_\theta`$ times $N$. Congruence by a constant target isometry requires identical matrices up to sign, so the angle difference must be a multiple of $`\pi/2`$. This is also sufficient by interchanging or conjugating the two complex coordinates. Thus even locally the maps need not agree at corresponding points up to a target isometry. Locally a rotation of the spatial coordinates does identify the examples. The global comparison below allows even arbitrary smooth spacetime relabellings.

## 4. Compact spatial slices and the spin signs

Let $`D_0\ge1`$ and $`M\ge2`$ be integers. Give $`\sqrt2 x,\sqrt2 y`$ periods $`2\pi D_0,2\pi M D_0`$ respectively and let $z$ be any circle. The spatial slices are three-tori. The map descends exactly when

```math
n=D_0 e^{i\theta}\in\mathbb Z[i],\qquad |n|^2=D_0^2.
```

Indeed the two generating circles now produce winding vectors $n,Mi n$ in the image torus, in complex notation.

The frames above are periodic as ordinary oriented frames. On the universal cover, lift the frame with position column $`\Phi_\theta`$ from $`\mathrm{SO}(5)`$ to $`\mathrm{Spin}(5)=\mathrm{Sp}(2)`$. The stabilizer of the position is $`\mathrm{Spin}(4)`$, with the two active blocks as its spin factors. Equivalently $`\mathrm{Sp}(2)`$ acts by conjugation on traceless quaternionic Hermitian two-by-two matrices, a Euclidean five-space. The kernel is $`\{\pm I\}`$, since commuting with every such matrix forces a real scalar. Equality of dimensions gives the full rotation group as image, and a diagonal position has block stabilizer $`\mathrm{Sp}(1)\times\mathrm{Sp}(1)`$. The diagonal connection in these lifted frames is precisely the vertical part of the frame derivative.

A deck transformation with winding pair $(j,k)$ rotates the two orthogonal real planes through $`2\pi j,2\pi k`$. Its lift contributes the central sign $(-1)^{j+k}$ in both active blocks. Each full turn lifts to $-1$, as seen from the half-angle spin formula. This sign is determined by $j^2+k^2$ modulo two. Rotating the lattice preserves this length for every deck transformation. Thus all comparisons have **the same spin signs**, and the constant conjugation from section 3 intertwines the transitions. It descends to a global identification of both connections. The spectator line is fixed. This proves equality of parallel transport in corresponding frames on all paths, including the holonomy of noncontractible loops.

## 5. Counting the unseen alternatives

The maps all have the same embedded image, whose induced metric is a flat square torus. A target isometry carrying one whole map to another preserves that torus. Its restriction acts on the image fundamental group by a signed permutation, since a lift is a Euclidean isometry preserving the square lattice. Precomposing by any spacetime diffeomorphism preserves the image subgroup

```math
\langle n,Mi n\rangle_{\mathbb Z}\subset\mathbb Z[i]
```

of the map **into this torus**. The shortest nonzero vectors of this rectangular subgroup are exactly $`\pm n`$. Consequently two maps related by such transformations must have $n$ vectors equal up to signed permutation. Conversely the four rotations of the square correspond to target isometries alone, and complex conjugation of $n$ is obtained by conjugating the second target coordinate and reversing $y$. These are isometries of the indicated target and spacetime. This proves the classification even if the permitted relabellings are all diffeomorphisms.

Write $`D_0=\prod_p p^{e_p}`$. The number of classes within this family is

```math
L=\prod_{p\equiv1\pmod4}(2e_p+1)
\quad\text{on a labelled domain},\qquad
(L+1)/2\quad\text{allowing spacetime relabelling}.
```

Here is the count. The Gaussian integers admit Euclidean division by rounding the two components of a quotient, giving unique factorization. The prime $2$ ramifies as a unit times $(1+i)^2$. At an odd prime $p$, reduction modulo $p$ gives $`\mathbb F_p[t]/(t^2+1)`$. This is a field for $`p\equiv3\bmod4`$ and a product of two fields for $`p\equiv1\bmod4`$ by cyclicity of the multiplicative group. Thus in the first case the prime stays prime. In the second it splits into a pair of distinct conjugates of norm $p$ by unique factorization and multiplicativity of the norm. In $`n\overline n=D_0^2`$ the ramified and inert exponents in $n$ are fixed. Each split pair has $`2e_p+1`$ distributions. Multiplication by a unit accounts for the four labelled rotations identified in section 3. Conjugating $n$ reverses every distribution and has just one fixed class, giving the second formula.

| Imposed period factor $`D_0`$ | Labelled classes | With relabelling |
|---|---:|---:|
| $5$ | 3 | 2 |
| $7$ or $49$ | 1 | 1 |
| $`5\cdot13`$ | 9 | 5 |
| $5^N$ | $2N+1$ | $N+1$ |

For $`D_0=5,M=2`$, the vectors $5$ and $3+4i$ give different classes even with relabelling. The first has both components divisible by five, the second does not. The spatial period is an input. This count concerns imposed periods. It gives no physical selection rule for $7$ or $49$. The number of alternatives grows without bound across the family.

## An active test

The [expansion experiment](tilt.md) distinguishes the labelled classes using new initial data for the surrounding geometry. A [localized pulse](remote.md) can carry this information beyond its initial support.

## 6. Reproduction

Run `python3 -I -B metric/check_torus.py`. The [script](check_torus.py) checks the local rotation and normal equations, the spacetime curvature, descent signs, and independent enumeration of compact examples. See the [recorded output](torus_results.txt).
