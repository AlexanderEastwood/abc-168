# Gravity and every polynomial scalar can miss an arbitrary function

**Can an entire movie of spacetime miss a moving part of the detector, even while both gauge fields are active?** Yes. Here are two exact families in which any smooth function $`\alpha(u)`$ is allowed. Changing it leaves the full gravitational metric, the internal distance tensor $Q$ and every fully contracted polynomial in the curvature tensors and their derivatives unchanged on an open region. One gauge derivative with directions specified can reveal the function, including its sign with the orientation, band labels and axes fixed.

The mechanism involves a null direction. A boost can make the changing part of the wave as small as desired at the event. A continuous scalar that is independent of the observer cannot change under the boost. Keeping a frame or comparing transports retains more information.

These effects have important precedents. See [Coley, Hervik and Pelavas on the degeneracy of scalar curvature invariants](https://arxiv.org/abs/0901.0791), [Kuchynka, Theorems III.1–3, on gauge invariants](https://arxiv.org/pdf/1902.07281#page=5) and [Ortaggio and Pravda on null electromagnetic forms](https://arxiv.org/abs/1506.04538). Our question is about different **settings** in one fixed spacetime, with both gauge fields induced by the same Hopf map. At rank three each field even has nonzero scalar intensity. We do not impose an independent vacuum Yang–Mills equation.

## 1. Field equations

Use the [consistent Hopf sector](winding.md) of the [coupled Einstein model](beam.md), with $`\kappa,\sigma,\gamma>0`$, zero cosmological constant and unit sphere target. Let $`Q=\Phi^*g_{S^4}`$, $M=g^{-1}Q$, $`T=\mathrm{tr} M`$. The equations from the quadratic and quartic terms are

```math
\mathrm{Ric}=\kappa[(\sigma+\gamma T)Q-\gamma Qg^{-1}Q-\gamma (T^2-\mathrm{tr}(M^2))g/4],
```

```math
\Pi_{\Phi^\perp}\nabla_\mu\big([(\sigma+\gamma T)g^{\mu\nu}-\gamma Q^{\mu\nu}]\partial_\nu\Phi\big)=0 .
```

Here $`Q^{\mu\nu}`$ raises both indices with $g$, and the projection removes the radial component in $`\mathbb R^5`$. Rank means rank of $`d\Phi`$. A prime on a frame means $d/du$. In each case the frame evolves by a skew matrix, so an oriented orthonormal initial frame stays oriented and orthonormal. The number $w$ is a positive constant. All statements are local in spacetime, in fixed coordinate units.

## 2. Rank two for arbitrary positive couplings

Let $x>0$, $k>0$, $`k^2=2/(3\kappa\sigma)`$, $`\theta=k\log x`$, $w>0$, and

```math
g=dx^2+x^{2/3}(-2du\,dv+dy^2+Hdu^2),\qquad
H=-9\kappa w^2[\sigma x^{4/3}/8+\gamma k^2 x^{-2/3}/2].
```

Choose an oriented orthonormal moving frame $(A,B,E,F,N)$ in $`\mathbb R^5`$, satisfying

```math
A'=wE,\quad B'=wF,\quad E'=-wA+\alpha(u)N,\quad F'=-wB,\quad N'=-\alpha E.
```

The function $`\alpha`$ is arbitrary and smooth. Take $`\Phi=\cos\theta A+\sin\theta B`$. Then

```math
Q=(k/x)^2 dx^2+w^2du^2.
```

Here $T=(k/x)^2$, $`T^2=\mathrm{tr}((g^{-1}Q)^2)`$ and, with primes on $H$ denoting $x$ derivatives, the nonzero Ricci components are

```math
\mathrm{Ric}_{xx}=2/(3x^2),\qquad
\mathrm{Ric}_{uu}=-x^{2/3}(H''+H'/x)/2=\kappa(\sigma+\gamma T)w^2.
```

The sphere equation reduces to the tangent projection of $`\sigma\partial_x(x\Phi_x)/x`$ since $`\sqrt{|g|}=x`$ and the only other flux is independent of $v$ in the $v$ direction. This vanishes by the great-circle equation and $`x\,d\theta/dx=k`$. Both blocks have nonzero $`F_{ux}`$, though zero Lorentzian intensity. The [strict observer test](characteristics.md#2-a-sufficient-condition-for-causal-evolution) follows by making the $u$ component of a unit timelike observer small at fixed $x$ with zero $x,y$ components. The normalized energy can be arbitrarily small by also taking $x$ large.

In the positively oriented tangent basis

```math
P=-\sin\theta A+\cos\theta B,\quad D=\cos\theta E+\sin\theta F,\quad J=-\sin\theta E+\cos\theta F,\quad N,
```

the covariant derivative $`\mathcal D_u F_{ux}`$ is obtained by applying the relevant $`B_i`$ to

```math
(k/x)(w\alpha\cos\theta N\wedge P+w^2 D\wedge J).
```

Indeed the sphere derivative of $`\Phi_u`$ is $`w\alpha\cos\theta N`$ and that of $`\Phi_x`$ is $(k/x)wJ$. The spacetime connection corrections vanish since $`\Gamma^{\mu}_{uu}`$ has only the $x$ component and $`\Gamma^\mu_{ux}`$ has only the $u,v$ components. The Hopf curvature maps are parallel. In an adapted frame the horizontal Maurer–Cartan component obeys the torsion-free first structure equation for the block connection, which is metric, and the bracket giving $B$ is equivariant. Thus the induced connection on tangent vectors is Levi-Civita and the bracket is covariantly constant. Block squared norms of the derivative are

```math
(k/x)^2(w\alpha\cos\theta\pm w^2)^2/2
```

with plus for the coarse block, by the star identities. Subtract the fine result from the coarse. The answer is $`2(k/x)^2w^3\alpha\cos\theta`$. At any labelled $x$ with $`\cos\theta\ne0`$ it determines the signed function. The free spacetime indices are essential here.

## 3. Rank three with nonzero gauge intensity

Assume $`0<\kappa\sigma<1`$ and write $`b=2(1-\kappa\sigma)/(\kappa\gamma)`$, $`K=\kappa\gamma b^2/2`$. On a patch $`0<\theta<\pi/2`$ use

```math
g=-2du\,dv+(-Kv^2+H)du^2+b^{-1}(d\theta^2+\sin^2\theta\,d\phi^2),
```

```math
H=\frac{2\kappa(\sigma+2\gamma b)w^2}{3b}
\left(\log\sin\theta+\tfrac12\cos^2\theta\right).
```

Take $w>0$ and choose an oriented orthonormal frame $(A,B,C,D,E)$ with $B,C$ fixed and $A'=wD$, $`D'=-wA+\alpha(u)E`$, $`E'=-\alpha D`$. Put

```math
\Phi=\cos\theta A+\sin\theta(\cos\phi B+\sin\phi C).
```

Now $`Q=d\Omega_2^2+w^2\cos^2\theta\,du^2`$, $T=2b$ and $`T^2-\mathrm{tr}((g^{-1}Q)^2)=2b^2`$. Each block has Lorentzian gauge intensity $b^2$. With primes on $H$ denoting $`\theta`$ derivatives, the only nonzero Ricci components are

```math
\mathrm{Ric}_{uv}=K,\quad \mathrm{Ric}_{uu}=-K g_{uu}-b(H''+\cot\theta H')/2,\quad
\mathrm{Ric}_{\theta\theta}=1,\quad \mathrm{Ric}_{\phi\phi}=\sin^2\theta.
```

The angular Laplacian of $`(\log\sin\theta+\cos^2\theta/2)/3`$ is $`-\cos^2\theta`$. Thus the wave term is $`\kappa(\sigma+2\gamma b)w^2\cos^2\theta`$, exactly required, and the angular Ricci coefficient follows from $`\kappa(\sigma+\gamma b/2)=1`$. The sphere divergence is tangentially zero because the angular part is $`(\sigma+\gamma b)b\Delta_{S^2}\Phi`$ normal to the image and the null flux has zero $v$ derivative. The strict observer condition again follows by a boost. The logarithmic behavior at the poles makes this a patch statement only.

At $v=0$, $`\mathcal D_u F_{u\theta}`$ is the image of $`w\alpha\cos\theta E\wedge\Phi_\theta`$. Indeed the other angular tangent component of $`\nabla^{S^4}_u\Phi_u`$ is along $`\Phi_\theta`$, and $`\nabla^{S^4}_u\Phi_\theta`$ lies along $D$. The spacetime terms vanish since $`\Gamma^\mu_{uu}`$ has only $`\theta`$ component at $v=0$ and $`\Gamma^\mu_{u\theta}`$ has only $v$ component. Hence the sum of squared norms is $`w^2\alpha^2\cos^2\theta`$. For signed information, pair the same derivative with $`F_{u\phi}`$. The latter comes from $`w\cos\theta D\wedge\Phi_\phi`$. In the positive tangent order $`(\Phi_\theta,\Phi_\phi/\sin\theta,D,E)`$ the coarse pairing minus the fine one is $`-w^2\alpha\cos^2\theta\sin\theta`$. This reads the signed function throughout the indicated angular patch at $v=0$.

## 4. Why scalar contractions miss the function

For either example, fix an arbitrary event and pull back by

```math
u\mapsto u_0+\lambda(u-u_0),\qquad v\mapsto v_0+\lambda^{-1}(v-v_0),\quad \lambda>0.
```

Only the germ is needed. The event is fixed, so every gauge-invariant spacetime scalar obtained by polynomial contractions of Riemann, the two gauge curvatures, and any finite number of covariant derivatives is unchanged. The pulled-back jets of every finite order converge as $`\lambda\downarrow0`$ to the metric with $H=0$ (and $`-K(v-v_0)^2`$ replacing $-Kv^2$ at rank three), with map an ordinary great circle or equatorial two-sphere at fixed $`u_0`$. These limiting maps are related by orientation-preserving constant rotations, so the limiting gauge data are equivalent under changes of block frame. One can work in regular local target frames at the fixed event throughout. Continuity of every such contraction proves that it misses $`\alpha`$ entirely. At rank two all contractions containing a gauge curvature or its derivatives vanish. The frame-dependent readings use extra labelled vectors. Even compactly supported changes in $`\alpha(u)`$ are possible, with a common initial frame at an earlier $`u_0`$. Equality on a past null region does not imply equality of data on a full Cauchy surface.

**Invariant tensor test without specified axes.** For $`\alpha\equiv0`$ the map lies in a fixed totally geodesic equatorial $S^3$. Thus all differences between the two block Gram tensors of $F$ and $`\mathcal D F`$ vanish, since the involved bivectors lie in a three-plane and the target volume annihilates them pairwise. At rank two the six-index block difference of $`\langle\mathcal D F,\mathcal D F\rangle`$ has component $(uux,uux)$ equal to $`2(k/x)^2 w^3\alpha\cos\theta`$. At rank three the five-index block difference of $`\langle\mathcal D F,F\rangle`$ has component $`(uu\theta,u\phi)`$ of magnitude $`w^2|\alpha|\cos^2\theta\sin\theta`$ at $v=0$. Vanishing versus nonvanishing is intrinsic even allowing coordinate relabelling. The distinction from scalar polynomial contractions is that no spacetime indices are contracted here. Also when $`\alpha`$ is nonzero on an interval, varying the angles or $x$ and differentiating the moving frames spans the full five ambient axes, excluding equivalence to the $`\alpha\equiv0`$ solution by target isometry and relabelling. This span argument alone does not compare two arbitrary nonzero profiles.

The [path comparison](wilson.md) recovers the signed functions using one labelled band and quantifies the best precision under bounded trace errors.

## 5. Reproduction and limits

Run `python3 -I -B metric/check_silent.py`. The [exact checks](check_silent.py) compute the connection and Ricci tensor from rational metric derivatives and compare with the stress. At rank three one can set $H$ at the sample by an additive constant. The script also checks the two chiral tests in the signed tangent bases. See the [results](silent_results.txt). The proof for all contraction orders is the boost argument above.

The examples keep the gravitational metric fixed while changing the matter solution. They rely on an Einstein equation supplied in advance. Neither a complete global spacetime nor a gravitational theory deduced from the arithmetic is claimed.
