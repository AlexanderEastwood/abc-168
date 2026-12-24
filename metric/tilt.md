# Changing only the expansion reveals the hidden angle

The [expanding torus](torus.md) permits different settings with identical gravitational and gauge histories. Can a change in the surroundings read the difference **without pushing directly on the setting**? Yes. Keep the initial spatial metric and the setting data fixed. Give the first two directions slightly different expansion rates. Two numbers from a single gauge block, or two later-order numbers from gravity alone, recover the entire labelled angle modulo its exact target symmetry.

This is a comparison of preparations in the supplied Einstein–Hopf model, on the same marked torus with the same clock and axes. It assumes the ability to vary the expansion data subject to the gravitational constraints. There is no claim that such control is available in nature.

## 1. A constraint-preserving change

Use the notation of [the torus solution](torus.md#2-an-exact-expanding-solution). On a slice of fixed $a$, let $t$ be proper time along initially orthogonal geodesics and transport the spatial coordinates along them. Thus $g=-dt^2+h(t)$ and initially

```math
h(0)=\mathrm{diag}(a^2,a^2,f),\qquad
\tfrac12 h(0)^{-1}\dot h(0)=\mathrm{diag}(H_x,H_y,H_z).
```

Start with any allowed $`\Phi_\theta`$ and zero initial velocity. The normal energy density is $`\rho=\sigma/a^2+\gamma/(2a^4)`$ and momentum vanishes. Choose

```math
H_x=H+\epsilon,\quad H_y=H-\epsilon,\quad H=\sqrt f/a,\qquad
H_z=\frac{\kappa\rho-H_x H_y}{2H}.
```

The amplitude $`\epsilon`$ can be a constant or any smooth function of $z$, even one supported on a short arc of the third circle. The initial spatial metric is flat. The momentum constraints in the $x,y$ directions vanish by translation invariance. In the $z$ direction the only derivative is $`-\partial_z(H_x+H_y)=0`$. The Hamiltonian constraint is exactly $`H_xH_y+H_yH_z+H_zH_x=\kappa\rho`$. Where $`\epsilon`$ vanishes on an open initial region, the solution there agrees with the unperturbed solution in its domain of dependence. For $`\epsilon\ne0`$ the change in $`H_z`$ is only $`\epsilon^2/(2H)`$. All these data pass the [strict observer test](winding.md#2-which-part-of-the-curvature-does-gravity-see), giving local smooth solutions.

Write $r=a^{-2}$ and set

```math
\Delta=\left.\frac{d}{dt}(h^{xx}-h^{yy})\right|_0=-4r\epsilon,\qquad
\lambda=\frac{\sigma\Delta}{\sigma+2\gamma r}.
```

The couplings $`\kappa,\sigma,\gamma`$ are positive while $`\lambda`$ can have either sign. The initial derivative signal is linear in the local value of $`\epsilon`$. The inversion becomes poorly conditioned as the expansion becomes symmetric.

## 2. Where the angle enters

Use $`T_i=\partial_i\Phi_\theta`$ for $i=x,y$ at the initial slice and use $N$ from the torus frame. In these axes the sphere Hessian is $`B_{ij} N`$ with

```math
B=\begin{pmatrix}
-\cos 2\theta & \sin 2\theta\\
\sin 2\theta & \cos 2\theta
\end{pmatrix}.
```

The sign of the off-diagonal entry is for $`X=x\cos\theta-y\sin\theta`$, $`Y=x\sin\theta+y\cos\theta`$.

At rest the setting equation has acceleration coefficient

```math
\mathcal A=(\sigma+\gamma\mathrm{tr}S)I-\gamma S,\qquad
S=\sum_{i,j}h^{ij}\partial_i\Phi\otimes\partial_j\Phi .
```

Indeed the time flux in the projected divergence equation is $`-\mathcal A\,\partial_t\Phi`$. The velocity dependence in the spatial flux besides the ordinary spatial derivatives is quadratic in $`\partial_t\Phi`$. On this slice the spatial source is the contraction of $`B_{ij}N`$ with

```math
W=\sigma P+\gamma\det(P)I_2,\qquad P=(h^{ij})_{i,j=x,y}.
```

This is the [two-plane identity](torus.md#what-the-dynamical-equations-add) since the gradient basis is orthonormal. The spatial metric coefficients and their first time derivatives are independent of $x,y$ at zero. The $z$ flux and its first time derivative vanish because the setting is independent of $z$ initially, its velocity vanishes, and the spatial metric and its first time derivative have no mixed $z$ entries. The initial spatial gradients of $`\partial_t\Phi`$ vanish. Initially $`P=r I_2`$, so $`\mathrm{tr}(WB)=0`$ and $`\partial_t^2\Phi=0`$. Differentiating once, derivatives of the acceleration coefficient and volume factors multiply zero. The scalar part of $`\dot W`$ drops out against $`\mathrm{tr}B=0`$. The remaining source is $`-\sigma\Delta\cos 2\theta\, N`$. Thus at $t=0$

```math
\partial_t^3\Phi=-\lambda\cos 2\theta\,N.
```

Ordinary derivatives of the ambient vector in $`\mathbb R^5`$ agree with these covariant derivatives because the first two time derivatives vanish here.

## 3. Two numbers from gravity

The pullback metric $Q$ agrees with $`Q_0=dx^2+dy^2`$ through second order in $t$. Its spatial third derivative in the $x,y$ block is

```math
Q^{(3)}_{ij}=2\lambda\cos 2\theta\,B_{ij}.
```

Indeed $`\langle\partial_i N,T_j\rangle=-B_{ij}`$. The $tt$ component begins at order four and the $zz$ component has zero third derivative.

For the gravitational readout define $`\mathcal E(g,Q)`$ to be the specified Einstein source for Ricci,

```math
\mathcal E(g,Q)=\kappa\left[
(\sigma+\gamma s)Q-\gamma Qg^{-1}Q
-\tfrac{\gamma}{4}(s^2-\mathrm{tr}[(g^{-1}Q)^2])g
\right],\qquad s=\mathrm{tr}(g^{-1}Q).
```

Form the residual $`Z=\mathrm{Ric}(g)-\mathcal E(g,Q_0)`$ using the measured metric and the known initial profile metric held fixed in the transported coordinates. This requires no knowledge of $`\theta`$. The two inputs to $`\mathcal E`$ differ only at third and higher orders in $Q$. At order three the spatial variation has zero trace in the two-plane, so both trace variations vanish. Moreover $`\delta(Qg^{-1}Q)_{ij}=2r\,\delta Q_{ij}`$ there. Consequently

```math
Z^{(3)}_{xx}=-\kappa\sigma\lambda(1+\cos 4\theta),\qquad
Z^{(3)}_{xy}=\kappa\sigma\lambda\sin 4\theta .
```

At any point with $`\epsilon(z)\ne0`$, these two readings recover the angle modulo $`\pi/2`$, precisely the equivalence on labelled configurations. The earlier metric jets are common. Indeed $Q$ agrees through order two and the spatial Einstein equations with common initial metric and velocity fix the metric through order four recursively. Curvature through order two therefore agrees. This explains why a short record of the initial gravitational field can miss the distinction.

## 4. Two numbers from either gauge block

Let $`\mathcal D`$ include the gauge and spacetime connections. In the coordinate frame above set

```math
L_i=\big\langle \mathcal D_i F_{xy},\mathcal D_t^2 F_{ty}\big\rangle,\qquad i=x,y,
```

using $`-\mathrm{tr}`$ in **one** of the two labelled blocks. Both choices give the same answer. Write $`\mathcal B`$ for the parallel Hopf curvature map of that block. At zero,

```math
\begin{aligned}
\mathcal D_i F_{xy}&=\mathcal B(B_{ix}N\wedge T_y+B_{iy}T_x\wedge N),\\
\mathcal D_t^2 F_{ty}&=\mathcal B(-\lambda\cos 2\theta\, N\wedge T_y).
\end{aligned}
```

Spatial Christoffel terms either vanish or multiply initial electric curvature, which is zero. The terms from temporal differentiation vanish because $`F_{ti}`$ and $`\mathcal D_t F_{ti}`$ vanish and $`\Gamma^\mu_{tt}=0`$. Parallelism follows from the equivariant bracket giving the Hopf curvature and the torsion-free tangent connection.

The bivectors in these two formulas lie in a three-plane. The four-form term in the [Hopf Gram identity](winding.md#2-which-part-of-the-curvature-does-gravity-see) vanishes, leaving one half of the ordinary inner product. Therefore

```math
L_x=\frac{\lambda}{4}(1+\cos 4\theta),\qquad
L_y=-\frac{\lambda}{4}\sin 4\theta .
```

Equivalently $`Z^{(3)}_{xi}=-4\kappa\sigma L_i`$. The active test ties an initially hidden geometric distinction to two independently defined signals. Each signal uses labelled directions. The unperturbed histories remain exactly indistinguishable. A [separate experiment](remote.md) sends the signal to an observer initially outside the changed region.

For a [generalization to minimal surfaces](surface_probe.md), the relevant quantity is the difference between the squared radii of a curvature ellipse.

## 5. Reproduction

Run `python3 -I -B metric/check_tilt.py`. The [exact checks](check_tilt.py) use rational rotations, compare the two tensor readouts, and test the constraints and response coefficients. See the [recorded results](tilt_results.txt).
