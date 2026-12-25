# Perturbative homogeneity in an intrinsic coordinate system

[Linear rank theorem](README.md) · [Multiplier variations](multipliers.md) · [Off-diagonal reduction](covariant.md) · [Symbolic checks](formal.py) · [Output](formal_results.txt)

**Statement.** Work on a time interval times a fixed three-torus, in the determinant theory defined below. Start at a positive diagonal anisotropic solution in unit densitized lapse with zero shift and temporal potential. Allow changes of spacetime coordinates and local complex orthogonal gauge transformations connected to the identity. No boundary frame or prescribed time slicing is held fixed.

* Every formal one-parameter solution with smooth periodic coefficients can be made spatially homogeneous to every order by a formal change of coordinates and internal frame.
* For an actual family jointly real analytic in time, space and the real parameter, the change can be made jointly real analytic. For sufficiently small parameters every family member is then spatially homogeneous in these coordinates.

Both statements are local in time on a sufficiently thin slab containing the whole spatial torus. The fields, including the multiplier four-form, satisfy the equations throughout an open time interval. The analytic assertion assumes joint real analyticity of all fields and multipliers on a neighborhood of parameter zero. The background normalized diagonal entries must not all coincide. Two equal entries are allowed. Homogeneous coefficients may vary with time and need not stay diagonal. This is a statement about families through the given solution. The parameter argument alone does not exclude solutions outside such families or flat remainders in a merely smooth family. A separate [smooth neighborhood argument](smooth.md) addresses that gap under a strong smallness assumption.

## Which equations are imposed?

Use the covariant equations [Krasnov and Mitsou, (5.19)](https://arxiv.org/pdf/2012.05706v2#page=21), in their [determinant case (4.29)](https://arxiv.org/pdf/2012.05706v2#page=13). Write $\psi$ for the symmetric matrix with upper internal indices, $F$ for the curvature of the complex connection $A$, and $\Sigma=F\psi^{-1}$ for the two-forms in row notation. The auxiliary equation (5.21) of the different action (5.20) is outside this system. The derivative of the normalized Hamiltonian on $\det\psi=-1$ is $-\psi^{-1}$ because the derivative of $1+\det\psi$ has determinant one there. With $\varphi$ the real multiplier four-form, the equations used here are

```math
 D_A\Sigma=0,\qquad
 \frac{i}{2}F^i\wedge F^j=-\varphi\psi^{ij},\qquad
 \det\psi=-1,\qquad F^i\wedge\overline{F^j}=0 .
```

They are preserved by real spacetime pullback and local $\mathrm{SO}(3,\mathbb C)$ transformations. We impose the equations throughout an interval. Imposing a finite list of initial rows alone would not justify the argument.

**Reduction to the rank calculation.** Following [the spatial decomposition (3.1)–(3.3)](https://arxiv.org/pdf/2012.05706v2#page=7), use spatial rows and let $B,E$ be the spatial duals of $F,\Sigma$, with $B=E\psi$. Set $Q=-EB^T$, $M=F_0B^{-1}$, with $(F_0)_a=F_{0a}$, and $\varphi=f\,dt\wedge d^3y$. Invertibility and nonzero $f$ hold on the chosen branch, also formally. The two wedge identities give

```math
 B^T(M^T+\overline M)\overline B=0,\qquad
 i B^T(\operatorname{sym} M)B=-f\psi,\qquad
 \operatorname{sym} M=-if Q^{-1}.
```

Hence $Q$ is real symmetric and the skew part of $M$ is real. Also $\det Q=(\det E)^2$ so $\det E$ is real on the positive branch. Put $\operatorname{skew} M=-[s]_\times$ and $\widehat N=f/\det E$. Then

```math
 F_0=i\widehat N\operatorname{cof}E-[s]_\times B,\qquad
 \Sigma_0=-i\widehat N\operatorname{cof}B-[s]_\times E .
```

Indeed $Q^{-1}B=-E^{-T}$ by symmetry and $\det B=-\det E$. Thus the shift and densitized lapse are real. The spatial closure equation is Gauss. Symmetry of $Q$ and $\det E+\det B=0$ give the remaining canonical constraints. The evolution follows from $\dot A_a=(F_0)_a+D_a A_0$ and $\dot E=D_A\times\Sigma_0-A_0\times E$, where the last cross product acts internally on each row. The shift terms are spatial Lie derivatives plus the internal rotation with parameter $s^a A_a-A_0$ after including the temporal potential, using Gauss. For $A_a=iX_a$, the identity $iD_A\times=i\operatorname{curl}-J(X)$ gives the [stated evolution](ranks-review.md) when the multipliers take their background values. All these identities apply in the new coordinates as well. In particular, setting $\theta=s^a A_a-A_0$ gives the following equations on Gauss data, with the full covariant derivative of the rotation parameter as derived [directly from curvature](covariant.md).

```math
 \dot A=i\widehat N\operatorname{cof}E+\mathcal L_s A-D_A\theta,\qquad
 \dot E=-iD_A\times(\widehat N\operatorname{cof}B)+\mathcal L_s E+\theta\times E .
```

## Fix three freedoms, in order

**Time.** Use the spacetime scalar $\tau=\operatorname{Re}\operatorname{tr}\psi$. On the background let $m=\det X$ and denote the diagonal entries of $\psi$ by $p_i$. In background canonical time the [diagonal evolution](ranks-review.md) gives

```math
 \dot\tau_0=m\sum_{i\lt j}(p_i-p_j)^2>0 .
```

Here $p_i=-m/(X_iE_i)$ so the inequality is exactly anisotropy. Use the new time $t=\tau_0^{-1}(\tau)$, keeping the old spatial labels temporarily. This fixes $\tau=\tau_0(t)$ and leaves the background unchanged. The inverse function construction works formally or analytically. Restrict to an interior compact time interval, shrinking it if necessary. Compactness and strict positivity on the background bound the time derivative away from zero and keep $Q$ positive definite on the new slices for sufficiently small real parameters. This gives a single perturbed slicing on the whole torus. For analytic continuation take real and imaginary parts as real variables before complexifying.

**Spatial coordinates.** In these time slices let $K=Q/(\det Q)^{1/4}$ using the positive root. Since $Q$ is a contravariant tensor density of weight two, $K$ has weight one. For each spatial direction solve for a periodic mean-zero $u^b$ such that

```math
 \partial_a\left(K^{ac}\partial_c(y^b+u^b)\right)=0.
```

Use $y^b+u^b$ as the new torus coordinates. The increments have the original periods. In this chart $\partial_a K^{ab}=0$ by the density transformation law. Formally the equation at each order is an invertible constant-coefficient elliptic equation on mean-zero functions with divergence source. These coordinates start at the identity.

For the analytic assertion, shrink the interval and parameter range and take a common positive spatial strip width $\delta$ small enough that the Fourier norm $\sum_k e^{\delta|k|}|\widehat h(k)|$ is finite for the coefficients, also for nearby complex times and parameters. This follows by analytic extension on the compact spatial torus and shifting the Fourier contours in a slightly wider strip. The norm is submultiplicative. With $K_0(t)$ the background, the operator

```math
 \mathcal P_t=\nabla(\partial_a K_0^{ac}(t)\partial_c)^{-1}\operatorname{div}
```

uses the mean-zero inverse and has uniformly bounded multiplier $kk^T/(k^TK_0 k)$ for $k\ne0$, zero at the origin. Positivity at real times gives the same bound up to a constant in a smaller complex neighborhood. Solve for $\nabla u^b$ by the Neumann series in

```math
 \nabla u^b=-\mathcal P_t\big[(K-K_0)(e_b+\nabla u^b)\big].
```

The coefficient difference is small in that norm. Uniform convergence, Fourier integration of the gradient with zero mean, and the analytic inverse function theorem give a jointly analytic change of coordinates. Smallness of the gradient and degree one give global invertibility on each torus slice.

**Internal frame.** In the resulting coordinates use the local rotation $O=(EE^T)^{-1/2}E$ acting as $E\mapsto EO^T$. It is complex orthogonal of determinant one near the background and makes $E$ symmetric. The square root near the positive diagonal is analytic, since its linearization as an inverse to squaring divides entries by sums of positive diagonal values. This gauge leaves $\tau$ and $Q$ unchanged.

## Why the normalized family has no nonzero spatial modes

Induct on the parameter order. Suppose all lower coefficients of the fields and multipliers are spatially homogeneous throughout the interval. In the current coefficient all nonlinear source terms from lower coefficients are then homogeneous, including their time derivatives. At any nonzero frequency the current coefficient consequently solves the homogeneous **linearized** equations about the original background with allowed multiplier variations. Reality is imposed throughout time, so its first three derivatives vanish as well. By the [rank theorem](README.md) and [multiplier argument](multipliers.md), at every time the coefficient of $(X,E)$ at this frequency is in the span of the [generator columns](spatial.md).

Here these columns have an actual spacetime interpretation. For a real vector field $n\partial_t+v$ and an internal rotation, take the Lie derivatives of the connection and two-forms and add the infinitesimal internal transformation. On the background the temporal part gives

```math
 \delta_n X=n\dot X,\qquad
 \delta_n E=n\dot E+[\nabla n]_\times\Sigma_0
            =n\dot E-i[\nabla n]_\times\operatorname{cof}B.
```

Indeed $A_0=0$ there and the spatial pullback of the two-form contains the gradient term. Fourier transformation gives exactly the lapse column, including its opposite sign in the conjugate sector. The spatial and internal parts are the Lie derivative and rotation columns. Reality of the spacetime vector follows by pairing opposite frequencies as in [spatial reconstruction](spatial.md). The normal parameter $n$ and the three components of $v$ are shared by the two sectors. There are two independent rotation triples in the complexified calculation. This accounts for exactly ten columns. We need this identification only at the background. The rank statement applies at each time here and to every nonzero transformed lattice frequency, including eigenvectors and the repeated-entry case.

Now impose the linearized coordinate and frame conditions on this span.

1. The scalar varies by $n\dot\tau_0$ since the background is homogeneous and trace is invariant under internal rotations. It is computed from the spatial fields alone via $\psi=E^{-1}B$. Thus $n=0$.
2. Only a spatial Lie derivative contributes to $\delta K$. In the background chart this gives
```math
 \delta K=(\operatorname{div}v)K_0-(Dv)K_0-K_0(Dv)^T,\qquad
 \partial_a\delta K^{ab}=-K_0^{ac}\partial_a\partial_c v^b .
```
The harmonic condition therefore gives $(k^TK_0k)v=0$ and $v=0$.
3. An internal rotation with parameter $\theta$ gives $\delta E=-E[\theta]_\times$. Its antisymmetric entries are proportional to $(E_i+E_j)[\theta]_{\times,ij}$. Symmetry and positivity force both rotation triples in the doubled system to vanish.

Thus the spatial field coefficient has no nonzero mode, throughout the time interval. Its time derivative also has none. The evolution equation at that order now sets the multiplier source to zero. Its [ten columns are independent](multipliers.md) at nonzero frequency, so the multiplier coefficient is homogeneous as well. The algebraic formulas recover $\psi,f,A_0$ and the temporal two-form components with the same property. This completes the induction, starting from the unaltered diagonal background.

For the analytic family the normalized fields are jointly analytic. Every spatial derivative vanishes to all orders in the parameter and hence vanishes locally identically, uniformly after shrinking to a compact time subinterval. This gives the asserted homogeneity. In the smooth category the same argument gives homogeneous Taylor coefficients after formal normalization. It does not control a difference flat in the parameter.

The [script](formal.py) tests the temporal signs, the scalar variation including spatial curl, the harmonic symbol and the internal rotation test. The analytic and induction arguments are in the text. The result assumes the stated covariant equations, a nonsingular branch, the torus topology and freedom to change the slicing. It supplies neither a neighborhood theorem for arbitrary initial data nor a count of nonlinear degrees of freedom.
