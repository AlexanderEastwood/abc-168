# Can the detector wave gravitate?

The [perturbation test](characteristics.md) shows that both beam constructions have locally causal evolution under the composite action. It also gives a pair with identical gravitational and gauge backgrounds but different response to disturbances.

**Yes, locally, if we supply Einstein gravity.** We give an exact solution in which the detector settings and the gauge curvature made from them both contribute stress. The same settings and the same gauge field also allow two freely adjustable gravitational tidal signals. Thus this construction leaves independent gravitational data to be specified.

There is a cost. A familiar flat wave front fails as soon as the detector's own positive energy is included. A curved front works locally. Under the assumptions below a nonzero gauge wave cannot have both a complete front and bounded or finite transverse gauge energy.

## 1. The coupled model

Use a four-dimensional Lorentzian spacetime with metric $`g_{\mu\nu}`$ of signature $(-+++)$, a wave map $q$ with positive target metric and a fixed connection on that target. Write $`X_\mu=\partial_\mu q`$, $`Q_{\mu\nu}=\langle X_\mu,X_\nu\rangle`$ and $`F_{\mu\nu}=B_q(X_\mu,X_\nu)`$ for the curvature of the pullback connection. For the five-level model use the [metric and splitting action](../geometry/README.md) and either of its comparison laws. On the compact gauge algebra the inner product is $`-\mathrm{tr}(AB)`$.

Add the following action, with positive constants $`\kappa,\sigma,\gamma`$ and zero cosmological constant,

```math
S=\int\sqrt{-\det g}\left[
 \frac{R}{2\kappa}
 -\frac{\sigma}{2}g^{\mu\nu}Q_{\mu\nu}
 -\frac{\gamma}{4}\langle F_{\mu\nu},F^{\mu\nu}\rangle
\right]d^4x .
```

Only the settings and spacetime metric are independent fields. For fixed metric the variation of the last term through the connection pairs $`\delta A_\nu`$ with $`\gamma D_\mu F^{\mu\nu}`$ after integration by parts. Thus any configuration satisfying **both** the ordinary wave-map and source-free Yang–Mills equations is stationary in $q$ under compactly supported variations. This is sufficient. General solutions of the composite variation need not satisfy the two equations separately.

At fixed $q$, the connection has no spacetime metric dependence. The trace-reversed metric equation in four dimensions is

```math
R_{\mu\nu}=\kappa\left[\sigma Q_{\mu\nu}+\gamma T_{\mu\nu}\right],
\qquad
T_{\mu\nu}=\langle F_{\mu\alpha},F_\nu{}^\alpha\rangle
-\tfrac14g_{\mu\nu}\langle F_{\alpha\beta},F^{\alpha\beta}\rangle .
```

The Yang–Mills stress is traceless. Trace reversal removes the metric trace term from the scalar stress. The coupling constants, action, dimension and signature are all inputs.

## 2. Why a flat front fails

Suppose $`R_{\mu\nu}=\rho\,k_\mu k_\nu+b\,g_{\mu\nu}`$ at a point, with $k$ null. This includes waves with a parallel null vector and a flat transverse plane in the metric of section 3. Even a pure trace modification of the metric equation cannot help here.

Take $`K=k^\sharp`$, a second null vector $N$ with $g(K,N)=-1$, and orthonormal transverse vectors $`e_1,e_2`$. The $KK$ equation is a sum of nonnegative terms,

```math
0=\sigma\|X_K\|^2+\gamma\sum_i\|F_{K i}\|^2 .
```

In particular $`X_K=0`$. The pullback condition now gives $`F_{K\mu}=0`$ for **every** $`\mu`$. Add the $KN$ and $ii$ equations for either fixed transverse index. All metric trace terms cancel and we get

```math
0=\sigma\|X_i\|^2+\gamma\sum_j\|F_{ij}\|^2 .
```

Thus $dq$ has rank at most one and $F=0$. This is a pointwise obstruction. It does not need the matter equations. For an independent gauge field the step from $`X_K=0`$ to the pullback restrictions on $F$ would be unavailable. In particular the standard [Güven solutions](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.19.471) with only gauge stress do not face this additional condition.

## 3. A local solution with both sources

Use the [noncommuting detector wave](../geometry/beam.md), with transverse coordinates now called $`s,\theta`$ and with the choice $`s+i\theta=x+iy`$ in that note. Let $m=m(u)$ be any smooth real pulse and take $a=m(1,0)$, $b=m(i,1)$. Write $`A_1,A_2`$ for the two fixed fine generators there. Up to the exact central phase,

```math
A=m e^s(\cos\theta\, A_1+\sin\theta\, A_2)\,du .
```

Use the metric

```math
d\ell^2=-2\,du\,dv+W(u,s,\theta)\,du^2
+e^{2\psi(s)}(ds^2+d\theta^2).
```

Neither the wave-map nor the vacuum gauge equation changes. In both divergences the transverse volume factor $`e^{2\psi}`$ cancels the inverse transverse metric. All fields are independent of $v$, and $g^{uu}=0$. This uses two transverse dimensions.

The only nonzero entries of the setting tensor are

```math
Q_{ss}=Q_{\theta\theta}=2,\qquad
Q_{uu}=m^2 e^{2s}(9+\cos 2\theta).
```

Indeed the $u$ component of the full frame derivative has norm squared $12m^2 e^{2s}$. Removing its block anti-Hermitian part subtracts $`2m^2 e^{2s}(\cos^2\theta+2\sin^2\theta)`$. The remaining entries are orthogonal to both transverse generators. The curvature is null and the gauge stress has only

```math
T_{uu}=e^{-2\psi}\left(\|F_{su}\|^2+\|F_{\theta u}\|^2\right)
=6m^2 e^{2s-2\psi}.
```

Write $`\Delta=\partial_s^2+\partial_\theta^2`$. The nonzero Ricci components can only be

```math
R_{ij}=-(\Delta\psi)\delta_{ij},\qquad
R_{uu}=-\tfrac12 e^{-2\psi}\Delta W .
```

For example, in addition to the transverse Christoffel symbols one has $`\Gamma^v_{uu}=-W_u/2`$, $`\Gamma^v_{ui}=-W_i/2`$ and $`\Gamma^i_{uu}=-e^{-2\psi}W_i/2`$. The transverse trace of the covariant Hessian gives the second formula.

Consequently the following choices solve every component,

```math
\psi=-\kappa\sigma s^2,\qquad
\Delta W=-2\kappa m^2 e^{2s}\left[\sigma e^{2\psi}(9+\cos 2\theta)+6\gamma\right].
```

For an explicit profile take $`W=m(u)^2[w_0(s)+w_2(s)\cos 2\theta]`$. Define

```math
f_0(s)=-2\kappa e^{2s}(9\sigma e^{2\psi(s)}+6\gamma),\qquad
f_2(s)=-2\kappa\sigma e^{2s+2\psi(s)} .
```

Then

```math
w_0(s)=\int_0^s(s-r)f_0(r)\,dr,\qquad
w_2(s)=\int_0^s\frac{\sinh(2(s-r))}{2}f_2(r)\,dr .
```

Differentiating gives $`w_0''=f_0`$ and $`w_2''-4w_2=f_2`$. This solves the coupled system, including the energy of the settings, with full local fine $SU(3)$ holonomy wherever $`m\ne0`$. With the pulse off, the transverse setting gradients and the spatial curvature remain.

The [two-path experiment](../geometry/beam.md#5-a-two-path-signal-with-no-discarded-runs) carries over. During the two unit-integral pulses use the positions $`(s,\theta)=(\log(\pi/2),0)`$ and $`(\log(\pi/\sqrt2),\pi/2)`$ in opposite orders on the two arms. A common sufficiently large $dv/du$ keeps both paths timelike on this compact part of the geometry. Any additional scalar phase from different travel times leaves the zero overlap unchanged. This assumes ideal routing and negligible probe stress.

Related constructions include [Coleman's gauge waves](https://www.sciencedirect.com/science/article/pii/0370269377903446), the [curved Yang–Mills profiles reviewed by Fuster](https://arxiv.org/pdf/gr-qc/0511134#page=2) and the nonplanar fronts in [Bonga and Dotti's Einstein sigma models](https://arxiv.org/abs/2201.00671). Here the same $q$ produces both matter terms. We make no priority claim for this particular realization.

### Both blocks in the coupled model

The [second detector solution](../geometry/beam.md#6-can-the-same-method-reach-both-blocks-and-the-relative-phase) also admits gravity with both sources. In this paragraph use its $x,y,z,T,M,b,C$ notation. The transverse setting metric is $2(dx^2+dy^2)$. The shift in $z$ ensures that $`Q_{ux}=Q_{uy}=0`$. Indeed cyclicity gives

```math
\mathrm{tr}(T^\dagger C(z))=\mathrm{tr}(T^\dagger M)=25i/7 .
```

The tangent in the $u$ direction is obtained by removing the block anti-Hermitian part from $b'(C-25iT/14)$. The subtraction inside the parentheses makes the complex trace pairing with $T$ zero. Removing the block part cannot change either real pairing with $T,iT$.

Take $`\psi=-\kappa\sigma y^2`$ and use $x,y$ in the transverse metric. As above, it only remains to solve

```math
(\partial_x^2+\partial_y^2)W=
-2\kappa\left[\sigma e^{2\psi}Q_{uu}
+\gamma(\|F_{xu}\|^2+\|F_{yu}\|^2)\right].
```

For an explicit prescription, expand the right side in $e^{inx}$. Only $`|n|\le4`$ occur since $e^{zT}$ uses frequencies $`0,\pm1`$ and the source is quadratic in the conjugated matrices and their derivatives. For coefficient $`f_n(u,y)`$ take

```math
W_n(u,y)=\int_0^y K_n(y-r) f_n(u,r)\,dr,\qquad
K_n(t)=\begin{cases}\sinh(nt)/n&n\ne0,\\ t&n=0.\end{cases}
```

Then $`W_n''-n^2 W_n=f_n`$ in $y$. Combining conjugate coefficients gives a real smooth local metric. The full paired connection, the settings and this metric solve all three equations. The same harmonic freedom discussed next applies with transverse coordinates relabeled.

## 4. What the settings leave undetermined

Add to $W$ any profile

```math
\delta W=\alpha(u)(s^2-\theta^2)+2\beta(u)s\theta .
```

It is transverse harmonic, so the full equations still hold. The detector history, gauge connection and the two tensors $Q,T$ in the trace-reversed equations stay fixed. At $`s=\theta=0`$ the metric and all its first derivatives also agree. The central observer $v=u/2$ has proper time $u$ for the displayed solution and this entire family of additions.

The transverse tidal matrix changes there by

```math
\delta R_{uiuj}=-\tfrac12\partial_i\partial_j\delta W
=-\begin{pmatrix}\alpha&\beta\\ \beta&-\alpha\end{pmatrix}_{ij}.
```

Both independent trace-free tidal components are arbitrary functions even with the same internal transport. The observer and transverse axes are identified at the central line. This is a difference in geodesic deviation and cannot be removed by a coordinate relabeling preserving that observer and frame. Thus coupling the detector to gravity is possible while deriving the gravitational history from the detector alone still fails in this example.

## 5. Why the solution is local

For the first solution the scalar curvature is $`R=4\kappa\sigma e^{2\kappa\sigma s^2}`$. It diverges at both ends $`s\to\pm\infty`$. Each end is only a finite proper distance away from zero along a transverse geodesic with $`u,v,\theta`$ fixed,

```math
\int_0^\infty e^{-\kappa\sigma s^2}\,ds
=\frac{\sqrt\pi}{2\sqrt{\kappa\sigma}}.
```

The following restriction explains why simply repairing the remote end while retaining a bounded gauge beam is difficult.

**Complete-front theorem.** Take the metric of section 3 with the transverse term replaced by any smooth Riemannian metric $`h_{ij}(u,x)\,dx^i dx^j`$, independent of $v$, and take $W=W(u,x)$. There are no $`du\,dx^i`$ terms. Assume smooth fields satisfying the stated metric equation, the pullback relation and the source-free Yang–Mills equation in a neighborhood of the front. At a fixed $u$ suppose the connected transverse surface is complete without boundary. If the transverse gauge energy density defined below is bounded or integrable on that surface, then the gauge curvature vanishes on that front. Flat holonomy around noncontractible paths is not excluded.

**Proof.** The vector $`\partial_v`$ is parallel, so $`R_{v\mu}=0`$. The $vv$ equation again implies $`X_v=0`$ and hence $`F_{v\mu}=0`$. Then $`T_{uv}`$ is half the squared norm of the purely transverse curvature component in an orthonormal pair. The $uv$ equation forces that component to vanish. The transverse Ricci tensor equals that of $h$ at fixed $u$, even with $u$ dependence. Indeed the upper-$`u`$ Christoffel symbols and all symbols with a lower $v$ vanish, leaving just the transverse contraction for $`R_{ij}`$. We obtain

```math
K_h h_{ij}=\kappa\sigma Q_{ij}.
```

Here $`K_h`$ is Gaussian curvature and is nonnegative. Put $`E_i=F_{iu}`$ and $`w=|E|_h^2=T_{uu}`$. The adjoint connection on the surface is flat. Bianchi and the $v$ component of the raised-index Yang–Mills equation say that $E$ is covariantly closed and divergence free. In the divergence, $F^{uv}=0$ removes any $u$ derivative. Thus, with $`\Delta_h=\mathrm{div}_h\mathrm{grad}_h`$,

```math
\tfrac12\Delta_h w=|\nabla E|^2+K_h w .
```

This follows by differentiating $w$ and commuting the two derivatives on the closed one-form. The bundle curvature vanishes, leaving just surface Ricci. Multiply by a squared compactly supported cutoff $`\chi^2`$ and integrate by parts. Using $`|\nabla w|\le 2\sqrt w|\nabla E|`$ and the elementary product bound gives

```math
\int \chi^2(|\nabla E|^2+K_h w)\le 4\int w|\nabla\chi|^2 .
```

On a compact front take $`\chi=1`$. Otherwise use distance $r$ from a base point. For finite integral of $w$, take a cutoff equal to one up to $R$, zero from $2R$ and with slope bounded by $2/R$. For bounded $w$ use $`\chi=1`$ up to $R$, decreasing linearly in $`\log r`$ to zero at $R^2$. Its Dirichlet integral is at most $`2\pi/\log R`$. In geodesic polar coordinates the radial area factor before each cut point is at most $r$ by the Jacobi equation and $`K_h\ge0`$. This gives the bound by direct integration. Lipschitz cutoffs suffice by approximation.

The right side tends to zero in either case. Hence $E$ is parallel and $`K_h w=0`$. If $w$ were nonzero it would be positive everywhere on the connected front. Then $`K_h=0`$ forces both transverse setting derivatives to vanish, contradicting $`E_i=B(X_i,X_u)\ne0`$ for some $i$. This proves the theorem.

This bound uses the independent vacuum equation in addition to the composite variational equations. It leaves other geometries, boundaries, potentials, nonzero cosmological constant and other matter models open. For comparison, [Gürses, Şişman and Tekin, theorem 1](https://arxiv.org/pdf/2611.12204#page=8) study bounded gauge energy for independent Einstein–Yang–Mills plane waves on flat fronts.

Run **python3 metric/check_beam.py** for the [checks](beam_results.txt).
