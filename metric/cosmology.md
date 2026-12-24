# Can an expanding universe lose a wave equation?

**Yes, in this model.** Smooth detector histories can have the same gravitational field, the same stress and zero gauge curvature, yet disagree on whether disturbances have real propagation speeds. We give three tests of the [supplied action](beam.md#1-the-coupled-model).

1. With the original comparison rule there is a sharp sufficient bound on the observer's Ricci curvature.
2. With the optional phase term the system can cross into an ill-posed regime while spacetime curvature is arbitrarily weak and decreasing. Some smooth, initially allowed perturbations have no distribution-valued linear continuation.
3. Even without the phase term an expanding example can cross from regular to elliptic with arbitrarily small total initial detector energy on a fixed spatial torus.

These are counterexamples to universal predictability **for this choice of equations**. They do not describe an observed cosmological transition. Hyperbolicity means that short waves admit a well-posed evolution here. It does not guarantee small disturbances remain small forever.

## 1. A sharp test for the original rule

Use the [principal symbol](characteristics.md) with $`\kappa,\sigma,\gamma>0`$ and zero cosmological constant. For $c=0$ the [commutator estimate](../geometry/energy.md) gives

```math
\|L_n\|_{\rm op}\le\sqrt{2}|X_n| .
```

Indeed in a Hermitian eigenbasis the squared eigenvalue gap is bounded by twice the squared Frobenius norm. Apply this to the two commutators in $B$, then use projection and Cauchy–Schwarz on the two terms. In a unit timelike observer's frame the gauge energy is nonnegative. The trace-reversed Einstein equation gives $`\mathrm{Ric}(n,n)\ge\kappa\sigma|X_n|^2`$. Hence

```math
\boxed{\quad\text{some unit timelike } n\text{ with }
\mathrm{Ric}(n,n)<\frac{\kappa\sigma^2}{2\gamma}
\quad\Longrightarrow\quad\text{local causal hyperbolic reduction.}\quad}
```

The constant cannot be increased. The converse fails. Section 2 proves both statements. The use of a unit timelike observer matters. A scalar curvature alone need not control the setting rate.

**Rank-one formula.** Suppose $`X_\mu=U\,\ell_\mu`$ for a unit target tangent $U$, so $F=0$. Set $`L_U w=B(w,U)`$ here, with $U$ a target vector. For an eigenvalue $`\mu`$ of $`L_U^*L_U`$ the scalar symbol is

```math
p_\mu(k)=(\sigma+\gamma\mu\ell^2)k^2-\gamma\mu(\ell\cdot k)^2 .
```

If $`\sigma+\gamma\mu\ell^2>0`$ this is a positive multiple of the inverse of $`g+(\gamma\mu/\sigma)\ell\otimes\ell`$, by direct multiplication. A related effective metric occurs for a different pulled-back area action in [Goulart](https://arxiv.org/pdf/1410.7656#page=5). For timelike $`\ell=b\,dt`$ in an orthonormal rest frame,

```math
p_\mu=-\sigma\omega^2+(\sigma-\gamma\mu b^2)|\xi|^2,
\qquad v_\mu^2=1-\gamma\mu b^2/\sigma .
```

At equality the frozen equation loses its spatial derivatives and the usual wave estimate controlling one more spatial derivative of position than velocity fails. Above the rate threshold it is elliptic. An everywhere-positive kinetic coefficient is insufficient. Compare [Wong, Theorem 14](https://arxiv.org/pdf/1011.3029#page=22) for related loss of hyperbolicity in the Skyrme model.

## 2. Same expanding geometry, opposite answers

Use a flat spatial torus with period $`2\pi`$ on each axis and $t>0$. Take

```math
ds^2=-dt^2+a^2 d\mathbf x^2,\qquad
a=(t/t_0)^{1/3},\qquad s=\lambda\log(t/t_0),\qquad
\lambda=\sqrt{2/(3\kappa\sigma)} .
```

For any unit traceless real diagonal matrix $U$ use the adapted frame $`\exp(sU)`$. A constant diagonal offset is allowed. Commuting diagonal generators form a flat totally geodesic subspace for the [setting metric](../geometry/README.md). In the frame equation the projected derivative is diagonal and the bracket with its adjoint vanishes. Equivalently the diagonal trace-free logarithms obey free scalar equations. Here $`(a^3\dot s)^{\cdot}=0`$ and $F=0$, so the setting equation holds for either comparison law. The metric has

```math
R_{tt}=\frac{2}{3t^2}=\kappa\sigma\dot s^2,\qquad R_{ti}=R_{ij}=0 .
```

This background is the familiar stiff-matter solution, see [Rodnianski and Speck, equation 1.5](https://arxiv.org/pdf/1407.6298#page=4). Our test concerns the other degrees of freedom around it.

Write $`D=\mathrm{diag}(3,3,-2,-2,-2)`$ and compare unit generators

```math
Z=D/\sqrt{30},\qquad J=(E_{33}-E_{44})/\sqrt2 .
```

Use zero offset. In each case the upper reference metric is scalar and the [optional phase](../geometry/local.md#1-the-extra-rule) has $df=0$ as a setting-space covector. Any remaining central potential is exact and can be removed globally. On the $Z$ history all 36 eigenvalues $`\mu`$ vanish. On the $J$ history each Hermitian within-block pair contributes its squared eigenvalue gap twice. Other directions give zero.

| History | $`\mu=0`$ | $`\mu=1/2`$ | $`\mu=2`$ |
|---|---:|---:|---:|
| $Z$ | 36 | 0 | 0 |
| $J$ | 30 | 4 | 2 |

The two 34 modes have negative squared speed before $`t_c`$, the four 35 and 45 modes before $`t_c/2`$, where

```math
t_c^2=2\gamma\lambda^2/\sigma=4\gamma/(3\kappa\sigma^2).
```

At $`t_c`$ the comoving Ricci component exactly saturates section 1. Taking $t$ just below it defeats any larger universal constant. In contrast the $Z$ history passes the observer test even when every unit timelike observer measures Ricci above the bound. The time histories of metric and gauge measurements alone miss this distinction.

**A real decoupled perturbation.** Set $`P=(E_{34}+E_{43})/\sqrt2`$ and $`C=[J,P]=E_{34}-E_{43}`$. In the frame $`\exp(sJ)\exp(wP)`$ the setting metric and ordinary connection restrict to

```math
Q=\cosh^2(\sqrt2 w)\,ds\otimes ds+dw\otimes dw,
\qquad A=C\,\frac{\sinh(\sqrt2 w)}{\sqrt2}\,ds .
```

These follow from $[C,P]=2J$, $[C,J]=-2P$. The real symmetric determinant-one two-level sector is totally geodesic. Indeed the horizontal plane of $J,P$ closes under commutation with its vertical bracket $C$, and the commutator of its horizontal vectors has no horizontal part. For the gauge quadratic form $`\langle C,B(V,J)\rangle`$ is proportional to $`\langle P,V\rangle`$ by cyclic trace. Thus no orthogonal perturbation is sourced to linear order. First-order stress vanishes, so zero metric perturbation is consistent. Using $`\|C\|^2=2`$ and $`F=C\cosh(\sqrt2 w)\,dw\wedge ds`$, the linearized equation is

```math
\ddot w+t^{-1}\dot w-a^{-2}(1-t_c^2/t^2)\Delta w
-2\lambda^2 w/t^2=0 .
```

The last term is lower order. The change of sign of the spatial coefficient, which affects arbitrarily high frequencies, is the stronger issue.

## 3. The phase term can fail at decreasing curvature

Now take $`c\ne0`$ and use the commuting frame $`\exp(pU+dZ)`$ with $`U=(-E_{11}+E_{22})/\sqrt2`$. The letter $d$ in the exponent denotes a real scalar field. The upper reference metric is $`e^{-6d/\sqrt{30}}\mathrm{diag}(e^{\sqrt2p},e^{-\sqrt2p})`$. Thus the two functions in the phase rule and the connection on this plane are

```math
f=-(2/3)\cosh(\sqrt2p),\qquad r=d/\sqrt{30},\qquad
A_c=c\,iZ f(p)\,\mathrm d d .
```

Take $p=s$, $d=0$. Even the potential vanishes on the exact history. The ordinary commutator contributes $`\mu=2`$ twice from the 12 pair. The phase contributes one orthogonal output in direction $iZ$ from the $d$ variation with

```math
\mu_d=c^2(f'(p))^2=(8c^2/9)\sinh^2(\sqrt2p).
```

All other eigenvalues vanish. In fact at these diagonal frames $df,dr$ see only the $U,Z$ tangents, and ordinary commutator outputs are off-diagonal within the coarse block. The commuting plane is flat and totally geodesic. These facts give a closed linear equation for $d$ with zero metric and $p$ perturbations. Its stress has no linear variation. The quadratic action is

```math
\frac{\sigma}{2}\int a^3
\left[\dot d^2-a^{-2}v_d^2|\nabla d|^2\right]\,dt\,d^3x,
\qquad
v_d^2=1-\frac{8\gamma c^2\lambda^2}{9\sigma}
\frac{\sinh^2(\nu\log(t/t_0))}{t^2},
\qquad \nu=\sqrt2\lambda .
```

Take $`\nu>1`$ and $`t_0>t_c`$. At $`t_0`$ every mode passes the observer test. The ordinary modes remain hyperbolic for $`t\ge t_0`$. The function $`e^{-r}\sinh(\nu r)`$ increases strictly from zero to infinity on $`r\ge0`$, now using $`r=\log(t/t_0)`$ as a time variable. The central speed squared crosses zero exactly once, with nonzero derivative. Meanwhile the orthonormal components of the spacetime curvature decay as $t^{-2}$. We may start arbitrarily late with the couplings fixed. Thus **no positive universal cutoff of the form in section 1 survives this phase law** without controlling the preparation. The interaction coefficient is unbounded along this trajectory.

For $`\kappa=1,\sigma=1/3,\gamma=1/12,c=16/5,t_0=2`$ the exact crossing is at $t=4$. Removing the phase term keeps the same homogeneous history regular from $t=2$ onward. The couplings here are examples in model units.

### Why the crossing is a genuine linear failure

Take one spatial cosine of integer frequency $n$. In logarithmic time its coefficient obeys

```math
y_n''+n^2 q(r)y_n=0,\qquad q=t^2 v_d^2/a^2 .
```

Let $`r_*`$ be the simple zero. Solve each ordinary differential equation with $`y_n(r_*)=1`$, $`y_n'(r_*)=0`$. On the initial side $`q\ge0`$. For $`E=y_n'^2+(1+n^2 q)y_n^2`$,

```math
|(\log E)'|\le 1+\frac{n^2 |q'|}{1+n^2 q}.
```

The integral is $`O(1)+O(\log n)`$ since $q$ is bounded below away from the zero on the earlier compact interval and monotone near it. Thus $`y_n(0),y_n'(0)`$ grow at most polynomially. After the crossing $`y_n\ge1`$ and $`y_n'\ge0`$ by convexity. Given $`r_2>r_1>r_*`$, choose $m>0$ with $`q\le-m^2`$ on $`[r_1,r_2]`$. Comparison with the constant-coefficient equation gives $`y_n(r_2)\ge\cosh(nm(r_2-r_1))`$.

Multiply each mode by $`e^{-\sqrt n}`$ and sum over $`n\ge1`$. Both initial data are smooth. At every fixed later time beyond the crossing the coefficients grow faster than any polynomial, impossible for a distribution on the torus. Fourier-mode uniqueness excludes any linear solution with distribution-valued spatial slices there. This argument uses arbitrarily high frequencies and would need revision for a microscopic cutoff.

### Are these initial data allowed by gravity?

Yes, even as tangents to exact constraint data. At $`t_0`$ keep the spatial metric and extrinsic curvature fixed. Prescribe $`d,\dot d`$ as a small multiple of the smooth cosine data above, depending on just $x=x^1$ and converting the velocity back to $t$. They are even periodic functions. Write $`P=\dot p`$, $`B_0=\lambda/t_0>0`$. The two requirements of unchanged momentum and energy are

```math
p_x=-\dot d\,d_x/P,\qquad
\sigma(P^2+\dot d^2+p_x^2+d_x^2)
+\gamma\mu_d(p)(P d_x-\dot d\,p_x)^2=\sigma B_0^2 .
```

Here $`a(t_0)=1`$ and the gauge term is purely electric. After substituting the first equation into the second, the derivative in $P$ at the background is $`2\sigma B_0`$. Hence a unique nearby smooth positive branch exists. The first equation is now a smooth ODE for $p(x)$ with $p(0)=0$, right side of quadratic size and odd in $x$ for each fixed $p$. Its solution on $`[-\pi,\pi]`$ is even and extends periodically by uniqueness and reflection. Both $p$ and $`P-B_0`$ are second order. Thus the obstruction is present along actual constraint directions. We do not infer a general nonlinear singularity theorem. The homogeneous solution itself remains smooth.

## 4. Focusing with little total energy, even at zero phase

A different mechanism works for **either** phase choice. On a three-torus use

```math
ds^2=e^{2A(t,z)}(-dt^2+dz^2)+t(dx^2+dy^2),\qquad
g_{\rm frame}=\exp(\phi(t,z)J)
```

or replace $J$ by $Z$. Both give $F=0$. This is an Einstein–scalar background of the type studied in [polarized torus cosmologies](https://arxiv.org/pdf/1509.00346#page=9). The equations here are

```math
\phi_{tt}+t^{-1}\phi_t-\phi_{zz}=0,\quad
A_t=\tfrac12\kappa\sigma t(\phi_t^2+\phi_z^2)-1/(4t),\quad
A_z=\kappa\sigma t\,\phi_t\phi_z .
```

Indeed $`R_{tt}=-A_{tt}+A_{zz}+A_t/t+1/(2t^2)`$, $`R_{zz}=A_{tt}-A_{zz}+A_t/t`$, $`R_{tz}=A_z/t`$, and other entries vanish. Substitution proves the field equations. The scalar equation ensures mixed derivative compatibility and conservation of $`\int t\phi_t\phi_z\,dz`$. Zero initial velocity therefore allows periodic $A$. Volume density $te^A$ increases since its logarithmic derivative is at least $3/(4t)$.

Fix a smooth cutoff $`\chi=1`$ on $[-2,2]$, zero outside $[-3,3]$. For large integers $n$ take data at $t=1$ on $`-\pi\le z\le\pi`$,

```math
A=0,\qquad \phi_t=0,\qquad \phi=(C/n)\chi(nz)\cos(nz) .
```

The spatial metric is fixed. The initial detector energy is $`\frac12\sigma(2\pi)^2\int\phi_z^2 dz=O(1/n)`$. All initial rates vanish, so the observer test passes everywhere. The constraints determine $`A_t`$. We claim no smallness of higher derivatives or of every component of the gravitational data.

By finite propagation for the **scalar** equation, at $z=0$ through $`t=1+\pi/(2n)`$ the solution agrees with the local standing wave $`(C/n)u(n(t-1))\cos(nz)`$, where

```math
u''+u'/(n+\tau)+u=0,\qquad u(0)=1,\quad u'(0)=0 .
```

The initial interval of agreement covers the whole backward cone since $`\pi/2<2`$. The energy $u'^2+u^2$ is nonincreasing. Integrating the forcing $`-u'/(n+\tau)`$ against the oscillator kernel gives $`|u'(\pi/2)+1|\le\pi/(2n)`$. At the central event $`\phi_z=0`$, $`\phi_t=-C+O(1/n)`$, $A=O(1/n)$ by integrating $`A_t`$. Thus the squared physical rate tends to $C^2$. Choose $`2\gamma C^2>\sigma`$. The $J$ history necessarily reaches an elliptic 34 sector near that event. The $Z$ history with identical gravitational and gauge fields stays hyperbolic. For $`\kappa=\sigma=\gamma=C=1`$ even $`n\ge32`$ suffices, since $`A\le 2/n`$ there and $`e^{-2A}\phi_t^2>(1-4/n)(1-2/n)^2\ge1575/2048`$.

This constructs exact solutions through a change of type by remaining in their scalar subsector. It does not assert generic continuation through it. A small integral of initial energy on its own is insufficient protection.

[Run the checks](check_cosmology.py) or inspect the [recorded output](cosmology_results.txt). They verify the operators on full bases, the explicit crossing, representative Ricci tensors and the numerical bound. The estimates and existence arguments above are analytic.
