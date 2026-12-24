# A unit of Hopf winding in a dynamical spacetime

**There are smooth Lorentzian solutions with a full signed unit of gauge winding in each band, with opposite signs and identical gravity under reversal.** For any fixed positive couplings we can arrange any finite number of passages before a perturbation of the apparatus loses its wave equation. The necessary size grows rapidly. Successive signed units alternate, so the net charge does not grow with the count.

These solutions use the [Hopf reduction](winding.md) of the five-level action with no cosmological constant. The spatial section is a closed three-sphere. No independent gauge fields, external drive or separate instanton sizes are used. Related work on gravitating Skyrmions includes [Ayón-Beato, Canfora and Zanelli](https://arxiv.org/abs/1509.02659) and [Canfora et al.](https://arxiv.org/abs/1703.04860). Here we use a map into $S^4$ and a spacetime integral between two constant maps. This differs from assigning a three-dimensional Skyrmion number to a spatial slice.

## 1. A round evolving solution

Use conformal time $`\eta`$ and the unit round spatial metric $`d\Omega_3^2`$. Set

```math
g=a^2(-d\eta^2+d\Omega_3^2),\qquad
\Phi(\eta,x)=(\cos\chi(\eta),\sin\chi(\eta)\,n(x))\in S^4 ,
```

where $`n:S^3\to S^3`$ is an isometry of degree $+1$ or $-1$. Prime denotes differentiation in $`\eta`$. In an orthonormal frame the time derivative and three space derivatives are orthogonal with signed factors $`u=\chi'/a`$, $`w=\sin\chi/a`$ (three copies). Each pair of orthogonal target vectors produces a total gauge curvature norm equal to its area by the [two-block identity](winding.md#2-which-part-of-the-curvature-does-gravity-see).

The energy density and pressure are

```math
\rho=\frac{\sigma}{2}(u^2+3w^2)+\rho_g,\qquad
p_{\rm mat}=\frac{\sigma}{2}(u^2-w^2)+\rho_g/3,\qquad
\rho_g=\frac{3\gamma}{2}(u^2w^2+w^4).
```

In particular both the electric and magnetic energies are present between successive poles when $`\chi'\ne0`$. The field equation on the ansatz has only one component by the rotational stabilizer of a spatial point. Equivalently use the reduced matter Lagrangian per unit spatial volume

```math
\frac12(\sigma a^2+3\gamma\sin^2\chi)\chi'^2
-\frac32\sigma a^2\sin^2\chi-\frac32\gamma\sin^4\chi.
```

With $`s=\sin\chi`$, $`c=\cos\chi`$ the equations are

```math
\begin{aligned}
(\sigma a^2+3\gamma s^2)\chi''+2\sigma aa'\chi'
+3\gamma sc\,\chi'^2+3\sigma a^2 sc+6\gamma s^3c&=0,\\
(a'/a)^2+1&=\kappa a^2\rho/3,\\
a''/a+1&=\kappa\sigma(-\chi'^2+3s^2)/6 .
\end{aligned}
```

The second line is the Einstein constraint, preserved by the first and third equations. The third is the trace equation because the gauge stress is traceless. These equations are smooth at both poles of the target in the displayed embedding.

Take $`d\eta\wedge\mathrm{vol}_{S^3}`$ positive on spacetime and $`d\chi\wedge\mathrm{vol}_{S^3}`$ positive for $`0<\chi<\pi`$ on the target. On a slab with endpoints $`\chi=0,\pi`$,

```math
\frac1{8\pi^2}\int\mathrm{tr}(F_2\wedge F_2)
=\frac34\deg(n)\int_0^\pi\sin^3\chi\,d\chi=\deg(n).
```

The fine block gives the negative. The map is spatially constant at each endpoint, so the integral computes the degree after collapsing each end to a point. The spacetime remains Lorentzian. No spacetime self-duality was invoked. Reversing the spatial orientation used in the preparation reverses the two signs at fixed spacetime orientation. The sourced metric is the same for both signs. See the [independent-region example](winding.md#3-independent-signs-on-a-closed-spatial-slice) for a difference that survives taking the absolute degree.

## 2. A finite size that guarantees the passage

Take any $`\kappa,\sigma,\gamma>0`$. Define

```math
\delta=\sqrt{\kappa\sigma/6},\qquad y=\delta\chi,\qquad
p=\delta\chi',\qquad z=-a'/a,\qquad
b=\gamma/(\sigma a^2),\qquad h=\gamma u^2/\sigma=bp^2/\delta^2 .
```

Start with $a=A$, $z=0$, $y=0$, $p=1$. This satisfies the constraint. The slice is a moment of maximum radius and the universe begins contracting towards the future. While $p>0$, use $y$ as the independent variable. Direct substitution gives

```math
\begin{aligned}
1+z^2&=(1+3bs^2)p^2+3\delta^2 s^2(1+bs^2),\\
z_y&=(2+3bs^2)p+3b\delta^2 s^4/p,\qquad
(\log a)_y=-z/p,\\
p_y&=\frac{2z-3\delta sc(1+2bs^2+h)/p}{1+3bs^2}.
\end{aligned}
```

For $j$ desired passages put $`Y=j\delta\pi`$. The following conservative choice suffices.

```math
A^2>12\,\frac\gamma\sigma
\max\left(e^{6Y},\,\delta^{-2}e^{12Y}\right).
```

To prove it assume temporarily $`p\ge1`$ and $`b,h\le1/12`$. These bounds start strictly for $b,h$ and start to hold for $p$ because $`p_y(0)=0`$, $`p_{yy}(0)=1-3h(0)>0`$. Then $`z\ge2y`$. Since $`\delta sc\le y`$, we have $`p_y\ge y/5`$. Also $`\delta^2 s^2\le y^2\le z^2/4`$, so the constraint gives $`p^2\ge3z^2/20`$. Hence $`z/p\le3`$ and $`z_y\le3p\le3\sqrt{1+z^2}`$. Integration yields

```math
a\ge A e^{-3y},\quad z\le\sinh(3y),\quad
p\le\cosh(3y),\quad b\le b(0)e^{6y},\quad h\le h(0)e^{12y}.
```

The chosen size keeps both small parameters strictly below $1/12$ through $Y$. The estimates preclude any first failure or singularity there. Thus all $j$ passages occur, with $a>0$ and $`\chi'>0`$, in conformal time at most $Y$. The $k$-th signed integral is $`(-1)^{k-1}\deg(n)`$ for $`k=1,\ldots,j`$.

## 3. Why the detector eventually loses a mode

For this solution the [observer condition](characteristics.md#2-a-sufficient-condition-for-causal-evolution) is exactly $`h<1`$ in the comoving frame. It guarantees a local causal evolution of the full system. To show what happens when it fails, include all 36 setting perturbations, including ones that leave the Hopf sphere. The metric in harmonic gauge supplies a separate wave block at principal order.

Identify the four unit Hopf directions with the real quaternion basis. For clarity define $T(x)$ to be the skew horizontal matrix whose lower active block is $x/2$ and whose upper block is the negative adjoint. Four additional normal directions are $T(ix)$, where $i$ here is the central complex scalar multiplying the quaternion matrix. For Hopf tangent $T(y)$ their mixed curvature is

```math
B(T(ix),T(y))=-\langle x,y\rangle\,\frac i2
\mathrm{diag}(1,1,-1,-1,0).
```

That one color is orthogonal to the tangent and spectator outputs. For a unit spatial covector along axis 1, frequency $`\omega`$, and $`\xi=(u\omega,w,0,0)`$ the principal matrix of this normal block is

```math
(1-\omega^2)\mathrm{diag}(\sigma-\gamma u^2,\sigma+\gamma w^2,
\sigma+\gamma w^2,\sigma+\gamma w^2)-\gamma\xi\xi^\top .
```

The upper two-by-two determinant is $`\sigma(1-\omega^2)[\sigma-\gamma u^2-(\sigma+\gamma w^2)\omega^2]`$. Consequently one squared speed is $`(1-h)/(1+\gamma w^2/\sigma)`$. At $h=1$ zero frequency is a double characteristic with one polarization in this block. Above one this mode has imaginary frequency for every nonzero spatial wave number in the frozen principal symbol. Its quadratic factor is then definite, so changing observer cannot restore a wave equation.

For completeness, write $`v=\gamma w^2/\sigma`$. The other modes follow by using the ordinary bivector product on tangent inputs and $`L_X^*L_X=|X|^2 I/4`$ on spectator-row inputs. The latter follows by polarizing the [operator norm calculation](winding.md#2-which-part-of-the-curvature-does-gravity-see). On the tangent block $`L_X^*L_X=|X|^2 I-X X^\top`$. Inserting these expressions in the principal symbol gives the following multiplicities, with coincident speeds counted by their listed sectors.

| Sector | Squared speeds with multiplicity |
|---|---|
| Hermitian | $1$ (24) |
| Tangent | $1$ (1), $(1+2v-h)/(1+3v)$ (1), $(1+v-h)/(1+2v)$ (2) |
| Complex normal | $1$ (3), $(1-h)/(1+v)$ (1) |
| Spectator | $(4+2v-h)/(4+3v)$ (4) |

All speeds are independent of the sign of the passage. Continuing the symmetric ordinary differential equations after the threshold does not provide a well-posed general evolution.

## 4. How many passages before the first failure?

Fix the couplings and take the initial radius $A$ to infinity. Let $`y_*`$ be the first $h=1$ and $`h_0=\gamma/(\sigma A^2\delta^2)`$. Then

```math
y_*=\frac16\log(1/h_0)+O_\delta(1),\qquad
N_{\rm complete}=\frac{\log(A\delta\sqrt{\sigma/\gamma})}{3\pi\delta}+O_\delta(1).
```

Here passages are counted strictly before the threshold, regardless of sign. The estimate is for this particular family, with $`\chi=0`$ at maximum scale.

Section 2 reaches any fixed $`y_0`$ for large enough $A$, with $`p\ge1+y_0^2/10`$. Choose $`y_0`$ large at fixed $`\delta`$. While $p$ is large and $`h\le1`$, $`b\le\delta^2/p^2`$. Therefore the constraint with $z>0$ gives

```math
z/p=1+O_\delta(p^{-2}),\qquad p_y/p=2+O_\delta(p^{-2}).
```

In particular $p$ grows at least exponentially in $`y-y_0`$ and stays in this regime. The logarithmic derivatives of $p$ and $a$ remain bounded. Since $`(\log h)_y=2z/p+2p_y/p=6+O_\delta(p^{-2})`$, a first threshold occurs at finite $y$ with regular background variables. The error has an integral bounded independently of $A$. The initial interval also has bounded error by section 2. Integrating proves the count. The same estimates give $`a_*/A`$ comparable to $`h_0^{1/6}`$, hence the threshold occurs at a radius proportional in order to $A^{2/3}$ with couplings fixed. Large spatial radius alone does not protect the full evolution.

## 5. Checks

Run `python3 -I -B metric/check_crossing.py`. The [script](check_crossing.py) builds the 36-dimensional principal matrix from the five-level commutators and compares its blocks to the polynomial expressions at rational samples. It integrates the homogeneous equations, monitors the constraint and refines the step size for $`\delta=0.2`$. The [output](crossing_results.txt) gives 4, 7, 10 and 13 passages in four successively larger examples. These are dimensionless model tests.
