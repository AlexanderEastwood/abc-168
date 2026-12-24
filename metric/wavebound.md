# When a short wave grows without bound

Can we replace the [count of complex wave amplitudes](nullscore.md) with a stability test? **Yes for the frozen leading equations, after solving their constraints.** Use one spatial derivative of the connection and the corresponding momentum as the data. If there is only one amplitude along a tested ray, a disturbance of frequency $`\omega`$ can grow by a factor proportional to $`\omega t`$ over time $t$. Requiring a bound independent of frequency eliminates precisely this failure.

Together with the cubic contrast comparison, this singles out the square-root law near isotropy under the assumptions below. Stability alone permits other laws. In fact, another plausible demand, that the response to the same normalized initial momentum be independent of direction, picks the determinant law in this model.

## 1. What is being tested?

Take the analytic homogeneous chiral densities $f$ of [the three-direction test](nullscore.md#1-inputs-and-statement) with the same normalization. Freeze the background at a point with

```math
 F_i=D_i\Sigma_i,\quad
 D_i=\sqrt{x_i},\quad
 \Sigma_i=dt\wedge dx^i+i\,dx^j\wedge dx^k,\quad
 D=\mathrm{diag}(D_i),\quad X=D^2 ,
```

using cyclic indices and the imaginary unit in the coefficient. All $`x_i`$ are positive and close to one. Write $`H=f_{XX}`$ for the Hessian as an operator on symmetric matrices using the bilinear trace pairing. Then $H X=0$ and $H$ is positive definite transverse to that line on the real slice.

Retain only the constant highest-derivative terms. Allow all complex amplitudes in these equations, **before** imposing reality conditions on perturbations. At each nonzero spatial frequency we eliminate internal gauge, infinitesimal coordinate changes and the constraint. This is a test of the reduced principal system. It is not a claim of well-posedness of a nonlinear initial-value problem. In particular, reality constraints can restrict the initial data, and lower-order terms can matter in a defective system. See the [isotropic connection calculation, section 4.4](https://arxiv.org/pdf/1205.7045#page=19) for the transverse gauge and [Sarbach and Tiglio](https://arxiv.org/pdf/1203.6443#page=12) for the distinction between real speeds and uniform control of a Cauchy problem.

## 2. Reducing the frozen equations

Write the perturbation as $`a_i=D_i(u_i\,dt+q_{ij}\,dx^j)`$ with summation over $j$. Let $`\mathcal S`$ take the symmetric traceless part, and use row-wise spatial curl and gradient. Put

```math
 E=\mathcal S(\dot q-\mathrm{grad}\,u-i\,\mathrm{curl}\,q),\qquad
 L E=D\,H(D E D)\,D,\qquad p=L E .
```

Indeed substituting $`da_i`$ into the variation of $`F_i\wedge F_j/(2i\nu)`$ gives $D E D$ up to a multiple of $X$. The term with two differentiated perturbations and the frozen first derivative of $f$ is a divergence. The leading quadratic density is therefore $`\tfrac12\mathrm{tr}(E L E)`$. The output $p$ is traceless because $HX=0$. On the five-dimensional traceless symmetric space $L$ is real symmetric and positive definite at these backgrounds. A kernel would require $DED$ proportional to $X$, forcing $E=0$.

An infinitesimal coordinate change adds $`\iota_v\Sigma_i`$ to the rescaled perturbation. Its spatial part is a scalar matrix plus an arbitrary antisymmetric matrix, bijectively parametrized by the four entries of $v$. It contributes zero to $E$ since its unprojected symmetric wedge variation is proportional to $X$. Use this freedom to make $q$ symmetric and traceless. The remaining internal gauge changes shift $q$ by $`\mathcal S\,\mathrm{grad}\,\chi`$ after compensating by a coordinate change. The momentum does not change.

For a mode $`\exp(i\omega n\cdot x)`$ with unit real $n$, $`\omega>0`$, let $`T_n`$ be the two-dimensional space of symmetric traceless matrices satisfying $q n=0$. The map $`\chi\mapsto \mathcal S(\chi n^{\mathsf T})`$ is injective, seen by taking $`n=e_3`$, and has image $`T_n^\perp`$ in the traceless space. Thus one can and will take $`q\in T_n`$. Variation in $u$ requires $p n=0$. The multiplier $u$ can enforce the three longitudinal components of $E=L^{-1}p$ uniquely at nonzero frequency.

Let $`\Pi_n`$ be the orthogonal projection onto $`T_n`$ and $`B_n=\Pi_n L^{-1}|_{T_n}`$. Varying the quadratic form in $q$ gives $`\dot p=-i\,\mathcal S\,\mathrm{curl}\,p`$ because curl is formally self-adjoint for the bilinear pairing. Curl preserves the transverse space. For $`n=e_3`$, write the transverse block of $q$ as

```math
 \begin{pmatrix}a&b\\ b&-a\end{pmatrix}.
```

Then curl acts by $`i\omega J`$, where $J(a,b)=(-b,a)$. Use an oriented orthonormal frame for any other direction. The two displayed basis tensors are orthogonal and have the same norm. With $`Q=\omega q`$ and $`\tau=\omega t`$ the exact reduced system is

```math
 \boxed{Q'=-JQ+B_n p,\qquad p'=Jp.}
```

Prime denotes the derivative in $`\tau`$. There are no discarded longitudinal evolution equations since the right-hand side for $`\dot p`$ is itself transverse. We use the ordinary Hermitian norm for estimates, distinct from the bilinear pairing in the action. On compact sets of these backgrounds the norm of $(Q,p)$ is uniformly equivalent to that of $`(\omega q,\dot q)`$ in this gauge since $`B_n`$ and its inverse are bounded.

## 3. The exact growth law

Write $`B_n=b I+C`$ with $C$ real symmetric traceless on the transverse plane. Then $CJ=-JC$. Put $`R(s)=\exp(sJ)`$. Direct integration gives

```math
 p(\tau)=R(\tau)p_0,\qquad
 Q(\tau)=R(-\tau)\left[Q_0+
 \left(b\sin(\tau)R(\tau)+\tau C\right)p_0\right].
```

Indeed $R(s) C R(s)=C$. If $C=0$, the propagator is uniformly bounded, including as $`\omega`$ increases. If $`C\ne0`$, take $`Q_0=0`$ and unit $`p_0`$. Then at $`\tau=m\pi`$ for any positive integer $m$,

```math
 \|Q(\tau)\|=m\pi\,\|C\|_{\mathrm{op}},
```

since a real traceless symmetric two-by-two matrix has opposite eigenvalues. At every fixed positive time, frequencies $`m\pi/t`$ violate a uniform bound. In either case the characteristic polynomial of the reduced matrix is $(z^2+1)^2$. The speeds alone miss the instability.

**Link with the symbol test.** Let $v,w$ be an orthonormal basis of $`n^\perp`$. Define $`M=(v+iw)(v+iw)^{\mathsf T}`$ and $W=D^{-1}M D^{-1}$. Up to choice of sign of the direction this is the rank-one matrix in [the kernel calculation](nullscore.md#2-counting-the-symbol-kernel), by an oriented rotation of the spatial frame before scaling by $D$. If $H Y=W$ then $L^{-1}M$ is $D^{-1}YD^{-1}$ with its trace removed. Hence

```math
 \mathrm{tr}(WY)=\mathrm{tr}(M L^{-1}M)
 =2\big[(B_n)_{11}-(B_n)_{22}+2i(B_n)_{12}\big].
```

Here the last expression uses the transverse basis above. Reality of $`B_n`$ is essential. The complex quantity vanishes exactly when $`B_n`$ is scalar. Thus the high-frequency bound along an axis is equivalent to having two independent complex amplitudes there, modulo the gauge and coordinate changes already specified.

## 4. The whole family that passes, and its directional response

Require this uniform bound along all three axes for every nearby distinct triple $`x_i`$. By the [gradient-surface argument](nullscore.md#3-three-directions-make-the-gradient-surface-flat-in-invariant-coordinates) this is enough to put $`P=f_X`$ on the surface

```math
 \Phi(P)=\mathrm{tr}P-\sigma_2(P)+c\,\det P=0,\qquad
 \Phi_P=\lambda X .
```

Here $`\sigma_2`$ is the sum of the three principal minors of order two. Write $`P=\mathrm{diag}(p_i)`$ in this section, with $`p_i`$ the **background derivative entries**, distinct from the perturbation momentum $p$. The scalar $`\lambda`$ is near one.

In fact this condition implies the bound uniformly over **all** spatial directions. For a real $`m\in T_n`$ put $W=D^{-1}mD^{-1}$. It is tangent to the gradient surface because $`\mathrm{tr}(X W)=0`$. As in the linked argument, differentiate the normal relation in a direction $Y$ with $H Y=W$ and contract with $W$. This gives

```math
 \lambda\,\mathrm{tr}(m B_n m)
 =\Phi_{PP}[W,W]
 =2\sum_i(-1+c p_i)\frac{(\mathrm{cof}\,m)_{ii}}{x_j x_k}.
```

Here $`\mathrm{tr}(m B_n m)`$ denotes the pairing of $m$ with $`B_n(m)`$. The last identity follows by taking the quadratic term in each minor. In a basis with last axis $n$, the only potentially nonzero cofactor is the transverse determinant. Thus $`\mathrm{cof}\,m=-\tfrac12\mathrm{tr}(m^2)\,nn^{\mathsf T}`$. Polarizing gives

```math
 B_n=b(n)I,\qquad
 b(n)=\frac{\sum_i x_i(1-c p_i)n_i^2}{\lambda\det X}.
```

Continuity includes repeated eigenvalues. Consequently the reduced bound holds in every direction precisely for the local polynomial family when tested across these backgrounds. The [weak-contrast comparison](nullscore.md#4-one-cubic-coefficient-fixes-the-remaining-parameter) now sets $c=3/4$ and selects the square-root density. The frozen bound alone does not do this.

**What if the initial response must be direction independent?** Set $`Q_0=0`$ and hold the norm of the transverse momentum fixed. The initial response in these variables is $`\|Q'(0)\|=b(n)\|p_0\|`$. Write $`b_i=b(e_i)`$. Since $`\lambda x_i=1-p_j-p_k+c p_jp_k`$, subtraction gives

```math
 b_i-b_j=\frac{(1-c)(p_i-p_j)}{\lambda^2\det X}.
```

For distinct nearby eigenvalues the $`p_i`$ are distinct. Direction independence therefore selects $c=1$, the [determinant law](nullscore.md#5-counterexamples-to-dropping-a-test). More generally $P$ has derivative equal to the identity on traceless increments at $I$ and $`p_i-p_j`$ is analytically divisible by $`x_i-x_j`$. Thus

```math
 \lim_{X\to I}\frac{b_i-b_j}{x_i-x_j}=1-c
```

along triples with $`x_i\ne x_j`$. For the square-root rule this slope is $1/4$. This response depends on the chosen connection variables, momentum and normalization. It is not a measured wave speed. Comparing equal speeds, equal response or bounded response imposes three different conditions.

The [homogeneous solutions](onshell.md) realize every nearby diagonal shape. The same test applies to their frozen symbols after the constant phase conversion there. Under the distinct [metric reality test](metricreality.md), allowing a specific inhomogeneous perturbation supplies a second route to fixing the parameter.

The [finite checks](check_wavebound.py) compare exact transverse matrices for the square-root, determinant and perturbed actions. See [output](wavebound_results.txt). This proof does not derive the contrast condition, the clock coupling, a physical norm on real perturbations or a stationary-action law.
