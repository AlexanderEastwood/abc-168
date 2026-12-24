# A double covering hides one more curvature derivative

The [sign obstruction](shear.md) relies on matching the circle winding numbers. Here is a counterexample once that assumption is removed. In the same Einstein–Hopf model with zero cosmological constant, one map covers its spatial image twice, the other once. Their strictly regular full-rank pullbacks differ. **The curvature and both its first and second covariant derivatives agree everywhere on a common closed slice.** The third derivative separates this pair.

## 1. Preparing the branches

Use the notation of [the shear test](shear.md) with one change. Let the two maps be

```math
q_\pm=(\cos\chi_\pm\ e^{i m_\pm\theta},\sin\chi_\pm\ n),
\qquad (m_+,m_-)=(2,1).
```

Now $p=3/5$ is an algebraic parameter independent of the geometric radius ratio. Set $r=2+p$, $A=p^2+p-1$, $B=p^2+3p+1$. In the two branches use $`q_0=+e,-e`$ respectively and set

```math
2a=1-kA-pq_0,\qquad 2b=k-1+q_0,\qquad 2d=kB-1-rq_0.
```

As before these give the same $`\rho,U,V`$. Put

```math
t_0=R^2/L^2=(d_- - d_+/4)/e,\qquad K=\ell^2/R^2=b_-+d_-/t_0.
```

Indeed with $`t_m=m^2 t_0`$ we have $`b+d/t_m=K`$ on both branches. Choose $`0<\chi<\pi/2`$ by $`\sin^2\chi=b/K`$, and $`\dot\chi=\sqrt a`$. The dot uses dimensionless proper time. Each solution exists locally by the same homogeneous equations, replacing the circle scale $L$ locally by $L/m$ in the setting strain. Integer $m$ ensures periodicity. Although one spatial map is multiply covered, its differential has full rank.

## 2. Matching pressure derivatives

Use $`x=\dot R/R`$, $`y=\dot L/L`$. In each branch

```math
C=2\sqrt{abd/t_m},\quad \dot b=C-2xb,\quad \dot d=-t_m C-2yd,
\quad \dot\rho=-2xU-yV.
```

Differentiating $`2\rho=a+2b+d+a(2b+d)+b^2+2bd`$ determines $`\dot a`$ since $1+2b+d>0$. Compute $`\dot U,\dot V`$ by differentiating $U=(a+b)(1+b+d)$ and $V=(a+d)(1+2b)$. The two differences are affine in $x,y$. Evaluate at $(0,0),(1,0),(0,1)$ and solve the two-by-two linear system to make both vanish. Impose the constraint and spatial Einstein equations by

```math
\lambda=\kappa\sigma=(K+x^2+2xy)/\rho,\qquad
\dot x=x(y-x)-\lambda V/2,\qquad
\dot y=K+x^2-y^2-\lambda(U-V/2).
```

Differentiate the preceding formulas once more using $`\dot t_m=2(x-y)t_m`$ and

```math
\dot C=\tfrac12 C(\dot a/a+\dot b/b+\dot d/d-2x+2y).
```

Write $F(k,e)$ for the differences in $`\ddot U,\ddot V`$ in that order. Density derivatives through order two agree already by conservation. Thus a zero of $F$ makes both pressure derivatives agree through order two. The spatial Einstein equations recursively give the same radii through fourth order. Spatial dependence of the metrics is fixed by the common unit sphere and circle. Hence the whole Riemann tensor and its covariant derivatives through order two coincide.

## 3. An exact zero

Take the closed box of maximum-norm radius $10^{-12}$ centered at

```math
(k_0,e_0)=(2.11016499841736922479,\ 0.76393278658979559895).
```

The [interval checker](check_cover.py) encloses all quantities on this box. It checks $`0\lt a<1`$, $`b,d,t_0,K,\lambda>0`$ and a nonzero slope determinant throughout. Define

```math
P=10^{-6}\begin{pmatrix}-31792&-29551\\45060&19484\end{pmatrix}.
```

The matrix is invertible. The verified bounds are

```math
\|PF(k_0,e_0)\|_\infty<10^{-14},\qquad
\sup_{\rm box}\|I-P\,DF\|_\infty<1/10.
```

Thus $`z\mapsto z-PF(z)`$ maps the box into itself and contracts distances. Its unique fixed point in that box solves both equations exactly. For orientation, the expansion rates are approximately $-2.10739,-0.66629$ and the coupling product is approximately $1.74192$.

## 4. Separation at the next derivative

The checker also evolves ordinary Taylor coefficients of $`a,b,d,t_m,K,x,y`$ by the displayed first-order equations, with $`\dot K=-2xK`$ and $`\lambda`$ fixed. For degrees $n=0,1,2$, the coefficient at degree $n+1$ is the coefficient of degree $n$ on the right divided by $n+1$. Using interval initial data from the entire box, the resulting third derivatives satisfy

```math
-637<\Delta U^{(3)}<-636,\qquad 891<\Delta V^{(3)}<892.
```

Here $`\Delta f=f_+-f_-`$. At the certified zero conservation gives $`\Delta\rho^{(3)}=0`$, so these are also the pressure gaps. The third covariant derivatives of curvature must differ there.

Run `python3 -I -B metric/check_cover.py` to reproduce the [certificate](cover_results.txt). The checker uses integer endpoints on a $10^{-40}$ grid with outward rounding, integer square roots and interval differentiation of the two residuals. The small box localizes a solution. It makes no assertion of uniqueness outside it or of shared evolution over an open time interval.
