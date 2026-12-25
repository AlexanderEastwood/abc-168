# A cubic compatibility identity for the aligned wave

Use the notation of the [quadratic calculation](quadratic.md). The periodic standing wave passes the determinant equations through order two. **It cannot extend through order three on any negative conformal-time interval with nonempty interior** on the stated branch of the covariant system. This argument concerns smooth formal coefficients with the specified first variation. It leaves open other first variations.

The [symbolic check](cubic.py) runs with `python -I cubic.py` and SymPy 1.14. It derives an identity in spatial derivatives at an arbitrary point. A single spatial harmonic then suffices to show incompatibility.

## 1. Reduction for a necessary test

Suppose there is a real solution through order three. The specified first variation already uses the gauge in the quadratic calculation. At each higher order use a real coordinate change and internal frame change to reach the same gauge. To see why these are available, the same-sector and mixed wedge equations together with symmetry of $\psi$ imply

```math
C=i f E^{-T}+WB,\qquad W^T=-W,\qquad W=\overline W,
\qquad -EB^T=-\overline E\,\overline B^T .
```

Indeed, the same-sector equation leaves the skew term free, and the mixed equation separates into its symmetric and skew parts after multiplication by the inverse magnetic matrices. Since $\det B=-\det E$, reality of $-EB^T$ makes $(\det E)^2$ real, hence $\det E$ real near its positive background value.

At each of orders two and three use a spacetime displacement whose leading term occurs at that order. Its effect on the current gauge residuals is the linear effect at the background. With the Lie derivative convention, a real displacement $(\xi^0,\boldsymbol\xi)$ gives

```math
\begin{aligned}
\delta\log\frac{f}{a^{-2}\det E}
 &= \partial_\eta\xi^0-2a\xi^0-\nabla\cdot\boldsymbol\xi,\\
\delta W &=-[\partial_\eta\boldsymbol\xi-\nabla\xi^0]_\times .
\end{aligned}
```

Here $[v]_\times$ acts by $v\times$. In the first formula the four-form variation contributes $4a\xi^0+\partial_\eta\xi^0+\nabla\cdot\boldsymbol\xi$ and the determinant variation contributes $6a\xi^0+2\nabla\cdot\boldsymbol\xi$. The second formula takes the skew part of the variation of $CB^{-1}$ at $C=ia^2 I$, $B=-a^2 I$.

Setting both new residuals to zero yields a real linear system. Each periodic Fourier coefficient solves a time ODE with skew-Hermitian frequency term and a bounded zeroth-order matrix on the compact interval. The resulting norm bound is uniform in frequency, so smooth periodic sources and zero initial data give smooth periodic displacements. A time integral then fixes $A_\eta=0$ by a complex internal rotation, with the conjugate transformation on the conjugate fields. Include the effect of the order-two transformation on the order-three coefficient before fixing order three. These choices leave the first variation unchanged. Thus the evolution and constraints in the quadratic calculation are necessary for the putative solution.

We may project the higher coefficients using symmetries. With the first variation fixed, the system through cubic order is affine linear jointly in the second and third coefficients. Averaging therefore preserves its solutions. Products of two second-order corrections first occur at order four.

1. Average over the two transverse coordinates. The first variation is unchanged. The resulting equations use only $z$ derivatives.
2. Average over the cyclic action of a quarter-turn about $e_3$ on both matrix indices accompanied by $\epsilon\mapsto-\epsilon$. This is an algebraic symmetry of the reduced system, independent of the transverse periods. The half-turn kills the transverse-longitudinal entries. The quarter-turn retains the span of $U,Z,K$ at even orders and $P,Q$ at odd orders.
3. Average with the involution $X\mapsto S\overline X S$, $V\mapsto S\overline V S$, where $S=\operatorname{diag}(-1,1,1)$. It preserves the previous invariant subspace and fixes the wave. In the curvature and evolution, $SKS=-K$ compensates conjugation of $i$. The cross product in the spatial closure similarly picks up $\det S=-1$.

Consequently, existence would imply a solution in the real coefficient space of the quadratic calculation with cubic coefficients

```math
X_3=x_3P+i y_3Q,\qquad V_3=r_3P+i s_3Q,
```

where all four functions are real. We have imposed no restriction on the longitudinal Fourier content of the quadratic coefficients.

## 2. Pointwise compatibility

Let $H_j$ denote the coefficient of $\epsilon^j$ in $\operatorname{Im}Y_{12}$. Define

```math
Z_2=[\epsilon^2](V_{33}-M_{33})=g-2u+x^2-y^2,\qquad
h_P=-\tfrac12(r+x+Dy).
```

The first-order reality equation $H_1=0$ and its first time derivative give $s=y+Dx$ and $Dr=2y+D^2y+Dx$. The three quadratic spatial equations $G=P_z=H=0$ give

```math
\begin{aligned}
Dg &= 2(Du+rDx-sDy),\\
c &= w-Du-ry+sx-rDx+sDy,\\
2d &= 4u+2v-g-2Dw-F_2.
\end{aligned}
```

In particular

```math
DZ_2=2(r+x)Dx-2(s+y)Dy. \tag{1}
```

The cubic compatibility identity is

```math
(L^2+3L-D^2)H_3=6s Z_2+8y(h_P^2-s^2). \tag{2}
```

The part of $H_3$ linear in the new fields is $s_3-y_3-Dx_3$. Its homogeneous evolution is the same as the first-order evolution. For the homogeneous part, applying $L$ once gives $-y_3-D^2y_3-s_3+Dr_3$. Applying $L$ again gives $-3L(s_3-y_3-Dx_3)+D^2(s_3-y_3-Dx_3)$. This cancels the unknown cubic fields from the left side of (2).

For the full calculation form $Y=VM^T$ through order three before differentiating. Apply the evolution equations to $X,V$ and use $LD^j=D^jL-jD^j$. The script checks cancellation of every cubic variable and its derivatives. Substitute the three quadratic rules above and their spatial derivatives, followed by the two linear reality rules and their spatial derivatives. Expanding the difference between the resulting expression and the right side of (2) gives the zero polynomial. No time or frequency is fixed in this identity.

## 3. A third harmonic that cannot vanish with its derivative

Put $p=-k\eta>0$ and $\alpha=p+\delta$, with the phase fixed. Write $x=X_c\cos(kz)$, $r=R_c\cos(kz)$, $h_P=H_c\cos(kz)$, $y=Y_s\sin(kz)$ and $s=S_s\sin(kz)$. The seed gives

```math
\begin{aligned}
k^3 X_c &=2(\sin\alpha-p\cos\alpha-p^2\sin\alpha), & k^3 Y_s &=2p(\sin\alpha-p\cos\alpha),\\
k^3 H_c &=2p^3\cos\alpha, & k^3 S_s &=2p^3\sin\alpha,\\
R_c &=-2(\sin\alpha-p\cos\alpha)/k^3-H_c.
\end{aligned}
```

Equation (1) fixes all nonconstant spatial modes of $Z_2$. They reduce to $A_2\cos(2kz)$ with

```math
A_2=\tfrac12\big((R_c+X_c)X_c+(S_s+Y_s)Y_s\big).
```

The free mean drops out of the $\sin(3kz)$ coefficient in (2). That coefficient is

```math
3S_s A_2+2Y_s(H_c^2+S_s^2)=-\frac{8p^6}{k^9}f(p),
\qquad f(p)=(2p^2+3\sin^2\alpha)\cos\alpha-5p\sin\alpha.
```

Here $f(p)$ is a scalar function of frequency and time, distinct from the four-form coefficient. At $p=\pi$ and $\delta=0$ the harmonic equals $16\pi^8/k^9$. More strongly, direct differentiation gives

```math
f'(p)=-p\cos\alpha+\sin\alpha\,(1-2p^2-9\sin^2\alpha).
```

At a zero of $f$ with $p>0$, neither trigonometric factor vanishes. The [simple-zero argument](cubic_witness.md#why-one-test-fails-on-every-slice) shows that $f'(p)/\sin\alpha<0$ for every choice of the phase. Thus the harmonic and its first time derivative cannot both vanish at any slice, as $L=-p\partial_p$ on functions of $p$. Differentiating (2) once is legitimate for the necessary evolution since the quadratic spatial constraints propagate and the first variation satisfies reality throughout. The highest time derivative of $H_3$ used here is the third.

Reality requires $H_3$ to vanish identically, a contradiction. The argument is independent of the initial choices used to construct the quadratic solution.
