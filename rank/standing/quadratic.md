# A periodic quadratic solution in the determinant theory

**Claim.** For every $k>0$ and every compact conformal-time interval inside $\eta<0$, the aligned standing wave below extends to order two in a real amplitude $\epsilon$. Spatial coordinates are periodic, with period $2\pi/k$ in $z$. All equations hold modulo $\epsilon^3$. This is an existence statement for coefficients of a formal expansion. It allows homogeneous backreaction and makes no assertion about higher orders or convergence.

The [symbolic verification](quadratic.py) runs with `python -I quadratic.py` and SymPy 1.14. It checks the first-order trigonometric identities, the full matrix evolution, spatial constraints and their propagation, periodic initial data and covariant reconstruction.

## 1. A sufficient evolution system

Use the determinant branch of [Krasnov and Mitsou, Eq. (5.19)](https://arxiv.org/pdf/2012.05706v2#page=21) as written in [the rank calculation, Eq. (2.1)](https://doi.org/10.5281/zenodo.25620692). Let $B$ be the spatial dual of the curvature, $C$ its temporal part, $E=B\psi^{-1}$ and $f$ the coefficient of the real four-form. Take spatial rows and internal columns. Define

```math
a=-1/\eta,\qquad L=a^{-1}\partial_\eta,\qquad D=a^{-1}\partial_z,\qquad [L,D]=-D.
```

Let $K$ act by $e_3\times$, let $P=\operatorname{diag}(1,-1,0)$, and put $Q=KP$, $U=P^2$, $Z=I-U$. Here $Q$ denotes a polarization. Denote the normalized densitized inverse spatial metric by $Y$. With $A_\eta=0$, zero shift and $f=a^{-2}\det E$, set

```math
A=iaX,\quad E=a^2V,\quad B=-a^2 M,\quad M=\operatorname{cof}X-iKDX,\quad Y=VM^T.
```

Write $J=\operatorname{cof}V$, $R=\operatorname{cof}M$ and $[X,R]_c=\operatorname{cof}(X+R)-\operatorname{cof}X-\operatorname{cof}R$. Solve

```math
LX=J-X,\qquad LV=[X,R]_c-iKDR-2V. \tag{1}
```

The extra conditions to enforce are

```math
D V_{3\cdot} + i\sum_{j=1}^3 X_{j\cdot}\times V_{j\cdot}=0,
\qquad Y=Y^T=\overline{Y},\qquad
\det M=\det V\in\mathbb R. \tag{2}
```

For existence it suffices to verify that these choices give a solution of the original equations. Indeed, the curvature of $A$ gives the stated $B$ and $C=ia^2J$. Reconstruct $\psi=-V^{-1}M$. Then $Y=Y^T$ gives $\psi=\psi^T$ and the determinant equation gives $\det\psi=-1$. Since $J^TM=-\det(V)\psi$, the same-sector wedge equation is $i\operatorname{sym}(C^TB)=-f\psi$. The mixed wedge equation reduces to $J^T\overline M=M^T\overline J$. Multiplying on the left by $V$ and on the right by $\overline V^T$ gives precisely $\overline Y=Y$, using $\det V$ real. Also

```math
C\psi^{-1}=-ia^2JM^{-1}V=-ia^2 R.
```

Thus the spatial and temporal components of $D_A(\psi^{-1}F)=0$ are the first equation of (2) and the second equation of (1). The conjugates follow by complex conjugation. All inverses exist formally at $X=V=I$ and the background metric is positive on the spatial slices.

## 2. Wave and coefficient space

Take all ten coefficients real in

```math
\begin{aligned}
X &= I+\epsilon(xP+i yQ)+\epsilon^2(uU+vZ+i wK),\\
V &= I+\epsilon(rP+i sQ)+\epsilon^2(dU+gZ+i cK).
\end{aligned}
```

Cofactors, the bilinear cofactor in (1) and the spatial operation $-iKD$ preserve this coefficient space through order two. In particular $\det V$ is real. For $p=-k\eta>0$ and any fixed real $\delta$, write $C=\cos(p+\delta)$ and $S=\sin(p+\delta)$ for the two trigonometric factors in the next display. Use

```math
\begin{aligned}
t &= 2(S-pC)\cos(kz)/k^3,\\
h_P &= 2p^3 C\cos(kz)/k^3,\qquad
h_Q = -2p^3 S\sin(kz)/k^3.
\end{aligned}
```

Set $x=t+Lt$, $y=-Dt$, $r=-t-h_P$ and $s=-h_Q$. Writing $h=h_PP+i h_QQ$, the linear coefficients are $M_1=h-tP$, $J_1=h+tP$ and $\psi_1=-2h$. Direct differentiation gives

```math
\begin{aligned}
Lx&=-r-x, & Ly&=-s-y,\\
Lr&=-2r-2x-D^2x-2Dy, & Ls&=-2s-2y-D^2y-2Dx.
\end{aligned}
```

These are the linear terms of (1). The order-one coefficient of $Y-\overline Y$ is $2i(s-y-Dx)Q=0$.

## 3. Spatial constraints and their propagation

Put

```math
\begin{aligned}
F_2 &= 2x^2-2y^2+2xDy-2yDx-r^2+s^2-(Dx)^2+(Dy)^2,\\
G &= Dg-2w+2c+2ry-2sx,\\
P_z &= -w+c+Du+ry-sx+rDx-sDy,\\
H &= -4u-2v+2d+g+2Dw+F_2.
\end{aligned}
```

The spatial closure, $Y-Y^T$ and $\det V-\det M$ in (2) have zero constant and linear terms. Their quadratic coefficients are $G e_3^T$, $2iP_z K$ and $H$, respectively. The quadratic coefficient of $Y-\overline Y$ is also $2iP_z K$. Thus the skew equation enforces every remaining mixed wedge component at this order.

Differentiating the three displayed expressions with (1) and $LD=DL-D$ gives, before setting any constraint to zero,

```math
LG=-3G,\qquad LP_z=-4P_z+\tfrac12(G+DH),\qquad LH=-6H+2DP_z. \tag{3}
```

The check computes (3) using independent spatial derivatives of the ten coefficients. The identities hold pointwise throughout the evolution.

## 4. Periodic data and existence on the interval

Choose any initial time in the interval. Set $u=v=w=0$ there. Then $G=P_z=0$ requires $Dg=2(rDx-sDy)$. Both products have zero mean. Write $x=x_c\cos(kz)$, $r=r_c\cos(kz)$, $y=y_s\sin(kz)$ and $s=s_s\sin(kz)$ at this time. For any real $m$, take

```math
g=m+\tfrac12(r_c x_c+s_s y_s)\cos(2kz),\qquad
c=sx-ry-rDx+sDy,\qquad
d=-\tfrac12(g+F_2).
```

These data solve $G=P_z=H=0$ pointwise. In particular the mean of the scalar source is absorbed in $2d+g$ and the momentum source integrates to zero. More generally one can choose periodic $u,v,w$ freely on this slice, add $2u$ to the displayed $g$, add $w-Du$ to $c$, and impose $2d=4u+2v-g-2Dw-F_2$ using the new $g$.

At order two, (1) is linear in the six unknown quadratic coefficients with known forcing from the first order. For the displayed data only frequencies $0,\pm 2k$ occur. Each frequency therefore obeys a finite linear ordinary differential system with smooth coefficients on the specified compact interval. This gives a solution on the whole interval. Uniqueness for (3) keeps all three constraints zero. Section 1 now verifies the original covariant equations through second order on every slice.

The example needs only one allowed choice of data. Any third-order obstruction must also account for other freely addable solutions of the linearized equations, including those outside this coefficient space.
