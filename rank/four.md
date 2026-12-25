# A smaller elementary loss using four scalar variables

[Exact checks](four.py) · [Output](four_results.txt) · [Lower example](loss.md)

This supplements [the elementary power bound](effective.md). The same procedure gives a smaller sufficient loss by reducing the number of real variables before forming the stationary-point equation. The resulting bound is still far too large to use as an effective regularity threshold in practice. In this argument every matrix norm is Euclidean or its induced operator norm.

## A diagonal patch

Use the symbol of the polynomial rows from the [order calculation](effective.md). Write it as $H_h(k)$ at a homogeneous center $h$. It has 36 columns, and each entry has degree at most fourteen in the center entries and at most four in the frequency components.

First work at $X=I$, $E=\mathrm{diag}(a,b,1/(ab))$ for a positive closed rectangle of $a,b$ avoiding $(1,1)$. This includes repeated pairs if required. For each nonzero frequency let $t=1/\max_i |k_i|$ and $\omega=tk$. Work on one of the six faces of the unit frequency cube by fixing the corresponding component of $\omega$ to $+1$ or $-1$. The remaining two components vary over $[-1,1]^2$. For $0\lt t\le1$ put

```math
 G=(ab)^{14}t^4 H_h(\omega/t),\qquad R=\det(G^*G).
```

Every entry of $G$ is polynomial in $z=(a,b,\omega_j,\omega_l)$ of total degree at most $28+14+4=46$ with degree at most four in $t$. Negative powers of $ab$ have been cleared. The determinant $R$ is a real polynomial with degrees bounded by $D=2\cdot36\cdot46=3312$ in $z$ and $T=2\cdot36\cdot4=288$ in $t$. It is positive for all of these parameters by the full-column-rank theorem in [the smooth proof](smooth.md).

Use the elementary box argument with $n=4$, replacing forty by $D$, forty-one by $D+1$, and eight by $T$ throughout the perturbation and degree estimates. Free exponents below $D$ give at most $D^n$ monomials. Each replacement decreases total degree by at least one, so a branch has at most $D+1+n(D-1)$ replacements. This yields the bound

```math
 R\ge c t^N,\qquad N=T(D+2+n(D-1))D^n=573801499005806444544 .
```

The entries of $G$ are bounded on the compact box down to $t=0$. The determinant is the product of the squared singular values, so $R\le C^{70}\sigma_{\min}(G)^2$ with a uniform $C$. Since $ab$ is bounded above and away from zero, this proves the estimate with loss $b_0=(N-8)/2$ in these diagonal coordinates. A compact collection of positive anisotropic triples is covered by finitely many such rectangles, after choosing an ordering of entries. The [rank theorem](README.md) includes the boundaries of the rectangles and triples with exactly two equal entries. On a fixed torus $|k|$ is bounded away from zero on the nonzero lattice. The uniformly invertible frame changes below give $|k'|\ge c|k|$ with a common $c>0$. Thus the transformed frequencies with $\max_i |k_i'|\le1$ lie in a compact annulus of positive radii. Compactness and injectivity give a uniform lower bound there without the large-frequency calculation.

## Why the non-diagonal electric gauge costs at most one more derivative

Work on the compact homogeneous center patch in the smooth proof. Split the rows into $\mathcal L_h$ (canonical, reality, clock gradient and harmonic divergence) and $S_h$ (skew electric). Use the original uncleared gauge rows here. They differ from the cleared ones by uniformly bounded invertible multipliers at these centers.

Let $U$ be the field transformation to a diagonal background $d$ by the constant spatial and internal frame changes and time rescaling of the smooth proof. Let $k'$ be the transformed frequency. The matrices $U,U^{-1}$ are uniformly bounded on the patch and $|k'|$ is comparable to $|k|$. No continuous choice of diagonalizing rotations is needed. The covariance of the canonical and reality rows gives their transformation by bounded matrices. The clock is a scalar. The matrix $K$ in the harmonic divergence is a tensor density of weight one, so its divergence also transforms by a constant bounded matrix under these constant spatial frame changes. The same law holds off shell in the stated neighborhood by the symmetrical real extension defining $K$. Hence

```math
 \|\mathcal L_d(k')U w\|\le C\|\mathcal L_h(k)w\|.
```

Let $J_h(k)$ denote the six complexified infinitesimal internal rotations on the fields. Then $\mathcal L_h J_h=0$ by gauge covariance, evaluated at a zero of those equations. Indeed a time-independent internal rotation that can vary over space preserves the zero temporal potential and the fixed lapse and shift, so the rotated solution has vanishing canonical and reality tests. The trace and metric density are unchanged by the rotation, as are their spatial gauge rows. Also $\|J_h\|\le C(1+|k|)$ by the connection transformation, and $S_hJ_h$ is uniformly invertible by the positive pair sums of the symmetric electric matrix. These statements also hold at $d$. Internal rotations transform into internal rotations under $U$, since the internal change is constant and spatial changes commute with them.

For each $w$ choose a rotation parameter $\xi$ so that $v=Uw-J_d(k')\xi$ has $S_d v=0$. The diagonal estimate applied to $v$ then gives

```math
 \|v\|\le C(1+|k|)^{b_0}\|\mathcal L_h(k)w\|.
```

Write $w=U^{-1}v+J_h(k)\eta$. Applying $S_h$ and using the uniform inverse gives $\|\eta\|\le C(\|S_hw\|+\|v\|)$. Thus $\|w\|\le C(1+|k|)^{b_0+1}\|H_h(k)w\|$. The extra derivative allows the connection to change when the skew electric condition is restored.

Taking $b=b_0+1$ in the smooth proof, the sufficient input regularity for closeness is $C^{2b+16}=C^{N+10}$. This calculation makes no assertion of optimality.

The input order above is a sufficient bound using [the finite margin argument](effective.md). Even the reduced bound is impractical. The [lower example](loss.md) tests only one particular residual norm. It leaves open how close these estimates can be brought together.
