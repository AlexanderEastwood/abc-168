# Off-diagonal checks of the spatial reduction

[Symbolic calculation](covariant.py) · [Output](covariant_results.txt)

Use [the covariant equations](formal.md) as field equations, following [Krasnov and Mitsou (5.19)](https://arxiv.org/pdf/2012.05706v2#page=21). Their (5.20) has an additional equation (5.21) for an auxiliary field. No such field is included here.

## Normalization and temporal signs

Write $P=\operatorname{cof}\psi$ with $\psi$ the upper-index symmetric matrix. For $\widetilde H=1+\det\psi$, the derivative matrix is $P$ and $\det P=(\det\psi)^2$. On the constraint $\det\psi=-1$ the derivative of $H=\widetilde H/\det P$ is therefore $P=-\psi^{-1}$. In particular $\psi P\psi=-\psi$. See [Eqs. (4.17)–(4.21)](https://arxiv.org/pdf/2012.05706v2#page=12) and [the determinant case (4.29)](https://arxiv.org/pdf/2012.05706v2#page=13).

Let $B=E\psi$, $Q=-EB^T$ and $M=F_0B^{-1}$. The mixed wedge equation gives $M^T+\overline M=0$. Its symmetric part is imaginary and its skew part is real. The unmixed equation gives $\operatorname{sym}M=ifB^{-T}\psi B^{-1}=-if Q^{-1}$. Since $f$ is real and nonzero, $Q$ is real. For any symmetric $\psi$,

```math
 Q\operatorname{cof}E=-(\det E) B,\qquad
 Q\operatorname{cof}B=-(\det B) E.
```

With $\det B=-\det E$ these identities give opposite signs for the two lapse terms in $F_0=MB$ and $\Sigma_0=ME$.

## Shift and rotation

The following calculation uses the [spatial decomposition (3.1)–(3.5)](https://arxiv.org/pdf/2012.05706v2#page=7) and $\theta=s^a A_a-A_0$ as in [(3.21)](https://arxiv.org/pdf/2012.05706v2#page=8). Let $G=D_a E^a$. Crosses on the left by a spatial matrix affect spatial indices. Crosses by $A_0$ or $\theta$ act internally on each row. Expanding the curvature and covariant curl gives

```math
\begin{aligned}
 -[s]_\times B+D_A A_0 &=\mathcal L_s A-D_A\theta,\\
 D_A\times(-[s]_\times E)-A_0\times E
 &=\mathcal L_s E+\theta\times E-s G^T .
\end{aligned}
```

For instance, the first term on the left of the first identity has component $s^bF_{ba}$. The ordinary Lie derivative acts on a one-form in the first row and a vector density of weight one in the second row. The connection variation $-D_A\theta$ contains both $-\partial_a\theta$ and $\theta\times A_a$. These identities follow directly from the covariant definitions. The script tests them with arbitrary first jets before imposing $G=0$. Finally, substituting $A=iX$ gives $iD_A\times Y=i\operatorname{curl}Y-J(X)Y$ for general spatial matrices, with $J$ the cofactor derivative.

Together these formulas give the canonical evolution used by the [multiplier argument](multipliers.md). In the polynomial action [(6.1)](https://arxiv.org/pdf/2012.05706v2#page=29), the conjugate electric equation gives $\Xi\overline B=0$ and thus $\Xi=0$ on this branch.
