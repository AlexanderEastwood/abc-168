# When a first derivative misses anisotropy

[Symbolic check](principal.py) · [Expected output](principal_results.txt)

Keep the normalization, field equations and 36 columns of the [rank calculation](ranks-review.md). Take electric diagonal $(a,a,a^{-2})$ for $a>0$ and a real nonzero wave vector $(0,0,x)$ along the symmetry axis. The following ranks hold for every such magnitude.

| Background | Canonical | Reality | First | Second | Third | Fourth |
|---|---:|---:|---:|---:|---:|---:|
| Isotropic | 14 | 20 | 22 | 22 | 22 | 22 |
| Axisymmetric, $a\ne1$ | 14 | 20 | 22 | 24 | 26 | 26 |

These are cumulative ranks. At isotropy all real nonzero wave vectors have the same result, since a simultaneous proper rotation of space and internal coordinates preserves the identity background and the determinant, cofactor, curl and cross-product equations. Away from isotropy this calculation addresses only the indicated axis.

Put $r=a^3$. The script computes minors directly over rational functions in $a,x$. The first two have nonzero determinants $-4x^6/a^{12}$ and $512x^6(r+1)(x^2+1)/a^{13}$. The next three are

```math
\begin{aligned}
D_{22}&=-1024x^6(r+1)((r-1)^2x^2+4)/a^{15},\\
D_{24}&=-16384x^8(r-1)^2(r+1)F/a^{17},\\
D_{26}&=-65536x^{10}(r-1)^4(r+1)
 ((r+1)^2x^2+4(r-1)^2)^2/(9a^{23}),\\
F&=(r+1)^2x^4+(5-6r-7r^2)x^2+4(2r-1)^2.
\end{aligned}
```

For $0\lt r\le 51/100$, the middle coefficient of $F$ is positive and the leading contribution is strictly positive. For $r>51/100$ with $r\ne1$, the quadratic in $x^2$ has negative discriminant $-(r-1)^2(15r^2+10r-9)$. Thus $F$ is positive in the anisotropic case.

For the upper bounds, there are only 14 and 20 rows at the first two steps. The next two matrices have rank 22 and 24 over the rational function field by exact elimination. All larger minors therefore vanish identically and remain zero upon specialization at $a>0$. At $a=1$ exact elimination over the single frequency variable gives rank at most 22 even through the fourth derivative. In all cases the ten gauge columns have a minor $-x^3/a$, and direct symbolic multiplication gives zero against every constraint row through derivative four. This bounds those ranks by 26 without assuming propagation beyond this order.

Consequently a rank of 22 at the first derivative does not distinguish these two backgrounds. The change is in the linearized equations with the chosen multipliers. It does not establish a count of propagating fields, a physical instability or a correction to a published claim.
