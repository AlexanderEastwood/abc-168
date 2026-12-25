# All frequencies on an axisymmetric background

[Symbolic test](transverse.py) · [Expected output](transverse_results.txt) · [Symmetry-axis test](principal.md)

Use the [fixed-multiplier calculation](ranks-review.md) with electric diagonal $(a,a,a^{-2})$, $a>0$, $a\ne1$. By a proper rotation in the first two coordinates, write a nonzero real wave vector as $(x,0,z)$. The following cumulative ranks are exact.

| Frequency | Canonical | Metric reality | First | Second | Third and higher |
|---|---:|---:|---:|---:|---:|
| Oblique, $xz\ne0$ | 14 | 20 | 25 | 26 | 26 |
| Perpendicular, $x\ne0$, $z=0$ | 14 | 20 | 24 or 23 | 25 | 26 |
| Axial, $x=0$, $z\ne0$ | 14 | 20 | 22 | 24 | 26 |

The third row is the [prior axis calculation](principal.md). The [transport bound](transport.md) gives an upper bound of 26 at every derivative. The argument below establishes the other two rows.

## Splitting the sectors

The proper half-turn $S=\operatorname{diag}(-1,1,-1)$ preserves the background and takes $k$ to $-k$. On each pair of perturbations it acts by $J(U,V)=(SUS,SVS)$. Use this change of variables on the second sector. Its canonical rows now agree with those of the first up to row signs, while each reality row agrees up to the product of its two index signs. The script checks these identities through derivative three. Passing to differences and sums of the two sectors splits the system into independent eighteen-column blocks, each starting with the first sector's seven canonical rows.

The difference block $P$ appends the four symmetric components $11,13,22,33$ at each order, beginning with metric reality itself. The sum block $N$ appends $12,23$ each time. Use the same Taylor coefficients as [the code](ranks.py). Write $r=a^3$.

## Nonzero minors

For $xz\ne0$, a 14-row minor of $P$ through the first derivative is $1536 x^3z^2(r-1)^3/a^{10}$. Two 12-row minors of $N$ through the second derivative are

```math
 \frac{16 x^3 z^3(r-1)^3}{a^8}(r x^2+r-1),\qquad
 \frac{16 x^4 z^2(r-1)^3}{a^8}(z^2+1-r).
```

The last factors have strictly positive sum $r x^2+z^2$. At least one minor is nonzero. Both use all eleven rows through the first derivative. To bound the rank of $P$ at that order, $N$ has rank at least twelve by the second derivative and the total rank cannot exceed 26. Thus $P$ has rank exactly fourteen from the first derivative onward. Its first eleven rows are included in the displayed minor.

For $x\ne0,z=0$, a 14-row minor of $P$ through the second derivative and a 12-row minor of $N$ through the third derivative are

```math
 -\frac{2048 x^5(r-1)^3}{a^5},\qquad
 -\frac{8x^8(r-1)^3}{3a^4}.
```

The $P$ minor includes all eleven initial rows and two first-derivative rows. The $N$ minor includes all nine initial rows and one row from each derivative. Exact elimination over $\mathbb Q(a,x)$ bounds the ranks of $N$ through the first and second derivatives by 10 and 11. These are upper bounds under specialization since all larger minors vanish identically. The displayed minor establishes equality.

**Exceptional frequency.** At the first derivative, $P$ has rank exactly 13 if $r x^2+8(r-1)=0$, otherwise 14. Indeed, the fourteen columns used for the nonzero second-derivative minor span the entire column space by the total rank bound and the nonzero 12-row minor of $N$. Restriction to the first fifteen rows preserves this spanning property. The script checks every 14-row minor of those columns there. Each is a multiple of $r x^2+8(r-1)$, and deleting row 12 in zero-based indexing gives exactly

```math
 -\frac{512x^5(r-1)^2}{a^4}\big(r x^2+8(r-1)\big).
```

Thus the cumulative first-derivative rank is 23 precisely on this exceptional set, which occurs for $0\lt a<1$. The remaining ranks do not change. These ranks describe the stated linearized equations only.
