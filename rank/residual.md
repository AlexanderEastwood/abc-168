# Can small residuals certify closeness to the generator span?

[Exact field orders and notation](fields.md) · [Generator estimates](spatial.md) · [Rational examples](fields.py) · [Output](fields_results.txt)

Fix a positive anisotropic diagonal background at one event. Set $j_*=1$ for three distinct normalized entries and $j_*=2$ for two equal ones. The [exact field kernel](fields.md) on $\mathbb R^3$ already equals the generator space at order $j_*$. A quantitative estimate from imperfect data is a different question. We test whether, for some finite $b\ge0$ and $C$, all smooth data with compact Fourier support off zero satisfy

```math
 \operatorname{dist}_{H^s}(z,\mathcal G_s)
 \le C\|M_j z\|_{H^{s+b}}. \tag{1}
```

Here $M_j$ acting on fields denotes the Fourier multiplier with the unscaled cumulative test matrix as its symbol. Use the ordinary sum of squared component norms. Constants may depend on the diagonal and on a fixed lattice. A finite loss $b$ allows measuring the residual in a stronger norm.

| Frequencies | At order $j_*$ | At order 3 |
|---|---|---|
| Whole space, all nonzero frequencies | Fails | Fails |
| Whole space restricted to $\lvert k\rvert\ge1$ | Fails | Holds for some finite loss |
| Almost every dual lattice basis | Holds for some finite loss | Holds for every lattice with some finite loss |
| A dense countable intersection of open sets of lattice bases | Fails even though the exact kernel equals $\mathcal G_s$ | Holds for some finite loss |

The last two rows distinguish Lebesgue measure from Baire category. The ill-conditioned examples can be dense and have measure zero.

## Distance and approximate tests

At $k\ne0$ let $\Pi(k)$ be the orthogonal projection onto $\ker A(k)^*$. It is smooth by [generator independence](transport.md) and has norm one. Since $M_jA=0$, we have $M_j\Pi=M_j$. The left side of (1) is exactly the $H^s$ norm of the projected data, by Fourier orthogonality. These projections respect the conjugate pairing at opposite frequencies.

**Failure away from zero at orders one and two.** Take a vector $k_0$ of length two on an eigenline. At $j\le2$ a unit vector $u$ lies in $\ker M_j(k_0)\cap\ker A(k_0)^*$ by the sharp [axis bound](axial.md). On a ball of radius $\epsilon$ about $k_0$, we have $\|\Pi(k)u\|\ge1/2$ for small $\epsilon$ while $\|M_j(k)\Pi(k)u\|=O(\epsilon)$ by polynomiality. Multiply $\Pi(k)u$ by a smooth bump supported there, pair with its conjugate on the opposite ball as in [the exact test](fields.md), and normalize in $H^s$. The distance is one and the right side tends to zero for any fixed $b$.

**Failure near zero at any fixed finite order.** The [homogeneous matrix](ranks-review.md) has rank at most 19. Fix a unit direction $\omega_0$. By the [scaled generator estimate](spatial.md) the projection extends continuously to radius zero at this direction, with rank 26. Pick a unit vector in the range of that limiting projection and in $\ker M_j(0)$. Their intersection has dimension at least $26+17-36=7$. Now take balls centered at $\epsilon\omega_0$ of radius $\epsilon^2$. Their directions converge uniformly to $\omega_0$, so the same projection and bump construction works. Again the residual is $O(\epsilon)$ at distance one.

## Order three has a uniform polynomial estimate

For $\rho>0$ put

```math
 \lambda(\rho)=
 \min_{\substack{|\omega|=1,\ \|u\|=1\\ A(\rho\omega)^*u=0}}
 \|M_3(\rho\omega)u\|^2 .
```

The compact feasible set is nonempty. By the rank theorem $\lambda>0$. On any compact interval of positive radii it is bounded below by compactness. The graph is semialgebraic by [Tarski's quantifier elimination theorem, Section 2](https://math.uchicago.edu/~shmuel/lg-readings/Tarski%27s%20original%20paper.pdf#page=19). In fact attainment and minimality are quantified polynomial conditions in real and imaginary parts. The fixed background entries may be treated as real parameters.

Here is why this gives a power bound. At every graph point at least one of the finitely many nonzero polynomials in a quantifier-free description must vanish. Otherwise membership holds on an open neighborhood, impossible for a graph. Take their product and divide out every factor of the second variable. Since $\lambda>0$ we still have a polynomial relation

```math
 p_0(\rho)+\sum_{i=1}^m p_i(\rho)\lambda(\rho)^i=0,
 \qquad p_0\not\equiv0.
```

Where $\lambda\le1$, this implies $|p_0|\le\lambda\sum_{i\ge1}|p_i|$. Near zero and near infinity the nonzero polynomial $p_0$ is bounded below in absolute value by a positive multiple of its lowest and highest powers, respectively. The other coefficients have at most polynomial growth. Combining with compact radii proves that some $c>0$ and integer $N\ge0$ satisfy

```math
 \lambda(\rho)\ge c\min(\rho^N,\rho^{-N}).
```

Thus (1) holds at order three with $b=N/2$ on every fixed torus excluding the constant mode, and on $\mathbb R^3$ with any fixed positive lower frequency cutoff. At low frequencies the bound instead controls the projected data weighted by $|k|^{N/2}$. No optimal exponent is claimed.

## At the lower exact order, almost every lattice admits a finite loss

Write $k=Lm$ for a nonzero integer vector $m$ and an invertible real matrix $L$. Choose one 26-row and 26-column minor $F(k)$ of $M_{j_*}$ that is nonzero somewhere. It exists by the [field order proof](fields.md). It is a real polynomial of degree $D\ge1$ since the rank at zero is smaller. Let $h$ be the largest degree of a matrix entry.

On any bounded box of matrices $L$, fix a unit direction $e$ on which the leading form $F_D$ is nonzero. For each $m$, choose an index $i$ maximizing $|m_i|$. Vary column $i$ of $L$ along $e$ by a parameter $t$. The univariate polynomial $F(Lm)$ on this line has leading coefficient $m_i^D F_D(e)$. Where its absolute value is less than $\delta$, $t$ must be within $(\delta/|m_i^D F_D(e)|)^{1/D}$ of at least one complex root. This follows by factoring the polynomial. Integrating over parallel lines in the bounded box shows

```math
 \operatorname{vol}\{L: |F(Lm)|\lt\delta\}
 \le C_{\rm box}\,\delta^{1/D}/|m|
```

with the set restricted to the box. Take $\delta=|m|^{-3D}$. The bounds sum since $\sum_{m\ne0}|m|^{-4}$ converges in three dimensions. Consequently the union of the bad sets in any tail has volume tending to zero. Exclude also the countably many null sets of exact zeros. Thus for almost every $L$ there is $c_L>0$ with $|F(Lm)|\ge c_L|m|^{-3D}$ for all nonzero $m$. Countably many boxes suffice.

The absolute value of a 26-minor is at most the product of the largest 26 singular values, by the exterior power norm. The largest singular value is bounded by $C_L(1+|m|)^h$. The 26th is therefore at least $c'_L(1+|m|)^{-3D-25h}$. Since $|Lm|$ and $|m|$ are comparable, (1) holds with $b=3D+25h$.

## Dense exceptional lattices admit no finite loss at the lower order

Fix an eigenline $\ell$. For positive integers $q,N$, the set of invertible $L$ for which some integer $m$ satisfies

```math
 |m|>q,\qquad \operatorname{dist}(Lm,\ell)\lt |m|^{-N}
```

is open and dense. To see density choose a unit $e\in\ell$ and round $tL^{-1}e$ to an integer vector $m$ for large $t$. Then $Lm-te$ stays bounded. Add the matrix $(te-Lm)m^{\mathsf T}/|m|^2$ to $L$. This changes $L$ by $O(1/|m|)$, preserves invertibility for large $t$ and sends $m$ to the line exactly. Intersect the open dense sets for all $q,N$ and with the open dense conditions $F(Lm)\ne0$ for each fixed $m\ne0$. The Baire category theorem gives a dense intersection. Every such lattice has exact field order $j_*$.

For these near misses let $k=Lm$ and let $k_0$ be the closest point on $\ell$. At large $|m|$, $|k_0|$ is comparable to $|m|$. Take a unit vector $u\in\ker M_{j_*}(k_0)\cap\ker A(k_0)^*$ as above. Since $A$ is affine in $k$ and has smallest singular value at least $c|k|$ at high frequency,

```math
 \|(I-\Pi(k))u\|\le
 \frac{\|(A(k)-A(k_0))^*u\|}{\sigma_{\min}(A(k))}
 \le C |k-k_0|/|k|.
```

Thus $\|\Pi(k)u\|\ge1/2$ for large $|m|$, whereas polynomiality gives $\|M_{j_*}(k)\Pi(k)u\|\le C(1+|m|)^h |m|^{-N}$. Take the paired torus modes at $k,-k$. For any proposed finite $b$, choose $N>b+h$ and arbitrarily large $q$. The ratio of the residual norm in (1) to the distance tends to zero. This defeats every finite loss even though the exact kernel is unchanged.

The arguments concern linear initial-data tests. A residual estimate with derivative loss does not by itself justify a nonlinear inverse function argument.
