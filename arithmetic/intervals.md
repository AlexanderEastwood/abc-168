# A clock from counting, with a sharp digit budget

Under the [short primitive lift rule](window.md) at a prime $p\equiv3\pmod4$, count how many intermediate events are possible between zero and a reachable endpoint $S$. Include both endpoints. Restrict the count to an arbitrary residue class of the three entries modulo $D=p^k$, allowing $D=1$. Can each such count tell the same time?

**Answer.** At real scale $L\to\infty$ and fixed positive definite limiting endpoint $S/L\to Y$, the normalized counts converge uniformly over all residue classes to the same clock reading precisely when $D=o(L)$. For $L=p^{n/3}$ this requires $n-3k\to+\infty$. Thus the number of retained digits can diverge. Reading the entire record at once fails this test. The time scale, pulse rule and use of equal weights are inputs. This does not show that a physical observer carries such a clock.

The idea of estimating timelike separation by interval counts is established. See [Rideout and Wallden, section 2](https://arxiv.org/pdf/0810.1768#page=5). Here the counts are on a deterministic arithmetic lattice, with a uniform estimate over congruence classes.

The counts below work with any positive integer modulus $D$ on the entry lattice. For retained digits of a single prime take the indicated powers. We assume the safe height and diverging scale conditions in the [window construction](window.md).

## Exact interval and volume

Write $X\preceq S$ for positive semidefinite $S-X$. The intermediate events are precisely the integral symmetric matrices in

```math
 K(S)=\{X:0\preceq X\preceq S\}.
```

Indeed the [decomposition](window.md) gives a path to $X$ followed by a path for $S-X$. Every partial sum is bounded by $S$ in this order, hence stays in the box. With $R$ a chosen residue let $N_R(S,D)$ be the count in that class. Each integral branch congruence bijects the interval with the transformed one, carrying $R$ along, provided both endpoints fit. This is exact, since the inverse also preserves positive semidefiniteness and integrality.

In the three independent entry coordinates the volume is

```math
 V(S)=\frac{\pi}{6}(\det S)^{3/2}.
```

For $S=I$ the time slice at $t$ is a disk of radius $\min(t,1-t)$ for $0\le t\le1$ in the [real cone coordinates](window.md). The transformation to entries has absolute Jacobian two. Integrating gives $\pi/6$. Congruence by $S^{1/2}$ sends this interval onto $K(S)$ for $S$ positive definite. Its Jacobian is $(\det S)^{3/2}$ by diagonalizing and multiplying the three entry factors. Orthogonal changes preserve the Frobenius inner product, hence volume. For singular $S$ the interval is a point or segment. Define $V(T)=0$ for $T$ outside the positive semidefinite cone.

## Finite bound

Tile by cubes of side $D$ centered at the lattice of class $R$. Within each cube the operator norm of the difference from its center is at most $D$ by the row sums. The union of cells with counted centers contains the interval from $DI$ to $S-DI$, and is contained in that from $-DI$ to $S+DI$. Thus

```math
 V(S-2DI)\ \le\ D^3 N_R(S,D)\ \le\ V(S+2DI).
```

Define the clock and target by

```math
 \widehat\tau_R=\frac{D}{L}\left(\frac{6N_R(S,D)}{\pi}\right)^{1/3},
 \qquad \tau=\frac{\sqrt{\det S}}{L}.
```

The target is the usual flat proper time in the chosen real coordinates. Squaring after taking cube roots gives

```math
 |\widehat\tau_R^2-\tau^2|
 \le \frac{2D\operatorname{tr}S+4D^2}{L^2}.
```

When the lower interval is empty, use $\det S\le 2D\operatorname{tr} S$ since the smaller eigenvalue is below $2D$. On bounded rescaled regions the absolute error is $O(\sqrt{D/L})$ for $D=o(L)$ and improves to $O(D/L)$ away from the null boundary.

The square-root rate is sharp. Take $S=\operatorname{diag}(L,D)$ with $L/D$ a diverging integer and take the zero residue. The second diagonal entry of an intermediate event is zero or $D$, forcing the off-diagonal entry to vanish. Thus $N_0=2(L/D+1)$, so $\widehat\tau_0$ is of order $(D/L)^{2/3}$ while $\tau=\sqrt{D/L}$. Even counting the longest chain behaves differently. From zero to $\operatorname{diag}(L,0)$ one has $L$ successive unit steps although the target time is zero.

## Necessity for every timelike limiting endpoint

Suppose $S/L\to Y$ positive definite. When $D=o(L)$ the estimates give the same positive clock limit uniformly in $R$. A uniform intermediate event then has residue probabilities $(1+O(D/L))/D^3$.

Conversely, pass to a subsequence with $D/L\to c\in(0,\infty]$. If $c=\infty$, the number of occupied classes is at most $O(L^3)=o(D^3)$. Unoccupied classes read zero. If $c$ is finite, put $T=Y/c$. In coordinates divided by $D$, the count for class $R$ is the number of integer translates of $R/D$ lying in $K(S/D)$. The limiting multiplicity function

```math
 m(x)=\sum_{j\in\mathbb Z^3}\mathbf1_{K(T)}(x+j)
```

is periodic and takes different constant values on two open sets. To see this, take a small bounded patch of the lower boundary $X=vv^T$ with $v\ne0$ and $T-X$ positive definite. Only finitely many translated intervals meet its neighborhood. Avoid all other translated boundaries. This is possible because for nonzero symmetric $U$,

```math
 \det(U\pm vv^T)=\det U\pm v^T\operatorname{adj}(U)v
```

is a nonzero polynomial in $v$. Thus each other lower boundary or translated upper boundary cuts a set of empty interior in the patch, except possibly an upper boundary with its apex at zero. That boundary requires $-X$ positive semidefinite, impossible here. Crossing the remaining patch changes just one membership.

Take a small closed ball of positive radius in each adjacent open region away from all boundaries. The two integer counts persist throughout the balls as $S/D\to T$, by compactness and the finite number of candidate translates. Since $D\to\infty$, a positive fraction of the residue grid falls in each region modulo the integer lattice. The clocks there have distinct limits, and the residue law of a uniform event cannot converge to uniform in total variation. Indeed the average count per class tends to $V(T)$ by the bound with modulus one, so at least one region has a positive limiting discrepancy from the average. This proves necessity for both tests.

[Exact checks](check_intervals.py) · [Expected output](intervals_results.txt)
