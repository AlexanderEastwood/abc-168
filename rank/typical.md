# Typical loss by measure and by category

Use the [lattice criterion](lattices.md) for the fixed background $X=I$, $E=\operatorname{diag}(1/2,1,2)$ and the Euclidean norms there. Keep the symbol fixed and vary the lattice $B^{-1}\mathbb Z^3$, either over invertible real matrices with Lebesgue measure or over proper rotations with normalized Haar measure. In both cases almost every $B$ has loss infimum $5/2$ with **failure at the endpoint**. On a dense countable intersection of open sets the optimal loss is **five**, even with no axis containing any nonzero frequency.

## A convergence test

Fix any nondecreasing $L\colon [1,\infty)\to [1,\infty)$. With $N=\|k\|$ and $k$ ranging over the indicated lattice, for almost every $B$,
```math
 \limsup_{N\to\infty}\frac{\kappa(k)}{N^{5/2} L(N)}
 =\begin{cases}
  0 & \text{if }\displaystyle\sum_{q\ge1}\frac{1}{q L(q)^2}<\infty,\\
  +\infty & \text{if the sum diverges}.
 \end{cases}
```
The exceptional set can depend on $L$. For $L(N)=(\log(2+N))^s$ with $s\ge0$, the estimate $\kappa=O(N^{5/2}L(N))$ holds precisely for $s>1/2$. At $s=1/2$ an extra factor $(\log\log(16+N))^t$ works precisely for $t>1/2$. The thresholds follow by integral comparison, using a countable sequence of exponents decreasing to each threshold and testing the threshold itself. Monotonicity then gives the conclusions simultaneously for all real exponents. The first threshold implies the stated infimum for unweighted powers.

## The slope calculation

Work first on the unit torus of two slopes $\alpha,\beta$. Let $E_q$ mean that $q\alpha,q\beta$ each have distance at most $u_q=c/(\sqrt q L(q))$ from an integer, with fixed $c>0$. Ignore finitely many initial terms so $u_q<1/2$. The probabilities are $4u_q^2$. If the sum converges, almost surely only finitely many events occur.

To treat divergence put $m=da$, $n=db$, $d=\gcd(m,n)$ and $f_u(x)=1_{\{\mathrm{dist}(x,\mathbb Z)\le u\}}$. Write the one-coordinate intersection probability as $4u_m u_n+e$. Fourier orthogonality gives
```math
 e=\sum_{j\ne0}\widehat f_{u_m}(bj)\,\overline{\widehat f_{u_n}(aj)} .
```
Indeed the matching nonzero Fourier indices satisfy $m\ell=n h$. Direct integration gives $|\widehat f_u(j)|\le\min(2u,1/(\pi|j|))$ for $j\ne0$. Hence $|e|\le C/(ab)$. Splitting at $1/(bu)$ gives
```math
 \sum_{j\ne0}|\widehat f_u(bj)|^2\le C u/b,
```
so $|e|^2\le C u_m u_n/(ab)$ by Cauchy–Schwarz. Since the two coordinates are independent, the event covariance has magnitude at most
```math
 |(4u_m u_n+e)^2-(4u_m u_n)^2|
 \le C u_m u_n/(ab) \le C u_d^2/(ab)^{3/2}.
```
The last step uses monotonicity of $L$. It includes $m=n$. Summing over $m,n\le Q$ and using convergence of $\sum a^{-3/2}$ bounds the variance of the event count by a constant times its mean plus a fixed constant for omitted initial terms.

In fact the count is asymptotic almost surely to $4\sum_{q\le Q}u_q^2$ when this sum diverges. Take the first $Q_j$ at which the mean reaches $j^2$. By Chebyshev's inequality, probabilities of any fixed positive relative error at $Q_j$ are summable. Take a countable sequence of errors tending to zero. Since successive means at these indices have ratio tending to one, monotonicity of the mean and count fills the gaps.

## Returning to frequencies

Fix one axis. After a permutation of the integer coordinates the corresponding column of $B$ spans $(1,\alpha,\beta)$. Write the permuted integer point $Bk=(q,p,r)$, with sign chosen so $q\ge0$. Distance $r_i$ of $k$ to that axis is comparable to $|p-q\alpha|+|r-q\beta|$ by equivalence of norms on the quotient by a fixed line. For $r_i\le1$ and large $N$, we have $N/j\le q\le jN$ for some fixed positive integer $j$ depending on $B$. Conversely, choosing nearest integers for large $q$ gives these comparisons whenever both errors tend to zero.

Apply the slope calculation to both weights $L(\max(1,q/j))$ and $L(jq)$ simultaneously for all positive integers $j$ and rational $c>0$. Convergence or divergence is unchanged by these rescalings by integral comparison. In the convergent case, absence of events for the first weight eventually for each arbitrarily large $c$ implies $r_i\sqrt N L(N)\to\infty$ near the axis. In the divergent case use the second weight and $c\downarrow0$. Discard $q$ with $L(jq)>q^{1/4}$, since their total event probability is finite. Choosing a sequence of hits, we obtain
```math
 (r_i+N^{-p_i})\sqrt N L(N)\longrightarrow 0,
```
since $p_1=p_3=1$, $p_2=3$ and $L(N)\le L(jq)\le q^{1/4}$ on this sequence. Within distance one of each axis $\kappa\asymp N^2/(r_i+N^{-p_i})$, and outside these tubes $\kappa=O(N^2)$, proving the test.

The statements on slope pairs extend to the plane by integer translations. For invertible matrices a column's first entry and the two slopes are smooth coordinates off the zero pivot set. For proper rotations each column is uniformly distributed on the sphere, so the slope density is proportional to $(1+\alpha^2+\beta^2)^{-3/2}$. Thus the exceptional sets have measure zero in both cases. Independence of the three columns is unnecessary.

## Category

For each integer $H\ge1$ consider the matrices admitting a vector $k=B^{-1}m$, $m\in\mathbb Z^3$, with $N>H$ and $r_2\lt N^{-4}$. This set is open by the strict inequalities and dense by rational approximation of the second column, or by [rational rotations](rotation.md) in the rotation case. Intersect all such sets and also exclude the countably many closed nowhere dense conditions that a given column be parallel to a given nonzero integer vector. On this dense intersection no axis is hit, but the middle-axis lower comparison forces growth at least a positive multiple of $N^5$ along a sequence. In fact $N^3 r_2\to0$ along such a sequence, so the [largest possible limiting constant](extremes.md) is attained and the entire interval of normalized limits occurs. In contrast the normalized upper limit on that scale is zero almost surely.
