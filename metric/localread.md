# A local Hamiltonian and a fixed propagation radius give different costs

[Exact checks](check_localread.py) · [Results](localread_results.txt) · [Unrestricted motion](multiread.md)

**What is assumed.** Put $n$ cells on a line. This note imposes spatial neighborhoods. It does not assume the [simple energy spectrum](arcparity.md) or any conservation law. Each contains data and an eight-state pointer. A data label $x_j$ is one direction modulo seven. This includes the $n$ [independent](cost.md) direction summaries, or one designated slot for each of $n$ retained [incidence types](overlap.md). Place the cells in any chosen order. The control acting on the labels can be any prescribed collection of coordinatewise permutations. Let the pointer at each cell transform by the same permutation as its data label.

Use the mean squared speed cost $A$ of the joint system on prepared inputs, over time $T$, with uniform independent labels, product data states conditional on labels and a pure product blank. Measure each pointer in its local label basis. Require perfect readout on every data input with definite labels. The labels may be degenerate. The proofs allow an arbitrary conditional product density matrix supported on each label tuple. All constructions leave the data unchanged within each branch.

* If the Heisenberg evolution of every single-cell pointer projector has **radius at most $L$** for the whole motion, the cost is at least $n\arccos^2(1/\sqrt8)/(2L+1)$ in units of $TA$. A fixed radius forces growth linear in $n$.
* If instead the generator is a sum of terms each on **at most three consecutive cells**, with no common strength limit and a uniform superposition blank at each cell, the exact infimum is
```math
 \inf TA=\arccos^2(8^{-n/2}).
```
  No such path attains this infimum when $n>3$. The upper construction commutes with simultaneous relabeling on data and pointers at every cell.

* If in addition the sum of interaction strengths crossing each interval boundary is at most $B$, the [finite propagation estimate](#fixed-local-strengths-restore-linear-growth) gives a lower bound proportional to $n/(1+BT)$ for fixed error below $7/8$. For perfect readout this gives linear growth at fixed $B,T$. A matching order is possible using parallel one-cell rotations.

Thus even finite interaction range does not force the mean motion to grow like the unit-equilateral [arithmetic tensor geometry value](cost.md) $w=9n/2$. The radius bound is a different assumption. The cost here ignores the strength required away from the prepared states. Neither model supplies a physical spacetime metric.

## Radius bound

For one conditional product input, purify each cell separately if necessary. Denote the evolved pure joint state including the untouched references by $y(t)$. For the local projection $Q_j$ testing the correct answer at cell $j$, put $s_j(t)=\langle y,Q_j y\rangle$. By radius $L$ we mean that $U(t)^*Q_j U(t)$ acts only on cells within $L$ of $j$. When two such neighborhoods are disjoint, the initial product state gives
```math
 \langle (Q_j-s_j)y,(Q_k-s_k)y\rangle=0.
```
Within each residue class of positions modulo $2L+1$, the nonzero fluctuation vectors are therefore orthogonal. Their norms are $\sqrt{s_j(1-s_j)}$. Projecting the velocity onto their normalized directions and using $\operatorname{Re}\langle y,\dot y\rangle=0$ gives
```math
 \sum_{j=1}^n \left|\frac{d}{dt}\arccos\sqrt{s_j(t)}\right|^2
 \le (2L+1)\|\dot y(t)\|^2.
```
This holds almost everywhere. Each angle is the spherical distance to the unit vectors in the corresponding range, hence absolutely continuous. Its derivative vanishes almost everywhere on either endpoint level.

Integrating by Cauchy–Schwarz and using $s_j(T)=1$ bounds $T\int\|\dot y\|^2$ below by the sum of squared initial angles divided by $2L+1$. For each cell the eight blank probabilities sum to one. Averaging over labels and using [convexity](multiread.md) gives the asserted bound. The same argument with correct marginal probabilities at least $1-\epsilon$ gives
```math
 TA\ge\frac{n}{2L+1}
 \left(\arccos(1/\sqrt8)-\arcsin\sqrt\epsilon\right)_+^2.
```
For perfect readout take disjoint blocks of at most $L+1$ cells. Simultaneous optimal controlled rotations on each block with uniform blanks give
```math
 TA\le\left\lceil\frac{n}{L+1}\right\rceil
 \arccos^2(8^{-(L+1)/2})
```
for a feasible path. The product speeds add in squares since each block trajectory is real in its pointer basis and orthogonal to its derivative. In particular the radius-zero lower bound is sharp. This block construction is only for the radius model.

## Three-cell generators

For a definite data tuple $x$, put $b=\sum_{z=1}^8|z\rangle/\sqrt8$, $\alpha=1/\sqrt8$ and form real pointer vectors
```math
 r_j=|x_1\rangle\otimes\cdots\otimes |x_j\rangle\otimes b^{\otimes(n-j)},\qquad 0\le j\le n .
```
Their Gram matrix is $G_{jk}=\alpha^{|j-k|}$. In their span the dual basis $d_j$ satisfying $\langle d_j,r_k\rangle=\delta_{jk}$ is
```math
 (1-\alpha^2)d_j=
 \begin{cases}
 r_0-\alpha r_1 & j=0,\\
 (1+\alpha^2)r_j-\alpha r_{j-1}-\alpha r_{j+1} & 0\lt j\lt n,\\
 r_n-\alpha r_{n-1} & j=n .
 \end{cases}
```
This follows by direct multiplication with $G$, also proving independence.

Use the skew generators
```math
 K_j=d_{j+1}d_j^*-d_j d_{j+1}^*,\qquad 0\le j\lt n.
```
Only their restriction to this span matters. Each has an implementation supported on the cells from $\max(1,j)$ through $\min(n,j+2)$ inclusive. Indeed all prefixes used in the two dual vectors have identical factors outside this window. Remove the common factors and take the same wedge on the window, tensored with identity elsewhere. A prefix cut inside or on the boundary of the window has the removed factors, so the formula is exact there. For a cut strictly outside, the window equals that of the nearest boundary cut, which is neither $j$ nor $j+1$ on that side. Both local inner products vanish. Thus the span is invariant and the desired action is exact.

Condition each such local operator on the definite data labels **only in its own window**, by summing with their corresponding local label projections. This lifts it to all data inputs. Multiplying the skew operator by $\mathrm i$ gives a Hermitian generator. Relabeling both data and pointer conjugates every local prefix to the corresponding relabeled prefix, so the lifted generators commute with all the simultaneous permutations. All Gram matrices and the following coefficients are independent of $x$.

## Interior motion and endpoint preparation

Work in the real span of the prefixes. At a unit vector $y=\sum c_j r_j$ with all $c_j>0$, the $n$ velocities
```math
 K_jy=c_j d_{j+1}-c_{j+1}d_j
```
are linearly independent by comparing coefficients from the left in the dual basis. They span the tangent space of the unit sphere. Thus any smooth arc in this region is generated by smooth real combinations of the local operators. The coefficients are bounded on a compact arc strictly inside the region. The shorter great-circle arc joining two such points stays there, being a positive linear combination of its endpoints in the interior of the arc.

We also need exact short paths from $r_0,r_n$ into this region. Here is an elementary controllability argument at fixed $n$.

1. The $K_j$ generate the entire real skew algebra on the span. In fact, for consecutive wedges $u\wedge v$ and $v\wedge w$, their commutator gives $\|v\|^2 u\wedge w$ up to sign and terms in the two original wedges. Induction supplies all pairs of dual basis elements, whose wedges span the skew algebra.
2. For any $h>0$ take all conjugates $V K_j V^{-1}$ with $V$ a finite product of rotations $\exp(t K_i)$ of total length budget $\sum |t|\|K_i\|_{\rm op}\lt h$ on this span. Their linear span is still the entire algebra. Mixed derivatives of these conjugations at the identity give every iterated bracket with the original generators. Difference quotients lie in the span, which is closed by finite dimension.
3. Choose a basis of $D=n(n+1)/2$ such conjugates. The product of their exponentials with $D$ variable angles has invertible derivative at zero, so it covers a neighborhood of the identity by the inverse function theorem. Shrink the angle domain to make the total middle rotations cost less than $h$ in length. Implement each conjugated rotation by its three factors. Any point close enough to either endpoint is consequently reachable from that endpoint with length below $(2D+1)h$, since a small rotation maps the endpoint to the nearby point.

Take unit vectors with all coefficients positive arbitrarily close to the two endpoints, for example by adding a small positive multiple of $\sum r_j$ and normalizing. Connect both ends as above and use the interior great circle between them. As $h\downarrow0$, choose the nearby points converging to their endpoints. This gives exact paths from $r_0$ to $r_n$ with length approaching $\arccos(\alpha^n)$. Each piece can run at constant speed and every data tuple has the same speed profile. Allocate durations proportional to lengths, omitting stationary pieces. Then $TA$ equals the square of the total length. The [unrestricted lower bound](multiread.md) proves the formula for the infimum.

For $n>3$ equality would require the exact shorter spherical arc at constant speed. Its initial velocity has nonzero component along $\bigotimes_j(|x_j\rangle-\alpha b)$, with the data unchanged. Every three-cell generator acting initially has zero such component, since at least one untouched pointer factor is $b$. This excludes attainment for piecewise smooth paths with finite one-sided generators, even if the data can move. The bounds below quantify what happens with a common strength limit.

## A quantitative gap at bounded strength

For $n\ge4$ and the same uniform product blank, suppose in addition that the whole generator has $T\sup_t\|H(t)\|_{\rm op}\le M$. For any feasible path,
```math
 TA\ \ge\ \gamma^2+
 \frac{(5/9)\gamma^2-\gamma/4}{8M^2},\qquad
 \gamma=\arccos(8^{-n/2}).
```
This is a positive penalty uniform in the number of cells at fixed $M$. A bound on each local term gives a bound on $M$ by summation, which can grow with $n$.

Rescale time to $[0,1]$, so each purified input path has speed $v=\|\dot y\|\le M$ and its integrated squared speed contributes to $TA$. Let $Q$ project onto the full correct pointer label and put $\phi(t)=\arcsin\|Q y(t)\|$. The net increase is $\gamma$, and $|\dot\phi|\le v$ almost everywhere by the distance interpretation above. Thus $M\ge\gamma>1$.

Let $R$ project onto pointer states differing from the blank in at most three cells, using the orthogonal splitting into the blank line and its complement at each cell. Every allowed instantaneous generator $K(t)=T H(Tt)$ satisfies $R K(t)y(0)=K(t)y(0)$. The overlap bound
```math
 \|QR\|_{\rm op}\le\omega=\sqrt{1-(7/8)^4}
```
follows because the correct product label has squared projection $(7/8)^4$ onto the subspace with all first four pointer cells orthogonal to the blank. This subspace is orthogonal to $R$. Here the target tuple is fixed by the initial input. Both projectors therefore act as the identity on data and reference factors.

Take $h=1/(8M^2)$. For $0\le t\le h$ we have $\|Qy(t)\|\le1/64+Mt\le9/64$. Also
```math
 \|Q\dot y(t)\|\le \omega v(t)+M^2 t
```
by splitting $\dot y$ with $R,I-R$ and using $\|(I-R)K(t)y(t)\|\le M\|y(t)-y(0)\|$. Therefore $\dot\phi\le (2/3)v+2M^2t$ on this interval almost everywhere, since $\omega/\sqrt{1-(9/64)^2}<2/3$. For the remaining time use $\dot\phi\le v$. Integrating and applying Cauchy–Schwarz gives
```math
 \gamma\le\sqrt{(1-5h/9)\int_0^1 v(t)^2\,dt}+M^2h^2.
```
Since $M^2 h^2=h/8$, squaring after subtraction gives a lower bound $(\gamma-h/8)^2/(1-5h/9)$ per input. Its excess over the displayed right side is $h^2(5\gamma/9-1/8)^2/(1-5h/9)\ge0$. Average over inputs. Thus any sequence approaching the unrestricted value for a fixed $n\ge4$ needs unbounded duration times peak operator norm.

## A length-dependent penalty

The same strength model also gives a larger gap on long chains unless $M$ is extremely large. For $n\ge8$ set $k=\lfloor n/2\rfloor$, and write $\tau=\Pr(\mathrm{Binomial}(n,7/8)\le k+2)$. Then
```math
 TA-\gamma^2\ge
 \left[\pi^2-(\pi-\gamma)^2\right]
 \left(\frac{(k-3)(1-\tau)}{24M}-
 \frac{\tau}{\sin^2\gamma}\right).
```
For instance $\tau\le 2^n 8^{-(n-k-2)}$ by summing binomial coefficients, which decays exponentially in $n$. The penalty only improves the basic bound when the bracket is positive. For example it gives no improvement at $n=8$.

Let $N$ count cells orthogonal to the initial pointer blank. The operator $D=\min(k,\max(3,N))-3$ begins at zero on the prepared input. At the end its expectation is at least $(k-3)(1-\tau)$, since $N$ has the indicated binomial distribution on every vector with the correct final pointer label. Each term of the rescaled generator $K(t)$ changes $N$ by at most three. The operator norm of each band of fixed change $j$ is at most $M$ because its input blocks and its output blocks are separately orthogonal. Commuting that band with $D$ multiplies each block by a scalar of modulus at most $|j|$. Summing $j=-3,\ldots,3$ gives $\|[D,K(t)]\|\le12M$. Furthermore this commutator is supported on both sides by $P=1_{1\le N\le k+2}$, since $D$ is constant on both plateaus. Integrating the derivative of the expectation therefore gives
```math
 (k-3)(1-\tau)\le12M\int_0^1\|P y(t)\|^2dt .
```

Put $\theta=\arccos\operatorname{Re}\langle y(0),y(1)\rangle$. Because the endpoint lies in the correct pointer range, $\gamma\le\theta\le\pi-\gamma$. The constant-speed shortest arc $z(t)$ joining the actual endpoints has $Pz(t)=\sin(\theta t)Py(1)/\sin\theta$, of squared norm at most $\tau/\sin^2\gamma$. Since $u=y-z$ has both endpoints zero and $z''=-\theta^2z$, integration by parts and the interval Poincaré inequality give
```math
 \int_0^1\|\dot y\|^2dt-\theta^2
 =\int_0^1(\|\dot u\|^2-\theta^2\|u\|^2)dt
 \ge(\pi^2-\theta^2)\int_0^1\|u\|^2dt.
```
Use $\|Py\|^2\le2\|Pz\|^2+2\|u\|^2$ and average over inputs. Thus a uniformly bounded strength per cell at fixed duration, with a bounded number of terms of bounded norm per cell, gives $M=O(n)$ and excludes convergence to the unrestricted cost even as $n$ grows.

## Fixed local strengths restore linear growth

Suppose each generator term acts on at most three consecutive cells, and for every interval of cells at every time the sum of norms of terms meeting both the interval and its complement is at most $B$. A uniform per-cell bound on the sum of norms touching that cell suffices, with at most a factor four from the cells just inside the boundaries. Set
```math
 C=1+8\sum_{k\ge0}\min\left(1,4(2BT)^k/k!\right).
```
Then $C=O(1+BT)$, and for marginal error at most $\epsilon$ per site,
```math
 TA\ge \frac{n(7/8-\epsilon)_+^2}{4C}.
```
At fixed duration and bounded local strength this forces linear growth, even with no exact support restriction on the evolved projectors.

For the general propagation method see [Bachmann, Michalakis, Nachtergaele and Sims, section 4.2](https://arxiv.org/pdf/1102.0842#page=15) on Lieb–Robinson bounds for time-dependent interactions. Here is a direct finite propagation estimate for the present setting. For an observable supported on an interval $I$, of norm at most one, use the backward evolution $V(s,t)O=U(t,s)^*O U(t,s)$ for $0\le s\le t$. Let $V_I$ omit every term crossing the boundary of $I$. Then $V_I(s,t)O$ stays in $I$. Writing $H_{\partial I}$ for the omitted terms, differentiation in $u$ gives
```math
 V(s,t)O=V_I(s,t)O+
 \int_s^t V(s,u)\,\mathrm{i}[H_{\partial I}(u),V_I(u,t)O],du.
```
Each commutator enlarges the interval by at most two cells on each side and multiplies the norm by at most $2B$. Reapply the identity to the remaining full evolution with this larger interval. After $k$ commutators the integral remainder has norm at most $(2B(t-s))^k/k!$ by simplex volume. For a single-cell starting observable the retained terms are supported within radius $2k$. This estimate uses only the boundary strength and unitarity of every interior evolution.

Apply this expansion to two different correct-answer projectors a distance $d$ apart with $k=\lfloor(d-1)/4\rfloor$. Write $a=(2BT)^k/k!$, with $a=1$ at $k=0$. The two approximants have disjoint supports, hence zero covariance on the initial product state. Their norms are at most $1+a$. By expanding the covariance bilinearly and using $|\operatorname{Cov}(X,Y)|\le\|X\|\|Y\|$ for self-adjoint operators in a state, the original covariance has modulus at most $\min(1,4a)$ (compare each original observable to its approximant in turn to get $2a+a^2$, and use the trivial bound once $a\ge1/4$ holds). The approximants are self-adjoint since commutation is multiplied by $\mathrm i$.

For a conditional product input define $S=\sum_j Q_j$ using its correct labels. Each $k$ accounts for at most eight neighbors per cell, so $\operatorname{Var}_{y(t)} S\le nC$. The series bound follows from $k!\ge(k/\mathrm e)^k$, since for $k\ge4\mathrm e BT$ and $k\ge1$ the factorial term is at most $2^{-k}$. As $|d\langle S\rangle/dt|\le2\sqrt{nC}\|\dot y\|$, integrated mean progress is at most $2\sqrt{nCTA}$ by Cauchy–Schwarz. The initial mean over labels is $n/8$ and the final mean at least $n(1-\epsilon)$, giving the claim.

A bound on information propagation has entered through the interaction graph and the norm constraint. This argument supplies no Lorentzian signature, universal speed or dynamics for the graph. In particular the placement of the cells on a line was a choice. The geometry of a shared-index tensor at three stations and the geometry of detector interactions play different roles.
