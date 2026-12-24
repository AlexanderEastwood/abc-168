# Increasing precision preserves the digits. Does it produce an arrow of time?

**Result.** Take one orbit of points moved together by the three branches. Let the odd modulus grow by divisibility and keep compatible readings. In the topology of exact digits, every continuous deterministic branch factor is again an inverse limit of finite sets. Even a lossy readout cannot give a connected continuum this way. A nonempty open chronological order invariant under simultaneous moves is impossible. A separate quantitative result below rules out vanishing *relative* order error on the finite approximations.

The hypotheses matter. An interval-valued measurement is possible if the next output can depend on discarded digits. A time coordinate can be appended. A real scaling limit can use a different topology. None of these is a deterministic connected factor of one completed orbit.

## 1. Same word on the probes

At each odd modulus take a finite set with the induced pair actions

```math
 A(u,v)=(u,2u+v),\qquad B(u,v)=(v,u+2v),\qquad C(u,v)=(v,2v-u).
```

This includes primitive pairs modulo common sign, [mixed records](frames.md) and any tuple moved by the **same word**, with a fixed starting tuple. At every level restrict to its orbit. A positive word suffices for each inverse since the actions there are permutations. The maps forgetting digits commute with the moves. The inverse limit $X$ consists of consistent sequences of readings. Two points are close when they agree to high precision. This works for one prime, many simultaneously, or an increasing chain exhausting all odd moduli. For the quantitative result, the finite sets must carry actions factoring through reduction of these pair matrices modulo the indicated odd modulus.

Let $G$ be the closure of the simultaneous permutations in the product of the finite permutation groups. It is a compact group. Positive words are dense since they already give the group on every finite prefix of levels. The orbit of the starting tuple under $G$ is compact and hits every finite cylinder, hence equals $X$. In particular the action is transitive. The same proof works on a fixed orbit of the translations that leave one base reading unchanged at all probes, using their own group for the topological assertions.

**Dimension.** On [three independent direction probes](frames.md) over one odd prime, the first new digit has $p^3$ possibilities. At every further lift that fixes all prior digits, the kernel represented by $I+p^j M$ has $\mathrm{tr}(M)=0$ modulo $p$, so the new digit again has $p^3$ possibilities. Their independent evaluation at three distinct base directions makes each step free and transitive. Above a fixed reached base tuple there are exactly $p^{3j}$ configurations at depth $j+1$. The choice of sign in the representative is common once the action fixes three lines and the base readings. Thus the intrinsic digit distance $p^{-j}$ for the first $j$ extra digits in common has covering exponent 3. Topological dimension is still zero, since the finite cylinders are clopen. The covering exponent changes with the calibration of distance. For example, replacing that distance by $p^{-2j}$ halves it.

## 2. Why a continuous readout cannot evade the obstruction

Let $f:X\to Y$ be continuous onto a Hausdorff space. Require just that $f(x)=f(y)$ implies $f(Lx)=f(Ly)$ for each of $L=A,B,C$. We need no inverse rule in the hypothesis.

Equality of outputs is a closed relation. It is invariant under all positive words, hence under their closure $G$. At one point $x_0$ let $H$ be its stabilizer in $G$ and $K$ the elements preserving its output. Then $K$ is a closed subgroup containing $H$. The fibers on $G$ of $g\mapsto f(g x_0)$ are exactly the cosets $gK$. This identifies $Y$ homeomorphically with $G/K$ by compactness and the Hausdorff property.

Let $G_n$ be the normal subgroup acting trivially through level $n$. Then $KG_n$ is open of finite index, and $\bigcap_n KG_n=K$ by closedness. The finite tests $gK\mapsto gKG_n$ therefore separate points. Compatible cosets have a common representative by nested compactness. This proves

```math
 Y\simeq\varprojlim_n G/(KG_n).
```

Every connected subset of $Y$ is a single point. Every real-time trajectory continuous into $Y$ is constant, regardless of the proposed dynamical law. Conversely on a connected space any continuously decoded finite digit must be constant. In particular a connected time axis acting continuously on the exact states cannot change the readings.

**Boundary of the proof.** On the $p$-adic chart of a direction write $t=\sum_{j\ge0}d_jp^j$. The real fraction $\sum_{j\ge0}d_jp^{-j-1}$ maps this chart continuously onto $[0,1]$. But $t=p-1$ and $t=-2$ give the same fraction $(p-1)/p$, whereas their translates by $+1$ give $1/p^2$ and $1$. Here $+1$ is a limit of powers of A. Thus even on this A-invariant chart, the real fraction loses deterministic evolution. The example shows why zero-dimensionality of the domain alone is insufficient.

## 3. Causal relations

The conclusions are about a proposed order respected by the three moves acting simultaneously on the two events. We do not assume the moves themselves are future-directed time steps.

* **Closed.** Every closed transitive relation with forward invariance under the moves is symmetric. For $xRy$ choose $g\in G$ with $gx=y$. The closed relation is $G$-invariant. Transitivity gives $yR g^n x$ for every $n\ge2$. Powers $g^{n_j}$ converge to the identity by taking multiples of their orders on finite levels. Hence $yRx$. A closed partial order can therefore only be equality.
* **Open.** Even a directed relation containing a nonempty open rectangle cannot be acyclic if forward invariant. Suppose $U\times V$ lies in the relation. Choose $x\in U$ and a positive word $w$ taking it to $V$. Now $xRwx$ gives the whole forward chain by invariance. Some power $w^m x$ with $m\ge2$ is back in $U$. Then $w^m xRwx$ closes a cycle. An open strict chronology would be acyclic. For context see the [openness of chronology](https://arxiv.org/pdf/1308.6675#page=19) and [closed causal order under global hyperbolicity](https://arxiv.org/abs/2302.09284).
* **Very thin orders.** On the full single-point tower modulo sign the relation $x\prec (1+p)^n x$ for integer $n>0$ is invariant, transitive and strict. It is a countable union of graphs, has no interior and has zero measure for independent uniform inputs. The choice of a positive scaling semigroup, as opposed to its inverse, was added.

For one point at one prime, [the full classification](arrow.md#2-ordering-the-points) shows that under the completed group, comparisons must be on the same exact line. If the scale has bounded precision even these are impossible.

## 4. Uniform obstruction to even approximately preserving a causal order

This section concerns full ABC orbits at odd moduli. Fix a strict partial order $R$, meaning irreflexive and transitive. It may depend arbitrarily on precision. Sample $x,y$ independently and uniformly from one transitive orbit. At infinite precision take Borel $R$ and use the probability with uniform finite projections. Let

```math
 \alpha=\Pr(xRy),\qquad
 \delta_g=\Pr(xRy\text{ and }\neg(gx\,R\,gy)).
```

**Theorem.** There is an absolute constant $h>0$, independent of the odd primes, precision, orbit and order, such that

```math
 \frac{\delta_A+\delta_B+\delta_C}{3}
 \ge h\,\frac{\alpha}{3}.
```

Whenever the order is nonempty on a finite orbit, at least a fixed fraction $h/3$ of its ordered pairs fail to survive a uniformly selected simultaneous branch. In particular, making the order sparse cannot make this *conditional* error tend to zero. At infinite precision every exactly invariant Borel strict order has product measure zero. This is an existence bound. We give no numerical value for the uniform expansion constant.

### First average over the group

Write $\mu$ for the uniform probability, $d(x)=\mu\{y:xRy\}$ and $b(x)=\mu\{y:yRx\}$. Both functions have mean $\alpha$. Put $D=\mathbb E_g\delta_g$ for uniform $g$ in the finite group or Haar probability in the compact closure. Then

```math
 2D\ge\mathbb E|d(x)-d(y)|\ge \mathbb E|d(x)-\alpha|,
```

and the same holds with $b$. Indeed the measure of the symmetric difference of the two relations is $2\delta_g$ and bounds the integral difference of their row or column measures. For uniform $g$, the points $x,gx$ are independent uniform points by transitivity. Put $D_d=\tfrac12\mathbb E|d(x)-d(y)|$ and similarly $D_b$. Each is at most $D$ by the preceding inequality. Let $V$ be the future of $x$. For every $s\in[0,1]$,

```math
\mu\{y\in V:d(y)\lt s\}\ge\min(d(x),s).
```

Indeed, if the left side is $c\lt s$, every point of the remainder $W$ of $V$ has future mass at least $s-c$ in $W$ by transitivity. The probability that $n$ independent points form an increasing chain in $W$ in sampling order is at least $\mu(W)(s-c)^{n-1}$, yet at most $1/n!$ by exchangeability and strict order. Thus $\mu(W)=0$, in which case $c=d(x)$.

Set $s=d(z)$ for an independent uniform $z$ and average. The left side averages to the middle expectation below by integrating first over $x$. Interchange $y,z$ and use that at most one strict comparison of their future masses holds to obtain

```math
\alpha-D_d=\mathbb E\min(d(x),d(z))
\le\mathbb E[b(y)\mathbf1_{d(y)\lt d(z)}]
\le\tfrac12\mathbb E\max(b(y),b(z))=(\alpha+D_b)/2 .
```

Hence $3D\ge\alpha$. On $N$ uniform points the two middle indicators vanish when $y=z$, saving $\alpha/(2N)$ in the last inequality. Thus $3D\ge(1+1/N)\alpha$, with equality for the usual linear ranking of the points of a cyclic group under uniform shifts. Indeed a shift by $j$ loses $j(N-j)$ pairs, so $D=(N^2-1)/(6N^2)$ and $\alpha=(N-1)/(2N)$. This is sharp for general transitive group averages. Sharpness of the branch comparison remains separate.

### Then compare a random branch to a random group element

Let $q$ be any odd modulus above one. Use the full group of pair matrices modulo $q$ of determinant $\pm1$, even if its action has a kernel. Its two determinant classes each have the same size. The symmetric generators $A,C,A^{-1},C^{-1}$ give an edge expansion constant $c_0>0$ uniform in $q$ within either class (count the total directed exits under these four moves per vertex of the smaller side, reducing $c_0$ for any coincident generators) by [Bourgain and Varjú, Theorem 1](https://arxiv.org/pdf/1006.3365#page=1). Here is why it applies. Over the integers $A^{-1}C$ is a signed swap, so the generated group contains both families of even elementary shears. Their Zariski closure contains every shear, since a polynomial vanishing at every even integer is identically zero. The two shear families generate the special linear group over a field. Modulo odd $q$ powers give all shears and these generate $SL_2(\mathbb Z/q)$ by local row reduction and the Chinese remainder theorem.

For any subset $W$ of this group let $r_1,r_2$ be its densities in the two classes and $r=(r_1+r_2)/2$. Put $m(u)=\min(u,1-u)$. For a uniform group member the probability of being in $W$ and leaving $W$ under a random A or C is at least

```math
 (c_0/4)\,[m(r_1)+m(r_2)]/2,
```

since each move and its inverse have the same number of exits. Under B it is at least $|r_1-r_2|/2$ because B interchanges the classes. By the unit Lipschitz bound on $m$,

```math
 m(r)\le[m(r_1)+m(r_2)]/2+|r_1-r_2|/2.
```

Therefore a uniform A, B or C has exit probability at least $h\,r(1-r)$ for $h=\min(c_0/6,1/3)$.

For fixed $x,y$, apply this to $W=\{g:gx\,R\,gy\}$. Average over $x,y$. The exit probability gives the left side of the theorem by invariance of the sampling measure. The average of $r(1-r)$ equals $D$ by taking two independent uniform group members and using that their relative element is uniform independently of the first. This proof works for any finite relation in the exit comparison step. At infinite precision, approximate the given Borel relation in product measure by finite-cylinder relations. Such approximation holds because the cylinders form a countable generating algebra on the compact inverse limit. Every exit probability changes by at most twice the approximation error. Apply the transitivity estimates to the original order only, since cylinder approximants need not be transitive.

The argument also permits a deterministic factor with its induced sampling law by pulling the order back to the original orbit. It tests the same order on the same events before and after a simultaneous move. An externally indexed history carrying its own increasing clock, independent words on different events, or an extra observer choosing a preferred time direction require a different test.

See also [stable real readouts](stability.md) for a quantitative version of the deterministic factor obstruction.

### Checks

[Run the finite test](check_limit.py) · [Expected output](limit_results.txt). These tests verify examples, short returns and both sides of the averaging argument on small instances. They do not compute the asymptotic expansion constant or establish physical causality.
