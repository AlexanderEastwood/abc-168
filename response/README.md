# Which record best separates the rates of hidden scales?

**A conditional optimization theorem.** Take a single odd prime at a time. Keep the complete triangle reading at that prime. Permit every finer grouping of its prime-power readings for which the three branch updates remain well defined. Apply a stochastic probe that treats the branches as symmetries and preserves the coarse direction. Compare the initial loss of contrast in a single, resolved angular Fourier mode for different hidden scales. At equal attempt rate, maximize the smallest separation over all scale pairs and all nonconstant modes.

The unique maximizing **record** is the triangle modulo 7 and direction modulo 49, up to relabeling. The optimal dimensionless separation is about **0.689510557**. The score implicitly favors fewer scales because more rates must fit into the same interval. It also rewards shallower resolution when the same total attempt rate must serve more shells. [Changing the score](#what-if-we-compensate-for-crowding) lets a particular eleven-based record beat the optimum at seven.

## What an observer measures

For the [arithmetic classification](../arithmetic/README.md), every record at one odd prime has the form

```math
X_{p,s,r}=\big(F(x)\bmod p^s,\ [x]\bmod p^r\big),\qquad 1\le s\le r.
```

In a chart centered on the incoming direction, set the input column to $`a e_1`$, with $a$ a unit. Its hidden scale is $`u=a^2\bmod p^s`$. Possible output directions with the same coarse direction take the form $[1:pz]$. Thus the angular displacement $z$ lies on a cyclic array of length $n=p^{r-1}$. The term angular refers to this finite coordinate. It has no assigned length in physical space.

The apparatus has a transition matrix $P$ satisfying $P(gx,gy)=P(x,y)$ for each branch $g$. It can change the output scale. It only has to preserve the direction modulo $p$. For input scale $u$, let $`Z_u`$ be the output displacement, ignoring any output scale. Then for frequency $q$,

```math
C_u(q)=\mathbb E \cos(2\pi q Z_u/n),\qquad R_u(q)=1-C_u(q).
```

In continuous time let attempts occur at a common Poisson rate $`\nu`$ with generator $`\nu(P-I)`$. Over a short time $t$ there is probability $`\nu t+O(t^2)`$ of one attempt. Consequently the initial negative slope of the expected cosine, divided by $`\nu`$, is $`R_u(q)`$. No assumption of exponential decay is needed. For a translation-invariant, scale-preserving walk on this array the decay is exponential and the normalized rate is exactly $`R_u(q)`$.

The score of a probe is

```math
D(P)=\min_{q\ne0}\ \min_{u\ne v}|R_u(q)-R_v(q)|.
```

Set the score to zero if there are fewer than two scales or no nonconstant mode. For a known mode and uniformly bounded absolute rate error, a separation greater than twice the error guarantees pairwise identification by nearest rate. This noise model is a choice. The score is unrelated to the usual gap between the top two eigenvalues governing convergence to equilibrium.

## What symmetry requires

The branch group contains $`\mathrm{diag}(a,a^{-1})`$, which takes the reference column to $`a e_1`$ while taking $z$ to $a^{-2}z$. It also contains $`\mathrm{diag}(1,-1)`$, which negates $z$. Therefore

```math
Z_u\ \overset{\mathrm{law}}{=}\ a^{-2} Z_1,\qquad Z_1\ \overset{\mathrm{law}}{=}\ -Z_1 .
```

The first identity holds for every lift of the specified scale. It follows by summing transition probabilities over the outgoing scale. Changing the input direction merely transports the whole experiment by a group element. Two choices of adapted determinant-one frame differ by a triangular map. On a shell of fixed valuation it scales the leading nonzero digit by a square and permutes the higher digits. The uniformity proved below, together with a minimum over all modes and scales, removes that convention.

- If $s>1$, the two different scales given by $a=1$ and $a=1+p$ agree on the order-$`p`$ mode. The worst separation vanishes.
- At $p=3,s=1$ there is one scale. For $`p\equiv1\bmod4`$, both $u$ and $-u$ are squares and a cosine cannot distinguish them.
- For $s=1$ and $`p\ge11`$, there are $h=(p-1)/2$ rates at a fixed mode, each in $[0,2]$. At least two differ by at most $`2/(h-1)=4/(p-3)\le1/2`$.

These arguments leave seven as the only prime capable of exceeding one half. Nothing has yet shown that any record can do so.

## An attainable gap at seven

At $s=1,r=2$, take a representative $x$ modulo $p^2$ and a complement $y$ with $`\det(x,y)=1`$. Choose one of the two signs with equal probability and move to

```math
x'=x\pm p c y \pmod{p^2}.
```

The [one-step probe proof](../probes/README.md) checks independence of the complement, symmetry, and branch covariance. For $p=7,c=1$ the three angular classes are $`\pm1,\pm2,\pm3`$ in some order. At each nonzero frequency their cosine responses are a permutation of

```math
a=\cos(2\pi/7),\quad b=\cos(4\pi/7),\quad c_0=\cos(6\pi/7).
```

Write $X=a-b$ and $`Y=b-c_0`$. We have $X>Y>1/2$, numerically $0.846011$ and $0.678448$. For an exact check, $`a,b,c_0`$ are the three roots of $8z^3+4z^2-4z-1$ in $(0.62,0.63),(-0.23,-0.22),(-0.91,-0.90)$ by sign changes at the rational endpoints. Even this single jump class beats every other prime. It is also a stochastic interaction that preserves the entire coarse triple.

### Exact best mixture

Every symmetric displacement law is a mixture of staying put and the three opposite pairs. Holding multiplies all differences by the non-holding probability, so can be discarded. At frequency one the possible response triples lie in the convex hull of the three cyclic permutations of $`(a,b,c_0)`$. Every point of this triangle is attainable by mixing the three jumps. Changing the frequency only permutes the entries because every nonzero residue is a square or its negative.

Rotate the entries so the first is largest. If the third is in the middle, the closest gap is at most half the first-minus-second difference, bounded by $X/2$. Otherwise consider the two adjacent differences. Their vertices are

```math
(X,Y),\quad(-X-Y,X),\quad(Y,-X-Y).
```

Set $`\alpha=(X-Y)/(3X)`$. The smaller difference is at most their weighted average with weights $`(\alpha,1-\alpha)`$. This average has equal values at the first two vertices, strictly larger than at the third. Mixing the first two vertices with probabilities $`1-\alpha,\alpha`$ makes both differences equal. Hence

```math
D_*=\frac{X^2+XY+Y^2}{3X}=\frac7{12X}=0.68951055659\ldots .
```

The polynomial above gives the second equality. In scale order $1,4,2$, take step classes 1 and 3, with probabilities approximately 0.933979 and 0.066021. Up to order the three predicted normalized decay rates are $`7/6-D_*,7/6,7/6+D_*`$. These predictions concern this probe specifically.

## Why a deeper record cannot tie

It remains to test $p=7,s=1,r>2$. Separate the nonzero displacements into shells $`Z_1=p^i w`$ where $w$ is a unit, with masses $`m_i`$ for $`i=0,\ldots,r-2`$. At fixed leading digit of $w$, the higher digits are uniform. Indeed every diagonal factor $`a\equiv1\bmod p`$ fixes the input record, and multiplication by $a^{-2}$ acts transitively on all such lifts. Squaring is bijective on this finite group of odd order.

Choose a Fourier mode of order $p^j$, $`1\le j\le r-1`$. Shells with $`i\ge j`$ contribute the constant one to the conditional cosine. Those with $`i\lt j-1`$ give zero by averaging a full set of phases over the higher digits. Only $i=j-1$ can separate scales. The conditional response on this shell is exactly the seven-point problem above. Consequently

```math
D(P)\le D_*\min_i m_i\le\frac{D_*}{r-1}.
```

This proves strict loss at every deeper resolution. Equal mass on the shells realizes the bound at the level of displacement laws. It can also be implemented by choosing the shell, drawing the optimal leading digit with a fair sign, and drawing every remaining digit uniformly in the jump coefficient. In detail, replace $pc$ by $p^{i+1}w$. A change of complement $`y\mapsto y+b x`$ acts on $w$ by $w/(1+b p^{i+1}w)$, a bijection preserving its leading digit. Rescaling the representative by $`a\equiv\pm1\bmod p`$ multiplies $w$ by $a^{-2}$, another such bijection. This gives a covariant kernel.

For a record that is a product of several prime components, a Fourier mode confined to one component is insensitive to a change of scale on another, by independent determinant-one diagonal changes. Our theorem compares **single odd primes**. Appending a spectator with no extra scale or resolved frequency can produce redundant ties outside this class.

## What if we compensate for crowding?

For one resolved mode there are $h-1$ adjacent gaps between $h$ sorted rates. The available interval has length two. As a sensitivity test consider $(h-1)D$ on the same one-step records. This scores the fraction of the packing bound used, up to a common factor. It is a different objective. It also has a different winner in a head-to-head comparison.

| Prime | Scales | Raw worst gap | Gap times number of intervals |
|---|---:|---:|---:|
| 7 | 3 | optimum $`0.68951055659\ldots`$ | below $1.40$ |
| 11 | 5 | above $0.39$ for one explicit probe | above $1.56$ |

**Exact witness.** At eleven mix step classes 1 and 3 with weights $11/12$ and $1/12$, each with a fair sign. Put $`c_j=\cos(2\pi j/11)`$. Every nonzero mode permutes the five cosines because the five nonzero squares give exactly one representative of each opposite pair. Thus the five responses, before subtraction from one, are $`(11c_j+c_{3j})/12`$ for $`1\le j\le5`$. From the geometric sum of eleventh roots of unity, pairing conjugates and using the cosine recurrence, the $`c_j`$ are the five roots of

```math
 32z^5+16z^4-32z^3-12z^2+6z+1=0.
```

In decreasing order they lie in $(k/1000,(k+1)/1000)$ for $k=841,415,-143,-655,-960$ by opposite signs at the endpoints. Substitution gives every adjacent gap above $0.39$. The cubic bounds at seven give $`2D_*<1.40`$ directly. The [integer and rational checks](check_response.py) repeat the comparison at all ten nonzero frequencies. We need no estimate of the optimum at eleven.

For depth the parallel issue is division of a fixed attempt budget across $r-1$ shells. The proof above gives a tie at seven for all $`r\ge2`$ if the raw gap is multiplied by $r-1$. Neither adjustment follows from the matrices. The measurement noise, allowed modes and cost of more attempts must come from the proposed instrument before interpreting a score as evidence.

## What this does and does not predict

1. An independently chosen branch word has an outgoing direction independent of input scale. Realizing the response needs an extra interaction, even though its covariance follows the matrices.
2. Averaging over all nonzero frequencies before measuring gives identical responses, because changing scale permutes the frequencies. The observer must resolve a mode. Distinguishing scales from a complete displacement histogram is a different experiment.
3. A fixed total attempt rate is essential. Allowing arbitrary scale-dependent clocks, arbitrary noise models or optimization of a single chosen wavelength changes the problem. These data do not show that any elementary particle realizes this dynamics.
4. The 168 candidate was known in advance. A prospective check in a physical implementation would first have to establish the allowed records, the angular readout, and the rate calibration independently of this fit.

**Context.** [The characteristic function method in surface diffusion](https://pubs.rsc.org/en/content/articlehtml/2026/cp/d5cp04053a) describes a physical use of Fourier displacement correlations. [Robust T-optimal discriminating designs](https://arxiv.org/abs/1309.4652) discusses maximin methods in experimental design. [Boyd, Diaconis and Xiao](https://web.stanford.edu/~boyd/papers/fmmc.html) study a different spectral objective. These are precedents for the tools. The particular detector and optimization problem here are proposed models.

**Check.** Run `python3 check_response.py` in this directory. [Expected output](results.txt) includes an independent optimization over all response orderings, exact branch covariance of the three symmetric probes, and higher-depth checks.
