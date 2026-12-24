# Why a twelve-state packet sometimes needs an eighth-degree equation

Suppose an apparatus receives $m$ copies of one unknown ray from the [icosahedral ABC design](spinrays.md) and must return $k$ copies of its orientation-reversed successor. A failure flag is allowed. Every successful output must be exact.

**All optimal probabilities reduce to a plane problem.** The plane records the two possible nonzero overlap magnitudes between different labels. Two convex sets in that plane decide the best worst-label probability $`p_{m,k}`$ for every pair of positive integers. The number of disks depends only on $m$ and $m+k$ modulo ten.

| How many of $m$ and $m+k$ equal 5 modulo 10? | Shapes before axis scaling | Degree of $`p_{m,k}`$ over the rationals | Example |
|---|---|---|---|
| Neither | Two polygons | 1 | $`p_{11,11}=7/12`$ |
| One | Polygon and disk | At most 2 | $`p_{15,15}\approx0.880191`$ has degree 2 |
| Both | Two disks | At most 8 | $`p_{15,20}\approx0.835289`$ has degree 8 |

The [calculator](check_packetplane.py) uses exact arithmetic. Run `python3 metric/check_packetplane.py 15 20 40` for an interval of width $`2^{-40}`$. The last argument defaults to 28. The polygon case returns the exact fraction. With no arguments the script prints the [certificate checks](packetplane_results.txt).

## 1. Two coefficients suffice

Use the [packet experiment and notation](packetrates.md#2-gram-matrices-and-independent-slots). Write $G$ for the normalized one-copy Gram matrix, $`G_j`$ for its entrywise $j$-th power, and

```math
 r^2=\frac{5+\sqrt5}{10},\qquad q^2=\frac{5-\sqrt5}{10},\qquad r,q>0 .
```

For each $`j\ge1`$, put the $j$-th powers of the overlap phases on entries with absolute overlap $r$ to obtain $`A_j`$, with zeros elsewhere. Use overlap $q$ for $`B_j`$. Then

```math
 G_j=I+r^j A_j+q^j B_j.
```

Each type includes 60 directed pairs. Antipodal entries vanish. Define

```math
\begin{aligned}
 X_j&=\left\{\frac15\left(\mathrm{tr}(A_j\rho),\mathrm{tr}(B_j\rho)\right)
    : \rho\succeq0,\ \mathrm{tr}\,\rho=1\right\},\\
 Y_j&=\{(x,y): I+xA_j+yB_j\succeq0\},\\
 a&=(r^m,q^m),\qquad X=\mathrm{diag}(r^k,q^k)X_{m+k},\qquad Y=Y_m .
\end{aligned}
```

**Criterion.** For $`0\le p\le1`$, success probability $p$ on every label is possible exactly when

```math
 \boxed{ a\in pX+(1-p)Y . }
```

The right side contains all weighted sums of a point from each set.

**Proof.** The [Gram criterion of Chefles, Jozsa and Winter, Theorem 3](https://arxiv.org/pdf/quant-ph/0307227#page=6) gives a positive semidefinite success matrix $E$ of diagonal $p$ and a positive semidefinite failure matrix $`F=G_m-\overline{G_k}\circ E`$, where $`\circ`$ is entrywise multiplication. Each rotation of the design with $`U\psi_i=\lambda_i\psi_{\pi(i)}`$ replaces $`E_{il}`$ by $`\bar\lambda_i^{m+k}\lambda_l^{m+k} E_{\pi(i),\pi(l)}`$. Average over these rotations. For either pair type, the rotations act transitively on the directed pairs since the stabilizer of a pole cycles each ring. Thus each coefficient relative to the phase matrix is constant, and real by Hermitian symmetry.

For $p>0$, the two coefficients of $E/p$ belong to $`X_{m+k}`$ by taking $`\rho=E/(12p)`$. Conversely, start with any $`12p\rho`$ and average as above. The average has diagonal $p$ and the desired coefficients, since both trace products are preserved and $`60/12=5`$. This includes whatever antipodal entries positivity requires. They disappear upon multiplication by $`\overline{G_k}`$. Multiplication by $`\overline{G_k}`$ subtracts $k$ from the phase exponent and scales the coefficients by $`r^k,q^k`$. The two resulting coefficients of the successful contribution are therefore exactly the points of $pX$. The failure has zero antipodal entries and diagonal $1-p$, so positivity requires and suffices that its coefficients lie in $(1-p)Y$. At zero diagonal the corresponding positive matrix vanishes. This proves both directions.

Also $`a\in Y`$ by positivity of $`G_m`$, and $`X\subseteq Y`$ by positivity of the entrywise product of Gram matrices. Hence feasibility decreases monotonically with $p$.

## 2. Spectra without a numerical diagonalization

Drop the subscript $j$ and put $`c=2\cos(j\pi/10)`$, $`d=2\cos(3j\pi/10)`$. The identities are

```math
 A^2=5I+c(A+B),\qquad B^2=5I+d(A+(-1)^j B).
```

Here is a finite verification. Use the pole and ring spinors in [the edge calculation](packetrates.md#7-a-second-rate-for-twelve-directions), with rings $`U_i,L_i`$ indexed modulo five. The overlap phases in units of $`\pi/10`$ follow by taking inner products. Reverse each listed pair by negating its phase.

| Pair | $A$ edges | $B$ edges |
|---|---|---|
| North | to $`U_i`$ with 0 | to $`L_i`$ with $10-4i$ |
| South | to $`L_i`$ with 0 | to $`U_i`$ with $4i$ |
| From $`U_i`$ on its ring | to $`U_{i+1}`$ with 1 | to $`U_{i+2}`$ with 1 |
| From $`L_i`$ on its ring | to $`L_{i+1}`$ with $-1$ | to $`L_{i+2}`$ with $-1$ |
| From $`U_i`$ across rings, $`e=\pm1`$ | to $`L_{i+2e}`$ with $e-4i$ | to $`L_{i+e}`$ with $3e-4i$ |

For every pair of endpoints the checker compares the multiset of two-step phase sums modulo 20 with the two terms from the cosine on the right, or five zeros on the diagonal. For $`j=5,15`$ modulo 20 it also verifies $AB+BA=0$ by summing the mixed paths in the ring of twentieth roots of unity.

**Disk.** In those two cases $`A^2=B^2=5I`$. Every real combination $xA+yB$ has square $`5(x^2+y^2)I`$ and vanishing trace. Thus $`Y_j`$ is the disk of radius $`1/\sqrt5`$ centered at zero. The maximum of the linear functional $(x,y)$ on $`X_j`$ is the largest eigenvalue of $xA+yB$ divided by five. This gives exactly the same disk.

**Polygon.** Otherwise $`c\ne0`$ and $B$ is a polynomial in $A$. For joint eigenvalues $`(a_i,b_i)`$, take

```math
 X_j=\mathrm{conv}\{(a_i,b_i)/5\},\qquad
 Y_j=\bigcap_i\{(x,y):1+a_ix+b_iy\ge0\}.
```

Both sets have interior and are bounded. Indeed the two matrices are linearly independent and traceless, so each nonzero real combination has both signs. For the following table divide the eigenvalue pairs by $`r^{j\bmod2}`$ and write $`s=\sqrt5`$, $`u_\pm=(3\pm s)/2`$, $`v_\pm=(5\pm s)/2`$, $`h=5(s-1)/2`$, $`g=(3s-5)/2`$. The last coordinate in each triple is the multiplicity.

| $j$ | Scaled pairs and multiplicities |
|---|---|
| 0 | $`(-s,s,3),(s,-s,3),(-1,-1,5),(5,5,1)`$ |
| 1 | $`(-s,v_-,6),(g,-v_+,4),(5,h,2)`$ |
| 2 | $`(-s,s,4),(-u_-,-u_+,5),(v_+,v_-,3)`$ |
| 3 | $`(-h,5,2),(-v_-,-s,6),(v_+,g,4)`$ |
| 4 | $`(-s,s,4),(-v_-,-v_+,3),(u_+,u_-,5)`$ |

Reduce $j$ modulo 20, reflect $j$ to $20-j$ when above ten, then replace $j$ above five by $10-j$ and negate both eigenvalues. To verify the table for all residues, substitute the unscaled pairs into the two quadratic identities. Eliminating $B$ yields a quartic in $A$, so there are at most four possible first coordinates and each fixes the second. The normalized moments of $A$ in orders zero through three are $1,0,5,5c$ by the first identity and disjoint supports. The listed masses divided by twelve have these moments. The Vandermonde matrix on the possible first coordinates has full column rank, proving the table.

## 3. Why the polynomial coefficients are rational

The field $`\mathbb Q(r)`$ has degree four. The norm of $`r^2`$ in $`\mathbb Q(\sqrt5)`$ is $1/5$, a nonsquare, and $`q=r(\sqrt5-1)/2`$. Thus $`r\mapsto q`$ defines an automorphism $`\sigma`$ sending $q$ to $-r$, of order four.

For each unscaled eigenvalue pair the table gives

```math
 \sigma(a_i,b_i)=(b_i,(-1)^j a_i).
```

This signed swap is orthogonal. It carries each intersection of two nonparallel boundary lines of $`Y_j`$ to the signed swap of that point upon applying $`\sigma`$ to its coordinates. Consequently $a$ and each polygon vertex of $X$ or $Y$ transform by the same signed swap with exponent $m$. Dot products and ratios of determinants are fixed by $`\sigma`$, hence rational. The calculator divides $a$ and both sets by $`r^{m\bmod2}`$ to keep the polygon coordinates in $`\mathbb Q(\sqrt5)`$.

**Two polygons.** For a set $K$ let $`h_K(n)=\max_{v\in K} n\cdot v`$. Test both orientations of a normal to each edge of both polygons. This includes every edge normal of their weighted sum because a maximizing face of the sum is the sum of the maximizing faces. Thus the answer is the smallest of 1 and

```math
 \frac{h_Y(n)-n\cdot a}{h_Y(n)-h_X(n)}
 \quad\text{for normals with }n\cdot a>h_X(n).
```

Each ratio uses determinants with the same common edge vector, so is rational. The calculator also checks normals from nonadjacent vertex pairs. These additional inequalities are necessary for any feasible point and leave the answer unchanged.

**One disk.** If $X$ is an ellipse, first divide both coordinates by their respective factors $`r^k,q^k`$ throughout the test. This restores a disk and changes the common signed swap exponent to $m-k$. If $Y$ is a disk, keep the original axes. In either case write $b$ for the point being tested and $P$ for the polygon in these axes. With polygon weight $l$ equal to $p$ or $1-p$, the test becomes

```math
 \mathrm{dist}(b,lP)^2\le(1-l)^2/5.
```

Outside the polygon the nearest point lies on an edge. At a vertex $x$ the squared distance is $`\|b-lx\|^2`$. On an edge from $x$ in direction $d$, when the perpendicular lands on the scaled segment, subtract $`((b-lx)\cdot d)^2/\|d\|^2`$ from this expression. All coefficients are rational. The projection and polygon inclusion tests are linear in $l$. Thus feasibility uses finitely many linear and quadratic inequalities. Its endpoint has degree at most two.

For $m=k=15$ the same vertex $`x=(r^{15},-q^{15})/\sqrt5`$ of $X$ works at all $p$. The table gives $`h_X(n)=n\cdot x`$ for both $n=a$ and $n=a-x$, so the same holds for $a-px$ and the nearest point of $pX$ is $px$. The boundary equation is

```math
 77515p^2-153522p+75075=0 .
```

Its smaller root lies in $(0,1)$ and its discriminant $291249984$ is nonsquare.

## 4. Two disks and the sharp degree bound

Multiply both coordinates by $`\sqrt5`$ so that $Y$ becomes the unit disk. Put

```math
 (U,V)=(5r^{2m},5q^{2m}),\qquad (c,d)=(r^{2k},q^{2k}).
```

The point is now $`b=(\sqrt U,\sqrt V)`$ and the successful ellipse has squared semiaxes $c,d$. For $`0\lt p\lt1`$, the squared distance from $b$ to the ellipse including its interior, scaled by $p$, is

```math
 \max_{t\ge0}\left(\frac{Ut}{c+t}+\frac{Vt}{d+t}-p^2t\right).
```

Indeed minimize $`\|b-z\|^2+t(z_1^2/c+z_2^2/d-p^2)`$ over $z$. Completing the squares gives the expression being maximized, a lower bound on the distance squared. If the point is inside, take $t=0$. Otherwise the minimizer $`(cb_1/(c+t),db_2/(d+t))`$ reaches the boundary for a positive $t$ by continuity, making the bound exact.

Subtract $(1-p)^2$ and multiply by $(c+t)(d+t)$. Feasibility is equivalent to a cubic being nonpositive on the positive half-line,

```math
\begin{aligned}
 At^3+Bt^2+Ct+D&\le0,\\
 A&=-p^2,\\
 B&=U+V-p^2(c+d)-(1-p)^2,\\
 C&=Ud+Vc-p^2cd-(1-p)^2(c+d),\\
 D&=-(1-p)^2cd .
\end{aligned}
```

Since $A,D$ are negative, violation means two distinct positive roots and one negative root. Equivalently the discriminant is positive and at least one of $B,C$ is positive. Indeed three distinct negative roots would make all coefficients negative. The endpoint tests are automatic at zero and $`U/c+V/d\le1`$ at one.

An optimum strictly between zero and one has a double positive root in $t$, by continuity of distance and attainment of the maximum. Hence it solves

```math
 \Delta(p)=B^2C^2-4AC^3-4B^3D-27A^2D^2+18ABCD=0 .
```

The coefficients are rational by simultaneous conjugation of $U,V$ and $c,d$. The degree is eight since the leading coefficient is the discriminant of $`-(t+1)(t+c)(t+d)`$, with three distinct roots.

**Sharpness.** At $(15,20)$ success is positive by [independence of the packets](packetrates.md#5-why-the-thresholds-repeat) and certainty fails since $`m\lt k`$. Modulo 37, up to a nonzero constant, the coefficients of $`\Delta`$ in ascending order are

```math
 (22,3,10,30,31,2,26,1,33).
```

The checker verifies these by evaluating at nine distinct residues. Writing $f$ for that polynomial, it verifies $`x^{37^8}=x\bmod f`$ and $`\gcd(f,x^{37^4}-x)=1`$. The first identity restricts irreducible factor degrees to divisors of eight by the Frobenius orbit of each root. The second excludes degrees one, two and four. Thus $f$ is irreducible, proving degree eight over the rationals.

## 5. Which records can be pooled?

For two independent uniform labels the joint success probability at $11$ inputs and $11$ outputs each is $`(7/12)^2`$ even with a joint apparatus. If both labels are the same, the probability is $`p_{22,22}=7315/7552`$ by [the product and pooling rules](packetrates.md#2-gram-matrices-and-independent-slots). These rules use the actual relation between preparations. Sharing a control command alone does not identify the states. The calculation assumes exact conversion on a supplied finite design. It supplies no reason that a physical measurement must use those preparations or this criterion.


## 6. A common label with different orientations

Allow $A$ plain and $B$ conjugated input copies of one label, and $C$ plain and $D$ conjugated outputs. Here the capitals count copies. The source supplies both kinds when requested. Treat any known single-qubit rotations by undoing them first. The device has no description of the common label. Set

```math
 m=A+B,\qquad k=C+D,\qquad j=A-B,\qquad l=C-D
```

with $m,k>0$. In Section 1 replace $`Y_m`$ by $`Y_j`$ and $`X_{m+k}`$ by $`X_{j-l}`$, reducing phase indices modulo twenty. Keep the original magnitudes. The command-line calculator above takes the original plain-to-conjugated task. Indeed the two packet Gram matrices now have phase exponents $j,l$, so rotation averaging uses $j-l$ on the success environment. The coefficient and degree arguments still work since $`j\equiv m`$ and $`j-l\equiv m+k`$ modulo two.

**Certainty.** Write $`u\in\{1,\ldots,10\}`$ for the representative of $D-B$ modulo ten. Exact conversion with probability one is possible precisely when

```math
 m-k \ \ge\
 \begin{cases}
 8&u=1,\\
 10-u&2\le u\le10.
 \end{cases}
```

Indeed necessity of $`m\ge k`$ follows by comparing the magnitudes of a nearest pair. Given this, the criterion at $p=1$ is $`(r^{m-k},q^{m-k})\in X_{j-l}`$. Since $`j-l\equiv m-k+2u`$ modulo twenty this is exactly the ordinary test from $m-k+u$ plain inputs to $u$ conjugated outputs. Apply [the certainty threshold](packetrates.md#1-experiment-and-results).

**An intermediate chance.** Three plain and two conjugated inputs can be reversed to two plain and three conjugated outputs with probability exactly $1/2$. Five identical inputs cannot be reversed at all. For the mixed case take $`n=r(s,-v_-)`$ with the notation of Section 2. The tables give

```math
 n\cdot a=4/5,\qquad h_X(n)=3/5,\qquad h_Y(n)=1 .
```

This bounds $p$ by $1/2$. Take $`x=(r^5 v_+,q^5 v_-)/5\in X`$. At $y=2a-x$ the three defining left sides $`1+a_i y_1+b_i y_2`$ of $`Y_1`$ evaluate to $0,6/5,18/5$ in table order. Thus $a$ is a midpoint and the bound is attained.

**Identifying the label.** The twelve mixed packets span a space of dimension

```math
 \min\{12,(A+1)(B+1)\}.
```

The two symmetric tensor powers give this upper bound. For the three pairs $(11,0),(5,1),(3,2)$, the smallest Gram eigenvalues from the table are respectively $7/25,1/5,1/5$. All three families are therefore independent and fill their ambient symmetric spaces. Adding copies preserves independence, as can be seen by contracting every extra slot with a bra nonzero on all twelve rays. Removing copies preserves spanning of the smaller symmetric space. Indeed contraction of any one slot with a fixed nonzero bra maps a symmetric power onto the preceding one, as seen on the basis of symmetrized monomials. These three cases and their conjugates cover all pairs. For $`A\ge B`$ the first count $A$ attaining dimension twelve is $11$ at $B=0$, $5$ at $B=1$, and $3$ at $B=2$, and all $`A\ge B\ge3`$ have full rank.

Exact identification allowing a failure flag has optimal worst-label probability equal to the smallest Gram eigenvalue. In the Gram criterion the successful output labels are orthogonal, so equal success $p$ requires and suffices that the input Gram matrix dominate $pI$. This shows why changing the orientations of five supplied states can change even the possibility of learning their common label. It does not provide a way of conjugating arbitrary unknown states.
