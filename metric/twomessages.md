# What can one bit repair?

A sender knows a particle's momentum. A receiver has the spin and knows the relative boost. How well can **one randomized bit** help the receiver undo the rotation? For small boosts the bit saves a cubic term in the error. A private quantum reference detects a remaining discrepancy at fourth order.

## 1. The score and the result

Use the [unknown momentum test](unknownboost.md). Put $`\beta=|b|T`$ for the product of the boost and maximum launch half-rapidity tangents, and write

```math
 S=\beta^2,\qquad R=\sqrt{S(1-S)}.
```

The targets are the inverse rotations, with $`0\le s\le S`$ and $n$ any unit direction in the transverse plane. The sender knows the setting and boost, and can choose a different probability of sending 1 at each setting. The receiver has **two fixed quantum channels** on the qubit. There is no shared random seed or other side information. We take the trace distance **after forgetting the bit** and maximize over launch settings and input states including an arbitrary untouched reference. Denote the minimum over protocols by $`e_2`$. We can take a minimum because the two channels range over a compact set, and at each setting one minimizes continuously over a closed interval of mixing probabilities.

For all sufficiently small positive $`\beta`$, the following two-variable formula is exact. On $`a,d\ge0`$ with $`a+d\le1`$ set $L=1-a-d$, $`b_*=\sqrt{aL}`$ and $`[z]_+=\max(z,0)`$. Define

```math
 \begin{aligned}
 X(a,d)&=\frac d2+\sqrt{(S-a-d/2)^2+[R-b_*]_+^2},\\
 Y(a,d)&=\frac a2+\sqrt{(S-d-a/2)^2+R^2}.
 \end{aligned}
```

Then

```math
 \boxed{e_2=\min_{a,d}\max\{X(a,d),Y(a,d)\}
 =R+\frac{\beta^4}{8}+\frac{\beta^5}{32}
    +\frac{3\beta^6}{32}+O(\beta^7).}
```

The minimizing pair is unique. Up to the choice of transverse axes and swapping bit values, so are the two recovery channels. The formulas are local near zero. We do not locate the largest range over which they hold.

If the reference is classical or absent the exact minimum is just $R$ for $`S\le1/2`$. For the lower bound, in the inverse task choose an input with Bloch vector normal to the transverse plane. At $s=S$ the target output vectors project to a circle of radius $2R$ in that plane. Two fixed outputs and their mixtures project to a segment. Testing perpendicular to the segment gives maximum distance at least $2R$, hence trace distance at least $R$. The [single-channel spin bound](unknownboost.md#3-what-is-the-reference-checking) attains it.

## 2. From arbitrary channels to two scalar constraints

Use the [Bell basis and distance argument](unknownboost.md#2-the-exact-universal-error). In coordinates $0,1,2,3$ the target Bell vector is $`q=(\sqrt{1-s},\sqrt{s}\,n,0)`$ with $n$ written as a pair. For error at most $e$ the actual normalized Bell output $M$ must satisfy $`M+eI-qq^{\mathsf T}\succeq0`$. For real symmetric Bell matrices this condition also suffices against arbitrary reference inputs. Every real positive matrix of trace one in this basis gives a channel by mixing the unitaries associated with its real unit eigenvectors. The Bell-state distance formula for such mixtures also appears in [Akibue, Kato and Tani, Lemma 5.2](https://arxiv.org/pdf/2301.06307#page=11).

For a necessary test on a general complex $M$, take the real part of its first three coordinates' principal block and move the omitted diagonal entry to coordinate zero. This adds a nonnegative term to the restricted test. The resulting matrices lie on a segment and have form

```math
 N=\begin{pmatrix}
 1-a-d & x & y\\
 x & a & z\\
 y & z & d
 \end{pmatrix}
 =\begin{pmatrix}1-\mathrm{tr}(D)&v^{\mathsf T}\\v&D\end{pmatrix}
 \succeq0 .
```

Choose the transverse axes so that $y$ is constant on the segment. Even if the matrices coincide we may keep their mixing parameter as a segment coordinate.

By the [previous one-bit bounds](unknownboost.md#4-a-three-message-threshold) an optimal protocol has $`e=R+\delta`$ with $`0\le\delta\le2S^2`$ for small $S$. Use only boundary launches $s=S$ for the lower bound. For a successful mixture at direction $n$, test $`H=N+eI-qq^{\mathsf T}`$ in three coordinates on $`w=(1,n)/\sqrt2`$. With $`\tau=\mathrm{tr}(D)-n^{\mathsf T}Dn`$ we have

```math
 0\le w^{\mathsf T} H w=\delta+v\cdot n-\tau/2.
```

Whenever $`v\cdot n\le O(S^2)`$, this gives $`\tau=O(S^2)`$ and $`|v\cdot n|=O(S^2)`$. Since $H$ is positive of trace $3e$,

```math
 \|Hw\|^2\le3e\,w^{\mathsf T} H w=O(S^{5/2}).
```

The component along $n$ now gives $`n^{\mathsf T}Dn=S+O(S^{5/4})`$. Positivity of $D$ bounds its off-diagonal entry in the basis of $n$ and a perpendicular by $`O(S^{3/2})`$. The perpendicular component of $Hw$ therefore gives $`|v|=O(S^{5/4})`$.

**Why the two pairs must overlap.** Choose successful mixtures for $`\pm u_2`$ along the second transverse axis, with $`u_j`$ denoting a coordinate vector. The test above implies $`|y|\le\delta`$. At their midpoint $C$,

```math
 a_C=O(S^2),\qquad d_C=S+O(S^{5/4}),\qquad x_C=O(S^{5/4}).
```

Choose successful mixtures $`P_+,P_-`$ for $`\pm u_1`$. They satisfy respectively

```math
 d/2-x\le\delta,\qquad d/2+x\le\delta.
```

Both inequalities fail strictly at $C$ for small $S$. Suppose the two mixtures lie on the same side of $C$ in the segment parameter. The farther one $P$ then satisfies **both** inequalities, by affinity along the line from $C$ through the nearer one. Thus $`|x_P|\le\delta`$, $`d_P=O(S^2)`$ and by the component argument $`a_P=S+O(S^{5/4})`$.

Write every mixture as $`P+t(C-P)`$. Nonnegativity of $d,a$ respectively confines $t$ to

```math
 -O(S)\le t\le1+O(S).
```

Choose a diagonal direction with $`|n_1|=|n_2|=1/\sqrt2`$ and $`n_1x_C\le0`$. Every mixture has $`v\cdot n\le O(S^2)`$, including the short extrapolation past $P$. But $`a+d=S+O(S^{5/4})`$ and $`z=O(S^{3/2})`$ throughout, since these bounds hold at both $P,C$ by positivity. Thus $`\tau=S/2+o(S)`$, contradicting the required test. Consequently $C$ is strictly between $`P_+`$ and $`P_-`$.

**Average the tests.** Use $a,d,L$ of $C$. Average the two second-axis tests after restricting to coordinates $0,2$ and reflecting the second coordinate for the negative launch. The off-diagonal entry of the averaged actual block vanishes because $y$ is constant. Its diagonal is $L,d$. The largest eigenvalue of target minus actual on this block is exactly $Y$.

For the first-axis pair use the convex weights expressing $C$ between $`P_+`$ and $`P_-`$. Reflect as before in coordinates $0,1$. The averaged actual block has diagonal $L,a$ and off-diagonal entry $b'$ with $`|b'|\le\sqrt{La}`$ by positivity. The largest eigenvalue of the difference is at least $X$, by minimizing $`|R-b'|`$ on this interval. This proves the proposed lower bound without assuming a real or symmetric protocol.

## 3. Solving the convex minimum near zero

Both functions are convex on the triangle. Indeed the geometric mean is concave by Cauchy-Schwarz. Thus $`[R-b_*]_+`$ is convex and nonnegative, and the Euclidean norm is nondecreasing in this nonnegative component. We find an interior point where $X=Y$ and the two gradients point in opposite directions.

Set $`t=\beta`$, $`\rho=\sqrt{1-t^2}`$. Introduce variables $A,f,h$ by

```math
 a=t^4 A,\qquad d=t^2 T_0,\qquad
 T_0=1-th-t^2 A/2,\qquad E=R+t^4f.
```

Write

```math
 \begin{aligned}
 B&=\sqrt{AL},& U&=1-t^2A-T_0/2,\\
 V&=t^2f+B-T_0/2,& W&=2\rho+t^3 f-t(B+T_0/2).
 \end{aligned}
```

Near the solution below, $`b_*=t^2 B\lt R`$ and $E$ exceeds both $a/2$ and $d/2$ for small positive $t$. The equations $X=E$ and $Y=E$, squared after subtracting the respective half-diagonal terms, are therefore exactly $F=G=0$ with

```math
 \begin{aligned}
 F&=VW-tU^2,\\
 G&=2\rho(f-A/2)+t^3(f-A/2)^2-th^2 .
 \end{aligned}
```

These are the squared equations divided by $t^3$ and $t^5$ respectively. A subscript denotes partial differentiation holding the other variables fixed. For opposite gradients impose

```math
 H_0=(F_A G_h-F_h G_A)/t=0.
```

This extends analytically to zero since both $h$ derivatives vanish there. At zero the three left sides are

```math
 2\sqrt A-1,\qquad 2f-A,\qquad 1-2h/\sqrt A.
```

Their common root $`(A,f,h)=(1/4,1/8,1/4)`$ has Jacobian in that order

```math
 \begin{pmatrix}
 2&0&0\\ -1&2&0\\ 2&0&-4
 \end{pmatrix}.
```

The analytic implicit function theorem gives a local branch. At positive small $t$ the gradients with respect to $A,h$ of $F,G$ are oppositely directed since $`F_A>0`$, $`G_A\lt0`$ and the determinant vanishes. They are negative multiples of the corresponding gradients of $X,Y$ at equality with $E$ fixed. The affine substitution is invertible for fixed positive $t$. A positive weighted average of $X,Y$ thus has zero gradient here and proves global minimality of their maximum by convexity. It also proves uniqueness. Two minimizers would require $Y$ affine on their joining segment. In these variables $`Y=t^4 A/2+\sqrt{R^2+t^6h^2}`$ is strictly convex in $h$, so they have equal $h$. Both functions must be active at both minimizers by positivity of the weights, and equal $Y$ now fixes $A$.

For clarity, inserting series in the three equations gives

```math
 \begin{aligned}
 A&=1/4+t^2/4+O(t^3),\\
 f&=1/8+t/32+3t^2/32+O(t^3),\\
 h&=1/4-t/8+t^2/8+O(t^3).
 \end{aligned}
```

At each new order, set the new coefficients temporarily to zero and compute the residual at that order. Multiply its negative by the inverse of the displayed Jacobian to get the new coefficients. The [exact check](check_twomessages.py) reproduces the expansion through order six in these variables.

## 4. Achieving the bound at every launch

Use the minimizing $a,d$ and two Bell matrices padded by a zero fourth row and column,

```math
 M_\pm=\begin{pmatrix}
 L & \pm b_* & 0\\
 \pm b_* & a & 0\\
 0&0&d
 \end{pmatrix}.
```

They are positive with trace one. Send a sign of mean $`n_1`$, and let $M$ be the resulting mixture. To prove the error bound we check $`q^{\mathsf T}(M+EI)^{-1}q\le1`$. As a function of $`u=n_1^2`$ the left side is

```math
 \frac{s(1-u)}{d+E}+\frac{su}{a+E}
 +\frac{(\sqrt{1-s}-b_*u\sqrt s/(a+E))^2}
 {L+E-b_*^2u/(a+E)}.
```

The denominator is positive by definiteness of $M+EI$. This is convex in $u$ by the quadratic-over-linear inequality, so both axial tests suffice. On either axis the condition reduces to positivity of a two-dimensional block with diagonals $`L+E-1+s`$ and $`m+E-s`$, with $m=a$ or $d$. Both are positive uniformly since $`E\sim\sqrt S`$ and $`a+d=O(S)`$. The determinant is

```math
 (L+E-1+s)(m+E-s)-(b_0-\sqrt{s(1-s)})^2,
```

where $`b_0=b_*`$ or zero respectively. It is concave in $s$ because the quadratic terms cancel. At $s=S$ it vanishes by the two active constraints. At $s=0$ it is $`S+o(S)`$. This proves the uniform upper bound.

## 5. Why the two operations are forced

Equality in Section 2 fixes the diagonal of $C$ by uniqueness of the convex minimum. Since $`b_*\lt R`$, equality also forces $`b'=b_*`$. The averaged reflected first-axis actual block has rank one, so both constituent positive blocks are multiples of

```math
 K=\begin{pmatrix}L&b_*\\b_*&a\end{pmatrix}.
```

The averaged first-axis test matrix $`K+EI-qq^{\mathsf T}`$ on those coordinates has a kernel vector with both entries positive because its off-diagonal entry is strictly negative. Positivity forces each constituent test matrix to kill the same vector. As $K$ does not annihilate it, the multiples are both one.

Go back to the original complex matrices. The product $La$ already equals the square of the real off-diagonal entry. Positivity leaves no mass to have been moved from the fourth coordinate and no imaginary part for this entry. In reflected coordinates, couplings of the first two coordinates to the third must lie in the range of $K$ by positivity. They must also be orthogonal to the positive kernel vector by positivity of the full test. Hence these couplings vanish. This proves $`P_\pm=M_\pm`$ before compression. The segment cannot extend beyond either of these matrices, since a larger absolute off-diagonal at the same diagonal violates positivity. They must be the receiver's original channels.

## 6. Clock interpretation

The [three-message optimum](trine.md) uses three equally spaced directions and has a different leading power.

For fixed positive launch bound $T$, lab proper duration $`\ell`$ and the [assumed common boost](unknownboost.md#6-what-this-tests-about-a-clock), let $`c=T|A_u|/2`$ where $`A_u`$ is the spatial gradient of the log scale in the lab. Then $`\beta=c\ell+O(\ell^2)`$. The optimized quantum-reference errors with one and two possible messages differ by

```math
 e_1-e_2=\tfrac12 c^3\ell^3+O(\ell^4).
```

With the bit, changing from a classical to a quantum reference raises the optimized error by $`c^4\ell^4/8+O(\ell^5)`$. These are differences at the **same** boost. One bit leaves the first-order clock test intact. Three possible randomized messages already remove it in this model. The calculation assumes a single use, an unknown momentum, freely chosen input states and no shared random seed. It supplies no physical principle requiring that information limit, and no gravitational field equation.

See the [check results](twomessages_results.txt) for the rational series and finite Bell tests. The proof for all sufficiently small boosts uses the analytic argument above.
