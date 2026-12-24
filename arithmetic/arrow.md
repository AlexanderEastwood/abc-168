# What prime precision tells us about a time direction

[Three probes](frames.md) recover three independent displacements at one prime digit. Can more digits tell which end of a displacement lies in the future?

Keep three different objects separate. They are the points, the group moving them and the additive space of traceless matrices describing the first change. A null test survives in the full group. A branch-invariant open chronological order already fails on the points.

Let $p$ be an odd prime. A $p$-adic integer is a compatible sequence of residues at every depth. Closeness means agreement at many successive precisions. A cylinder fixes finitely many digits. Positive words of the [pair matrices](README.md) give every determinant $\pm1$ matrix at each finite depth by the shear argument. Their closure therefore consists of all such matrices over $\mathbb Z_p$, up to the common sign on records. Each target is approximated by one word per level. A single finite word need not realize the limit.

## 1. Identifying exactly null motions

For a nonidentity determinant-one matrix $g\equiv I\bmod p$ write

```math
 g=tI+p^sX,\qquad t=\tfrac12\operatorname{tr}g,\qquad
 X=\begin{pmatrix}a&b\\c&-a\end{pmatrix},\qquad q=-\det X=a^2+bc .
```

Take $s$ maximal, so $X$ has a unit entry. The only scalar in this subgroup is the identity. Call $g$ null if $q=0$. Since $t^2-p^{2s}q=1$ and $t\equiv1\bmod p$, this means $t=1$ and $(g-I)^2=0$. Inversion preserves this test.

**Claim.** The number of fixed projective directions modulo $p^{s+n}$ equals

```math
 p^s R_n(q),\qquad R_n(q)=\#\{\lambda\bmod p^n:\lambda^2=q\bmod p^n\},\quad n\ge1 .
```

Choose $v$ with $v,Xv$ a basis modulo $p$, possible since $X$ is nonscalar modulo $p$. A matrix preserving every line is scalar by testing a basis and its sum. In this lifted basis $X=\left(\begin{smallmatrix}0&q\\1&0\end{smallmatrix}\right)$ since $X^2=qI$. A primitive column $(u,w)$ spans a fixed line precisely when its determinant with its image vanishes modulo $p^{s+n}$. This gives $u^2=qw^2$ modulo $p^n$. Thus $w$ is a unit and $u/w$ is a root with $p^s$ choices of extra digits.

For $q=0$ we have $R_n=p^{\lfloor n/2\rfloor}$ forever. For $q=p^e h$ with $h$ a unit the same formula holds through $n=e$. For $n>e$ there are zero roots if $e$ is odd or $h$ is nonsquare modulo $p$. Otherwise there are $2p^{e/2}$. Indeed divide a root by $p^{e/2}$ and lift either root of $h$ one digit at a time. Its doubled value is a unit so exactly one next digit works. The remaining top $e/2$ digits after division are free.

Hence **unbounded fixed counts detect exact nullness**. For mixed records keeping the base triple modulo $p$ and direction through successive depths, multiply each count by $(p-1)/2$ since $g$ fixes all base triples. At seven the first test for $s=1$ gives 0, 21 or 42 fixed records.

No finite precision suffices for arbitrary completed motions. For $X_q=\left(\begin{smallmatrix}0&q\\1&0\end{smallmatrix}\right)$ take

```math
 g_q=(I+pX_q)(I-pX_q)^{-1},\qquad q\in\{0,p^{2N},p^{2N+1}\}.
```

They agree modulo $p^N$, yet have respectively one, two and zero invariant lines over $\mathbb Q_p$. The traceless part is $2pX_q/(1-p^2q)$.

## 2. Ordering the points

On an inverse limit of transitive finite ABC orbits a forward-invariant strict order has no interior. Any invariant closed partial order is equality. The [proof and quantitative estimate](limit.md) also exclude any invariant Borel strict order of positive measure. Here we ask if even a measure-zero order survives on one point.

### A sharp single-point result

Require now that the completed determinant-one group acts by order symmetries. Retain the entire direction and either the triple modulo fixed $p^d$ or the full triple at every depth. Full points are primitive columns up to sign. Fixed-depth points also identify unit multiples congruent to $1$ modulo $p^d$.

Even without regularity, comparable points must share their **entire direction**. To prove this take $x=[(1,0)^T]$ by transitivity. The set $S=\{g:x\prec gx\}$ in $SL_2(\mathbb Z_p)$ is a semigroup missing the identity, closed under multiplication on either side by upper shears $U(l)$ fixing $x$. Suppose $M=\left(\begin{smallmatrix}a&b\\c&d'\end{smallmatrix}\right)\in S$ with $c\ne0$. Consider

```math
 U(l)M U(t)M U(r),\qquad z=c(a+d'+ct).
```

The lower left entry $z$ ranges over an open ball. Restrict to a smaller ball avoiding zero with constant valuation of $z$. For fixed $z$ the outer shears vary the two diagonal entries independently by $lz$ and $rz$. The upper right entry follows by determinant one. This fills an open set of the group since $t$ varies continuously with $z$ and the ideal $z\mathbb Z_p$ is open and constant on the smaller ball. A semigroup with nonempty interior in this compact group contains the identity. For $h$ in its interior some arbitrarily large powers $h^m$ approach the identity, giving $h^{1-m}$ in the interior and $h^{m-1}$ in the semigroup. This contradiction forces $c=0$.

Thus only comparisons $x\prec ux$ for units $u$ remain. Such a comparison propagates to every point by transitivity and commutation with scaling. The allowed multipliers modulo the identification form a multiplicative semigroup avoiding the identity. Conversely each such semigroup gives a strict order. At fixed depth the scale group is finite so the strict order is empty. On full records the positive powers of $1+p$ give a thin order, and their inverses give the opposite order. Neither is singled out.

## 3. Ordering the motions and displacements

For motions congruent to the identity modulo $p$, require left translations and completed branch conjugations to preserve the order. Every nonidentity $g$ above is conjugate to its inverse. In the basis $v,Xv$ the reflection $\operatorname{diag}(1,-1)$ negates $X$. Its determinant is $-1$ and the resulting conjugate $2tI-g$ equals $g^{-1}$. Thus $I\prec g$ implies $I\prec g^{-1}$ and hence $g\prec I$. This rules out any nonempty strict order under those assumptions. Left translations alone allow a thin order $x\prec xg^n$ for positive integers $n$ and a chosen infinite-order unipotent $g$.

For the additive displacements, even **positive words A and B suffice**. Suppose translations and the branch action by conjugation preserve a strict order. In [the coordinates of the quadratic form](../dynamics/README.md#the-quadratic-constraint), the action is $\rho(A)=A_3$ and $\rho(B)=-B_3$ for the original three-by-three matrices. Consequently

```math
 T=\rho(A)+\rho(B)=
 \begin{pmatrix}0&-4&0\\0&-2&0\\0&-4&0\end{pmatrix},
 \qquad T^2+2T=0 .
```

A future vector has eight future images counted with multiplicity, the four length-two words plus two copies of each one-letter word. These sum to zero. Translation invariance and transitivity would give $0\prec0$.

The original triple action differs by the sign on B. For that action the preceding eight-term proof does not apply. The completed action still suffices over $\mathbb Z_p$ or $\mathbb Q_p$. Choose $a^2+b^2=-1$ over $\mathbb Z_p$. Modulo $p$ the squares and minus one minus the squares each occupy $(p+1)/2$ residues, hence meet. Lift one unit entry digit by digit. Set

```math
 H=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 J=\begin{pmatrix}a&b\\ b&-a\end{pmatrix}.
```

Both have determinant one, square to $-I$ and anticommute. The four conjugates of any traceless matrix by $I,H,J,HJ$ sum to zero. Indeed the sum commutes with $H$ and $J$, whose common centralizer consists of scalars, and has zero trace. Thus the same cycle obstruction applies. Retaining only integer branches while choosing a real time orientation changes the assumptions.

[Exact examples](check_arrow.py) · [Expected output](arrow_results.txt). The examples check the word identity, a finite model of the open set, the conjugation identities and the fixed-direction counts. The infinite statements use the arguments above.

[Four conjugates](motions.md) give a cycle even on multiplicative motions with just determinant-one conjugations.
