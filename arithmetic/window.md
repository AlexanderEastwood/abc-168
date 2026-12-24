# A real causal cone from short primitive lifts

At any odd prime $p\equiv3\bmod 4$, including seven, there is a scaling prescription under which arithmetic pulses generate the flat causal cone in two space dimensions and one time dimension. The direction of the cone follows from a modular square test **once we choose short primitive integer lifts**. The construction neither supplies a fourth coordinate nor implies dynamics.

## 1. The added rule

Let $P=p^n$. The [three-probe calculation](frames.md) works for the whole block between $P$ and $P^2$. Matrices $I+PM$ modulo $P^2$ with $M$ traceless modulo $P$ multiply by addition of $M$. Three probe slopes with pairwise unit differences recover the three entries by quadratic interpolation over $\mathbb Z/P$. The explicit correspondence is

```math
 M=\begin{pmatrix}a&b\\c&-a\end{pmatrix},
 \qquad S=\begin{pmatrix}-b&a\\a&c\end{pmatrix},
 \qquad -\det M=-\det S.
```

The triple $F(u,v)$ has matrix $S=xx^T$ for $x=(u,v)^T$. All primitive columns modulo $P$ occur by [the branch argument](README.md). On these labels the pair move $g$ acts by $S\mapsto gSg^T$. This is the determinant-twisted action on $M$. Ordinary conjugation on translations would instead reverse the sign for B.

Choose an entry cutoff $H$ with $2H^2\lt P$. Take the centered lift to integer entries. Allow a matrix as a pulse if it is a lifted triple label, every absolute entry is at most $H$, and its three distinct entries have gcd one. Add pulses as integers, without modular wrap. Only the residues are used here. A short representative need not be a member of the original positive tree. A displacement in the box is reachable if a path from zero stays in the box. This defines an order test on short differences. The full additive monoid of integer pulses gives its unbounded extension.

## 2. An orientation test without a chosen time coordinate

Write $S$ with diagonal entries $A,C$ and off-diagonal entry $B_0$. Since the determinant is zero modulo $P$ and $|AC-B_0^2|\le2H^2$, the lifted determinant vanishes exactly. A primitive nonzero symmetric integral matrix of rank one is $\pm vv^T$ for a primitive integral column $v$. Indeed write both columns as multiples of a primitive spanning column, use symmetry, then the gcd.

At least one entry of $v$ is a unit modulo $p$. Thus $-vv^T$ can be a triple label only if $-1$ is a square modulo $p$. By the cyclicity of the multiplicative group of the prime field, this occurs precisely for $p\equiv1\bmod4$. Such a square root lifts one digit at a time since twice the root is a unit. Therefore the positive sign alone survives for $p\equiv3\bmod4$. For $p\equiv1\bmod4$ both signs occur and opposite pulses give loops. Even at seven, dropping the gcd admits $-3e_1e_1^T$ once $H\ge3$, because $-3$ is a square modulo every power of seven.

For $p\equiv3\bmod4$, **reachability in the box is exactly positive semidefiniteness** of an integer matrix in the box. Every sum has that property. Conversely an integral positive definite binary form can be reduced by an integral change of basis to

```math
 U^TSU=\begin{pmatrix}d&e\\e&f\end{pmatrix},
 \qquad 2|e|\le d\le f,\qquad |\det U|=1.
```

Choose a shortest nonzero integer vector for this form, necessarily primitive, complete it to a basis by Bézout, then add an integer multiple of the first vector to the second to achieve the bound on $e$. The reduced form is the sum of $d-|e|$ copies of $e_1e_1^T$, $f-|e|$ copies of $e_2e_2^T$ and $|e|$ copies of the outer square of $e_1+\operatorname{sgn}(e)e_2$. Transform back. All vectors remain primitive. The rank-one case follows by dividing out the gcd first. Each partial sum and each term is bounded above by $S$ in positive semidefinite order, so both diagonal entries are at most $H$ and the off-diagonal absolute value is at most $H$ by the determinant inequality. Thus all steps and intermediate displacements fit.

## 3. A quantitative real limit

Take a scale $L\to\infty$ with $H/L\to\infty$ and divide the entries by $L$. For example, put $H=\lfloor\sqrt{(P-1)/2}\rfloor$ and $L=P^{1/3}$. The positive semidefinite condition reads

```math
 t\ge0,\qquad t^2\ge x^2+y^2,\qquad
 t=(A+C)/2,\quad x=(A-C)/2,\quad y=B_0.
```

On each bounded real region all such displacements are limits of reachable ones. More precisely, prescribe any residues of the three entries modulo $D=p^k$, with $D/L\to0$. Given a real positive semidefinite target $Y$, round each entry of $LY$ to the nearest integer in its prescribed residue class. The symmetric error has operator norm at most $D$ by the row sums. Add $DI$. The result is positive semidefinite, has the prescribed digits, and differs from $Y$ after rescaling by at most $2D/L$ in operator norm. It lies inside the box for all sufficiently large $n$. Every convergent sequence of reachable displacements has positive semidefinite limit by closedness.

The limiting cone is invariant under the three integral congruences $S\mapsto gSg^T$. A fixed branch need not carry the entire finite box into itself. It does act without wrap on each bounded rescaled region eventually, because $H/L\to\infty$. A fixed integral lift can be recovered losslessly from its three block coordinates in the box. These statements do not imply that the real limit remembers the digits.

In fact, choose $k\to\infty$ slowly with $p^k=o(L)$. In the product of real entry space and the three compatible $p$-adic coordinates, the limiting set of reachable displacements is **the real future cone times all digit labels**. The rounding proof works even at $Y=0$. Thus every digit displacement and its negative occur above zero real displacement. Closing the relation in the joint topology gives a preorder, with all labels over the same real point mutually reachable. The real partial order results upon identifying those labels. Keeping labels distinct and disallowing these zero-distance changes takes another rule.

The block $I+PM$ at a new depth is rescaled afresh. These real coordinates are not a continuous decoding of the inverse limit of residue data. In particular, the coarser digits of the group element itself are the identity throughout that block. The retained digits in the joint statement are those of $M$ in the chosen block.

See also [interval counting](intervals.md) for how to estimate proper time, and [one common calibration](bridge.md) for an exact arithmetic encoding on a dense set.

## 4. Tests and limits

The [first-loop test](threshold.md) proves that the coefficient $1/\sqrt2$ is asymptotically sharp at every fixed $p\equiv3\bmod4$. At 49 the safe test with $H=4$ reaches 89 matrices including zero. The first loop occurs at $H=6$. The boxes themselves do not reduce compatibly. For instance $(1,2,4)$ at 49 reduces to $(1,2,-3)$ at seven, outside its safe box. [Following one history](sampling.md) at consecutive levels freezes the displacement.

The binary decomposition used above is an elementary case of a known result. See [De Loera, Marsters, Xu and Zhang, Theorem 1](https://www.math.ucdavis.edu/~deloera/IPCO2024.pdf#page=3).

[Integer checks](check_window.py) · [Expected output](window_results.txt)
