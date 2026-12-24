# Four conjugates suffice even without reflections

Let $K$ consist of determinant-one matrices congruent to $I$ modulo the odd prime $p$. For each $g\in K$ there are four conjugates by matrices of $SL_2(\mathbb Z_p)$ whose product in order is exactly $I$. Thus no nonempty left-invariant strict partial order on $K$ survives even the completed determinant-one conjugations. Indeed translating a comparison to the identity and successively multiplying the four future motions would give $I\prec I$.

**Proof.** For $g\ne I$ write $g=I+p^sZ$ with $s\ge 1$ maximal. Its first nonzero digit $X=Z\bmod p$ is nonzero and traceless by the determinant equation. Work first over $\mathbb F_p$. The four conjugates of $X$ by $I,H,J,HJ$ from the [four-matrix identity](arrow.md#3-ordering-the-motions-and-displacements) sum to zero. We need them to span at least a plane. If all four are proportional to $X$, each equals $X$ or $-X$ since all four conjugations square to the identity. At least one equals $-X$, as $4X\ne0$. Use that cancelling pair together with the same pair conjugated by a shear moving the line of $X$. Such a shear exists. If both elementary unit shears preserve the line, their order $p$ forces their scalar action on it to be trivial. Commutation with both forces a traceless matrix to vanish.

Lift these four conjugators to determinant-one matrices over $\mathbb Z_p$ using the displayed quaternion construction and the integral shears. Write $g_i$ for the conjugates and $X_i$ for their first digits. Their product is $I$ modulo $p^{s+1}$. Suppose for $k\ge1$ it is $I+p^{s+k}E$ modulo $p^{s+k+1}$, with $E$ traceless modulo $p$. Conjugating each $g_i$ further by a determinant-one matrix congruent to $I+p^kY_i$ modulo $p^{k+1}$ replaces $E$ by

```math
 E+\sum_i[Y_i,X_i]\pmod p .
```

Every traceless $Y_i$ can be used by lifting its two off-diagonal entries with shears and the diagonal part with reciprocal units. Each $[\mathfrak{sl}_2,X_i]$ is the trace-orthogonal plane to $X_i$. Indeed all brackets are orthogonal by cyclicity, and the centralizer in the traceless matrices has dimension one since $X_i$ is nonscalar and has a cyclic vector. The trace pairing is nondegenerate at odd primes. Two distinct planes span the space, so choose the $Y_i$ to cancel the error. Continuing at every depth gives convergent conjugators with product of their four conjugates exactly $I$. No closure assumption on the order is needed. The conjugating symmetry itself must include these completed transformations.

**Four is best possible uniformly.** At $p=11$ take

```math
 g=tI+11X,\qquad X=\begin{pmatrix}0&11\\1&0\end{pmatrix},
 \qquad t^2=1+11^3,\quad t\equiv1\pmod{11}.
```

The square root lifts digit by digit since $2t$ is a unit. Two factors would conjugate $X$ to $-X$. Modulo 11 the conjugator must preserve the kernel of $X$ and is lower triangular. Its action scales $X$ by a square, excluding $-1$. Three factors would require $g$ times a conjugate $tI+11Y$ to be conjugate to $g^{-1}$. Equating traces gives

```math
 Y=\begin{pmatrix}a&b\\c&-a\end{pmatrix},\qquad
 a^2+bc=11,\qquad b+11c=-22t/(1+t).
```

Hence $b$ and $a$ vanish modulo 11 and $c$ is a unit. Dividing the last two equations by 11 gives $(b/11)c\equiv1$ and $b/11+c\equiv-1$ modulo 11. Thus $c^2+c+1\equiv0$ would give an element of order three in a group of order ten, impossible.

[Exact checks](check_motions.py) · [Expected output](motions_results.txt). One lift is tested per nonzero first digit at the displayed depths. The proof covers arbitrary lifts.
