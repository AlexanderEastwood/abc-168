# Null momenta and one-step relaxation

For any odd prime $p$, suppose a detector sees residue-preserving moves as commuting increments. Two further tests then select the same space. One uses scalar momenta with zero quadratic invariant. The other asks for exact equilibration of the extra readings after one random parabolic pulse. Neither condition refers to particle symmetries.

At $p=7$ this gives **24 unchanged readings plus 144 fluctuating modes**. The resulting 168-dimensional space consists of all functions of the triple modulo 7 and the direction modulo 49. The construction works at other primes as well. A separate reason is needed for choosing seven.

## The setting

Take a primitive column $x=(u,v)^T$ over $`R=\mathbb Z/p^k`$ with $`k\ge2`$, up to overall sign. The associated triple and branch lifts are

```math
 F(x)=(uv,(v^2-u^2)/2,(u^2+v^2)/2),\qquad
 A=\begin{pmatrix}1&0\\2&1\end{pmatrix},\quad
 B=\begin{pmatrix}0&1\\1&2\end{pmatrix},\quad
 C=\begin{pmatrix}0&1\\-1&2\end{pmatrix}.
```

The triple determines the column up to sign because it gives $u^2,uv,v^2$ and one coordinate is a unit. A direction identifies all unit multiples. The branches generate the matrices of determinant $`\pm1`$. Powers of $A$ give every lower shear and $A^{-1}B$ gives the swap. Upper and lower shears generate the determinant-one group by row reduction. Inverses are powers in a finite permutation group.

Call the triple modulo $p$ the **base reading**. The detector retains that reading. A compatible grouping of full readings must give a well-defined update under each branch. We use complex functions of readings with the uniform inner product.

## Why scalar momenta stop at the second digit

Let $`K_j`$ be the subgroup of determinant-one matrices congruent to the identity modulo $p^j$. Up to overall sign, $`K_1`$ consists of all moves acting trivially on every base reading. Indeed a matrix fixing every nonzero column up to sign modulo $p$ must be scalar by testing a basis and its sum.

If a wave has a scalar phase under every element of $`K_1`$, its phases multiply and commutators act trivially. In fact

```math
 [K_1,K_1]=K_2,\qquad K_1/K_2\simeq\mathfrak{sl}_2(\mathbb F_p)
 \quad\text{as additive groups}.
```

To prove it, use $`K_j/K_{j+1}\simeq\mathfrak{sl}_2(\mathbb F_p)`$ via the first nonzero digit. The determinant gives trace zero. Shears and diagonal matrices $`\mathrm{diag}(a,a^{-1})`$ realize a basis. The commutator of elements with first digits $pX,p^jY$ equals $I+p^{j+1}[X,Y]$ modulo $p^{j+2}$. The brackets span the traceless matrices, since for a diagonal generator $`H=\mathrm{diag}(1,-1)`$ and the two elementary off-diagonal matrices $`E,F_0`$, the brackets give $`2E,-2F_0,H`$. Descending from $`K_k=1`$ proves the equality.

The $`K_2`$ orbits are exactly the fibers of reduction modulo $p^2$. At the first basis vector, any lift $`(a,c)^T\equiv(1,0)^T\pmod{p^2}`$ is attained by completing it with the column $(0,a^{-1})^T$. Transitivity proves the general case.

Consequently the span of all scalar phase waves is exactly the space of functions at the second digit, even if the input has arbitrarily many digits. Equivalently a detector on which the invisible moves act as commuting increments factors through this space. Commutativity is a physical modeling choice.

## The quadratic constraint

Fix a representative $x$ of a base reading and write a lift as $x+pz$ modulo $p^2$, with $`z\in\mathbb F_p^2`$. Then $I+pY$ translates $z$ by $Yx$. A Fourier wave with covector $q$ sees the phase exponent

```math
 q^TYx=\mathrm{tr}(MY),\qquad
 M=xq^T-\tfrac12(q^Tx)I,\qquad
 Q(M)=-\det M=\tfrac14(q^Tx)^2 .
```

Changing the lift origin only changes a constant phase. Changing the representative sign reverses both $x$ and $q$, leaving $M$ unchanged. The trace pairing identifies the phase label with a traceless matrix transforming by conjugation.

This invariant is the original quadratic form written in matrix coordinates,

```math
 L(a,b,c)=\begin{pmatrix}a&b-c\\ b+c&-a\end{pmatrix},\qquad
 -\det L=a^2+b^2-c^2.
```

Indeed $L(F(x))=x(v,-u)$, hence $`L(F(gx))=(\det g)gL(F(x))g^{-1}`$. The determinant sign on the middle branch matters for oriented vectors and disappears from the quadratic form.

Among homogeneous quadratics on traceless matrices, the invariant is unique up to scale. Write the coordinates as diagonal entry $h$ and off-diagonal entries $e,f$. Conjugation by the diagonal reflection and the swap leaves only combinations of $h^2,e^2+f^2,ef$. Conjugating $H$ by an upper shear removes the coefficient of $e^2+f^2$. Conjugating $`F_0`$ equates the two remaining coefficients.

**Selection.** The null condition $Q(M)=0$ says exactly that $q^Tx=0$. The corresponding waves span the functions invariant under $`z\mapsto z+tx`$. These translations rescale the lift by $1+pt$. Thus the surviving data are the base reading and the direction modulo $p^2$. There are $(p^2-1)/2$ base readings, each with $p$ direction lifts.

A unitary model can multiply each wave by $`\exp(2\pi i Q(M)/p)`$. Averaging the first $p$ iterates projects onto the null sector. Calling it massless is an analogy with a wave constraint. There is no measured dispersion law, physical time coordinate or spacetime momentum in this construction.

## The same selection by a stochastic experiment

At the second digit choose $Y$ uniformly from the **distinct** traceless matrices of determinant zero, including zero. Apply $I+pY$. These are the infinitesimal parabolic pulses, together with idling. The nonzero ones have the form

```math
 Y=aN(w),\quad N(w)=w(-w_2,w_1),\quad
 w\ne0,\ a\in\mathbb F_p^\times .
```

There are $p+1$ lines of generators, each with $p-1$ nonzero elements. They are obtained from shears such as $A^p$, powers and conjugation. This uniform law is invariant under the three branch moves.

Let $P$ denote pulse averaging. Compare it with $T$, which chooses a generator line uniformly and then a uniform element of that line, counting zero on every line. Direct counting gives $T=(I+pP)/(p+1)$. For a wave of momentum $M$, averaging over a line kills the phase unless $`\mathrm{tr}(MN(w))=0`$. This means $Mw$ is parallel to $w$. Thus the eigenvalue of $T$ counts eigenlines divided by $p+1$.

| Momentum | Eigenlines | Multiplier of T | Multiplier of P | Modes at 7 |
|---|---:|---:|---:|---:|
| Zero | p + 1 | 1 | 1 | 24 |
| Nonzero null | 1 | 1/(p + 1) | 0 | 144 |
| Two distinct eigenvalues | 2 | 2/(p + 1) | 1/p | 1,008 |

The last case always splits because $Q(M)$ is a nonzero square. At seven the two fluctuating multipliers of $T$ are 1/8 and 1/4.

**Operational theorem.** Among detectors with commuting invisible increments, the finest compatible record whose extra readings equilibrate to uniform in one pulse of $P$ is the mixed record above. Indeed the pulse must annihilate every function with zero mean within each base fiber. The kernel consists exactly of the nonzero null waves. Together with the base functions these are all functions of the mixed record. This gives necessity and sufficiency.

There is no strictly intermediate compatible detector between the base and this record. At $x=(1,0)^T$, the direction digit is translated freely by lower shears of step $p$, so a preserved partition is by cosets of a subgroup of the prime-order additive group. Transitivity gives the same conclusion on every fiber.

## Controls that distinguish the assumptions

- **Change the noise law.** Uniformly sampling only nonzero null generators gives multiplier $-1/(p^2-1)$ on the nonzero null waves. The exact one-step reset disappears. Choosing all traceless generators uniformly instead resets the entire second digit, giving 1,176 states at seven. All these laws are branch covariant.
- **Change the physical objective.** Among scalar fluctuations, the modes that decay most slowly under either positive averaging law in the table are the 1,008 split modes at seven. A low-loss detector has a different objective.
- **Change the deep dynamics.** A possible lift of the pulse is $I+p aN(w)$ with $w$ uniform over all columns and $a$ a uniform unit. Its first-order law is exactly $P$. At $x=(1,0)^T$ the slope increment is $`-pa w_2^2/(1-pa w_1w_2)`$. Modulo $p^3$ it is zero or has valuation one. It misses the nonzero multiples of $p^2$. Appending an independent uniform traceless second digit $I+p^2Z$ modulo $p^3$ gives every slope lift equal probability while keeping the same first-order law. The deeper reset is then possible if commutativity is dropped.
- **Change the prime.** The same assumptions give 12, 60, 168 and 660 readings at 3, 5, 7 and 11. The stochastic principle alone leaves the prime open.

## Reproduction

Run `python3 check_dynamics.py` in this directory. The standard-library script verifies the commutator generators through depth six, all scalar Fourier multipliers, exact reset and alternative laws for the four primes. See `results.txt`. The proofs above cover arbitrary odd primes.
