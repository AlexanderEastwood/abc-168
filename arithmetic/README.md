# From three moves to finite readings

These are the classical Berggren matrices, in the column convention with root $(3,4,5)^T$.

```math
A=\begin{pmatrix}1&-2&2\\2&-1&2\\2&-2&3\end{pmatrix},
\qquad
B=\begin{pmatrix}1&2&2\\2&1&2\\2&2&3\end{pmatrix},
\qquad
C=\begin{pmatrix}-1&2&2\\-2&1&2\\-2&2&3\end{pmatrix}.
```

They preserve the primitive Pythagorean cone $a^2+b^2=c^2$. The two-coordinate map

```math
F(u,v)=\left(uv,\frac{v^2-u^2}{2},\frac{u^2+v^2}{2}\right)
```

starts at $(1,3)$ and intertwines the three updates with $(u,2u+v)$, $(v,u+2v)$, $(v,2v-u)$. The other notes use the letters A, B, C for these updates when acting on pairs. A direction $[u:v]$ identifies all unit multiples at the specified modulus. At an odd prime power a primitive pair has at least one unit coordinate. Since the triple gives $u^2,uv,v^2$, it recovers that pair up to simultaneous sign.

For background see [Quadratic forms and their Berggren trees](https://www.sciencedirect.com/science/article/pii/S0022314X1730344X) and [Kocik on Clifford algebras and Pythagorean triples](https://arxiv.org/abs/1201.4418).

The [rotation construction](../metric/densehopf.md) uses the angles of two child triangles. It respects all group relations and requires an extra rule for how the detector moves.

## From points to geometry

- [What Lean checks](Guide.md) explains the formal classification, starting with the three matrices and the actual seed.
- [Three jointly moved points](frames.md) recover a finite affine space with a quadratic cone. A fourth point adds redundancy.
- [Recovering a full triangle](triangles.md) explains why three compatible partial labels recover the missing scale and how B selects one gluing out of seven.
- [Surface and dimension tests](surface.md) separate a classical triangulation, its compressed labels and the more demanding question of a smooth action of the entire finite group.

## What changes with precision?

[Start with the example at seven](precision.md). One construction keeps a dense set of displacements and every odd-prime residue. The [clock test](intervals.md), [sampling rule](sampling.md) and [common calibration](bridge.md) share a threshold. Requiring a continuous deterministic reading of a fixed orbit gives a different [obstruction](limit.md).

## Where seven first appeared

Take the only determinant-negative move, B. Ask for the shortest positive number of repetitions at which **some** reachable triple readings return and others do not. At an odd modulus above one, put $s=a+b$, $d=a-b$. The move negates $d$ and acts on $(s,c)$ by

```math
T=\begin{pmatrix}3&4\\2&3\end{pmatrix},\quad
\det(T-I)=-4,\quad\det(T+I)=8,\quad I+T+T^2=7T.
```

**Why the coefficient is seven.** Cayley–Hamilton gives a general identity for any two-by-two matrix of determinant one,

```math
 T^2-\mathrm{tr}(T)T+I=0,\qquad I+T+T^2=(1+\mathrm{tr}(T))T .
```

Here the trace is six. On coordinates of $`q+m\sqrt2`$ the matrix multiplies by $`3+2\sqrt2`$, the least unit greater than one of norm one in $`\mathbb Z[\sqrt2]`$. The [Pell recurrence](../metric/ladder.md#1-the-same-integer-matrix) follows whenever that same norm equation occurs. A second occurrence is weak evidence for a physical link. The return calculation also needs primitivity and the action on $d$.

A return after one or two steps would imply $s=c=0$ modulo every odd prime divisor. The cone gives $d=0$ too, contradicting primitivity. After three steps the conditions are $d=0$ and $7s=7c=0$ modulo the modulus, forcing it to divide 7. Both outer children $(5,12,13)$ and $(15,8,17)$ qualify, while the root takes six steps. One short cycle of remainders is

```math
(1,1,3)\ \to\ (2,2,6)\ \to\ (4,4,5)\ \to\ (1,1,3).
```

At powers of two the first coordinate changes by $2(b+c)$ under B and by $8s+12c$ under its square. All triples have parity odd, even, odd. Thus B fixes all at 2 and none at 4. Its square fixes all at 4 and none at 8. Its cube acts as B at 4. The only other three-step answer, 14, simply repeats the mod-7 action. Arbitrary imprimitive multiples would change this question.

The determinant of $I+B+B^2$ is 49 with Smith factors $1,7,7$. This counts two independent cyclic factors of order seven. It does not explain on its own why the direction should be measured modulo 49. In fact no full primitive triple modulo 49 has a period of three.

The [wave calculation](../metric/ladder.md) gives a second occurrence of the same two-by-two recurrence, along with two encodings of its modes by triangle moves.

## All branch-compatible refinements at one odd prime

**Proposition.** Let $p$ be odd. Keep the full triangle reading modulo $p$. Allow any grouping of reachable triangle readings modulo $p^k$ such that equal records remain equal under each of the three moves. Up to relabeling, every such record is

```math
X_{p,s,r}=\big(F(x)\bmod p^s,\ [x]\bmod p^r\big),\qquad 1\le s\le r\le k .
```

**Proof.** Over $`R=\mathbb Z/p^k`$, the moves on pairs generate all matrices of determinant $`\pm1`$. Powers of A give every lower shear because two is invertible, and $A^{-1}B$ is the swap. Upper and lower shears generate $`SL_2(R)`$ by row reduction and the swap supplies the other determinant. The finite moves have their inverses among positive powers. The group $G$ acts transitively on primitive pairs up to sign.

A grouping corresponds to the subgroup $H$ carrying $`e_1`$ to its own class. Indeed $`g e_1`$ and $`h e_1`$ have the same record exactly when $`h^{-1}g\in H`$. This subgroup contains all upper shears and independent sign changes on the diagonal, which fix $`e_1`$ up to sign. Every first column $(a,c)^T$ in $H$ has $`a\equiv\pm1`$, $`c\equiv0`$ modulo $p$ by retention of the base triple.

Let $L(t)$ denote the lower shear of step $t$ and $`D(a)=\mathrm{diag}(a,a^{-1})`$. For the given column, $L(c/a)D(a)$ belongs to $H$ since it has the same first column. Conjugating by the second sign change reverses $c$. The quotient gives $L(2c/a)$, hence $L(c/a)$ and $D(a)$ separately. The allowed lower steps form an additive subgroup $p^rR$. The diagonal parameters form $`\pm(1+p^sR)`$, since $1+pR$ is cyclic, generated by $1+p$ by binomial expansion. Multiplying the upper shear of step one by $L(p^r)$ shows $`s\le r`$. These conditions suffice as well, by the same factorization. This describes exactly the stabilizer of the stated record.

The number of directions is $p^{r-1}(p+1)$. On each line there are $p^{s-1}(p-1)/2$ scales, the squares of unit residues modulo $p^s$. Thus

```math
|X_{p,s,r}|=\frac{p^2-1}{2}p^{s+r-2}.
```

At seven there are 24 base readings. The first strict refinement inserts one direction digit and has 168 readings. Full precision modulo 49 has 1,176. Retaining a short return by itself imposes no final cutoff. For example, a direction modulo 343 and triple modulo 7 still permit a three-step return.

## What a selection claim must add

Branch motion preserves each available record. A disjoint union of any finite collection of records is also allowed, and any convex mixture of their uniform distributions is invariant. Even a symmetric continuous-time walk using each branch and its inverse at fixed rates is reversible for every such mixture. In operator language, adding arbitrary constants on the sectors commutes with every branch and changes which sector minimizes the energy. These countermodels rule out selection by covariance or detailed balance alone. A mechanism comparing sectors needs additional input.

Run `python3 returns.py` for the period checks, including pair identifications at 49. A separate Maxima implementation runs with `batchload("ABC_Seven.mac")$`. All inputs are in these files.
