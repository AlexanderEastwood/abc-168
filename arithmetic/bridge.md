# One calibration for a dense set of events

[Exact checks](check_bridge.py) · [Expected output](bridge_results.txt) · [Overview](precision.md)

Can the same digit history describe an event each time the precision grows? Can a **single rule** do this for a dense set of events, preserving addition, the three branches and even exact boundary comparisons? At every consecutive depth the short representatives freeze. At sufficiently separated depths there is a construction. The resulting dense arithmetic model and its continuous completion have different information content.

## What enters the construction

Take a fixed odd prime $p\equiv3\pmod4$, such as seven. Sample increasing integer depths $n_j$ and put

```math
 P_j=p^{n_j},\qquad L_j=P_j^{1/3},\qquad
 H_j=\left\lfloor\sqrt{(P_j-1)/2}\right\rfloor.
```

Use the [short primitive pulse rule](window.md) for the three symmetric entries of a displacement. At each depth we interpret reachable differences as comparisons. The group acts on displacements by the original triple action $S\mapsto gSg^T$. These are displacement digits in a precision block, distinct from the record of a single moving point or the complete word producing it. The real scale, the sample depths and the pulse rule are extra inputs.

Let $E$ be the set of compatible digit histories of three entries whose centered representatives $S_j$ have a finite real limit after division by $L_j$. This condition automatically places them inside the boxes eventually since $H_j/L_j\to\infty$. For any two such histories addition eventually has no wrap. The same holds for each fixed branch and inverse, since these are fixed integral linear maps. Thus $E$ is an additive group and

```math
 \pi:E\longrightarrow\operatorname{Sym}_2(\mathbb R),\qquad
 \pi(S)=\lim_j S_j/L_j
```

is additive and equivariant. Declare a difference allowed if its centered representatives are reachable from zero at every sufficiently late sampled level. Addition preserves this rule by the [integral decomposition](window.md). A difference allowed in both directions is eventually zero by positive semidefiniteness, hence zero at every digit. This defines an exact partial order, preserved and reflected by each branch. We have not required the order to be closed in the digit topology.

## Three equivalent tests

For these scales the following statements are equivalent.

1. $n_{j+1}-3n_j\to+\infty$.
2. There is an additive branch-equivariant right inverse of $\pi$ on **all** symmetric matrices with dyadic rational entries. It preserves and reflects the real cone order, and at every finite depth its digit encoding is invertible on residues.
3. At the next sampled depth, the [interval count](intervals.md) recovers the same elapsed time uniformly in all residue classes of the preceding depth for every positive definite limiting endpoint. In this test use fresh endpoints at each depth, without requiring their compatibility.

The equivalence of 1 and 3 follows by substituting $D=P_j$ and $L=L_{j+1}$ in the clock theorem. The ratio $D/L=p^{-(n_{j+1}-3n_j)/3}$ measures the grid spacing left after fixing all older digits.

**Why 2 requires 1.** The [sampling criterion](sampling.md) requires every positive definite dyadic target to have distance tending to zero from the grids $(P_j/L_{j+1})\mathbb Z^3$. If 1 fails, along a subsequence the spacings are bounded below by some $\epsilon>0$. A fixed dyadic multiple of the identity strictly between zero and $\epsilon/2$ cannot be approached on these grids.

**One calibration proves sufficiency.** Start with $m_1=1$. Choose integers $b_j\to\infty$ so slowly that $2^{b_j}P_j=o(L_{j+1})$. Choose $m_{j+1}$ nearest to $L_{j+1}$ subject to

```math
 m_{j+1}\equiv m_j\pmod{P_j},\qquad
 m_{j+1}\equiv0\pmod{2^{b_j}} .
```

The Chinese remainder theorem gives an arithmetic progression of step $2^{b_j}P_j$. Hence $m_j/L_j\to1$. Every $m_j$ remains a unit at $p$. Together they define a single unit $m$ in the $p$-adic integers. For a dyadic matrix $T$ encode $T$ by the history $mT$, dividing by powers of two using their modular inverses.

For each fixed $T$ the ordinary matrix $m_jT$ eventually has integer entries, lies inside the centered box and is the chosen representative. Hence $\pi(mT)=T$. For any fixed pair of encoded events the sign of an eventual difference is tested by positive semidefiniteness of a **positive scalar multiple** of their difference. This includes null differences exactly. All linear branch identities hold at every digit. At depth $j$, multiplication by $m_j^{-1}$ recovers the three input residues. The order test is eventual for each pair, with no assertion of a uniform starting depth for an unbounded set.

The calibration is the only freedom in an additive equivariant encoding of this dyadic domain into the digit group. Indeed the image of $e_1e_1^T$ is fixed by the upper even shear and must be a scalar multiple of $e_1e_1^T$. Swap gives the same scalar on $e_2e_2^T$. Congruence by A on the first matrix gives the scalar on the symmetric off-diagonal basis matrix since two is invertible. Unique division by two determines the rest. For a right inverse the centered scalar representatives divided by $L_j$ must tend to one. Invertibility on residues requires a unit. The matrices alone specify no preferred calibration.

## Keeping all odd primes at once

For an explicit chain start at $P_1=7^3$ and put $P_{j+1}=P_j^4(2j+1)^3$. Every odd modulus eventually divides this chain. At every step the determinant bound still gives exact rank one. The factor seven excludes the negative primitive sign, and a primitive integral column reduces to a primitive column at every factor. The simultaneous shear argument realizes all those columns. Thus the same box proof applies.

In the preceding construction use $b_j=j$. Also require $m_{j+1}\equiv1$ modulo the product $R_j$ of the primes newly appearing at this step. This extra coprime factor is at most $2j+1$. The progression step divided by $L_{j+1}$ is at most $2^j/P_j^{1/3}\to0$. Consequently one scalar history works **simultaneously for all odd primes**. Dyadic rationals are exactly the rational numbers with denominator invertible at every odd prime. The model has no claim about a two-adic record.

The [digit count for a fixed target](fibers.md) measures the size of the set of compatible histories before choosing a calibration.

## Where continuity costs information

When 1 holds, $\pi$ is onto the whole real space. The sampling proof supplies any positive semidefinite target with any finite digit prefix. To get an arbitrary symmetric target subtract two positive definite ones, prescribing the digit difference. This works also for the all-odd chain by the same rounding argument with $P_j/L_{j+1}\to0$.

There are two obstructions to upgrading this result.

* The kernel includes every fixed integral displacement, since a fixed integer divided by $L_j$ tends to zero. Such displacements already realize every finite residue pattern. The image of the allowed differences is exactly the real positive semidefinite cone, but the projection identifies different events.
* No additive right inverse on **all** real matrices exists. Composing one with reduction modulo any $N$ in the chain would give zero, as every real matrix is $N$ times another one. All digits would then vanish. Even a continuous finite digit decoder on the connected real completion has to be constant.

The dyadic construction therefore retains exact information on a dense set. Completion in real distance supplies the familiar continuous cone. Completion in digit distance retains the prime readings. The [joint closure](labels.md) needs an extra rule if the different labels are to remain distinct and causally ordered.
