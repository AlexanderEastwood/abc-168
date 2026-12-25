# Why a larger initial support can shrink a detector

[Exact finite checks](check_tradeoff.py) · [Output](tradeoff_results.txt) · [One direction](fullpointer.md) · [Interactive example](https://abc-168.awake-rose-7336.chatgpt.site/#tradeoff)

Use **two independently controlled directions** in the [occupied energy experiment](orbit448.md). The 64 answers correspond to the cells of an eight by eight table. Minimizing the number of initially occupied energies requires 448. At that support size the full detector needs at least **5,120 dimensions**. Minimizing total detector dimension gives **4,224**, and reaching it requires at least **938 occupied energies**. Changing which resource we minimize changes the optimal design.

Here is the exact tradeoff. The first column is a budget for the number of initially occupied simple detector energies. Each row gives the minimum total dimension until the next threshold. Below 448 there is no solution. Each construction uses exactly the stated threshold.

| Occupied budget starts at | Smallest rank per answer | Smallest total dimension |
|---:|---:|---:|
| 448 | 80 | 5,120 |
| 462 | 79 | 5,056 |
| 476 | 78 | 4,992 |
| 644 | 72 | 4,608 |
| 658 | 71 | 4,544 |
| 938 | 66 | 4,224 |

These are computer-assisted finite results. The model assumes a pure blank, equal priors, full conditional input support, a fixed time and the [minimum mean integrated squared speed](multiread.md) on prepared states. Calibration error is bounded on every definite input by the same $\epsilon$ with $0\le\epsilon\lt63/64$. The data energy commutes with the labels. The joint motion conserves additive energy throughout and commutes with the simultaneous controls. The companion controls on the detector fix the blank and permute the projective readout. They can change the detector energy, and the final readout can mix energies. We exclude the cost of implementing that readout. [Energy-preserving controls](energyblocks.md) lead to a different problem.

## How the readout constrains the detector

Let $G=\mathrm{PGL}_2(\mathbb F_7)$ and let $H$ be the affine stabilizer of infinity. The two control groups are independent, so the label action is $G^2$ with point stabilizer $H^2$. As in the [one-direction proof](fullpointer.md), the normalized blank components grouped by sign table give an orthonormal basis of a permutation module $W$. Its dimension counts distinct supported tables, which is at most the number of occupied levels. On the span of all projections of these vectors onto answer spaces, the companions form a genuine unitary representation and the projections split that span into 64 equivalent-sized fibers. This reduction also works if the original companions were given only for generating moves.

Write $U$ for one fiber, viewed as an $H^2$-module. The split span is the representation induced from $U$. Indeed choose a control carrying the base answer to each other answer to identify the fibers, exactly as in the single-direction construction. Therefore $W$ must embed in this induced representation. A lower bound on $\dim U$ gives 64 times that bound on the entire detector dimension.

We use the standard [character orthogonality and induction identities](https://arxiv.org/pdf/0901.0827#page=37) for finite groups over the complex numbers, particularly [Frobenius reciprocity](https://arxiv.org/pdf/0901.0827#page=56). In this setting, intertwiners into the induced space correspond to intertwiners into the base fiber for the stabilizer. Project onto that fiber in one direction. In the other, translate an intertwiner to all fibers using the chosen controls. In a permutation module on an orbit with stabilizer $K$, the multiplicity of an irreducible is the dimension of its $K$-fixed space, obtained by averaging its character over $K$.

## Which characters are needed

Write $1,\delta$ for the trivial and determinant square-class characters, $S$ for the point representation with the constants removed and $T=\delta S$. The balanced sign vectors on eight positions have two orbits of sizes 28 and 42. Each is closed under complement. The permutation representations split into even and odd parts $V_n^+,V_n^-$ for this involution. Define the remaining characters by
```math
 E=V_{28}^+-1-\delta,\qquad
 Y=V_{42}^+-1-E,\qquad
 F=V_{42}^- -S-Y .
```
The check uses half the sum or difference of the fixed and complemented counts to evaluate the even and odd characters. It also checks $V_{28}^-=S+T$. The permutation sign used for $\delta$ agrees with determinant square class. Both characters take values $+1,-1,+1$ on the [three generating moves](orbit448.md#testing-the-moves).

The seven characters $1,\delta,E,F,Y,S,T$ are pairwise orthogonal with dimensions $1,1,12,6,8,7,7$. All have norm squared one except $E$, with norm squared two. In detail $1,\delta$ occur once in $V_{28}^+$, so $E$ is genuine and consists of two inequivalent irreducibles. The virtual characters $Y,F$ have norm one and positive degree, so are genuine irreducibles too. Orthogonality consequently separates all these constituents.

Let $A,B$ be the restrictions of $1,\delta$ to $H$. Write $D$ for the six-dimensional representation in the [single-direction proof](fullpointer.md), and $J$ for an order-three character of the multiplier group. The restrictions are
```math
 S|_H=A+D,\quad T|_H=B+D,\quad E|_H=2D,\quad
 F|_H=D,\quad Y|_H=D+J+\bar J .
```
These identities are tested at all 42 affine maps. Each irreducible in $E$ must therefore restrict to one $D$.

## Computing a lower bound for any support

Consider a subset of supported orbits. Each forces its own permutation module into the induced space. For each pair of characters from $1,\delta,E,F,Y$ take the product on the two group factors, average over each table stabilizer and sum over this subset. Divide by two for each occurrence of $E$ and round the result up. This is a necessary multiplicity bound because all constituents grouped in this average have identical restrictions, hence identical available multiplicities. We temporarily ignore the requirements from $S,T$.

Aggregate $E,F$ by taking the maximum of the resulting demands whenever either can occur. This gives a four by four table of demands, with indices $1,\delta,\text{six},Y$. The possible matching factors in $U$ are respectively $A,B,D,\{D,J,\bar J\}$. Count $J,\bar J$ together as a single category of lines. The other one-dimensional characters of $H$ cannot help these demands.

For the first three indices on both sides the required copies are direct lower bounds. Put in exactly those copies for this relaxed problem. Fill the last column and row using additional lines only for deficits left by the copies involving $D$. Finally fill any remaining deficit at $(Y,Y)$ with pairs of lines. This procedure minimizes the dimension for these necessary tests.

* An extra $D$ opposite a specified line can be replaced by a cubic line on the same side if the six-dimensional demand is already met. This costs one in place of six per fixed line.
* An extra $D\otimes D$ beyond the six by six demand can be replaced by $D\otimes J$ and $J\otimes D$. These meet both cross demands and contribute twice to $(Y,Y)$, costing 12 in place of 36. Beyond a cross demand another such cross pair can in turn be replaced by a pair of lines.

Thus any excess over the stated greedy counts can be removed or replaced without increasing cost. Additional orbit requirements can only raise the minimum.

## Why a small search suffices

For a sign table let $R,C$ be the mean squared row and column averages. By the pair moment $-1/63$, each has expectation
```math
 \frac{8-56/63}{64}=\frac19 .
```
Consequently some supported orbit has $R+C\le2/9$. There must also be an orbit with positive $R$ and one with positive $C$. These three choices may coincide. Each subset so obtained gives both an occupied lower bound by summing distinct orbit sizes and a dimension lower bound by the preceding test.

If there are at least 4,224 distinct tables then the final row of the tradeoff table already gives the required lower bound. Otherwise it suffices to enumerate the orbits below 4,224. Nine have the required small sum. Selecting the three witnesses, removing duplicates and keeping union size below 4,224 gives 5,163 sets to test. Some of these need not arise from a valid distribution. Including them only weakens the test. Sorting the resulting pairs by occupied count and retaining each strict decrease in required rank gives the six rows above. The construction below shows that none can be improved.

## Enumerating every small table orbit

The [finite check](check_tradeoff.py) gives **113** orbits of balanced sign tables under $G^2$ of size strictly below 4224. Here is a completeness argument. The table stabilizer has order at least 28, since $336^2/4224>26$ and 27 does not divide $336^2$.

Partition rows by identical strings and do likewise for columns. There are 4140 set partitions of eight positions, giving 47 orbits under $G$. For each representative $s$, let $H_s$ be the permutations of the classes induced by elements of $G$ preserving the partition, and let $k_s$ count elements fixing every class setwise. Take representatives $s,t$ for the row and column partitions independently. The reduced table $B$ on their classes has distinct rows and distinct columns.

The stabilizer order is
```math
 k_s k_t\,\big|\operatorname{Stab}_{H_s\times H_t}(B)\big|
 \quad\text{and divides}\quad
 k_s k_t\gcd(|H_s|,|H_t|).
```
Indeed every stabilizer of the reduced table lifts with exactly $k_s k_t$ choices. Each projection of that reduced stabilizer is injective because the strings on the opposite side are distinct.

When both partitions are discrete, the stabilizer thus projects injectively into each copy of $G$. Among divisors of 336 at least 28, only 48 is prime to seven. The [matching argument](orbit448.md#why-fewer-cannot-work) excludes subgroups of order 48. An element of order seven therefore acts by a seven-cycle on each side, fixing exactly one cell. The number of positive cells must be zero or one modulo seven. This contradicts $32\equiv4\pmod7$.

For the remaining pairs, write $a,b$ for their class counts in increasing order, allowing transposition. Distinct columns require $b\le 2^a$. The check applies this test and the stabilizer bound before enumerating signs. Every surviving pair has $a,b\le4$. Enumerate ordered distinct columns, discard repeated rows and require 32 positive cells after expanding the classes. Within a fixed pair of partitions equivalence is precisely the action of $H_s\times H_t$, so retain the least representative of each reduced orbit. Apply the exact stabilizer formula and restore both orientations for unequal class counts. Equal counts already include every ordered partition pair. This also checks that the 448 occupied list construction is unique at that support size. The orbit with $R+C\le2/9$ must have size 392 and the remaining 56 lists must supply both one-index orbits of size 28.

## Reaching all six bounds

Write $a,b$ for the sizes of the one-index orbits, and $c,d$ for the sizes of the two factors in the product orbit, always in row then column order. Give these three orbits total probabilities $1/9,1/9,7/9$, uniform within each. They have the required moments by the [same computation](orbit448.md) for either choice of balanced orbit. Complementing both product factors is the only duplication, so the occupied count is $a+b+cd/2$.

Let $A,B,D,J$ be the trivial, determinant, six-dimensional and order-three multiplier representations of $H$, respectively. More explicitly $J$ takes the affine map of slope $3^j$ to $e^{2\pi \mathrm i j/3}$. Write $AB$ for the external tensor product, with the first factor acting on rows. Use the following representation on each answer fiber.
```math
 3AA+2AD+2DA+DD+xAB+yBA+z(BB+BD)+wDB+jJJ.
```
Here addition denotes direct sum.

| Occupied | Rank | $(a,b,c,d)$ | $(x,y,z,w,j)$ |
|---:|---:|---|---|
| 448 | 80 | $(28,28,28,28)$ | $(2,2,1,1,0)$ |
| 462 | 79 | $(28,42,28,28)$ | $(1,2,1,1,0)$ |
| 476 | 78 | $(42,42,28,28)$ | $(1,1,1,1,0)$ |
| 644 | 72 | $(28,28,42,28)$ | $(2,1,0,1,0)$ |
| 658 | 71 | $(28,42,42,28)$ | $(1,1,0,1,0)$ |
| 938 | 66 | $(28,28,42,42)$ | $(1,1,0,0,1)$ |

Write $V_n^+$ and $V_n^-$ for the list representations even and odd under complementation, and $V_n$ for their sum. The occupied representation is
```math
 V_a\otimes1+1\otimes V_b+V_c^+\otimes V_d^++V_c^-\otimes V_d^-,
```
since functions on product lists are invariant under simultaneous complementation. In inducing the fiber to the full group, replace each factor by its induced representation. In the notation $S$ for the seven-dimensional point complement, $T=\delta S$, $E$ for the two six-dimensional summands together, $F$ for the third, and $Y$ for the degree-eight representation common to the two 42-list parts, the following constituents are available.
```math
 A\to 1+S,\qquad B\to\delta+T,\qquad D\to S+T+E+F+Y,\qquad J\to Y.
```
Substitution gives at least every required multiplicity in each row. This proves existence of an equivariant isometric embedding. The prescribed orthonormal vectors for the 64 answers must land on the canonical lines in one copy induced from $AA$. Their span is a point permutation module. Map their images to those lines by an equivariant isometry. It extends to a commuting unitary on the full space, since the two orthogonal complements have identical characters. This adjustment preserves covariance. Transport the diagonal phase motion to the embedded occupied space and extend by identity, choosing distinct new energies on the orthogonal complement. The prepared trajectories remain in the designated point module.
