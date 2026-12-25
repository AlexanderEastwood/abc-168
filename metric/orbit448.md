# What do control symmetries cost the detector?

[Exact checks](check_orbit448.py) · [Output](orbit448_results.txt) · [Motion and conservation](arcparity.md)

At the free minimum a detector for **one direction modulo seven** needs [14 occupied energy levels](levels.md) without a control constraint. If the entire measurement must respect the A, B and C moves on both data and apparatus, the minimum rises to **28 occupied levels**. For two independently controlled directions the corresponding number is **448**. The proof permits additional unoccupied levels. These numbers concern one energy model and a freely mixing readout.

**Counting all levels.** With projective readout the smallest full detector has [64 dimensions for one direction](fullpointer.md). For two directions, [the exact tradeoff](tradeoff.md) runs from 448 occupied in 5,120 dimensions to 938 occupied in 4,224 dimensions. If the controls must preserve detector energy too, [allowing degeneracy](energyblocks.md) changes both the bounds and the constructions.

## From symmetries to sign orbits

Use the [many-answer experiment](multiread.md) with $m$ labels, $0\le\epsilon<1-1/m$, equal priors, a pure blank $b$, simple detector energies and conservation throughout. Impose covariance of the **whole joint motion**. Each data control $R_g$ carries branch $i$ to branch $g i$. It has a companion pointer unitary $V_g$ fixing the blank and permuting the answer spaces accordingly. Require $U(t)$ to commute with $R_g\otimes V_g$. The pointer transformations need not preserve the detector energy, and the readout may mix energies. Assume the data energy commutes with all the data labels.

At the free minimum each occupied detector energy $e$ has a balanced sign list $x(e)$. With $u$ the common angle along the minimizing arcs, for every $z$ in data branch $i$,
```math
 U(t)(z\otimes |e\rangle)=
 e^{\mathrm i x_i(e)u}z\otimes |e\rangle .
```
Indeed first take a data energy eigenvector and project the prepared motion onto the corresponding total energy. Different pointer energies of that input have distinct total energies, so the prepared formula determines each occupied component separately. Linearity gives the formula on the entire branch.

Let $W$ be the span of occupied energies. Compress $V_g$ to $W$. The preceding formula and covariance imply that a nonzero matrix entry from $e$ to $f$ requires $x_{g i}(f)=x_i(e)$ for every $i$. This follows by projecting the intertwining identity onto occupied output states, which are eigenvectors of the motion. No invariance of $W$ under $V_g$ is needed. Since the compression is contractive and fixes the blank, the total blank weight at the permuted list is at most the weight at the original list. Applying the same argument to the inverse gives equality.

Conversely any invariant distribution on balanced sign lists with mean zero and pair products averaging $-1/(m-1)$ works. Use one distinct energy per occupied list with positive blank amplitudes equal to the square roots of the weights. Permuting lists implements the companion action. Use the diagonal phases above as the complete coupling. The optimal pointer vectors $a_i$ of the [parity proof](arcparity.md) transform by permutation.

To ensure the entire readout transforms correctly write $A$ for the span of the orthonormal vectors $a_i$ and $C=W\ominus A$. Enlarge $W$ to $A\oplus(\mathbb C^m\otimes C)$ by embedding $C$ via the uniform label vector tensored with $C$. The group acts by label permutations on the first tensor factor and by its original restriction on $C$. Assign $\mathbb Ca_i\oplus(|i\rangle\otimes C)$ to answer $i$. Keep the old energies on $W$, choose distinct new energies off $W$, and extend the coupling by identity on the new subspace. Every prepared pointer trajectory lies in $A$, so the added terms in the answer projectors have zero probability throughout. These added levels are unoccupied. The theorem counts occupied levels only.

If every companion also had to preserve detector energy, simple spectrum and invariance of the blank would force each companion to fix every occupied energy vector. The signs would then be constant across a transitive label set, contradicting balance.

## One and two independently controlled addresses

Use the [direction action](jointticks.md#classifying-the-ticks) at one or two independently controlled addresses. Let $G=\mathrm{PGL}_2(\mathbb F_7)$ on eight points. Each orbit of four-subsets has size 28 or 42 and is closed under complements, as checked by enumerating the matrices. Hence a covariant single label needs at least 28 occupied levels. Uniform weights on the smaller orbit suffice. Transitivity gives zero means by balance, and transitivity on ordered distinct pairs gives pair moment $-1/7$ by squaring the sign sum.

This also covers two distinct nonempty types retained in the [joint control model](jointticks.md#classifying-the-ticks). Two distinct nonzero binary incidence columns have rank two. Thus the determinant parity code projects onto all four possibilities on this pair. For more than two types additional relations can occur.

For two addresses the group is $G\times G$, acting by independent row and column permutations. Take a uniform row sign vector from the smaller orbit, repeated across columns, or the analogous column vector, or the product of two independent such vectors. Give these three choices probabilities $1/9,1/9,7/9$. The orbit sizes are $28,28,392$, since simultaneous negation is the only duplication for a product. All means vanish. If a pair shares one index, the pair moment is $(1-1/7-7/7)/9=-1/63$. If neither index agrees, it is $(-2/7+7/49)/9=-1/63$. This proves sufficiency of 448.

## Why fewer cannot work

Write $R,C$ for the average squared row mean and the average squared column mean of a sign table. Both have expectation $1/9$ by the required pair moment. Some supported table therefore has $R+C\le2/9$. A table with six or more identical rows has $C\ge1/4$, so this table has no such multiplicity in either direction.

The orbit size of a table is the product of its row-only orbit size and the index in $G$ of the projection of its stabilizer to the column group. This follows by counting the kernel of that projection. The projected subgroup must preserve the multiset of rows. For three or more distinct rows, the row-only orbit has size at least 56. The check enumerates all 4140 partitions of eight positions by equality of the row strings, keeping the different strings distinguished.

Suppose the total support is smaller than 448. In that case three or more distinct rows would give a projected subgroup of index at most seven. Such a subgroup contains $\mathrm{PSL}_2(\mathbb F_7)$. For index below seven all order-seven elements act trivially on cosets, and the upper and lower shears generate this determinant-one image by elimination. An index-seven subgroup would have order 48. It must be transitive, since every nonempty proper subset has orbit of size at least eight. Its stabilizer of infinity has order six in the affine group of the line. The multiplier map is injective on it since its kernel consists of translations, so it is cyclic and fixes precisely one other point. The two stabilizers are equal by cardinality. Pairing points of equal stabilizer now gives an invariant perfect matching. The check of all 105 matchings gives orbit sizes at least fourteen, impossible at index seven.

For the determinant-one subgroup the only nonconstant row strings with orbit size at most eight have one exceptional sign, and these have orbit size exactly eight. A multiset of eight rows containing such an orbit cannot be balanced. Rows that are all constant give $R=1$. This excludes three or more distinct rows. One row type is also impossible for the chosen table since it gives $C=1$.

Two distinct rows must occur with multiplicities $3,5$ or $4,4$. Their number of agreements is even because the two positive counts satisfy $3x+5y=32$ or $x+y=8$, respectively. Any agreement contributes $1/8$ to $C$, so the rows must be complementary. For multiplicities $3,5$ both have four positive signs. The row-only orbit has size 56 and the corresponding unordered pair orbit is at least 14, too many. For multiplicities $4,4$, the bound on $R$ permits only three, four or five positive entries. With three or five the unordered complementary pair orbit has size 56. With four this size is 14 or 21. The row-only orbit has size 28 or 42. Consequently only two factors from the smaller balanced orbit can fit below 448. The factorization into a row sign vector times a column sign vector is unique up to simultaneous negation. Thus we get exactly the product orbit of size 392 already constructed.

This orbit has $R=C=0$. Any extra orbit depending on both indices has size at least 56. Indeed three or more row strings suffice. With two strings the row-only orbit has size at least eight and the projected subgroup preserves their unordered pair. That pair has orbit size at least eight because one nonconstant constituent already has orbit at least 28 unless it has a single exceptional sign. If all nonconstant constituents have a single exceptional sign, the set of exceptional positions has size one or two and orbit at least eight. The remaining possibility uses only one-index tables, and both orientations are required by the positive expectations of $R,C$, costing at least 28 levels each. This proves the lower bound of 448.

## Testing the moves

The [interactive guide](https://abc-168.awake-rose-7336.chatgpt.site/#levels) uses slopes $0,1,\ldots,6,\infty$ in this order. In the 14-list binary character construction the bit patterns of the numbers zero through seven label those positions. The three projective moves $t\mapsto t+2$, $t\mapsto 2+1/t$ and $t\mapsto 2-1/t$ send respectively two, zero and two of those lists back into the set. The other example is the 28-list orbit of the positive positions $3,5,6,\infty$. All three moves preserve it. The counts of surviving lists for the first design depend on the labeling. The lower bounds above allow every design.
