# Fourteen slots are necessary and sufficient under global control

Assume that the all-ones word belongs to the incidence code on **all active types**. This holds in particular if one physical control reaches every slot. Use the canonical sign realization and the [exact lift theorem](lifts.md). Compare different [minimum selections](overlap.md) on the **same device**.

Let $I$ consist of exactly the nonempty incidence types occurring on the device. A selection $J$ must be a subset of $I$, with at most one designated direction for each retained type. The cost is minimized over those selections by [the overlap theorem](overlap.md). A route is the induced permutation of the retained addresses. We test equality of permutation groups after relabeling the addresses, allowing changes of names only. The [extension without global control](unrestricted.md) keeps the same minimum device size for inequivalent actions.

**Claim.** With at most thirteen physical slots, any two minimum selections have isomorphic lifted address permutation actions after relabeling. Whenever there are several minima, each lifted action is the full symmetric group on four addresses, with at most one additional fixed address. In every such tie the longest possible cycle has length four. The [fourteen-slot example](lifts.md#fourteen-slots-where-the-difference-survives-lifting) separates the lengths four and three. Thus fourteen is sharp for this question.

This assumes global control on the entire incidence code. Asking only for a simultaneous station operation on the selected summary would be weaker. The claim concerns address permutations for the specified realization and does not classify all unitaries or arbitrary sign prescriptions.

## Binary relations

Let $r$ count distinct active types, $n_v$ be their multiplicities, $P$ the set with odd multiplicity and $e=r-|P|$. Then $r+e\le13$. Work over $\mathbb F_2$. The feasible sets are exactly $P\triangle H$ for relations
```math
 H\subseteq I,\qquad \sum_{v\in H}vv^{\mathsf T}=0.
```
Here $\triangle$ denotes symmetric difference. The global word makes all columns lie in an affine hyperplane $\ell(v)=1$. In particular, linear maps of their span preserving the columns are precisely affine permutations of that point set induced by affine bijections of its affine span. Indeed the extra coordinate $\ell=1$ homogenizes affine combinations. Such permutations preserve the full incidence code.

A nonempty relation of size $w$ has even size by evaluating on $\ell$ twice. Its column matrix has row space orthogonal to itself, so its rank $d$ satisfies $d\le w/2$. Its distinct columns lie in an affine space of dimension $d-1$, hence $w\le2^{d-1}$. This excludes $w=2,4,6$. At $w=8$ equality forces a full affine three-dimensional cube.

The relation space has dimension at most two. Otherwise choose a three-dimensional subspace. Its seven nonzero words contribute at least $7\cdot8=56$ appearances of coordinates. Each of the at most thirteen coordinates appears either zero or four times, giving at most 52.

## One independent relation

For a tie between $P$ and $P\triangle H$, exactly half of $H$ lies in $P$. Hence $e\ge w/2$ and $w\le r\le 13-w/2$. This forces $w=8$ and $r=8$ or $9$. The four points of $H$ in $P$ occur once each, the other four twice each. These already use twelve slots. An extra point, if present, occurs once outside the affine cube, so every affine symmetry of the cube extends while fixing it.

Write $A=P\cap H$. Every four-subset of a binary affine cube has a translate equal to its complement. Indeed at most six nonzero differences occur among its six pairs. Choose one of the seven nonzero vectors that does not occur. Translation by it gives two disjoint four-subsets. The translation interchanges the two colors on the cube. The subgroup preserving the colors is therefore conjugated to itself. Every incidence-code permutation preserves $H$ since it is the unique nonempty relation, and hence fixes the possible extra point. The multiplicity-preserving group fixes both selections setwise. The translation conjugates its two restricted actions, though the translation itself need not be a physical lift.

In fact any permutation of the four points in either half extends. A four-subset of the cube either spans an affine plane or is an affine basis of the cube. In the plane case every permutation is affine since three of the points form a basis and their sum is the fourth. Extend to the cube by fixing one point outside the plane. In the basis case use the unique affine extension. These maps preserve the chosen half and hence the two colors.

## Two independent relations

The three nonzero relations have combined size twice the size of their union, hence at most 26. At least two have size eight. The corresponding affine cubes meet in at least three points. Their intersection is a proper affine subspace of each, so has exactly four points. Thus the union has twelve points and all three relations have size eight.

These cubes meet in a plane of direction $W$. In their common four-dimensional affine span their union consists of three of the four parallel planes with direction $W$. Each relation consists of two of those three planes. There is room either for one extra point or for one doubled point, but not both.

If a point is doubled, the corresponding type is the only one omitted by $P$. Only one relation avoids this point. Toggling that relation leaves three points, while toggling either other relation leaves five and leaving $P$ unchanged gives eleven. The optimum is unique.

Otherwise all multiplicities are one and the three minima each retain one plane plus the possible extra point. Choose the origin in the missing plane. In coordinates $W\times\mathbb F_2^2$ the three planes have the three nonzero labels. The group $\mathrm{GL}_2(\mathbb F_2)$ acting on labels permutes them transitively while fixing every point of the missing plane. An extra point there is fixed, and if it is outside the common span we extend each affine transformation by fixing it. Hence the full multiplicity-preserving code group carries any minimum to either other one. Conjugation carries their setwise stabilizers and hence the lifted address actions to one another.

Every permutation of a selected plane also extends while preserving each plane and fixing the extra point. If the extra point is in the missing plane, choose it as origin. The maps
```math
 (w,y)\longmapsto (Lw+By,y)
```
with $L$ invertible on $W$ and $B$ linear from the label space to $W$ induce every affine map of a particular nonzero plane label, hence all 24 permutations. An extra point outside the union is fixed by every code permutation because the union of relation supports is invariant.

With no nonzero relation there is just one selection. This exhausts the possibilities. The [finite checks](check_minimal.py) illustrate each case and verify the fourteen-slot separation. [Results](minimal_results.txt).
