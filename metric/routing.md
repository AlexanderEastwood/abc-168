# Does the minimum shared tensor select how a signal travels?

**No. Even the entire array, with its labels fixed, admits every permutation of the independent slots.** In the model below these are the only ways an update can move information between slots. They can transfer a localized change to a distant site in one tick, hold it fixed or route it to a neighbor. The update cannot spread that change to several sites.

## The experiment

Use $n\ge1$ [independently controlled records](cost.md). Their minimum summary is $Q=X^n$, where $X$ is the eight directions of the projective line over $\mathbb F_7$. Write the [arithmetic permutations](densehopf.md) in slope coordinates as
```math
 A(t)=t+2,\qquad S(t)=1/t,\qquad D(t)=-t,\qquad B=AS,\quad C=ASD.
```
Use the usual conventions at zero and infinity. Write $G=\langle A,S,D\rangle$ on $X$ and $H=G^n$ acting on $Q$ by independent slots. A hat denotes the same operation applied to every slot. Keep the original array
```math
 T=\sum_{q\in Q} e_{\widehat A q}\otimes e_{\widehat B q}\otimes e_{\widehat C q}.
```

Consider an extra reversible tick, a permutation $F$ of $Q$. We require two conditions.

1. $F H F^{-1}=H$. A change of time preserves the set of independently available control permutations. It can change which control has which address.
2. $(P_F\otimes P_F\otimes P_F)T=T$ for $P_F e_q=e_{Fq}$. The same update at each of the three stations leaves the tensor exactly unchanged.

Both are assumptions about dynamics. The slot count is distinct from the three stations used to price the common index. The tick has no assumed physical duration.

## Classification

Put $K=\{1,S,D,SD\}$. The ticks are precisely
```math
 (A K A^{-1})^n\rtimes \mathfrak S_n .
```
Thus the slots can be permuted arbitrarily, then each output slot may use one of four local permutations. If the tick must also commute with $\widehat A$, only the slot permutations remain. If every addressed control must commute with the tick, it must be the identity.

**Recovering the slots from the group.** The group $G$ is $\mathrm{PGL}_2(\mathbb F_7)$. Powers of $A$ give every translation, conjugating by $S$ gives the opposite shears, and together these generate the determinant-one image by row reduction. Since $-1$ is nonsquare, $D$ gives the other determinant class.

A nonidentity element fixes at most two directions, since a nonscalar linear map on a two-dimensional space has at most two eigenlines. Hence the largest fixed fraction of a nonidentity element of $H$ is $1/4$. Equality holds exactly for one active slot with two fixed directions.

Join two such maximizing elements by an edge if they fail to commute. Elements on different slots commute. Within one slot the graph is connected. The two maps $t\mapsto2t$ and $t\mapsto2t+1$ are adjacent. An element commuting with both preserves their respective fixed pairs $\{0,\infty\}$ and $\{-1,\infty\}$. It would fix three points, forcing identity. Every maximizing element in that slot is therefore adjacent to at least one of the two. These vertices generate the entire slot group. Indeed the two displayed maps generate the translations by taking the second times the inverse of the first and its powers. Both $S$ and $D$ are also vertices.

Conjugation by $F$ preserves the fixed fractions and edges. It permutes these connected components and hence permutes the slot groups. After removing that permutation, $F$ normalizes each factor separately. Varying input $i$ can then change only output $i$, because a factor orbit is exactly a line along one coordinate. It follows that each output is a function of its own input alone. These functions are bijections normalizing $G$.

**No extra local normalizers.** A permutation normalizing $G$ can be composed with a projective map to fix $\infty,0,1$ because projective maps are transitive on ordered triples of distinct points. For example send the first two lines to coordinate axes, then rescale the axes to send the third to slope one. This adjusted permutation normalizes the stabilizer of infinity, the affine group. Its elements of order seven are precisely nontrivial translations. Indeed a multiplier other than one gives a fixed finite point and becomes multiplication about that point. The adjusted permutation thus conjugates translation by one to a translation. Since it fixes zero and one this translation is by one. It now fixes the entire finite orbit of zero and is identity. Every original local bijection belongs to $G$.

**What the tensor sees.** Reindex its first leg by $p=\widehat A q$. Its support is the graph of the two simultaneous maps induced by $BA^{-1}=ASA^{-1}$ and $CA^{-1}=ASDA^{-1}$. Equality of the arrays means precisely that $F$ commutes with both maps. Slot permutations do so. For each remaining local bijection $f$ the condition says $A^{-1}fA$ commutes with both $S$ and $D$. A projective map commuting with $D$ preserves $\{0,\infty\}$, so has form $t\mapsto c t$ or $t\mapsto c/t$. Commuting with $S$ gives $c^2=1$. This proves the classification in both directions.

Commuting also with $\widehat A$ forces each $f$ to commute with $A,S,D$. A permutation commuting with $A$ fixes infinity, its unique fixed point. Commuting with $S$ then fixes zero, and the $A$ orbit of zero contains all finite points. Thus each $f$ is the identity. Finally an address permutation that commutes with every individual control fixes all addresses.

## Counterexample with a fixed clock and fixed labels

Place four labeled slots on a ring. The identity tick and the one-step cyclic shift both commute with all three simultaneous updates. Start with all slots at zero and change slot zero to one. The identity keeps the difference at zero forever. Under the shift the difference visits slots 1, 2, 3 and 0 in order. The two updates have different periods, so even a fixed relabeling cannot conjugate them. Each preserves the array itself. These two ticks also work on the full records with the [spinor correction](spinlift.md) by permuting whole record and spinor factors together, transporting each requested operation to the corresponding address.

The [ATG shared-index cost](cost.md#2-where-atg-enters) is exactly $9n/2$, here 18, for either choice at unit station distances. This prices the shared tensor. It does not price executing a tick or sending data between the slots. In a ring of arbitrary size all cyclic shifts are translation invariant. Even if one adds the requirement of motion by at most one edge per tick for rings of size at least four, shifts by zero and both unit directions remain possible. Each allowed tick carries a one-slot difference to exactly one output slot. Obtaining a widening region of influence from a single change requires relaxing the control symmetry, enlarging the state or changing the update model.

[Exact checks](check_routing.py) · [Output](routing_results.txt)

## Where the restriction on spreading comes from

Drop normalization of the independently addressed controls, keeping exact tensor preservation and commutation with all simultaneous $A,B,C$. On three slots swap entries two and three precisely when the first equals either of them. This is an involution since swapping preserves the condition. It commutes with every simultaneous permutation because it tests only equality. In particular the original array is preserved by reindexing the common input. Yet inputs $(0,0,1)$ and $(2,0,1)$ go to $(0,1,0)$ and $(2,0,1)$. One changed slot affects all three outputs.

Three slots are minimal for this behavior under simultaneous control symmetry. On two slots the diagonal group action has two orbits, the eight identical pairs and the 56 distinct ordered pairs. Any equivariant bijection preserves each by size. The stabilizer of one direction fixes only that direction. The joint stabilizer of two distinct directions fixes only those two, since the group acts transitively on ordered triples of distinct points. Hence the diagonal is fixed pointwise and the distinct pairs are either all fixed or all swapped. Neither tick can spread a one-slot difference.
