# One direction needs 64 total detector dimensions

[Exact checks](check_fullpointer.py) · [Output](fullpointer_results.txt) · [Occupied energies](orbit448.md)

For one direction with eight possible answers, use the [control-covariant model](orbit448.md) at the free minimum. Count the entire finite complex pointer space, including levels with zero blank amplitude. The sharp minimum is **64 dimensions**, attainable with **28 occupied energies**. The readout consists of eight orthogonal projectors summing to the identity and permuted by the controls. They can mix energies. The motion conserves additive energy throughout, the detector spectrum is simple and the control transformations themselves may change the detector energy.

The arithmetic symmetry here is $G=\mathrm{PGL}_2(\mathbb F_7)$ acting on eight points. Its order is 336. Write $H$ for the stabilizer of infinity, the affine group on seven points, and $N$ for the translations in $H$.

For [two addresses](tradeoff.md) the smallest total detector needs more occupied levels than the smallest initial support. [Energy-preserving controls](energyblocks.md) lead to a different optimization.

## Why arbitrary choices of companion give a group action where needed

Let $b_x$ be the blank projected onto all occupied energies with sign list $x$. For a control acting by $g$, the [compression argument](orbit448.md) shows that projecting $V_g b_x$ back to the occupied energies gives $b_{gx}$. Indeed no other list can contribute to that component of the fixed blank. These two blank components have equal norm, so no part can leak out and $V_g b_x=b_{gx}$ exactly.

Write $Q_i$ for the answer projectors. On the span of all $Q_i b_x$ the companions act by sending this spanning family to $Q_{gi} b_{gx}$. This gives an honest unitary representation, even if different words realizing $g$ act differently elsewhere. Restrict attention to this span. It contains every $b_x$ by summing over answers. Its dimension is eight times that of the answer space $F$ at infinity, by transitivity.

The span $W$ of the normalized $b_x$ is a permutation module on the supported lists. If both orbits occur, its dimension is already 70. Otherwise its dimension is 28 or 42. In either case it contains the point permutation module $P$ spanned by the eight orthonormal vectors $a_i=\sqrt8 Q_i b$, since the [minimizing arc formula](arcparity.md) puts each $a_i$ in $W$.

## Lower bound

The only irreducible complex representation of $H$ with nontrivial translation action is a six-dimensional representation $D$. To see this, split a unitary representation by the seven characters of the cyclic translation group. Multiplication by a generator of the six field units cycles the six nontrivial characters freely. A vector in one such character space and its five translates under this multiplier span a copy of $D$. Each copy is irreducible since any invariant subspace splits into translation characters and the six lines are permuted transitively. Orthogonal complements give the full decomposition away from the $N$-fixed part.

Here are the small counts used below. For a permutation module, the dimension of the fixed space is the average number of fixed objects. The dimension of the commuting endomorphism space is the average square of the fixed count, by applying the same argument to ordered pairs.

| $\dim W$ | $\dim W^N$ | $\dim W^H$ | $\dim\operatorname{End}_G(W)$ |
|---|---|---|---|
| 28 | 4 | 2 | 6 |
| 42 | 6 | 2 | 9 |

If $N$ acts trivially on $F$, projection of $W\ominus P$ to $F$ factors through its $N$-average. Since $\dim P^N=2$, the projection has rank at most 2 or 4, respectively. The same holds at each answer by conjugation. The eight projections together are injective, yet their ranks sum to at most 16 or 32 against dimensions 20 or 34. Thus $F$ must contain $D$. It also contains an $H$-fixed vector $a_\infty$.

For 28 lists the determinant square-class character $\delta$ occurs in $W$, as checked below. Its restriction to $H$ is nontrivial and trivial on $N$. Its line projects nontrivially onto $F$, since the projection norms are equal at all eight answers. This gives $\dim F\ge 6+1+1=8$.

For 42 lists suppose $\dim F\le7$. Then $F$ is a trivial line plus $D$. Projecting an endomorphism of $W$ to $F$ gives an injection of $\operatorname{End}_G(W)$ into $\operatorname{Hom}_H(W,F)$ since the other projections are determined by equivariance. But the latter dimension is
```math
 \dim W^H+\frac{\dim W-\dim W^N}{6}=2+6=8,
```
less than nine. This proves the lower bound in all cases.

## Construction at 64

Use the uniform 28-list orbit and the diagonal phase motion from the [occupied-level construction](orbit448.md). Write $p,w$ for the fixed counts on points and lists, and $q=\delta p$. For real characters use the normalized product average as inner product. This counts intertwining dimensions by averaging on the space of linear maps. Direct enumeration gives
```math
 \langle p,p\rangle=\langle q,q\rangle=2,\quad
 \langle p,q\rangle=0,\qquad
 \langle w,1\rangle=\langle w,\delta\rangle=1,\quad
 \langle w,p\rangle=\langle w,q\rangle=2.
```
Since $P$ has one trivial line, its complement is irreducible by the first equality. The same argument applies after twisting by $\delta$. The two modules are disjoint and both occur in $W$. We obtain
```math
 W=P\oplus(\delta\otimes P)\oplus R,\qquad
 \dim R=12,\quad \dim R^N=0,\quad
 \dim\operatorname{End}_G(R)=2 .
```
Thus $R$ consists of two inequivalent irreducibles with multiplicity one each.

Build eight fibers over the points, each a copy of $F=1\oplus\delta|_H\oplus D$. Choose $s_i\in G$ taking infinity to $i$, with $s_\infty=1$. Map fiber $i$ to fiber $gi$ by the action of $s_{gi}^{-1}g s_i\in H$. Composition gives the group law. The first lines carry $P$ and we identify $a_i$ with the unit vector of the first line of fiber $i$. The second lines carry $\delta\otimes P$ after rescaling the basis vectors by $\delta(s_i)$.

Each irreducible summand $S$ of $R$ admits a nonzero $H$-map $L:S\to D$ since $S^N=0$. Consequently
```math
 v\longmapsto \big(L(s_i^{-1}v)\big)_i
```
embeds $S$ equivariantly in the six-dimensional parts of the fibers. The kernel is zero by irreducibility. The two images are orthogonal by inequivalence and each map can be scaled to an isometry by Schur's lemma. This embeds the entire occupied space $W$.

Use fiber projections as the readout. Retain the original distinct energies on $W$, give its orthogonal complement 36 new distinct energies and extend the coupling by identity there. The added directions are unoccupied. The prepared trajectories stay in $P$, so the extra directions do not alter the calibration or motion cost. The full motion and readout transform as required. This counts space in a specified detector model and gives no law selecting that model.
