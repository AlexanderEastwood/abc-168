# Nonorthogonal quantum labels still need eight dimensions

Attach a unit vector up to complex phase to each of the 168 arithmetic records. Allow different records to have the same ray or to have arbitrary overlaps. Let $K$ be their complex span. Require a unitary on $K$ for each of $A,S,D$, taking every ray to its arithmetic update. Tensored with the prescribed [spinor operations](spinlift.md), these must satisfy all the integer triangle relations exactly.

**The minimum is $`\dim K=8`$. At equality the rays are exactly eight mutually orthogonal lines, one per direction modulo seven.** Neither perfect decoding of the directions nor orthogonality of the memory states was required. The statement is about pure labels, reversible updates and exact relations.

Use the rephased spin lifts $`\widetilde U,i\widetilde V,i\widetilde W`$ for $A,S,D$ respectively, absorbing inverse scalar phases on $K$. Write $U,V,W$ for their partners on $K$. The relations imply
```math
 V^2=W^2=I,\qquad WV=-VW,\qquad WUW^{-1}=U^{-1}.
```
In particular $V$ exchanges the two eigenspaces of $W$, so $`\dim K`$ is even and $`\mathrm{tr}W=0`$. The [single-record signed permutations](spinlift.md#2-a-joint-action-with-no-sign-ambiguity) on an orthonormal basis indexed by directions give the upper bound.

## 1. Separate the orthogonal components

Join two records if their rays have nonzero inner product. The connected components of this graph are permuted by every update, so they form a deterministic equivariant summary. If there is more than one component, [the shear argument](spinlift.md#3-minimality-among-summaries-of-the-168-states) shows that the component determines the direction modulo seven. There are at least eight components with mutually orthogonal nonzero spans. At dimension eight there is exactly one component per direction, each spanning just one line.

It remains to exclude a connected graph in dimension at most eight. In a connected graph any product of the memory operators fixing every arithmetic record is scalar. Indeed it fixes each ray, and eigenvectors of a unitary with different eigenvalues are orthogonal. The eigenvalue is therefore constant along every path, and the vectors span $K$. In particular two words with the same arithmetic permutation give operators differing by a scalar.

## 2. Count eigenvalues of the arithmetic shear

The pair update $A$ sends $(u,v)$ to $(u,2u+v)$, so $U^{49}$ is scalar. Conjugation by $W$ shows that this scalar equals its inverse. Replacing $U$ by $-U$ if needed preserves the displayed relations and gives $U^{49}=I$.

All records represented by unit multiples of $`e_2=(0,1)`$ modulo 49 are fixed by $A$ and $D$. On each corresponding ray the eigenvalue of $U$ equals its inverse by the $W$ relation, so it must be $1$ by the odd order.

Choose a word inducing $`H=\mathrm{diag}(2^{-1},2)`$ on pairs modulo 49, available by the [two shear argument](../arithmetic/README.md#all-branch-compatible-refinements-at-one-odd-prime). Let $J$ be its memory operator. Since $HAH^{-1}=A^4$ on pairs, $JUJ^{-1}$ is proportional to $U^4$. Both act as the identity on the ray of $`e_2`$ since $`H^{-1}e_2`$ is a unit multiple of $`e_2`$. Thus
```math
 JUJ^{-1}=U^4.
```

The ray assignment itself is a nonconstant equivariant summary. Constancy would put all vectors on one line, impossible by anticommutation. It therefore distinguishes the directions of $`e_1`$ and $`Ae_1`$. This proves $`U\ne I`$. Any nonidentity eigenvalue has order 7 or 49. Its powers with exponents $`\pm1,\pm4,\pm16`$ all occur by conjugation by $W,J$. These are six distinct residues modulo seven. Together with eigenvalue one we have at least seven dimensions, and evenness gives at least eight.

## 3. Equality forces orthogonality

In dimension eight no eigenvalue has order 49, since the powers with exponents $`\pm64`$ would add two more distinct values modulo 49. The six nonidentity seventh roots therefore occur with equal multiplicity one, leaving a two-dimensional $1$-eigenspace. The operator $W$ exchanges the other eigenspaces in inverse pairs, so its zero trace comes entirely from its restriction to this two-dimensional space. The restriction has one eigenline of each sign.

There are three records represented by unit multiples of $`e_2`$, corresponding to the three scales modulo seven up to sign. Each of their rays lies on one of those two eigenlines. The operator $J$ cycles the three records because multiplication by two has order three modulo seven. Thus their rays all agree. The same follows for multiples of $`e_1`$ by applying $V$, and their common ray is orthogonal to the first since $V$ reverses the $W$ eigenvalue.

Any two records of different directions modulo seven admit representative columns $x,y$ modulo 49 with unit determinant $`d=\det(x,y)`$. The matrix with columns $x,d^{-1}y$ has determinant one and takes $`e_1,d e_2`$ respectively to $x,y$. A common unitary realizes this arithmetic permutation, proving the two record rays orthogonal. Consequently the graph is disconnected, contrary to the assumption in section 2. This proves the equality claim and gives $`\dim K\ge10`$ whenever the graph is connected.

## 4. Independent slots

Now label every tuple of $n$ records by one pure ray, with no assumption that the encoding is a tensor product. Every slot can be updated separately. Require the joint operations to represent the direct product of the $n$ integer triangle groups exactly, including commutation between distinct slots. The prescribed spinors on different slots already commute, so the corresponding memory operators commute as well.

**The minimum dimension is $8^n$. At equality the rays are an orthogonal basis of lines indexed by the tuple of directions modulo seven.** Tensoring the signed permutations achieves the bound.

We prove both conclusions by induction. Use the results above for one slot. Put $m=8^{n-1}$. A useful observation is that **every nonzero subspace invariant under the operations in slots $`2,\ldots,n`$ has dimension at least $m$**. Indeed its orthogonal projection commutes with those unitaries. Choose any label having nonzero projection, fix its first record and vary the remaining records. By transitivity all projections have the same nonzero norm. After normalization their rays and the restrictions to their span satisfy the problem on $n-1$ slots. This proves the observation by induction.

### A connected graph

Repeat section 2 for the first slot, with $U,V,W,J$ its operators alone. Connectivity still makes every word fixing all records scalar. The ray summary distinguishes first directions. Otherwise the [independent shear argument](cost.md) would make it ignore that entire slot. In that event $V,W$ would preserve each label ray, contradicting anticommutation on that line.

Each nonidentity eigenspace of $U$ is invariant under the remaining slots and hence has dimension at least $m$. There are at least six. On $`\ker(U-I)`$ the two signs of $W$ have equal positive multiplicities since $W$ has trace zero and exchanges the remaining inverse eigenspaces. These two subspaces are also invariant under the other slots, giving at least $8m$ dimensions in total.

At equality there are exactly six nonidentity eigenspaces and two sign subspaces at eigenvalue one, each of dimension $m$. Fix a first record represented by a multiple of $`e_2`$ and vary all other records. Its span lies in one of the two sign subspaces, since the other slots act transitively and commute with $W$. This span has dimension at least $m$, so it is the entire sign subspace. The operator $J$ cycles the three such spans among only two possibilities, forcing them all to coincide. The unitary $V$ then gives orthogonal spans for first records represented by multiples of $`e_1`$. The determinant argument of section 3 separates any pair of distinct first directions even when the other records vary. This contradicts connectivity.

### A disconnected graph

The component summary determines the direction in at least one slot. Indeed a slot for which two distinct directions occur in a single component is ignored by the component summary by [the independent shear argument](cost.md). Ignoring every slot would leave a single component. Relabel a determined slot as the first.

For each of its eight directions take the span of all label rays with that first direction. These spans are mutually orthogonal. Each is invariant under the other slots and therefore has dimension at least $m$. This proves the lower bound. At equality each has dimension $m$, and fixing any one first record of that direction already spans the whole corresponding space by the same argument. Induction gives an orthogonal basis of rays on this space indexed by the remaining directions for this choice of first record.

To see that the basis is independent of this choice, every operator on the space commuting with the remaining slots is scalar. Indeed take two distinct basis rays. On a slot where they differ, a word can send their two directions to the two axes in order by the determinant-one construction. At the axes $W$ for that slot has opposite eigenvalues on the two rays, since the swap interchanges the directions and anticommutes with $W$. The eigenvalues are independent of the other directions by commutation and transitivity in the other slots. Conjugating back gives an operator distinguishing the chosen pair by opposite eigenvalues. An operator commuting with all these operations is therefore diagonal in the basis and scalar by transitivity.

A first-slot word changing the fixed first record to any other of the same direction preserves this span and commutes with every remaining slot. It must therefore be scalar on the span, proving that all the bases align. This completes the induction.

For [overlapping control sets](qproj.md) nonorthogonal memory can save dimensions.

Run **python3 -I -B metric/check_qray.py** for the [recorded results](qray_results.txt). The [exact checks](check_qray.py) cover the finite permutation and spectral identities and the signed construction through three slots. The dimension bound and its equality case use the proof above.
