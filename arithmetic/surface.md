# Which surfaces can the triangle records support?

This calculation treats a reading as a point. The data are residue labels and permutations. No ambient space, physical length or time is specified. The extra assumption in the first question is that the points are exactly the vertices of a connected, closed triangulated surface, and the three moves act as simplicial automorphisms. The second question asks only for marked points in a connected smooth manifold with the same finite symmetry group.

Use an odd prime $p$, a modulus $q=p^r$, and $1\le s\le r$. Start with pairs $x=(u,v)^T$ primitive modulo $q$, meaning that at least one coordinate is a unit. The moves are

```math
 A(u,v)=(u,2u+v),\qquad B(u,v)=(v,u+2v),\qquad C(u,v)=(v,2v-u).
```

The record $X_{p,s,r}$ keeps the triple $F(x)=(uv,(v^2-u^2)/2,(u^2+v^2)/2)$ modulo $p^s$ and the line through $x$ modulo $q$. Equivalently, identify $x$ with $a x$ for every unit $a\equiv\pm1\pmod{p^s}$. In fact, equality of lines gives a unit multiple and equality of the triples implies $a^2=1$ modulo $p^s$ by looking at the square of a unit coordinate. The **full record** $V_q=X_{p,r,r}$ identifies only $x$ and $-x$.

The moves generate every matrix of determinant $\pm1$ modulo $q$. Powers of $A$ give all lower shears, $A^{-1}B$ swaps coordinates, and upper and lower shears generate the determinant-one group by row reduction. Since the sets are finite, positive words suffice. Every primitive pair occurs from $(1,3)$, by extending any primitive column to a determinant-one matrix. On any of the records the permutation group is

```math
 G=\{g\in\operatorname{GL}_2(\mathbb Z/q):\det g=\pm1\}/\{\pm I\}.
```

A matrix in the kernel fixes the lines of $(1,0),(0,1),(1,1)$, so is scalar. Its scalar is $\pm1$ modulo $p^s$, and its determinant is $+1$ modulo $p$. Thus its square is $1$ modulo $q$ and the kernel before quotienting is exactly $\{\pm I\}$.

## 1. An edge from two observed points

Take the root $x=(1,3)$ and its first child $Ax=(1,5)$. Join just this pair and carry the edge along by the simultaneous moves. On $V_q$ this produces exactly

```math
 [v]\sim [w]\quad\Longleftrightarrow\quad \det(v,w)=\pm2\pmod q.
```

Indeed, the original two columns have determinant $2$. Any target pair with the same determinant up to sign is reached by multiplying its column matrix by the inverse of the original one. This matrix is in $G$. This construction keeps every original full triple as its own labeled vertex.

Fill every triple of pairwise adjacent vertices. More generally replace $2$ by any unit $\delta$. Such complexes are all isomorphic by a linear change of determinant $\delta'/\delta$. A unit-determinant-sign test respects every branch. Each edge with column representatives $v,w$ belongs to exactly two triangles, with third vertices $[v+w]$ and $[v-w]$. To see this, expand the third column in the basis $v,w$. Both coefficients must equal $\pm1$.

At $[e_1]$ the neighbors are $[(a,\delta)]$ for $a\in\mathbb Z/q$. Two successive neighbors in a face have $a$ values differing by $\pm1$. Thus the link, meaning the ring of neighbors around a vertex, is a single $q$-cycle. Transitivity gives this at every vertex. The graph is connected. After rescaling to $\delta=1$, each upper shear fixes $[e_1]$ and each lower shear fixes its neighbor $[e_2]$. These shears preserve the component containing both and act transitively. To orient faces choose representatives with $\det(v,w)=\delta$ and take $([v],[w],[v+w])$ as an oriented face. Cyclic rotations give the same prescription, while reversing the edge selects $[v-w]$. Thus the surface is orientable.

This is the classical Farey map, described by [Singerman and Strudwick, *The Farey maps modulo n*, §§5–6 and Fig. 4](https://arxiv.org/pdf/1803.08851#page=5). With $N=(q^2-(q/p)^2)/2$, the counts are $N$ vertices, $qN/2$ edges and $qN/3$ faces. The genus is $1+N(q-6)/12$.

| Full precision | Vertices | Edges | Faces | Genus |
|---|---:|---:|---:|---:|
| 3 | 4 | 6 | 4 | 0 |
| 5 | 12 | 30 | 20 | 0 |
| 7 | 24 | 84 | 56 | 3 |
| 49 | 1,176 | 28,812 | 19,208 | 4,215 |

[Three compatible mixed points](triangles.md) recover the full surface even when no single point retains the full reading. This question differs from [the earlier internal surface](../surface/README.md), where the labels index cosets instead of serving as vertices.

At 7 one gets the Klein quartic triangulation. Its 168 directed edges cannot represent the 168 mixed records $X_{7,1,2}$ compatibly with all the moves. The word $A^7$ acts trivially on every mod-7 edge, whereas it sends $(1,3)$ to $(1,17)$, a different line modulo 49.

Requiring every transition to be an edge is a different proposal. Already at 7, the first edges from $x$ to $Ax$ and $Cx$ have determinants $2$ and $-4$, in different sign classes. The next result excludes both classes together.

## 2. Rigidity under a surface assumption

**Proposition.** Every connected closed simplicial surface on exactly $V_q$ with $A,B,C$ as automorphisms is one of the preceding determinant surfaces. No extra assumption that all three-cliques be filled is needed. For $s\lt r$ there is no such surface on $X_{p,s,r}$.

**Proof.** The stabilizer of a vertex acts faithfully on its link. An element fixing all neighbors fixes an incident triangle pointwise, hence the adjacent triangle across each edge since exactly two triangles meet there. Propagation through the connected dual graph fixes the entire surface.

At $[e_1]$, let $T$ be the upper shear of step one and $J=\operatorname{diag}(1,-1)$. On the link cycle, $T$ has odd order $q$ and hence is a rotation, with every orbit of length $q$. For full records a neighbor $[(a,b)]$ must therefore have $b$ a unit. Otherwise $T^{q/p}$ fixes it. Each orbit consists of exactly one sign class of $b$, with $a$ arbitrary. Since $JTJ=T^{-1}$, $J$ acts as a reflection on the cycle. It fixes $[(0,b)]$ in every orbit, and a reflection fixes at most two vertices. There are at most two orbits.

Two orbits would alternate on a cycle of length $2q$, since the rotation has order $q$. Label edges by their determinant up to sign. The group preserves this labeling, and transitivity gives the same two alternating classes at every vertex. A triangular face would have to alternate two colors around three edges, which is impossible. There is one orbit, so every edge has the same determinant up to sign. The only two possible third vertices on each edge were computed above, and both must occur.

For mixed records also take $D=\operatorname{diag}(1+p^s,(1+p^s)^{-1})$. It fixes $[e_1]$ and has odd order $p^{r-s}$, and $DTD^{-1}=T^{(1+p^s)^2}\ne T$. Both $D$ and $T$ would act as rotations of a single cycle, which commute. This contradicts faithfulness. $\square$

## 3. How many dimensions for a smooth realization?

Allow extra points and no preferred triangulation. Require that the **finite group of permutations $G$ itself** act by smooth diffeomorphisms on a connected smooth manifold, with an equivariantly embedded copy of $X_{p,s,r}$ as a marked orbit. In particular, every word relation on the records must continue to hold on the manifold. The dimension here refers to a manifold supporting the action. The finite set of readings is still zero-dimensional.

**Proposition.** The smallest possible real dimension is $2p^{r-s}$. In particular, it is 2 for both full records at 7 and at 49, but 14 for the intermediate 168 records. No inference about the physical dimension of the universe follows.

**Lower bound.** Put $t=p^{r-s}$ and $h=(1+p^s)^2$. The residue $h$ has order $t$ modulo $q$ since $v_p((1+p^s)^{2p^j}-1)=s+j$ by binomial expansion. Average any Riemannian metric over the finite group. The derivative representation of the stabilizer at the marked point $[e_1]$ is faithful. An isometry with trivial derivative there fixes a normal neighborhood by the exponential map, hence all of the connected manifold by continuing along a path. The action on the marked orbit was already faithful.

In the complexified tangent space the operator $T$ has order $q$, so one eigenvalue $\lambda$ has order $q$ since $q$ is a prime power. The conjugation relation with $D$ gives the entire orbit $\lambda^{h^j}$ of length $t$. The complex conjugates also occur and are distinct from this orbit since $-1$ is outside the odd-order subgroup generated by $h$. This requires at least $2t$ real dimensions.

**Attainment.** The stabilizer $H$ consists of classes of upper triangular matrices with upper left entry congruent to $\pm1$ modulo $p^s$. Normalize that entry to $+1$ modulo $p^s$ by a global sign. The group is generated by $T,D,J$. Together the two diagonal generators give all allowed diagonal parts, commute and act on $T$ by powers $h$ and $-1$. In particular $H$ has order $2qt$.

On $\mathbb C^t$ with coordinates indexed by $j\bmod t$, let $T$ multiply coordinate $j$ by $\exp(2\pi i h^j/q)$, let $(Dz)_j=z_{j+1}$, and let $J$ conjugate each coordinate. These satisfy the indicated relations. The action is faithful because the shift, conjugation and phase distinguish every element $T^aD^bJ^c$. Regard this as an orthogonal action on $W=\mathbb R^{2t}$.

Use one sphere $S(\mathbb R\oplus W)$ per coset of $H$, with the obvious induced action on the disjoint union $G\times_H S(\mathbb R\oplus W)$. Its north poles form the required orbit. To connect the components equivariantly, for each generator $u$ of $G$ choose a pair of points in the identity sphere with trivial stabilizers, all in separate $G$-orbits and away from the poles. Such points exist because the finitely many nonidentity elements of $H$ fix proper linear subspaces. Join the first point to the $u$-translate of the second by removing small open balls and attaching a cylinder between their boundary spheres. Do this for every $G$-translate of every pair. Endpoints are disjoint and have trivial stabilizers, so transport the chosen gluings by the group. The connectedness graph contains every edge $gH\to guH$. The result is a connected closed smooth manifold of real dimension $2t$.

The construction makes many choices. This dimension is the cost of that precise symmetry requirement. If different words with the same action on records may act differently on the ambient manifold, the derivative argument above no longer follows as stated. No continuity, locality, physical metric, time axis, or dynamics was deduced from the arithmetic.

## Checks

Run `python3 surface.py` to enumerate all surfaces in the table for determinant class 2, their links, the directed-edge orbits and the reduction to the mixed records. It also checks the stabilizer and eigenvalue orbits in small cases. These finite tests illustrate the proofs and make no claim of priority.
