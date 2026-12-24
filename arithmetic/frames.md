# A three-dimensional space recovered from finite triangle moves

Take the [triangle moves](README.md) on pairs, starting at $x=(1,3)^T$. All primes $p$ below are odd. Retain the triple modulo $p$ and the pair direction modulo $p^2$. There are $p(p^2-1)/2$ points, 168 at seven. No location, length or time coordinate is assigned to a point.

**Result.** The three permutations of these points determine an elementary abelian translation group of rank three. Its orbits on individual points are lines of $p$ points. On three jointly moved points with different base directions it gives a three-dimensional affine space of $p^3$ configurations. There is an intrinsic quadratic cone in its displacements, recognizable by counting fixed points of the original permutations. A separate construction using *full* triples modulo $p^2$ needs only two jointly moved points. Neither construction identifies the finite field with real numbers.

For an application, [three partial readings recover a full face](triangles.md), while [a surface with just 168 vertices](surface.md) is impossible under all the branch symmetries. The [Lean proof](Guide.md) covers the admissible records and their counts. The geometry below is proved separately on paper.

## 1. Recovering translations from the moves

Write $G$ for the finite permutation group on the mixed records. Let $K=O_p(G)$, the largest normal subgroup of order a power of $p$. This definition needs just the permutations and $p$. Within this family the size of the point set determines $p$ since $p(p^2-1)/2$ increases strictly.

To compute $K$, use the pair representatives. The matrices generate all matrices modulo $p^2$ of determinant $\pm1$ by [the shear argument](../arithmetic/README.md#all-branch-compatible-refinements-at-one-odd-prime). Inverses are positive powers. The triple modulo $p$ determines the nonzero base column up to sign. A matrix fixing every such column up to sign is scalar $\pm I$, by testing a basis and its sum. Consequently the kernel of the action on all base readings is represented, after a common sign choice, by

```math
 I+pM,\qquad M=\begin{pmatrix}a&b\\c&-a\end{pmatrix},\qquad a,b,c\in\mathbb F_p.
```

Indeed its determinant reduces to $1$ modulo $p$, so is $1$ modulo $p^2$, which forces the zero trace. These representatives multiply by adding $M$. They are all distinct as permutations. On a line with slope $t$, write the next digit by a lift $(1,t+pz)^T$ with $t$ fixed. Applying $I+pM$ changes $z$ by

```math
 f_M(t)=c-2at-bt^2.
```

At infinity use the reciprocal chart $(pz,1)^T$ and the shift is $b$. Vanishing at three distinct finite slopes forces $M=0$.

This kernel is exactly $K$. The reduction group acts transitively on the $p+1$ base directions. Any normal $p$-subgroup of that group fixes a direction, since nonsingleton orbits have sizes divisible by $p$. By normality it fixes every direction. Such matrices are scalar and their orders divide $p-1$, so the subgroup is trivial. Thus $K$ and its orbits are recovered without the pair labels. Its orbits are precisely the $p$ lifts of each base reading. Two such orbits have identical point stabilizers in $K$ exactly when their base directions agree, by the independent evaluations below.

## 2. How many independent directions?

Apply the **same** word from $K$ to every point of a chosen ordered tuple. If there are $m$ distinct base directions, the resulting orbit has affine dimension $\min(m,3)$ over $\mathbb F_p$. Indeed evaluation of a quadratic at any three distinct finite slopes is invertible by interpolation. With infinity among them the leading coefficient and two finite values determine the quadratic. Repeated directions give the same evaluation. The quotient of $K$ by the tuple stabilizer acts freely and transitively on the orbit. Thus it specifies displacements without a preferred origin. Lines are orbits of nonzero cyclic translations in that quotient.

In particular $x,Ax,A^2x$ have slopes $3,5,7$ distinct at every odd prime. At seven the possible joint digit readings number $7^3=343$. Each of the 343 configurations is an ordered triple drawn from the original 168 points. A fourth probe moved by the same word adds no independent digit. Independent words would change the question.

**Three explicit words at seven.** Read letters from left to right. The words $A^7$, $C^7$ and $(AC)^4$ have pair matrices modulo 49

```math
 \begin{pmatrix}1&0\\14&1\end{pmatrix},\qquad
 \begin{pmatrix}43&7\\42&8\end{pmatrix},\qquad
 \begin{pmatrix}48&7\\21&48\end{pmatrix}.
```

Negate the third matrix, which leaves every record unchanged. The resulting $I+7M$ have coordinates $(a,b,c)$ equal to $(0,0,2)$, $(-1,1,-1)$ and $(0,-1,-3)$ respectively. They form a basis. Apply the three words zero to six times each in a fixed order. Each of the 343 configurations occurs exactly once.

## 3. Recovering the cone by fixed-point counts

A nonzero $M$ fixes a mixed record exactly when it preserves its base direction. Equivalently the homogeneous quadratic $cu^2-2auv-bv^2$ vanishes there. The number of such directions is zero, one or two according as $Q=-\det M=a^2+bc$ is a nonsquare, zero or a nonzero square. Each fixed direction contributes $p(p-1)/2$ fixed mixed records. At seven this gives **0, 21 or 42 fixed points**. The 48 nonidentity translations with 21 fixed points are precisely the nonzero null displacements.

The [determinant identity](../dynamics/README.md#the-quadratic-constraint) converts this permutation test to the Pythagorean cone. In coordinates $(h,j,k)=(a,(b+c)/2,(c-b)/2)$,

```math
 Q=h^2+j^2-k^2,\qquad
 L(F(u,v))=\begin{pmatrix}uv&-u^2\\v^2&-uv\end{pmatrix}
          =\binom uv(v,-u).
```

The last matrix kills $(u,v)^T$. Every nonzero null matrix has equal kernel and image, so is a nonzero scalar multiple of one such matrix. Actual triple labels alone provide only square multiples for each line. The whole cone uses all scalar multiples.

**The sign under B.** Branch $g$ conjugates the translation $M$ to $gMg^{-1}$, whereas $L(F(gx))=(\det g)gL(F(x))g^{-1}$ by the alternating form identity in two dimensions. Thus B introduces a minus between the two vector actions. The cone and its projective lines are preserved in either case. The fixed-point test detects the zero set and does not fix an absolute scale for the form.

## 4. Full prime digits and two-point frames

For full triples modulo $p^2$ the same $K$ acts on the $p^2$ lifts of a base point by $z\mapsto z+Mx$ in a chart $x+pz$. The map $M\mapsto Mx$ is onto, as one sees at the first basis vector. Its kernel is a line. Thus each fibre is an affine plane. Its parallel lines $z+\mathbb F_p x$ are precisely the classes keeping just the base and lifted direction. At seven there are 24 planes of 49 points, partitioned into 168 such lines.

Now use the ordered pair $x,Ax$ with determinant 2. It is a basis modulo every odd $p$. Applying a common word to both defines a frame of two signed columns, where signs are forgotten separately. The base orbit has $p(p^2-1)/2$ elements. Indeed any determinant-minus-one transformation can be replaced by a determinant-one transformation by flipping the sign of one source basis vector. The determinant-one stabilizer is $\{I,-I\}$ and $|SL_2(\mathbb F_p)|=p(p^2-1)$ by choosing a nonzero first column and then a second of determinant one.

Above each such frame in the joint orbit, there are precisely $p^3$ lifts. Choose signs of both lifted columns to agree with fixed base representatives. Their determinant must then equal the same signed 2 modulo $p^2$, since its sign is already determined modulo $p$. Any two lifted frames differ by a unique determinant-one matrix reducing to the identity, hence by a unique $I+pM$. This gives the three-dimensional affine structure. A nonzero translation fixes some full single point exactly when $Mx=0$ for some nonzero $x$, recovering the same cone. Three or more jointly moved full probes cannot have larger translation rank.

At seven these 168 **base frames** and the 168 **mixed records** have different permutation actions. The kernel $K$ fixes all base frames but acts nontrivially on mixed records. No identification follows from the equal counts.

## 5. Limits and checks

The argument at one digit works unchanged for $p^k$ over $p^{k-1}$ with $k\ge2$, putting $p^{k-1}$ in place of $p$ in the last-digit translations. Here the kernel means the reduction through one digit, which can be smaller than the largest normal $p$-subgroup at greater depth. Distinct odd primes admit independent determinant-one actions by the Chinese remainder theorem. All prime digits in the stated full records are preserved reversibly by each word. The mixed version intentionally forgets the last scale digit.

Finite affine dimension here measures independent translations. It gives no real continuum, ordering of time, field equation or unique reason to choose seven. See [the checks](check_frames.py) and [output](frames_results.txt).
