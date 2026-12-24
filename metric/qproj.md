# Overlapping controls admit nonorthogonal encodings

Use the same [pure quantum labels](qray.md) with one joint memory and the prescribed tensor of spinors. Now a request applies a single generator $A,S,D$ to every slot in one chosen control set. Require all relations in the generated subgroup of the product of integer triangle groups to hold exactly. The updates need only carry each label ray to the next ray.

**Two overlapping control sets already allow fewer quantum dimensions than deterministic summary values.** Use three slots with controls $`\{1,3\}`$ and $`\{2,3\}`$. A deterministic summary needs 512 values. A pure quantum encoding with the same exact relations fits in 256 dimensions. Each of the 512 direction tuples has its own ray, but some rays have nonzero overlap.

## 1. A construction for arbitrary control sets

Use the incidence notation and the [overlap formula](overlap.md). Write $`v_t`$ for the nonzero binary incidence columns of the different types, $`n_t`$ for their multiplicities and
```math
 M=\sum_t n_t v_t v_t^{\mathsf T}.
```
Choose **any** set $J$ of types satisfying $`\sum_{t\in J}v_t v_t^{\mathsf T}=M`$. Put $`k=|J|`$ and let $r$ be the binary rank of the matrix with columns $`v_t`$ for $`t\in J`$. The construction gives
```math
 \boxed{\dim K=4^k\,2^r.}
```
**The minimum over all feasible $J$ of this expression is the exact minimum dimension**, as proved in sections 5–7. In taking the minimum, $k$ and $r$ are both evaluated for each candidate $J$. Here $r$ is the rank of the selected columns, which can differ from the rank of $M$. If $`r\lt k`$ it saves a factor $2^{k-r}$ over the signed basis construction for those same types.

Begin with an eight-dimensional register for one chosen slot of each selected type. Use the [single-direction signed permutations](spinlift.md#2-a-joint-action-with-no-sign-ambiguity), putting the constant factors $i$ into the spin lifts. These operators obey all required joint relations by the overlap identity. A common invariant subspace of the register operators can therefore be used if every label has a nonzero projection onto it.

## 2. Two four-dimensional spaces inside one register

Choose representatives $`u_a=(1,a)^{\mathsf T}`$ for $`a\in\mathbb F_7`$ and $`u_\infty=(0,1)^{\mathsf T}`$. Write $`\chi`$ for the quadratic character with $`\chi(0)=0`$. Define
```math
 C_{ab}=\chi(\det(u_a,u_b)),\qquad Z=\frac{iC}{\sqrt7}.
```
Since $`\chi(-1)=-1`$, the real matrix $C$ is skew-symmetric. Each row has squared length seven. For different $a,b$, the scalar product of rows $a,b$ is
```math
 \frac16\sum_{x\in\mathbb F_7^2}
        \chi(\det(u_a,x))\chi(\det(u_b,x))=0.
```
Indeed the summand is constant over the six representatives of each direction and vanishes at zero. The two determinants give invertible linear coordinates on the plane, and $`\sum_z\chi(z)=0`$. Thus $`CC^{\mathsf T}=7I`$. It follows that $Z$ is a Hermitian involution, and its zero diagonal gives rank four and diagonal entries $1/2$ for both projections $`(I\pm Z)/2`$.

For the pair matrix $g$ of any generator write $`gu_a=c_g(a)u_{ga}`$. The corresponding signed permutation is $`P_ge_a=\chi(c_g(a))e_{ga}`$. This agrees with the one-register signs since the representative has first nonzero entry one. Bilinearity of the determinant gives
```math
 P_g^* Z P_g=\chi(\det g)Z.
```
Thus $A$ preserves the two eigenspaces while $S$ and $D$ exchange them.

## 3. Selecting the joint spaces

Index the tensor eigenspaces by $`z\in\mathbb F_2^J`$, with eigenvalue $`(-1)^{z_t}`$ for the $Z$ of type $t$. Each tensor eigenspace has dimension $4^k$. For each control, $S$ and $D$ translate this index by the corresponding binary row of the selected matrix. Each $A$ preserves the index. Consequently the direct sum $K$ over the binary row space is invariant and has dimension $4^k2^r$.

Write $`\Pi`$ for the orthogonal projection onto $K$. It commutes with every requested register operation. For each tuple of directions $q$ the basis vector $`e_q`$ has squared projection norm exactly $2^{-k}$ on each tensor eigenspace, by the diagonal entries above. Hence
```math
 \|\Pi e_q\|^2=2^{r-k}>0,\qquad
 \psi_q=2^{(k-r)/2}\Pi e_q .
```
The vectors $`\psi_q`$ are unit vectors spanning $K$ since all tuples occur and the original basis spans. Applying the restricted unitaries sends them to the prescribed new rays. The joint identities with the spinors follow by restriction to an invariant subspace.

## 4. Three slots with two overlapping requests

The three distinct columns are $`(1,0)^{\mathsf T},(0,1)^{\mathsf T},(1,1)^{\mathsf T}`$, each once. Here
```math
 M=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
```
The off-diagonal entry forces the third column into $J$ and both zero diagonal entries then force the first and second. Hence $k=3$ and $r=2$. The deterministic minimum is $8^3=512$. The binary row space consists of the four even parity strings. The projector is explicitly
```math
 \Pi=\tfrac12(I+Z\otimes Z\otimes Z).
```
It gives dimension $`4^3\cdot4=256`$. For two distinct direction tuples the absolute inner product of their normalized projections is $`1/(7\sqrt7)`$ if all three coordinates differ and zero otherwise. Thus no two rays are equal, and they cannot all be distinguished perfectly in one measurement. The construction assumes the labels are prepared as these states. A deterministic reversible conversion of 512 orthogonal inputs into these nonorthogonal states is not asserted.

The [two schedules on fifteen slots](overlap.md#6-five-controls-identical-pair-counts) also differ sharply. The first forces all fifteen columns, which have rank five, so its minimum dimension is $2^{35}$. In the second one column suffices and the target matrix is nonzero, giving minimum eight. These are dimensions of label spaces, with no guarantee of perfect decoding.

## 5. A sign that every pure encoding has to carry

Take any admissible memory, including one whose rays are highly nonorthogonal. Restrict to tuples constant within each active type, fixing inactive slots. Work on the span of the corresponding rays. Thus there is one record variable per type. A joint operation acts on memory by a unitary and on the prescribed spinors by the original spin lifts. On the binary subset where each variable is one of the two axis records, write $`z_t=0`$ for $`e_1`$ and $`z_t=1`$ for $`e_2`$.

Let $`D_y`$ denote the memory operator for the product of the $D$ requests indicated by $`y\in\mathbb F_2^m`$. These are commuting involutions since the prescribed $D$ lifts already satisfy those relations. Each binary label is an eigenray of every $`D_y`$, with eigenvalue $`(-1)^{y^{\mathsf T}\delta(z)}`$. The [binary test](overlap.md#4-a-test-on-just-two-records-per-type) still applies, with eigenvalues in place of scalar corrections. Indeed a localized operation at $t$ toggles the axis and commutes with $`D_y`$ whenever $`y^{\mathsf T}v_t=0`$. The corresponding spin operators have disjoint support in this case. Thus the change in $`\delta`$ lies on the binary line of $`v_t`$. Commuting mixed differences make each change constant. Comparing $S$ requests with $`D_y`$ as in [the sign comparison](overlap.md#5-matching-the-commutator-signs) gives
```math
 \delta(z)=\delta(0)+\sum_{t\in J}z_t v_t,
 \qquad \sum_{t\in J}v_t v_t^{\mathsf T}=M
```
for some feasible $J$. This step requires no simultaneous distinguishability of binary labels.

We prove dimension at least $`4^{|J|}2^{r(J)}`$ for this $J$, writing $r(T)$ for the binary rank of the columns indexed by a subset $T$. From here on we only need the localized operations of [the overlap proof](overlap.md#2-independent-localized-operations-in-the-infinite-group), the $`D_y`$ and the displayed eigenvalues. The localized operations act independently and transitively on each type's record. Their operators on different types commute exactly, since the prescribed spinor operators do. We can also fix any variables at $`e_2`$ and pass to the span of the remaining labels. All the listed properties persist for the remaining types, with a possible change of the constant in $`\delta`$ and the fixed types removed from $J$. No further $S$ requests are needed.

## 6. Removing orthogonal components

Use induction on the number of remaining types, with a nonzero dimension when there are none. Join label tuples when their rays have nonzero inner product. If the graph is disconnected its component assignment is an equivariant summary under the localized operations. By [the shear argument](overlap.md#3-what-an-arbitrary-summary-must-remember), some type's direction is determined by the component. Otherwise the component would ignore every variable.

For such a type $j$, the spans belonging to its eight directions are mutually orthogonal. Fix the record of type $j$ to $`e_2`$. By transitivity the resulting span has eight orthogonal copies obtained by localized moves, one in each direction. Apply induction to this fixed slice. Deleting one type from $J$ reduces its size and rank by at most one each. The factor of eight therefore supplies at least the required dimension.

## 7. Counting joint eigenvalues in a connected component

Suppose instead the graph is connected. Unitaries implementing the same label permutation then differ by a scalar, since their quotient fixes every ray and its eigenvalue is constant along every edge. This applies on the current span.

For each $`t\in J`$ choose a localized operator $`U_t`$ inducing the lower shear of step two modulo 49. This is possible by the localized group argument. It fixes the rays with type $t$ equal to the axis record $`e_2`$. Their eigenvalues are all the same because the other localized groups act transitively on the remaining coordinates and commute with $`U_t`$. Normalize to make this eigenvalue one. Then $`U_t^{49}=I`$, since it is scalar and fixes these vectors. The following operator equalities use the connectedness just proved.

* $`D_y`$ conjugates $`U_t`$ to $`U_t^{-1}`$ if $`y^{\mathsf T}v_t=1`$, and otherwise fixes it. The scalar is determined by testing on the $`e_2`$ slice.
* A localized operator inducing $`\mathrm{diag}(2^{-1},2)`$ conjugates $`U_t`$ to $`U_t^4`$. For the scalar, the unit multiples of $`e_2`$ in this slot also have eigenvalue one. Indeed on binary choices of the other records, such a ray is fixed by every $`D_y`$ and by the shear up to phase. Inversion forces that eigenvalue to equal its inverse, and its order is odd. Transitivity in the other types extends the conclusion.
* Let $`Q_t`$ be a localized operator inducing the quarter turn $`(u,v)\mapsto(-v,u)`$. It commutes with each $`D_y`$ on the records because a sign change of the entire pair is immaterial. The scalar on memory is determined on binary labels, where the quarter turn toggles $`z_t`$. Thus
```math
 D_y Q_t D_y^{-1}=(-1)^{y^{\mathsf T}v_t}Q_t .
```

### Every set of nontrivial shear eigenvalues occurs as a support

The $`U_t`$ commute. For every $`T\subseteq J`$ we claim there exists a joint eigenvalue tuple with eigenvalues different from one precisely on $T$. Start with a label vector having all records $`e_2`$. For each $`j\in T`$ in turn, apply $`Q_j`$ and project off $`\ker(U_j-I)`$. This preserves the previous support conditions, since different localized operators commute. It preserves the property of being a simultaneous $`D_y`$ eigenvector, since inversion leaves the projection invariant and the quarter turn only changes signs.

The vector cannot vanish at such a step. If it did, the input vector would be fixed by $`U_j`$ and $`Q_j^{-1} U_j Q_j`$. Those two shears generate the determinant-one action on the record, including the quarter turn, so a word in them agrees with $`Q_j`$ up to scalar. Thus the input would be a $`Q_j`$ eigenvector. This is impossible since some $`D_y`$ changes its eigenvalue sign under $`Q_j`$. Decomposing the final nonzero vector into joint shear eigenspaces proves the claim.

Starting with one tuple supported on $T$, the independent fourth-power operations give at least $`3^{|T|}`$ distinct tuples. Indeed $1,4,16$ are distinct modulo seven. The inversions by $`D_y`$ give an additional factor $2^{r(T)}$, since $-1$ is outside the subgroup generated by four modulo seven and the nontrivial roots have order 7 or 49.

### Each such tuple has a multiplicity bound

Let $E$ be one of these joint eigenspaces. Put $`H_T=\{y:y^{\mathsf T}v_t=0\ \text{for all }t\in T\}`$. Then $`D_y`$ preserves $E$ for $`y\in H_T`$. In fact
```math
 \mathrm{tr}(D_y|_E)=0\qquad (y\in H_T\setminus H_J).
```
To prove this pick $`j\in J\setminus T`$ with $`y^{\mathsf T}v_j=1`$. Drop just the condition $`U_j=1`$ in defining $E$. On the resulting larger space $`Q_j`$ and $`D_y`$ both act and anticommute, so the trace of $`D_y`$ is zero. Every nonidentity eigenvalue of $`U_j`$ on that space pairs with its distinct inverse under $`D_y`$, contributing zero trace. What remains is exactly $E$.

For the commuting involutions of $`H_T`$, the multiplicity of a character is the trace of the projection obtained by averaging $`D_y`$ against that character. The vanishing just proved makes it depend only on the restriction of the character to $`H_J`$. Each such restriction has $`|H_T/H_J|=2^{r(J)-r(T)}`$ extensions. Since $E$ is nonzero its dimension is at least this number.

Summing over disjoint supports proves
```math
 \dim K\ge\sum_{T\subseteq J}3^{|T|}2^{r(T)}2^{r(J)-r(T)}
        =4^{|J|}2^{r(J)} .
```
This completes the lower bound and the induction. In particular 256 is optimal for section 4. The conclusion uses pure record labels and exact unitary updates. A freely prepared auxiliary system with no record-label requirement is a different resource.

See [how many preparations allow a conclusive readout](decode.md) and [the separate bounds for a freely moving auxiliary](approx.md).

Run **python3 -I -B metric/check_qproj.py** for [finite checks](check_qproj.py) and [results](qproj_results.txt). The general lower bound is analytical.
