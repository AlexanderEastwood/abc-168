# The same random word can randomize many rotation experiments

Fix any finite list of **distinct** primitive positive triples $`P_1,\ldots,P_r`$ as parents. For each, choose the [outer-child rotations](densehopf.md#2-a-rational-assignment-with-dense-image) once. Now use exactly the same forward word in A, B and C for all experiments.

**The combined rotations are dense in $SO(5)^r$ even if the word must fix all 168 arithmetic records.** With positive fixed probabilities and independent choices of letters, the rotations converge in law to **independent** uniform rotations even conditional on the entire permutation being the identity. For example, the product of a selected matrix entry from one experiment and any entry from another has limiting conditional mean zero. Each entry separately has limiting mean square $1/5$.

At every finite length all experiments are deterministic functions of one finite word. The claim is weak convergence, at each fixed finite number of experiments. No extra random choices of reference frames are made. The assignment of a rotation action to each parent is an extra rule. This result shows just how much that rule can change without changing any of the arithmetic permutations.

## 1. Distinct parents are distinguished by a rotation spectrum

Let $`\alpha,\beta`$ be the two angles of the assigned matrix $`U=\rho(A)`$, with cosine the first leg divided by the hypotenuse, sine the second divided by it. For a parent $(a,b,c)$ the second leg minus the first in the A child is $a+b$, and in the C child it is $-(a+b)$. All legs are positive. Thus
```math
 0<\beta<\pi/4<\alpha<\pi/2 .
```
Consider the action of $U$ on real skew five-by-five matrices by $`X\mapsto UXU^{-1}`$. The map $`v\wedge w\mapsto vw^\top-wv^\top`$ identifies this with the exterior square. Over the complex numbers its eigenvalues are the ten pairwise products from
```math
 1,\quad e^{i\alpha},\quad e^{-i\alpha},\quad e^{i\beta},\quad e^{-i\beta}.
```
The four positive arguments, counted with multiplicity, are $`\alpha,\beta,\alpha+\beta,\alpha-\beta`$. Their two largest values are $`\alpha+\beta`$ and $`\alpha`$, both less than $`\pi`$. Hence the spectrum determines both angles. The first already determines the primitive A child by the normalized legs, and then the parent by invertibility. Distinct parents therefore give nonconjugate linear maps on the skew matrices, even allowing arbitrary linear similarities.

## 2. Why full projections do not hide a relation across experiments

Let $H$ be the closure of the joint group image, temporarily ignoring the finite records. Its individual projections are full by compactness and [the one-parent proof](densehopf.md). Write $`\mathfrak g`$ for the real skew five-by-five matrices and put
```math
 \mathfrak h=\{X\in\mathfrak g^r:\exp(tX)\in H\text{ for every real }t\}.
```
This is a closed linear subspace invariant under conjugation by $H$. Addition follows from $`(\exp(tX/n)\exp(tY/n))^n\to\exp(t(X+Y))`$. Indeed the two single-step matrices differ by $O(n^{-2})$ from the single step for the sum when multiplied together, and orthogonality bounds the error of their powers by $n$ times that difference. Differentiating conjugation by $`\exp(tX)`$ shows closure under the bracket $[X,Y]=XY-YX$.

Every projection of $`\mathfrak h`$ is nonzero. To see this without any regularity assertion about closed subgroups, write the vector of all $2r$ angles divided by $`2\pi`$ as
```math
 \theta=(a_0+\tau_1a_1+\cdots+\tau_m a_m)/D ,
```
where $D$ is a positive integer, the $`a_j`$ are integer vectors and $`1,\tau_1,\ldots,\tau_m`$ are a rational basis of the span of one and all components. Multiples $`n(\tau_1,\ldots,\tau_m)`$ are dense modulo one. The geometric-sum proof in [section 2](densehopf.md#2-a-rational-assignment-with-dense-image) applies with $m$ factors and lower bound $(2k+1)^{-m}$. Hence the powers $U^{Dn}$ of the joint rotation accumulate on every rotation with angle vector $`2\pi s a_j`$ for $`j\ge1`$ and arbitrary real $s$. For each parent some such vector has a nonzero entry there since its first angle divided by $`2\pi`$ is irrational. This gives the required elements of $`\mathfrak h`$.

In fact each projection is the whole $`\mathfrak g`$. A nonzero subspace invariant by all rotations contains a single coordinate skew matrix. Average a nonzero member over diagonal even sign changes, weighted by the product of the signs of a pair at which its entry is nonzero. Distinct pairs give distinct sign characters in five dimensions, so only that pair survives. Signed permutations then give all pairs. The same proof shows $`\mathfrak g`$ has no nonzero proper ideal, since an ideal is invariant under conjugation by exponentials, and coordinate rotations generate the group. Its center is zero.

Now project $`\mathfrak h`$ onto its first $r-1$ factors. Inductively this is the full product of those Lie algebras. The induction uses only full individual projections, closure under brackets and invariance by the joint $U$, whose individual conjugation spectra are all different. The kernel of this projection is an ideal in the last factor by surjectivity onto it. If nonzero, the product is full. Otherwise $`\mathfrak h`$ is the graph of a surjective bracket-preserving linear map from the first factors to the last. The image of each factor is an ideal, and the different images commute. Exactly one factor can therefore have nonzero image. Its map to the last is an isomorphism. Invariance by the joint $U$ would make it intertwine the two conjugation maps, contradicting section 1. This proves the induction starting at $r=1$.

Thus all coordinate rotations separately in each factor belong to $H$, so $H=SO(5)^r$.

## 3. Finite records and positive words

This product is connected. The [finite-index and compactness proofs](densehopf.md#3-returning-every-finite-record) give the same density using only forward words with any chosen attainable permutation. For the [random walk](densehopf.md#4-a-random-walk-using-only-forward-moves), take tensor powers of the block diagonal matrix of all rotations. Its entries give all mixed monomials. A common eigenline is fixed by each rotation factor separately, and the permutation argument at exponents two and 49 is unchanged. Thus the limiting polynomial moments are those of the product of independent uniform rotations and a uniform permutation in the finite image group. The product of the approximation kernels in that proof gives convergence for every continuous function. Conditioning on a permutation divides by a probability tending to $1/115248$, which proves the claim. Row sign flips give zero means and the unit column length gives the stated second moment by rotation symmetry.

Run **python3 -I -B metric/check_independent.py** for the [finite checks](check_independent.py) and [output](independent_results.txt). The joint density proof holds for every finite list, independently of the number of examples in the checks.
