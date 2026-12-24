# Which one-use tests select the square-root action?

**A calibration experiment.** Shift one three-level register by one step cyclically. Leave a second register alone. A reversible change of encoding turns this into a shift of *both* registers. Suppose two independent copies of the same verifier must give the same probability that both pass in either encoding. Among rotation-invariant quantum tests that accept perfect transmission with certainty and can sometimes detect a shift, this one comparison forces the entanglement fidelity score.

The encoding requirement is an extra assumption about what a verifier should count as the same error. Even without it, two calibration gates tell us exactly when optimal recovery gives a nonzero multiple of the [square-root action](recordaction.md). Beyond a sharp threshold there are ordinary binary quantum tests with a different leading cost. These results select or exclude a score. They leave open why nature would make the integrated score stationary or use a Lorentzian spacetime.

## 1. Arbitrary binary verification

Use the calibrated three modes of the [path experiment](gaugechannel.md#1-a-coherent-probe-of-three-curvature-modes). The three levels here are the coherent probe modes. They need not be identified with the arithmetic branch labels. The decoder sees the branch bit. A verifier prepares the input with a private reference and makes an arbitrary binary measurement on the corrected output and reference. Private randomness is allowed. The verifier tests the corrected channel as a whole, with no separate access to the bit. The test is fixed independently of field, location and decoder. We assume its pass probability on channels is invariant under simultaneous real rotations of input and output axes, and the identity channel passes certainly.

For Kraus matrices $`L_j`$ the pass probability has the form $`\sum_j Q(L_j)`$. For an input-reference state $`\sigma`$, input marginal $`\rho`$ and pass effect $`0\le T\le I`$,
```math
 Q(L)=\mathrm{tr}\big[T(L\otimes I)\sigma(L^\dagger\otimes I)\big],
 \qquad 0\le Q(L)\le\mathrm{tr}(\rho L^\dagger L).
```
Average over private choices and over conjugation of $L$ by real rotations. This leaves channel scores unchanged and makes the average input $I/3$. Use this averaged form throughout, including when splitting a channel into branches. This is a special case of [Ziman's process measurements](https://arxiv.org/pdf/0802.3862#page=2).

With Frobenius norms define the scalar, symmetric trace-free and antisymmetric projections
```math
 \Pi_0 L=\tfrac13(\mathrm{tr}L)I,\quad
 \Pi_s L=(L+L^T)/2-\Pi_0 L,\quad
 \Pi_a L=(L-L^T)/2 .
```
Transposition here does not conjugate entries. Then for some $`0\le s,a\le1`$,
```math
 3Q(L)=\|\Pi_0 L\|^2+s\|\Pi_s L\|^2+a\|\Pi_a L\|^2 .
```
Indeed reflections act by the same conjugations as rotations in three dimensions. Independent sign flips separate diagonal entries from each unordered off-diagonal pair and separate distinct pairs. Permutations give a common weight to each symmetric pair and another to each antisymmetric pair, eliminating mixed terms by exchange. On diagonal entries the form has constant diagonal and constant off-diagonal coefficients. A 45-degree rotation takes $`\mathrm{diag}(1,-1,0)`$ to a symmetric off-diagonal matrix, tying its weight to that sector. The scalar weight follows from $Q(I)=1$, and the upper bound from the averaged input. See also [Vollbrecht and Werner, Example 3](https://arxiv.org/pdf/quant-ph/0010095#page=5). Conversely every such pair is attainable. Prepare the normalized maximally entangled vector, identify bipartite vectors with matrices, and measure the effect $`\Pi_0+s\Pi_s+a\Pi_a`$. Each Kraus term then gives the vector $`L_j/\sqrt3`$.

Let $`P|i\rangle=|i+1\bmod3\rangle`$ and $`Z=\mathrm{diag}(1,\omega,\omega^2)`$ with $`\omega=e^{2\pi i/3}`$. Write $p(U)$ for the score of a unitary channel. Both gates are traceless and $P$ is orthogonal to $P^T$ in matrix inner product, so
```math
 p(Z)=s,\qquad r=p(P)=(s+a)/2 .
```
Thus two measured probabilities determine the score on every channel.

## 2. A reversible encoding test and the cost of the reference

Test the registers with two independent copies of the same verifier, requiring both to pass. The permutation $`C|i,j\rangle=|i,i+j\bmod3\rangle`$ gives
```math
 C(P\otimes I)C^{-1}=P\otimes P .
```
Demand equal pass probabilities for these two channels under the same product test. Independence gives $r=r^2$. If $`r<1`$, then $r=0$, forcing $s=a=0$. The unique **score** is
```math
 p=\tfrac19\sum_j|\mathrm{tr} L_j|^2 .
```
The maximally entangled implementation also satisfies the stronger requirement of invariance under any joint unitary change of encoding. Two maximally entangled pairs together are a maximally entangled pair of dimension nine, and traces are invariant under conjugation. The calibration is about changing how an error acts relative to a fixed product test. Rotating the entire apparatus along with the error would give no such constraint.

**How much quantum memory is required?** If each private preparation uses a reference of dimension at most $`k\in\{1,2,3\}`$, then
```math
 r\ \ge\ \frac{3/k-1}{10}.
```
To see this, spectrally decompose both $`\sigma`$ and $T$. Each term of $Q$ is $`|\mathrm{tr}(B^\dagger L)|^2`$ with weights absorbed into $B$. Expanding the amplitude in the reference basis expresses $B$ as a sum of at most $k$ outer products. Rotational averaging preserves this rank bound. Hence $`|\mathrm{tr} B|^2\le k\|B\|^2`$ by the singular value inequality. Summing or integrating gives
```math
 1=Q(I)\le k\,(1+5s+3a)/3\le k(1+10r)/3 ,
```
since the sum of the squared norms is the trace of the quadratic form in the nine-dimensional matrix space. Equality is attained by uniformly rotating a real rank-$`k`$ subspace, preparing a maximally entangled vector on it and its reference, and projecting back onto the same vector. Then $B$ is the subspace projector divided by $k$, so $a=0$ and $`\|B\|^2=1/k`$. The minimum shift pass rates are $1/5,1/20,0$. Thus exact nontrivial encoding consistency needs a full three-level quantum reference within this test model. For comparison, a uniformly rotated real input tested against itself has $r=1/5$. The two encodings then pass with probabilities $1/5$ and $1/25$. This legitimate recovery experiment violates the proposed axiom.

## 3. A sharp threshold for the action

Assume $`s<1`$ and put $u=1-s$, $v=1-a$. For a real positive semidefinite branch effect $E$ define its optimal contribution to failure by
```math
 J(E)=\tfrac13\min_{\sum L_j^\dagger L_j=E}
 \sum_j\big(u\|\Pi_s L_j\|^2+v\|\Pi_a L_j\|^2\big).
```
Each branch in the experiment has one coherent output map. Undo its isometry on the range and then apply any channel with operators $`M_j`$, giving $`L_j=M_j\sqrt E`$. Conversely any list satisfying the constraint factors this way by inverting on the support and completing the channel on the complement. A channel on three levels needs at most nine Kraus matrices by diagonalizing the Gram operator of the vectorized matrices. Minimizing over this fixed compact family proves continuity, including at singular effects. The formula extends homogeneously to all positive semidefinite $E$.

**Criterion.** The optimal cost is proportional to $`\mathcal D(E)=3\,\mathrm{tr}E-(\mathrm{tr}\sqrt E)^2`$ on the entire positive definite cone if and only if
```math
 \boxed{3r\le 1+2s}\qquad\Longleftrightarrow\qquad v\ge u/3 .
```
In that region $`J(E)=u\mathcal D(E)/9`$.

For the proof compare any list with the polar correction $`L=\sqrt E`$. Set
```math
 A=\sum_j\|\Pi_a L_j\|^2,\qquad
 G=(\mathrm{tr}\sqrt E)^2-\sum_j|\mathrm{tr}L_j|^2 .
```
The [column inequality](recordaction.md#1-rotation-symmetry-and-the-best-decoder) gives $`G\ge2A`$ after real diagonalization. Three times the excess failure over polar correction is therefore
```math
 uG/3+(v-u)A\ \ge\ (v-u/3)A .
```
This proves sufficiency. For necessity suppose $`v\lt u/3`$. Take $`E_1=\mathrm{diag}(1,0,0)`$ and $`E_2=\mathrm{diag}(1,1,0)`$. Both have $`\mathcal D=2`$. For $`E_1`$ only the first column can be nonzero. A diagonal entry costs $2u/3$ per squared modulus before division by three, and an off-diagonal entry costs $(u+v)/2$. Thus
```math
 J(E_1)=(u+v)/6,\qquad
 J(E_2)\le 2v/3 < J(E_1),
```
using the antisymmetric quarter-turn on the first two coordinates with zero third row and column for $`E_2`$. Continuity rules out proportionality even on the open cone. Adding a multiple of $`\mathrm{tr}E`$ cannot repair the identity since both costs vanish on scalar matrices. For example $s=0,a=3/4$ gives a verifier that rejects every nonidentity channel with positive probability yet misses the square-root law.

For the calibrated effects $`E_h=h^4 X/48+O(h^5)`$ and $`I-E_h`$, polar correction bounds the second cost by $O(h^8)$. Homogeneity and continuity give
```math
 \lim_{h\to0}\frac{48}{h^4}\big[J(E_h)+J(I-E_h)\big]=J(X).
```
Thus even a single shift pass rate $`r\le1/3`$ suffices, sharply as a guarantee independent of $s$ by taking $s=0$ and $a$ just above $2/3$. A calibration discrepancy $`|r-r^2|\le\epsilon`$ with detection probability $`1-r\ge\gamma>0`$ suffices whenever $`\epsilon/\gamma\le1/3`$. If $s=1$, polar correction instead gives zero loss for all real effects.

## 4. Crossing the threshold changes the field equation

Assume $`s<1`$ and $`0\lt v\lt u/3`$. These are genuine identity tests. Passing with certainty requires every Kraus matrix to be scalar, which is equivalent to the identity channel. Still, **for each such test a stationary field of the square-root law fails the new stationary equation**.

Set
```math
 d=u/3,\qquad m=(u-v)/2,\qquad
 \kappa=m/d-1\in(0,1/2).
```
Write $`\lambda_i>0`$ for the square roots of the eigenvalues of $E$, and $`S=\lambda_1+\lambda_2`$. In the open region
```math
 \lambda_3<\kappa S<\min(\lambda_1,\lambda_2)
```
the **exact** optimal cost is
```math
 3J(E)=u\,\mathrm{tr} E-K(E),\qquad
 K(E)=m\left[S^2+\lambda_3^2/\kappa\right].
```
Here the third eigenvalue is isolated. The formula is smooth even when the first two coincide since their root sum is $`\mathrm{tr}\sqrt E-\lambda_3`$.

To prove the formula diagonalize $E$. Subtracting three times the failure from $`u\,\mathrm{tr} E`$ gives a reward to maximize, summed over Kraus matrices $L$,
```math
 d\,|\mathrm{tr} L|^2+m\sum_{i\lt j}|L_{ij}-L_{ji}|^2 .
```
Choose column weights $`t_1=mS/\lambda_1`$, $`t_2=mS/\lambda_2`$, $`t_3=m/\kappa`$. They obey
```math
 d\sum_i t_i^{-1}=1,\qquad m(t_i^{-1}+t_j^{-1})\le1\quad(i\ne j)
```
with equality for the pair $1,2$. Weighted Cauchy-Schwarz bounds each diagonal or pair reward by the corresponding squared entries weighted by their column's $`t_i`$. Summing gives the upper bound $`\sum_i t_i\lambda_i^2=K(E)`$. With $`z=\lambda_3/(\kappa S)`$ the following two Kraus matrices attain the bound.
```math
 L_0=\mathrm{diag}(z\lambda_1,z\lambda_2,\lambda_3),\qquad
 L_1=\sqrt{1-z^2}
 \begin{pmatrix}
 0&-\lambda_2&0\\ \lambda_1&0&0\\0&0&0
 \end{pmatrix}.
```
Indeed their effect sums to $E$, and the diagonal and pair vectors are proportional to the corresponding reciprocal weights after accounting for the minus sign. The gain over polar correction is $`K-d(\mathrm{tr}\sqrt E)^2=d(\kappa S-\lambda_3)^2/\kappa`$.

**Where can one see the difference?** Label $`\lambda_3`$ the smallest root. In fact polar correction is optimal precisely when $`\lambda_3\ge\kappa S`$. Below this threshold the same two matrices still produce the stated positive gain even if $`\kappa S\ge\min(\lambda_1,\lambda_2)`$, where we make no claim that they are optimal. At or above the threshold use the column weights $`t_i=d(S+\lambda_3)/\lambda_i`$. They satisfy both reciprocal constraints because the largest pair sum of roots is $S$, and the upper bound equals the polar reward $`d(S+\lambda_3)^2`$. Thus all tests that reject every nonidentity channel with positive probability give the same law up to scale in a neighborhood of the scalar shape. The neighborhood can depend on the test. A perturbative check at that shape cannot settle global uniqueness.

**A field separating the laws.** Take the [diagonal homogeneous connections](recordaction.md#4-exact-stationary-fields-that-separate-the-two-rules) with $`X=2P\,\mathrm{diag}(b_i)`$, where $P>0$ now denotes the product of connection coefficients, $`b_i>0`$, $`\sum_i b_i=1`$. Here $X$ is positive definite and primes denote differentiation in the coordinate with $P'=P$. The trace term has zero first variation. The full stationarity condition is $`K_i'+K_i=K(b)`$, with $`K_i`$ the derivative in the $i$-th argument before trace normalization. At any point with $`\sqrt{b_1}=\sqrt{b_2}`$ and $`\sqrt{b_3}<2\kappa\sqrt{b_1}`$ we have $`K_3=m/\kappa`$ constant on a neighborhood. Consequently
```math
 K_3'+K_3-K(b)=m(1/\kappa-2)(b_1+b_2)>0 .
```
Such initial data occur on square-root stationary solutions. Choose $b(0)$ proportional to $`(1,1,\kappa^2)`$ and take the constants $`c_i=\sum_j\sqrt{b_j(0)}/\sqrt{b_i(0)}`$ in the linked reciprocal-sum construction, with the common shift initially zero. Thus the same connection fails the new equation even on a short definite patch. For example the choice $s=0$, $a=3/4$ gives $`\kappa=1/8`$ and $b(0)=(64,64,1)/129$. The residual is $96/43$.

At the endpoint $v=0$, antisymmetric matrices cost nothing. For eigenvalues $`e_i`$ of $E$ satisfying the strict triangle inequalities, take one antisymmetric Kraus matrix per coordinate plane $i,j$ with squared entry $`(e_i+e_j-e_k)/2`$, where $k$ is the remaining axis. Together they realize $E$ in its eigenbasis. Thus $J=0$ on an open region and every field there is stationary. In particular constant unequal $`b_i`$ near $1/3$ work here but fail the square-root equation, whose constant derivatives would all have to agree.

The [Riemannian Einstein implication](recordaction.md#2-what-stationarity-would-imply) still requires varying the field while recalibrating the experiment. These examples separate variational equations. They do not exclude other possible ways to reconstruct a metric. No property of the arithmetic branches has yet required this encoding test or a variational principle.

Run [the exact checks](check_scorechoice.py) with Python 3.9 or newer. See [sample output](scorechoice_results.txt).
