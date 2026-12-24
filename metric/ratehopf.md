# How long could the rotation averages take?

The [dense Hopf assignment](densehopf.md) gives a random walk with asymptotically uniform rotations, even conditioned on a prescribed permutation of the 168 records. Here is a fully explicit upper bound for averaging any fixed tensor degree. The bound is deliberately conservative. It controls averages of polynomial observables, leaving arbitrarily fine tests of the rotation unrestricted.

## 1. Statement

Choose one primitive parent, with complex outer-child angles $z,w$ as in the assignment. Write $p$ for the smallest of the three fixed positive move probabilities. For integer $`d\ge1`$ put
```math
 \delta_d=\min_{0<|j|+|k|\le d}|1-z^{98j}w^{98k}|,\qquad
 N_d=\left\lceil\frac{8\cdot5960^2}{p\,\delta_d^2}\right\rceil.
```
The minimum is over integers, and $`\delta_0=2`$ by convention. Independence of the angles ensures positivity. The squared gaps are rational.

After $n$ moves write $Y$ for the rotation, $P$ for the permutation and $`\Pi_d`$ for the uniform rotation average of $`Y^{\otimes d}`$. Let $K$ be the permutation image, $`m=|K|=115248`$ and $`e_d=2^{-\lfloor n/N_d\rfloor}`$. For any $`b\in K`$,
```math
 \left|\Pr(P=b)-1/m\right|\le e_0,
 \qquad
 \left\|\mathbb E[Y^{\otimes d}\mid P=b]-\Pi_d\right\|
 \le \frac{e_d}{1/m-e_0}\quad\text{if }e_0<1/m.
```
Norms are Euclidean operator norms. The conditional statement includes return of every record. With equal probabilities and the root triangle as parent, $`N_1=275300695`$ and $`N_2=87957537116`$. For instance $`25N_1`$ steps suffice to guarantee a conditional first moment of norm below $0.01$. The uniform first moment vanishes as there is no fixed vector. The bound covers arbitrary parents and positive probabilities with the indicated constants. A [finite calculation](walkmix.md) brings the first-moment estimate down to 25 steps for this particular example.

One smaller number is exact. **Every permutation in $K$ is reachable in at most thirteen forward moves. Exactly 419 require thirteen.** This concerns reachability, independent of the rotation averaging time.

## 2. The cost of nearly sharing an eigenvector

Use the degree-$`d`$ joint representation on the tensor space times the regular permutation space of $K$, as in the [walk proof](densehopf.md#4-a-random-walk-using-only-forward-moves). Write $A,B,C$ also for the joint unitary matrices, $S=A^{-1}B$ and $D=B^{-1}C$. Let $M$ be their probability-weighted mean. Suppose $v$ is a complex vector, $`|\lambda|=1`$ and
```math
 \epsilon=\max_{L=A,B,C}\|Lv-\lambda v\|.
```
Then $`\|Sv-v\|,\|Dv-v\|\le2\epsilon`$. The identity $ADAD=1$ gives
```math
 \|A^2v-v\|=\|Av-DADv\|
 \le \|(I-D)Av\|+\|(I-D)v\|\le 6\epsilon
```
by replacing $Av$ by $`\lambda v`$ in the first difference. Separately,
$`|\lambda^2-1|\,\|v\|\le6\epsilon`$ since $DADv$ is within $`5\epsilon`$ of $`\lambda v`$ and $A^{-1}v$ is within $`\epsilon`$ of $`\lambda^{-1}v`$.

First restrict to the orthogonal complement of the space fixed by all pure rotations. It is invariant under the joint representation. By telescoping,
```math
 \|A^{98}v-v\|\le294\epsilon.
```
The permutation part of this power is trivial. The two commuting coordinate rotations in planes 12 and 34 have a common orthonormal complex eigenbasis, with weights $`(\pm1,0),(0,\pm1),(0,0)`$ in degree one. Tensor products add the weights. Hence $v$ is within $`294\epsilon/\delta_d`$ of a vector fixed by both circles, since every nonzero weight has an eigenvalue for $A^{98}$ separated from one by at least $`\delta_d`$. Any pure rotation in either plane therefore moves $v$ by at most $`588\epsilon/\delta_d`$.

Conjugating by $S$ gives the same bound plus $`4\epsilon`$ for planes 45 and 23, at most $`596\epsilon/\delta_d`$ since $`\delta_d\le2`$. Any rotation in five dimensions is a product of at most ten adjacent-plane rotations by the column elimination proof. Averaging the resulting displacement bound over rotations, whose average on this subspace is zero, gives
```math
 \|v\|\le5960\epsilon/\delta_d .
```

Next restrict to the pure rotation fixed space orthogonal to the joint fixed space. Here $A^{49}=1$. Consequently $`|\lambda^{49}-1|\,\|v\|\le49\epsilon`$. Using $`49-24\cdot 2=1`$ gives $`|\lambda-1|\,\|v\|\le193\epsilon`$, so each forward move displaces $v$ by at most $`194\epsilon`$. Every permutation is reachable in at most 13 moves, so the uniform finite average gives
```math
 \|v\|\le2522\epsilon\le5960\epsilon/\delta_d .
```

**Finite certificate.** Work on pair matrices modulo 49, identifying the two signs as in the order calculation. Starting with the identity, repeatedly multiply the newest layer on the left by each of the three moves and discard every previously encountered matrix up to sign. Inductively each new layer has exactly the indicated minimum distance. The [checker](check_ratehopf.py) gives these nonempty layer sizes beginning at distance zero,
```math
 1,3,9,27,81,243,729,2175,6327,16672,34711,40607,13244,419.
```
Their sum is 115248. The last nonempty layer is number 13.

## 3. An estimate on powers without assuming normality

Work separately on either of the two invariant subspaces above. On the unit circle in the complex plane form
```math
 f(\lambda)=\sum_{j=0}^{N-1}\lambda^{-j} M^j v .
```
Integrate with uniform probability on that circle. Applying the previous bound pointwise to $f$, weighting by the move probabilities $`p_L`$, gives
```math
 p\,(\delta_d/5960)^2 \int\|f\|^2
 \le\sum_L p_L\int\|Lf-\lambda f\|^2
 =2\|v\|^2.
```
Indeed the two norms before the cross term contribute $`2\sum_{j=0}^{N-1}\|M^jv\|^2`$. After averaging the moves the cross term uses $Mf$ and $`\lambda f`$. Orthogonality of integer powers on the circle cancels all terms with indices 1 through $N-1$. Since $M$ is a contraction, $`\int\|f\|^2\ge N\|M^N v\|^2`$. Taking $`N=N_d`$ shows that every block of $`N_d`$ steps decreases the norm by at least a factor of two on each of the two subspaces.

Together the subspaces are the orthogonal complement of the joint fixed space. Thus on this complement $`\|M^n\|\le e_d`$. For degree zero the matrix entry from identity to $b$ proves the probability estimate. For degree $d$, the same block between the permutation basis vectors is the unnormalized expectation of $`Y^{\otimes d}`$ on $P=b$. On vectors fixed by all rotations the conditional average is already the identity. On their orthogonal complement the unnormalized block has norm at most $`e_d`$. Dividing by the probability proves the conditional bound.

Run **python3 -I -B metric/check_ratehopf.py** for the [finite certificate and exact gaps](check_ratehopf.py) and [output](ratehopf_results.txt).
