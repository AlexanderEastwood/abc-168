# How much damage can one missing bit do?

A moving detector applies one of two rotations to a whole row of spins, then forgets which. With a single spin a small change of direction can be almost harmless. With enough spins the best possible recovery can fail as badly as guessing the bit. A partial record of the rotation changes the answer.

The formulas below are for a specified noise process and the worst-case error after recovery. They include inputs entangled across all slots and with an untouched reference. There is no encoding into a restricted subspace before the noise. Throughout, the probabilities and candidate operations are known. The realized branch is unknown.

## 1. Results for a single shared choice

For arbitrary independent channels see the [identity-weight formula](identityweight.md). A [separate calculation](collective.md) treats any finite family of rotations shared across many spins, including four ABC momentum settings.

Suppose the known [massive spin rotations](movingprobe.md) are $`W_0,W_1`$, chosen with probabilities $p,1-p$ independently of the input. All $n$ slots receive the same choice. Undo $`W_0`$ on each output, leaving either the identity or $`U^{\otimes n}`$ with $`U=W_0^\dagger W_1`$. Choose a physically irrelevant scalar phase so the eigenvalues of $U$ are $`e^{\pm i\theta}`$, $`0\le\theta\le\pi/2`$.

Let $`\epsilon`$ be the minimum, over all joint trace-preserving quantum recoveries, of the largest trace distance from the original joint input including its reference. Trace distance is one half the trace norm of the difference. Put $`a=\min(n\theta,\pi/2)`$.

**One shared choice, no surviving record.**

```math
 \boxed{\epsilon_{\rm shared}(n)=
 \frac{1-\sqrt{1-4p(1-p)\sin^2 a}}2.}
```

**Independent choices.** For independent draws of the same two rotations, even allowing joint recovery,

```math
 \boxed{\epsilon_{\rm independent}(n)=1-(1-\epsilon_{\rm shared}(1))^n.}
```

For two spins and a fair choice, $`\cos\theta=3/5`$ gives shared error $1/2$ versus independent error $9/25$. At $`\theta=\pi/2`$ it is $1/2$ versus $3/4$. The ordering reverses. For small angles with $`n\theta\ll1`$, the leading shared error is $`p(1-p)n^2\theta^2`$ and the independent one is $`p(1-p)n\theta^2`$.

**One shared choice with a partial record.** On branch $i$ supply an extra register in state $`\rho_i`$, independent of the system given that branch. The record may be quantum and the two density matrices need not commute. Recover the original system, with permission to consume the record. Then

```math
 \boxed{\epsilon=\frac{1-\|p\rho_0+(1-p)e^{2ia}\rho_1\|_1}{2}.}
```

Measuring the record first and choosing a recovery from the outcome attains this bound. At $`a=\pi/2`$ it is exactly the minimum probability of guessing the branch incorrectly. For pure records the best branch-guessing measurement suffices at every angle. With mixed records the optimal measurement can depend on the rotation. With pure records of absolute overlap $c$ the formula is

```math
 \epsilon=\frac{1-\sqrt{1-4p(1-p)c^2\sin^2 a}}2.
```

For $n$ independently prepared copies of the record of the **same** choice, replace $c$ by $c^n$. These records could be prepared by a controller that knows the choice. No copying of an unknown quantum state is needed.

The proofs follow from a general environmental test and a two-branch calculation. The [classical notebook comparison](boostcost.md) concerns a private reference which the device cannot read. Here the extra record is available to the recovery.

## 2. A recovery theorem for dephasing with a readable register

All spaces are finite dimensional. In an orthonormal basis of the input, let the noise have an isometric description

```math
 |j\rangle\longmapsto |j\rangle\,|\beta_j\rangle_{EB},\qquad
 \|\beta_j\|=1,\qquad \sigma_j=\mathrm{tr}_B |\beta_j\rangle\langle\beta_j|.
```

The environment $E$ is lost. The receiver gets the system and $B$, which may be trivial. The smaller the distinctions left in the environment, the easier the recovery. For density matrices use root fidelity $`f(S,T)=\|\sqrt S\sqrt T\|_1`$.

The partial-record example fits this form. Purify each $`\rho_i`$ to $`|\phi_i\rangle_{E'B}`$ and include a branch label with $E'$ in the environment. In the relative eigenbasis choose $`|\beta_j\rangle=\sqrt p\,|0\rangle|\phi_0\rangle+\sqrt{1-p}\,\zeta_j|1\rangle|\phi_1\rangle`$, where $`\zeta_j`$ are the relative unitary eigenvalues.

**Theorem.** For the general isometric noise $`\mathcal N`$,

```math
 \begin{aligned}
 \lambda&=\max_{S\ \mathrm{density\ on}\ E}\min_j f(S,\sigma_j)^2,\\
 \epsilon&=\min_{\mathcal R}\ \sup_{\rho_{AR}}
 \tfrac12\|((\mathcal R\mathcal N)\otimes\mathrm{id}_R)(\rho_{AR})-\rho_{AR}\|_1
 =1-\lambda .
 \end{aligned}
```

Here $A$ denotes the input and $R$ any private reference. Moreover a recovery realizes

```math
 \mathcal R\mathcal N=\lambda\,\mathrm{id}+(1-\lambda)\mathcal D
```

for some channel $`\mathcal D`$. No larger identity weight is possible. This is a decomposition of the corrected channel. It does not give the observer a success flag.

For context, [Bény and Oreshkov, Theorem 1](https://arxiv.org/pdf/0907.5391#page=2) give a general environment duality for worst-case entanglement fidelity. Here the special form of the isometry lets us attain the corresponding **trace-distance** bound exactly, with an identity term of the same weight. The proof below uses the structure of this noise at the step that constructs the recovery.

**Purification fact.** Fix a purification $`|\alpha\rangle_{EF}`$ of $S$, with $F$ as large as needed. Then

```math
 f(S,\sigma_j)=\max_{\|D\|\le1}
 |\langle\alpha|(I\otimes D)|\beta_j\rangle|,
 \qquad D:B\to F .
```

Indeed let $X,Y$ be the coefficient matrices of the two vectors, with row index in $E$. The overlap is $`\mathrm{tr}(X^\dagger Y D^{\mathsf T})`$. Maximizing gives $`\|X^\dagger Y\|_1`$ by singular value decomposition. Since $`XX^\dagger=S`$ and $`YY^\dagger=\sigma_j`$, polar decomposition gives the stated fidelity. A contraction can be extended to an isometry with the same overlap by appending $`\sqrt{I-D^\dagger D}`$ in a fresh orthogonal space. In particular $f$ is concave in $S$. For a mixture of two choices of $S$, combine optimal purifications of each with those of $`\sigma_j`$ using matching orthogonal tags and square-root weights, with phases chosen to add their overlaps.

**Achievability.** Choose $S$ attaining $`\lambda`$. For every $j$ choose an isometry $`V_j:B\to F`$ with overlap exactly $`\sqrt\lambda`$. First adjust phase and scale an optimal contraction down to that value, then extend as above. Control $`V_j`$ coherently on the basis index $j$ without measuring it, keep the system and discard $F$. In the composite isometry each environment vector now has the same projection onto $`\alpha`$. The component along $`\alpha`$ gives $`\sqrt\lambda I`$ as one Kraus operator. The remaining Kraus operators have total effect $`(1-\lambda)I`$. This proves the decomposition and gives error at most $`1-\lambda`$, with any reference.

**Converse.** For nonnegative weights $`w_j`$ summing to one, send the system half of

```math
 |\Psi_w\rangle=\sum_j\sqrt{w_j}\,|j\rangle_A|j\rangle_R.
```

Represent any recovery by an isometry followed by discarding $F$. Its diagonal blocks $`D_j:B\to F`$ are contractions. Projecting the joint output onto the original vector has probability

```math
 \left\|\sum_j w_j(I\otimes D_j)|\beta_j\rangle\right\|^2
 \le \left(\max_S\sum_j w_j f(S,\sigma_j)\right)^2 .
```

Test the vector against any unit $`\alpha`$ and use the purification fact. By concavity and finite-dimensional minimax, minimizing the right side over $w$ gives $`\lambda`$. Equivalently the convex downward closure of the fidelity vectors has a supporting hyperplane with nonnegative normal at the constant vector $`\sqrt\lambda\,\mathbf 1`$. Normalize that normal to obtain the weights. This single yes-or-no projection test therefore detects distance at least $`1-\lambda`$ against every recovery. It also bounds any identity weight by $`\lambda`$.

**Ordinary Schur channels.** For trivial $B$ set $`\beta_j=u_j`$. The noise multiplies the $jk$ matrix entry by $`\langle u_k|u_j\rangle`$. Since squared fidelity is now linear in $S$, another minimax step gives

```math
 \boxed{\lambda=\min_{w}\lambda_{\max}\left(\sum_j w_j |u_j\rangle\langle u_j|\right).}
```

Perfect recovery occurs precisely when all environment states coincide. In this pure case all the vectors must lie on one ray.

## 3. Why independent factors multiply

Independent noise processes of Section 2 have best identity weight $`\prod_i\lambda_i`$ and error $`1-\prod_i\lambda_i`$. Applying the individual recoveries gives the upper bound on error. For the reverse bound use the tensor product of the projection tests just constructed. Even a joint recovery cannot pass all these independent tests with probability above the product.

Here is the short [product argument of Molina and Watrous](https://arxiv.org/pdf/1104.1140#page=8). The pass probability for a fixed test is $`\mathrm{tr}(QJ)`$ for the Choi matrix $J$ of the recovery, with $`Q\ge0`$. In fact expanding in Kraus operators gives a sum of squared amplitudes linear before squaring in each operator, so $Q$ is their coefficient Gram matrix in vectorized coordinates. The maximum and its dual are

```math
 \max_{J\ge0,\ \mathrm{tr}_{\rm out}J=I}\mathrm{tr}(QJ)
 =\min_{I_{\rm out}\otimes H\ge Q}\mathrm{tr}H .
```

Both have strictly feasible points, a scaled identity and a sufficiently large identity respectively. The dual bound uses positive $H$ because $Q$ is positive. For independent tests the matrix $Q$ tensors up to reordering, so the tensor product of optimal dual certificates is feasible. This proves the claim. The assertion concerns passing **all** tests.

## 4. A single binary choice

For any pair of unitary branches, remove the first and diagonalize the relative unitary. Denote its eigenvalues by $`\zeta_j`$ and let $d$ be the distance of their convex hull from zero in the complex plane. With no record the environment vectors can be taken as

```math
 u_j=(\sqrt p,\sqrt{1-p}\,\zeta_j)^{\mathsf T}.
```

The average matrix in Section 2 has trace one and determinant $`p(1-p)(1-|\sum_jw_j\zeta_j|^2)`$. Thus

```math
 \lambda=\tfrac12\left(1+\sqrt{1-4p(1-p)(1-d^2)}\right).
```

The same [spectral arc geometry](https://arxiv.org/pdf/quant-ph/0102064#page=5) appears in discrimination of two unitaries. Here it measures their effect on *recovery*. For $`U^{\otimes n}`$ the phases are $`(n-2j)\theta`$, $`0\le j\le n`$. Before $`n\theta`$ reaches $`\pi/2`$, the midpoint of the chord joining the two extreme eigenvalues is the closest point of the hull. At $`m=\lceil\pi/(2\theta)\rceil`$ for nonzero $`\theta`$, the $m+1$ points have no circular gap larger than $`\pi`$ because $`2\theta\le\pi`$ and $`2m\theta\ge\pi`$. Their hull contains zero. Larger $n$ contain a rotated copy of this set. Consequently $`d=\cos a`$, proving the shared formula. The independent formula follows from Section 3.

## 5. What a partial record buys

Write $`P=p\rho_0`$ and $`Q=(1-p)\rho_1`$. Set $C=P+e^{2ia}Q$. For achievability choose a unitary $D$ with $`\mathrm{tr}(DC)=\|C\|_1`$ by polar decomposition and measure its spectral projectors $`M_l`$. Let $`p_l=\mathrm{tr}(M_lP)`$ and $`q_l=\mathrm{tr}(M_lQ)`$. Then

```math
 \sum_l |p_l+e^{2ia}q_l|=\|C\|_1.
```

The triangle inequality gives at least the right side using the eigenphases of $D$. Conversely aligning these complex terms gives another unitary on those same projectors whose trace pairing cannot exceed $`\|C\|_1`$. Use the no-record recovery for the conditional prior in each nonzero outcome. The resulting identity weights, including outcome probabilities, sum to $`(1+\|C\|_1)/2`$ by Section 4.

**Converse before saturation.** For $`a<\pi/2`$ take two eigenvectors with relative phase separation $2a$ and use their equal-weight entangled test from Section 2. Let $`D_1,D_2`$ be the recovery's diagonal contractions on the record. The two diagonal terms of the pass probability each contribute at most $1/4$. The two cross terms together contribute at most $`\|C\|_1/2`$ since they are the real part of a trace pairing with $`D_1^\dagger D_2`$ divided by two, ordering the indices to give phase $2a$. This matches the constructed operation.

**Converse at saturation.** Take weights with $`\sum_j w_j\zeta_j=0`$. For this entangled test the two branch pass effects on the record are $`T_i^\dagger T_i`$ where

```math
 T_0=\sum_j w_jD_j,\qquad T_1=\sum_j w_j\zeta_jD_j.
```

The coefficient vectors $`(\sqrt{w_j})_j`$ and $`(\sqrt{w_j}\bar\zeta_j)_j`$ are orthonormal. Applying Bessel's inequality to the array $`(\sqrt{w_j}D_j v)_j`$ for every $v$ gives $`T_0^\dagger T_0+T_1^\dagger T_1\le I`$. These effects can be completed to a binary measurement, so the pass probability cannot exceed the best branch-guessing probability. Maximizing $`\mathrm{tr}(Q)+\mathrm{tr}(M(P-Q))`$ over $`0\le M\le I`$ by projecting onto the positive part gives $`(1+\|P-Q\|_1)/2`$ as needed.

Finally for two pure records restrict $C$ to their span, padding to two dimensions if necessary. Then $`\|C\|_1^2=\mathrm{tr}(C^\dagger C)+2|\det C|`$, and $`|\det C|=p(1-p)(1-c^2)`$. This gives the pure-record expression in Section 1.

**Which measurement should the receiver make?** For two-dimensional records and invertible $C$ the polar optimizer is

```math
 D=\frac{C^\dagger+\xi\,\mathrm{adj}(C)}{\|C\|_1},
 \qquad \xi=|\det C|/\det C.
```

Substitute the singular value decomposition using $`\xi\,\mathrm{adj}(C)=|\det C|C^{-1}`$. Each singular value in the polar numerator is then the sum of both. For pure records, $z=e^{2ia}$ gives $`\xi=\bar z`$ and the numerator becomes

```math
 (1-p+p\bar z)I+(1-\bar z)(P-Q).
```

Thus measuring $P-Q$ suffices regardless of $a$. In the degenerate pure cases of coincident records or a known branch, the record can be ignored.

For a contrasting mixed example choose

```math
 P=\begin{pmatrix}1/2&0\\0&0\end{pmatrix},\qquad
 Q=\begin{pmatrix}1/4&1/8\\1/8&1/4\end{pmatrix}.
```

At saturation an optimal measurement must refine the two eigenspaces of $P-Q$, since the positive and negative eigenvalues are strict. Indeed with any fixed measurement, the maximum pass probability is the sum of the individual conditional maxima weighted by outcome probabilities. The entangled tests above depend only on the unitary pair and apply to every posterior simultaneously. At saturation this is just optimal guessing from those outcomes.

At $`a=\pi/4`$ we have $`\det C=-3/64+i/8`$, so $`\xi\ne-i`$. Now the polar numerator does not commute with $P-Q$. In fact its commutator with $P-Q$ is $`-(1-i)(1-i\xi)[P,Q]`$. A measurement refining the eigenspaces of $P-Q$ could attain the bound only if phases on those two eigenspaces realized the optimal trace pairing, by the same conditional test and phase-alignment argument. But for invertible $C$ the unitary attaining the positive real optimum is unique by singular value decomposition. This rules out a common optimal measurement for these two angles.

## 6. What sharing costs

For distinct rotation channels and both branches of positive probability, a perfect binary correction record must have orthogonal supports. This follows from the pure-state formula by decomposing the two mixed states into pairs of pure components and using convexity of the norm. Conversely the receiver can read orthogonal labels exactly.

In the [three-station ATG task](raymemory.md), requiring all stations to hold the same exact classical label with $N$ values costs $`(P_{\rm tri}/2)\log_2 N`$ for triangle perimeter $`P_{\rm tri}`$. For $n$ independent full-support binary choices at nontrivial rotations there are $2^n$ distinct product channels. Two strings differing on a slot give different channels, since the reduced outputs can differ on that slot. Any perfect correction message must separate them, since merging even a pair would require perfect binary recovery without a distinguishing record. Indeed an exact identity channel is extreme, as its Choi matrix has rank one, so a recovery perfect on an average must be perfect on each component. For a single shared choice $N=2$ suffices. Thus the costs are $`nP_{\rm tri}/2`$ and $`P_{\rm tri}/2`$ for these exact labels.

This pricing does not quantify the cost of distributing nonorthogonal quantum states. A smaller exact label can coexist with a larger error after the label is lost.

## 7. A conditional clock test from a lost momentum bit

Suppose a lab of [candidate metric](spinclock.md) $g$ travels for proper time $s$, comparing endpoint frames by the spin connection of $`h=e^{2\omega}g`$. On a $g$-geodesic of velocity $u$, let $`A_u`$ be the spatial gradient of $`\omega`$ in the lab frame. The half-rapidity vector of the [moving particle model](movingprobe.md) is $`b=-sA_u/2+O(s^2)`$. Give the two alternatives fixed initial momentum settings $`t_0,t_1`$ in its half-rapidity coordinates, $`|t_i|<1`$. Both use the same transport matrix $L$.

After removing the common rotation the branch matrices have expansions $`I+i(b\times t_i)\cdot\boldsymbol\sigma+O(s^2)`$ by the moving particle formula. Their relative spinor eigenangle therefore satisfies

```math
 \theta(s)=s\kappa+O(s^2),\qquad
 \kappa=\tfrac12|A_u\times(t_1-t_0)|.
```

Take $`0\lt p<1`$ fixed. Without a surviving branch record, one spin has error $`p(1-p)\kappa^2s^2+O(s^3)`$. Thus demanding $o(s^2)$ recovery error in two such experiments with nonparallel momentum differences forces $`A_u=0`$. Two distinct free-fall velocities at each event then force $`d\omega=0`$, since it is proportional to each velocity's metric dual. This compares reversible spin rotations after discarding their momentum label. It never asks a qubit to undergo a nonunitary normalized boost.

For a quantitative version write $`d_i`$ for the unit momentum differences and $`\ell_i`$ for the limiting ratios of the one-spin errors to $s^2$, each divided by $`p(1-p)|t_1-t_0|^2/4`$ for its own pair. Then

```math
 (1-|d_1\cdot d_2|)|A_u|^2\le\ell_1+\ell_2.
```

The smallest eigenvalue of $`2I-d_1d_1^{\mathsf T}-d_2d_2^{\mathsf T}`$ gives this sharp factor. Orthogonal differences, available on opposite edges of a regular tetrahedron, maximize it.

**An alternative with vanishing total error.** Let $n$ grow while $`ns\to T`$ for fixed $`0\lt T<\infty`$. Independent choices have error tending to zero for every gradient. With one shared random choice, the limit is

```math
 \frac{1-\sqrt{1-4p(1-p)\sin^2(\min(T\kappa,\pi/2))}}{2}.
```

It vanishes exactly when $`\kappa=0`$. Thus even the demand that total error merely vanish would select the clock under this scaling and the same directional coverage. An increasing number of simultaneous probes, arbitrary entangled inputs and the common unknown bit are real extra assumptions. A readable perfect bit or enough separately supplied partial records of the same choice removes this obstruction.

**What the error reveals when it is nonzero.** In one lab take the four [tetrahedral directions](spinrays.md) of the ABC design at three as possible momentum settings of equal nonzero magnitude. The six pair differences point along $`(e_i\pm e_j)/\sqrt2`$ for $`i\lt j`$ in suitable axes. The measured quantity here is the leading coefficient of the *optimal* one-spin error. Divide by $`p(1-p)|t_1-t_0|^2/4`$. Writing $`A=A_u`$ and $`G=AA^{\mathsf T}`$ gives

```math
 m_{ij}^{\pm}=\mathrm{tr}(G)-\tfrac12(G_{ii}+G_{jj}\pm2G_{ij}).
```

All six determine $G$. Their sum is $`4\mathrm{tr}(G)`$, each pair sum is $`\mathrm{tr}(G)+G_{kk}`$ with $k$ the missing coordinate, and $`m_{ij}^- -m_{ij}^+=2G_{ij}`$.

This is real phase retrieval by plane projections. The general sharp count in three dimensions is known from [Edidin](https://arxiv.org/abs/1506.00674). In this particular six-element design **any five suffice**, and no four momentum differences work universally in one lab. Omitting one reading leaves a one-dimensional kernel on symmetric matrices. For a missing $`m_{12}^+`$, a generator has diagonal $(-1,-1,3)/4$ and off-diagonal entry $`G_{12}=G_{21}=-1/2`$ with others zero. It is invertible, whereas a difference of two rank-one matrices has rank at most two. Other omissions differ by permutations and signs.

Conversely any four such tests with arbitrary unit directions $`d_i`$ are the linear readings against $`I-d_i d_i^{\mathsf T}`$ and leave a kernel of dimension at least two. A two-dimensional pencil contains a nonzero singular member since the determinant is odd on its unit circle. A semidefinite member in the kernel can have rank at most one, as its range lies along every $`d_i`$. Thus the singular member is either rank one or indefinite of rank two. By spectral decomposition it is a difference $`AA^{\mathsf T}-A'A'^{\mathsf T}`$, allowing a zero vector. This proves ambiguity.

These experiments determine each local spatial gradient up to sign. Three distinct future unit lab velocities determine the whole covector up to one sign. Two candidate covectors agree up to sign in each lab's spatial restriction, and some sign recurs twice. Their signed difference annihilates two different spatial hyperplanes, so vanishes. Two lab velocities $u,v$ alone can confuse $`u^\flat+v^\flat`$ with $`u^\flat-v^\flat`$, where $`\flat`$ denotes metric duality. This ambiguity for reconstruction does not affect the two-velocity zero test.

The clock argument assumes the same $L$ across different momentum settings. This holds for a specified comparison of frames. Different freely propagating particles need not traverse the same spacetime path. The readout also assumes access to a worst-case recovery benchmark, which is more than a handful of spin measurements. No law of nature requires insensitivity to a missing momentum record. On a branch where other hypotheses already supply an Einstein $h$, a constant $`\omega`$ gives an Einstein clock up to scale. The analysis does not produce that branch or the gravitational action independently. There is no claim of experimental confirmation or priority.

Run [the finite checks](check_sharednoise.py) for the [results](sharednoise_results.txt). They cover example certificates, phase thresholds, record measurements, the two-slot comparisons and tetrahedral reconstruction. The recovery and tensor arguments are analytic.
