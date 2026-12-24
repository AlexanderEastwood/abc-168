# Reading the signed motion when every path is known

Imagine a detector that writes down the route of every particle. That can erase the interference pattern of a single particle. **The hidden motion in these two solutions is still readable, even when we tell each particle in advance which path to take.** Send labelled spins in two groups. Give the groups a shared orientation at the start and compare their orientations at the finish. The starting and finishing laboratories need no common gauge frame.

In this ideal model neither a superposition of paths nor entanglement between the groups is necessary for the best rate. Correlations *within* each group can improve precision. Erasing the shared orientation altogether can erase every bit of the signal.

## 1. Statement and scope

Use the two [null-wave families](silent.md), the known preparation and forward-arm controls in [the precision analysis](precision.md). A spin means the two-level band in the model. We postulate quantum state preparation, unitary transport on prescribed curves, measurements by the Born rule and identical repeatable external fields. We neglect backreaction, losses and control costs. The claims concern information in those transports.

Write $s>0$ for the regularity of the unknown profile $`\alpha`$, $r=1-1/p$ (replace $`p<2`$ by $2$ for a finite $v$ interval) for the angular velocity budget exponent and $d=s+2+r$. Count each distinguishable spin traversing a forward arm once as one use. A controlled choice of paths on a single spin also counts as one use. Among $N$ uses consider the following experiments.

* In each batch the particles travel in parallel. Allow the input to be any mixture of products of groups of at most $K$ particles, with $`1\le K\le N`$. A group can entangle its spins, path labels and local ancillary registers. Every ancillary register belongs to a group. This is a bound on entanglement depth at the entrance to the parallel transports.
* The batch may have any joint readout. Later batches may depend on earlier classical data. Each batch starts fresh, with no quantum memory from previous batches. The total particle budget applies on every history.
* Paths can be predetermined or selected coherently from an allowed list. Each use acts as the direct sum of the transports on its path labels. There are no other $`\alpha`$-dependent operations. The distribution of the reported transcript must be unchanged by arbitrary consistent frame replacements $`U_c\mapsto S(y) U_c S(x)^{-1}`$ for each path $`c:x\to y`$, with one $S$ per event. Thus the only calibration between distant gauge frames comes from the transports themselves.

The minimax root-mean-square error for $`\alpha(u_*)`$ at a fixed interior point satisfies

```math
\boxed{\quad R_{N,K}\asymp (NK)^{-s/(2d)}.\quad}
```

Constants are uniform in $K$, for fixed preparation, regularity and budgets. The lower bound allows coherent path choices with perfectly calibrated path phases. The upper bound works even with arbitrary unobserved scalar phases per particle and perfect records of its path, provided those records depend only on the assigned path and leave the spin and its internal coherences untouched. It uses fixed assignments, inputs separable between arms and readout local to each arm with classical comparison.

For Lipschitz motion and a finite $v$ budget, this ranges from $N^{-1/7}$ with fully separable input to $N^{-2/7}$ with unrestricted depth. These are asymptotic error laws without a guarantee of useful laboratory sensitivity. For unrestricted depth the lower bound survives general sequential quantum processing as well.

## 2. Why losing a sign is harmless here

For transports $U,V$ with common endpoints put

```math
g=UV^{-1},\qquad t=\tfrac12\mathrm{tr}g,\qquad x=t^2,\qquad
\chi_1(g)=\mathrm{tr}R(g)=4x-1,
```

where $R$ is the ordinary three-dimensional rotation on imaginary quaternions. The scalar $t$ is real. For a predetermined route the replacements $`U\to -U`$ or $`V\to -V`$ act only by overall phases on the batch. Even a perfect measurement cannot generally recover the sign of $t$ from these assignments.

However, **all** comparisons in the [short excursion construction](wilson.md#8-forward-comparisons-with-bounded-travel) and its [higher-order extension](precision.md) may be chosen with $`t\ge1/2`$. Each relative factor $Z$ obeys $`\|Z-I\|\le\int\|W\|du`$ by unitarity. The moving-frame generator $W$ is uniformly bounded even if the path has a large angular derivative. The product bound is the sum for at most three short excursions. Choose the two reference durations sufficiently short, then take sufficiently small moving scales. The reference cross product still has a strictly positive uniform lower bound for those fixed durations. The estimate holds for both reference choices and for their chronological products with each test.

Thus one can clip a noisy $x$ to $[1/4,1]$ and take its positive square root, with error at most the original error in $x$. Chronological products recover oriented triples in a common frame, and the [signed formulas](wilson.md) then determine $`\alpha`$. This local argument does not lift general projective holonomies around large loops.

## 3. Two particles suffice for one noisy comparison

For one spin on each path, prepare their singlet and test whether it returns. Simultaneous equal rotations fix the singlet and its one-spin marginal is maximally mixed. Hence the amplitude is $`\mathrm{tr}g/2`$ up to overall phase, and the return probability is $x$. This is the two-qubit test of Andersson, Jex and Barnett for [comparing unitaries, equations 21–26](https://arxiv.org/pdf/quant-ph/0208153#page=6).

One can even dispense with entanglement. At the source draw a common uniformly random unit vector $a$ and independently prepare both spins pointing along it. At the destination draw another independent common random axis $b$ and measure each Pauli spin along $b$. Keep the product $`Y=\pm1`$ of the two results. Using the second moments of $a,b$ gives

```math
\mathbb E Y=\mathbb E[(b^\top R(U)a)(b^\top R(V)a)]
=\tfrac19\mathrm{tr}(R(U)^\top R(V))=\frac{4x-1}{9}.
```

The estimator $(1+9Y)/4$ is unbiased with bounded variance. Uniform draws from the six signed coordinate axes in each laboratory have the same moments. One can discard the directions and keep only $Y$, whose entire law is frame independent.

### Why a single bit can be statistically complete

Fix these two arms with distinct initial and final events. Allow one use of each channel in parallel and demand frame-independent output probabilities. **Every such experiment, even with quantum ancillas, can be simulated by classical processing of the singlet return bit.** This concerns channels on assigned paths, with no coherent choice of whether to use either channel.

To see this, a common source frame change sets $V=I$ and $U=g$. The remaining simultaneous conjugations act on $g$ by conjugation. In a Pauli basis the first spin channel acts as $`1\oplus R(g)`$. Each probability is linear in this channel since it is used once. Conjugation averaging, which preserves the probabilities, replaces $R(g)$ by $`\chi_1(g) I_3/3`$. Thus all probabilities are affine functions of $x$. They are nonnegative and sum to one even at $x=0$ and $x=1$, since the averaged experiment is a valid procedure on arbitrary unitaries. Given the return bit, sample from the corresponding endpoint distribution. The resulting law is exactly the original one.

There is a sharper statement for two spins with no extra quantum registers, **separable inputs and separable measurement effects**, allowing shared classical randomness. Every such experiment can be simulated by the one bit $Y$ of the common-axis test. Independently average the source and detector frames. For each classical preparation branch the twirled state and effects take the form

```math
\rho=\tfrac14(I+c T),\qquad E_i=a_i I+b_i T,\qquad
T=\sum_{\nu=1}^3\sigma_\nu\otimes\sigma_\nu,
```

since simultaneous rotation kills the single-spin vectors and makes the correlation matrix scalar. The Pauli matrices are $`\sigma_\nu`$. Here $`\sum_i a_i=1`$, $`\sum_i b_i=0`$. On a product state the expectation of $T$ is a dot product of two Bloch vectors, with absolute value at most one. Apply this to the separable state and normalized nonzero effects to get $`|c|\le1/3`$ and $`|b_i|\le a_i/3`$. The probabilities are $`a_i+b_i c\,\chi_1(g)`$. Given $`Y=\pm1`$, choose outcome $i$ with probability $`a_i\pm9 b_i c`$. These numbers are nonnegative, sum to one and give the required probabilities after averaging. Finally mix over the classical branches. The same argument applies to outcome sets by using the corresponding effects.

In particular every possible outcome of a fully separable test at one $x$ remains possible at every $x$, since both signs of $Y$ always have positive probability. A failed singlet test can certify $`x<1`$ in one shot. Related work treats [unambiguous channel comparison](https://arxiv.org/abs/0809.4401) and [optimal decisions with multiple uses](https://arxiv.org/abs/2208.12519).

## 4. An unbiased high-precision comparison

First give a useful construction that entangles the arms. Section 5 removes this requirement. Take $m=2L+1$ spins per arm, $`L\ge0`$. Allow the spins to be individually labelled. Use one copy of each spin $`j=\ell+1/2`$ for $`\ell=0,\ldots,L`$ on each arm. A symmetric tensor of $2j$ spins with the remaining spins paired into singlets realizes each required representation. Different $j$ have orthogonal total-spin subspaces. Write $`D_j`$ for the unitary representation, $`d_j=2j+1`$ and $`\chi_j=\mathrm{tr}D_j`$.

Prepare a coherent superposition of normalized singlets coupling matched spins $j$ on opposite arms with weights

```math
a_\ell=\sqrt{\frac{2}{L+2}}\sin\frac{\pi(\ell+1)}{L+2}.
```

These sum in square to one. Identify the second carrier with the dual via the invariant spin pairing. The singlet then corresponds to the identity matrix divided by $`\sqrt{d_j}`$ in the space of matrices with Hilbert–Schmidt inner product. The arms multiply matrices on the left by $`D_j(U)`$ and on the right by $`D_j(V)^{-1}`$. This identity uses only forward evolution. The output therefore has blocks $`a_\ell D_j(g)/\sqrt{d_j}`$.

Use a positive operator valued measurement with rank-one density formed from the vector with blocks $`\sqrt{d_j}D_j(H)`$ for $`H\in SU(2)`$ against normalized Haar measure. It integrates to the identity on the chosen direct sum by orthogonality of matrix entries. Complete the measurement arbitrarily off that space. Its density of outcomes is

```math
p(H\mid g)=\left|\sum_{\ell=0}^L a_\ell\chi_{\ell+1/2}(H^{-1}g)\right|^2 .
```

Keep only $`\chi_1(H)`$. A common rotation at the source fixes the input and a common rotation at the detector conjugates $H$, preserving this statistic. The formula is the same character mechanism as in [Hayashi's unitary estimation analysis, equation 17](https://arxiv.org/pdf/quant-ph/0407053#page=10).

The error $H^{-1}g$ has a conjugation-invariant law. Use $`\chi_1\chi_j=\chi_{j-1}+\chi_j+\chi_{j+1}`$ for the spins here, with $`\chi_{-1/2}=0`$. Character orthogonality gives

```math
3b_m:=\mathbb E\chi_1(H^{-1}g)
=1+2\sum_{\ell=0}^{L-1}a_\ell a_{\ell+1}
=1+2\cos\frac{\pi}{L+2}.
```

The last step uses the sine addition identity and zero boundary values at $`\ell=-1,L+1`$. By rotational symmetry the mean error rotation is $`b_m I_3`$, so $`\mathbb E R(H)=b_m R(g)`$. In particular $`b_m\ge1/3`$. The unbiased estimate

```math
X=\frac{1+\chi_1(H)/b_m}{4}
```

has variance $O(m^{-2})$ uniformly over $g$. Indeed $`\mathbb E\|R(H)-b_m R(g)\|_F^2=3(1-b_m^2)`$, hence $`\mathrm{Var} X\le 9(1-b_m^2)/(16 b_m^2)`$ by Cauchy–Schwarz. This unbiased estimate also works when averaging over surviving groups in the [loss experiment](loss.md).

## 5. No entanglement between the two arms

Give each arm $M=m+2$ spins. Within that arm use the same spins $j$ as above, omitting the highest spin $M/2$. Each carrier now occurs at least $`d_j`$ times. Indeed with $`k=M/2-j\ge1`$ the multiplicity is

```math
\binom Mk-\binom M{k-1}
=d_j\frac{\binom Mk}{M-k+1}\ge d_j .
```

The first equality for the multiplicity follows by counting states of magnetic weight $j$ and subtracting the count of weight $j+1$. This provides an internal second matrix index in each arm, unaffected by its collective rotation. The device follows [Bagan, Baig and Muñoz-Tapia, equations 10–14](https://arxiv.org/pdf/quant-ph/0405082#page=3). No additional particles must stay at the source.

In each arm identify the selected carrier and multiplicity spaces with matrices. The preparation now has blocks $`a_\ell D_j(A)/\sqrt{d_j}`$ for a common Haar random rotation $A$ drawn at the source. Conditioned on $A$, take the product of the two preparations. Discard $A$. The resulting mixture is invariant under simultaneous source rotations and separable across the two arms. The two arms evolve only by left multiplication, giving conditional signals for $UA$ and $VA$.

Independently perform the measurement of section 4 **within each arm**, with outcomes $`H_1,H_2`$. Compare the results classically at the common endpoint. The two conditional mean rotations are $`b_m R(UA)`$ and $`b_m R(VA)`$. Consequently

```math
\mathbb E R(H_1H_2^{-1})=b_m^2 R(g).
```

Keeping the trace makes the measurement invariant under the shared destination frame change. Use the estimator and variance bound of section 4 replacing $H$ by $`H_1H_2^{-1}`$ and $`b_m`$ by $`b_m^2`$. The variance remains $O(M^{-2})$. If a finite record is desired, randomly round the resulting estimate to adjacent grid points spaced $1/M$ with probabilities preserving its mean. It is bounded by a fixed constant before rounding. This adds at most $1/(4M^2)$ to the variance and requires only $`O(\log(M+1))`$ bits for the record.

## 6. Error upper bound

Divide the particle budget between the fixed number of required comparisons as in the [statistical construction](precision.md). A comparison receiving $n$ particles uses the largest odd $`M\le\min(K,\lfloor n/2\rfloor)`$ and $`\lfloor n/(2M)\rfloor`$ independent pairs of groups. Use section 5 for $`M\ge3`$ and section 3's separable test for $M=1$. Since $n$ is a fixed fraction of $N$ up to rounding and $`K\le N`$, we have $`M\asymp K`$. Average the unbiased estimates of $x$ before clipping. The variance is $O(1/(nM))=O(1/(NK))$, also conditionally on earlier classical choices.

Convert each estimate to $t$ as in section 2. Use the calibrated, clipped reconstruction in [the precision analysis](precision.md). A bad calibration has probability $O((NK)^{-1})$ by the second moment bound and fixed calibration margins. On good calibrations the root-mean-square error is bounded by a constant times

```math
h^s+(NK)^{-1/2}h^{-2-r}.
```

Setting $h=(NK)^{-1/(2d)}$ proves the upper bound. No unbiasedness of the final nonlinear estimator is required.

## 7. Matching lower bound

Use the two profiles separated by a constant times $h^s$ in [the precision analysis](precision.md). The two smooth frame changes constructed there put **all** admissible individual transports within operator norm $`\Delta=C h^d`$ of the corresponding transports for zero profile. They are simultaneous changes of frame, including at interior endpoints. We may make them because the reported laws are invariant. Equivalently one may restrict all endpoints to lie outside the bump, where the changes are the identity. A controlled path choice has the same bound because its operation is block diagonal. This comparison is for ideal arms, allowing the estimator the advantage of calibrated phases.

Take any particular conditional batch input, in the changed frames with the experimental protocol kept fixed. First consider a product of pure group states with group sizes $`k_i\le K`$. The two outputs for group $i$ differ in norm by at most $`k_i\Delta`$ by telescoping the product of unitaries, with its ancillas carried along. Their absolute overlap is at least $`1-k_i^2\Delta^2/2`$. The total absolute overlap is the product and thus at least

```math
1-\tfrac12\Delta^2\sum_i k_i^2
\ge 1-\tfrac12\Delta^2 K n
```

for a batch of $n$ particles. Any measurement has classical affinity $`\int\sqrt{dP\,dQ}`$ at least this large, by Cauchy–Schwarz applied to each measurement effect and the triangle inequality. The bound passes to mixtures by concavity, or by exposing the same mixture index to both experiments. This direct two-input argument parallels the familiar [entanglement-depth bounds for Fisher information](https://arxiv.org/pdf/1006.4366#page=3).

Iterating conditional affinities gives a transcript affinity at least $`1-\Delta^2 K N/2`$. For adaptive batch sizes this follows by induction on remaining budget, since the first batch uses $n$ particles and every continuation has budget at most $N-n$. Choose $h$ a sufficiently small fixed multiple of $(NK)^{-1/(2d)}$. The affinity stays close to one, so total variation stays bounded away from one. The two-input testing argument in [the precision analysis](precision.md) gives the asserted minimax lower bound.

For an unrestricted sequence of $N$ queries with intermediate quantum operations, one can also telescope the entire protocol after purifying the controls and deferring measurements. Equivalently, each query adds at most $`\Delta`$ to trace distance and field-independent channels cannot increase it. Thus $h$ a small multiple of $N^{-1/d}$ yields the same lower bound as $K=N$. This last statement requires the same invariance and counts each call separately. The upper bound already uses forward paths alone.

## 8. Where the signal can disappear

* In the [single-particle interference test](precision.md), let orthogonal records mark the two arms and discard those records. For the prescribed maximally mixed spin without an accessible purification the remaining path and spin state is $`I_2/2\otimes I_2/2`$ for **every** $U,V$. No number of repetitions of that test recovers the profile.
* With predetermined paths, if the whole input is invariant under **independent** rotations on the two groups, $`U^{\otimes M}\otimes V^{\otimes M}`$ leaves the state unchanged. This includes using independent source twirls in section 5. Similarly, independently randomizing the two detector frames before any comparison removes the dependence on the transports. The common frame average at either end retains a relation between the groups.
* A path record that also measures the internal spin, resolves its spin sector, perturbs the field or absorbs the particle can change these conclusions. The assumptions state exactly which coherences are available. Nothing here establishes an interpretation of quantum mechanics or derives the Born rule.

## 9. Reproduction

Run `python3 -I -B metric/check_spins.py`. The [checks](check_spins.py) cover the two-particle identities, spin multiplicities, character integrals, unbiased estimates and variance bounds. See the [recorded output](spins_results.txt). The infinite-family rate follows from the analytical bounds.
