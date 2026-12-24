# When can many spins tell that a record was lost?

A controller picks one momentum for a whole row of spins and loses the label. The resulting spin rotations can be about **different axes**. How well can the receiver restore an arbitrary input, possibly entangled with a private reference?

* For any fixed finite list of distinct rotations and enough spins, the best correction has exactly the error of guessing the missing label from whatever record remains.
* For increasingly short trips with increasingly many spins, we can calculate the transition to this regime using phases on the **Bloch ball of one qubit**. The four ABC directions at three give a direct proof.
* With four equally likely tetrahedral momenta and a generic nonzero spatial clock gradient, the error can tend to **three quarters** even as independent choices with the same marginals give error tending to zero.

These are results for the [moving spin model](movingprobe.md). The last comparison uses arbitrary joint inputs and one hidden choice shared by the entire row. Neither fact follows from the arithmetic alone.

## 1. Finite saturation with a quantum record

Branch $`j`$ has probability $`p_j>0`$, applies $`V_j=U_j^{\otimes n}`$ with $`U_j`$ a qubit rotation and supplies a readable register $`B`$ in state $`\rho_j`$. The record can be consumed. All spaces are finite dimensional. The branch is chosen independently of the input and reference, and the record depends only on that choice. The list, priors and record states are known. Merge rotations equal up to phase, adding their probabilities and averaging their records with the corresponding weights.

Use the [same error](sharednoise.md) $`\epsilon_n`$ as for a single hidden bit. Minimize over all trace-preserving quantum recoveries on the spins and $`B`$ the largest trace distance to the original joint input, including its private reference. Trace distance is half the trace norm of the difference. No pre-encoding is allowed.

Let $`\Theta`$ be the set of **distinct** relative angles. For each pair choose a phase so that $`U_i^\dagger U_j`$ has eigenvalues $`e^{\pm i\theta}`$ up to that phase, with $`0<\theta\le\pi/2`$. Put

```math
 N=\sum_{\theta\in\Theta}\left(\left\lceil\frac{\pi}{\theta}\right\rceil-1\right),
 \qquad
 P_{\rm guess}=\max_{M_j\succeq0,\ \sum M_j=I}
 \sum_j p_j\,\mathrm{tr}(M_j\rho_j).
```

**Theorem.** For $`n\ge N`$,

```math
 \boxed{\epsilon_n=1-P_{\rm guess}.}
```

This bound on the required length is sufficient. The [binary formula](sharednoise.md#4-a-single-binary-choice) can reach saturation sooner. With no record the guessing probability is the largest prior. For context, [Acín](https://arxiv.org/pdf/quant-ph/0102064#page=6) discusses perfect discrimination of a finite list of gates using repeated queries. Here every spin starts with an arbitrary unknown input that the receiver must recover. Discrimination with freely prepared queries alone would not establish the claim.

**Invariant test.** We construct a density matrix $`\tau`$ on the spins commuting with all collective rotations and satisfying

```math
 \mathrm{tr}(\tau V_i^\dagger V_j)=\delta_{ij}.
```

For each distinct $`\theta`$ reserve a block of $`k=\lceil\pi/\theta\rceil-1`$ spins. The normalized projector onto their symmetric subspace gives the relative expectation, up to a common phase,

```math
 c_k(\theta)=\frac{\sin((k+1)\theta)}{(k+1)\sin\theta}\le0,
```

by summing the phases $`e^{i(k-2l)\theta}`$ once each for $`0\le l\le k`$. If negative then $`k\ge2`$. A singlet on two spins times the normalized symmetric projector on the rest gives $`c_{k-2}(\theta)>0`$ with the same common phase, since the singlet is invariant under determinant-one rotations. Use a convex combination giving zero. Both states commute with every collective rotation. Tensor these blocks and pad extra positions with maximally mixed states. For every pair, one block makes the overlap vanish.

**Guessing bound.** Send the spin half of a purification of $`\tau`$. For Kraus operators $`D_l`$ of any recovery write $`D_l(v)`$ for their restriction to a record vector $`v`$, so $`\sum_l D_l(v)^\dagger D_l(v)=\|v\|^2 I`$. The pass effect $`F_j`$ of projection back onto the joint purification on branch $`j`$ satisfies

```math
 \langle v|F_j|v\rangle
 =\sum_l |\mathrm{tr}(\tau D_l(v)V_j)|^2.
```

In the weighted matrix inner product $`\mathrm{tr}(\tau X^\dagger Y)`$ the matrices $`V_j^\dagger`$ are orthonormal by commutation and the test identity. The displayed amplitudes are their inner products with $`D_l(v)`$. Bessel's inequality, quotienting out any null space, gives $`\sum_j F_j\preceq I`$. Completing these effects to a measurement bounds the pass probability by $`P_{\rm guess}`$. The input passes with certainty, giving the required lower bound on distance. Conversely, guessing and inverting the guessed rotation gives an identity component of weight at least $`P_{\rm guess}`$, proving equality.

**A noncommuting example.** Take $`I`$, $`(3I+4i\sigma_1)/5`$ and $`(3I+4i\sigma_2)/5`$ with equal priors. The two distinct relative cosines $`3/5`$ and $`9/25`$ give block lengths three and two. From five spins onward the error is $`2/3`$ without a record and $`1/3`$ with a single optimally chosen qubit record, by the dimension bound below.

For independent groups each above its threshold the same product test works on all tuples. With independent priors and product records the guessing probabilities multiply. Indeed the dual of the guessing program minimizes $`\mathrm{tr}(H)`$ subject to $`H\succeq p_j\rho_j`$ for all $`j`$, by strict feasibility. Tensoring positive dual bounds proves the upper bound and separate measurements attain it. Joint recovery across groups is allowed.

If a controller knows the branch and sends a register of prescribed dimension $`d`$ with no preshared resource, the best guessing probability is the sum of the largest $`\min(d,\text{number of branches})`$ priors. Each conditional success lies in $`[0,1]`$ and is at most $`\mathrm{tr}(M_j)`$, so their sum is at most $`d`$. Assign orthogonal signals to the most likely branches to attain the bound. For $`r`$ independent uniform four-way choices in sufficiently long groups the exact error is $`1-\min(1,d/4^r)`$. One linked choice for them all replaces $`4^r`$ by four. If three stations must share the exact classical label, the [ATG price](raymemory.md#5-what-arithmetic-tensor-geometry-charges) is $`rP`$ versus $`P`$ for triangle perimeter $`P`$. This does not price distribution of arbitrary quantum states.

### When is guessing already optimal?

For unequal priors, arbitrary records and a case where measuring the record first loses information, see the [general criterion](priors.md).

For $`m\ge2`$ distinct equally likely unitaries $`V_j`$ in any finite dimension, with **no record**, the invariant test above is also necessary after normalizing $`V_1=I`$ by a known output unitary. Thus the optimal error is $1-1/m$ exactly when some density $`\tau`$ satisfies

```math
 [\tau,V_j]=0,\qquad \mathrm{tr}(\tau V_i^\dagger V_j)=\delta_{ij}.
```

The guessing proof gives sufficiency. For necessity consider recovery by inverting a uniformly random branch. The noise followed by this recovery contains the identity with weight $1/m$, so if saturation occurs this recovery is optimal.

By the [identity-weight theorem](identityweight.md), there is a single density $`\tau`$ whose purification has pass probability at most $1/m$ against every recovery. Random inversion passes with at least this probability from correct guesses alone. Thus every wrong inversion has zero overlap on this input, giving the required trace identities.

Vary the recovery by first using a weak measurement with effects $`(I+tH_j)/m`$ for arbitrary Hermitian $`H_j`$ summing to zero, then inverting according to the outcome. This gives Kraus operators $`V_j^\dagger\sqrt{I+tH_j}/\sqrt m`$ for either sign of small $t$. Each wrong inversion has zero pass amplitude at $t=0$, so contributes no linear term to the pass probability. The correct terms have total derivative

```math
 \frac{1}{m^2}\sum_j\mathrm{tr}(H_j V_j\tau V_j^\dagger).
```

This must vanish since random inversion is optimal on that input. Varying any two $`H_j`$ by opposite amounts shows that all $`V_j\tau V_j^\dagger`$ coincide, proving the commutation condition by $`V_1=I`$. This distinguishes recovery from merely finding an input that discriminates the unitaries.

**The three-rotation example saturates from exactly four spins.** Take the convex mixture on four spins of the normalized symmetric projector, one singlet times the normalized symmetric projector on the remaining pair, and two singlets. Use weights $78125,48825,12314$ divided by $139264$, respectively. The weighted sum of $`c_4,c_2,c_0`$ vanishes at both relative angles.

Three spins cannot suffice. Commuting with the two indicated collective rotations forces invariance under all collective rotations. Indeed their angle $`\theta`$ has $`2\cos\theta=6/5`$, so $`e^{i\theta}`$ is not a root of unity, since a rational algebraic integer is integral. Powers are dense about each axis, and rotations about two orthogonal axes generate all rotations. The expectation of $`U^{\otimes3}`$ therefore depends only on $`c=\cos\theta`$. It is unchanged under reversing the axis, so expanding $`(cI+i\sin\theta\,\sigma_1)^{\otimes3}`$ gives $c^3+Kc(1-c^2)$ for some fixed $K$. This cannot vanish at both $3/5$ and $9/25$. Any shorter invariant witness could be padded to three, so these shorter lengths cannot suffice either. This sharp threshold concerns the stated equal priors without a record.

## 2. A continuous limit for arbitrary axes

For [overlapping ABC requests](resolution.md), the number of messages that suffice can increase as the row of spins grows.

Suppose after removing a known common rotation the candidates are

```math
 U_j(s)=\exp(i s\,v_j\cdot\boldsymbol\sigma)+O(s^2)
```

in operator norm for fixed real three-vectors $`v_j`$, with $`s>0`$. Use fixed priors and records. For $`T=ns`$ and $`|x|\le1`$ form

```math
 |\beta_T(x)\rangle=\sum_j\sqrt{p_j}\,e^{iT v_j\cdot x}|j\rangle|\phi_j\rangle,
 \qquad
 \sigma_T(x)=\mathrm{tr}_B |\beta_T(x)\rangle\langle\beta_T(x)| .
```

Here $`|\phi_j\rangle`$ purifies $`\rho_j`$ on $`E'B`$, and the inaccessible environment consists of the branch index and $`E'`$. Use root fidelity $`f(S,Q)=\|\sqrt S\sqrt Q\|_1`$.

**Theorem.** Uniformly for small $`s`$ and all $`n`$,

```math
 \begin{aligned}
 \lambda(T)&=\max_{S\ \mathrm{environment\ density}}
                 \min_{|x|\le1} f(S,\sigma_T(x))^2,\\
 \epsilon_n(s)&=1-\lambda(ns)+O(\sqrt n\,s+ns^2).
 \end{aligned}
```

In particular for $`ns\to T_0<\infty`$ the error tends to $`1-\lambda(T_0)`$ by continuity on compact sets. Without a surviving record the calculation reduces to matrices with only as many rows as branches.

```math
 \lambda(T)=\min_{\mu}\lambda_{\max}
 \left(\int z(x)z(x)^\dagger\,d\mu(x)\right),
 \qquad z_j(x)=\sqrt{p_j}\,e^{iT v_j\cdot x}.
```

Use probability measures on the unit ball. This follows by [the Schur minimax argument](sharednoise.md#2-a-recovery-theorem-for-dephasing-with-a-readable-register) on finite subsets and passage to dense grids by uniform continuity. The finite-dimensional convex hull of these rank-one matrices is compact, so finite support suffices.

**Why phases suffice.** Replacing each rotation by its displayed exponential costs $`O(ns^2)`$ by telescoping. The collective exponential has generator $`T v_j\cdot J`$, with $`J_a=n^{-1}\sum_l\sigma_a^{(l)}`$ the average Pauli component. We give matching bounds to order $`O(T/\sqrt n)`$.

**Lower bound on error.** Take any finite subset of the ball. For each $`x`$ use a product of $`n`$ purifications of the one-spin state $`(I+x\cdot\boldsymbol\sigma)/2`$, with purifying halves private. On this vector $`v_j\cdot J`$ has mean $`v_j\cdot x`$ and variance at most $`|v_j|^2/n`$. Its exponential differs from multiplication by the phase on that vector by at most $`T|v_j|/\sqrt n`$ in vector norm, using $`|e^{ia}-e^{ib}|\le|a-b|`$.

Superpose these vectors with amplitudes $`\sqrt{w_x}`$ and orthogonal **private** flags $`|x\rangle`$. The same error estimate holds on the superposition by orthogonality. For the ideal phases, projection onto the input after any recovery obeys exactly the bound of the [Schur converse](sharednoise.md#2-a-recovery-theorem-for-dephasing-with-a-readable-register). Indeed the diagonal contraction for $`x`$ sandwiches the recovery isometry tensored with the private identity between the same normalized product purification on input and output. The private flags remove all cross labels from this amplitude. The pass probability is at most

```math
 \left(\max_S \sum_x w_x f(S,\sigma_T(x))\right)^2 .
```

Minimize over weights and take dense grids as above. The error in the pass probability from the phase approximation is at most $`T\max_j|v_j|/\sqrt n`$, since pure-state trace distance is bounded by vector distance and subsequent operations are contractive.

**Upper bound on error.** We exhibit a single isometry $`A`$ from all the spins into a larger space and commuting diagonal coordinates $`Y_a`$ with joint values in the unit ball, such that

```math
 \|(v\cdot Y)A-A(v\cdot J)\|\le C|v|/\sqrt n
```

for an absolute constant $`C`$. Integrating the derivative of $`e^{i(T-t)v\cdot Y} A e^{it v\cdot J}`$ gives the corresponding exponential bound multiplied by $`T`$. The receiver first embeds the **already noisy** spins with $`A`$. Up to that error, this amounts to applying the ideal controlled phases to the embedded input. The [Schur recovery](sharednoise.md#2-a-recovery-theorem-for-dephasing-with-a-readable-register) on this finite basis attains error at most $`1-\lambda(T)`$, since only a subset of the ball is needed. Undo $`A`$ on its range, replacing the orthogonal complement by a fixed state to make a channel. All comparisons hold with private references.

**Constructing the isometry from four directions.** Take the [ABC tetrahedron](spinrays.md) in signed axes $`d=(\pm1,\pm1,\pm1)/\sqrt3`$ with sign product positive. Put

```math
 E_d=(I+d\cdot\boldsymbol\sigma)/4,\qquad
 A_1\psi=\sum_d |d\rangle\otimes\sqrt{E_d}\,\psi,
 \qquad A=A_1^{\otimes n}.
```

These positive effects sum to identity. On each label assign the vector $`3d`$. Let $`X`$ be the diagonal mean of these vectors across the $`n`$ positions. The one-site first moments are $`\sum_d 3d_a E_d=\sigma_a`$, and the coordinate second moments are $`3I`$. Cross-site moments factor under compression, so

```math
 A^\dagger X_a A=J_a,\qquad
 A^\dagger X_a^2 A=J_a^2+2I/n,\qquad
 \|X_a A-AJ_a\|=\sqrt{2/n}.
```

The raw mean can exceed unit length. Write $`D=\sum_a X_a^2-I`$ and $`H=\sum_a J_a^2-I`$. Then

```math
 \|DA-AH\|\le 3(\sqrt3+1)\sqrt{2/n},\qquad H\preceq(2/n)I .
```

The first estimate follows by factoring each difference of squares through $`X_a A-AJ_a`$. The second follows from $`\sum_a\sigma_a\otimes\sigma_a=2\,\mathrm{Swap}-I\preceq I`$. In particular $`H`$ is a linear combination of swaps and identity. Since $`D`$ is permutation invariant, $`A^\dagger D_+ A`$ commutes with all swaps and hence with $`H`$, where $`D_+`$ is the positive part. For any unit vector $`\psi`$, set $`b=\|D_+A\psi\|`$. Then

```math
 b^2=\langle D_+ A\psi,DA\psi\rangle
 \le b\|DA-AH\|+\tfrac2n\langle\psi,A^\dagger D_+ A\psi\rangle
 \le b(\|DA-AH\|+2/n).
```

Radially project $`X`$ into the unit ball to get $`Y`$. Each displacement length is at most the corresponding entry of $`D_+`$. This proves the claimed bound. The embedding preserves coherent amplitudes. Actually measuring all the tetrahedral labels would disturb the input.

## 3. The small and large limits

With no record, write $`C`$ for the covariance of the three-vector $`v_j`$ under $`p_j`$. Then

```math
 1-\lambda(T)=T^2\lambda_{\max}(C)+O(T^4).
```

Indeed the unit test vector $`z(0)`$ gives the Rayleigh quotient averaged over $`x`$ of $`|\sum_j p_j e^{iT v_j\cdot x}|^2=1-T^2 x^{\mathsf T} C x+O(T^4)`$. Conversely put equal masses on a unit top eigenvector $`x`$ and its negative. The largest eigenvalue is $`(1+|\sum_j p_j e^{2iT v_j\cdot x}|)/2`$, giving the matching expansion. This expands the **limiting** error. At every $`T>0`$ it is positive if two generators $`v_j`$ differ, by choosing two points giving nonparallel phase vectors.

For large $`T`$, merge equal $`v_j`$ as in Section 1, including their records. In the limiting phase model the error is exactly the resulting guessing error once

```math
 T\ge \sum_{i\lt j}\frac{\pi}{2|v_i-v_j|}.
```

Indeed let $`x`$ be the sum of independent random signs times the vectors $`\pi(v_i-v_j)/(2T|v_i-v_j|^2)`$ over distinct pairs of merged classes. Then $`|x|\le1`$, and the expectation of $`e^{iT(v_i-v_j)\cdot x}`$ vanishes for each such pair by its own sign. On this finite set the diagonal rotations have the orthogonality of Section 1 with $`\tau`$ diagonal in the same basis, weighted by the distribution of $`x`$. The guessing bound therefore applies. Guessing and inverting gives the matching upper bound on every finite set. Passing to the ball gives equality. Merging is legitimate because identical phase operations give exactly the same channel after averaging their records. If there is just one class the error is zero.

For comparison, independent draws with the same marginals and **no** record have total error $`O(ns^2)`$ by the [one-spin moment formula](movingprobe.md#3-losing-the-momentum-label) and separate corrections. Indeed each rotation quaternion has squared scalar component $`1-O(s^2)`$. More records cannot hurt. Thus in the window $`ns\to\infty`$, $`ns^2\to0`$, the two experiments can have sharply different limits despite identical one-spin noise.

## 4. A clock and four ABC momenta

Use the [free-fall comparison](sharednoise.md#7-a-conditional-clock-test-from-a-lost-momentum-bit) at one event. The lab follows a geodesic of the candidate clock metric $`g`$ for proper time $`s`$. Transport uses the spin connection of $`h=e^{2\omega}g`$. Write $`A_u`$ for the spatial gradient of $`\omega`$ in the lab of velocity $`u`$. Assume all momenta undergo the same frame comparison. For half-rapidity vectors $`t_j`$ the first-order spin generators are

```math
 v_j=-\tfrac12 A_u\times t_j .
```

Use $`t_j=r d_j`$ with $`0\lt r<1`$ and the four tetrahedral directions of Section 2, equally likely, with no record. Their covariance gives $`C=r^2(|A_u|^2I-A_u A_u^{\mathsf T})/12`$. The limiting error starts as $`T^2r^2|A_u|^2/12`$ for small $`T`$. For $`ns\to\infty`$ and $`ns^2\to0`$, the shared error tends to

```math
 \begin{cases}
 0 & A_u=0,\\
 1/2 & A_u\ne0\ \text{parallel to a tetrahedron edge},\\
 3/4 & \text{otherwise}.
 \end{cases}
```

For nonzero gradient, two generators coincide exactly if their momentum difference is parallel to it, and the six edge directions are distinct as lines. In the middle case one pair merges, giving largest prior one half. Independent error always tends to zero in this window.

At any fixed positive limiting $`T`$, demanding vanishing shared error thus forces $`A_u=0`$. Two distinct future lab velocities per event force $`d\omega=0`$, since it would have to be proportional to both metric duals. This condition would identify the clock up to constant scale on a connected patch. It transfers an Einstein property **if $`h`$ already has it**. It supplies neither the field equation nor a physical reason to demand this particular robustness to a lost record. A readable exact label permits perfect recovery even for a nonzero gradient. A common frame comparison for distinct momenta, arbitrarily many simultaneous spins and a worst-case entangled input are extra assumptions. Freely propagating particles can take different paths.

## 5. The entire transition along a symmetry axis

Suppose $`A_u`$ is along the third coordinate axis in the signed tetrahedral coordinates. Then $`v_j`$ lie at the corners of a square in a plane. Put $`\alpha=Tr|A_u|/(2\sqrt3)`$. The shared limiting error is $`1-\lambda(T)`$ with

```math
 \boxed{\lambda(T)=
 \begin{cases}
 \cos^2\alpha & 0\le\alpha\le\arctan\sqrt2,\\
 \cos^2 a\cos^2 b & \arctan\sqrt2<\alpha<\pi/(2\sqrt2),\\
 1/4 & \alpha\ge\pi/(2\sqrt2).
 \end{cases}}
```

In the middle range use the unique solution $`a\ge b\ge0`$ of

```math
 a^2+b^2=\alpha^2,\qquad \tan^2 a+\tan^2 b=2.
```

**Reduction.** In Section 2 the four phase-vector entries are $`e^{i(\pm a\pm b)}/2`$ with $`a^2+b^2\le\alpha^2`$. Apply the two binary Fourier transforms and average the distribution over independent signs and interchange of the coordinates. This cannot increase the maximum eigenvalue by convexity and permutation symmetry. The matrix is now diagonal with entries the averages of $`A,B,B,D`$, where

```math
 p=\cos^2 a,\quad q=\cos^2 b,\quad
 A=pq,\quad B=(p+q)/2-pq,\quad D=(1-p)(1-q).
```

At and above the last threshold take $`a=b=\pi/4`$, giving the trace lower bound $`1/4`$. Below it, $`A\ge D`$ since $`p+q-1=\cos(a+b)\cos(a-b)\ge0`$, taking absolute values of $`a,b`$. On the boundary put $`x=a^2\ge y=b^2`$, with $`x+y=\alpha^2`$. As the split becomes more unequal, $`A`$ decreases strictly. Indeed $`(\log\cos^2\sqrt x)'=-\tan\sqrt x/\sqrt x`$ decreases strictly. Thus $`A\ge\cos^2\alpha`$ throughout the disk. The axis $`(\alpha,0)`$ attains the bound for $`\tan^2\alpha\le2`$, when $`B\le A`$ there.

**Why mixtures cannot improve the middle range.** On the boundary $`B`$ is a decreasing convex function of $`A`$ with slope below $`-1`$ in the interior. This is proved below. At $`a=b`$ we have $`A>B`$, while at $`b=0`$ we have $`A\lt B`$. So there is exactly one crossing, with $`A=B`$ equivalent to the two displayed equations. A tangent at the crossing gives a weight $`1/2\lt w<1`$ for which $`w A+(1-w)B`$ is minimized there. This linear combination equals $`(2w-1)pq+(1-w)(p+q)/2`$, increasing in each of $`p,q`$. Moving radially to the boundary can only decrease it. Taking averages preserves the lower bound, which the crossing attains.

**Convexity check.** Let

```math
 Q(x)=-\sqrt x\cot\sqrt x,\qquad R(x)=2\sqrt x/\sin(2\sqrt x)=Q(4x)-2Q(x).
```

Use the continuous values at zero. Differentiating at fixed $`x+y`$ gives

```math
 \frac{dB}{dA}=-1-\frac{R(x)-R(y)}{2(Q(x)-Q(y))}.
```

In fact $`p'=-1/R(x)`$ and $`pR(x)=-Q(x)`$ with the analogous formulas for $`q`$ in its own variable. The expansion $`Q(x)=-1+\sum_{m\ge1}c_m x^m`$ converges for $`|x|<\pi^2`$ by the zeros of sine, covering $`4x`$ here. Substitution into $`2xQ'=Q+Q^2+x`$ gives $`c_1=1/3`$ and $`(2m+1)c_m=\sum_{j=1}^{m-1} c_j c_{m-j}`$ for $`m\ge2`$, all positive. Thus the ratio of differences is the average of the increasing numbers $`4^m-2`$ with weights $`c_m(x^m-y^m)`$.

This average increases with the spread $`x-y`$. To see this put $`h=(x+y)/2`$ and $`z=(x-y)/2`$. Then

```math
 x^m-y^m=2\sum_{1\le l\le m,\ l\ \mathrm{odd}}\binom{m}{l}h^{m-l}z^l.
```

For $`m'>m`$ the ratio of the corresponding coefficients increases with $`l`$, since $`\binom{m'}{l}/\binom{m}{l}`$ does, and any extra powers occur at the high end. Thus the ratio of the two polynomials is nondecreasing for positive $`z`$. Cross-multiply at two values of $`z`$ and pair terms with exchanged powers to see this directly. The same pairing over $`m`$ shows that reweighting favors the larger $`4^m-2`$. One can first truncate and then pass to the convergent sums. The slope consequently decreases as $`A`$ decreases, proving convexity.

Run [the exact checks](check_collective.py) for [the results](collective_results.txt). These test finite character witnesses, the tetrahedral embedding and clock coefficients, and polynomial identities in the square calculation. The asymptotic bounds and recovery statements are analytic.
