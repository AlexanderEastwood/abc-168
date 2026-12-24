# What changes if we follow the particle's momentum?

A massive spin carrier can undergo a boost and preserve every spin overlap. **The same boost can still be measured** by comparing the rotations of particles with different momenta. This separates a test of the geometry from a demand that geometry preserve information in one specific way.

We use local massive spin-half kinematics. The [clock experiment](spinclock.md) instead asks a device to reproduce a normalized two-component transformation in independently specified endpoint frames. A conserved massless [Weyl current](spinflux.md) is a third problem.

## 1. A covariant alternative

In a detector tetrad write a future timelike four-momentum divided by the mass as a positive Hermitian matrix $`P=p^0 I+\mathbf p\cdot\boldsymbol\sigma`$ of determinant one. Use the Pauli matrices and signature $(-,+,+,+)$. For $`L\in SL(2,\mathbb C)`$, let

```math
 P'=LPL^\dagger,\qquad \psi'=L\psi .
```

For example, $L$ can compare two local tetrads at a point or implement a specified Lorentz transport between tetrads. What positive Hermitian form $H(P)$ on spin columns is preserved by **all** these transformations?

```math
 L^\dagger H(P')L=H(P)
 \quad\Longrightarrow\quad H(P)=cP^{-1},\quad c>0.
```

At rest every rotation fixes $I$, so $H(I)$ commutes with all Pauli matrices and is scalar. Taking $L=B(P)=P^{1/2}$ from rest proves the claim, and substitution proves sufficiency. This assumes the momentum is the only argument of the form and the spin column transforms in this representation.

Use $c=1$. In orthonormal spin coordinates $`\xi=B(P)^{-1}\psi`$ the transformation becomes

```math
 W(L,P)=B(P')^{-1}L B(P),\qquad
 W W^\dagger=I,\qquad \det W=1.
```

This is the Wigner rotation for canonical boosts. In particular $`W(L_2L_1,P)=W(L_2,L_1PL_1^\dagger)W(L_1,P)`$. Updating the momentum matters when composing successive steps. A spin effect $F$ in these coordinates gives the same probability after the joint change $`\xi\mapsto W\xi`$, $`F\mapsto WFW^\dagger`$. This describes a matched comparison. An independently oriented apparatus can of course report a different probability.

Compare [Palmer, Takahashi and Westman, Eq. (5.14) and Section 5.3](https://arxiv.org/pdf/1108.3896#page=17) for the velocity-dependent inner product from a localized massive Dirac particle in the short-wavelength approximation, and [Peres, Scudo and Terno, Eq. (9)](https://arxiv.org/pdf/quant-ph/0203033#page=2) for momentum-dependent rotations of a free particle. Our formulas use the spinor convention in the clock experiment.

**At rest** $`W(L,I)=(LL^\dagger)^{-1/2}L`$ is exactly the polar unitary. It preserves all quantum correlations, and is also the [optimal deterministic approximation with a reference](boostcost.md) to the normalized filter $`N_L`$. For boost rapidity $`\eta`$ its worst error against that filter is $`\tanh(\eta/2)`$. Its error against Wigner transport is zero. These are two different targets for the same $L$.

## 2. Measuring a boost entirely through rotations

Assume several known initial momenta undergo the same unknown $L$. Compare their spin rotations by repeated state preparation and tomography in common endpoint axes. No observation of the outgoing momentum values is needed if the runs are labeled by launch setting. Write

```math
 C(t)=\frac{I+t\cdot\boldsymbol\sigma}{\sqrt{1-|t|^2}},\qquad
 L=U C(b),\qquad P=C(t)^2,\qquad |b|,|t|<1 .
```

Here $U=W(L,I)$ and $b,t$ are vectors of length equal to the hyperbolic tangent of half the corresponding rapidity. In particular $b$ is **not** the full spatial component in the clock note. The relative rotation is

```math
 U^\dagger W(L,P)
 =\frac{I+i\,d\cdot\boldsymbol\sigma}{\sqrt{1+|d|^2}},
 \qquad d=\frac{b\times t}{1+b\cdot t}.
```

Indeed up to a positive scalar $C(b)C(t)$ equals $`(1+b\cdot t)I+(b+t+i\,b\times t)\cdot\boldsymbol\sigma`$. Multiplying on the right by the adjoint of the claimed rotation gives a Hermitian matrix of positive trace and determinant one when the scalar is restored. It is positive, proving the polar decomposition. The rotation channel determines its matrix up to sign, and positive trace selects the displayed lift. The final tetrad rotation cancels in the comparison.

**Exact criterion.** Use rest and two distinct nonzero settings $`t_1,t_2`$. Set $`a_i=t_i/|t_i|^2`$. Spin rotations identify every possible boost $b$ uniquely if and only if the line through $`a_1,a_2`$ misses the open unit ball. For two perpendicular settings of equal length $T$ this means $`T\le1/\sqrt2`$.

To see this, each setting gives precisely the direction of $`a_i+b`$, since

```math
 a_i+a_i\times d_i
 =\frac{|a_i|^2(a_i+b)}{|a_i|^2+a_i\cdot b},
 \qquad
 d_i=\frac{(a_i+b)\times a_i}{(a_i+b)\cdot a_i}.
```

The denominator is positive. Intersect the two resulting rays from $`-a_i`$. If two boosts in the open ball fit both directions, the two origins and both boosts are collinear. Conversely, when the reflected line intersects the open ball, every boost on its open chord gives identical directions, since both origins are outside. Rest with just one other setting leaves a continuum. This is a global identifiability result with a rest calibration.

For the clock convention $`L^\dagger L=\cosh\eta\, I-\mathbf b_{\rm clock}\cdot\boldsymbol\sigma`$, the recovered value gives $`\mathbf b_{\rm clock}=-2b/(1-|b|^2)`$. Thus a nonzero boost could be *observed* with perfectly reversible spin records. Information preservation by itself never sets that reading to zero.

## 3. Losing the momentum label

Fix a known finite probability distribution $`w_j`$ of initial momenta independent of the unknown spin and of its private reference. Discard the momentum, retaining only canonical spin. The noise is the mixture of conjugations by $`W_j=W(L,P_j)`$. This is an ideal discrete model of distinguishable momentum sectors. Spin initially correlated with momentum need not admit this channel description.

Write $`W_j=q_{j0}I+i\,\mathbf q_j\cdot\boldsymbol\sigma`$ for a real unit four-vector $`q_j`$. Over all trace-preserving quantum recoveries on spin, the least worst-case trace distance to the original joint state, allowing an arbitrary reference, is

```math
 \boxed{\epsilon=1-\lambda_{\max}(M),\qquad
 M=\sum_j w_j q_j q_j^{\mathsf T}.}
```

The sign of each lift is immaterial. Common left or right rotations act orthogonally on the four-vectors. Compare [Karimipour, Benatti and Floreanini](https://arxiv.org/abs/1909.06118) for optimal reversal scored by average fidelity.

**Proof.** The mixture depends only on second moments by expanding the conjugations. Diagonalize $M$ over the reals, writing the noise as a mixture of four unitaries $`V_k`$ from orthonormal eigenvectors with probabilities $`\lambda_k`$. Inverting a most probable $`V_k`$ gives the upper bound by convexity. For the reverse bound feed in half of the normalized Bell state $`|\Phi\rangle=(|00\rangle+|11\rangle)/\sqrt2`$. The four resulting vectors form an orthonormal basis since $`\mathrm{tr}(V_k^\dagger V_l)/2=\delta_{kl}`$. For any recovery $`\mathcal R`$, the four probabilities of passing the original Bell projection after recovery sum to

```math
 \langle\Phi|\,\mathcal R(I)\otimes I\,|\Phi\rangle
 =\tfrac12\mathrm{tr}\,\mathcal R(I)=1.
```

Their weighted sum is at most $`\lambda_{\max}`$. This binary test proves the required trace-distance lower bound.

**A sharp bound from the speed limit.** For fixed $b$ and $`|t|\le T<1`$, the largest possible optimal error over known input distributions is

```math
 \boxed{\max\epsilon=\min\{|b|^2 T^2,\ 2/3\}.}
```

Remove $U$. The imaginary part of each quaternion lies in the plane perpendicular to $b$. Its squared length, with $`z=|b||t|`$ and $c$ the cosine of their angle, is

```math
 \frac{z^2(1-c^2)}{1+2zc+z^2}\le z^2
```

by $`(c+z)^2\ge0`$. For $`b\ne0`$, the moment matrix has rank at most three and its real-coordinate entry is at least $`1-|b|^2T^2`$. Both bounds are attained as needed. Choose $`z=\min(|b|T,\sqrt{2/3})`$, take $c=-z$ and use three equally likely momenta at azimuths separated by $120$ degrees. The spectrum is $1-z^2,z^2/2,z^2/2,0$. Zero speed or zero boost is immediate. The distribution is known when choosing the recovery.

For a short segment of duration $s$ in the clock model, $`|b|=\tanh(\eta/2)=s|A_u|/2+O(s^2)`$, where $`A_u`$ is the apparent acceleration defined there. Thus the worst loss from forgetting momentum after optimal recovery is at most $`s^2|A_u|^2T^2/4+O(s^3)`$. In contrast, the deterministic error against the normalized filter with an untouched reference starts at $`s|A_u|/2`$. It matters which experiment one means by preserving a record.

## 4. How much of a record helps?

For follow-ups see [unknown momentum distributions](unknownboost.md) and [one lost bit across many spins](sharednoise.md).

For a classical message of at most $K$ values computed from the momentum label, with recovery conditional on the message, the optimal error is

```math
 1-\max_{\text{partitions into at most }K\text{ cells}}
 \sum_S\lambda_{\max}\left(\sum_{j\in S}w_j q_j q_j^{\mathsf T}\right).
```

Apply the same upper bound and the same Bell test in each cell, using unnormalized weights. Randomizing the message cannot improve the result because the sum of largest eigenvalues is convex in the encoding probabilities, so some deterministic encoding is at least as good. Perfect recovery needs one message per distinct rotation channel of positive weight, since each cell must have rank one.

For the three momenta attaining the speed bound the unit quaternions have common pairwise dot product $`h=1-3z^2/2\ge0`$. One bit separates a singleton from a pair. Their unnormalized largest eigenvalues are $1/3$ and $(1+h)/3$, so the residual error is exactly $z^2/2$, half its previous value. Three distinct messages remove it completely.

For independent slots with no messages the optimum for the entire unrestricted register is $`1-\prod_i\lambda_{\max}(M_i)`$. Tensor the orthogonal unitary bases and use a maximally entangled state of the register and a copy. This lower bound allows joint recoveries. For one shared momentum label acting by the same rotation on every slot the product formula need not hold. For example take the three settings above with $z^2=2/3$. The three rotations are then orthogonal as matrices under the trace inner product. Their simultaneous actions $`W_j\otimes W_j`$ remain orthogonal, so the same Bell argument gives error $2/3$ for two slots sharing a label versus $8/9$ for two independent labels. Three message values suffice for the common case. A singlet pair is unchanged even without the message, a different task with restricted input.

**Sharing can also make the error worse.** Use $`n\ge2`$ slots with the same three equally likely settings but now tune

```math
 \theta=\pi/(n+1),\qquad
 z^2=\tfrac23(1-\cos\theta).
```

Take speeds large enough to realize this $z$. The common quaternion inner product is $`\cos\theta`$. Each relative rotation therefore has spinor eigenvalues $`e^{\pm i\theta}`$. On the symmetric subspace of the $n$ slots the relative trace is

```math
 \sum_{j=0}^n e^{i(n-2j)\theta}=\frac{\sin((n+1)\theta)}{\sin\theta}=0.
```

There is one symmetric basis vector at each weight in an eigenbasis of that relative rotation. The three collective unitaries restricted to this invariant space are therefore pairwise orthogonal. A maximally entangled input on this space and a reference gives three orthogonal output vectors. Even if a recovery can leave the subspace, the sum of their probabilities of returning to the original maximally entangled vector is at most one. To see this, bound the sum of the three projectors by the subspace identity tensored with the reference identity and apply the recovery. The trace of the recovered subspace identity projected back into that space is at most its dimension, as needed in the Bell argument.

Consequently the optimal error with $K=1,2,3$ messages is $1-K/3$ by applying the same argument per cell and inverting one rotation per cell. For no message and two slots, $z^2=1/3$ gives **$2/3$ shared versus $5/9$ independent**, reversing the previous comparison. Along this sequence the independent error $1-(1-z^2)^n$ tends to zero since $z^2=O(n^{-2})$, while the shared error remains $2/3$. Each comparison uses the same one-slot distribution for both control patterns. The distribution changes with $n$.

If three stations must share an exact classical index of $N$ rotations, the [ATG label cost](raymemory.md) is half the triangle perimeter times $`\log_2 N`$. Independent full-support indices multiply their counts. This price assumes the shared-index task.

**Physical limits.** This is single-particle kinematics and an idealized detector model. Distinct free particles with different launch momenta generally follow different paths. A common $L$ is automatic for a fixed local change of tetrad, while a curved-spacetime comparison needs a separate reason to assign the same transport to all settings. A particle constrained to stay in an accelerating lab can require forces and further spin transport. We have neither supplied such an experiment nor obtained the clock metric or gravitational field equations from information conservation.

Run [the exact checks](check_movingprobe.py) for the [results](movingprobe_results.txt). They test the polar identities, inverse geometry, an ambiguous pair, the sharp distribution and recovery witnesses.
