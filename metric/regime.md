# Two different thresholds for a missing cube direction

For one [signed ABC direction](resolution.md), a short boost along a coordinate axis first separates the eight possibilities into four pairs. A longer row of spins resolves the tiny difference **within** each pair. We can calculate the whole second transition. There is a further distinction between approaching the guessing error and **exactly** attaining it.

## 1. The experiment and the answer

Choose $`t=c(\pm1,\pm1,\pm1)`$ uniformly, with $`0\lt c<1/\sqrt3`$, independently of the unknown spin state. Use the same $t$ on all $n$ spins. The [common boost](movingprobe.md#2-measuring-a-boost-entirely-through-rotations) is $b=sv$ for fixed nonzero $v$ along the third coordinate axis and small $s>0$. Set

```math
 C=c|v|,\qquad \alpha=n C^2 s^2,\qquad
 a=\min(\alpha,\pi/4).
```

Minimize the worst trace distance to the original joint input after applying an unrestricted recovery to the averaged joint state of noisy spins and the available record. Allow arbitrary inputs entangled with a private reference and no encoding before the noise. Write $`\epsilon_h`$ for this optimum if the sender knows $t$ and can supply a record of dimension $h$ in any state depending on $t$, with no preshared resource. Dimension one means no record.

As $`s\to0`$ with $`\alpha`$ in any compact subinterval of $`(0,\infty)`$,

```math
 \boxed{\begin{aligned}
 1-\epsilon_1&=\tfrac14\cos^2 a+O(s),\\
 1-\epsilon_4&=\cos^2 a+O(s).
 \end{aligned}}
```

So the error without a record goes from $3/4$ toward $7/8$. A readable four-way label that identifies the pair is optimal in the limit. It loses its ability to restore all the information as soon as this second scale becomes visible. The answer depends on **both** possible rotation axes. A separate binary worst-case estimate in each pair would give the wrong transition.

More generally, let $`Q_h=1-\epsilon_h`$. For $`1\le h\le8`$,

```math
 Q_h\le
 \frac{h\sin^2 a+\min(h,4)\cos(2a)}4+O(s).
```

This bound is attained to $O(s)$ for $h=1,2,3,4,6,8$. For $`a=\pi/4`$ all eight cases have $`Q_h=h/8+O(s)`$ by prioritizing $h$ of the eight labels and inverting those guesses. Below this plateau we give separate formulas for five and seven with a deterministic classical sender, and show that even unrestricted records of those dimensions fall strictly short of the displayed bound. Their exact intermediate optima remain open.

**Independent draws.** With a separate uniform choice for each spin and no record, $`Q_1`$ instead tends to $`e^{-2\alpha}`$ in the sense of an additive $o(1)$. Indeed the [one-spin quaternion moment](movingprobe.md#3-losing-the-momentum-label) is diagonal by sign symmetries. For small $s$ its largest entry is the average squared scalar component,

```math
 \frac12\sum_{z=\pm1}\frac{(1+zCs)^2}{(1+zCs)^2+2C^2s^2}
 =1-2C^2s^2+O(s^4).
```

Use the [product theorem](identityweight.md) to take its $n$-th power. The limiting error is smaller for independent draws until $`\alpha=(\log 8)/2`$ and larger afterwards. Indeed $`e^{-2\alpha}/\cos^2\alpha`$ decreases up to $`\pi/4`$ and is still above $1/4$ there.

## 2. Two transverse axes and four pairs

After removing the known common rotation the four distinct unit directions of $`v\times t`$ are $`u\in\{X,-X,Y,-Y\}`$ for orthonormal transverse axes $X,Y$. The two spinor rotations at each $u$ are

```math
 \exp(i(\mu\pm\delta)\,u\cdot\sigma),\qquad
 \mu\pm\delta=\arctan\frac{\sqrt2\,Cs}{1\mp Cs}.
```

The two signs in this expression distinguish the members of a pair. By the tangent subtraction formula,

```math
 2\delta=\arctan\frac{2\sqrt2\,C^2s^2}{1+C^2s^2},
 \qquad n\delta=\sqrt2\,\alpha+O(s^2).
```

Write $`J_u=n^{-1}\sum_l u\cdot\sigma^{(l)}`$ for a spin average. Recall that the quality at fixed record assignment equals the [minimum over input densities](identityweight.md#1-a-minimax-proof) of the maximum probability that a purification passes the projection back onto itself after recovery. This also agrees with the optimized fidelity and distance relation in [Picozzi, equation (3)](https://arxiv.org/pdf/2611.07344#page=2) for recovery from a fixed noisy channel.

**Achieving the stated lower bounds on $`Q_h`$.** First suppose $`\alpha\le\pi/4`$. For a known $u$, invert the midpoint rotation. With input density $`\tau`$, either fine sign gives pass probability

```math
 |\mathrm{tr}(\tau e^{i n\delta J_u})|^2
 \ge \big(\mathrm{tr}(\tau\cos(n\delta J_u))\big)^2.
```

For $`1\le h\le4`$ distribute $h$ guesses across the four $u$ values as follows. For even $h$ choose equally many on the two axes and distinguish them by the message. For odd $h$ prioritize $h-1$ in balance, using the last message for one remaining direction on each axis and guessing between them uniformly. Other labels may use any of these messages. Ignoring all incorrect guesses gives total weight $h/4$ split equally across $X,Y$.

The mean of the last squared traces on the two axes is at least $`\cos^2\alpha-O(s^2)`$. In fact $`J_X^2+J_Y^2\preceq (1+2/n)I`$ by the [swap identity](collective.md#2-a-continuous-limit-for-arbitrary-axes). On $`0\le x\le1`$ the function $`\cos(n\delta\sqrt{x})`$ is convex and decreasing for these angles, since $`\sin z-z\cos z\ge0`$ up to $`\pi`$. Apply Jensen to the equally mixed spectral distributions of the two squared averages in $`\tau`$, then square the positive bound. The factor inside the resulting cosine is $`n\delta\sqrt{(1+2/n)/2}=\alpha+O(s^2)`$.

For six messages identify all four $u$ values and resolve both fine signs for one direction on each axis. This gives $`Q_6\ge(1+\cos^2\alpha)/2-O(s^2)`$. Eight messages always suffice. These are bounds on the optimized recovery, since we used an explicit recovery to bound the pass probability from below for every density. The pass test alone need not certify that this particular recovery minimizes trace distance.

## 3. A common adverse input for both axes

We prove the reverse bound by constructing one input density $`\tau`$ for all messages. Write $`V_i`$ for each of the eight collective unitaries. The matrices

```math
 K_i=\tau V_i^\dagger\tau^{-1/2},\qquad
 G_{ij}=\mathrm{tr}(K_i^\dagger K_j)
```

use an inverse on the support of $`\tau`$, which will be invariant under all $`V_i`$. We claim that $G$ has no entries between different $u$ values, while every two-by-two diagonal block is

```math
 \begin{pmatrix}1&\cos(2a)\\\cos(2a)&1\end{pmatrix}+O(s).
```

**A short first block.** Reserve $m=O(1/s)$ spins. Use the [rotation-invariant construction](collective.md#1-finite-saturation-with-a-quantum-record) for all relative angles between different directions $u$. Each is of order $s$ since the first-order generators differ. The density on these spins commutes with all rotations and makes every such cross entry zero. For a pair along one $u$, its contribution to the Gram entry is $`1+O(m\delta)=1+O(s)`$ by the small relative angle. Gram entries multiply for tensor product densities.

**The remaining $N=n-m$ spins.** Put $`r=a/\alpha`$ and let $p$ be uniform on the four unit vectors $`(\pm X\pm Y)/\sqrt2`$. Around each $p$ sample a unit vector $x$ with density proportional to $`e^{p\cdot x/s}`$ on the sphere. Call the resulting mixture density $f$. Take the density on these spins to be

```math
 T=\int f(x)P_x\,dx,\qquad
 P_x=\left(\frac{I+r x\cdot\sigma}{2}\right)^{\otimes N}.
```

Here $dx$ denotes normalized area. This has invariant support since $f$ is positive and rotating the sphere only changes the weights. Use $`U_i`$ for the corresponding $N$-spin unitaries and $`\Delta_i=U_i T U_i^\dagger-T`$. We need

```math
 \mathrm{tr}(\Delta_i T^{-1}\Delta_i)=O(s).
```

Indeed if $`f_i`$ is the rotated density, the left side is at most $`\int(f_i-f)^2/f`$. To see this integrate the positive block matrix with blocks $`P_x`$ times the entries of the outer product of $`(\sqrt f,(f_i-f)/\sqrt f)`$, then take a Schur complement and a trace. The integral bound is convex under mixing the corresponding density pairs by Cauchy-Schwarz. For one component centered at $p$ rotated to $p'$ it equals

```math
 \frac{\int e^{(2p'-p)\cdot x/s}\,dx}{\int e^{p\cdot x/s}\,dx}-1
 \le e^{(|2p'-p|-1)/s}-1=O(s),
```

using spherical symmetry, $`|p'-p|=O(s)`$ and $`|2p'-p|^2=1+2|p'-p|^2`$.

Within one pair the two rotations commute. For $`W=U_iU_j^\dagger`$ the contribution to $`G_{ij}`$ from these spins is

```math
 \mathrm{tr}\!\left[T^{-1}(T+\Delta_i)W(T+\Delta_j)\right]
 =\mathrm{tr}(WT)+O(s).
```

The two linear terms vanish because $W$ commutes with $`U_i,U_j`$. The quadratic term is bounded by Cauchy-Schwarz with the preceding estimates. Off the diagonal,

```math
 \mathrm{tr}(WP_x)
 =[\cos(2\delta)\pm i r(u\cdot x)\sin(2\delta)]^N
 =e^{\pm 2i N\delta r(u\cdot x)}+O(N\delta^2).
```

Averaging the exponential at the four centers gives $`\cos(2a)+O(s)`$ since $`N\delta=\sqrt2\,\alpha+O(s)`$. Smearing around each center costs only $O(s)$. Indeed $`1-p\cdot x`$ on $[0,2]$ has density proportional to $e^{-z/s}$ in the variable $`z=1-p\cdot x`$, hence mean at most $s$. Symmetry gives $`\|\mathbb E(x-p)\|\le s`$ and $`\mathbb E|x-p|^2\le 2s`$. Taylor expansion with bounded first two derivatives finishes the claim.

## 4. Why a quantum message cannot beat the bound

For recovery Kraus operators $`D_l`$ let $`D_l(z)`$ denote the restriction to a record vector $z$. The pass amplitudes are

```math
 \mathrm{tr}(\tau D_l(z)V_i)
 =\langle K_i,D_l(z)\sqrt\tau\rangle_{\rm HS},\qquad
 \sum_l\|D_l(z)\sqrt{\tau}\|_{\rm HS}^2=\|z\|^2,
```

where HS means the Hilbert-Schmidt inner product. For each direction $u$ project the matrices $`D_l(z)\sqrt\tau`$ onto the span of its two $`K_i`$. Write their two coordinates for all $l$ as $`T_u z`$ in $`\mathbb C^2\otimes\mathbb C^d`$. Here $d$ counts the recovery Kraus operators. Orthogonality between different directions implies

```math
 \sum_u T_u^\dagger T_u\preceq I_h .
```

By Section 3 the two coordinates of the corresponding $`K_i`$ can be chosen as $`g_\pm=(\cos a,\pm\sin a)`$ up to $O(s)$. For example, use Gram-Schmidt in both the ideal and actual pairs and align the resulting bases. The limiting smallest Gram eigenvalue is bounded away from zero on the indicated compact range. Thus the pass probability for each sign is at most $`\|(\langle g_\pm|\otimes I)T_u\|^2+O(s)`$, using operator norm. This covers mixed records too by convexity.

Let $`b_1\ge b_2`$ be the two largest squared singular values of $`T_u`$ with zeros added if needed, and $w$ a leading left singular vector. Then

```math
 T_u T_u^\dagger\preceq b_2 I+(b_1-b_2)|w\rangle\langle w|.
```

Compress by $`g_\pm`$ and sum the two largest-eigenvalue bounds. Since $`\sum_\pm |g_\pm\rangle\langle g_\pm|`$ has norm $`2\cos^2 a`$, the total is at most

```math
 2b_2+2(b_1-b_2)\cos^2 a
 =2(b_1+b_2)\sin^2 a+2 b_1\cos(2a).
```

Across directions the sum of $`b_1+b_2`$ is at most $h$, and the sum of $`b_1`$ at most $`\min(h,4)`$. Divide by eight for the prior. This gives Section 1's bound on the pass probability against every recovery and thus on $`Q_h`$.

### The two odd cases for a deterministic classical sender

If every cube vertex selects one definite classical message, we can also solve five and seven messages. This restriction applies only to the sender. The recovery can still randomize and use arbitrary quantum operations. Denote the resulting quality by $`Q_h^{\rm det}`$. For $`0<\alpha\le\pi/4`$ set

```math
 L=\sqrt2\,\alpha,\qquad x=\min(L,\pi/4),\quad y=\sqrt{L^2-x^2}.
```

Then

```math
 Q_5^{\rm det}=\frac{2+4\cos^2 x+2\cos^2 y}8+O(s),
 \qquad Q_7^{\rm det}=\frac{6+2\cos^2 x}8+O(s).
```

For seven messages leave just one pair unresolved along axis $X$. For five, leave both pairs along $X$ unresolved and one along $Y$. Give each unresolved pair a different message and each remaining vertex its own. In the minimax pass test let $`t_u=(n\delta)^2\mathrm{tr}(\tau J_u^2)`$ for $u=X,Y$. Their sum is at most $L^2+O(s^2)$. For each unresolved pair the better of inverting the midpoint and guessing a sign has conditional pass probability at least

```math
 F(t_u)=\cos^2\left(\min(\sqrt{t_u},\pi/4)\right)
```

by Jensen as in Section 2. For five messages minimize $`2F(t_X)+F(t_Y)`$. Before the cutoff the magnitude of the derivative of $F$ is $`\sin(2\sqrt t)/(2\sqrt t)`$, between $`2/\pi`$ and one. Thus put as much of the budget as possible in $`t_X`$ up to the cutoff, then the rest in $`t_Y`$. Seven messages also prioritize $`t_X`$. Since $F$ is Lipschitz, the error in the budget changes these bounds by $O(s^2)$.

For the converse, give the adverse input of Section 3 different angular spreads on the axes. For any $`x_1^2+y_1^2=L^2`$ with both angles in $`[0,\pi/4]`$, take $r=1$ and the four equally weighted centers $`(\pm x_1 X\pm y_1 Y)/L`$. This replaces the two ideal Gram off-diagonals by $`\cos(2x_1),\cos(2y_1)`$ up to $O(s)$, without requiring inversion of the Gram matrices.

For each used message restrict the Gram matrix to the labels that send it. The sum of the pass probabilities on those labels is at most the largest eigenvalue of this restriction. Indeed the squared norm of the map of inner products against the corresponding $`K_i`$ is this eigenvalue, and the total squared norm of the tested matrices for one message is one. Thus a message contributes at most one plus the largest applicable $`\cos(2x_1)`$ or $`\cos(2y_1)`$ among pairs entirely within that message, up to $O(s)$. With no complete pair the extra term is zero.

We may refine to use all $h$ messages, since the receiver can ignore additional distinctions. At most $8-h$ messages can contain complete pairs. When this count is met, each contains just one pair and the other messages are singletons. The split of these pairs across axes is $(2,1)$ or $(1,0)$ up to relabeling. Give the more frequent axis angle $x$ and the other angle $y$. This gives precisely the claimed upper bound after dividing by eight. When fewer messages contain pairs, take $`x_1=y_1=\alpha`$. For five messages the extra sum is at most $`2\cos(2\alpha)\le\cos(2x)+\cos(2y)`$ by convexity in the squared angle. For seven the extra sum vanishes. These bounds prove the formulas. They do not exclude improvements from randomized encoders or nonorthogonal records.

### Why five and seven cannot reach the dimension bound below the plateau

At any fixed $`0<\alpha<\pi/4`$ and $h=5,7$, even the unrestricted $`Q_h`$ has **strictly smaller limsup** than the bound in Section 1. This does not determine the optimal intermediate value. It shows that a fractional division of the extra record dimension between the two axes has an obstruction.

Suppose saturation holds along a sequence with $nC^2s^2$ tending to $`\alpha`$. Take record assignments and recoveries whose worst-input pass probabilities tend to that bound, using the [fixed-channel minimax identity](identityweight.md). Use the symmetric four-center adversary of Section 3. Keep the actual record states, possibly mixed, taking a subsequential limit in their fixed dimension. The operators $`T_u`$ may likewise be treated in fixed dimension. In each direction each basis vector of the record gives two vectors in the Kraus index, so we need a span of dimension at most $2h$. Isometries of that index preserve the singular values and record effects in Section 4. Take subsequences throughout.

All inequalities of Section 4 must be tight in the limit. In particular $`b_1=1`$ for each direction, and $`\sum_u b_2=h-4`$. Suppose $`b_2<1`$ for some $u$. The leading left singular vector must be $`|0\rangle\otimes e`$ with a unit vector $e$ in the Kraus index, since $`\sum_\pm |g_\pm\rangle\langle g_\pm|`$ has a simple top eigenvalue on the two-dimensional coordinate space. If $`z_0`$ is the corresponding unit right singular vector, its entire norm is used on this direction. Writing $`W_z`$ for the isometry of the recovery restricted to the input record vector $z$, we therefore have

```math
 \left\|W_{z_0}\sqrt\tau-
 e\otimes\frac{(K_++K_-)}{2\cos\alpha}\right\|_{\rm HS}=o(1)
```

for the two labels in this pair. Use the output ordering Kraus index first and spins second. The vector $e$ can also be taken along the sequence by undoing the Kraus-index isometries. This assertion follows by expanding the orthogonal projection defining $`T_u`$ in Section 4. Its residual norm tends to zero and $`(K_++K_-)/(2\cos\alpha)`$ has coordinates $(1,0)+o(1)$.

Let $`V_0`$ denote the collective midpoint rotation of this pair. In the last display we may replace the matrix fraction by $`V_0^\dagger\sqrt\tau`$. Indeed $`K_i-V_i^\dagger\sqrt\tau=V_i^\dagger(V_i\tau V_i^\dagger-\tau)\tau^{-1/2}`$ has squared Hilbert-Schmidt norm $O(s)$ by Section 3, which applies also to $`V_0`$. Further,

```math
 \mathrm{tr}\big(\tau[\cos(n\delta J_u)-\cos\alpha]^2\big)=o(1).
```

For example, expand the square in cosines of orders one and two. The calculation of the fine overlap in Section 3 applies to both orders, with limits $`\cos\alpha`$ and $`\cos(2\alpha)`$ respectively. The reserved block has phase $O(s)$ at either order. This proves the replacement.

For any unit $`z\perp z_0`$ we have $`W_{z_0}^\dagger W_z=0`$. Therefore for $i=+,-$,

```math
 \begin{aligned}
 0&=\mathrm{tr}(\tau W_{z_0}^\dagger W_z V_i V_0^\dagger)\\
  &=\mathrm{tr}(\tau V_0(\langle e|\otimes I)W_z V_i V_0^\dagger)+o(1)
   =\mathrm{tr}(\tau(\langle e|\otimes I)W_z V_i)+o(1).
 \end{aligned}
```

The first estimate uses Hilbert-Schmidt Cauchy-Schwarz against $`W_zV_i V_0^\dagger\sqrt\tau`$ of norm one. The second uses $`\|V_0^\dagger\tau V_0-\tau\|_1=o(1)`$, again by the preceding weighted norm estimate. These amplitudes are exactly the limiting components along $e$ of the two maps $`(\langle g_i|\otimes I)T_u`$ on the orthogonal complement of $`z_0`$. On $`z_0`$ both maps give $`e\cos\alpha`$. On its complement their squared norm is bounded by $`b_2`$. Thus each squared operator norm is bounded by $`\max(\cos^2\alpha,b_2)`$. For $`0\lt b_2<1`$ this is strictly less than the required $`\cos^2\alpha+b_2\sin^2\alpha`$. Hence every $`b_2`$ is either zero or one.

When $`b_2=0`$ the two limiting record states must both be the projector on $`z_0`$, since the pass effect in the bound has rank one on that line and each state must attain its maximum. There are $8-h$ such pairs. Change to the anisotropic adversary of the deterministic proof, putting angle $x$ on the more frequent of their two axes and $y$ on the other. For each such pair its record states differ by $o(1)$ in trace norm. Replacing both by the same state changes the pass probabilities by $o(1)$, and the Gram bound for a common record applies, by linearity also to a mixed record. The remaining $h-4$ pairs each contribute at most two. The deterministic upper bound follows along this sequence. It is strictly less than the putative saturated bound since $`x>\alpha`$ and $`2F(t_X)+F(t_Y)`$ strictly decreases when budget moves from the equal allocation toward $x$ until the cutoff. For seven messages use just the strict decrease of $F$ up to that cutoff. This contradiction proves the gap.

## 5. Exactly reaching the guessing error takes longer

For each fixed small $s>0$, let $`n_*(s)`$ be the first spin count at which **no record** gives $`\epsilon_1=7/8`$ exactly. The [invariant witness criterion](collective.md#when-is-guessing-already-optimal) implies the same equality at every larger count by padding the witness. We find

```math
 \boxed{C^2s^2 n_*(s)=\frac{\pi}{2\sqrt2}+O(s).}
```

The limiting plateau in Section 1 starts at $`\pi/4`$. For any fixed $`\alpha`$ strictly between these two constants, the best error tends to $7/8$ while remaining strictly below it.

**Upper bound.** The invariant test from Section 3 already treats distinct coarse directions with $O(1/s)$ spins. Add one more invariant block of $`\lceil\pi/(2\delta)\rceil-1`$ spins to kill the relative angle $`2\delta`$ within every pair.

**Lower bound.** At exact saturation a density must commute with all relative rotations and have vanishing trace against each nontrivial relative rotation, by the same criterion. In particular it commutes with collective powers of the two single-spin matrices

```math
 U=e^{2i\delta X\cdot\sigma},\qquad V=e^{2i\delta Y\cdot\sigma}
```

and has zero expectation on $`U^{\otimes n}`$. In fact it must commute with **all** collective rotations.

Here is an elementary argument avoiding any irrational-angle assumption. The closed subgroup generated by $U,V$ contains a sequence $`R_0=V`$, $`R_{j+1}=U R_j U^\dagger R_j^\dagger`$. The distance of $`R_{j+1}`$ to identity is at most $`2\|U-I\|\|R_j-I\|`$ by expanding the commutator difference. For small $s$ this shrinks geometrically. No $`R_j`$ commutes with $U$. Otherwise, at the first such step, $`R_{j-1}U^\dagger R_{j-1}^\dagger`$ would commute with $U$, so $`R_{j-1}`$ would preserve or exchange the two eigenlines. Exchange is impossible so close to identity, and preservation would contradict the previous step.

A subsequence of the rotation axes of $`R_j`$ converges. Taking powers along that subsequence gives every rotation about the limiting axis since the nonzero angles tend to zero. One of $U,V$ moves this axis to a nonparallel line, giving all rotations about a second axis by conjugation. Rotating the second axis about the first gives a third line spanning three-space with them. Products of small rotations about these three axes fill a neighborhood of identity by the inverse function theorem. The subgroup is therefore all of the connected unit-quaternion group.

Finally, on an invariant density the expectation of $`U^{\otimes n}`$ is a convex combination of

```math
 \frac{\sin((j+1)2\delta)}{(j+1)\sin(2\delta)},
 \qquad j=n,n-2,\ldots\ge0 .
```

For completeness, the symmetric power of $j$ qubits is irreducible. Diagonal phases separate its monomials, and differentiating rotations in the two transverse directions gives raising and lowering operators linking consecutive monomials. Tensoring with one more qubit splits off the fully symmetric power of degree $j+1$. For $`j\ge1`$ the remaining piece is the symmetric power of degree $j-1$, since contraction of the extra spin with one symmetric slot via the invariant alternating form is a nonzero intertwiner onto that irreducible space. Its kernel has precisely the fully symmetric dimension. Orthogonal complements are invariant by unitarity. Induction gives the decomposition. The compression of a commuting density to each irreducible summand is scalar by invariance of its eigenspaces. Summing the normalized traces gives the displayed combination, with the weights supplied by the traces of these compressions.

All these terms are positive if $`(n+1)2\delta<\pi`$. Therefore $`n\ge\lceil\pi/(2\delta)\rceil-1`$, proving the lower bound and the claimed scale using Section 2.

## 6. What is being assumed?

In the [clock interpretation](collective.md#4-a-clock-and-four-abc-momenta) the leading $v$ is minus half the spatial scale gradient in the lab. The straight boost assumption also fixes the transverse second-order change. This matters because a transverse change of order $s^2$ affects the same transition. We assume a known boost, common frame comparison, many spins, unrestricted recovery and entangled tests. No physical law here insists that such a record be lost. Neither the axis choice nor the recovery calculation supplies an equation for gravity.

**A turning counterexample.** Hold the first-order vector $v$ fixed. Choose one vertical pair $`t_\pm=z\pm c e_3`$ with the same transverse component $z$. Use instead

```math
 b(s)=\frac{sv-s^2|v|^2 z}{1+s^2|v|^2|z|^2}.
```

Now $`b/|b|^2=v/(s|v|^2)-z`$. The two vectors $`t_\pm+b/|b|^2`$ are parallel, and the Wigner quotient can be written as

```math
 \frac{b\times(t_\pm+b/|b|^2)}{b\cdot(t_\pm+b/|b|^2)} .
```

The rotations of this pair therefore coincide **exactly**. Inverting just that common rotation gives $`Q_1\ge1/4`$. Conversely the short invariant block of Section 3 still separates the four first-order directions. Pad it with maximally mixed spins. Its Gram matrix has four two-by-two blocks of trace two, hence largest eigenvalue at most two. The one-message projection bound of Section 4 gives $`Q_1\le 2/8`$. Thus $`Q_1=1/4`$ once $n$ exceeds a sufficient length of order $1/s$, even for $`ns^2\to\infty`$. This is a choice of local comparison boosts. We have not specified a spacetime realizing the choice everywhere.

In the [ATG accounting](resolution.md#2-the-number-that-controls-recovery), sharing the exact pair label at three stations costs the triangle perimeter $P$, while sharing the fine label as well costs $3P/2$. For $r$ independent groups with no records, $`Q_1`$ multiplies across groups. One shared choice across all groups replaces $n$ by $rn$ if the comparison and the settings are identical. An identical command on separately prepared unknown labels does not guarantee that condition.

Run [the exact checks](check_regime.py) for [the results](regime_results.txt). They cover the angle identities, message bounds, all classical message partitions of the cube, and finite character and commutator checks. The limiting estimates and the necessity proof are analytic.
