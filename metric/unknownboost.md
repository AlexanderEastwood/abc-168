# Can a detector undo spin rotations without knowing the momentum?

A particle carries a spin signal. The apparatus knows how the laboratory frames are related and how fast the particle can move. It has lost the momentum label. Can **one fixed recovery** preserve an unknown qubit for every allowed launch?

For small boosts the minimum worst error is first order in the boost. Giving the apparatus the preparation probabilities in advance can reduce it to second order. So can just **three possible messages** about the momentum, with a randomized encoder. Two do not suffice under the communication assumptions below.

## 1. Which rotations must be corrected?

Use [massive spin-half kinematics](movingprobe.md). For the dependence on momentum see [Peres, Scudo and Terno, Eq. (9)](https://arxiv.org/pdf/quant-ph/0203033#page=2). Undo the known rotation for a particle at rest. Write $b,t$ for the boost and launch vectors whose lengths are the hyperbolic tangents of half the corresponding rapidities. The remaining spin rotation is

```math
 W(t)=\frac{I+i\,d\cdot\sigma}{\sqrt{1+|d|^2}},\qquad
 d=\frac{b\times t}{1+b\cdot t},\qquad
 |t|\le T<1,\quad \beta=|b|T,\quad S=\beta^2.
```

Here $`\sigma`$ denotes the Pauli matrices. Choose the third axis along $b$ when it is nonzero. Inverse rotations have **exactly** the form

```math
 Q(s,n)=\sqrt{1-s}\,I+i\sqrt s\,n\cdot\sigma,\qquad
 0\le s\le S,\quad |n|=1,\quad n\perp b.
```

Indeed for $`z=|b||t|`$ and $c$ the cosine of the angle of $b,t$, we have $`s=z^2(1-c^2)/(1+2zc+z^2)\le z^2`$ by $`(c+z)^2\ge0`$. Every $s$ is attained by $`z=\sqrt s`$, $c=-z$ with a free azimuth. At zero boost the only rotation is identity.

The recovery is a completely positive trace-preserving map on the spin. Its error is the largest trace distance to the original state, with trace distance half the trace norm of the difference. We allow an arbitrary untouched quantum reference unless otherwise specified. Equivalently compare the recovery itself to each inverse conjugation $`Q(\cdot)Q^\dagger`$, since every possible input after the rotation is still available to the test. A guarantee for all fixed momenta gives the same worst error over unknown probability distributions independent of the spin and its reference, by convexity and the inclusion of point masses. We have a single use with no separate calibration sample from that distribution.

## 2. The exact universal error

With an untouched quantum reference the minimum is

```math
 \boxed{
 E(S)=
 \begin{cases}
 \sqrt S,&0\le S\le 1/9,\\
 (S+2\sqrt{2S(1-S)})/3,&1/9\le S\le2/3,\\
 2/3,&2/3\le S<1.
 \end{cases}}
```

The optimal channel is unique. It randomly applies $`I,\sigma_1,\sigma_2`$ with probabilities $`p_0,p,p`$. For the first range use $1,0,0$. In the middle put

```math
 R=\sqrt{S(1-S)},\qquad
 p_0=1-S+\sqrt2 R-E,\qquad p=S+R/\sqrt2-E .
```

In the last range all three weights are $1/3$. Only **three adversarial launches** are needed to force the stated error and channel.

**Proof.** For the normalized Bell state $`|\Phi\rangle`$ use the orthonormal basis obtained by applying $`I,i\sigma_1,i\sigma_2,i\sigma_3`$ on its first qubit. Let $M$ denote the recovery output on this half of the Bell pair, in that basis. The ideal Bell matrix is $`qq^{\mathsf T}`$ with $`q=(\sqrt{1-s},\sqrt{s}\,n)`$. The error is at least the largest eigenvalue of $`qq^{\mathsf T}-M`$ by testing a projection onto a corresponding eigenvector.

For a real symmetric $M$ this is also an upper bound. Each real unit vector of four components represents a unitary in this basis. Diagonalize the difference to get a signed sum of unitary channels. Equality of Bell matrices implies equality of linear maps by reading off all matrix units from the second register. The triangle inequality bounds the error by half the sum of the absolute eigenvalues. This is the largest eigenvalue because the difference is traceless and nonpositive on $`q^\perp`$. Compare [Akibue, Kato and Tani, Lemma 5.2](https://arxiv.org/pdf/2301.06307#page=11). No reality or unitality restriction is imposed on competing recoveries.

For the lower bound use $`s=\min(S,2/3)`$ and three directions $`n_j`$ at azimuths separated by $120$ degrees. At launch $j$ test the real unit vector $`v_j=(a,c n_j)`$ with $a,c>0$. Their mean projector is diagonal with entries $a^2,c^2/2,c^2/2,0$. Hence the mean projection bias, and therefore the worst error, is at least

```math
 (a\sqrt{1-s}+c\sqrt s)^2-\max(a^2,c^2/2).
```

In the first range take $`a^2=(1-\sqrt S)/2`$ and $c^2=1-a^2$. Here the maximum is $a^2$ and the bias bound is $`\sqrt S`$. In the other two ranges take $a^2=1/3$, $c^2=2/3$, giving the remaining two values by substitution.

For the upper bound put $`M=\mathrm{diag}(p_0,p,p,0)`$. In the first range identity has error at most $`\sqrt S`$ by the distance of two pure Bell states. In the last range $M$ is one third of the identity on the space of all the $`q`$'s. In the middle range $`p_0+2p=1`$ and $`p_0\ge p\ge0`$. Indeed $`3p=2S-R/\sqrt2`$ and $`p_0-p=1-2S+R/\sqrt2`$. Check the inequalities by squaring at the respective thresholds. In the plane of the first basis vector and $n$, the condition $`M+EI-qq^{\mathsf T}\succeq0`$ reduces to

```math
 \begin{pmatrix}
 p_0+E-1+s & -\sqrt{s(1-s)}\\
 -\sqrt{s(1-s)}&p+E-s
 \end{pmatrix}\succeq0 .
```

The diagonal entries are nonnegative since $`\sqrt2 R\ge S`$ and $`s\le S`$. The determinant is $`(p_0-p)(S-s)\ge0`$. This completes the upper bound.

Finally, equality in the mean bias forces each $`v_j`$ to attain the largest allowed eigenvalue, so $`Mv_j=q_j(q_j^{\mathsf T}v_j)-Ev_j`$ at all three launches. These three vectors span the first three coordinates. This fixes the corresponding columns even for complex $M$, and Hermiticity and trace one fix the last column. The Bell matrix determines the channel. This proves uniqueness of the operation, independently of its implementation.

## 3. What is the reference checking?

Score only the spin, or the spin together with an untouched classical label. The minimum now is

```math
 E_{\rm spin}=\sqrt{u(1-u)},\qquad u=\min(S,1/2).
```

For the lower bound choose the inverse rotations $`Q(u,\pm n)`$ and a pure input with Bloch vector perpendicular to $n$. The target vectors rotate by opposite angles of magnitude $`\theta=2\arcsin\sqrt u`$. The trace distance between the two targets is $`\sin\theta`$, so a common output has worst error at least half that. The midpoint is forced at equality because qubit trace distance is half Euclidean distance between Bloch vectors.

For the upper bound shrink every Bloch vector by $a=1-2u$, using a mixture of identity and complete depolarization. Each unit vector and its rotated image make an angle with cosine at least $1-2S$. Thus the squared trace distance is at most $(1+a^2-2a(1-2S))/4=u(1-u)$. For every input direction one can choose a perpendicular $n$ in the allowed plane, so the midpoint argument fixes this map uniquely. Mixed inputs and a classical register add no larger error by convexity and preservation of each label's weight. Unlike [a normalized filter](boostcost.md), this target preserves the original distribution of labels.

## 4. A three-message threshold

A follow-up gives the [exact small-boost optimum with two possible messages](twomessages.md).

Allow a sender who knows the launch setting, boost and bound $T$ to send one classical message from an alphabet of size $K$. A different spin recovery is available for each message. The sender can randomize. The receiver has no shared seed or other information about the launch. Score the returned spin and its private quantum reference **after discarding the message**. The receiver knows the boost and the bound $T$. For fixed $K$ let $`e_K`$ be the smallest guaranteed error as $`\beta`$ tends to zero.

Then

```math
 e_1=\beta,\qquad
 \sqrt{S(1-S)}\le e_2\le\beta,\qquad
 \boxed{\lim_{\beta\to0^+}e_3/\beta^2=4}
```

where the first two statements are for sufficiently small positive $`\beta`$. This is a local version of the distinction between deterministic and [probabilistic unitary synthesis](https://arxiv.org/abs/2301.06307). Here the number of possible operations is fixed as the allowed rotation angles shrink.

**Lower bound.** From any Bell matrix $M$ extract the vector $`v(M)=(\mathrm{Re}\,M_{10},\mathrm{Re}\,M_{20})`$. Its difference between two states has length bounded by their trace distance. To see this, test the Hermitian observable interchanging the first basis vector with the unit vector in the difference direction and zero on their orthogonal complement. Its expectation difference is twice the length.

For $`S\le1/2`$ the ideal vectors fill the disk of radius $`R=\sqrt{S(1-S)}`$. A protocol with error $`e\lt R`$ must have the convex hull of its $K$ vectors $`v_j`$ contain the disk of radius $r=R-e$. Indeed the support in each unit direction is at least $r$. This rules out two messages.

**How close can one bit come?** In fact $`R\le e_2\le R+2S^2`$ for $`0\lt S\le1/9`$, so $`e_2=\beta-\beta^3/2+O(\beta^4)`$. Use two Bell matrices on the first three coordinates, with zero fourth row and column,

```math
 M_\pm=\begin{pmatrix}
 1-S-h&\pm S&0\\
 \pm S&h&0\\
 0&0&S
 \end{pmatrix},\qquad h=2S^2 .
```

These are positive of trace one since $`1-S-h\ge1/2`$. They realize channels by real spectral decomposition. For $`n=(n_1,n_2,0)`$ send the sign with mean $`n_1`$, giving the mixture $M$. Setting $h=0$ in that mixture gives an auxiliary matrix $M'$ with $`\|M-M'\|_{\rm op}=h`$. We claim $`M'+RI-qq^{\mathsf T}\succeq0`$. The matrix $M'+RI$ is positive definite since $`R\ge S`$ and $1-S+R>S^2/R$. Thus it suffices to check $`q^{\mathsf T}(M'+RI)^{-1}q\le1`$. Writing $`x=n_1^2`$, its left side is

```math
 \frac{s(1-x)}{R+S}+\frac{sx}{R}
 +\frac{(\sqrt{1-s}-Sx\sqrt{s}/R)^2}{1-S+R-S^2x/R}.
```

This is convex in $x$ since a square of an affine function divided by a positive affine function is convex by Cauchy-Schwarz. At $x=0,1$ the matrix inequality reduces to two-by-two blocks with nonnegative diagonals and respective determinants

```math
 (1-2S)(S-s),\qquad
 (1-S)(S-s)-RS+2S\sqrt{s(1-s)}-S^2 .
```

The second is concave in $s$ and nonnegative at both endpoints by $`R\ge S`$ and $`1-2S\ge R`$. This proves the claim. Restoring $h$ increases the largest eigenvalue of the difference by at most $h$.

**Why three messages have coefficient four.** For three messages with $`e\lt R`$ the hull must be a triangle. Write its barycentric coordinates as $`\lambda_j(x)=a_j+g_j\cdot x`$. Nonnegativity on the smaller disk gives $`r|g_j|\le a_j`$. Taking the trace of the derivative of $`x=\sum_j\lambda_j(x)v_j`$ yields

```math
 2=\sum_j g_j\cdot v_j\le
 \frac{1}{r}\sqrt{\sum_j a_j|v_j|^2}.
```

On the identity launch the actual mixture has vector $x$ of length at most $e$, hence weights at least $`a_j(1-e/r)`$. Positivity gives $`|v_j|^2\le (M_j)_{00}(1-(M_j)_{00})`$. Testing the first Bell basis vector therefore gives

```math
 e\ge4r^2(1-e/r)
```

when $`e\lt r`$. In particular every family with error $`O(\beta^2)`$ has limiting lower coefficient at least four, in the sense of the lower limit.

**Construction.** For $`R\le1/4`$ put $`s_*=(1-\sqrt{1-16R^2})/2`$. Take the three recovery unitaries $`Q(s_*,n_j)`$ at the same three azimuths as above. Recovery rotations need not be admissible noise rotations. Their vectors have length $2R$, so their equilateral triangle contains the radius-$`R`$ disk. Randomize the message with the barycentric weights of the desired vector. This matches the off-diagonal first row and column exactly. The remaining Bell difference is block diagonal. Its scalar entry has absolute value $`s_*-s`$ and the other block has trace norm at most $`s_*+s`$ by positivity of the two blocks before subtraction. Here $`s_*\ge S`$ when $`S\le1/2`$ and $`R\le1/4`$. By the real Bell matrix argument the error is at most $`s_*=4\beta^2+O(\beta^4)`$, proving the limit.

**If each message must work separately**, or the encoder is deterministic, any fixed finite alphabet leaves a first-order error. Choose $K+1$ equally spaced target directions on the radius-$`R`$ circle. Two must use a common message and the minimum separation of the target vectors is $`2R\sin(\pi/(K+1))`$. Even the weaker score averaging the error while keeping a copy of the actual message has this obstruction, since each launch must have at least one used message with error no larger than the average. With a shared random seed hidden from the score the conclusion can also change. Choose one of two orthogonal axes with a shared fair coin and send a sign whose conditional mean is the desired vector component divided by $R$. Using the corresponding signed axis of length $2R$ reproduces the same first row on average. Two messages now suffice for second-order accuracy.

## 5. Separate and shared launches

In this experiment one encoder knows all the launch settings. A collection of separate senders with no means of communicating would pose a different problem.

Use a fixed number of spins with the same known boost. There are $r$ independently adjustable hidden momenta. Each acts on one or more slots, and the groups are disjoint. Allow arbitrary joint spin recoveries. The least number of messages for uniform $`O(\beta^2)`$ accuracy with randomized encoding and no shared seed is

```math
 K_{\min}=2r+1.
```

For necessity put one spin from each group in a Bell pair with a private partner. Fill the other slots with completely mixed states, which are invariant under all rotations. Passing to the inverse task on the selected spins gives a fixed channel per message, by appending these mixed fillers and discarding their outputs. In the product Bell basis project the off-diagonal first column onto the $2r$ real coordinates having exactly one transverse excitation. The same observable argument applies. If just one group moves, the ideal vectors include its entire radius-$`R`$ disk. The hull of these $r$ coordinate disks contains the ball of radius $`R/\sqrt r`$, since the sum of the lengths of $r$ component pairs is at most $`\sqrt r`$ times the total length. Thus fewer than $2r+1$ messages cannot attain $`o(\beta)`$ error.

For sufficiency write $`x_j=\sqrt{s_j} n_j`$ in the transverse plane of each group. Their concatenation lies in the $2r$-ball of radius $`\sqrt r\,\beta`$. Enclose it in a regular simplex of circumradius $`2r\sqrt r\,\beta`$. Such a simplex in dimension $d$ has inradius $1/d$ times its circumradius, as seen by centering the $d+1$ standard basis vectors in their sum-zero hyperplane. At each vertex use the product recovery with the indicated component vectors in place of the $`x_j`$. For small enough $`\beta`$ all are admissible unitaries. Their conjugations have a common constant term, a term linear in the component vectors, and a uniform $`O(\beta^2)`$ remainder even with a reference. Indeed each factor is $`I+i x_j\cdot\sigma+O(\beta^2)`$ in operator norm and left or right multiplication bounds the trace norm by that norm times the original trace norm. Barycentric averaging matches the constant and linear terms exactly.

For a single shared momentum this needs just three values for any fixed number of spins. For one momentum per spin it needs twice the number of spins plus one. These are message alphabet counts. Only if three stations separately require a shared diagonal index of this size does the [ATG price](raymemory.md) become half the triangle perimeter times $`\log_2(2r+1)`$. It does not price the momentum readout or the physical production of a message.

## 6. What this tests about a clock

Suppose a lab is freely falling for a candidate metric $g$ and compares it to transport for $`h=e^{2\omega}g`$ using the [short-trip convention](spinclock.md). For lab proper time $`\ell`$, boost rapidity $`\eta`$, and spatial gradient $`A_u`$ of $`\omega`$ in its instantaneous rest frame,

```math
 \beta=T\tanh(\eta/2)=\tfrac12 T|A_u|\ell+O(\ell^2).
```

With fixed $T>0$, demanding uniform $`o(\ell)`$ recovery by one common operation forces $`A_u=0`$. Two distinct lab velocities at every event then force constant $`\omega`$, because $`d\omega`$ would be proportional to both velocity covectors. This is a first-order test of a family of possible launches. It uses neither an absolute spinor intensity nor an optimality requirement on each subinterval.

The hypotheses matter. Three randomized messages can already give $`o(\ell)`$ for arbitrary $`\omega`$. Knowing the preparation distribution beforehand and testing the averaged output also gives $`O(\ell^2)`$ by the [known-distribution bound](movingprobe.md). If $T$ tends to zero, even the common recovery test can lose its force. A common Lorentz comparison holds for a frame change at an event. Assigning that same transport to particles with different momenta along a finite path needs a physical mechanism. Different free particles generally follow different paths. These are operational conditions on a proposed apparatus. They supply no requirement that nature choose such an apparatus and no gravitational field equation.

Run the [exact checks](check_unknownboost.py) for the [results](unknownboost_results.txt). The all-input bounds and the small-boost limits use the analytic arguments above.
