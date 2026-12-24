# Why a paper notebook can hide a turn for two more orders

A detector tries to imitate normalized spinor transport on an unknown qubit. It must use the same rule whether we mark intermediate stops or leave the trip alone. How accurately must it approach the best possible error on each short trip before this tests the geometry?

| What we compare | Order at which the test bites | What matching through that order forces |
|---|---|---|
| Qubit alone | Third | No instantaneous boost |
| Qubit and private classical bit | Fifth | No turning of the boost direction where defined |
| Qubit and private quantum reference | Third | No turning of the boost direction where defined |

The **excess** is the worst trace distance minus the optimum on that same interval, using the chosen test. Matching through order $j$ means excess $o(s^j)$ for duration $s$. Merely bounding it by $O(s^j)$ does not suffice. All three thresholds are sharp locally where the boost rate is nonzero. The last row is the [quantum result](clockerror.md). The last two rows have exactly the same single-trip optimum. They differ in which channels can come close.

Use the [split-trip assumptions](routeclock.md), in particular trace-preserving qubit channels with exact composition, no hidden memory across a join, and estimates locally uniform in starting time. Test **all subintervals** of the path. The notebook compares a joint qubit and classical label after normalization on the whole ensemble. A single bit suffices for all the necessities below, and our construction works for arbitrary classical labels.

## 1. Three nearby inputs

Testing [two independent copies on a joint input](parallelclock.md) can select the unitary rule even without a private quantum reference.

Use [rotating frames](clockerror.md#3-the-cubic-price) removing the anti-Hermitian generator. The transport equation becomes

```math
 L'=B L,\qquad B=\tfrac12 a\, n\cdot\sigma,\qquad a>0,\quad |n|=1
```

on a smooth piece with nonzero boost rate. Write $L=UH$ in polar form over duration $s$, with

```math
 H=\exp(\eta z\cdot\sigma/2),\quad q=e^{-\eta},\qquad
 \eta z=\int a n\,dt+O(s^4),\quad U=I+O(s^3).
```

Here $z$ is the strong input direction on the Bloch sphere. The integral formula follows by comparing the [third-order transport expansion](clockerror.md#3-the-cubic-price) with the exponential of the integrated generator. Their only discrepancy through cubic order is the anti-Hermitian commutator $s^3[B',B]/12$, removed by $U$. Thus $z=n(t)+s n'(t)/2+O(s^2)$ at a fixed start $t$, and $`\eta=sa(t)+O(s^2)`$. In the [developed velocity notation](clockerror.md) $A=-a n$ and $`A\times J=a^2 n\times n'`$.

Assume notebook excess $o(s^5)$ and suppose $`n'\ne0`$ on a small open interval. Use the [two-label witness](boostcost.md#3-an-untouched-record-changes-the-optimum) supported on the two singular inputs with weak probability $1/(1+q)$. The label measurement exhausts the optimum $E=(1-q)/(1+q)$. The strong difference block, actual minus target, has negative trace. Its positive part adds directly to the error above this optimum, since the weak block has trace $E$. Projecting the strong block onto the line perpendicular to the strong output shows that the actual strong output has population $o(s^5)$ on that line. Consequently its smallest eigenvalue is $o(s^5)$.

Now use the strong inputs for intervals of lengths $s,2s,3s$ from the same start. **All three outputs after the first leg** have smallest eigenvalue $o(s^5)$. Indeed every remaining channel tends uniformly to identity, since the total error for any qubit input is $O(s)$ and the target tends to identity. It maps $I$ to at least $I/2$, so it cannot decrease a minimum eigenvalue by more than a factor of two.

Write $`\psi(w)=(1,w)^{\mathsf T}`$ in a basis with the first ray at $n(t)$. The three input coordinates are $O(s)$, separated pairwise by at least a constant times $s$ since $`n'\ne0`$. For at most four Kraus matrices $`K_i`$ of that first leg, the determinant of its output on $`\psi(w)\psi(w)^\dagger`$ is

```math
 \sum_{i\lt j}|\det(K_i\psi(w),K_j\psi(w))|^2 .
```

Each determinant inside the sum is a quadratic in $w$. Its values at the three coordinates are $o(s^{5/2})$. Interpolation divides by products of two spacings, so **every coefficient is $`o(\sqrt{s})`$**. The estimates hold uniformly on compact subintervals with $`|n'|`$ bounded away from zero.

It follows that the first leg differs from some unitary channel by $o(s)$. To see this, rotate the Kraus list to make only $`K_0`$ have nonzero trace. Then $`K_0`$ tends to identity after fixing its phase. Indeed $`\sum|\mathrm{tr}\,K_i|^2`$ is the trace of the channel as a linear map, tending to four, while $`\sum\mathrm{tr}(K_i^\dagger K_i)=2`$. For $j>0$ the coefficients of

```math
 \det(\psi,K_0^{-1}K_j\psi)
```

are the lower left entry, the difference of diagonal entries and the negative upper right entry of $`K_0^{-1}K_j`$. They are $`o(\sqrt s)`$, and $`\mathrm{tr}\,K_j=0`$ removes the remaining scalar up to this same error. Thus $`K_j=o(\sqrt s)`$, so $`K_0^\dagger K_0=I+o(s)`$ by trace preservation. Take its polar unitary.

The unitary must agree to $o(s)$ with the polar channel of the ideal transport. In singular bases the strong input is fixed to trace distance $o(s)$ by the unitary, by the population estimate and the $o(s)$ channel approximation. Its off-diagonal matrix entries are therefore $o(s)$. On a pure superposition with weak probability $1/(1+q)$, the target interchanges the populations but leaves the coherence unchanged. The diagonal unitary part already incurs population error $E$. Its change of coherence must be $o(s)$ because squared distance adds squared coherence error to $E^2$ and the permitted distance is $E+o(s)$. The relative phase hence differs from one by $o(s)$.

Subdivide as in the [quantum proof](clockerror.md#2-first-order-rigidity). In the rotating frame the first leg is $I+o(s)$ as a channel, so exact composition forces identity throughout that interval. But the [pure qubit witness](clockerror.md#3-the-cubic-price) already gives excess at least $`s^3|A\times J|/24+O(s^4)`$ for identity. This is impossible if $`n'\ne0`$. Thus the notebook assumption forces $`A\times J=0`$ everywhere. At $a=0$ that condition holds automatically.

## 2. A channel that nearly hides the turn

In the same rotating frame, continuously relax toward the **instantaneous** strong pole $n(t)$, with rate $`\lambda a(t)`$ for constant $`\lambda>0`$. For Bloch vector $r$ the equation is

```math
 r'=\lambda a\left[n-\tfrac12\big(r+(n\cdot r)n\big)\right].
```

With fixed $a,n$ this is ordinary amplitude damping with strength $`1-e^{-\lambda a s}`$, as one sees by resolving the parallel and perpendicular components. This is the [lowering-operator dynamics in equations (7)–(8)](https://arxiv.org/pdf/1407.5631#page=6) in an instantaneous basis. Products of frozen channels converge to the propagator of this linear inhomogeneous equation, so it is physical and composes. Its rate and axis here are our choices.

Undo $U$ at the output for comparison in singular bases. To order $O(s^3)$ in any fixed map norm, the resulting channel equals damping toward $z$ with

```math
 \gamma=1-e^{-\lambda\eta},\qquad b=\sqrt{1-\gamma}.
```

Indeed freezing at the midpoint incurs $O(s^3)$ by Taylor expansion of the propagator. There $n=z+O(s^2)$ and $`a=\eta/s+O(s^2)`$, and undoing $U$ also changes the channel by $O(s^3)$.

We need a much better estimate on the strong input. The output determinant $`D=(1-|r|^2)/4`$ satisfies the exact identity

```math
 D'=\lambda a\left[\tfrac14(1-n\cdot r)^2-D\right].
```

Starting at $r=z$, the solution stays within $O(s^2)$ of $z$ throughout the trip since the right side of the vector equation at $z$ is $O(s)$. Therefore $`1-n\cdot r=O(s^2)`$ and $D=O(s^5)$. In fact, for elapsed time $`0\le v\le s`$,

```math
 1-n(t+v)\cdot r(t+v)
 =\tfrac12|n'(t)|^2(v-s/2)^2+O(s^3)
```

by $`1-n\cdot r=|n-r|^2/2+2D`$. At the endpoint, after undoing $U$, the off-diagonal entry is $O(s^3)$ by the frozen comparison. The weak population is consequently

```math
 D+O(s^6)=\frac{\lambda a(t)|n'(t)|^4}{1280}s^5+O(s^6),
```

using the integral of $(v-s/2)^4$. For a turning direction the two-label test in Section 1 detects at least this population times the strong probability.

## 3. Why the whole notebook error stays within fifth order

Take $`\lambda=2/5`$. We show that no ensemble does worse than $E+O(s^5)$, uniformly where $a$ is bounded above and away from zero and the smooth coefficients have bounded derivatives. First use frozen damping from Section 2. For a notebook with mean weak population $u$, set

```math
 c=1-(1-q^2)u,\qquad F=1/c-1,\quad G=1-q^2/c,\quad H_0=b-q/c .
```

For a label of weak population $y$, the actual minus target block per unit weight has trace $Gy-F(1-y)$. Its squared eigenvalue gap is at most

```math
 [F(1-y)+(G-2\gamma)y]^2+4H_0^2 y(1-y).
```

This is the [notebook block calculation](boostcost.md#3-an-untouched-record-changes-the-optimum). The trace norm is the larger of absolute trace and gap.

**Near $u=1/2$.** Put $W=F(1-y)+Gy$. The slack of $W^2$ over the gap bound is

```math
 4\gamma(G-\gamma)y^2+4(\gamma F-H_0^2)y(1-y).
```

Both coefficients are bounded below by a positive constant times $s^2$ in a fixed neighborhood of $1/2$. At the center $`(F,G,\gamma,H_0)/\eta`$ tends to $`(1,1,\lambda,-\lambda/2)`$. Replacing the frozen channel by the actual one perturbs the diagonal by $`O(s^5+s^3\sqrt y)`$ by the strong-input estimate and the distance to the strong input. It perturbs the off-diagonal by $O(s^3)$. The squared gap thus increases by at most $`O(s^6+s^4\sqrt y)`$ since the original coherence discrepancy is $`O(s\sqrt y)`$. Subtracting the slack of at least a constant times $s^2 y$ leaves at most $O(s^6)$ by completing a square in $`\sqrt y`$. Since $W$ is bounded below by a positive constant times $s$, the norm is at most $W+O(s^5)$. The trace is unchanged. The ensemble mean of $W/2$ is $`Gu\le E`$.

**Away from $u=1/2$.** We give the details because an $O(s^3)$ channel approximation alone would be insufficient near the worst ensemble. A block bound $`U_0(1-y)+V_0 y`$ holds if

```math
 U_0\ge F,\quad V_0\ge\max(G,|G-2\gamma|),\quad
 U_0V_0-F(G-2\gamma)\ge2H_0^2.
```

* If $`G\ge\gamma`$, take $`V_0=G`$ and $`U_0=F+2(1-q/c)^2/G`$. The last inequality has slack $2(1-b)(1+b-2q)/c$, bounded below by a positive constant times $`\eta^2`$. The mean bound is $2E$ by substitution. Away from the center $`U_0-F`$ is at least a positive constant times $`\eta`$, and $1-u$ is bounded below since $`G\ge\gamma`$. Reduce $`U_0`$ by a small fixed multiple of $`\eta`$. This saves at least a constant times $`\eta`$ in mean.
* If $`G<\gamma`$, take $`U_0=F+2\gamma`$, $`V_0=2\gamma-G`$. The last inequality reduces to $`(F+\gamma)(2\gamma-G)\ge H_0^2`$. With $`x=G/\eta`$ its slack divided by $`\eta^2`$ is $`3\lambda+7\lambda^2/4-1-2\lambda x+O(\eta)`$ uniformly, since $`F/\eta=2-x+O(\eta)`$. This is strictly positive for small $`\eta`$ because $`0\le x\le\lambda`$ and $`\lambda=2/5`$. The mean bound is $`2\gamma`$, strictly below $2E$ by order $`\eta`$.

The $O(s^3)$ perturbation fits into these savings. This completes the upper bound and establishes the fifth-order threshold. In particular even matching through fourth order with a classical record allows arbitrary smooth turning where $a>0$.

**A range of rates.** In fact the same bound holds for every fixed $`0<\lambda\le1/2`$. The center argument already works on this range. Outside the center, for $`2/5\le\lambda\le1/2`$ the slack in the second case stays positive since $`3\lambda-1-\lambda^2/4>0`$. At the endpoint $`\lambda=1/2`$ the saving $`2E-2\gamma=\eta^2/4+O(\eta^3)`$ still absorbs the perturbation. For smaller positive rates below $2/5$, mix the frozen $2/5$ channel with identity using weight $`5\lambda/2`$ on that channel. Identity achieves the optimum for a notebook in singular bases. By convexity, away from the center this mixture retains a saving of order $s$, and its first-order expansion agrees with the desired channel, leaving only $O(s^2)$ to absorb. Rates above $1/2$ already cost more than $E$ at first order on the weak input.

## 4. With no reference, even a straight boost costs extra

Write $`k=3-2\sqrt2`$, and use the [single-qubit optimum](boostcost.md#2-the-qubit-without-a-reference)

```math
 b_*=\frac{1+\sqrt2 q}{\sqrt2+q},\qquad e_*=1-b_*^2=2k\eta+O(\eta^2).
```

First-order matching alone now forces the continuous relaxation of Section 2 with $`\lambda=2k`$.

To prove this, use singular bases. The channel differs from identity by $O(s)$ since the target does. Write $d$ for the strong population produced on the weak input and $f$ for the weak population on the strong input. On the weak input $`d\le e_*+o(s)`$. Average the two opposite superpositions of weak population $`y_*=1/(1+\sqrt2 q)`$ used in the single-qubit proof. The mean weak population error is

```math
 e_*+(e_*-d)y_*+f(1-y_*).
```

Since both errors are bounded by $`e_*+o(s)`$, necessarily $f=o(s)$ and $`d=e_*+o(s)`$. The coherence on the weak input must be $o(s)$ by the squared distance formula. For **every phase** of those superpositions the weak population error must be $`e_*+o(s)`$ by pairing with the opposite phase. Their coherences must therefore agree with their targets to $o(s)$. Averaging recovers $o(s)$ coherence on the strong input as well. Taking the differences for phases $0$ and $`\pi/2`$ with their opposites fixes the map on both transverse axes up to $o(s)$, since the target coherence multiplier there is $`b_*`$. This proves agreement through first order with the optimal damping map. Section 2 gives the same expansion with $`\lambda=2k`$, so subdivision proves equality with that continuous propagator.

Now start at $r=-z$. Put $`w=(1+z\cdot r)/2`$, $`r_\perp=r-(z\cdot r)z`$ and $`c_n=n\cdot z`$. Throughout the segment $`r_\perp=O(s^2)`$ from the vector equation since $n-z=O(s)$, and $`1-c_n=O(s^2)`$. Thus

```math
 \frac{w'}{\lambda a}
 =\frac{(1+c_n)^2}{4}-\frac{1+c_n^2}{2}w-\frac{c_n}{4}n\cdot r_\perp
 =c_n(1-w)+O(s^3).
```

Integration gives $`w=1-e^{-2k\eta}+O(s^4)`$ using Section 1. Undoing $U$ changes this population by only $O(s^5)$, since its rotation is $O(s^3)$ and the transverse component is $O(s^2)$. The target has zero strong population. Since $`(1-b_*)/(1+b_*)=k\tanh(\eta/2)`$,

```math
 \log b_*^2=-4\,\mathrm{artanh}(k\tanh(\eta/2))
 =-2k\eta+\tfrac16 k(1-k^2)\eta^3+O(\eta^5).
```

Consequently the solo excess is at least $`k(1-k^2)\eta^3/6+O(s^4)`$. It is $O(s^3)$ by the frozen comparison and this expansion. Cubic matching forces $a=0$. Interestingly $`0<2k<1/2`$. The very same continuous rule therefore achieves both the cubic bound for the qubit alone and the fifth-order bound with a private notebook.

## 5. What the clock would tell us

For a lab in free fall for $g$ and comparison by $`h=e^{2\omega}g`$, $a$ is the spatial magnitude of the gradient of $`\omega`$. Thus the solo test through third order fixes the scale up to a constant using two distinct velocities at every event. No Einstein assumption enters this inference. In the notebook test through fifth order the necessary condition is the [wedge identity](routeclock.md#4-the-gravitational-implication). The [five-velocity criterion](fiveclock.md) can then be used with the additional Einstein, curvature and Weyl hypotheses in that argument.

The two damping rules used for sharpness discard information from the qubit. They are allowed because we optimize approximation error. Requiring the qubit channel itself to be reversible would change the experiment. Even in the notebook test, reversible qubit channels with qubit inverses are unitary and cannot exploit the fifth-order allowance. Indeed a channel with a physical inverse permutes the Bloch ball affinely and hence preserves the center and purity. The [three-ray argument](routeclock.md#3-with-a-record-the-direction-of-the-boost-matters) gives unitarity. The unitary part of Section 1 already fixes the rotation given first-order matching. To check this, the strong difference block has trace $-E$ and determinant equal to minus the product of the two strong weights times the squared sine of the angle between the rays. Its positive part has trace $o(s)$, so this sine is $o(s)$. The remaining phase and subdivision arguments apply unchanged. The quantum cubic obstruction then returns.

We have no principle requiring an optimal detector on every interval. A persistent [momentum record](movingprobe.md) also changes the composition law. These results concern a specified measurement task and do not derive gravitational dynamics.

Run the [exact checks](check_notebooktime.py) for [the results](notebooktime_results.txt). The estimates and subdivision arguments are analytic.
