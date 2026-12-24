# Should the best rule for a trip work on its two halves?

Imagine making a mark halfway along a freely falling laboratory's path. Nothing happens at the mark. If a two-state system carries everything forward, evolution over the whole trip should agree with the two successive evolutions. Can a detector choose a **best possible approximation** on every interval and meet this consistency condition?

Even a private paper notebook changes what consistency demands. In the gravitational application we can sometimes fix the clock **without requiring perfectly accurate transport**. We have to assume optimality on all the intervals.

## 1. The three tests

Use the [one-copy trace-distance problem](boostcost.md) with no discards. The ideal action is normalized chiral parallel transport $`N_L`$ in endpoint lab frames, as in [the clock experiment](spinclock.md). The matrix $L$ is invertible with determinant one. A lab implements a completely positive trace-preserving channel $C$ on a qubit. Compare three possible scores.

* **Alone.** Test the qubit only.
* **Notebook.** Test the joint state with a private classical bit. A larger classical register gives the same conclusions.
* **Quantum.** Test the joint state with an arbitrary private quantum reference.

For each score require the channel on every short interval to attain the minimum worst-case error for that interval over all inputs for that score. The channels must obey

```math
 C_{31}=C_{32} C_{21},\qquad L_{31}=L_{32}L_{21}.
```

There is no additional memory across the join, no operation chosen from the unknown input and no change to the apparatus when the interval is subdivided. A physical process with a persistent momentum or apparatus register need not obey this rule on the qubit alone.

Write $`\eta=-\log q\ge0`$, where $q$ is the ratio of smallest to largest singular value of $L$. This is the relative rapidity of the lab velocities after parallel comparison. In singular bases the strong input and output are the first basis vectors. The [optimality results](boostcost.md) give the following.

* Alone, the unique channel is amplitude damping in those bases with coherence factor $`b(q)=(1+\sqrt2\,q)/(\sqrt2+q)`$.
* For quantum references, the unique channel is conjugation by the polar unitary of $L$.
* Both channels are optimal for the notebook. When $`q<1`$, **every** notebook optimum takes the strong singular input to the pure strong output. Indeed use the classical two-label witness with weak probability $1/(1+q)$. The label measurement alone attains the optimal distance. The difference on the strong label, actual minus target, must therefore be negative semidefinite. The actual block is supported on the one-dimensional target line. A unitary optimum must consequently be diagonal in singular bases. On a pure superposition with that same weak probability, the population error already exhausts the budget and the target coherence equals the input coherence. Thus a unitary optimum can only be the polar channel.

At $q=1$ all tests demand the exact unitary channel.

## 2. Without a record even aligned boosts fail

The determinant of the linear part on the Bloch ball is $b(q)^4$. The three damping factors along its axes are $b,b,b^2$, and the basis rotations have determinant one. For the two legs let the singular ratios be $x,y$. The ratio on the whole trip is at least $xy$ by the extremal norm inequalities. The function $b$ is increasing, and

```math
 b(xy)-b(x)b(y)=
 \frac{(2-\sqrt2)(1-x)(1-y)(1-xy)}
 {(\sqrt2+x)(\sqrt2+y)(\sqrt2+xy)} .
```

Thus **any two nonzero boosts** violate determinant multiplication, independently of the endpoint rotations. With one unitary leg the optimal channels do compose by unitary covariance.

Let $h$ be the Lorentzian metric whose spin connection gives $L$. Develop the lab's $h$-unit velocity $v$ into one tangent space by parallel transport along its curve. If this developed velocity has nonzero derivative at an event, both adjacent short legs have nonzero boosts. Therefore the alone test forces the developed velocity to be constant along any smooth tested path. This also suffices.

## 3. With a record the direction of the boost matters

Compare three velocities in the middle lab frame by $h$-parallel transport. Use signature $(-,+,+,+)$. They are $`V_-,(1,0),V_+`$. Rotate the initial and final spatial axes so that both leg matrices are positive Hermitian boosts. Rotations at the ends do not affect composition. Write the boosts as positive multiples of $`I+x\cdot\sigma`$ and $`I+y\cdot\sigma`$ respectively, with Pauli matrices $`\sigma`$. Squaring the first boost and the inverse of the second gives

```math
 x=\frac{\mathbf V_-}{1+V_-^0},\qquad
 y=-\frac{\mathbf V_+}{1+V_+^0}.
```

The individual polar factors are now identity. In the product put $`d=1+y\cdot x>0`$, $`k=y\times x`$. Up to a positive scalar the product is $`dI+(x+y)\cdot\sigma+i k\cdot\sigma`$. Its polar unitary is

```math
 U=\frac{dI+i k\cdot\sigma}{\sqrt{d^2+|k|^2}}.
```

Indeed left multiplication by $`U^\dagger`$ gives a Hermitian matrix of positive trace and determinant. This is the [rotation from successive boosts](https://arxiv.org/pdf/math-ph/0401032#page=9). The greatest trace distance between the whole and split polar outputs is

```math
 \delta=\frac{|k|}{\sqrt{d^2+|k|^2}}.
```

For a pure input, minimize the modulus of the expectation of $U$ by taking equal weights on the two eigenvalues. The same argument covers a purification with spectator, and discarding part cannot increase the distance.

**Exact quantum criterion.** The three developed velocities must be linearly dependent, equivalently they lie on a common geodesic of the unit velocity hyperboloid. This follows from $k=0$. For all triples on a path, either the developed velocity is constant or two distinct velocities fix a single such geodesic containing all the others.

For a smooth path use equal short legs of parameter length $s$ about the middle event. Let $A,J$ denote the spatial parts there of $V'$ and $V''$ for the developed velocity. Taylor expansion gives

```math
 x=-sA/2+s^2J/4+O(s^3),\qquad
 y=-sA/2-s^2J/4+O(s^3),\qquad
 \delta=\tfrac14 s^3 |A\times J|+O(s^4).
```

Thus even composition error $o(s^3)$ in the quantum test requires $`A\times J=0`$. This is an error between two optimal channels. It is distinct from the first-order error of either channel against the prescribed ideal.

**Why a notebook suffices for the same local obstruction.** Suppose $`A\times J\ne0`$. This persists on a short open interval. All the optimal notebook channels on sufficiently short segments there are invertible as linear maps, because their errors against normalized transport tend uniformly to zero. In smooth frames the ideal tends to the identity. Testing four fixed linearly independent density matrices gives convergence of the entire linear map to the identity.

Take a short initial segment and allow the endpoint of a longer trip from the same start to vary just beyond that segment. The strong input ray of the longer trip varies through at least three distinct rays. In the starting frame its Bloch direction is opposite to the spatial part of the final developed velocity by [the boost identity](spinclock.md). That spatial part is $tA+t^2J/2+O(t^3)$ for duration $t$, so its direction has nonzero derivative for small positive $t$. This holds uniformly near our event.

Each such input must give a pure final output by Section 1. Its intermediate output must already be pure. Indeed an invertible positive qubit channel sends full-rank states to full-rank states, since the image of an open neighborhood is open. Thus the initial segment sends three distinct pure inputs to distinct pure outputs. Such a qubit channel is unitary. An invertible two-by-two matrix matching the three pairs of lines exists by choosing two lines as a basis and rescaling to match the third. After pulling each Kraus operator back by this matrix we obtain an operator with three eigenlines, hence a scalar. Trace preservation now gives unitarity.

Apply this argument to each leg and their union, leaving room for slightly longer trips. All three channels must be polar by Section 1, contradicting the cubic defect. Therefore exact notebook consistency also forces $`A\times J=0`$. Conversely any path on a single velocity geodesic admits the consistent polar choice in both record tests.

## 4. The gravitational implication

Take $`h=e^{2\omega}g`$ real Lorentzian with $g$ the candidate clock metric. Assume smooth metrics. A laboratory follows a $g$-geodesic with $g$-unit velocity $u$ and parameter its proper time. Put $`w=\mathrm{grad}_g\omega`$ and $`T(u)=\nabla^g_u w`$. For $`v=e^{-\omega}u`$, the [connection comparison](spinclock.md) gives

```math
 \nabla^h_u v=e^{-\omega}X,\qquad
 X=w+d\omega(u)u,\qquad
 \nabla^h_u\nabla^h_u v=e^{-\omega}\big(T(u)+[\mathrm{Hess}_g\omega(u,u)+d\omega(X)]u\big).
```

Indeed $g(X,u)=0$, so differentiating the prefactor cancels the conformal term parallel to $X$. Parallel development turns these derivatives into ordinary ones. With the qubit alone two distinct future velocities at each event suffice to force $w=0$ by Section 2. With either record, Sections 1–3 give the necessary condition

```math
 w\wedge u\wedge T(u)=0 .
```

Suppose this holds for every future timelike direction at each event. Section 5 gives a finite substitute. At $`w\ne0`$ it implies

```math
 \mathrm{Hess}_h\omega=a h+b\,d\omega\otimes d\omega
```

for smooth real scalars $a,b$ locally. Indeed the wedge identity extends to all vectors by polynomiality. Subtract its values at $u+w$ and $u$ to get $Tw$ parallel to $w$. On the quotient by the line of $w$ the induced map preserves every line, hence is scalar. Self-adjointness with respect to $g$ gives $`T=cI+d\,w\otimes d\omega`$ even for null $w$. The conformal Hessian change adds only multiples of $g$ and $`d\omega\otimes d\omega`$. The two tensor coefficients vary smoothly by linear independence.

**Curvature obstruction.** Now take the real Einstein branch supplied by the [pulse test](conformalphase.md), $`\mathrm{Ric}(h)=\Lambda h`$, and assume the curvature operator on two-forms is invertible. This holds for metrics sufficiently close through two derivatives to the unit de Sitter background since its curvature operator is the identity. Put $`\alpha=d\omega`$, $`Z=\mathrm{grad}_h\omega`$, $F=h(Z,Z)$, and $`D=da-ab\alpha`$. All derivatives below use $h$. Then

```math
 \nabla_Y Z=aY+b\alpha(Y)Z,\qquad
 dF=2(a+bF)\alpha.
```

With $`R(Y,X)=[\nabla_Y,\nabla_X]-\nabla_{[Y,X]}`$, differentiation gives

```math
 \begin{aligned}
 R(Y,X)Z&=D(Y)X-D(X)Y+(db\wedge\alpha)(Y,X)Z,\\
 \Lambda\alpha&=-3D+db(Z)\alpha-Fdb .
 \end{aligned}
```

The second line traces over $Y$ and the output. Differentiating $dF$ gives $`(da+Fdb)\wedge\alpha=0`$. The trace identity yields $`(3da+Fdb)\wedge\alpha=0`$. Wherever $`F\ne0`$, we have $`db\wedge\alpha=0`$ and $`D=-\Lambda\alpha/3`$. The curvature on $Z$ is exactly the constant-curvature part. Hence the Weyl tensor annihilates $Z$.

In four dimensions this forces the Weyl tensor to vanish for non-null $Z$. The remaining components live on a nondegenerate three-space and have zero traces. In an orthonormal basis the three off-diagonal traces each kill a distinct mixed component of the symmetric curvature matrix on pairs. The three diagonal traces give pairwise sums of the signed sectional entries equal to zero, hence all three vanish.

On any open region where $F=0$ but $`Z\ne0`$, the identity for $dF$ gives $a=0$. Then every curvature endomorphism preserves the null line of $Z$. This contradicts invertibility of the curvature operator, since the six endomorphisms would have to span the entire Lorentz algebra. For example a spatial rotation can move the direction of any given null line. By continuity the Weyl tensor therefore vanishes everywhere that $`d\omega\ne0`$.

**Conclusion.** On this Einstein branch with invertible curvature operator, if the Weyl tensor is nonzero on a dense subset, the consistent optimal record test forces $`\omega`$ constant on the connected patch. This includes a real analytic background with Weyl curvature nonzero somewhere. Then the candidate clock metric is Einstein up to an overall choice of scale. For smooth metrics we keep the density assumption. The proof uses the preceding action selection and the specified detector objective. It does not derive the Einstein property of $h$ from channel composition.

## 5. Six launch directions suffice

A follow-up gives the [exact five-direction criterion](fiveclock.md) and [one-speed schedules](launchcube.md). A separate [approximation theorem](clockerror.md) replaces exact optimality by a third-order comparison for quantum references.

At each event choose a $g$-orthonormal frame and take six distinct numbers $t$ in $[-1/2,1/2]$. Normalize the following six future timelike vectors to launch the test paths. The wedge condition is homogeneous so we can keep the unnormalized vectors in the proof.

```math
 u(t)=(1,t,t^2,t^3)^{\mathsf T},\qquad Q(t)=w\wedge u(t)\wedge T u(t).
```

The vector polynomial $Q$ has degree at most six. If it vanishes at these six points it is a constant three-vector times the product of the six linear factors. But $`u(t)\wedge Q(t)=0`$ identically and the cubic spans four-space, so the constant is zero.

Here is why this one curve already suffices for a self-adjoint $T$. Take $`w\ne0`$ and let $`\pi`$ project to the quotient by its line. The polynomial columns $`\pi T u(t)`$ and $`\pi u(t)`$ are proportional over rational functions. Any denominator in lowest terms divides every component of $`\pi u(t)`$. A common finite root $s$ means $w$ is proportional to $u(s)$, so $s$ is real by the first two coordinates. It is unique and simple because $u'(s)$ is independent of $u(s)$. The degree of the projected column is three unless $w$ is proportional to $`e_3=(0,0,0,1)^{\mathsf T}`$, when it is two. Thus the proportionality is constant with just two possible exceptions.

* For $w=u(s)$ after rescaling, it can have an extra term $c/(t-s)$. A lift of that term without $c$ is $`D_s u(t)=(0,1,t+s,t^2+ts+s^2)^{\mathsf T}`$ by subtraction of $u(s)$.
* For $`w=e_3`$ it can have an extra term $ct$, lifted using $`D_\infty u(t)=(t,t^2,t^3,0)^{\mathsf T}`$.

In either case $T$ would be a scalar matrix plus $cD$ plus a map into the line of $w$, since the cubic spans. Write $`G=\mathrm{diag}(-1,1,1,1)`$. For a map into this line the antisymmetric part of its lowered matrix wedges to zero with $Gw$. But $`(Gw)\wedge(GD-D^{\mathsf T}G)`$ has component $012$ equal to one in the first case and component $013$ equal to minus one in the second. Self-adjointness therefore gives $c=0$. This proves the full wedge identity. We make no minimality claim.

These are six velocity choices **at each event**, with all subintervals of each short path tested. They have no connection to the number of incoming pulse families used to select the action.

## 6. Two ways the conclusion can fail

**A region of constant curvature.** Take $`h=\tau^{-2}g`$ with $g$ flat Minkowski in Cartesian coordinates and $`\tau>0`$ its time coordinate. This is the flat slicing of unit de Sitter. Along every straight timelike lab, the developed velocity stays in a fixed timelike two-plane. Indeed the plane spanned by the constant tangent and the coordinate time direction is preserved under $h$-parallel transport along the line by the conformal connection formula. For a purely temporal tangent the developed velocity is constant. Thus the polar rule composes exactly on all these paths, although the scale varies and the constant-curvature values differ. More generally $`g=e^{2f(\tau)}`$ times Minkowski works for the same reason. A geodesic remains in the plane of its initial velocity and the time axis, and $h$-transport preserves this plane. Taking $`f(\tau)=\tau`$ even gives a non-Einstein $g$, since its Ricci components are $(0,2,2,2)$ on the diagonal.

**Carry the momentum through the join.** The [massive particle rule](movingprobe.md) gives a unitary $W(L,P)$ with momentum updated to $`P'=LPL^\dagger`$. It satisfies

```math
 W(L_2,P')W(L_1,P)=W(L_2 L_1,P)
```

by cancellation of the middle change of basis. It is polar for a particle starting at rest. The second leg generally starts with a different momentum, so the two rest-based optima need not compose. A consistent physical model can simply carry that information along. There is no known requirement that nature reset it or attain the same interval-by-interval optimum on the isolated qubit.

Run the [exact checks](check_routeclock.py) for the [results](routeclock_results.txt). They cover the determinant and rotation identities and the finite launch calculation. The continuous arguments use the assumptions stated above.
