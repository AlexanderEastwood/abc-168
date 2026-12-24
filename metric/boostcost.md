# The best approximation to a spinor boost

A boost acts linearly on two spinor components. Normalize the result separately for each input and a difficulty appears. A physical device given an unknown qubit cannot generally make that change with certainty. **How close can it get if it is allowed to report failure?**

There are two sharp answers. The smaller error applies when only the spinor output is scored. The larger one applies when correlations with a record must also be right. A single untouched **classical bit** already enforces the larger error. The [clock application](spinclock.md) uses these bounds for transport between freely falling laboratories.

## 1. One unknown input

Let $L$ be invertible on a finite-dimensional complex Hilbert space. The target on a normalized input is

```math
 N_L(\rho)=\frac{L\rho L^\dagger}{\mathrm{tr}(L\rho L^\dagger)} .
```

A candidate device uses one copy, no description of the input and no correlated side information. Its success branch $`\mathcal E`$ is any completely positive trace-nonincreasing map on that space. It must have success probability $`\mathrm{tr}\,\mathcal E(\rho)\ge p`$ on **every** input, where $`0\lt p\le1`$. The accepted output is divided by this probability. Failure outputs are not scored. Any internal ancillas, unobserved outcomes or feedback are included in the map. No information about a private reference may be used to choose it.

Minimize the largest trace distance between accepted and target outputs over allowed maps. Use $`D(\rho,\sigma)=\|\rho-\sigma\|_1/2`$. Write $`E_{\mathrm{solo}}`$ for this minimum when all states of the given system are tested. Write $`E_{\mathrm{ref}}`$ for the minimum when the map and target act on one part of an arbitrary joint state, using the identity on the other part and normalizing **the whole output** on success. Define

```math
 q=\frac{s_{\min}(L)}{s_{\max}(L)},\qquad
 r=\min\{1,q/\sqrt p\}.
```

Here $s$ denotes a singular value. Then

```math
 \boxed{\begin{aligned}
 E_{\mathrm{solo}}&=\frac{1-r^2}{(\sqrt2+r)^2}
 &&\text{for one qubit},\\
 E_{\mathrm{ref}}&=\frac{1-r}{1+r}
 &&\text{in any finite dimension}.
 \end{aligned}}
```

The first value is unchanged if only pure inputs are tested. The second is unchanged if only a classical binary reference is allowed, or if arbitrary quantum references are allowed. The score on the **joint** state counts changes to the distribution of accepted labels. A score averaged over a fixed prior after normalizing separately at each label is different.

This uses a worst-input distance for postselected operations as in [Gavorová](https://arxiv.org/abs/2011.08487) and [Shi and Waks, equations (2)–(8)](https://arxiv.org/pdf/2110.02290#page=3). Their normalization distance gives the upper bound for a residual positive filter in Section 3. Here we also minimize over physical approximants subject to a probability floor. We make no claim of priority.

Pre- and post-unitaries are free for both distances. By singular value decomposition and scalar normalization the target can be taken diagonal, with largest entry one and smallest $q$. If $`p\le q^2`$, using the target itself as a success Kraus operator gives zero error in both tests. Henceforth $p>q^2$, so $`0\lt r<1`$.

## 2. The qubit without a reference

Label the singular vectors $0,1$ in decreasing order. For an input with population $x$ on 1 the target population is $q^2x/(1-x+q^2x)$. Use a new population variable

```math
 y=\frac{px}{1-x+px},\qquad
 d=1-(1-r^2)y,\qquad
 f_r(y)=\frac{r^2 y}{d}.
```

As $x$ ranges from zero to one so does $y$. The target population equals $`f_r(y)`$.

**Lower bound.** Let $e$ be the worst error. On input 1 the accepted output must have population at least $1-e$ on 1. Denote the device's probabilities of success on 0 and 1 by $`p_0,p_1`$. Now test the two pure inputs

```math
 \sqrt{1-x}\,|0\rangle\ \pm\ \sqrt x\,|1\rangle.
```

Average the accepted outputs weighted by their probabilities of success. The unnormalized coherences cancel before division. The resulting population on 1 is at least

```math
 (1-e)\frac{p_1x}{p_0(1-x)+p_1 x}\ \ge\ (1-e)y
```

since $`p_0\le1`$ and $`p_1\ge p`$. Both targets have the same population $`f_r(y)`$, so the average is at most $`f_r(y)+e`$. Trace distance bounds the difference for every yes-or-no measurement. Consequently

```math
 e\ge\frac{y-f_r(y)}{1+y}.
```

Substituting $`y_*=1/(1+\sqrt2 r)`$ gives the claimed lower bound. Only three pure test states were needed, including input 1. Their orientation and mixing depend on the target and the stated probability floor.

**Matching device.** Apply the filter $`\mathrm{diag}(1,\sqrt p)`$ first. On success the normalized state has population $y$ and off-diagonal entry $z$ with $`|z|^2\le y(1-y)`$. Set

```math
 b=\frac{1+\sqrt2 r}{\sqrt2+r},\qquad
 \gamma=1-b^2=\frac{1-r^2}{(\sqrt2+r)^2}.
```

Apply amplitude damping with Kraus operators $`\mathrm{diag}(1,b)`$ and $`\sqrt\gamma\,|0\rangle\langle1|`$. These preserve total probability. The final population and coherence are $b^2y,bz$. The target after the first filter would apply the normalized residual filter $`\mathrm{diag}(1,r)`$ instead, giving $`f_r(y),rz/d`$. For a traceless Hermitian difference of two qubit states the squared trace distance is the squared population difference plus squared modulus of the coherence difference. Thus

```math
 D^2\le (b^2 y-f_r(y))^2+y(1-y)(b-r/d)^2 .
```

For every $y$ the slack is exactly

```math
 \gamma^2-(b^2 y-f_r(y))^2-y(1-y)(b-r/d)^2
 =\frac{\gamma^2(1-y)[1-(1+\sqrt2 r)y]^2}{d}\ge0 .
```

This proves the minimax value, including mixed states. The lower-bound witnesses are precisely at zeros of this slack. The optimal device deliberately gives up some fidelity on the weak singular vector, buying a better guarantee on the superpositions.

**Uniqueness of the successful operation.** For $p>q^2$, achieving the bound forces equality throughout the lower bound at $`y_*`$. Thus $`p_0=1`$, $`p_1=p`$, input 0 is sent to 0 with certainty and the accepted population on 1 from input 1 is exactly $`1-\gamma`$. Here 0 and 1 denote basis states. The last output has zero coherence since its population error already exhausts the trace distance budget.

Write the success Kraus matrices as

```math
 K_i=\begin{pmatrix}a_i&t_i\\0&c_i\end{pmatrix}.
```

The columns of coefficients obey $`\|a\|^2=1`$, $`\|c\|^2=p b^2`$ and $`\|t\|^2=p\gamma`$. The success effect is bounded by the identity with top entry one, forcing $`\langle a,t\rangle=0`$. Zero coherence for input 1 gives $`\langle t,c\rangle=0`$. For either of the superposition witnesses, the population error also exhausts the budget, so the output coherence must match the target. Since $r/d=b$ there, this gives $`\sum_i a_i\bar c_i=\sqrt p\, b`$. Equality in Cauchy-Schwarz forces $`c=\sqrt p\, b a`$. These inner products fix the map on all matrix entries. It is precisely the filter followed by damping. This does not fix the failed output or any particular lab implementation.

**If only four rays are tested.** Consider a regular tetrahedron with one vertex at the weak singular vector 1. Keep the success floor on all inputs. The other three states have $x=1/3$ and cancelling coherences. With $y=p/(2+p)$ and $d$ as above, the exact four-input optimum for $p>q^2$ is

```math
 e_4=\frac{y-f_r(y)}{1+y},\qquad
 e_4\big|_{p=1}=\frac{1-q^2}{2(2+q^2)}.
```

Average the three states with the same argument as for the two signs in the lower bound. To attain it, filter as above and damp with probability $`e_4`$. Then reduce the net coherence multiplier after filtering from $`\sqrt{1-e_4}`$ to $r/d$. This is possible by randomly applying a phase flip, since

```math
 (1-e_4)d^2-r^2
 =\frac{(1-r^2)((1-y)^2-2r^2 y^2)}{1+y}\ge0
```

for $`0\lt y\le1/3`$. The other three outputs now have the exact target coherences and population error $`e_4`$, as does the weak pole. This is one aligned design, without an optimality claim over orientations.

## 3. An untouched record changes the optimum

Put the same two extreme input vectors in correlation with two different classical labels, with probabilities $1-x,x$. In the accepted state the frequency of the second label must be at least $y$, regardless of what happens to the system. The target frequency is $`f_r(y)`$. Measuring the label alone gives

```math
 e\ge y-f_r(y).
```

At $y=1/(1+r)$ this equals $(1-r)/(1+r)$. Even a completely decohered reference suffices for this lower bound.

For the upper bound write the normalized singular values as $`s_j\in[q,1]`$. Use a single success operator with corresponding diagonal entries

```math
 a_j=\max(\sqrt p,s_j).
```

It has success probability at least $p$. The residual filter $M$ taking this accepted state to the target has entries $`s_j/a_j\in[r,1]`$. Extend by the identity on any reference. The [normalization formula](https://arxiv.org/pdf/2110.02290#page=3) gives the required bound. To see it directly, purify the accepted state. The normalized filtered purification is a purification of the target. Writing $`m=\langle M\rangle`$ in the first purification, their squared overlap obeys

```math
 \frac{m^2}{\langle M^2\rangle}\ge
 \frac{m^2}{(1+r)m-r}\ge\frac{4r}{(1+r)^2}.
```

The first inequality follows from $`(I-M)(M-rI)\ge0`$, the second from $`[(1+r)m-2r]^2\ge0`$. Trace distance between pure states is the square root of one minus squared overlap and cannot increase on discarding the purification. This proves the second optimum.

For $`r<1`$ the record-sensitive error is strictly larger since $`(\sqrt2+r)^2>(1+r)^2`$. At $p=1$ the reference-optimal choice keeps the unitary part of the singular value decomposition alone. The qubit-only optimum uses damping. The distinction between classical and quantum records matters for deciding which devices are optimal.

**What if arbitrary quantum references are tested?** The optimum then fixes the successful map on the span of any strong and weak singular vectors, for $p>q^2$. Equality in the classical lower bound already forces $`p_0=1,p_1=p`$. Take the pure joint input $`\sqrt{1-x}\,|0,0\rangle+\sqrt x\,|1,1\rangle`$ with $y=1/(1+r)$. The accepted and target reference populations on label 1 are $y$ and $1-y$. Testing just the label already achieves the full allowed distance.

For a Hermitian traceless difference, a projector attaining the positive trace-distance bias must contain its positive eigenspace and annihilate its negative eigenspace, by summing in an eigenbasis. Therefore the difference has zero off-diagonal block between the two labels. The target coherence has magnitude $`\sqrt{y(1-y)}`$, so this requires

```math
 \mathcal E(|0\rangle\langle1|)=\sqrt p\, |0\rangle\langle1|.
```

Taking the indicated matrix element in a Kraus expansion saturates Cauchy-Schwarz since the two output columns across all Kraus operators have total squared norms one and $p$. Hence each Kraus operator sends $`|0\rangle`$ to $`a_i|0\rangle`$ and $`|1\rangle`$ to $`a_i\sqrt p\,|1\rangle`$ for the same $`a_i`$, with $`\sum_i|a_i|^2=1`$. In two dimensions this fixes the whole success operation to the undamped filter. In higher dimensions we have made no assertion of uniqueness on intermediate singular spaces. The argument uses an entangled input for rigidity, although the optimal error itself needs only a classical flag for its lower bound.

**The surprise with a classical notebook.** The best qubit-only device in Section 2 is *also* optimal for all classical references. The error increases but the optimal device need not change. The undamped filter and the damped one both attain the optimum. This contrasts with the rigidity just proved for quantum references.

To prove it, first apply the filter $`\mathrm{diag}(1,\sqrt p)`$ and use the distribution of the labels conditioned on that success. The damped channel acts directly on this ensemble. The target applies $`\mathrm{diag}(1,r)`$, normalizing over the entire ensemble. Let $u$ be its mean population on 1 and set

```math
 c=1-(1-r^2)u,\qquad A=1/c-1,\qquad B=1-r^2/c,\qquad E=(1-r)/(1+r).
```

In particular $A(1-u)=Bu$. For each classical label let $y$ be its population on 1 and $z$ its coherence. The difference block per unit weight is

```math
 \begin{pmatrix}
 -A(1-y)+\gamma y & (b-r/c)z\\
 (b-r/c)\bar z & (B-\gamma)y
 \end{pmatrix},
```

where $`b,\gamma`$ are those of Section 2. The trace norm of a Hermitian two-by-two matrix is the larger of the absolute trace and the eigenvalue gap. The trace here is $By-A(1-y)$, and the gap squared is at most

```math
 [A(1-y)+(B-2\gamma)y]^2+4(b-r/c)^2y(1-y).
```

Bound the norm by $U(1-y)+Vy$. It suffices by expanding its square and comparing coefficients that

```math
 U\ge A,\qquad V\ge\max(B,|B-2\gamma|),\qquad
 UV-A(B-2\gamma)\ge 2(b-r/c)^2.
```

* If $`B\ge\gamma`$, take $V=B$ and $U=A+2(1-r/c)^2/B$. The third inequality reduces to $`(1-r/c)^2+\gamma A\ge(b-r/c)^2`$. Their difference is $`(1-b)(1+b-2r)/c\ge0`$. The mean bound is $U(1-u)+Vu=2E$ by substitution.
* If $`B<\gamma`$, take $`U=A+2\gamma`$ and $`V=2\gamma-B`$. The third inequality reduces to $`(A+\gamma)(2\gamma-B)\ge(b-r/c)^2`$. Subtraction gives exactly $`2\gamma(r^2/c-b^2)`$, since $`(b-r)^2=\gamma(1-r^2)`$. This is positive by the case condition. The mean bound is $`2\gamma\le2E`$.

The joint trace norm is the mean of the block norms. Dividing by two proves the assertion. Thus the classical and full quantum tests have the same optimal value but different sets of optimal operations.

## 4. Joint controls and a protected subspace

For two qubits tested without any reference, see the [independent-channel threshold and the shared coin](coin.md).

For $n$ slots with invertible target $`L_1\otimes\cdots\otimes L_n`$, put $`\eta_j=-\log q_j`$ and $`\beta=-\tfrac12\log p`$, using natural logarithms. Singular values multiply, so with a private record the joint optimum is

```math
 E_{\mathrm{ref}}=\tanh\left(\frac{(\sum_j\eta_j-\beta)_+}{2}\right).
```

Here $`x_+=\max(0,x)`$. A product of filters attains this joint optimum too. Choose $`0\le\beta_j\le\eta_j`$ with sum $`\min(\beta,\sum_j\eta_j)`$ and apply the preceding clipping rule at each floor $`e^{-2\beta_j}`$. Joint success meets the floor even for entangled inputs, and the product residual filter has the required singular extremes.

If every slot may hold an arbitrary input, applying the **same** boost to all of them still counts its rapidity $n$ times. This differs from [sharing one classical control record](raymemory.md). On a restricted subspace there can be a dramatic exception. Two qubits transformed by the same matrix preserve their antisymmetric singlet line up to the determinant. Four qubits contain two independent singlet pairings, for example pairing 12 with 34 or 13 with 24. Expanding them in the computational basis shows they are not proportional. On their span $`L^{\otimes4}`$ acts by the common scalar $`(\det L)^2`$, so the identity channel implements the normalized target exactly there, even with a reference. The restricted input space carries a logical qubit. This is the familiar collective symmetry mechanism of [decoherence-free encodings](https://arxiv.org/abs/quant-ph/9807004), applied here to invertible filters.

We have specified a target rule, quantum dynamics on a single input and a loss criterion. These are conditional operation bounds, without any conclusion that physical spinors must be transported as unknown qubits.

Run [the exact checks](check_boostcost.py) for the [results](boostcost_results.txt). They test the slack factorization, witnesses, product rule and singlet subspace over exact numbers.
