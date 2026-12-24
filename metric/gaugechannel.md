# What information must survive a gauge measurement?

Imagine storing a quantum state in the choice of three paths. The apparatus records a single bit about interference, and we try to restore the state with everything left in the apparatus. **Even an extremely rare click can obstruct exact restoration.** In a calibrated experiment its leading disturbance vanishes precisely at the [squared-area condition](gaugesky.md). This gives an information test for that condition.

The record rule matters. If we run many identical experiments and record each bit separately, a nonscalar response permits at most **one perfectly protected qubit per use**. If we record only the total number of clicks while keeping the individual alternatives coherent, an encoding can protect asymptotically **one qutrit per use**, for every response. The latter even admits an encoder and decoder independent of the common response. Information conservation by itself therefore leaves the geometry open.

## 1. A coherent probe of three curvature modes

Use the four-dimensional $SU(2)$ setup and the bivector basis of [the gauge experiment](gaugesky.md). Choose orientation so that
```math
 X=fJf^{\mathsf T}>0,\qquad P=Jf^{\mathsf T}X^{-1/2}.
```
This assumes definiteness. The columns of $P$ are orthonormal for the wedge pairing $J$, and $`fP=\sqrt X`$. The three-plane they span is the $J$-orthogonal complement of $`\ker f`$. Thus after learning $`G=f^{\mathsf T}f`$ by the earlier planar and joint comparisons, the apparatus can use **any** $J$-orthonormal frame of that complement. This changes $P$ by a right orthogonal matrix and leaves the singular values of $fP$ unchanged. Choosing the plane requires prior information about the field. No assumption that $X$ is scalar enters this calibration.

Here is an ideal path construction. A nonzero column of $P$ cannot be a single simple bivector since it has positive wedge square. Use six independent simple bivectors $`B_\ell`$, each made of two future timelike directions for the given signal cone. These exist since a linear form vanishing on all such pairs vanishes by polynomial continuation. Expand each column as $`\sum_\ell c_{\ell i}B_\ell`$.

* Put a doublet and a second, accessible doublet in the normalized antisymmetric singlet $`|s\rangle`$. The input qutrit has basis $`|i\rangle`$ for $i=1,2,3$. An additional path bit starts in an equal superposition.
* Use a common sequence of small two-step comparisons, one per nonzero coefficient $`(\ell,i)`$. Scale both steps by $`h\sqrt{|c_{\ell i}|}`$ and choose their order so switching from baseline to alternative gives signed bivector $`c_{\ell i}B_\ell`$ at scale $h$. All branches pass through the same stage endpoints. The second doublet always follows the baseline. The first follows it too, except when the path bit is one and the stage belongs to the selected $i$, in which case it takes the alternative.
* Interfere coherently. Declare a click for the **joint projection** onto the path difference $`(|1\rangle-|0\rangle)/\sqrt2`$ and the qutrit sum $`\sum_i|i\rangle/\sqrt3`$. Keep the orthogonal complement as a single coherent no-click output. Only this binary outcome is made classical. No independent which-path record is allowed.

Write $`U_0`$ for the full baseline transport and $`U_i`$ for the switched transport. Factoring out the baseline as in [the joint calculation](gaugesky.md#4-a-joint-interference-measurement-resolves-the-missing-information) gives
```math
 U_0^{-1}U_i=I+h^2 T(fP_i)+O(h^3),
 \qquad T(v)=\sum_j v_jT_j .
```
The stage offsets and preceding short transports only affect the remainder. After suppressing fixed output labels the click map is
```math
 K_1|i\rangle=\frac{1}{2\sqrt3}\big((U_i-U_0)\otimes U_0\big)|s\rangle .
```
The three vectors $`(2T_j\otimes I)|s\rangle`$ are orthonormal by the maximally mixed one-doublet state and the generator normalization. The common $`U_0\otimes U_0`$ preserves inner products. It follows that the click effect on the input, in the displayed canonical frame, is
```math
 E_h=K_1^\dagger K_1=\frac{h^4}{48}X+O(h^5).
```
Another frame conjugates the leading matrix by an orthogonal matrix. The factor $1/48$ includes both the path interference and the projection of three alternatives onto one. This construction assumes controllable coherent routing, repeatable fields, matched dynamical phases and access to both doublets. The second doublet belongs to the instrument. An external reference entangled with the unknown input remains inaccessible throughout.

## 2. Binary instrument lemma

Consider any finite input dimension with one linear map $`K_z`$ per recorded outcome $z=0,1$, allowing different output dimensions. Put
```math
 K_1^\dagger K_1=E,\quad K_0^\dagger K_0=I-E,\quad
 a=\lambda_{\min}(E),\quad b=\lambda_{\max}(E),\qquad
 c=\sqrt{ab}+\sqrt{(1-a)(1-b)} .
```
The outcome is classical, so there is no coherence between the two branches. All quantum outputs within each branch are accessible. A decoder may depend on the outcome. Compare the decoded state, ignoring the classical flag, with the original input including any untouched reference.

**Exact restoration with a herald.** The best probability of declaring success and restoring every state exactly is
```math
 p_{\rm exact}=1-b+a .
```
If only click events may succeed, the best joint probability of click and exact restoration is $a$. These are measurement reversal bounds as in [Oi, pp. 3–4](https://arxiv.org/pdf/1404.3784#page=3). For the deterministic correction criterion see also [Gregoratti and Werner, Proposition 1](https://arxiv.org/pdf/quant-ph/0403092#page=4).

For a direct proof, every effective successful Kraus map must take every vector to a multiple of itself, since the sum of its positive output terms on a pure input has rank at most one and lies on the input ray. Linearity on basis vectors and their sums makes each map a scalar times the identity. The total success effect for branch $z$ is thus $`p_z I\le K_z^\dagger K_z`$. The largest $`p_z`$ is its least eigenvalue. Undo the isometric factor of $`K_z`$ on its image, then apply a diagonal filter multiplying each positive singular mode by the smallest singular value divided by its own. If the minimum is zero simply reject that branch. The resulting successful maps preserve entanglement with every reference. This proves the two formulas, including the bound for arbitrary sequences of conditional corrections collapsed to their successful maps.

**Best deterministic approximation.** The smallest possible worst-case trace distance, with the factor $1/2$ in trace distance, is
```math
 \boxed{\delta=(1-c)/2 .}
```
The best minimum squared fidelity on pure joint inputs is $`1-\delta`$. Both optima are attained by undoing just the isometric factors. The two assertions use independent optimization over all trace-preserving decoders.

To see the lower bound on disturbance, take orthogonal eigenmodes $u,v$ of the extremal eigenvalues and use $`(|u,0\rangle+|v,1\rangle)/\sqrt2`$ with orthogonal reference labels. The scalar case is immediate. For decoder Kraus operators $`D_{zj}`$ the overlap of the final density matrix with this pure joint state is
```math
 \frac14\sum_{z,j}
 \left|\langle u|D_{zj}K_z|u\rangle+
       \langle v|D_{zj}K_z|v\rangle\right|^2
 \ \le\ \frac14\sum_z(\|K_zu\|+\|K_zv\|)^2
 =\frac{1+c}{2}.
```
Use the triangle inequality on the list indexed by $j$ and decoder completeness. Testing the original projector bounds trace distance below by one minus this overlap.

For attainment undo each isometry on its image and complete the decoder arbitrarily off that image. The effective Kraus operators are $`\sqrt E`$ and $`\sqrt{I-E}`$. In an eigenbasis with eigenvalues $`e_i`$ this multiplies each matrix entry by $`C_{ij}=w_i\cdot w_j`$ where
```math
 w_i=(\sqrt{e_i},\sqrt{1-e_i}).
```
These are unit vectors on an arc with endpoint inner product $c$. Their projections on the unit angular bisector are at least $`\sqrt{(1+c)/2}`$. For any pure joint input write $`\sum_i\sqrt{p_i}|i\rangle|r_i\rangle`$ with normalized reference vectors. The vectors $`|i\rangle|r_i\rangle`$ are orthonormal even when the $`r_i`$ are not. The output overlap is $`\|\sum_i p_i w_i\|^2\ge(1+c)/2`$.

In that same basis the input minus output is traceless and is a rank-one positive matrix minus a positive semidefinite matrix. It has at most one positive eigenvalue, so half its trace norm is its largest eigenvalue, or zero. Its entries $`\sqrt{p_i p_j}(1-C_{ij})`$ are nonnegative. To maximize its Rayleigh quotient one may take a nonnegative unit vector $x$. Write $`y_i=x_i\sqrt{p_i}`$, so $`\sum_i y_i\le1`$. The quotient satisfies
```math
 \left(\sum_i y_i\right)^2-\left\|\sum_i y_i w_i\right\|^2
 \le \frac{1-c}{2}\left(\sum_i y_i\right)^2\le\delta .
```
Convexity extends the trace-distance bound to mixed inputs. This proves the lemma.

## 3. A leading information test

Let $`\alpha,\beta`$ be the least and greatest eigenvalues of $X$. The optimal losses from the experiment are
```math
 \begin{aligned}
 1-p_{\rm exact}(h)&=\frac{h^4}{48}(\beta-\alpha)+O(h^5),\\
 \delta(h)&=\frac{h^4}{192}(\sqrt\beta-\sqrt\alpha)^2+O(h^5).
 \end{aligned}
```
Indeed the eigenvalue extrema change by at most the operator norm of the remainder in $`E_h`$. Substitute in the lemma, using $`4\delta=(\sqrt b-\sqrt a)^2+(\sqrt{1-a}-\sqrt{1-b})^2`$ and $`\alpha>0`$. Exact restoration conditional on a click via an additional heralded filter has best worst-case conditional success $a/b$ for $b>0$. This tends to $`\alpha/\beta`$. The bound follows because the best joint success is $a$ and some input clicks with probability $b$.

Consequently each condition, $`1-p_{\rm exact}=o(h^4)`$ and $`\delta=o(h^4)`$, is equivalent to $X$ being scalar. The same holds for conditional success tending to one. Merely demanding that the unconditioned error tend to zero admits **every** definite response. Even at scalar $X$ the finite-$`h`$ corrections can spoil exact restoration. For example, allow a relative change $`1+\xi h`$ in both step lengths at just the stages assigned to input one. This keeps the same limiting calibration. In the relative transports it adds $`2\xi h^3 T(fP_1)`$ in column one and changes the others only at order $h^4$ or higher. Indeed the stage displacements change by $O(h^2)$ and the leading term is quadratic in step scale. Thus the $h^5$ coefficient in $`(E_h)_{11}-(E_h)_{22}`$ changes by $`4\xi X_{11}/48`$. Except for at most one $`\xi`$ this coefficient is nonzero.

The test can be applied at every event of a smooth region. Under the preceding assumptions, passing it yields a Riemannian Einstein metric with one Weyl half zero by [the perfect-connection argument](gaugesky.md#3-the-geometry-forced-by-the-ambiguity). Here are three essential qualifications.

* The input is the state of a particular three-mode controller. If no classical record is made and the full apparatus stays coherent, the whole experiment is an isometry and can always be undone on its image. Conversely discarding other outputs can obstruct even a scalar effect. For example throwing away the input and replacing it by a fixed state after a state-independent coin toss destroys it completely.
* The normalization on the specified probe plane is part of the test. Replace $P$ by $P X^{-1/2}$ and the response $f P X^{-1/2}=I$ passes for **every** definite field. The resulting Gram matrix for the wedge pairing is $X^{-1}$, so this requires a different physical calibration.
* No principle here selects $SU(2)$, the input modes, the record rule, or the fourth-order requirement. The inferred positive metric and the causal metric used to choose timelike paths have different roles.

## 4. Separate records and a single shared count

Fix the same binary instrument on each of $n$ qutrits at a fixed scale, with no dependence on earlier results. Write $`L_s=\bigotimes_{j=1}^n K_{s_j}`$ for each binary string $s$. An exact quantum code is a subspace on which every state, including arbitrary superpositions entangled with a reference, can be decoded deterministically. We allow collective encoding and decoding and count the dimension of the protected input.

For any classical outcomes with one coherent branch map each, exact correction on a code is equivalent to **each effect compressing to a scalar** there. Necessity is the successful-map argument of section 2 restricted to the code. Sufficiency follows since every nonzero branch then acts on it by a scaled isometry. This is the flagged special case of the [Knill–Laflamme condition, Theorem 3.2](https://arxiv.org/pdf/quant-ph/9604034#page=13).

### Independent classical records

When the whole string is classical, the maximum exact code dimension is
```math
 D_{\rm separate}(n)=
 \begin{cases}
 3^n& a=b,\\
 2^n& a\lt b .
 \end{cases}
```
In the nonscalar case the two positive operators
```math
 R=(E-aI)/(b-a),\qquad S=(bI-E)/(b-a)
```
each have rank at most two and sum to the identity. Their $n$-fold strings lie in the span of the recorded effects $`L_s^\dagger L_s`$. On a correctable code these strings therefore compress to nonnegative scalars times the identity. At least one scalar is positive since they sum to one. That string has rank at most $2^n$, bounding the dimension even for entangled codes. For attainment take a middle eigenvector of $E$ with eigenvalue $m$ and the unit vector
```math
 \sqrt{\frac{b-m}{b-a}}\,u+\sqrt{\frac{m-a}{b-a}}\,v
```
from the two other orthonormal extremal eigenvectors. On their two-dimensional span the compression of $E$ is $m I$. Its tensor powers attain the bound, including when $m$ coincides with an endpoint. The code can use knowledge of the response.

For the entire uncoded input the largest probability of heralded exact restoration is $(1-b+a)^n$. Indeed minimum eigenvalues multiply on each branch and sum over strings by the same filter argument. The jump in exact code dimension at a scalar response coexists with continuous degradation under this probabilistic criterion.

There is also an exact deterministic block formula. On the entire uncoded input the optimal worst-case trace distance with a reference is
```math
 \delta_n=1-(1-\delta)^n .
```
To prove it, the square roots of outcome probabilities on a basis word $I$ form the unit vector $`w_I=\bigotimes_j w_{i_j}`$. Let $`z=(w_u+w_v)/2`$ for the two extremal modes. Then $`\|z\|^2=1-\delta`$ and $`w_i\cdot z\ge 1-\delta`$ for every letter. All $`w_I`$ therefore project onto the unit direction of $`z^{\otimes n}`$ by at least $`(1-\delta)^{n/2}`$. Undo the isometries on every branch. The Rayleigh quotient proof in section 2 with these vectors bounds the distance above by $`\delta_n`$. Conversely take the maximally entangled input on the $2^n$ words using just $u,v$, paired with distinct reference labels. The same decoder triangle inequality as in section 2 bounds its overlap above by
```math
 \sum_s\left(2^{-n}\sum_{I\in\{u,v\}^n}\|L_s|I\rangle\|\right)^2
 =\left\|2^{-n}\sum_{I\in\{u,v\}^n}w_I\right\|^2
 =\|z^{\otimes n}\|^2.
```
This proves optimality even with joint decoding. In particular, if $h$ tends to zero and $`nh^4\to t>0`$, the disturbance converges to
```math
 1-\exp\left(-\frac{t}{192}(\sqrt{\beta}-\sqrt{\alpha})^2\right).
```
At this repetition scale a nonvanishing effect remains for every nonscalar $X$.

### Only the total is classical

Instead append the flag bits coherently. Project onto total count $k$, giving **one** map
```math
 A_k=\sum_{|s|=k}|s\rangle\otimes L_s
```
with $`|s|`$ the number of ones. Keep the string register available for coherent operations inside that sector. Erasing a previously classical string from a log would not restore this coherence.

In a common eigenbasis of $E$, the diagonal entries of $`A_k^\dagger A_k`$ on basis words $`i_1\cdots i_n`$ are the coefficients of $t^k$ in
```math
 \prod_{j=1}^n (1-e_{i_j}+t e_{i_j}) .
```
Only the three letter counts matter. All words with a fixed composition therefore span an exact code. At least one composition has size at least $`3^n/\binom{n+2}{2}`$, giving limiting rate $`\log_2 3`$ qubits per use. For three uses even the six permutations of $123$ work. These codes permit calibrated eigenbases.

### A common code without knowing the response

In fact both the encoding and the decoder can be chosen once for **all** identical binary instruments with fixed finite output spaces. This assertion concerns correction of the qutrits given the repeated instrument. It does not supply a field-independent choice of the canonical probe plane in section 1.

Consider the complex algebra $`\mathcal A`$ of input operators commuting with all permutations of the $n$ sites. Its dimension is $`\binom{n+8}{8}`$. Indeed matrix entries indexed by two length-$`n`$ words must be constant on each simultaneous permutation orbit, and the orbits correspond to counts of nine ordered pairs of letters. Split the identity into orthogonal nonzero projections in $`\mathcal A`$ until no further splitting within that algebra is possible. Their number cannot exceed its dimension. On the range of each such projection every member of $`\mathcal A`$ compresses to a scalar. Otherwise the compression of some Hermitian member would have a nontrivial spectral projection on that range, giving a further split by polynomial interpolation. Thus one such common code has dimension at least
```math
 3^n/\binom{n+8}{8}.
```

For two possibly different common instruments $K,H$, the cross products $`A_k(K)^\dagger A_k(H)`$ belong to $`\mathcal A`$ since they sum tensor products over all binary strings of weight $k$. For fixed $k$, choose a finite basis $`B_j`$ of the span of all these **branch maps** $`A_k(K)`$ as $K$ varies. On the code, every $`B_i^\dagger B_j`$ compresses to $`\gamma_{ij} I`$ for a positive semidefinite matrix $`\gamma`$. Hence there is a common decoder. Choose auxiliary vectors with inner products $`\gamma_{ij}`$ and map
```math
 B_j|\psi\rangle\longmapsto |\psi\rangle\otimes|\xi_j\rangle,\qquad
 \langle\xi_i|\xi_j\rangle=\gamma_{ij}.
```
The equality of inner products makes this a well-defined isometry on the indicated span, even if the vectors are dependent. Discard the auxiliary system and complete arbitrarily on the orthogonal complement. This restores the input for every possible branch, using only $k$ to select the decoder.

The construction requires the **same** instrument at every site of a block and enough coherent memory to retain all alternatives. It gives a counterexample to inferring the area rule from asymptotically lossless coded transmission alone. It gives no estimate of the physical cost of that memory.

Run **python3 -I -B metric/check_gaugechannel.py** for [finite checks](check_gaugechannel.py) and [results](gaugechannel_results.txt). The arbitrary-dimension and limiting statements follow from the proofs. No claim of priority or experimental verification is intended.
