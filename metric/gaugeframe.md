# What is lost when a detector forgets a sign?

A measurement can preserve every quantum superposition while retaining an extra two-valued register. What happens when the register is discarded?

For the calibrated six-mode experiment below there is a sharp answer. **Exact recovery without the register forces the squared-area law, unless the two signs have identical probabilities for every input.** We never require the curvature to be definite in advance. On a region with nonzero bias, the [gauge interference theorem](gaugesky.md) then supplies a Riemannian Einstein metric. The experiment also shows why preservation by a larger closed system cannot give this conclusion.

The apparatus is an extra hypothesis. In particular, it is the positive and negative parts of the **wedge pairing** that the register distinguishes. Other ways to organize path data need not obey this result.

## 1. Which response maps can an adjustable detector have?

At a labelled event fix an oriented volume unit and the [curvature convention](gaugesky.md#2-twenty-planar-readings-and-one-missing-entry). The internal curvature components of an $SU(2)$ connection define a real $`3\times6`$ matrix $f$ of full row rank. Put
```math
 J=\begin{pmatrix}0&I\\I&0\end{pmatrix},\qquad X=fJf^T .
```
Choose two triples of probe bivectors, columns of $P,N$, satisfying
```math
 P^TJP=I,\qquad N^TJN=-I,\qquad P^TJN=0 .
```
These are linear combinations of elementary loops, since single-plane bivectors are wedge-null. Indeed the timelike pairs in the [finite construction](check_gaugesky.py) span bivector space, so signed combinations suffice for the **linear** curvature amplitudes. We allow all such frames and separate orthogonal changes of axes in the two triples. There is no claim that all frames have the same laboratory cost.

The response to a complex internal polarization $u$ has components $`f(P_i)\cdot u`$ and $`f(N_i)\cdot u`$, with the real coefficient vectors extended complex linearly. In matrix form put
```math
 A=P^Tf^T,\qquad B=N^Tf^T,\qquad
 A^TA-B^TB=X.
```
The identity follows from $PP^T-NN^T=J$. The input axes and the output axes must be calibrated. A gauge change rotates the input, leaving the eigenvalues of $X$ invariant.

Call a frame balanced at response level $s>0$ if
```math
 A^TA+B^TB=s I .
```
This gives an isometry on a three-level quantum input, including inputs entangled with a reference,
```math
 V u=\frac{|+\rangle\otimes Au+|-\rangle\otimes Bu}{\sqrt{s}}.
```
One may implement this as a linear quantum circuit once the matrices are known, by completing orthonormal columns to a unitary. Here $s$ is a sum of squared responses per unit input before normalization. It is not a dimensionless success probability. The circuit is an operational test of the calibrated coefficients. Using an unknown field itself as this circuit would require additional physics.

### All possible balancing levels

Write $m,M$ for the least and greatest eigenvalues of $X$ and $`r=\max(|m|,|M|)`$. **A balanced frame exists exactly when $`s\ge r`$, with $s>0$.** Necessity follows from
```math
 A^TA=(sI+X)/2,\qquad B^TB=(sI-X)/2 .
```
For sufficiency choose $A,B$ to be the positive square roots on the right. We justify that these simultaneous choices are attainable even when $X$ is singular.

Put $`D=\mathrm{diag}(I,-I)`$. The columns of $Jf^T$ in the space with pairing $J$, and the columns of $`\binom{A}{-B}`$ in the space with pairing $D$, are independent triples with identical Gram matrix $X$. An isometry carrying the latter to the former gives a frame $`[P\ N]`$ with the required responses, by multiplying the column identity by $`[P\ N]^T J`$ on the left.

Here is the extension argument. Simultaneously change the triple bases to diagonalize the Gram matrix. Set aside the nonzero diagonal vectors and work in their nondegenerate orthogonal complements. The remaining vectors $`w_i`$ are independent and pair to zero with each other. Choose partners $`v_j`$ pairing to $`\delta_{ij}`$ with them, possible by nondegeneracy. Subtract from each $`v_j`$ the vector $`\tfrac12\sum_i\langle v_i,v_j\rangle w_i`$ using the original partners. This makes the partner Gram zero, giving identical nondegenerate blocks on both sides. The leftover orthogonal complements have the same signature and can be matched by signed orthonormal bases. This proves the extension.

In particular preservation **with** the register is possible for every full-rank field. It says nothing about an Einstein metric.

## 2. Optimizing recovery after discarding the register

Fix an allowed $s$. For a frame and a quantum recovery on the remaining three-level output, compare the recovered state to the input with any reference attached. Use half the trace norm of the difference, maximized over input states. The minimum over frames and recoveries is
```math
 \boxed{
 \delta_s=\frac{1-\sqrt{ab}-\sqrt{(1-a)(1-b)}}{2},
 \qquad a=\tfrac12(1+m/s),\quad b=\tfrac12(1+M/s).
 }
```

For the lower bound give the receiver even the classical register. Its positive-sign effect is $(I+X/s)/2$. Apply the [binary instrument lemma](gaugechannel.md#2-binary-instrument-lemma). For clarity, take equal Schmidt weights on extreme eigenvectors with two distinct reference labels. The two reference components in the positive branch have norms $`\sqrt{a/2},\sqrt{b/2}`$. After an isometric dilation of any recovery they retain these norms. Their squared projection onto the desired entangled state, summed over the environment, is at most $`(\sqrt a+\sqrt b)^2/4`$ by the triangle inequality. The other branch gives the complementary expression. The test projecting onto the input therefore witnesses at least $`\delta_s`$ trace distance.

For equality use the two positive square roots in section 1. Even without a register the identity recovery works. For a pure input with reference, choose the joint vectors consisting of each internal eigenvector times its normalized reference component. They are orthogonal. In this basis the input minus the output has entries
```math
 \sqrt{p_i p_j}\big(1-h_i\cdot h_j\big),\qquad
 h_i=(\sqrt{a_i},\sqrt{1-a_i}),\qquad
 a_i=(1+\lambda_i(X)/s)/2
```
where $`p_i`$ are the input weights. This traceless difference has at most one positive eigenvalue because the input is pure. Its largest eigenvalue is attained by a nonnegative unit vector $v$ since its entries are nonnegative. With $`w_i=v_i\sqrt{p_i}`$ the quadratic form is
```math
 \left(\sum_i w_i\right)^2-\left\|\sum_i w_i h_i\right\|^2 .
```
The vectors $`h_i`$ lie on the unit arc between the extreme vectors. Projecting onto the arc bisector shows that the expression is at most $`\delta_s(\sum_i w_i)^2\le\delta_s`$. Purification and contraction under partial trace give the bound on mixed inputs.

### What the formula does and does not force

* Zero **optimized** loss at finite $s$ is equivalent to $`X=\tau I`$. Even one state with unequal sign probabilities then guarantees $`\tau\ne0`$. The probabilities are the same for every state, so the register carries no information about the input. This is exactly the nondegenerate [area criterion](gaugesky.md#the-test-uses-only-the-planar-data) with a measured nonzero bias.
* The exceptional case $X=0$ is real. For $f=(I,0)$ the two square roots coincide. The record is a fair coin and recovery is perfect, but every spatial plane has zero leading intensity. A smooth example is the potential $`A_i=tT_i`$, $`A_0=0`$, at $t=0$. One can even realize the exception throughout a region using the time-independent potential $`A_i=T_i`$, $`A_0=0`$, with curvature matrix $(0,I)$.
* At the smallest balanced level $s=r>0$ one extreme probability is zero or one. Thus
```math
 \delta_r=\tfrac12\left(1-\sqrt{1-(M-m)/(2r)}\right),\qquad
 \frac{M-m}{r}=8\delta_r(1-\delta_r).
```
If $`\delta_r<(1-1/\sqrt2)/2`$, the spectrum has one strict sign. This threshold is sharp by taking eigenvalues $0,r,r$. All symmetric spectra occur by the square-root construction in a fixed signed basis, then the [local potential](gaugesky.md#2-twenty-planar-readings-and-one-missing-entry) realizes the desired curvature at an event.
* Without a limit on the response level, $`\delta_s`$ tends to zero as $`s\to\infty`$ for **every** full-rank field. The required frame coefficients can grow without bound. Even at controlled level, a pointwise estimate on $X$ alone gives no control of spacetime derivatives.

For a fixed frame the two branches need not be aligned. For instance, when $`0<\tau\lt s`$ and $`X=\tau I`$, rotate only the negative output by $`\mathrm{diag}(1,-1,-1)`$. Discarding the sign now mixes two unitaries with a relative sign on some components. The test uses the **best** frame.

For a quantitative link to [curvature stability](gaugestability.md), put $d=(M-m)/r$ at minimal response. When $`d<1`$, orient $X$ positively. Its mean eigenvalue is at least $r(1-2d/3)$, and each eigenvalue differs from that mean by at most $2rd/3$. Dividing by the mean gives the normalized matrix of that note. Its discrepancy satisfies $`r_0\le 2d/(3-2d)`$. Thus $`d\le1/2`$ suffices for the small-discrepancy hypothesis there. The high-frequency example there still has $`\delta_r\to0`$ uniformly, even allowing arbitrary trace-free Ricci curvature at an event with $`\delta_r=0`$.

## 3. An exact sharing test

Suppose only the **classical sign statistics** for all input preparations must remain available at three stations. For the purpose of inference a fair or biased coin with known, input-independent probability can be regenerated. If $X$ is scalar, one summary label suffices. If it is nonscalar, the two extreme inputs give different probabilities at any finite $s$, so two labels are necessary and sufficient.

The [general record calculation](flagcost.md) proves this also with randomized encoding, and for repeated or overlapping settings. Under the stated shared-index tensor rule, the cost at a triangle of perimeter $L$ jumps from zero to $L/2$ as soon as the eigenvalues split. This **exact statistical cost** is discontinuous even where the optimal quantum disturbance is arbitrarily small. If the task is to keep the actual coin realization for later comparison, both labels may be necessary even for a perfectly recoverable input. These are different experiments.

No principle here requires nature to discard a sign register, insist on exact recovery for the full three-level alphabet or limit the response level. The experiment supplies those choices and the group. The implication for geometry is conditional on them.

Run **python3 -I -B metric/check_gaugeframe.py** for [checks](check_gaugeframe.py) and [results](gaugeframe_results.txt).
