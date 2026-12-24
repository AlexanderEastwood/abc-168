# A quantum recovery cost gives the pure connection action for gravity

**A conditional route to an Einstein metric.** Measure one classical bit in the [three-mode path experiment](gaugechannel.md). After the best correction, score the probability of failing a test for the original pure quantum state, including any untouched reference. Use a fixed ensemble with no preferred real rotation of the three modes. For *every* such ensemble the leading loss, up to a positive constant, is
```math
 \mathcal D(X)=3\,\mathrm{tr}\,X-(\mathrm{tr}\sqrt X)^2 .
```
If we postulate stationarity of its integral under connection variations, **the resulting equation is the pure connection equation of Riemannian Einstein gravity** in the definite sector. There is no Einstein equation in the test. Even fields with nonzero recovery loss can be stationary.

The gravitational action is known. The question here is which measurement objective produces it. We assume a definite connection, the calibrated apparatus, the scoring rule and a local variational principle. A second information measure with the same symmetries and the same zero-loss condition has different stationary fields. The Lorentzian case presents a separate obstruction in section 5.

## 1. Rotation symmetry and the best decoder

Use a smooth $SU(2)$ connection in four dimensions and an arbitrary positive volume form $`\nu`$ for calibration. For its three real curvature components define
```math
 F_i\wedge F_j=X_{ij}\nu,\qquad X>0 .
```
Equivalently $`X=fJf^{\mathsf T}`$ in the [unit-volume basis](gaugesky.md#2-twenty-planar-readings-and-one-missing-entry). The [path construction](gaugechannel.md#1-a-coherent-probe-of-three-curvature-modes) produces two effects $`E_h,I-E_h`$ on a three-level input with
```math
 E_h=\frac{h^4}{48}X+O(h^5)
```
up to real orthogonal conjugation. Each branch has one coherent output map and the decoder can use the recorded bit. The effects are real symmetric even at finite $h$ for this construction. The click Gram entries are proportional to traces of $`(U_i-U_0)^\dagger(U_j-U_0)`$, which are real since every product $`U_i^\dagger U_j`$ belongs to $SU(2)$. The stipulated matching of the other path phases matters.

On each trial prepare a pure state of the input and a reference, with reduced input density matrix $`\rho`$. The decoder knows the ensemble but has no preparation label and cannot act on the reference. The verifier projects the joint output onto the prepared state. Assume the distribution of $`\rho`$ is invariant under $`\rho\mapsto O\rho O^T`$ for all real rotations. This is also invariance under reflections since $O$ and $-O$ give the same conjugation. Examples include a fixed maximally entangled state and a uniformly rotated real unit vector. The ensemble is independent of field and location in the calibrated axes.

Write $`L_j`$ for the effective operators on the input after correction within one branch of effect $E$, so $`\sum_j L_j^\dagger L_j=E`$. Its contribution to success is
```math
 \mathbb E\sum_j|\mathrm{tr}(\rho L_j)|^2 .
```
This follows by taking the overlap with the prepared joint vector in each term. For $`\rho=I/3`$ optimal recovery by undoing the isometric factors is the [channel fidelity result of Gregoratti and Werner, Proposition 4](https://arxiv.org/pdf/quant-ph/0403092#page=8). We give the rotation-invariant calculation, allowing complex inputs and arbitrary reference entanglement.

For distinct $i,k$ put
```math
 a=\mathbb E\rho_{ii}\rho_{kk},\qquad
 b=\mathbb E|\rho_{ik}|^2,\qquad
 c=\mathbb E\rho_{ik}^2 .
```
Permuting the axes makes these independent of the pair and $c$ real. Positivity gives $`a\ge b\ge |c|`$. Sign flips kill all second moments in which any axis occurs an odd number of times. Evaluating the second moment of a diagonal entry in the direction $`(e_i+e_k)/\sqrt2`$ gives $`\mathbb E\rho_{ii}^2=a+b+c`$. Thus $9a+3(b+c)=1$ by squaring the trace, so $a>0$. Expanding the success contribution gives
```math
 a\sum_j|\mathrm{tr}L_j|^2
 +(b+c)\,\mathrm{tr}E
 -c\sum_{i\lt k,j}|(L_j)_{ik}-(L_j)_{ki}|^2 .
```

**The optimum is attained by the single map $`\sqrt E`$.** Undo the isometric factor of the branch on its range and complete the decoder arbitrarily on the orthogonal complement. To prove optimality including the case $`c<0`$, diagonalize $E$ by a real orthogonal change of axes. Let $`d_i`$ be the norm of the list of diagonal entries $`(L_j)_{ii}`$ over $j$ and $`r_i`$ the norm of the remaining entries in column $i$ over all $j$. Then
```math
 \begin{aligned}
 (\mathrm{tr}\sqrt E)^2-\sum_j|\mathrm{tr}L_j|^2
 &\ge \left(\sum_i\sqrt{d_i^2+r_i^2}\right)^2-\left(\sum_i d_i\right)^2\\
 &\ge\left(\sum_i r_i\right)^2\\
 &\ge\sum_{i\lt k,j}|(L_j)_{ik}-(L_j)_{ki}|^2 .
 \end{aligned}
```
The first two steps use triangle inequalities. In the last expansion the sum of squares contributes $`\sum_i r_i^2`$ and the cross terms for each pair are bounded by $`2r_i r_k`$. Since $`a\ge |c|`$, no advantage from antisymmetric entries can exceed the loss in the first term.

Summing the two optima, the minimum probability of failing the test is exactly
```math
 \mathcal L_h=a\left[9-(\mathrm{tr}\sqrt{E_h})^2-
                 (\mathrm{tr}\sqrt{I-E_h})^2\right].
```
The two examples above have $a=1/9$ and $a=1/15$ respectively, the latter from $b=c=a$. Expanding the roots at $X/48$ after factoring out $h^4$ for the first, and at identity for the second, gives
```math
 \boxed{\lim_{h\to0}\frac{48}{a h^4}\mathcal L_h
   =\mathcal D(X)
   =\sum_{i\lt j}(\sqrt{x_i}-\sqrt{x_j})^2,}
```
where $`x_i`$ are the eigenvalues of $X$. For the maximally entangled example, the joint probability of a click and passing the test is $`h^4(\mathrm{tr}\sqrt X)^2/432+O(h^5)`$, directly exhibiting the square-root expression. Both outcomes have been counted. There is no division by a small click probability.

## 2. What stationarity would imply

Define $`R(X)=(\mathrm{tr}\sqrt X)^2`$. Both $R$ and $`\mathcal D`$ are homogeneous of degree one. Thus $`\mathcal D(X)\nu`$ is independent of $`\nu`$, since changing the calibrating volume at fixed curvature rescales $X$ inversely. Consider the physical **postulate**
```math
 \delta_A\int\mathcal D(X)\,\nu=0
```
for every compactly supported connection variation, with apparatus calibration and optimal recovery recomputed for each candidate field. Use a relatively compact region of definiteness. This varies the limiting density itself. Keeping the actual probe paths fixed through the variation would define a different experiment.

**One operational meaning of the integral.** On a compact test region with smooth field and calibration, take a Poisson number of independent tests of mean $`\lambda h^{-4}\int\nu`$, with independent sites distributed according to normalized $`\nu`$. Repeat on identical preparations of the background, with no disturbance carried between tests. For a given number $n$, the probability of passing all tests is the $n$-th power of $`1-\int\mathcal L_h\nu/\int\nu`$. Summing the Poisson series gives
```math
 \Pr(\text{all pass})
 =\exp\left[-\lambda h^{-4}\int\mathcal L_h\nu\right]
 \ \longrightarrow\
 \exp\left[-\frac{\lambda a}{48}\int\mathcal D(X)\nu\right].
```
The small-path expansion is uniform on compact subsets of the definite sector using bounded smooth local frames and a finite cover. Other density exponents give a trivial limit of one for slower sampling or zero for faster sampling when the integrated leading loss is positive. Thus the proposed action could be measured as a limiting log probability. Stationarity of this probability over *fields* is still an additional postulate. The argument does not use a physical packing bound for probes.

The integral of $`\mathrm{tr}\,X`$ against $`\nu`$ has zero first variation by Bianchi. Indeed its variation along $`\alpha=\delta A`$ is the integral of $`2\,d\sum_i\alpha_i\wedge F_i`$. The remaining term is precisely [Krasnov's pure connection action, equations (1)–(3)](https://arxiv.org/pdf/1103.4498#page=1), up to sign and overall scale, with the real positive square root. Differentiating $R$ gives
```math
 dR_X(H)=(\mathrm{tr}\sqrt X)\,\mathrm{tr}(X^{-1/2}H).
```
For instance differentiate the square of the positive root and take the trace after multiplication by its inverse. Since $`\delta F=d_A\alpha`$, integration by parts gives
```math
 \boxed{d_A\big[(\mathrm{tr}\sqrt X)X^{-1/2} F\big]=0.}
```

The triple in brackets has wedge products $`R(X)\nu\,\delta_{ij}`$. It is an orthonormal frame of self-dual forms for the appropriate volume normalization. Covariant exterior closure identifies the connection locally with the induced Levi-Civita connection. Its curvature is already self-dual, so the off-diagonal curvature block, equivalently trace-free Ricci, vanishes. For the full theorem see [Fine, Krasnov and Panov, Theorems 2.6 and 2.9](https://arxiv.org/pdf/1312.2831#page=5). The resulting positive metric is Einstein with nonzero scalar curvature. The sign of the Einstein constant is tied to the orientation of the curvature frame relative to the self-dual frame, as specified in that theorem. Its volume is proportional to $`R(X)\nu`$, differing in general from the [trace normalization](gaugestability.md#1-which-metric-to-infer-from-imperfect-data) used for the pointwise area test. No absolute gravitational scale is fixed.

Pointwise zero loss is stronger than stationarity. It forces $X$ scalar, thus also vanishing of one Weyl half. Stationarity allows nonscalar $X$ as illustrated below. No minimum or stability assertion for the stationary fields is required.

### Does the answer depend on where the apparatus samples?

**One additional independence postulate forces perfect recovery at leading order.** Sample with positive smooth weight $w$ relative to the previous intensity, without changing the probe normalization. Vary the resulting integral of $`w\mathcal D`$ with $w$ fixed. The trace term can no longer be discarded. The field equation is $`B_w=0`$ where
```math
 M=3I-(\mathrm{tr}\sqrt X)X^{-1/2},\qquad
 B_w=w^{-1}d_A(w M F).
```
For two profiles there is an exact identity. Take the positive metric in the connection's conformal class with volume $`\nu`$, use its norms and sum over internal indices. Then
```math
 \boxed{\|B_{w_1}-B_{w_2}\|^2
   =\tfrac32 \mathcal D(X)\,\|d\log(w_1/w_2)\|^2.}
```
Indeed the difference is $`d\log(w_1/w_2)\wedge M F`$. Each component of $MF$ is self-dual. Wedging any self-dual two-form with a unit covector halves its squared norm, as one sees by taking that covector first in an orthonormal basis. The sum of squared norms of the three forms is $`\mathrm{tr}(MXM^T)=3\mathcal D(X)`$.

Hence if the **same field** must be stationary for two sampling patterns whose ratio has nonzero gradient on a dense set, continuity forces $X$ scalar throughout. Conversely a scalar $X$ gives $M=0$ and works for every weight. Even two profiles that differ arbitrarily little suffice, though a small gradient makes the inference poorly conditioned.

**In fact a single spatially or temporally varying profile suffices.** Set $`\mu_A=\mathcal D(X)\nu`$. Homogeneity makes this a natural four-form independent of the calibrating volume. Let $`\varphi_s`$ be the local flow of a compactly supported vector field $V$ in a trivializing chart. Vary the connection by pulling it back, holding $w$ fixed. Gauge invariance makes the calculation independent of this chart's internal frame. Stationarity requires
```math
 0=\left.\frac{d}{ds}\right|_0\int w\,\varphi_s^*\mu_A
  =\int w\,d(\iota_V\mu_A)
  =-\int\mathcal D(X)\,dw(V)\,\nu.
```
Thus $`\mathcal D(X)\,dw=0`$ pointwise. If $dw$ is nonzero on a dense set the leading loss vanishes throughout. Conversely $X$ scalar gives $M=0$ and stationarity for any $w$. The same pullback argument applies to the competing purity loss below. The two-profile identity additionally quantifies the effect of imperfect stationarity.

The distinction is physical. Here the field varies relative to an externally fixed sampling pattern. If the apparatus and field transform together the integral is invariant under that simultaneous pullback for every field. Such symmetry by itself imposes no zero-loss condition.

This is an alternative condition on a variational model. Leaving a field unchanged by passive observation does **not** imply it extremizes any apparatus score. Requiring such stationarity regardless of sampling density is a strong extra principle, and it excludes the nonscalar stationary solutions below. A constant change of density gives no such restriction.

## 3. A competing information measure

Use a maximally entangled input and look at the untouched reference conditional on a click. Its state is $`E_h^T/\mathrm{tr}E_h`$ and the probability of the click is $`\mathrm{tr}E_h/3`$. Instead of testing restored overlap, charge the excess purity of this reference above $1/3$, weighted by click probability. The resulting leading density after division by $h^4/144$ is
```math
 H(X)-\tfrac13\mathrm{tr}\,X,\qquad
 H(X)=\frac{\mathrm{tr}(X^2)}{\mathrm{tr}\,X}.
```
The no-click term with the same rule is $O(h^8)$ because the deviation from the maximally mixed state has trace zero. Purity can be measured by a swap test on two copies of a conditional state, using $`\mathrm{tr}[\mathrm{Swap}(\rho\otimes\rho)]=\mathrm{tr}(\rho^2)`$. This is a different scoring rule requiring repeated preparations.

This cost also has no preferred axes, gives a volume-independent density and vanishes precisely at scalar $X$. Up to scale and the term of zero variation, its integral is [Fine's energy, Definition 1.10 and Remark 1.11](https://arxiv.org/pdf/1111.5005#page=9). Even locally near equality it resembles the first cost. At $`X=I+\epsilon Z`$ with $`\mathrm{tr}Z=0`$, the two losses are respectively $`\tfrac34\epsilon^2\mathrm{tr}(Z^2)+O(\epsilon^3)`$ and $`\tfrac13\epsilon^2\mathrm{tr}(Z^2)`$. Yet they give inequivalent equations.

## 4. Exact stationary fields that separate the two rules

Use a real diagonal homogeneous connection, with $t$ simply a coordinate. This is the real analogue of [Krasnov and Shtanov's Bianchi I calculation, equations (24)–(29)](https://arxiv.org/pdf/1712.05579#page=6). For cyclic $i,j,k$ take
```math
 A_i=a_i(t)\,dx^i,\qquad
 F_i=a_i'\,dt\wedge dx^i+a_j a_k\,dx^j\wedge dx^k,
 \qquad b_i=a_i'/a_i,\quad P=a_1a_2a_3 .
```
Here $`A_i`$ denotes the coefficient one-form on the internal axis $i$. Use $`a_i,b_i>0`$, $`\sum b_i=1`$ and coordinate volume, so $`X=2P\,\mathrm{diag}(b_i)`$. Any given positive $`b_i`$ with this sum is realized by integrating $`a_i'/a_i=b_i`$.

For either homogeneous spectral function $L=R,H$, denote by $`L_i`$ its partial derivative with respect to the $i$-th diagonal argument, taken **before** imposing the sum constraint and evaluated at $b$. Its matrix derivative at $X$ is diagonal with these entries by homogeneity and sign-flip symmetry. The full field equation $`d_A(L_X F)=0`$, with $`L_X`$ the matrix derivative, reduces to
```math
 L_i'+L_i=L(b).
```
Indeed the coefficient of $`dt\wedge dx^j\wedge dx^k`$ on axis $i$ after division by $`a_j a_k`$ is $`L_i'+(b_j+b_k)L_i-b_j L_j-b_k L_k`$. Euler homogeneity gives the equation. All other components vanish, so stationarity holds against arbitrary compact variations whenever the displayed equations hold.

**Recovery overlap.** Fix constants $`c_i`$ not all equal. Choose $`g_i=u(t)+c_i e^{-t}>0`$ with $`\sum 1/g_i=1`$. There is a unique smooth $u$ since that sum decreases from infinity to zero on its positive domain. Put $`b_i=g_i^{-2}/\sum_j g_j^{-2}`$. Then $`R_i=g_i`$ and $`R=1/\sum_j g_j^{-2}`$. Since $`g_i'+g_i`$ is common to all three axes, differentiating the reciprocal sum gives $`g_i'+g_i=R`$. These stationary solutions have nonzero loss.

**Reference purity.** Instead set
```math
 b_i(t)=\tfrac13+(b_i(0)-\tfrac13)e^{-t},\qquad
 b(0)=(1,1,4)/6
```
on a short interval about zero. Now $`H=\sum b_i^2`$, $`H_i=2b_i-H`$ and $H'=2/3-2H$, giving $`H_i'+H_i=H`$. At the origin $R=8/3$, $`(R_i)=(4,4,2)`$ and $`(R_i')=(-3/2,-3/2,3/4)`$. Thus
```math
 (R_i'+R_i-R)_{i=1}^3=(-1/6,-1/6,1/12).
```
This purity-stationary solution fails the recovery equation.

**Its inferred metric actually fails the Einstein test.** For the volume proportional to $`R(X)\nu`$ write
```math
 q=N^2dt^2+\sum_i s_i^2(dx^i)^2,\qquad
 s_i=\frac{N a_i}{\sqrt{b_j b_k}},\qquad
 N^4\propto R(b)b_1 b_2 b_3 .
```
The two coefficients of each $`F_i`$ in the corresponding orthonormal coframe are equal, and $`Ns_1s_2s_3=N^4P/(b_1b_2b_3)`$, proving both defining properties. Put $`y_i=s_i'/s_i`$, $`D=y_1-y_3`$. Then
```math
 \mathrm{Ric}^1{}_1-\mathrm{Ric}^3{}_3
 =-N^{-2}\big[D'+D(\sum_i y_i-N'/N)\big].
```
Indeed the only nonzero Christoffel symbols up to symmetry are $`\Gamma^t_{tt}=N'/N`$, $`\Gamma^t_{ii}=-s_i^2 y_i/N^2`$ and $`\Gamma^i_{ti}=y_i`$, giving this difference directly. At zero the logarithmic derivatives $`b_i'/b_i`$ are $1,1,-1/2$ with derivatives $-2,-2,1/4$. Thus $D=1/4$, $D'=-5/8$, $N'/N=7/16$ and $`\sum_i y_i-N'/N=3/8`$. The Ricci difference is $17/(32N^2)$, nonzero. Even replacing $R(b)$ by $H(b)$ in the volume rule gives a nonzero difference, $31/(48N^2)$, using $N'/N=5/24$.

For a classification of single-use tests including ones with a quantum reference, see [the two calibration gates](scorechoice.md). The [arithmetic orbit construction](arithscore.md) realizes the real and complex pure-state tests using finitely many preparations.

## 5. The signature obstacle is visible in the data

A positive real wedge triple gives Riemannian signature. On Lorentzian four-space the Hodge star on two-forms squares to $-1$. The [Lorentzian action and reality conditions of Krasnov, equations (3)–(4)](https://arxiv.org/pdf/1103.4498#page=1) use complex curvature and the **bilinear** matrix of wedge products. A quantum effect uses a **Hermitian** square. Simply replacing real amplitudes by complex ones loses relevant data.

Here is a pointwise example even imposing the displayed algebraic reality conditions. In real coordinates put
```math
 F_i=z_i(dt\wedge dx^i+\mathrm{i}\,dx^j\wedge dx^k),\qquad
 (z_1,z_2,z_3)=(e^{i\theta},e^{-i\theta},1),\quad
 0\le\theta<\pi/4
```
with cyclic spatial indices and the imaginary unit in the coefficients. These are possible complex curvature values at a point by prescribing the first derivatives of a local potential. Every $`F_i\wedge\overline{F_j}`$ vanishes, $`X=2i\,\mathrm{diag}(z_i^2)`$ is invertible and $`\mathrm{Re}\,\mathrm{tr}X=0`$. The Hermitian Gram matrix of the curvature map is constant in $`\theta`$, since the rows differ only by phases. Every fixed probe matrix applied on the input side gives the same Hermitian response Gram throughout this family. Yet on the square-root branch continuous from a common root at $`\theta=0`$,
```math
 \frac{R(X)}{2i}=(1+2\cos\theta)^2,\qquad
 \frac{\mathrm{tr}X}{2i}=4\cos^2\theta-1.
```
No constant multiple of the trace term removes the dependence on $`\cos\theta`$. Even apart from the problem of implementing noncompact gauge transport unitarily, a score depending only on this Hermitian Gram cannot reproduce this Lorentzian density modulo the trace term. This tests an algebraic continuation of the protocol. Extra phase-sensitive measurements or additional fields would be different models.

**Bottom line.** The real action follows from a whole class of single-trial state tests. Stationarity over the calibrated field, the binary record and the gauge group are physical inputs. Neither conservation of information in a closed quantum system nor the price of sharing a classical label has been shown to impose them. In particular this calculation does not derive Lorentzian gravity, matter coupling or the observed cosmological constant.

Run **python3 -I -B metric/check_recordaction.py** for [finite checks](check_recordaction.py) and [results](recordaction_results.txt). The differential and variational results use the proofs above. No claim of priority or experimental validation is made.

[Four spinors on two paths](complexloops.md) can recover the missing complex products under additional laboratory assumptions. The resulting expression can take either sign even at a fixed trace.
