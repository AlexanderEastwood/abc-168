# How much does a gravitational phase cost?

Can we take what a spinor detector remembers and use it to turn the hand of a quantum clock? A phase permits either sign, so it avoids the [positivity obstruction](complexloops.md#5-can-an-ordinary-loss-equal-this-action). **For one explicit family the sharp cost of turning that hand with local error $O(h^5)$ is $`\Theta(h^{-8}\log(1/h))`$ independent accepted pairing qubits per cell.** Two different gravitational actions have exactly this scaling. They even agree to second order at isotropy. They predict different stationary fields in Lorentzian signature. A [clock visibility test](#5-when-visibility-forces-stationarity) can distinguish the two.

Here the clock is an extra two-level system with a calibrated reference arm. The protocol programs a phase from many independent probes of a repeatable classical background. No mechanism for the background to vary itself, sum over histories or obey stationarity is assumed in the experiment.

## 1. Two candidate clocks

Use oriented coordinate volume $`\nu`$ and the complex curvature matrix $X$ defined by $`F_i\wedge F_j=X_{ij}\nu`$. Write

```math
 Y=X/(-2i),\quad T=\mathrm{tr}Y,\qquad
 R=(\mathrm{tr}\sqrt Y)^2,\qquad H=\frac{\mathrm{tr}(Y^2)}{T}.
```

Work near positive real spectra with the positive square-root branch continued analytically. Consider the real rates

```math
 L_R=\mathrm{Re}(3T-R),\qquad
 L_H=\frac94\,\mathrm{Re}(H-T/3).
```

The first uses [Krasnov's pure connection density](https://arxiv.org/pdf/1103.4498#page=1) up to a real factor, taking a real part and adding a trace term. The second continues the [reference purity comparison](recordaction.md#3-a-competing-information-measure). Both depend only on the current curvature, respect internal gauge changes and give volume-independent four-forms $`L\nu`$ by positive homogeneity. At $Y=aI+E$, $a>0$ and $`\mathrm{tr} E=0`$, expanding the square root gives

```math
 L_R=\frac{3}{4a}\mathrm{Re}\,\mathrm{tr}(E^2)+O(\|E\|^3),\qquad
 L_H=\frac{3}{4a}\mathrm{Re}\,\mathrm{tr}(E^2).
```

Taking $`a=\mathrm{tr}Y/3`$ handles the trace direction too, with the real part then taken **after** division by $a$. At a real positive scalar the two Hessians agree.

**What counts as implementing a phase?** For a cell of volume $h^4$ require the normalized clock coherence, twice its $10$ density entry after starting in the equal positive superposition, to be

```math
 C_h=\exp(i h^4 L)+O(h^5)
```

uniformly in the test family. Use the unconditional average over the apparatus outputs. Inputs are $N$ independent copies of the [accepted pairing qubit](complexloops.md#2-four-slots-and-a-phase-that-survives), possibly at different prescribed settings, for paths of length $O(h)$ within distance $O(h)$ of the cell center in the chart. Each pair shares its endpoints within the comparison. Settings, ancillary states and processing are independent of the unknown field. Allow arbitrary joint quantum processing, including classical feedforward after acquisition. Do not retain the failed trials, their number, path gain information or any other field oracle. The clock cannot be postselected. This resource count excludes coherent reuse of a transport, direct frame tomography and a clock coupled to the field by some other law.

The fifth-order accuracy is a chosen tolerance. It allows first-order global accuracy when composing over $O(h^{-4})$ cells by multiplying coherence factors, as for independent random diagonal clock rotations. The logarithmic lower bound below uses a power of accuracy beyond the signal itself.

## 2. A Lorentzian family and a lower bound

Use coordinates $(s,x^1,x^2,x^3)$ and unknown parameter $`-1\le t\le1`$. Set

```math
 S_t=\begin{pmatrix}1+t^2&t&0\\t&1&0\\0&0&4\end{pmatrix},
 \qquad M=\exp(s S_t),\qquad A_i=i\sum_a M_{ia}\,dx^a.
```

In the bivector order $(01,02,03,23,31,12)$ the rows of curvature are $`(i S_t M,-\mathrm{cof}\,M)`$, where $`\mathrm{cof}\,M=(\det M)M^{-T}`$. Thus $`Y=(\det M) S_t`$ and every $`F_i\wedge\bar F_j=0`$ because $`S_t`$ is symmetric. The trace of $X$ is purely imaginary. These are nondegenerate fields satisfying the [algebraic reality tests](https://arxiv.org/pdf/1103.4498#page=1) throughout the patch. A constant internal rotation together with the matching spatial rotation diagonalizes $`S_t`$ and gives the explicitly Lorentzian form of section 4 below, allowing a constant change of time coordinate.

At $s=0$, $`Y=S_t`$. The upper block has determinant one, so its square root has trace $`\sqrt{4+t^2}`$. Direct substitution gives

```math
 T=6+t^2,\qquad R=8+t^2+4\sqrt{4+t^2},\qquad
 H=t^2-2+\frac{30}{6+t^2}.
```

**Bound on any detector.** For either clock, uniform accuracy on this one family implies $`N\ge c h^{-8}\log(1/h)`$ for all sufficiently small $h$ with a constant $c>0$ depending on the uniform path bound. It suffices to demand the stated accuracy for the imaginary part of $`C_h`$.

To see this, continue $t$ to any fixed complex disk $`|t|\le D`$ with $D>1$. All boundedness constants below may depend on $D$. The transports are analytic there by their series of iterated integrals. The connection and its first derivatives on the shrinking path neighborhoods are uniformly bounded. The first-order constant-connection terms of two routes coincide by equal endpoints, so the relative transport $W$ satisfies $`W-I=O_D(h^2)`$. Its determinant is one. Consequently

```math
 2-\mathrm{tr}W=\det(W-I)=O_D(h^4).
```

By the pairing formula the accepted ket has homogeneous coordinates $`(1,(4z-1)/\sqrt3)`$ with $`z=(\mathrm{tr}W/2)^2`$. Rotate by a fixed real orthogonal matrix taking the reference ray at $z=1$ to the first coordinate. The new ratio $u(t)$ is analytic and $`O_D(h^4)`$. The real-parameter state extends as

```math
 B(t)=\frac{(1,u(t))^{\mathsf T}(1,\tilde u(t))}{1+u(t)\tilde u(t)},
 \qquad \tilde u(t)=\overline{u(\bar t)} .
```

Its trace norm is bounded by $`\exp(K_D h^8)`$, using the two Euclidean norms in the numerator and $`1-|u\tilde u|`$ below. This quadratic improvement comes from using **normalized** states. A final Pauli $Y$ reading, pulled back through any trace-preserving procedure, is an observable of norm at most one because its averages lie in $[-1,1]$ on every state. Trace norms multiply under tensor product. Thus its expectation $`B_h(t)=\mathrm{Im}\, C_h(t)`$ on the real interval has an analytic extension bounded on that disk by

```math
 |B_h(t)|\le\exp(K_D N h^8).
```

No holomorphic extension of the real part operation on arbitrary complex matrices is needed.

**Resolving a small harmonic.** For a scalar function $g$ let $`[g]_m`$ denote the coefficient of $w^{2m}$ after substituting $t=(w+w^{-1})/2$ on the unit circle, that is, the corresponding Fourier coefficient of $`g(\cos\theta)`$. Uniform errors bound every coefficient by the same amount. Integrating instead on $`|w|=D`$ gives

```math
 |[B_h]_m|\le\exp(K_D N h^8)\,D^{-2m}.
```

For each rate $L$ there are constants $`c_0>0`$ and $`0\lt q_*<1`$ such that $`|[L]_m|\ge c_0 q_*^m`$ for all $`m\ge2`$. Here is a direct proof. For $d=4,6$, choose $`q\in(0,1/10)`$ from $q+q^{-1}=4d+2$. Then

```math
 d+t^2=\frac{(1+qw^2)(1+qw^{-2})}{4q}.
```

For the reciprocal the coefficient is $4q(-q)^m/(1-q^2)$. For the square root it is

```math
 \frac{q^m}{2\sqrt q}
 \sum_{j\ge0} b_{m+j} b_j q^{2j},\qquad
 b_j=\binom{1/2}{j}.
```

The terms with $`j\ge1`$ have total magnitude at most $`|b_m|q^2/(1-q^2)`$ since $`|b_j|`$ decreases. Also $`|b_m|\ge4^{-m}`$ from the successive ratios. The polynomial terms disappear for $`m\ge2`$. This proves the claim.

Take $`m=\lfloor\log(1/h)/(2\log(1/q_*))\rfloor`$. The required mean $`B_h=h^4 L+O(h^5)`$ yields $`|[B_h]_m|\ge c_0 h^{9/2}/2`$ eventually. Fix $D$ large enough that $`\log D/\log(1/q_*)>9/2`$. The upper bound then forces $`K_DNh^8\ge c_1\log(1/h)`$ for some $`c_1>0`$. The proof gives an exponent and a logarithm, without claiming practical constants.

**A simpler obstruction for fixed apparatus size.** With a bounded number of the standard short comparisons, any limiting imaginary clock coefficient at order $h^4$ that depends only on curvature and is invariant under volume-preserving coordinate changes is a real linear combination of the real and imaginary parts of $`\mathrm{tr} X`$, apart from a field-independent offset. Thus it has zero first variation under compactly supported connection changes.

Indeed each normalized input is a fixed reference state plus $h^4$ times a real-linear function of $`G=f^{\mathsf T}f`$ plus $O(h^5)$. This follows by expanding the pairing formula. The product has the same property, since products of deviations start at $h^8$. Subtract the field-independent response on the reference inputs. Taking the trace against the bounded output observable stays real-linear at leading order, even with $h$-dependent processing by passing to a convergent subsequence of those observables. Here use fixed rescaled paths, or a finite menu of them. Require invariance of this coefficient on unrestricted pointwise complex curvatures. Their Gram matrices span the complex symmetric matrices over the reals, since single-row choices supply all complex multiples of rank-one symmetric matrices. A positive diagonal coordinate change of determinant one with arbitrary entries allows only pairings involving all four indices once. Even permutations cycle the three complementary pairings $01,23$ and $02,31$ and $03,12$. Thus only their sum survives, proportional to $`\mathrm{tr} X`$. The trace variation is a boundary term as in section 4. This argument concerns a fixed apparatus without field-dependent prior calibration.

## 3. Matching upper bound using fresh probes

The construction works on any compact set in a regular branch with uniform short-path expansions. For real parameter values of the physical probes, let $`G=f^{\mathsf T}f`$ as in the [bilinear readout](complexloops.md#3-from-one-number-to-a-bilinear-form). For a setting measuring the complex number $g=G(B,B)$, including a joint setting by taking a sum of bivectors, expand the Pauli means at $z=1-h^4g/4+O(h^5)$. This gives

```math
 m_X=\frac{\sqrt3}{2}+\frac{h^4}{4\sqrt3}\,\mathrm{Re}\,g+O(h^5),\qquad
 m_Y=-\frac{h^4}{2\sqrt3}\,\mathrm{Im}\,g+O(h^5).
```

Use the twenty-one fixed settings and a fixed linear inversion to obtain coordinates $x$ consisting of the real and imaginary parts of $G$. A batch of $O(h^{-8})$ accepted copies gives a real random vector $Z$ of mean $`\mu=x+O(h)`$ and arbitrarily small fixed variance per coordinate, by adjusting the constant in the batch size. This uses only bounded Pauli outcomes, subtraction of the known baseline and division by the displayed powers of $h$.

The two rates are real analytic functions of those coordinates locally, with extensions off the rank-three locus. Indeed put $`J=\left(\begin{smallmatrix}0&I\\I&0\end{smallmatrix}\right)`$ and $V=JG/(-2i)$. The characteristic polynomial of $V$ is that of $Y$ times three zero factors by the [block determinant identity](complexloops.md#4-exactly-when-reality-leaves-the-planar-ambiguity). The traces of $Y$ and $Y^2$ are therefore immediate. To compute $`\mathrm{tr}\sqrt Y`$ use

```math
 \frac1{2\pi i}\oint \sqrt{\zeta}\,\mathrm{tr}[(\zeta I-V)^{-1}]\,d\zeta
```

around the three nonzero eigenvalues, avoiding zero and the branch cut. Triangularizing $V$ and taking residues proves the expression, including repeated roots. A fixed contour works in a neighborhood, giving the required analytic extension by the convergent resolvent series.

**Why independent batches help.** In a small box about $a$, expand $`L(x)=\sum_\alpha c_\alpha (x-a)^\alpha`$ with $`\sum |c_\alpha|r^{|\alpha|}<\infty`$ for some $r>0$. Restrict to $`\|x-a\|_\infty\le r/2`$ and take the batch variance small enough that every $`Z_j-a_j`$ has root mean square at most $3r/4$ for small $h$. Draw $m$ independent batches. For each monomial of degree $`k\le m`$ multiply the appropriate $k$ coordinates of $Z-a$ using a different batch for every factor, even for a repeated coordinate. Call the resulting truncated sum $U$. The same batches may be reused across different monomials. Independence within each product and the triangle inequality in mean square give

```math
 \mathbb E U=L(\mu)+O((3/4)^m),\qquad
 \sqrt{\mathbb E U^2}\le\sum |c_\alpha|r^{|\alpha|}.
```

Choose $`m=O(\log(1/h))`$ making the tail at most $O(h)$. Rotate the second clock level by $h^4 U$. The inequality $`|e^{iv}-1-iv|\le v^2/2`$ for real $v$ shows that the mean coherence is $1+i h^4 L(x)+O(h^5)$, as required.

One can select boxes on a compact set without knowing the parameter. Cover it by finitely many open boxes with radii $r/4$. A coordinatewise median of $`O(\log(1/h))`$ fresh independent batches estimates $x$ to less than $`\min r/8`$ with failure probability $O(h^5)$. Indeed choose the batch size so the chance of any specified coordinate missing this tolerance is below $1/16$ by the variance bound. For $k$ batches a bad majority costs at most $2^k(1/16)^{k/2}$ per coordinate. Use a box whose center is within $3r/8$ of the estimate in maximum norm, or do nothing if there is none. On success the true point is within $r/2$ of the chosen center. Even on failure the clock coherence has modulus at most one. This proves the upper bound with a field-independent rule.

The construction is a statistical simulation of an **unconditional clock channel**. It allows large classical computations, including precomputed Taylor coefficients. It does not require estimating $L$ to order $h$ in each realization. The random phase fluctuations affect the mean coherence at order $h^8$ inside a correctly selected box. For a partition into cells of coordinate volume $h^4$, independent rotations give the continuum factor $`\exp(i\int L\,\nu)`$ by multiplication and Riemann sums for smooth fields. Both choices preserve visibility in this limit for a fixed field. The count proved sharp above is per local device with the stated accuracy. A global estimator sharing samples between cells could use other resources.

## 4. The two stationary laws actually disagree

The phase $`\exp(i\int L\,\nu)`$ has zero first variation exactly when the real integral does. This is an **additional stationarity postulate**. In this section allow arbitrary compactly supported complex connection variations in the open analytic branch, imposing reality tests on the resulting solutions. For the real part of a holomorphic functional, testing both $`\alpha`$ and $`i\alpha`$ makes its full complex derivative vanish. Restricting the variations to a reality constraint surface could give a different problem.

The trace term integrates to a boundary variation by Bianchi. Hence for $K=R$ or $H$ the field equation is $`d_A(K_Y F)=0`$, by differentiating the wedges and integrating by parts. Use the [Bianchi I ansatz of Krasnov and Shtanov](https://arxiv.org/pdf/1712.05579#page=6) in the following convention, with cyclic indices and positive coefficients,

```math
 A_i=i a_i(s)\,dx^i,\qquad F_i=i a_i'\,ds\wedge dx^i-a_j a_k\,dx^j\wedge dx^k,
 \qquad b_i=a_i'/a_i>0,\quad P=\prod_i a_i,\quad \sum_i b_i=1 .
```

Thus $P'=P$, the mixed wedges with conjugates vanish and $`Y=P\,\mathrm{diag}(b_i)`$. The matrix derivative is diagonal by sign changes, with entries $`K_i`$ evaluated at $b$ by homogeneity before enforcing the sum constraint. The coefficient of $`ds\wedge dx^j\wedge dx^k`$ in the field equation divided by $`-a_j a_k`$ is

```math
 K_i'+(b_j+b_k)K_i-b_jK_j-b_kK_k
 =K_i'+K_i-K(b).
```

All other components vanish. The same reduced system as in the [real connection calculation](recordaction.md#4-exact-stationary-fields-that-separate-the-two-rules) thus tests unrestricted stationarity here.

Take $`b_i=1/3+(b_i(0)-1/3)e^{-s}`$ near zero with $b(0)=(1,1,4)/6$. Integrate $`a_i'/a_i=b_i`$. Since $`H_i=2b_i-H`$ and $H'=2/3-2H$, all three $H$ residuals vanish. At zero $R=8/3$, $`(R_i)=(4,4,2)`$ and $`(R_i')=(-3/2,-3/2,3/4)`$. The $R$ residuals are $(-1/6,-1/6,1/12)$. No common adjustment by a trace term changes these tests.

**A real metric check.** For the volume proportional to $`R(Y)\nu`$, take

```math
 q=-N^2 ds^2+\sum_i l_i^2(dx^i)^2,\qquad
 l_i=\frac{N a_i}{\sqrt{b_j b_k}},\qquad N^4=R(b)b_1 b_2 b_3 .
```

In this orthonormal coframe each $`F_i`$ is proportional to $`i e^0\wedge e^i-e^j\wedge e^k`$ and $`N l_1 l_2 l_3=P R(b)`$. For $`y_i=l_i'/l_i`$ and $`D=y_1-y_3`$, direct substitution of $`\Gamma^s_{ss}=N'/N`$, $`\Gamma^s_{ii}=l_i^2 y_i/N^2`$ and $`\Gamma^i_{si}=y_i`$ gives

```math
 \mathrm{Ric}^1{}_1-\mathrm{Ric}^3{}_3
 =N^{-2}[D'+D(\sum_i y_i-N'/N)].
```

At zero $D=1/4$, $D'=-5/8$, $N'/N=7/16$ and $`\sum_i y_i-N'/N=3/8`$. The result is $-17/(32 N^2)$, nonzero. With $H$ instead of $R$ in the volume the difference is $-31/(48N^2)$. Thus even in this real Lorentzian family, locality, phase composition, visibility, the same local resource scaling and the same quadratic response leave inequivalent stationary laws. No conclusion about the existence of a quantum theory of gravity follows.

## 5. When visibility forces stationarity

There is a physical way to test the extra stationarity postulate. Keep the clock reference arm fixed. In each run the field is displaced by an unobserved random disturbance $`+\epsilon\alpha`$ or $`-\epsilon\alpha`$ with equal probabilities. The same sign persists throughout the region. The clock senses the phase integral $`S_L(A)=\int L\,\nu`$ of the displaced field. The **visibility** is the magnitude of the mean coherence. In the ideal continuum experiment it equals

```math
 \mathcal V_\alpha=
 \left|\cos\frac{S_L(A+\epsilon\alpha)-S_L(A-\epsilon\alpha)}2\right|,
 \qquad
 1-\mathcal V_\alpha=\tfrac12\epsilon^2(dS_L[\alpha])^2+O(\epsilon^4).
```

This follows from the average of the two unit phases and Taylor expansion. In a stationary direction the loss is actually $`O(\epsilon^6)`$. The same quadratic coefficient applies to the simulated clock by taking the continuum limit first, or $`h=o(\epsilon^2)`$ since the global simulation and quadrature error is $O(h)$ on smooth compact families with regular cells. Resolving a sixth-order loss would require a finer tolerance.

**Protection of the clock from second-order dephasing in every allowed direction is equivalent to stationarity in those directions.** The test can also use one fixed disturbance distribution. Take a countable collection of smooth compactly supported perturbations whose real span is dense in the test directions in the $C^1$ norm, rescaling each to have norm at most one. Such a collection exists on a bounded coordinate box by separability of continuous functions and their finite lists of first derivatives. Choose each index $j$ with strictly positive probability $`p_j`$ and an independent fair sign. Taking the ideal continuum limit first gives

```math
 \lim_{\epsilon\to0}\frac{1-\mathcal V}{\epsilon^2}
 =\frac12\sum_j p_j\, (dS_L[\alpha_j])^2 .
```

Indeed the sign kills the linear term, and the phase arising from the average second derivative is imaginary in the expansion of the mean coherence after removing the common baseline. It drops out of the modulus at this order. The $C^1$ bound gives uniform Taylor control since curvature uses only first derivatives and the base field remains in a compact subset of the regular branch. Positivity and continuity of the first variation give the equivalence. A distribution missing directions would only test its own span.

**The competing laws can be separated even with a reality-preserving disturbance.** In section 4 take a unit spatial three-torus and a small time interval about zero. Perturb $`a_1`$ by replacing it with $`a_1(1\pm\epsilon\phi(s))`$, where $`\phi`$ is a smooth nonnegative bump supported close to zero and not identically zero. This preserves positive $`a_i,b_i`$ and the reality tests. The perturbed sum of the $`b_i`$ need not be one. Keep the original time coordinate. From $`\delta P=P\phi`$, $`\delta b_1=\phi'`$ and homogeneity,

```math
 d\int K(Y)\,\nu=\int P(\phi K(b)+K_1\phi')\,ds
 =-\int P(K_1'+K_1-K(b))\phi\,ds.
```

The trace term drops out. The $`L_H`$ clock therefore loses at most order $`\epsilon^6`$ visibility under this disturbance. The $`L_R`$ clock loses a strictly positive multiple of $`\epsilon^2`$ to leading order because its residual has one sign near zero. Both clocks can be built by the same kind of local device. The choice of rate still matters even when the disturbance, clock and background are otherwise identical.

This test supplies a conditional route from protecting a physical interference signal to a variational equation. It assumes the phase coupling, an unaffected reference, the class of disturbances and a demand for exceptional resistance to dephasing. Unitary evolution of a larger system is compatible with loss of clock visibility. It does not force these assumptions or privilege either coupling.

Run [the finite checks](check_phaseaction.py) for the [output](phaseaction_results.txt). The analytic bounds and continuum limits rest on the arguments above.
