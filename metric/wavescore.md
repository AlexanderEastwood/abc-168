# What weak waves can tell us about a detector

**A conditional converse.** If the optimized loss of a fixed three-level verifier supplies the same gravitational density in every complex basis, the [weak-wave result](waverigidity.md) fixes the verifier's score on **every** channel up to one number. Equality through cubic order in the individual settings already suffices. The verifier need not treat a filter and its adjoint alike.

Averaging over settings is different. For a strict reciprocal verifier, even after averaging, one extra phase setting supplied by the word **ACAAAC** is enough to recover the same conclusion. For arbitrary verifiers we give a separate calibration using a finite set of arithmetic frames and **CCAC**. The real rotations in the averaged test still range continuously.

These are implications of linking a score to an action. No wave experiment in the proof measures a detector probability. The link and the permitted changes of basis are additional assumptions.

## 1. What is being inferred?

Use the [one-use test](contrasttest.md#1-branch-costs-for-general-verifiers) accepting the identity with certainty, with no separate access to the branch bit. For a single Kraus matrix $L$ let $q(L)$ be the joint probability of this branch and failure, extended by homogeneity. In the notation of [process measurements](https://arxiv.org/pdf/0802.3862#page=2),

```math
 q(L)=\langle L,R(L)\rangle,\quad
 \langle A,B\rangle=\mathrm{tr}(A^\dagger B),\quad R=R^*\ge0,\quad R(I)=0 .
```

Here $`R^*`$ is the adjoint as an operator on matrix space. For a known positive effect $E$ with a single coherent output before decoding, the [optimized coefficient of rare-branch loss](contrasttest.md) is

```math
 J(E)=\min_{\sum L_j^\dagger L_j=E}\sum_j q(L_j).
```

The decoder knows the setting. The verifier is fixed across settings. Homogeneity lets us test $E$ near $I$ by taking the physical rare effect to be $`\epsilon E`$ for small positive $`\epsilon`$.

Suppose a spectral density made from these costs on real positive $X$ supplies the holomorphic action by local continuation. Require all hypotheses of the [local weak-wave theorem](waverigidity.md), including the availability of real mixtures of actual first responses. The resulting density near identity must be

```math
 \lambda\|\Pi\sqrt X\|^2
 =\lambda\left[\mathrm{tr} X-\tfrac13(\mathrm{tr}\sqrt X)^2\right],
 \qquad \Pi L=L-\tfrac13\mathrm{tr}(L)I,
 \qquad \lambda>0 .
```

Indeed the cost vanishes on scalar effects, so no independent trace term survives. The field equation leaves the scale undetermined.

The conclusions below all have the form

```math
 \boxed{R=\lambda\Pi,\qquad
 p(\mathcal C)=1-\eta(1-F_e(\mathcal C)),\quad
 \eta=3\lambda,\qquad F_e=\tfrac19\sum_j|\mathrm{tr}L_j|^2 .}
```

Here $p$ is the pass probability on a trace-preserving channel $`\mathcal C`$, and $`F_e`$ is [entanglement fidelity](https://arxiv.org/pdf/quant-ph/9604023#page=13) at the maximally mixed input. Sum the quadratic form over a Kraus list using $`\sum_j\|L_j\|^2=3`$. A traceless unitary shows $`0<\eta\le1`$. Conversely any such scale works by mixing an always-pass test with the maximally entangled test. The [trace inequality for the decoder](scorechoice.md#3-a-sharp-threshold-for-the-action), after unitary diagonalization, gives the asserted optimal cost for every positive Hermitian $E$.

## 2. No averaging and no reciprocity assumption

Require the *same* cost $`J(VXV^\dagger)`$ for all unitary frames $V$ at each real positive diagonal $X$ near identity. With the density above this means that for every traceless Hermitian $H$,

```math
 J((I+tH)^2)=\lambda t^2\mathrm{tr}(H^2)+O(t^4).
```

We only use this expansion. The tests include genuinely complex input orientations.

**Strictness follows.** A nonscalar kernel element, after removing its trace and multiplying by a suitable phase, has the form $H+K$ with $H$ nonzero traceless Hermitian and $K$ skew-Hermitian. The feasible single matrix $e^{tK}(I+tH)$ has cost $O(t^4)$ since both its constant and linear terms are killed by $R$. This contradicts the assumed quadratic coefficient.

**The hidden skew part.** Use the [analytic single-matrix optimum](contrasttest.md#2-a-single-optimal-filter-near-identity) and write

```math
 L=I+tA+t^2 B+O(t^3),\qquad R(L)=L Z,\qquad
 Z=tZ_1+O(t^2),\qquad Z_1=Z_1^\dagger .
```

Fix phase so $`\mathrm{tr}L`$ is real. Then $A$ is traceless, $`A+A^\dagger=2H`$, $`R(A)=Z_1`$. In an orthonormal basis of the real space $`\mathcal H`$ of traceless Hermitian matrices write $R^{-1}=S+iT$ on its complexification. The real matrix $S$ is positive symmetric and $T$ is real skew. Hence $`H=S Z_1`$ and

```math
 q(A)=\mathrm{tr}(HZ_1)=\mathrm{tr}(H S^{-1}H).
```

The last expression denotes pairing with $S^{-1}(H)$. The quadratic coefficient forces $`S=\lambda^{-1}I`$ on $`\mathcal H`$. Put $`K=\lambda T`$, now a skew operator on $`\mathcal H`$. Then $A=H+iK(H)$ and $`Z_1=\lambda H`$. Since $`B+B^\dagger=H^2-A^\dagger A`$, the cubic coefficient of the cost is

```math
 2\mathrm{Re}\langle Z_1,B\rangle
 =-\lambda\,\mathrm{tr}\big(H K(H)^2\big).
```

The commutator term drops out by cyclicity. We show that vanishing of this cubic for every $H$ forces $K=0$.

**Why three levels matter.** Put $`W=\mathrm{im}\,K=(\ker K)^\perp`$. For $Y=K(H)$, replacing $H$ by $H+Z$ with $`Z\in\ker K`$ gives $`\mathrm{tr}(ZY^2)=0`$. Thus $`\Pi(Y^2)\in W`$. Polarizing, $W$ is closed under

```math
 Y*Z=\Pi((YZ+ZY)/2).
```

If $W$ is nonzero, $`D=(K|_W)^{-1}`$ is invertible and skew. The cubic identity becomes $`\mathrm{tr}(D(Y)Y^2)=0`$ on $W$. Polarization gives

```math
 D(Y*Z)=D(Y)*Z+Y*D(Z).
```

Indeed $`\mathrm{tr}(X(Y*Z))`$ is symmetric in all three traceless arguments, and moving $D$ from the first slot by skewness gives the displayed identity on pairing with all $`X\in W`$.

Complexify $W$ and choose an eigenmatrix $`A_0`$ of $D$ with largest positive frequency $`\omega`$, so $`D(A_0)=i\omega A_0`$. Nonzero real skew operators have opposite frequency pairs. The product $`A_0*A_0`$ must vanish because frequency $`2\omega`$ is absent. Also $`\mathrm{tr}(A_0^2)=0`$ by complex bilinear skewness. Hence $`A_0^2=0`$ and $`A_0`$ has rank one. The adjoint $`A_0^\dagger`$ has frequency $`-\omega`$ since the real space consists of Hermitian matrices. Now

```math
 D(A_0*A_0^\dagger)=0 .
```

But $`A_0 A_0^\dagger+A_0^\dagger A_0`$ is positive, nonzero and of rank at most two, so its traceless projection cannot vanish in dimension three. This contradicts invertibility. Thus $K=0$, proving the boxed conclusion.

**The full complex orientation assumption already suffices.** Suppose $J$ is invariant under unitary conjugation near identity with strictly positive quadratic response on traceless Hermitian increments. Diagonalization and permutation symmetry make the quadratic coefficient a multiple of $`\mathrm{tr}(H^2)`$ and the cubic one a multiple of $`\mathrm{tr}(H^3)`$. The same strictness and inverse calculations apply. To see why the cubic must vanish, put $H=P-I/3$ for each rank-one orthogonal projector $P$. Relative to its line and orthogonal plane write

```math
 K(H)=\begin{pmatrix}0&b^\dagger\\ b&C\end{pmatrix},\qquad
 \mathrm{tr}(H K(H)^2)=\tfrac13(\|b\|^2-\mathrm{tr}(C^2)).
```

Skewness gives the zero entry and $C$ is traceless Hermitian. This contraction is constant over lines. A positive constant makes $b$ a nowhere-zero map from each line to its orthogonal plane. Its image is a continuous complex line subbundle of the plane bundle. A negative constant makes $C$ nowhere zero, so its positive eigenline supplies such a subbundle too.

Neither is possible. On $`\mathbb{CP}^2`$ write $x$ for minus the first Chern class of the tautological line. The complementary plane bundle has total Chern class $1/(1-x)=1+x+x^2$ by the [Whitney product formula and normalization](https://pi.math.cornell.edu/~hatcher/VBKT/VB.pdf#page=82) in $`\mathbb Z[x]/(x^3)`$. A line subbundle and its orthogonal complement would factor this as $(1+ax)(1+bx)$, impossible since $a+b=ab=1$ has no real solutions. Thus the contraction vanishes here, where $`\mathrm{tr}(H^3)=2/9`$, and hence everywhere. The preceding proof applies without any gravity assumption. Giving gravity the credit for this selection would overlook the strength of complex basis independence.

**Finite directions.** Once strictness is assumed or independently established, the homogeneous quadratic and cubic coefficient tests need just 120 directions in an eight-element real basis $`H_i`$. Use the eight singles, both $`H_i\pm H_j`$ for $`i\lt j`$, and the 56 triple sums with distinct indices. Subtracting singles and pair terms isolates every monomial. This still requires exact Taylor coefficients. It is not a count of experimental shots.

The cubic condition is essential here. On the traceless space take $R^{-1}=6(I+iK)$ with $K$ a skew rotation of speed $1/2$ in the plane of the two normalized diagonal matrices proportional to $`\mathrm{diag}(1,-1,0)`$ and $`\mathrm{diag}(1,1,-2)`$, zero on the complement. Set $R(I)=0$. Its positive eigenvalues lie in $[1/9,1/3]$, so a maximally entangled preparation and failure effect $3R$ realize it. The quadratic test passes. For the second normalized diagonal matrix $H$, the cubic contraction is $`1/(4\sqrt6)`$.

## 3. Averaging after decoding and the word ACAAAC

Now let $R$ be strict and reciprocal as in the [adjoint test](contrasttest.md), meaning $`\ker R=\mathbb C I`$ and $`q(L)=q(L^\dagger)`$. Choose a uniform real rotation $O$ and independently choose $V=I$ or $`V=D_7`$ with either fixed positive probability. Tell the decoder both choices. Average the optimized costs

```math
 f(X)=\mathbb E_{V,O} J(V O X O^T V^\dagger).
```

The [odd Fourier representation](arithscore.md#explicit-preparations) gives a convenient second frame in its computational odd basis. Reading words left to right on column pairs modulo seven, **ACAAAC** gives the upper unit shear. Its representative up to phase is

```math
 D_7=\mathrm{diag}(\zeta^4,\zeta^2,\zeta),\qquad \zeta=e^{2\pi i/7}.
```

The two [pair updates](../arithmetic/README.md) used here are $A(u,v)=(u,2u+v)$ and $C(u,v)=(v,2v-u)$. The fixed real basis is part of this setup. No physical antiunitary operation is used.

For each $V$ the unoptimized positive-root cost averaged over $O$ is proportional to $`\|\Pi\sqrt X\|^2`$ by rotational invariance on real symmetric matrices. Reciprocity gives equality with the optimized cost through second order at identity in every frame. This follows from $T=0$ in the inverse decomposition above, without requiring $S$ scalar. Hence the average positive-root cost has exactly the scale $`\lambda`$ determined by the optimized Hessian. When the wave condition holds, the nonnegative gaps average to zero for every nearby $X$. Continuity makes the positive root optimal in every tested orientation.

In each of the two frames the [commutation argument](contrasttest.md#4-a-public-orientation-and-the-wave-condition) now forces $R$ to act as a scalar on the corresponding space of traceless real symmetric matrices. These scalars coincide since diagonal matrices are shared. On each off-diagonal pair the phase ratio of $`D_7`$ is nonreal. Thus a real symmetric pair and its transformed pair span both Hermitian directions over the reals. Together the two spaces span $`\mathcal H`$, proving the boxed result.

One real frame alone can fail even with arbitrary rotations. For example take $`R=\Pi_s/6+\Pi_a/3`$ in the [symmetric and antisymmetric notation](scorechoice.md#1-arbitrary-binary-verification). This physical verifier gives precisely the required cost on all real positive effects. Its channel scores on the diagonal clock and cyclic shift are respectively $1/2$ and $1/4$, although both have zero entanglement fidelity.

## 4. A finite calibration without reciprocity

Assume that the averaged cost admits the normalized analytic continuation and the weak-wave test of Section 1. Use instead uniform determinant-one frames $`V_g`$ of the same arithmetic representation, with the real rotation $O$ as above. Keep both choices public to the decoder. Write $r$ for the verifier's mean pass probability on the conjugates by $`V_g`$ of the cyclic shift **CCAC**. The [finite frame identity](encodingtest.md#1-a-finite-list-of-shifts) gives

```math
 \mathbb E_g q(V_g L V_g^\dagger)
 =\frac{\mathrm{Tr}R}{8}\|\Pi L\|^2,\qquad
 1-r=3\,\mathrm{Tr}R/8.
```

Indeed the conjugation representation on traceless matrices is irreducible, and $R$ kills the identity. Capital trace is on matrix space.

The scale of the wave-selected cost must satisfy $`3\lambda\le1-r`$ by using the positive root. Require the **single absolute calibration** $`3\lambda=1-r`$. As before the positive root must be optimal in all tested settings. At a positive root $I+tH$ in any tested frame, stationarity under left unitary multiplication says $R(I+tH)(I+tH)$ is Hermitian. Thus $R(H)$ is Hermitian and commutes with $H$. The tested real symmetric subspaces include the two in section 3, so $R$ preserves Hermitian matrices and reciprocity follows. The same commutation argument gives $`R=\lambda\Pi`$. This step requires neither prior reciprocity nor strictness. It uses a calibration that gravitational stationarity alone cannot set.

## 5. How much is still free?

Under any of the boxed conclusions the [reference bound](encodingtest.md#2-one-comparison-without-an-isotropy-assumption) becomes

```math
 \eta\le\frac{9-3/k}{8}
 \qquad(k=1,2,3).
```

Each bound is sharp. Prepare a maximally entangled state on a rank-$`k`$ subspace and a private reference, and project back onto that state. Uniformly rotate the subspace by the finite arithmetic frames. Irreducibility above makes the score isotropic on traceless matrices. Its pass form has trace $1/k$, since it is an average of rank-one forms from the rank-$`k`$ subspace projector divided by $k$. This saturates the bound. Further mixing with always-pass realizes all smaller positive scales.

Thus no quantum reference is forced when calibration is free. A calibrated $`\eta=1`$ requires three reference levels. Even then, two devices can use the same preparation and binary effects but replace the output after the decision by different fixed states. All scores remain identical. The argument fixes neither a full post-measurement instrument nor the physical reason to vary an integrated score. The complex basis changes above take place in a positive detector experiment. Holomorphic continuation to a chiral Lorentzian field remains an explicit hypothesis.

Run [the finite checks](check_wavescore.py) for the [results](wavescore_results.txt). They verify component identities and the arithmetic settings. The all-verifier implications use the analytic arguments above.
