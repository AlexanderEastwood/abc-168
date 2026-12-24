# Can a detector force the cubic contrast test?

**Yes, if the verifier treats a filter and its adjoint alike.** Score failure jointly with the filter succeeding, per initial preparation. Compare a setting that brightens one of three modes with a setting that brightens the other two. For a broad class of verifiers the difference starts no earlier than fifth order in brightness change, even when the decoder knows the chosen orientation. This supplies the [weak contrast condition](nullscore.md) without assuming a rotation-invariant verifier, a particular fidelity formula or a reversible two-register gate.

The distinction matters. A verifier obeying the adjoint rule can already deviate from the square-root score at **fourth order** and distinguish the two settings at **fifth order**. Without that rule, the difference between one and two bright modes can start at **third order** even after averaging over all orientations.

## 1. Branch costs for general verifiers

Use the [two-branch experiment](recordaction.md#1-rotation-symmetry-and-the-best-decoder) with effects $`\epsilon X,I-\epsilon X`$, $X>0$ real symmetric. Each branch has a single coherent output operator. The decoder knows the branch and the settings, without access to the verifier's private preparation. The verifier tests the corrected output against its private reference, without separately using the branch bit.

For one use write the joint contribution to failure from an effective Kraus operator $L$ as

```math
 q(L)=\langle L,R(L)\rangle,\qquad
 \langle A,B\rangle=\mathrm{tr}(A^\dagger B).
```

Here $R$ is a positive semidefinite self-adjoint operator on complex matrices by the [binary test formula](scorechoice.md#1-arbitrary-binary-verification), an instance of [Ziman’s process measurements](https://arxiv.org/pdf/0802.3862#page=2). Assume

* **Strictness.** $`\ker R=\mathbb C I`$. Perfect transmission passes certainly, and any individual nonscalar filter has positive joint failure.
* **Reciprocity.** $`q(L)=q(L^\dagger)`$ for every contraction $L$. Operationally compare flagged implementations of the two filters, counting only the designated flag and a failure together. They need no common success probability.

Strictness is stronger than rejecting every nonidentity channel with positive probability. For example take a maximally entangled input and reject the component orthogonal to the span of the two vectorized matrices $I$ and $`|0\rangle\langle 1|`$. If every Kraus operator lies in that span, comparing the first two column norms summed over the list forces the second coefficient to vanish in every operator. Thus only the identity channel passes certainly despite the extra kernel direction. Reciprocity extends to all matrices by scaling. By polarization it says $`R(L^\dagger)=R(L)^\dagger`$, since taking the adjoint is an antiunitary on matrix space. In particular Hermitian and skew-Hermitian increments are orthogonal for the real part of the cost pairing.

An example uses a pure input with a reference, followed by projection back onto the same vector, with private randomization. For reduced inputs $`\rho`$ the form is

```math
 q(L)=\mathrm{tr}((\mathbb E\rho)L^\dagger L)-\mathbb E|\mathrm{tr}(\rho L)|^2.
```

Reciprocity holds exactly when $`\mathbb E\rho=I/3`$. Necessity follows by testing $`L=|u\rangle\langle v|`$ for arbitrary unit vectors. Full rank of each $`\rho`$ suffices for strictness by Cauchy–Schwarz. A balanced first moment alone need not give strictness, as testing only the three coordinate vectors illustrates.

Define the homogeneous branch cost

```math
 J(X)=\min_{\sum_j L_j^\dagger L_j=X}\sum_j q(L_j).
```

Every feasible list factors through $`\sqrt X`$ by a channel, available after undoing the branch isometry. The optimal total failure is $`\epsilon J(X)+J(I-\epsilon X)=\epsilon J(X)+O(\epsilon^2)`$ since taking the positive square root in the common branch gives that error bound.

## 2. A single optimal filter near identity

This step needs only strictness. In a neighborhood of $I$, the minimum is attained by one analytic matrix $L=L(X)$ up to phase, with a Hermitian multiplier $Z$ satisfying

```math
 R(L)=LZ,\qquad L^\dagger L=X,\qquad \mathrm{Im}\,\mathrm{tr}L=0.
```

To see this use the real analytic implicit function theorem at $(L,Z)=(I,0)$. Project the first equation orthogonally off $iI$ in the real inner product, leaving 27 real equations in 27 variables. In the homogeneous linearization $`\delta L`$ is traceless skew-Hermitian and $`R(\delta L)-\delta Z`$ lies along $iI$. Pairing with $`\delta L`$ gives $`q(\delta L)=0`$, forcing $`\delta L=0`$ and then $`\delta Z=0`$. The projected solution solves the full system since $`\langle L,R(L)-LZ\rangle`$ is real, whereas $`\langle L,iI\rangle`$ is nonzero imaginary nearby.

The self-adjoint map $`B\mapsto R(B)-BZ`$ kills $L$. By continuity its other eight eigenvalues stay positive. Thus every list costs at least $`\mathrm{tr}(ZX)`$, attained by $L$ alone. Any minimizing list consists of multiples of $L$. This also proves local real analyticity of the minimum.

## 3. The cubic coefficient and a fourth-order obstruction

For a real rank-one projector $D$ put $U(d)=J(I+dD)$. Write $L=I+dA+d^2B+O(d^3)$ and $`Z=dZ_1+O(d^2)`$. Then

```math
 A+A^\dagger=D,\qquad R(A)=Z_1,\qquad
 B+B^\dagger=-A^\dagger A .
```

Consequently

```math
 U(d)=F d^2+G d^3+O(d^4),\quad
 F=\tfrac12\mathrm{tr}(Z_1D),\qquad G=-\mathrm{tr}(Z_1 A^\dagger A).
```

By homogeneity the complementary cost is $(1+d)U(-d/(1+d))$. The cubic coefficient of the difference is therefore $F+2G$. This is an exact local test even without reciprocity. With reciprocity the unique first-order solution is $A=D/2$, $`Z_1=R(D)/2`$. Since $D^2=D$, **the cubic coefficient vanishes for each orientation separately**. In fact the difference $V(d)$ is $O(d^5)$. Indeed $V(d)=-(1+d)V(-d/(1+d))$, so its first nonzero Taylor term must have odd degree.

How far does the equality with positive-root correction extend? Set $`S=\sqrt{I+dD}`$ and $C=[D,R(D)]$. Under reciprocity,

```math
 \boxed{J(I+dD)=q(S)-\frac{d^4}{64}\langle C,R^{-1}C\rangle+O(d^5).}
```

Use the inverse on traceless matrices. Indeed $LS^{-1}$ is unitary and equals $I+O(d^2)$, so its local logarithm has the form $d^2 K+O(d^3)$ with $K$ skew-Hermitian. In the cost of this unitary times $S$, the fourth-order excess over $q(S)$ is

```math
 q(K)+\tfrac12\mathrm{Re}\,\mathrm{tr}(R(D)KD)
 =q(K)-\tfrac14\mathrm{Re}\langle C,K\rangle .
```

This follows by using $`S=I+(\sqrt{1+d}-1)D`$ and dropping real pairings of skew-Hermitian and Hermitian matrices. All $K$ are feasible via the exponential. The analytic optimizer must minimize this coefficient, giving $K=R^{-1}C/8$ up to scalar phase.

## 4. A public orientation and the wave condition

Write $`\Pi L=L-\mathrm{tr}(L)I/3`$. Hold the verifier fixed across frames. Choose a uniform real frame $O$ and **tell the decoder**. The optimized density is

```math
 f(X)=\mathbb E_O J(OXO^T).
```

This averages after optimization. It is spectral and analytic near identity, since the local power series converges uniformly on sufficiently small rotation-invariant balls. Its Hessian is nonzero by strictness. For reciprocal $R$ the preceding argument supplies the contrast condition for $f$.

Here is an exact additional consequence. Under strictness and reciprocity, this averaged density passes the [two-amplitude test](nullscore.md#1-inputs-and-statement) near identity **if and only if**

```math
 R(H)=\lambda\left(H-\tfrac13\mathrm{tr}(H)I\right)
 \quad\text{for every real symmetric } H,\qquad \lambda>0 .
```

Indeed the average cost of taking $`\sqrt X`$ is proportional to $`3\mathrm{tr}X-(\mathrm{tr}\sqrt X)^2`$. The averaged quadratic form on real symmetric matrices is rotationally invariant and kills scalars, so diagonalization and permutation symmetry give the claim. The optimized density agrees through second order by section 3. If the wave test holds, the conditional uniqueness theorem gives equality identically near identity. The nonnegative cost gaps must then vanish for every frame by continuity.

In particular the positive square root $S$ is optimal for every real positive $S$ close to $I$. Differentiating $q(e^{tK}S)$ over skew-Hermitian $K$ gives $[S,R(S)]=0$, using reciprocity. Put $S=I+tH$ to obtain $[H,R(H)]=0$. In every real orthonormal basis, $R$ takes diagonal matrices to diagonal matrices by first using distinct eigenvalues and then continuity. Taking all bases containing one real line shows $`R(D)=\lambda_D(D-I/3)`$, since the complementary plane admits arbitrary basis changes and the output is traceless. Self-adjointness equates the coefficients on orthogonal lines. Any two real lines share a perpendicular, giving one common coefficient. Conversely for such an $R$, $Z=S^{-1}R(S)$ is Hermitian and the certificate in section 2 proves optimality locally. The averaged positive-root cost passes both tests.

## 5. Imperfect reciprocity and sharpness of the order

Let $m,M$ be the least and greatest eigenvalues of $R$ on traceless matrices. Define $`R^\sharp(L)=R(L^\dagger)^\dagger`$ and

```math
 e=\tfrac12\|R-R^\sharp\|_{\mathrm{op}},\qquad \delta=e/m .
```

Equivalently $2e$ is the maximum absolute reciprocity discrepancy on traceless filters of unit Frobenius norm. These are contractions. For every orientation,

```math
 \boxed{|F+2G|\le F\,\sqrt{M/m}\left(\delta+\sqrt{2/3}\,\delta^2\right).}
```

Put $A=D/2+iH$ with $H$ traceless Hermitian. The skew-Hermitian part of $R(A)$ must vanish. The operator $`(R+R^\sharp)/2`$ preserves Hermitian matrices and is bounded below by $m$ on traceless ones. The other part maps Hermitian to skew-Hermitian matrices. Hence $`\|H\|\le\delta\|\Pi D\|/2`$ in Frobenius norm. The first-order minimization gives

```math
 m\|\Pi D\|^2/4\le F=q(A)\le q(D/2)\le M\|\Pi D\|^2/4 .
```

Indeed $R(A)$ is orthogonal in real pairing to all skew-Hermitian corrections. Thus $`\|Z_1\|^2\le M F`$. Finally

```math
 F+2G=-2\mathrm{tr}\left[Z_1\left(H^2+i[D,H]/2\right)\right].
```

Use $`\|[D,H]\|\le\|H\|`$ in a basis diagonalizing the projector and $`\|\Pi D\|=\sqrt{2/3}`$ to obtain the bound. It also holds for the averaged coefficients. If the wave test holds, the [normalized cubic calculation](nullscore.md#4-one-cubic-coefficient-fixes-the-remaining-parameter) gives $`|\Delta|=9|\mathbb E(F+2G)|/\mathbb E F`$, bounding the absolute discriminant in that normalization.

**An explicit family.** Let $P$ project onto the first coordinate and $`T=\Pi P`$. Set

```math
 R(L)=\alpha\big(\Pi L+T\,\mathrm{tr}(TL)+\theta[P,L]\big),\quad
 \alpha=1/6,\qquad -1<\theta<1.
```

The last operator has eigenvalues $`\pm1`$ on the two opposite sets of matrix units linking the first coordinate to the other two, and zero elsewhere before multiplication by $`\theta`$. The rank-one update has eigenvalue $2/3$ on $T$. Thus strictness holds, $`e=\alpha|\theta|`$ and $`0\le3R\le I`$ on matrix space. This is a physical verifier. Prepare a normalized maximally entangled pair and measure the failure effect $3R$ in vectorized coordinates. Unequal failure weights for opposite transitions break reciprocity.

For a uniformly oriented real unit vector $n$, put $D=nn^T$, $`p=n_1^2`$. The moments are $`\mathbb E p^j=1/(2j+1)`$ since the first coordinate is uniform on $[-1,1]$ by the sphere area element. When $`\theta=0`$ the fourth-order formula applies with $`C=\alpha(p-1/3)[D,P]`$, $`R(C)=\alpha C`$. Averaging the quartic improvement gives

```math
 \frac{\alpha}{32}\mathbb E[(p-1/3)^2p(1-p)]=\frac{\alpha}{3780}>0 .
```

This reciprocal test passes the cubic comparison and fails the wave condition.

**The fifth order is sharp.** Still take $`\theta=0`$. Use $`y=\sqrt{1+d}-1`$ and write the optimal filter as $`\exp(y^2 K+y^3 K_3+O(y^4))(I+yD)`$. Choose the scalar phase to make the logarithm traceless. In this parameter $K=R^{-1}(C)/2$ by section 3. Expanding gives

```math
 U(d)=q(D)y^2-B_4y^4+B_5y^5+O(y^6),\quad B_4=q(K),
 \quad B_5=\mathrm{tr}(R(D)K^2)+2\mathrm{Re}\langle R(K),KD\rangle .
```

The terms with $`K_3`$ cancel since $2R(K)=C$ and all coefficients of the logarithm are skew-Hermitian. The complementary cost replaces $y$ by $-y/(1+y)$ and multiplies by $(1+y)^2$, so the difference has fifth coefficient $`(B_5-B_4)/16`$ in $d$. Rotate the last two coordinates so $n$ lies in the plane of the first two coordinates. Then $K$ is a planar skew matrix with squared off-diagonal entry $u=(p-1/3)^2p(1-p)/4$. Hence $`2\langle R(K),KD\rangle=2\alpha u=B_4`$. The trace of $R(D)$ in that plane is $`\alpha(p+2/3)/3`$. Consequently

```math
 \mathbb E V(d)=-\frac{\alpha}{48}\mathbb E[u(p+2/3)]d^5+O(d^6)
 =-\frac{43\alpha}{748440}d^5+O(d^6).
```

At general $`\theta`$ the unique linearized solution is

```math
 A=(D-\theta[P,D])/2,\qquad
 Z_1=\alpha(\Pi D+(p-1/3)T-\theta^2[P,[P,D]])/2 .
```

Rotate the last two coordinates to write $`n=(\sqrt p,\sqrt{1-p},0)`$ up to signs. Substitution gives

```math
 \frac{F+2G}{\alpha}=\frac{\theta p(p-1)}{36}
 \left(18p-6+(3p+2)\theta+18(2p-1)\theta^2\right).
```

Thus

```math
 \mathbb E F=\frac{\alpha(17-6\theta^2)}{90},\qquad
 \boxed{\mathbb E(F+2G)=\frac{\alpha\theta(18\theta^2-23\theta-12)}{1890}.}
```

The cubic difference can be linear in $e$ even when averaging gives an analytic spectral density and $M/m$ stays bounded. No uniformly smaller order is possible for this discrepancy. Reciprocity is sufficient but not necessary, since the quadratic factor has a root between $-1$ and zero. Concealing the frame until after recovery would instead average the verifier before optimization and remove this example. The family demonstrates the contrast behavior without an assumption that it passes the wave test.

## 6. Several uses with a common decoder

The rare-branch argument extends to a fixed finite number of calls. Allow any fixed verifier circuit with quantum memory and one final binary decision, using the same corrected channel independently in each slot. The decoder is memoryless and uses the same pair of corrections on every call. Assume the circuit accepts the identity certainly and gives zero failure on no other identically repeated channel. Sum the single-slot failure forms obtained by inserting a filter in one slot and identity elsewhere. Apply the strictness and reciprocity tests to **this sum**.

The optimized coefficient of $`\epsilon`$ is exactly $J(X)$ for that summed form. To see this, after undoing the two branch isometries let $B$ be the common-event channel and $`D_0`$ the rare-event channel. The repeated circuit's failure probability is a polynomial in the corrected channel entries by composition. The channel itself is

```math
 B(\sqrt{I-\epsilon X}\,\cdot\,\sqrt{I-\epsilon X})+
 \epsilon D_0(\sqrt X\,\cdot\,\sqrt X).
```

Expand uniformly over the compact pair of channels. Using $B$ equal to identity gives zero constant term. Therefore any optimum must have $B$ tending to identity by the unique zero assumption. At identity the first derivative from the common branch vanishes in each slot since its positive failure form kills $I$. The remaining derivative is the sum of the rare-branch forms. Dropping the nonnegative constant term along optimizing sequences and using continuity gives the lower bound by their minimum. Fixing $B$ at identity and using a minimizing rare correction attains the coefficient.

The argument does not cover a decoder with memory, a number of calls growing with $`1/\epsilon`$, or a verifier receiving additional information from the flags. A [one-bit example](tourscore.md) illustrates the risks of changing memory assumptions. The loss-to-action link, wave condition, stationarity and physical reality of the resulting metric remain separate inputs.

Run [the exact checks](check_contrasttest.py) for the [results](contrasttest_results.txt).
