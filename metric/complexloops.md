# How four spinors can read a complex curvature

Can an experiment whose outputs are ordinary probabilities tell us the complex bilinear quantity in the Lorentzian gravity proposal? **Yes, given extra equipment.** Send four distinguishable spinors along two fixed routes. Compare two ways of pairing them into singlets. Both pairings see exactly the same route phases and scalar attenuations. A measurement of the relative phase *between pairings* still sees a complex square of a Wilson trace. This permits a direct test of the [family invisible to a Hermitian response](recordaction.md#5-the-signature-obstacle-is-visible-in-the-data).

This is a conditional measurement theorem. It requires access to repeatable spinor filters and coherent preparation and detection. It gives neither a law selecting that apparatus nor a variational principle for the field.

## 1. Which transport is physically allowed?

Assume a local lift to $`SL(2,\mathbb C)`$ and two parallel transports $P,Q$ between common endpoints. Choose positive spinor inner products at the endpoints with compatible determinant normalization, and work in orthonormal spin frames. For one use of $P$ assume a flagged success with a single coherent Kraus operator $`K_P=\alpha P`$, and likewise $`K_Q=\beta Q`$. The scalars are nonzero. There is no unobserved spin information in the success flag. Copies act independently on their respective slots.

For a prescribed $P$, the exact feasibility condition is $`|\alpha|\le 1/\|P\|`$ in operator norm. Necessity follows from $`K_P^\dagger K_P\le I`$. Sufficiency follows by stacking $`K_P`$ and $`\sqrt{I-K_P^\dagger K_P}`$ into an isometry with orthogonal flags and completing it to a unitary. The two singular values of $P$ are $s$ and $1/s$, $`s\ge1`$. Thus

```math
 \max_\alpha \min_{\|\psi\|=1}\|K_P\psi\|^2=s^{-4}.
```

Even allowing many successful Kraus operators that implement the normalized ray $`P\psi`$ for every pure input gives the same bound. For each such operator $K$, purity forces $`P^{-1}K\psi`$ to be collinear with $`\psi`$ for every $`\psi`$, hence $K$ is a scalar times $P$. Sum their squared scalar magnitudes. Deterministic implementation on all inputs requires unitarity. There is no positive uniform success guarantee for unbounded boosts.

These are bounds for direct spinor transport in this apparatus. The dilation shows how to simulate a **known** matrix. Availability of such a physical filter for an **unknown** connection is an assumption. The positive norms describe laboratory equipment. No spacetime metric is recovered by supplying them.

## 2. Four slots and a phase that survives

Write $`s_{ij}=(|0_i1_j\rangle-|1_i0_j\rangle)/\sqrt2`$ and order the slots $1,2,3,4$. Define

```math
 v=s_{12}s_{34},\qquad u=s_{13}s_{24},\qquad
 b=\frac{2u-v}{\sqrt3},\qquad
 U=P\otimes P\otimes Q\otimes Q.
```

The overlap $`\langle v|u\rangle=1/2`$ makes $(v,b)$ orthonormal. Every determinant-one matrix $L$ obeys $`(L\otimes L)|s\rangle=|s\rangle`$ and $`\langle s|(L\otimes L)=\langle s|`$, since the alternating tensor transforms by the determinant on either side. Direct contraction also gives

```math
 \langle s|P\otimes Q|s\rangle
 =\tfrac12\mathrm{tr}(P^{-1}Q)=w.
```

Prepare $u$. Send slots 1 and 2 down the first path and 3 and 4 down the second. On four successes project coherently onto $`\mathrm{span}(v,b)`$. Because $`\langle v|U=\langle v|`$ and $`\langle u|U|u\rangle=w^2`$, the unnormalized output in that basis is

```math
 \frac{\alpha^2\beta^2}{2}\binom{1}{r},\qquad
 r=\frac{4z-1}{\sqrt3},\qquad
 z=w^2,\qquad p_{\rm accept}=\frac{|\alpha\beta|^4}{4}(1+|r|^2).
```

The square here is the **square of a trace divided by four**. In particular it contains its complex phase. Condition on acceptance. Let $`m_X,m_Y,m_Z`$ be means of the three Pauli measurements on that two-dimensional subspace, with $`Y_{12}=-i`$ in one-based indexing. Each mean is a difference of probabilities. Then

```math
 \frac{m_X+i m_Y}{1+m_Z}=r,\qquad
 \boxed{z=\tfrac14\left(1+\sqrt3\,\frac{m_X+i m_Y}{1+m_Z}\right)} .
```

The denominator is $`2/(1+|r|^2)>0`$. Acceptance is at least $`|\alpha\beta|^4/4`$ and tends to one for short paths in smooth frames with norm-optimal filters. Arbitrary scalar phases on the four slots cancel, even with unequal or fluctuating gains per copy as long as they multiply the whole state in that trial. Unresolved variation of $P,Q$ themselves can bias the result.

**Gauge test.** Under $`P,Q\mapsto LPR^{-1},LQR^{-1}`$ with $`L,R\in SL(2,\mathbb C)`$, the endpoint singlet bras and kets cancel the two common actions. Equivalently the relative transport changes by conjugation. Changing either lift sign also preserves $z$. Passive frame changes must carry along the inner products when computing physical norms. Resetting both norms to Euclidean ones after a nonunitary frame change can change the feasible gains and the acceptance rate. The conditional readout is invariant even then.

**Which phase standard?** No interferometer locking the phases of the routes is needed. A calibrated complex operation within the pairing space, such as the $Y$ measurement, fixes a conjugation convention. With all preparations, control matrices and effects real in a common basis, simultaneous complex conjugation of all transports and flags leaves every probability unchanged, including adaptive histories. It sends $z$ to $`\bar z`$. Thus an unrestricted complex answer needs some resource that distinguishes the conjugate experiments.

**A limited minimum.** Suppose a single parallel batch has fixed routes, both the pure spin inputs and the accepted outputs confined to the common invariant spinor subspace, with optional spectator ancillas. Keep the accepted invariant output only. Odd slot counts have no such vectors since $-I$ acts by a minus sign. For two slots the only invariant line is the alternating tensor, as follows by invariance under diagonal matrices and upper shears. The accepted map on this line is a scalar, so even a spectator cannot resolve its phase. The success rate for conjugate filters of equal gain is identical. Thus four is minimal **in this architecture**. Frame-dependent tests, coherent bypasses and additional outputs are different resources.

## 3. From one number to a bilinear form

Use the [short two-step paths](gaugesky.md#1-what-a-pair-of-paths-measures) of size $h$ in a chart. Take $`T_j=-i\sigma_j/2`$ with the Pauli matrices and write $`T(a)=\sum_j a_jT_j`$. The same Taylor expansion for a smooth complex connection gives

```math
 M=P^{-1}Q=I+h^2 T(f(B))+O(h^3),\qquad
 G=f^{\mathsf T}f,\qquad B=X_1\wedge X_2.
```

Here $f$ is the complex $`3\times6`$ curvature matrix in the bivector order $(01,02,03,23,31,12)$. The two-by-two identities $`\det(M-I)=2-2w`$ and $`\det T(a)=a^{\mathsf T}a/4`$ give

```math
 \frac{4(1-z)}{h^4}
 =\frac{2(1+w)\det(M-I)}{h^4}
 =G(B,B)+O(h).
```

No matrix inverse is built into the laboratory circuit. The singlet contractions implement the comparison algebraically. The transpose has no complex conjugation. In the [phase family](recordaction.md#5-the-signature-obstacle-is-visible-in-the-data), the pair $`e_0,e_0+\delta e_1`$ already yields $`\delta^2 e^{2i\theta}`$, while the Hermitian Gram stays constant.

For two successive comparisons use the two complete routes, baseline throughout and switched throughout. Pulling the second relative matrix back by the first baseline conjugates it by $I+O(h)$. The shift of base point changes its curvature by $O(h)$. Hence the leading generators add and the same formula measures $G(B+C,B+C)$. This retains the mixed term that separate records of the single-stage coefficients lose.

* **Twenty planar settings plus one joint setting suffice.** Planar data leave the multiple of the wedge pairing $`J=\left(\begin{smallmatrix}0&I\\I&0\end{smallmatrix}\right)`$ undetermined by the [alternating-form argument](gaugesky.md#2-twenty-planar-readings-and-one-missing-entry), applied to real and imaginary parts. Choose twenty planes spanning that measurement space. Add a joint comparison with $`J(B,C)\ne0`$, since $J(B+C,B+C)=2J(B,C)$. All steps can lie in a supplied open future timelike cone. The cone, if used, is an input.
* **The missing term can matter even with algebraic reality tests.** Set $`f_\pm=(I_3,\pm iI_3)`$. Then $`f_\pm J\bar f_\pm^{\mathsf T}=0`$, $`f_\pm J f_\pm^{\mathsf T}=\pm 2i I_3`$, and $`G_+-G_-=2iJ`$. Both pass the pointwise tests of [Krasnov, equations (3)–(4)](https://arxiv.org/pdf/1103.4498#page=1) with invertible wedge matrix. They have opposite chiralities. A prior restriction to one chirality would change this example.
* **Twenty-one is sharp** for fixed lists of these leading complex quadratic readings over unrestricted complex curvatures. Fewer leave some nonzero complex symmetric $D$ in the linear kernel. Diagonalize by congruence over $`\mathbb C`$ and absorb square roots into rows to write $`D=H^{\mathsf T}H`$ with at most six rows. Split into two groups of at most three rows, multiplying the second group by $i$. Their two Gram matrices differ by $D$. Both are realized at the origin by local potentials $`A_b(x)=\frac12\sum_a x^a F_{ab}`$. This lower bound imposes no reality or field equations and counts coefficients, without charging for repeated shots or Pauli settings.

## 4. Exactly when reality leaves the planar ambiguity

Restrict now to a nondegenerate wedge matrix $`X=fJf^{\mathsf T}`$ in the coordinate volume convention. Put $H=JG$. Then

```math
 H\bar H=J f^{\mathsf T}(fJ\bar f^{\mathsf T})\bar f,
 \qquad \mathrm{tr}H=\mathrm{tr}X.
```

Since $f$ has row rank three, the outside factors in the first expression are injective on the left and surjective on the right. Hence **the two algebraic reality tests can themselves be checked from the full readout** as $`H\bar H=0`$ and $`\mathrm{Re}\,\mathrm{tr}H=0`$. Nondegeneracy can also be checked using $`\det(tI_6-H)=t^3\det(tI_3-X)`$, by taking the two block determinant expansions of a matrix with diagonal blocks $`tI_6,I_3`$ and off-diagonal blocks $`Jf^{\mathsf T},f`$.

Suppose instead that both reality conditions are promised and only planar data are available. They determine the traceless part $`D=H-aI_6`$ since the unseen multiple of $J$ adds a scalar to $H$. The unknown $`a=\mathrm{tr}H/6\in i\mathbb R`$ must obey

```math
 D\bar D+a(\bar D-D)-a^2 I_6=0.
```

If $`D\ne\bar D`$, taking the traceless part determines $a$ uniquely. With $D$ real we have $`D^2=a^2 I_6`$, and $a=0$ is impossible because $`H^2=Jf^{\mathsf T}Xf`$ has rank three. Both signs then work, as conjugating $f$ leaves $D$ fixed and reverses $a$.

When $D$ is real, $H^2=2aH$ forces $`X=2a I_3`$ by the same rank argument. Conversely suppose $`X=\lambda I_3`$. Then $`\lambda=2a`$ is nonzero and purely imaginary. The operators $`H/\lambda`$ and $`\bar H/\bar\lambda`$ are rank-three projectors that annihilate each other by reality, so they sum to the identity. Thus $`H-\bar H=\lambda I_6`$, exactly $`D=\bar D`$.

**Consequently the two possible answers occur precisely at scalar $X$**, and there they are conjugates. The sign of $`\mathrm{Im}\,\mathrm{tr}X`$ would resolve this case if known independently. The joint reading works without any such promise and avoids division by a possibly small entry of $`\bar D-D`$.

## 5. Can an ordinary loss equal this action?

The full readout determines $G$, not a unique $f$. For instance $f$ and $-f$ have the same $G$ and, in row rank three, no proper internal rotation relates them. But the determinant identity gives the three eigenvalues of $X$ with multiplicities. With a specified analytic square-root branch near a common nonzero eigenvalue this is enough to evaluate $`(\mathrm{tr}\sqrt X)^2`$, even for Jordan blocks, since only the diagonal of a triangular form contributes to the trace.

**The continued loss has both signs at fixed trace.** In the [pointwise family of two-forms](recordaction.md#5-the-signature-obstacle-is-visible-in-the-data) replace the three coefficients by

```math
 (z_1,z_2,z_3)=\sqrt{\frac{3}{3+2w^2}}\,(1+w,1-w,1),
 \qquad w=t\ \text{or}\ w=it,\qquad 0\lt t<1/2 .
```

Here $`X=2i\,\mathrm{diag}(z_1^2,z_2^2,z_3^2)`$. The mixed wedges with conjugates still vanish, the row space stays fixed and $`\mathrm{tr}X=6i`$. On the branch continued from $w=0$ the roots are $`\sqrt{2i}\,z_j`$. Hence

```math
 \frac{3\,\mathrm{tr}X-(\mathrm{tr}\sqrt X)^2}{2i}
 =9-\frac{27}{3+2w^2}=\frac{18w^2}{3+2w^2}.
```

The two answers are real, one positive and the other negative, arbitrarily close to the same zero. A nonnegative failure probability that vanishes there cannot have this expression as its leading coefficient, even up to a nonzero real scale and an additive function of the trace. Vanishing at the shared reference point fixes the additive term on this entire slice. This rules out a direct identification for this branch under the algebraic reality tests. It leaves signed estimators, scores with a nonzero baseline and further field constraints open.

## 6. What precision costs

For fixed routes and $N$ independent accepted copies per Pauli axis, sample means have standard deviation at most $N^{-1/2}$. Near $h=0$, $`z\to1`$ and $`1+m_Z\to1/2`$. Threshold the estimated denominator away from zero, for example at $1/4$. By Chebyshev's inequality and local smoothness the error on a leading coefficient at fixed confidence is

```math
 O\left(h+\frac{1}{h^4\sqrt N}\right).
```

The power $h^{-8}$ for fixed precision is necessary in the worst case **for independent accepted pairing qubits alone**, even with a joint readout. Two fixed fields differing in the coefficient give $r-r'=O(h^4)$. Their normalized states satisfy

```math
 1-|\langle\psi_r|\psi_{r'}\rangle|^2
 =\frac{|r-r'|^2}{(1+|r|^2)(1+|r'|^2)}.
```

For $N$ copies the maximum probability gap of an event is $`\sqrt{1-|\langle\psi_r|\psi_{r'}\rangle|^{2N}}`$, by diagonalizing the difference of the rank-one density matrices on their two-dimensional span and taking its positive eigenspace. This tends to zero for $N=o(h^{-8})$. A fixed error below half the coefficient separation with success probability at least $`1/2+\epsilon`$ for fixed $`\epsilon>0`$ would distinguish the two. Count failures separately when gains are small.

**Extra frame calibration can save shots.** With full endpoint spin tomography, pass one half of a maximally entangled pair through each filter in separate trials. Success gives a pure vector proportional to the entries of $P$ or $Q$. Products of Pauli matrices and identities span the two-qubit observables. Thus at fixed confidence the normalized density matrices are estimated to $O(N^{-1/2})$ from $O(N)$ accepted copies. Divide a column by its diagonal entry corresponding to a matrix element near one before normalization. This recovers the vector up to scalar with the same error. Rescale to determinant one with the square root near identity in smooth aligned frames. Consequently $`\widehat M-M=O(N^{-1/2})`$. Since $M-I=O(h^2)$, expanding $`4\det(\widehat M-I)/h^4`$ gives error

```math
 O\left(h+\frac{1}{h^2\sqrt N}+\frac{1}{h^4 N}\right).
```

So $O(h^{-4})$ accepted copies suffice at fixed precision with this additional access. The invariant pairing protocol makes a different experimental tradeoff. Neither scaling is a bound on all coherent uses of a field.

**Scope.** Learning $G$ makes complex bilinear traces accessible. The algebraic reality tests in Section 4 apply to nondegenerate fields. They leave a square-root prescription, the choice of action and the equations of motion as additional inputs. A controller storing only a Hermitian Gram has already discarded information needed by this experiment. The result adds a possible measurement to the [record model](gaugechannel.md), with no claim that nature provides it or that this construction has priority.

Run **python3 -I -B metric/check_complexloops.py** for the [finite checks](check_complexloops.py) and [results](complexloops_results.txt). The continuum and statistical statements use the arguments above.
