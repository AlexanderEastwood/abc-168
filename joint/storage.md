# What can be recovered if part of the detector is lost?

Take the three-level system, its idle conjugate partner and the moving quantum reference from the [alignment test](rotor.md). The full invariant sector holds nine complex amplitudes. The laboratory pair can read only one binary distinction. Remarkably, **the reference alone can retain an arbitrary eight-dimensional quantum state**, including all its relative phases. We give the exact limit and a set of three control settings that suffice to manipulate the full nine-dimensional sector.

The nine amplitudes describe **joint invariant states**. We do not assume the ability to copy an unknown input, transfer an absolute scale for free, or measure a direction in the absence of a reference. The earlier [conservation obstruction](../paths/README.md) still applies.

## 1. The two output channels

Write $`s=I_3/\sqrt3`$, $`P=|s\rangle\langle s|`$ and $Q=I-P$ on the nine-dimensional matrix space with the Frobenius inner product. Encode $X$ by $`(JX)(R)=RXR^\dagger`$. The pair transforms as a singlet plus the eight-dimensional traceless representation. The latter is irreducible since any invariant complex subspace is an ideal after differentiation and complexification, and $`\mathfrak{sl}_3(\mathbb C)`$ is simple.

Tracing out the rotor averages over conjugations. By Schur's lemma the laboratory pair receives the channel

```math
\mathcal T(\rho)=\mathrm{tr}(P\rho)P+\mathrm{tr}(Q\rho)\frac{Q}{8}.
```

One can check the complementary channel without reconstructing wavefunctions. Choose an orthonormal basis $`f_1,\ldots,f_8`$ of the traceless space. The rotor coefficients of the encoding can be taken as one normalized constant $`|0\rangle`$ and 64 orthonormal states $`|a,b\rangle`$,

```math
Js=s\otimes|0\rangle,\qquad
Jf_b=\frac{1}{\sqrt8}\sum_{a=1}^8 f_a\otimes|a,b\rangle .
```

Indeed, $`\langle R|a,b\rangle=\sqrt8\langle f_a,R f_b R^\dagger\rangle`$ have exactly these orthogonality relations by averaging the matrix units $`|f_b\rangle\langle f_c|`$ under conjugation on the traceless space. Their mean vanishes. Thus the rotor receives

```math
\mathcal T^c(\rho)=\mathrm{tr}(P\rho)|0\rangle\langle0|\ \oplus\
\left(\frac{I_8}{8}\otimes Q\rho Q\right)
```

in the indicated basis. The left symmetry acts on the first eight-dimensional factor. The second is an invariant multiplicity register. A common rotation does not change its contents.

| What remains accessible | Largest exactly recoverable subspace dimension | Reason |
|---|---:|---|
| The whole apparatus | 9 | The encoding is an isometry. |
| Rotor and either member of the pair | 9 | The lost member receives the same state for every input. |
| Rotor alone | 8 | The entire traceless sector survives. Coherence between sectors is lost. |
| Pair alone | 1 | The pair receives only the binary sector statistics. |
| Either member alone | 1 | Its output is always $`I_3/3`$. |

Recovery here allows general joint decoding on the stated registers. For the nine-dimensional recovery, let $`K_j`$ be the maps obtained by projecting the lost member onto basis vector $j$. The lost channel is constant by symmetry and irreducibility. Polarization gives $`K_i^\dagger K_j=\delta_{ij} I/3`$. Hence $`\sqrt3 K_j`$ are isometries with mutually orthogonal ranges. Undo each on its range and discard the range label. An invariant decoder to a neutral register can also be obtained by averaging over the joint symmetry since the retained encoded states are invariant.

For rotor-only recovery on a subspace of dimension at least two, the pair must receive a constant output. To see necessity, a successful decoder lifted to an isometry would return every pure logical ket unchanged, tensored with an environment state. Linearity on superpositions forces that environment state to be the same. On the code the compression of $P$ must therefore be scalar. It has rank at most one and must vanish. The code lies in the traceless sector. Sufficiency follows by discarding the first factor of the displayed rotor output. The pair channel itself measures a binary outcome and prepares a state, so it cannot preserve entanglement with an outside reference on any nontrivial code.

In particular the forward and reverse ideal [commutator histories](interferometer.md) are orthogonal traceless matrices after normalization. **The rotor alone preserves any superposition of those two histories.** The straight history belongs to the singlet. Losing the pair destroys the relative phase between straight and moving histories. Even a joint measurement of the two three-level registers alone gives no information about the stored qubit.

These are concrete uses of the private and correctable channel relation of [Kretschmann, Kribs and Spekkens, Theorem 5](https://arxiv.org/pdf/0711.3438#page=3). The role of multiplicity spaces is reviewed by [Bartlett, Rudolph and Spekkens](https://arxiv.org/abs/quant-ph/0610030).

## 2. Exactly how large a rotor is needed?

For this full pair channel a pure isometric realization needs **at least 65 discarded levels**. Feed half of a maximally entangled nine-level pair into $`\mathcal T`$. The resulting density matrix has an orthogonal rank-one block and a rank-64 block, directly from the formula for $`\mathcal T`$. A purification needs at least their total rank. The constant and 64 matrix coefficients above achieve it. This bound counts all discarded workspace. Reproducing just a fringe probability or using a pre-mixed device is a different requirement.

There is also a finite realization that never touches the idle partner during control. Write $`\mathcal R_{65}`$ for the span of those coefficient functions. On the active triplet and this rotor define the embedding from a triplet $a$ and a logical matrix $X$ by

```math
W(a\otimes X)(R)=\sqrt3\, RXR^\dagger a .
```

This is an isometry since the average of $`R X^\dagger Y R^\dagger`$ equals $`\mathrm{tr}(X^\dagger Y)I_3/3`$. A joint rotation carries $a$ to $ka$ and fixes the logical argument. Applying $W$ with $a$ one half of the initially entangled pair gives exactly $JX$.

On this range the physical rotor drift and body controls implement $`I_3\otimes H_0`$ and $`I_3\otimes L_V`$, with $`L_V X=VX`$. This follows by direct action on the formula for $W$. Use the kinetic gap on all 64 excited coefficients. Extend each control Hamiltonian by zero on the orthogonal complement of the range, or each control unitary by identity. The extension commutes with the symmetry. It implements the required experiment exactly. Truncating multiplication by $`RVR^\dagger`$ on arbitrary rotor wavefunctions would need a separate justification.

## 3. Where does the original entanglement go?

A particularly simple operation makes the answer exact. Start with the singlet pair and the constant rotor. Apply just **one sign pulse** from the [alignment experiment](rotor.md), with no wait. Write $A$ for the active triplet, $B$ for the idle partner and $R$ for the rotor register in this section.

The resulting logical matrix is $`X=(2E-I_3)/\sqrt3`$, with $E$ a rank-one projector. Its scalar weight is $`|\langle s,X\rangle|^2=1/9`$. The pair channel gives $`\rho_{AB}=I_9/9`$. The two members have lost **all** their original correlations. Yet the full evolution used only a local operation on the side containing $A$ and $R$.

Indeed write $`JX=\sum_{ij}|i,\bar j\rangle\otimes r_{ij}/3`$. The nine $`r_{ij}`$ are orthonormal because the pair marginal is $`I_9/9`$. Identifying $`r_{ij}`$ with $`|\bar i\rangle_{R_1}|j\rangle_{R_2}`$ on their span gives

```math
JX=|\Phi\rangle_{A R_1}\otimes|\Phi\rangle_{B R_2}.
```

The two factors are subsystems of the populated nine-dimensional rotor space. The identification respects symmetry because invariance makes the rotor Schmidt vectors transform by the conjugate pair representation. The original entanglement with $B$ now goes entirely to $`R_2`$. The pulse also created a new pair on the active side. By linearity the same pulse on an arbitrary incoming triplet and blank rotor transfers that triplet to $`R_2`$ while leaving $`A R_1`$ in the fixed entangled state. This is an explicit example of [Braunstein and Pati's no-hiding result](https://arxiv.org/abs/gr-qc/0603046). Only a **fixed** logical matrix is under consideration here. The 65-level minimum above concerns the whole nine-dimensional input channel.

### An entanglement check with two probabilities

A large alignment count by itself can be faked by a reset. Here is a different test using trusted joint measurements on $A R$. Use the finite realization above, let $w$ be the probability of finding the rotor outside its constant mode, and let $m$ be the probability of the joint projector onto

```math
\mathcal M=W(\mathbb C^3\otimes Q\mathbb C^9).
```

Both projectors commute with the simultaneous rotations. **Every separable state of the active system and rotor satisfies**

```math
m\le \frac38 w .
```

To prove this, every unit vector in $`\mathcal M`$ has the form

```math
\sqrt{\frac38}\sum_{a,b=1}^8 f_a x_b\otimes |a,b\rangle,\qquad
\sum_b\|x_b\|^2=1,
```

with the $`f_a`$ regarded as matrices. Its first marginal is

```math
\frac38\left(I_3-\frac{\sigma}{3}\right),\qquad
\sigma=\sum_b x_b x_b^\dagger,
```

by completing the traceless matrix basis with $s$. The largest eigenvalue is at most $3/8$, attained for rank-one $`\sigma`$. This bounds the squared overlap with every normalized product vector. Conversely a product of leading Schmidt vectors realizes that maximum. A product state's projection probability onto $`\mathcal M`$ is its greatest squared overlap with a unit vector in that space. Its constant rotor component contributes nothing, leaving the additional factor $w$. Convexity proves the bound for mixtures.

For the ideal pulse $m=w=8/9$. Even a mixture with an arbitrary state of weight $`\epsilon`$ still violates the bound for $`\epsilon<40/67`$, since $m-3w/8$ starts at $5/9$ and is at worst $-3/8$ on the contaminant. This is a bound on state mixtures with calibrated projectors. It does not cover misidentified projectors or a faulty readout.

### Entanglement throughout a pure protocol

For any normalized logical $X$, put $`q=\|QX\|^2`$. After losing $B$, the state on $A R$ is $`W(I_3/3\otimes |X\rangle\langle X|)W^\dagger`$. Every pure ket in its support is $`W(a\otimes X)`$ for some unit $a$. The constant and excited coefficients are orthogonal on the rotor. The first marginal on such a ket is therefore

```math
(1-q)aa^\dagger+\frac{3q}{8}(I_3-aa^\dagger/3).
```

All pure decompositions have the same component entropies. The [entanglement of formation](https://arxiv.org/abs/quant-ph/9604024) is exactly the base-two entropy of $(1-3q/4,3q/8,3q/8)$. It starts at zero, reaches $`\log_2 3`$ at the sign pulse and equals $1.5$ bits at perfect rank-one alignment. The ordinary laboratory marginal of $A$ remains maximally mixed at every step.

## 4. Three fixed directions give full control

**Control theorem.** Keep the kinetic term on. In units of its gap, allow the following Hamiltonians for arbitrary nonnegative durations,

```math
H_0=I-P,\qquad H_n=H_0+\frac23 L_{B_n},\qquad
B_n=I_3-|n\rangle\langle n|.
```

The three available unit vectors are

```math
e_1,\qquad (e_1-e_2)/\sqrt2,\qquad (e_2-e_3)/\sqrt2 .
```

These are internal axes supplied by the controls. All Hamiltonians respect joint symmetry. The reachable group on the invariant sector is exactly $U(9)$. In particular one can rotate any **known code subspace** of dimension at most eight into the rotor-protected sector, without knowing the state inside it. No two fixed directions suffice in this family, even with adjustable strengths.

**Finite switching and inverses.** Set $`B=L_{B_n}`$. It is a rank-six orthogonal projector and $`\langle s,Bs\rangle=2/3`$. On the two-dimensional space spanned by $s,Bs$, the Hamiltonian $`H_n`$ has trace $5/3$ and determinant $4/9$, giving eigenvalues $1/3,4/3$. On its complement the energies are $1$ and $5/3$. Thus $`6\pi`$ is a common period with $`H_0`$. Any negative duration can be replaced by a nonnegative one on this sector.

**The Lie algebra.** Let $`\mathfrak l`$ be generated by the skew-Hermitian Hamiltonians. Subtraction gives $`i L_{B_n}`$. Its exponential at angle $`\pi`$ acts by left multiplication with $`2|n\rangle\langle n|-I_3`$. The three resulting matrices are the diagonal half-turn about $`e_1`$ and the negatives of the two adjacent swaps. They generate all 24 signed permutation matrices $g$ of determinant one. The permutations cover $`S_3`$ and conjugating the half-turn gives every even sign flip.

The algebra is stable under conjugation by exponentials of its elements, by the commutator series. It therefore contains $`i(I-P_g)`$, where $`P_g`$ projects onto the unit vector $`g/\sqrt3`$ in matrix space. Summing over the signed permutations gives

```math
\sum_g P_g=\frac{24}{9}I .
```

To verify the sum, each entry of $g$ is nonzero in eight matrices. Distinct entries have zero cross sum by incompatible positions or cancellation under the even row signs. It follows that $iI$ and then every $`iP_g`$ belong to $`\mathfrak l`$. These vectors span all nine dimensions, and their nonorthogonality graph is connected. Multiplication by each of the three generators gives an edge since each generator has trace $-1$.

Here is the relevant elementary control argument. Start with one vector and the full skew-Hermitian algebra on its line. Follow a connected ordering of the graph. A vector already in the current span adds nothing. Otherwise write it as $a u+b v$ with $u$ a unit vector in the span, $v$ a unit vector perpendicular to it and $a,b>0$. Commuting its imaginary projector once and twice with $`iP_u`$ gives both off-diagonal generators on the $u,v$ plane. Their bracket supplies $`i(P_u-P_v)`$. Conjugating by unitaries of the old span gives all couplings to $v$. Induction proves $`\mathfrak l=\mathfrak u(9)`$.

**Exact words.** This Lie algebra yields more than a density claim. Take the real span of the four original generators conjugated by all reachable words. It is invariant under conjugation by their flows, hence under brackets with the generators by differentiation. It contains the whole generated Lie algebra. Choose 81 independent such conjugates. The product of their flows has onto differential at zero and consists of reachable words because inverses exist. Thus the group contains a neighborhood of identity and equals connected $U(9)$. This is an existence argument with no efficient synthesis bound. For related use of rank-one controls see [Godsil and Severini](https://arxiv.org/abs/0910.5397).

**Lower bound.** With one or two axes let $A$ be their nonzero proper span in $`\mathbb C^3`$. Every available Hamiltonian preserves the subspace of matrices block diagonal for $`A\oplus A^\perp`$. The drift preserves it because the identity is block diagonal. This excludes full control. When the rotor gap is zero, only left operations remain, which preserve all singular values.

The controls used for this theorem differ from the unrestricted fast controls in the [speed limit](rotor.md). Neither the kinetic gap nor these settings are implied by the arithmetic. The exact [checks](check_storage.py) cover the channel, coefficient count, signed rotations, spectra and Lie rank. See [output](storage_results.txt).
