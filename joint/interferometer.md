# Can a detector record the order of two changes?

Imagine sending a particle down two paths. On one path its detector stays still. On the other the detector goes through two cycles, then tries to undo them in the **same** order. If the cycles commute, this works. Otherwise the detector can end up perfectly distinguishable from where it began. Even if nobody reads it, the two paths then lose their interference when counted together.

Below is a designed quantum experiment in the [five-dimensional joint space](README.md). There are two different questions.

* Can the apparatus record which **history** occurred, with exact joint symmetry? Yes, even with a finite number of measurements.
* Can it extract an unknown **input scale** the same way on every trial from an independent reference? The [conservation argument](../paths/README.md) says no. The last section gives a conditional transfer that preserves arbitrary superpositions on success.

## A quantum orientation and a moving measurement

Let $`\mathcal S=M_3\oplus M_2`$, writing the fine basis $`e_1,e_2,e_3`$ first and the coarse basis $`e_4,e_5`$ last. The branch group $G$ acts trivially on this joint sector. Write $`K'=U(3)\times U(2)`$ for the action of the full branch commutant $K$ on it. The two additional $U(1)$ factors act trivially.

Give the apparatus an orientation register in $L^2(K')$ with normalized Haar measure. A rotation $k$ acts by the left shift $`f(R)\mapsto f(k^{-1}R)`$. Start with the normalized constant wavefunction. At step $t$ the controller specifies a rank-two plane $`P_t`$ and uses the orientation-dependent projector $`P_{R,t}=RP_tR^\dagger`$ with $`Q_{R,t}=I-P_{R,t}`$. On a fresh flag bit initialized to zero use the unitary

```math
U_t(R)=Q_{R,t}\otimes I+P_{R,t}\otimes X,
```

where $X$ exchanges the bit values. This acts by multiplication on register wavefunctions. It records the coarse outcome as one. It commutes with the combined rotation since $`P_{kR,t}=k P_{R,t} k^\dagger`$. Extend it by the identity on $`\mathcal S^\perp`$ to preserve all joint branch moves as well. A reference paired with the fine state below rotates by the conjugate action.

These operations can entangle the orientation, the record and the flags. A neutral clock can run the prescribed sequence by the single unitary $`\sum_t |t+1\rangle\langle t|\otimes U_t`$ with cyclic time labels. Both paths use the same clock duration. Its schedule, the planes and the controlled couplings are designed inputs. The orientation has no assumed free kinetic energy. This model makes the apparatus a quantum participant while leaving the origin of its program open.

For a finite experiment the continuous register is convenient but optional. After $m$ steps only functions polynomial in entries of $`R,\bar R`$ of degrees at most $m$ in each are reached. These lie in a finite-dimensional left-invariant span. At each step the specified unitary on inputs of degree at most $m-1$ maps isometrically into the degree-$`m`$ span. It extends there to a commuting unitary by completing the complementary spaces representation by representation. This construction uses a separate programmed step for each clock value.

For an extension with kinetic energy, the [rotor experiment](rotor.md) derives the fastest possible alignment with a moving reference. The [memory calculation](storage.md) shows which superpositions survive when only the rotor remains accessible.

## Two noncommuting cycles

Here we assume access to large motions beyond the local assumption of the [loop calculation](README.md). Keep $`e_5`$ fixed. Move the other coarse unit vector $n$ along three quarter great circles

```math
e_4\longrightarrow e_i\longrightarrow e_j\longrightarrow e_4,
\qquad P=nn^\dagger+e_5 e_5^\dagger.
```

For clarity compute at $R=I$. In the limit of frequent projections, parallel transport in the fine space carries $`e_i`$ to $`e_j`$, $`e_j`$ to $`-e_i`$, and fixes the remaining fine vector. This follows by rotating in each arc plane. The derivative of each transported fine vector points along the instantaneous normal.

Denote the resulting maps by $`R_{ij}`$. With $`A'=R_{12}`$ and $`B'=R_{23}`$, the relative loop with rightmost operation first is

```math
C'=A'B'(A')^{-1}(B')^{-1}=
\begin{pmatrix}0&-1&0\\0&0&1\\-1&0&0\end{pmatrix}.
```

The primes distinguish detector loops from the arithmetic matrices. This matrix satisfies $`\mathrm{tr} C'=0`$ and $(C')^3=I$. These real loops illustrate only some of the available transformations. The full group calculation uses complex variations too.

## What the two paths reveal

Prepare the fine state and an extra conjugate three-level register in the invariant state

```math
|\Phi\rangle=\frac{1}{\sqrt3}\sum_{a=1}^3 |e_a\rangle|\bar e_a\rangle .
```

Let the straight arm act by identity and the other by the commutator on the first register. The orientation rotates $C'$ to $`R_3 C' R_3^\dagger`$. The overlap of the two detector states is $`\mathrm{tr} C'/3=0`$ for every orientation. The straight arm always returns the singlet $`\Phi`$, while the loop arm is orthogonal to it. In the ideal limit both individual three-level registers have density matrix $I/3$ on either arm. The path record lives in their correlations.

For a balanced recombiner, relative phase $`\phi`$ and final apparatus states $`d_0,d_1`$,

```math
p_+(\phi)=\frac12\big[1+\mathrm{Re}(e^{i\phi}\langle d_0|d_1\rangle)\big].
```

Thus this experiment gives $`p_+=1/2`$ at every phase. Commuting **ideal** cycles instead give $C'=I$ and full visibility. Ordinary tagging or phase shifts can also remove fringes. A control that probes the **order** of operations matters. Compare the [calibrated examples](../gauge/README.md) and the [double-slit eraser experiment of Walborn et al.](https://arxiv.org/abs/quant-ph/0106078).

## What survives a finite number of steps?

Take $N$ equally spaced projections per arc, including the endpoint. Keep every flag coherent. For the component with all flags zero, a moving tangent vector acquires a factor $`\cos(\pi/(2N))`$ per step. Write $`d=\cos(\pi/(2N))^N`$. Over one triangle the input $`e_i`$ follows two moving arcs and $`e_j`$ follows one, so the all-zero map $`T_{ij}`$ sends

```math
e_i\mapsto d^2 e_j,\qquad e_j\mapsto -d e_i.
```

It fixes the third fine vector. Traversing a triangle in reverse gives $`T_{ij}^\dagger`$, since the product of projectors is reversed between the same initial and final fine projections. The commutator schedule has all-zero map

```math
M=T_{12}T_{23}T_{12}^\dagger T_{23}^\dagger .
```

It has the same three-cycle support as $C'$ for $N>1$, with attenuated entries. Thus $`\mathrm{tr} M=\mathrm{tr} M^2=0`$. Any nonzero flag already marks the moving arm. When all flags are zero the singlet overlap is still zero. Consequently the single invariant test “all flags zero and the pair in $`\Phi`$” identifies the straight arm perfectly. **No runs are discarded** in the visibility calculation.

| Projections per quarter arc | Moving arm probability of all flags zero | Visibility ignoring the detector |
|---:|---:|---:|
| 2 | 0.01049805 | 0 |
| 8 | 0.31445658 | 0 |
| 64 | 0.85833480 | 0 |
| 1,024 | 0.99041376 | 0 |

At small $N$ many runs carry ordinary flag information. At large $N$ that contribution vanishes, leaving the geometric effect. These are model calculations. [Direct simulation](check_joint.py) multiplies the five-dimensional projectors and checks the formula to $10^{-10}$.

## Three distinguishable joint states

Use the straight, forward commutator and reversed commutator schedules. Give the two moving schedules separate banks of fresh flags, initialized to zero on every run. Only the all-zero components can overlap between distinct schedules. Their inner products are traces of products of $`I,M,M^\dagger`$ divided by three, with the first argument adjointed. All three off-diagonal entries vanish by the two trace identities above. Each complete state has norm one by unitarity, including all the nonzero flags.

Call these full states $`d_j`$, for $j=0,1,2$. Each is invariant under the joint action because every initial register and gate of this history experiment is invariant. Projectors onto them are invariant as well. In the ideal limit the states as functions of the orientation reduce to

```math
d_j(R)=(R_3(C')^jR_3^\dagger\otimes I)|\Phi\rangle .
```

The forward and reverse schedules may require access to the orientation to distinguish. The states are mutually orthogonal **including** that register. A controlled shift into a neutral memory can record the history. If one retains coherent control of the detector, undoing the full gate sequence conditionally on the arm can erase the mark before recombination. This requires the unitary inverse on the same flags. Merely traversing the geometric path backwards with fresh flags is a different operation.

## Connecting an actual ABC input to these histories

Let $`x_0,x_1,x_2`$ be the three orthogonal record kets above a known incoming direction. A neutral three-level register can carry their amplitudes to the history device. The price is an oriented preparation and an inconclusive outcome.

Prepare a separate conjugate record and a neutral register $T$ in

```math
|p\rangle=\frac{1}{\sqrt3}\sum_{s=0}^2|\bar x_s\rangle|s\rangle_T .
```

On the input and conjugate record test for the normalized maximally entangled state $`\Omega=\sum_{a=1}^{168}|a,\bar a\rangle/\sqrt{168}`$. This test commutes with $`u\otimes\bar u`$ for every unitary $u$, hence with both simultaneous symmetries. The program itself supplies the calibration. For any normalized superposition in this direction,

```math
(\langle\Omega|\otimes I)
\left[\left(\sum_s c_s|x_s\rangle\right)\otimes|p\rangle\right]
=\frac{1}{\sqrt{504}}\sum_s c_s|s\rangle_T.
```

This is a single accepted entangled outcome in the spirit of [quantum teleportation](https://doi.org/10.1103/PhysRevLett.70.1895). The success probability is $1/504$ independently of the amplitudes. The complementary outcome also preserves inner products after normalization on this input subspace, since its squared map is $(503/504)I$ there. It does not deliver a readable history.

On success, control the three schedules by $T$. The output is $`\sum_s c_s|s\rangle_T d_s`$. Coherently subtract $s$ from $T$ controlled by the invariant orthogonal projectors onto $`d_s`$, acting trivially on their complement. This leaves $T$ blank and transfers the superposition to $`\sum_s c_s d_s`$. The transformation preserves relative phases up to the point where a history is actually read.

This construction transfers a quantum state probabilistically. The simpler [comparison measurement](../reference/README.md) succeeds with probability $1/8$ when only the classical scale is wanted. Neither rate is claimed optimal. There is no deterministic extraction of an absolute label from an unchanged input and a symmetric blank.
