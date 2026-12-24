# A finite moving reference for the 168-state probe

**Result.** A 20-level apparatus with an invariant joint Hamiltonian executes the original coherent signed jump with probability $1/9$ on every input. Its success flag is invariant. A calibrated direction detector can read the entire scale on success. A larger apparatus can also make the final readout invariant, with a lower conclusive probability. Perfect deterministic discrimination with an independent finite reference and invariant pointer is impossible.

The law can have the full symmetry while the prepared reference carries an orientation. The [two-path study](../paths/README.md) gives an explicit generator for the obstruction. The [loop experiment](../joint/interferometer.md) illustrates which histories can be recorded perfectly. We specify the coupling and the reference explicitly. Neither is forced by the three matrices.

## Two limits

Write $G$ for the finite branch group. The [branch commutant](../symmetry/README.md) acts on the complex record space by

```math
K\simeq U(1)^2\times U(2)\times U(3),\quad
H=H_{\rm old}\oplus (V\otimes M),\quad
\dim H_{\rm old}=24,\quad\dim V=48,\quad\dim M=3.
```

Here $G$ acts irreducibly on $V$ and the last factor of $K$ acts on $M$. Let the input be one of the basis kets $`|x_s\rangle`$ at a known incoming direction and unknown scale $s$. The apparatus starts in a state independent of $s$. Its internal symmetry action is $R(k)$ for $`k\in K`$. An invariant interaction followed by a symmetry-neutral pointer gives measurement effects commuting with $`k\otimes R(k)`$.

**No reference orientation.** If the apparatus state is invariant as well, every scale gives identical statistics. Indeed scaling the underlying pair by 2 (equivalently, the triple by 4 modulo 7) defines a permutation $`L\in K`$ cycling the three scale labels at fixed direction.

**Oriented finite reference.** Even then, an invariant pointer cannot read the input scale without error on every trial. For a pure reference $`|r\rangle`$, perfect discrimination would require orthogonality between inputs of different labels, including all their joint rotations. Thus for $`s\ne t`$,

```math
\langle x_s|k|x_t\rangle\,\langle r|R(k)|r\rangle=0\quad\text{for all }k\in K.
```

The second factor is nonzero near the identity for continuous actions. Choose a Hermitian logarithm of $L$ or $L^2$ in the commutant so its exponential carries $`x_t`$ to $`x_s`$. The first factor along that one-parameter path is analytic, equals one at the end, and therefore cannot vanish on a neighborhood of the start. A mixed reference follows by purification.

There is a related limit for the coherent gate below. A deterministic implementation would implement $`W_k=(k\otimes I)Wk^\dagger`$ on rotated programs. For two nonorthogonal pure programs, unitarity requires $`W^\dagger W_k`$ scalar. This follows by comparing inner products, since a pure isometry leaves the discarded environment independent of the input. On the old space the isometries agree, forcing that scalar to be one. Thus $`W_k=W`$, which fails for arbitrarily small rotations mixing distinct fine eigenphases. See [Nielsen and Chuang](https://arxiv.org/abs/quant-ph/9703032) and [Marvian and Spekkens](https://arxiv.org/abs/1212.3378) for related programming and conservation-law limits.

## Compressing the jump to three levels

Let $S$ be the positive [elementary hop](../probes/README.md) of step class one. Its inverse is the negative hop. On a sign register $B$ the desired isometry is

```math
W|\psi\rangle=\frac{S|\psi\rangle|+\rangle+S^{-1}|\psi\rangle|-\rangle}{\sqrt2}.
```

A branch $g$ conjugates $S$ to $`S^{\det g}`$, and determinant-negative branches exchange the two signs. All of $K$ acts trivially on $B$. The 24 seven-cycles of $S$ have constants $`H_{\rm old}`$ and nonconstant Fourier modes $`V\otimes M`$. Put $`\zeta=\exp(2\pi i/7)`$. Group the nonconstant eigenphases into pairs $`\zeta^{\pm j}`$ for $j=1,2,4$. Each pair spans one 48-dimensional copy of $V$, since the cosine average commutes with $G$ and has three distinct fine eigenvalues.

On the fine sector let $J$ equal $+1$ on the exponents $1,2,4$ and $-1$ on their negatives. It is block diagonal across the three copies. It satisfies $`gJg^{-1}=(\det g)J`$. Also $LSL^{-1}=S^4$, so $L$ cyclically permutes the copies and commutes with $J$. Since $L$ acts only on $M$, it transports the copies by scalar multiples of the identity on $V$ in an intertwining basis. The three blocks of $J$ therefore agree. Write $`J=J_V\otimes I_M`$ and let $`Q_\pm`$ be the eigenspace projectors of $`J_V`$. In the ordered multiplicity basis,

```math
D=\mathrm{diag}(\zeta,\zeta^2,\zeta^4),\qquad
S|_{\rm fine}=Q_+\otimes D+Q_-\otimes D^\dagger.
```

The $`Q_\pm`$ exchange under determinant reversal. The old action of $S$ is the identity.

## The actuator and its Hamiltonian

Use an 18-dimensional program sector $`P=M\otimes\overline M\otimes\mathbb C^2`$ and the two-dimensional sign sector $B$ in a **direct sum**. On $P$, $K$ acts as $`u\otimes\bar u\otimes I`$, with $u$ its $U(3)$ component. The branches act trivially on $P$. Write $`|T\rangle\rangle=\sum T_{ij}|i\rangle|\bar j\rangle`$. Prepare

```math
|p\rangle=(|D\rangle\rangle|0\rangle+|D^\dagger\rangle\rangle|1\rangle)/\sqrt6 .
```

This orientation resource transforms by conjugating both matrices. Define $`A:H\otimes P\to H\otimes B`$ by two rules.

- **Fine sector.** Contract the incoming $M$ and the program's $`\overline M`$ with $`\langle\langle I|/\sqrt3`$, retaining $V$ and the program's output $M$. For $`Q_+`$ send the tags $0,1$ respectively to $+,-$. For $`Q_-`$ reverse the assignment. Contracting a matrix $T$ gives $`T|\psi_M\rangle/\sqrt3`$. The normalized program therefore gives the two signed coefficients $`1/\sqrt{18}`$.
- **Old sector.** Write $`\tau=\mathrm{tr}D`$. The six ordered nonzero differences of $1,2,4$ exhaust the nonzero residues modulo seven, giving $`|\tau|^2=3+\sum_{j=1}^6\zeta^j=2`$. Contract the program against the unit ket $`|b\rangle=\tau |I\rangle\rangle|0\rangle/\sqrt6`$ via its adjoint, retaining the data and emitting $`(|+\rangle+|-\rangle)/\sqrt2`$. The overlap $`\langle b|p\rangle=1/3`$ matches the fine amplitude.

Thus $`A(|\psi\rangle|p\rangle)=W|\psi\rangle/3`$. The contraction is invariant under joint rotations. The sign rule compensates for the exchange of $`Q_\pm`$ under a determinant-negative move. Hence $A$ intertwines both group actions. Its fine rows are orthonormal and its old part is a normalized contraction with a fixed sign superposition. It is a partial isometry.

On $`H\otimes(P\oplus B)`$ take an added coupling $`\gamma>0`$ and the Hermitian Hamiltonian

```math
H_{\rm int}=i\hbar\gamma
\begin{pmatrix}0&-A^\dagger\\ A&0\end{pmatrix}.
```

It commutes with both joint actions. At $`t=\pi/(2\gamma)`$ the off-diagonal block carrying the input to $B$ is exactly $A$, by the partial isometry property. Measuring whether the apparatus occupies $B$ heralds the jump with probability $1/9$ for every input including coherent superpositions.

**What survives a failed hop?** Put $`V_p|\psi\rangle=|\psi\rangle|p\rangle`$. The unnormalized failure map is $`F=(I-A^\dagger A)V_p`$. Since $`A^\dagger A`$ is a projector and $`AV_p=W/3`$, we get $`F^\dagger F=8I/9`$. Thus *both* normalized outcomes preserve every inner product on the joint output before the direction measurement. The input may be entangled with the apparatus after a failure. Recovery may need access to its orientation, and a fresh trial needs a new preparation.

This is an application of [probabilistic programmable processors](https://arxiv.org/abs/quant-ph/0106088). The apparatus size and success probabilities are constructive bounds, with no optimality claim.

## Including the final readout

**With a calibrated direction detector**, observing the output direction of $`W|x_s\rangle`$ determines $s$ from the three disjoint pairs of directions. Those laboratory direction projectors need not commute with $K$. A uniform input yields $`\log_2 3`$ bits on success or $`(\log_2 3)/9`$ bits per trial if failures are discarded as erasures.

**With an invariant final pointer**, add a finite second reference. For a known incoming direction choose a candidate label uniformly. Each incorrect label has two possible outgoing directions. For the four excluded directions take the full three-dimensional scale space over each. Their direct sum $U$ has dimension 12. Prepare a normalized exterior product of an orthonormal basis of $U$ in twelve reference slots. Test the output data and these slots with the total antisymmetrizer on thirteen slots, ignoring the sign.

For a unit output ket $`|v\rangle`$ the pass probability is $`\|(I-\Pi_U)v\|^2/13`$. This follows by expanding the normalized wedge along the data slot. The formula extends linearly to mixed states. Wrong candidates never pass, and the correct one passes with probability $1/13$. The test commutes with every common unitary on the slots. Its reference rotates with the experiment. A controlled flip of a neutral flag on the antisymmetric subspace implements the test unitarily. Thus the combined unambiguous success probability is $`1/(9\cdot3\cdot13)=1/351`$. The extra reference is separate from the 20-level actuator. Neither device derives its prepared orientation from a symmetric vacuum.

## A cheaper comparison when the hop is unnecessary

Three ordered calibration kets, one per possible input, can be compared directly against the data in slot zero. Let $`A_j`$ antisymmetrize the three slots other than $j$, and $`A_{\rm all}`$ antisymmetrize all four. Use the effects

```math
E_j=\tfrac34(A_j-A_{\rm all})\quad(j=1,2,3),\qquad
E_?=I-\sum_{j=1}^3 E_j .
```

All are invariant under common unitaries. Each difference is a projector. The sum with all four indices including zero, times $3/4$, is itself a projector. The code verifies this identity by multiplying the exact 24 permutation coefficients. Omitting index zero therefore leaves a sum at most the identity. Wrong candidates have a repeated ket among the three antisymmetrized slots. The correct triple is orthogonal and has squared antisymmetric weight $1/6$. The fourfold projection always vanishes. Success is exactly $1/8$ with no false positives. The isometry $`\sum_j\sqrt{E_j}\otimes |j\rangle`$ including the inconclusive outcome has an invariant unitary extension by completing each multiplicity block. This compares the inputs directly and does not reproduce the directional hop. The construction draws on [Zhang and Ying](https://arxiv.org/abs/quant-ph/0606189).

## Reproduction

Run `python3 check_reference.py` in this directory. The [checks](results.txt) use the actual permutations on 168 record labels, exact rational arithmetic in the permutation algebra for the comparison, and complex arithmetic with tolerance $10^{-11}$ for the compressed actuator including a rotated program. No third-party modules are needed.
