# What does a moving detector force?

**Result.** Joint rotations let a detector read relative labels. An independently chosen frame at each location requires a transport rule if amplitudes at different locations are compared. A transport constructed solely from complete endpoint frames has trivial loops. Preserving every calibrated three-way label allows only commuting loops on that three-dimensional factor. An enlarged, adiabatic detector can produce noncommuting geometric transport while a separate memory retains the input label. There is still no identified force law for the transport.

The [joint detector study](../joint/README.md) uses the two repeated coarse modes alongside these three fine modes. It gives a second construction with a common determinant constraint and a test against independent gauge fields.

## Which three labels?

For the ABC record, choose an oriented pair of columns $`(b_\ell,c_\ell)`$ of determinant one at each of the eight lines $`\ell`$ modulo seven. Write a representative as $`x=a(b_\ell+7t c_\ell)`$ modulo 49. Here $t$ runs through the seven fine directions and $`s=a^2\bmod7`$ through the three scales $1,2,4$. A branch $g$ of determinant $`\epsilon=\pm1`$ takes the first column to $`d(b_{\ell'}+7\beta c_{\ell'})`$. The determinant fixes its action on the other column modulo seven. Therefore

```math
t'=\beta+\epsilon d^{-2}t,\qquad s'=d^2s,\qquad q'=\epsilon d^2q \pmod 7,
```

where $q$ is the Fourier frequency of $t$. The phase from the shift $`\beta`$ is independent of $s$. At $`q\ne0`$ the class $`j=\{\pm q/s\}`$ is invariant. Equivalently, the 144 fine modes have indices $`(\ell,q)`$ with 48 possibilities, and $j$ with three possibilities. The ABC action is identical on all three copies.

At **known nonzero** $q$ these classes distinguish the three scales. The symmetric one-step probe acts by the distinct values $`\cos(2\pi j/7)`$, since the two jumps in $t$ are $`\pm1/s`$. This gives an explicit calibrated basis of the three-copy space. At $q=0$ this particular readout is blind. An arbitrary record localized in $t$ is a superposition of all frequencies. The basis readout discussed below makes no promise of a perfect scale measurement on such a record.

## Rotating together, then comparing across space

Suppress the common 48-dimensional factor. At location $i$, use an orthonormal detector frame $`F_i\in U(3)`$ and state $`\psi_i`$. The local components $`F_i^\dagger\psi_i`$ are invariant under $`(\psi_i,F_i)\mapsto(g_i\psi_i,g_i F_i)`$. For example, with $D$ the diagonal matrix of the three probe values, $`D_i=F_i D F_i^\dagger`$ gives an invariant expectation $`\psi_i^\dagger D_i\psi_i`$. The calibrated outcome probabilities are the squared component magnitudes. This treats $`F_i`$ as a complete control frame. Physical preparation of a finite quantum reference requires additional analysis.

A transport $`L_{ij}`$ from $j$ to $i$ allows a coupling $`\|\psi_i-L_{ij}\psi_j\|^2`$. Its covariance for arbitrary inputs requires

```math
L_{ij}\longmapsto g_i L_{ij} g_j^\dagger .
```

Independent local transformations are a new assumption. One simultaneous global rotation would already permit ordinary couplings without local links.

**Complete frames.** If $`L_{ij}=f(F_i,F_j)`$ is built only from the endpoint frames, apply $`g_i=F_i^\dagger,g_j=F_j^\dagger`$. Covariance gives $`L_{ij}=F_i f(I,I)F_j^\dagger`$. Requiring identity transport between equal frames gives $`L_{ij}=F_iF_j^\dagger`$. Every product around a loop telescopes to identity, even for changing frames. An extra matrix assigned to each edge would be independent data.

**Only the observables.** The pair $`(D_i,D_j)`$ by itself cannot determine a covariant unitary link. A change of phase in one eigendirection at $i$ fixes both observables. It would have to fix the output link by left multiplication, impossible for an invertible link. A link or additional reference can supply missing information.

**Preserving the labels.** Allow arbitrary unitary links on this factor. If transporting any definite outcome returns that same calibrated outcome at the destination with certainty, then

```math
L_{ij}D_j=D_iL_{ij}\quad\Longrightarrow\quad
F_i^\dagger L_{ij}F_j \in U(1)^3 .
```

The implication follows from the three distinct eigenvalues. All loops at the same base point commute. This still permits phase shifts and Abelian curvature. Allowing permutations of labels adds discrete relabelings. Degenerate eigenspaces or a larger apparatus can support other rotations. This statement applies to transport on the multiplicity factor, leaving the 48 common components untouched.

## A quantitative test

For loops $U,V$ at the same point, define the mean probability of reading the wrong final system label, given equally probable definite inputs, by

```math
e(U)=\frac{1}{3}\sum_{a\ne b}|U_{ab}|^2.
```

Write $`D_U,D_V`$ for their diagonal parts in the common calibration. These are commuting contractions. Expanding $`[U,V]=[U-D_U,V]+[D_U,V-D_V]`$ and bounding the Frobenius norm gives

```math
\|UV-VU\|_F\le2\sqrt3\big(\sqrt{e(U)}+\sqrt{e(V)}\big),
\qquad \max(e(U),e(V))\ge\frac{\|UV-VU\|_F^2}{48}.
```

This holds in every common calibration. It concerns recovering the label **from the transported system in that calibration**, without undoing the known transport. A memory written earlier can keep a perfect record.

## A working geometric counterpoint

Add one auxiliary level per common component, so that $`\mathbb C^3`$ becomes $`\mathbb C^4`$. This costs 48 extra amplitudes if replicated across the full fine sector. Choose a slowly varying unit column $n$ with Hamiltonian $`H(n)=\Delta n n^\dagger`$ for a fixed positive gap $`\Delta`$. Its three-dimensional zero-energy space has projector $`P=I-nn^\dagger`$. The initial choice $`n=e_4`$ gives the original three-copy space. This is a proposed Hamiltonian and control path. The ABC matrices do not supply them.

Following the projected derivative $`P\,d`$ in this space gives a [Wilczek–Zee geometric connection](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.52.2111). For a local orthonormal frame $E$ of the zero-energy space the connection is $`E^\dagger dE`$. At $`n=e_4`$, differentiating $P$ gives the curvature on horizontal tangent vectors $`X,Y\in\mathbb C^3`$,

```math
P[dP_X,dP_Y]P=XY^\dagger-YX^\dagger .
```

These matrices span $`\mathfrak u(3)`$ over the reals, by taking coordinate vectors and their imaginary multiples. The connection is fixed by the changing subspace. Its frame freedom is internal to that subspace.

Use quarter great-circle arcs through real orthogonal vectors. Along each arc the plane rotation carrying its initial normal to its final normal transports the orthogonal space in parallel, since the derivative of a transported tangent vector is purely normal. The loops

```math
e_4\to e_1\to e_2\to e_4,\qquad
e_4\to e_2\to e_3\to e_4
```

give quarter rotations $`R_{12}`$ and $`R_{23}`$. The squared norm of their commutator difference is 6. In any common calibration at least one loop therefore incurs mean error **at least 1/8**. Replacing $`e_2`$ in the first loop by $`(3e_2+4e_3)/5`$ gives genuine mixing with probabilities $(0,9/25,16/25)$ on the first input. The tilt is an illustrative control. The calculation is exact for geometric parallel transport. Physical evolution approaches it in the adiabatic limit.

To preserve an earlier label, use a separate pointer initialized at zero with a controlled modular shift $`|j,0\rangle\mapsto|j,j\rangle`$ in the calibrated basis. This extends to a unitary and acts identically on the 48 common components. A subsequent loop acting only on the system leaves that memory intact. For superposed inputs, ignoring the pointer removes coherence between the recorded alternatives.

## Two paths and the missing field law

For balanced coherent paths applying $U$ and $V$ to the same normalized internal state, the interference visibility after ignoring that state is $`|\langle\psi|U^\dagger V|\psi\rangle|`$. Even the diagonal relative loop $`\mathrm{diag}(-1,-1,1)`$ gives zero visibility on $`(e_1+e_3)/\sqrt2`$ while preserving every definite label. Loss of fringes alone cannot diagnose non-Abelian curvature. See [Sjöqvist et al. on unitary interferometry](https://arxiv.org/abs/quant-ph/0005072).

A local field theory could give independent links their own [Wilson lattice action](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.10.2445), for instance $`\kappa\sum_\square(3-\mathrm{Re}\mathrm{tr} L_\square)`$. Local covariance permits this term with different coefficients or no such term. The arithmetic model has no specified spacetime lattice, kinetic term, propagation law or measured coupling. A moving reference supplies relational observables. Projecting a designed dynamics supplies geometric transport. Neither step alone selects a dynamical Yang–Mills theory.

Run **python3 check_gauge.py** in this folder. It verifies all 504 arithmetic updates, the Fourier labels, a pure-frame loop, a phase-only interference example, the two geometric loops, tilted mixing and separate pointer retention in exact arithmetic. See [expected results](results.txt).
