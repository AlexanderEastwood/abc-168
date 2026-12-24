# Two paths, a moving detector and a conservation law

**The double-slit connection is precise under a quantum preparation.** Take two possible scales at the same direction and let them play the roles of two paths. If the detector can tell the paths apart perfectly while leaving each path state intact, the system alone loses its interference. The phase remains in the joint state. The original stochastic triangle walk has no amplitudes or phase, so the quantum preparation, interaction and recombiner are additional assumptions.

There is also a distinct symmetry issue. A detector can move together with all three arithmetic branches. Requiring exact covariance under the continuous rotations of the three fine components is stronger. In that case a repeatable readout of the original scales faces an additive conservation law.

For constructive ways around these limits, see [a finite calibrated reference](../reference/README.md) and [an invariant record of two loop histories](../joint/interferometer.md).

## An explicit coherent detector

A system basis state $x$ records a triangle modulo 7 and a direction modulo 49. At a fixed direction there are three scales. For a representative column $v$ choose $w$ with $`\det(v,w)=1`$ modulo 49. Define the two direction labels

```math
d_\pm(x)=[v\pm 7w]\bmod 49.
```

A new detector has an orthonormal basis of 56 directions and one blank $`|b\rangle`$. The elementary step labels give the normalized tag and a variable-strength marker

```math
|t_x\rangle=\frac{|d_+(x)\rangle+|d_-(x)\rangle}{\sqrt{2}},
\qquad |m_x\rangle=\sqrt{1-\lambda}\,|b\rangle+\sqrt\lambda\,|t_x\rangle,\qquad 0\le\lambda\le1.
```

Implement $`|x,b\rangle\mapsto |x,m_x\rangle`$ by a controlled rotation through $`\arcsin\sqrt\lambda`$ in the detector plane spanned by $`b,t_x`$, fixing its orthogonal complement. This is unitary even though the tags for different incoming directions need not be orthogonal. The system keeps its original label while the detector records the destinations of the earlier jump.

Changing $w$ by a multiple of $v$ leaves both lines unchanged since $7^2=0$ modulo 49. Changing $v$ to $av$ with $`a\equiv\pm1`$ modulo 7 allows the complement $a^{-1}w$ and has the same effect. Under a branch $g$, choose $`(\det g)^{-1}gw`$ as complement to $gv$. This permutes the directions and exchanges the signs when $`\det g=-1`$. The controlled rotation therefore commutes with all three **joint branch actions** if the detector directions transform too.

For example, starting from direction $[1:3]$, the three pairs of possible output slopes are $`\{10,45\}`$, $`\{17,38\}`$ and $`\{24,31\}`$. They do not overlap. More generally rescaling by a unit $a$ makes the displacement $`\pm a^{-2}`$ in units of one direction digit. The three squares modulo 7 give the three disjoint pairs $`\{\pm1\},\{\pm2\},\{\pm3\}`$. In each group of seven directions, each unordered pair occurs once as a tag, giving eight complete graphs and 168 distinct tags.

## The interference experiment

Prepare $`(|x\rangle+e^{i\phi}|y\rangle)/\sqrt2`$ for two distinct scales at the same incoming direction. After the detector interaction, recombine the system onto $`(|x\rangle+|y\rangle)/\sqrt2`$. Ignoring the detector gives

```math
p_+(\phi)=\frac{1+(1-\lambda)\cos\phi}{2}.
```

This follows from $`\langle m_x|m_y\rangle=1-\lambda`$. No one has to look at the detector. For equal path priors and these pure marker states, visibility $V$ and optimal distinguishability $D$ satisfy

```math
V=1-\lambda,\qquad D=\sqrt{1-V^2},\qquad p_{\rm guess}=(1+D)/2.
```

Indeed the difference of the two detector density matrices has eigenvalues $`\pm\sqrt{1-V^2}`$ on their span, as seen in the normalized sum and difference basis. This saturates [Englert's two-path bound](https://doi.org/10.1103/PhysRevLett.77.2154). A readout restricted to the blank and individual directions has distinguishability $`\lambda`$, which may be smaller. At half strength the visibility is $1/2$, direct distinguishability is $1/2$, and optimal distinguishability is $`\sqrt3/2`$.

At full strength, measuring the detector in the basis $`(|t_x\rangle\pm |t_y\rangle)/\sqrt2`$ gives two equally likely subsets. Their conditional probabilities at the system output are $`(1+\cos\phi)/2`$ and $`(1-\cos\phi)/2`$. Each shows full contrast. Together they still give $1/2$. This is the logic of a [quantum eraser](https://arxiv.org/abs/quant-ph/9903047). Sorting coincidences does not change earlier unsorted data. Reversing the whole interaction before recombination also restores full visibility and returns the detector to its blank.

The relation here is pairwise. It does not assert a two-path equality for an arbitrary superposition of all three scales.

## Why the full symmetry changes the answer

The continuous group of unitaries commuting with the branch permutations is $`U(1)^2\times U(2)\times U(3)`$ on the representation described in the symmetry study. Its fine part consists of three copies of one 48-dimensional representation. This $SU(3)$ rotates equivalent copies. It has no assumed identification with physical color.

Let $R$ multiply the triangle by 2 modulo 7 without changing the direction. On columns this is multiplication by 3. Let $E$ average each set of seven labels with the same coarse triangle, and let $P=I-E$. Both $R$ and $P$ commute with every branch and with each other. Consider

```math
Q=i(R-R^\dagger)P .
```

The cyclic scale action on the fine multiplicity has the three cube roots of unity as eigenvalues, once each. Thus $Q$ is zero on the old part and has eigenvalues $`0,\pm\sqrt3`$ on the three fine copies. It generates a one-parameter subgroup of that $SU(3)$. For the same two states $x,y$ as above, $R$ or $R^{-1}$ carries $y$ to $x$, and the corresponding entry of the old average has size $1/7$. Hence

```math
|\langle x|Q|y\rangle|=1-1/7=6/7.
```

### Exact obstruction for an initially independent apparatus

Let the apparatus always start in the same normalized state $b$. It may itself break the symmetry. Let $U$ be a unitary commuting with $`e^{-itQ}\otimes W(t)`$ for every real $t$, where $W(t)$ is a strongly continuous apparatus representation. Mixed preparations can be purified with an extra inert register. Write $`\Psi_j=U|j,b\rangle`$ and $`f(t)=\langle x|e^{-itQ}|y\rangle`$. Joint covariance gives

```math
\langle\Psi_x|e^{-itQ}\otimes W(t)|\Psi_y\rangle
=f(t)\langle b|W(t)|b\rangle .
```

The right side is nonzero for sufficiently small nonzero $t$ since $`|f'(0)|=6/7`$ and the apparatus factor approaches one. Two consequences follow.

1. **Exact preservation of both input states rules out any tag information.** If $`\Psi_j=|j,m_j\rangle`$, division by $f(t)$ and continuity at zero give $`\langle m_x|m_y\rangle=1`$. Thus the above coherent marker at positive strength cannot obey the full continuous symmetry with the same independent blank.
2. **An invariant final test cannot distinguish the two inputs perfectly, even if the system changes.** A perfect binary test would have an effect $`0\le M\le I`$ with $`M\Psi_x=\Psi_x`$, $`M\Psi_y=0`$. If it commuted with the joint rotations, the left side would vanish for all $t$. This also applies to tests of relative observables if the joint effect is invariant and the two preparations are the product states specified here.

An apparatus already correlated differently with the two inputs, a noninvariant pointer, or a different encoding changes the premises. These are versions of the conservation-law obstruction studied by [Araki and Yanase](https://doi.org/10.1103/PhysRev.120.622) and [Kuramochi and Tajima](https://arxiv.org/abs/2208.13494).

### What if a destructive readout uses an external reference?

For a finite apparatus write $`W(t)=e^{-itQ_A}`$ and let $`q_A`$ be half the spectral range of $`Q_A`$. Subtract a scalar so that its norm is $`q_A`$. Suppose the two output **apparatus** states are perfectly distinguishable by some measurement, without requiring an invariant pointer. Their supports are orthogonal. The system term in the off-diagonal matrix element of the conserved total generator therefore vanishes. This leaves

```math
6/7=|\langle\Psi_x|I\otimes Q_A|\Psi_y\rangle|\le q_A.
```

If each system label survives with probability at least $`1-\epsilon`$, decompose each output into the component with that label and an orthogonal remainder of norm at most $`\sqrt{\epsilon}`$. The two label-preserving components have zero matrix element of $`I\otimes Q_A`$. Bounding the remainder on the left against the whole right state and then the retained left component against the right remainder gives $`6/7\le 2q_A\sqrt{\epsilon}`$. In particular

```math
\epsilon\ge\frac{9}{49q_A^2}.
```

This is a necessary bound for this model. It is independent of the general measurement error bounds of [Ozawa](https://doi.org/10.1103/PhysRevLett.88.050402).

### If the preparation and apparatus readout are both invariant

With an invariant apparatus state, joint unitary and joint readout, the effective system effect must itself be invariant. For the fine $SU(3)$ alone, the two input states have orthogonal old projections with weight $1/7$ each. Their fine projections of weight $6/7$ are related by a fine rotation, since $`E+RP=\exp[-2\pi iQ/(3\sqrt3)]`$. Invariant effects cannot connect old and fine parts, since the fine representation has no invariant vector. One can identify the state perfectly in the old part and only guess in the fine part. The best equal-prior success over invariant joint tests is $1/7+(6/7)/2=4/7$.

For the full commuting unitary group, $R$ itself belongs to the group. It takes one scale into another, so all invariant tests have identical statistics and binary success drops to $1/2$. A simultaneous change of coordinates of a system and its apparatus is compatible with informative measurements if a reference is supplied. It does not make those measurements automatically invariant under active rotations of the system alone.

## Reproduction

Run `python3 check_paths.py` in this folder. The standard-library script enumerates all 168 states and all 168 same-direction pairs. It checks covariance of the direction tags, the generator matrix and its cubic identity, the finite scale rotation, and the balanced visibility and erasure formulas using integer and rational arithmetic. See [expected output](results.txt). The universal statements about arbitrary apparatuses follow from the proofs. The finite experiment neither establishes local gauge dynamics nor assigns a physical slit to a numerical triangle.
