# Can the detector keep the threefold symmetry?

**There is a trade-off.** On the 168-state system a fixed, branch-covariant probe that reveals scale from a direction change cannot preserve the entire $SU(3)$ acting on the three equivalent fine-scale components. The isotropic average can preserve that symmetry, but its direction output loses the scale signal. This concerns the action on complex functions of the finite readings.

## Count the symmetries before adding a probe

Use the representation of the branch group $G$ on complex functions of the records, with the uniform inner product. Define symmetry here to mean a unitary commuting with every branch permutation. This definition is an additional modeling assumption.

The three scale factors $1,2,4$ form a cyclic group acting freely on the three records above each of 56 directions. Its three Fourier characters give subspaces $`W_i`$ of dimension 56, indexed by $i=0,1,2$ with 0 trivial. Each has an 8-dimensional old part pulled back from modulo 7. There are no scale choices in the definition of the branch action itself.

To count intertwiners $`W_i\to W_j`$, partition ordered pairs of directions into simultaneous orbits. An equivariant kernel has one free value per orbit when the two characters agree on its stabilizer. Otherwise it vanishes there. Indeed, transport a scalar between two one-dimensional character fibers by $G$. Agreement on the stabilizer is exactly the condition for the result to be independent of the chosen transporter.

- Equal directions contribute when $i=j$.
- Transverse directions contribute when $`i+j=0\bmod 3`$ because the product of the two column factors is a sign.
- Distinct directions agreeing modulo 7 occur only at the finer level. With the first at $[1:0]$, the others have form $[1:7t]$ for nonzero $`t\bmod 7`$. These make one orbit under multiplication by signed squares. A triangular element fixing both has diagonal $a,d$ with $`d\equiv a\bmod 7`$, $`ad=\pm1`$. Since $-1$ is a nonsquare, $`a\equiv\pm1\bmod7`$. The two characters are both trivial here. This adds one to every entry.

The intertwiner dimensions are therefore

```math
M_{\rm old}=\begin{pmatrix}2&0&0\\0&1&1\\0&1&1\end{pmatrix},\qquad
M_{\rm all}=\begin{pmatrix}3&1&1\\1&2&2\\1&2&2\end{pmatrix}.
```

The old trivial sector splits into constants and an irreducible of dimension seven. The other two old pieces are equivalent irreducibles of dimension eight. The increase of one in each diagonal entry forces each new complement of dimension 48 to be a single irreducible disjoint from that sector's old part. Its dimension precludes equivalence to any old irreducible. The off-diagonal counts show all three fine complements are equivalent. For related branching theory see [Nevins, Propositions 4.4–4.5](https://doi.org/10.4153/CJM-2005-026-1).

With $`V_j`$ denoting a $j$-dimensional irreducible, the representation and the unitary group of its commutant are

```math
\mathcal H= V_1\oplus V_7\oplus(V_8\otimes\mathbb C^2)
\oplus(V_{48}\otimes\mathbb C^3),\qquad
\mathcal U=U(1)^2\times U(2)\times U(3).
```

These factors describe rotations of equivalent copies. The finite branch group is a different object. Nothing here identifies the multiplicity rotations with physical gauge transformations.

## A general obstruction

Let $E$ average over scales at fixed direction. Its range is $`W_0`$, which is the sum of $`V_1,V_7`$ and **one** of the three fine copies. An observable $f$ of outgoing direction has expectation $(P f)(x)$ on input $x$. If a branch-equivariant operator $P$ commutes with every rotation in the displayed $SU(3)$, its fine multiplicity matrix must be scalar by irreducibility. It cannot couple inequivalent branch components. It therefore maps $`W_0`$ to itself, giving the same direction statistics at all input scales. Applying this to all indicator functions proves the obstruction for stochastic probes. Equivalently, an informative direction probe needs to send some direction-only function outside $`W_0`$.

This statement concerns a **fixed** probe. For an apparatus that transforms together with the state, see the [conservation bound](../paths/README.md), [finite reference](../reference/README.md) and [joint detector geometry](../joint/README.md).

## What the two optimal probes actually preserve

Each elementary [direction probe](../probes/README.md) is a symmetric random walk on 24 disjoint seven-cycles. It is the identity on the 24 old modes. Its other three eigenvalues are $`\cos(2\pi j/7)`$ for $j=1,2,3$, each with multiplicity $`24\cdot2=48`$. The [rate-optimal mixture](../response/README.md) has the same multiplicities and distinct eigenvalues $-1/6$, $`-1/6\pm D_*`$. In fact on every cycle the signed jumps act by ordinary additions, so the same Fourier basis diagonalizes all three walks.

Consequently adjoining either fixed probe to the dynamics reduces the commuting unitary group to

```math
U(1)^2\times U(2)\times U(1)^3.
```

The complex commuting algebra loses six dimensions, from 15 to 9. The eight-dimensional irreducibles still occur twice. The three fine eigenspaces no longer mix freely.

## Averaging restores the symmetry and erases the signal

Let $`P_c`$ be the elementary probe of step class $c=1,2,3$, each using both signs. Then

```math
P_{\rm reset}=\frac{I+2P_1+2P_2+2P_3}{7}.
```

Every row is uniform on the seven states with the same coarse triple. This is exactly the restriction of the [uniform null pulse](../dynamics/README.md) to the mixed record. It is the orthogonal projector onto the old subspace, commutes with the entire branch commutant, and offers no scale discrimination from direction. The two mechanisms agree on a record but make different experimental predictions.

Running `python3 check.py` computes the character counts and independently solves the simultaneous commutation equations by rational elimination on the 168-state permutation action. See [the output](results.txt).
