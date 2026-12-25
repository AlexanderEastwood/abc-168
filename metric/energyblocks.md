# When the controls must preserve detector energy

[Exact checks](check_energyblocks.py) · [Output](energyblocks_results.txt) · [Simple energy model](orbit448.md)

What if the moves on the apparatus must preserve its energy as well as its blank state? With distinct energies this is impossible at the [free minimum](multiread.md). Allow equal energies and a different resource becomes decisive, the number of independent states that must share an energy.

Keep the finite [covariant experiment](orbit448.md) with $m>1$ transitive answer labels, equal priors, a pure blank $b$, a projective readout $Q_i$ permuted by the companions, data energy commuting with the labels, and error $0\le\epsilon\lt 1-1/m$ on every definite input. Now every companion fixes $b$ and commutes with the detector energy $F$. The joint coupling respects the simultaneous moves. It conserves additive energy. The final readout may mix energies and its own cost is excluded.

Prescribe the $L$ distinct energies occupied by the blank and their positive probabilities $p_e$, summing to one. We can choose the detector, including any unused energies. The **minimum total dimension is $mL$**. At that dimension we can also attain the smallest possible maximum energy multiplicity, counting unused energies too. For one arithmetic direction this multiplicity is eight. For two independently controlled directions it is

| Condition, tested in order | Smallest possible maximum multiplicity |
| --- | ---: |
| Some subset of the probabilities sums to $7/9$ | 50 |
| Otherwise, every probability is at most $8/9$ | 57 |
| Otherwise | 64 |

For instance $7/9,2/9$ needs 50, equal halves need 57, and $9/10,1/10$ needs 64. Equal probabilities on $L>1$ energies give 50 when nine divides $L$ and 57 otherwise. These are exact thresholds in a model that imposes both the controls and the motion cost.

**What changes with the readout?** Requiring an [energy-respecting second apparatus](downstream.md) changes which outputs it can distinguish. With a reader lacking energy coherence the [optimal conditional rule](caprule.md) can depend on the detector multiplicity. When free readout is retained, [exchanging energy](disturb.md) and [using coherent inputs](resonance.md) can lower the cost.

## Why every energy needs room

Let $E_e$ denote the detector energy projections, $b_e=E_e b$ and $p_e=\|b_e\|^2$. Each $b_e$ is fixed by all companion moves. Thus $\langle b_e,Q_i b_f\rangle$ is independent of $i$. Summing over answers shows that it is $\delta_{ef}p_e/m$. Consequently each answer space contains $L$ orthogonal nonzero vectors $Q_i b_e$. This proves the total dimension bound even before optimizing the motion.

If the readout also commutes with energy then $Q_i b_e$ lies at energy $e$, so every occupied energy needs multiplicity at least $m$. This is attained by taking $L$ copies of the ordinary label space, one per energy, with blank the superposition of their uniform unit vectors with amplitudes $\sqrt{p_e}$. Use the same optimal controlled rotations in each copy. This construction also minimizes the largest multiplicity when no unused energies are allowed, since then $L$ multiplicities must sum to at least $mL$.

## Conservation on the shortest arcs

Let $a_i=\sqrt m Q_i b$ and $c_i=(\sqrt m\,a_i-b)/\sqrt{m-1}$ as in the [arc formula](arcparity.md). The $a_i$ are orthonormal. Every companion permutes the $c_i$ and fixes $b_e$. Since $\sum_i c_i=0$, transitivity gives $\langle b_e,E_e c_i\rangle=0$ for every $i,e$. In particular even the imaginary part vanishes.

For an initial data energy eigenvector in label $i$, the minimizing motion leaves the data unchanged and takes the detector along $b\cos u+c_i\sin u$. The final angle belongs to $(0,\pi/2)$. Conservation at the endpoint already gives
```math
 p_e\cos^2 u+\|E_e c_i\|^2\sin^2 u=p_e,\qquad \|E_e c_i\|^2=p_e.
```
Conversely these identities suffice for the entire motion. In each occupied block rotate $b_e/\sqrt{p_e}$ toward $E_e c_i/\sqrt{p_e}$ through angle $u$, acting as identity on the orthogonal complement. Control by the data label $i$. The planes and their ordered orthonormal bases transform together, so the entire coupling is covariant and separately conserves both energies. Thus allowing endpoint conservation alone gives no dimension advantage here.

## Arithmetic directions split into sectors

For $k\ge1$ retained directions write $m=8^k$. The [joint control image](jointticks.md#classifying-the-ticks) contains independent copies of $\mathrm{PSL}_2(\mathbb F_7)$ and is contained in the product of the projective linear groups. The smaller group acts doubly transitively on eight points. Indeed inversion with a minus sign and translations give transitivity, and translations fix infinity and move any finite point to any other.

Let $A$ send the standard label basis to $a_i$ and put $B_e=A^*E_e A$. This positive matrix is invariant under the label moves. Entries depend only on the set of coordinates where two labels agree. The resulting $2^k$-dimensional matrix space has an orthogonal projection basis $P_S$, indexed by subsets of the addresses. In positions of $S$ take $I-J/8$ and elsewhere take $J/8$, using tensor products and the all-ones matrix $J$ of size eight. These projections are invariant, pairwise orthogonal and nonzero. Their ranks are $d_S=7^{|S|}$. In particular
```math
 B_e=\sum_S \lambda_{eS}P_S,\qquad
 \lambda_{eS}\ge0,\qquad
 \sum_e\lambda_{eS}=1,\qquad \lambda_{e\varnothing}=p_e .
```
The last equality follows from the uniform unit vector mapping to $b$. The diagonal of $B_e$ is $p_e$ by the arc identities and $a_i=(b+\sqrt{m-1}\,c_i)/\sqrt m$. Taking traces gives a simple allocation problem. Put $w_{eS}=d_S\lambda_{eS}/(m-1)$ for nonempty $S$. Then
```math
 \sum_{S\ne\varnothing}w_{eS}=p_e,\qquad
 \sum_e w_{eS}=\frac{d_S}{m-1},\qquad
 \dim E_e\mathcal H\ \ge\ \operatorname{rank} B_e
 =1+\sum_{S:\ w_{eS}>0} d_S
```
on occupied energies, where $\mathcal H$ is the detector space. Any positive allocation of a sector to an energy requires a full copy of that sector.

Conversely take any nonnegative allocation satisfying these sums. Use $L$ copies of the label space, indexed by occupied energies, with the label moves acting in every copy. Inside copy $e$ give energy $e$ to the uniform line and to sectors with positive $w_{eS}$. Give each remaining sector its own fresh unused energy. The largest unused multiplicity is at most the largest occupied multiplicity since every sector occurs somewhere. Define
```math
 Az=\bigoplus_e\sum_S\sqrt{\lambda_{eS}}\,P_S z .
```
The column sums of $\lambda$ make $A$ an isometry. Its range transforms by label permutations. Let $b$ be the image of the uniform unit vector. Every $B_e$ has constant diagonal $p_e$ by the trace identity, with zero matrix at unused energies. The projected tangents therefore have the required norms and orthogonality.

For a full projective readout, take an equivariant unitary mapping the first copy to $A$ applied to that copy. On each sector it acts on the copy index by a unitary whose first column is $(\sqrt{\lambda_{eS}})_e$. Conjugate the usual label projections on all copies by this unitary. The resulting $Q_i$ permute under the moves and satisfy $\sqrt m Q_i b=a_i$. This step can mix energies. The controlled rotations above now realize the allocation, with dimension exactly $mL$.

## Two directions

One direction has a single sector of rank seven in addition to the blank line, proving the eight-dimensional requirement in every occupied energy. Two directions have row, column and mixed sectors of ranks $7,7,49$ and required masses $1/9,1/9,7/9$. At least one energy takes the mixed sector, giving the lower bound 50. To stay below 57 the energies taking the mixed sector cannot take either other sector. Thus their masses must sum to $7/9$. Conversely such a subset can take the entire mixed allocation, splitting each remaining mass equally between row and column.

To stay below 64, every energy must omit at least one sector. Its mass is then at most $8/9$. If this condition holds, partition the energies into two groups each of mass at least $1/9$. Take a singleton of mass at least $1/9$ if available. Otherwise accumulate masses until first reaching $1/9$, still below $2/9$. In the first group supply the row demand proportionally to the masses and put the rest in the mixed sector. Do the same for the column demand in the second group. This uses at most 57 dimensions per energy. The general construction attains 64 in the remaining case.

These counts apply to both independent controls and the retained directions of joint requests. The energy multiplicities and the [arithmetic sharing cost](cost.md) measure different resources. Neither the measurement principle nor spacetime dynamics follow from these counts.

## A positive penalty below the thresholds

Keep energy-preserving companions and endpoint conservation. Consider a calibrated apparatus, without assuming minimum motion. Let $h$ be the largest detector energy multiplicity. For two directions take the largest applicable $\Delta$ below, with zero always available. Subsets $T$ range over the occupied energies and $p(T)$ is their total blank probability.
```math
\begin{array}{c|c}
 h\lt 50 & 7/9\\
 h\lt 57 & \min_T |p(T)-7/9|\\
 h\lt 64 & \max(0,\max_e p_e-8/9)
\end{array}
```
For one direction take $\Delta=1$ if $h\lt 8$. Write $\delta=\arcsin\sqrt\epsilon$ and $\gamma=\arccos(1/\sqrt m)-\delta$. For the [mean squared speed cost](multiread.md) $A$ over time $T_{\rm run}$ we have
```math
 T_{\rm run} A \ge \gamma^2+
 \frac{\mu\,\gamma\sin^3\gamma}{\sqrt m\cos\delta}\,\Delta^2.
```
Here $\mu=1$ if the conditional input states $\rho_i$ commute with the data energy. Otherwise one can take $\mu=m^{-1}\sum_i\operatorname{rank}(P_i)\,\lambda_{\min}(\rho_i)$, using the dimension and smallest eigenvalue on each branch $P_i$. Full support there gives $\mu>0$.

Indeed the blank projections still have equal norms by transitivity. The ideal tangents $c_i$ defined from the actual readout still satisfy $\langle b_e,E_e c_i\rangle=0$, and $q_e=\|E_e c_i\|^2$ is independent of $i$. Allow unused energies in the sector allocation. The trace of $B_e$ is now $p_e+(m-1)q_e$, so the row totals are $q_e$, with the same sector totals. Occupied energies still need their uniform line. Consequently the total variation distance between $p$ and $q$ is at least $\Delta$.

To see this for two directions, below 50 all mixed weight must be on unused energies. Below 57 let $T$ consist of the occupied energies receiving mixed weight. Only mixed weight contributes there, so $q(T)\le7/9$. The unused energies receive at least $7/9-q(T)$. Testing these two events separately proves the claimed distance bound, whether $p(T)$ lies above or below $7/9$. Below 64 every occupied energy misses at least one sector and thus has $q_e\le8/9$. For one direction below eight, all tangent weight must be on unused energies.

For a unit input $x$ of label $i$, let $v=x\otimes b$, let $y$ be the actual endpoint and put
```math
 z=x\otimes(b\cos\gamma+c_i\sin\gamma).
```
If $x$ is an energy eigenvector then the total energy laws of $y,z$ are respectively $p$ and $p\cos^2\gamma+q\sin^2\gamma$, translated by the same data energy. Their total variation is at most $\|y-z\|$ by Cauchy–Schwarz on the differences of squared projection norms. Hence $\|y-z\|\ge \Delta\sin^2\gamma$.

For any unit $x$ in this branch, $v-z/(\sqrt m\cos\delta)$ is a nonnegative multiple of the normalized wrong-answer component of $v$. The wrong-answer component of $y$ has norm at most $\sin\delta$, attained by $z$ in this direction. Therefore
```math
 \operatorname{Re}\langle v,y\rangle
 \le \cos\gamma-\frac{\|y-z\|^2}{2\sqrt m\cos\delta}.
```
Squared spherical distance bounds the duration times the integrated squared speed from below. The tangent bound for the convex function $s\mapsto\arccos^2 s$ at $s=\cos\gamma$ gives an excess above $\gamma^2$ of at least $\gamma\|y-z\|^2/(\sqrt m\cos\delta\sin\gamma)$. This excess in the motion cost is a nonnegative quadratic form on the branch, since the path depends linearly on $x$. Average in a common energy and input eigenbasis if possible. Otherwise bound the expectation of this positive form below by its trace times the smallest input eigenvalue and evaluate the trace in an energy eigenbasis. This proves the estimate.

## Perfect readout can cost more motion

The penalty can apply to a feasible detector. Require perfect readout leaving the data unchanged within each label, so the endpoint on branch $i$ sends $x\otimes b$ to $x\otimes y_i$. Drop the requirement of minimum motion. For two directions the same three multiplicities apply, with wider conditions.

* The minimum is 50 if some subset of the probabilities sums to a value in $[49/64,50/64]$.
* Otherwise it is 57 if every probability is at most $57/64$, and 64 in the remaining cases.

In particular $49/64,15/64$ permits a perfect readout with multiplicity 50. At minimum motion it requires 57. Both models conserve energy throughout the coupling and allow the covariant readout to mix energies.

Indeed the $y_i$ are orthonormal and permuted by companions. Their energy probabilities are $p_e$ by conservation. Repeating the sector decomposition with the isometry sending the standard basis to $y_i$ gives nonnegative allocations with row sums $64p_e$ and sector totals $1,7,7,49$. Now the amount in the uniform sector need not equal $p_e$. Every occupied energy still needs the fixed blank line in addition to the nonconstant sectors it uses, since the latter have no invariant vectors.

These allocations suffice. Use the same construction on $L$ copies, dividing each allocated amount by the corresponding sector rank to get $\lambda_{eS}$. Keep the uniform line of copy $e$ at its energy even if that sector receives zero, and define the blank separately as the sum of these lines' unit vectors weighted by $\sqrt{p_e}$. The conjugated readout now accepts $y_i$ with certainty. In block $e$ rotate the normalized blank to $E_e y_i/\sqrt{p_e}$. Their inner product is real and nonnegative by the nonnegative square roots in the construction. Use identity for coincident vectors. These controlled rotations are covariant and preserve energy throughout.

Below 57, the energies taking mixed weight cannot take row or column weight. They take all 49 mixed units and between zero and one uniform unit. Conversely any subset meeting this condition can receive the 49 units and the requisite uniform amount, leaving row, column and remaining uniform weight to its complement. Split each group's allocations proportionally among its members. Below 64 each energy must omit at least one nonconstant sector, allowing at most 57 units. Conversely, if no energy exceeds 57 units, partition into two groups each of at least seven units as above. Assign seven row units to one group and seven column units to the other, distributing mixed and uniform amounts proportionally over the spare capacity. These allocations attain the stated bounds with total dimension $64L$.

In fact when the conditional input states commute with the data energy, the least possible duration times motion cost for this perfect, data-preserving task equals the minimum over the above allocations respecting the multiplicity cap, with $0\le\lambda_{e\varnothing}\le 64p_e$, of
```math
 \sum_e p_e\arccos^2\!\sqrt{\frac{\lambda_{e\varnothing}}{64p_e}}.
```
To see this, take any unit data energy eigenvector in a label. Its different initial detector energies give distinct total energies and evolve in orthogonal subspaces at all times. The normalized initial and final vectors in block $e$ have overlap of modulus at most $\sqrt{\lambda_{e\varnothing}/(64p_e)}$. Indeed $E_e b$ is invariant, so only the uniform component of $E_e y_i$ can contribute, and it has squared norm $\lambda_{e\varnothing}/64$. The spherical bound applied separately to these paths gives the lower bound after averaging in a common eigenbasis. The constructed rotations attain it when run at constant angular speeds.

With weights $49/64,15/64$ and multiplicity cap 50, the block carrying 49 units must receive only the mixed sector. Thus the exact cost multiplied by duration is
```math
 \frac{49}{64}\frac{\pi^2}{4}
 +\frac{15}{64}\arccos^2(1/\sqrt{15}),
```
strictly above the unrestricted $\arccos^2(1/8)$.
