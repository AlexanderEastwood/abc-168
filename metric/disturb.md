# Exchanging energy reduces the cost of a repeatable measurement

[Checks](check_disturb.py) · [Output](disturb_results.txt) · [Energy-preserving controls](energyblocks.md)

Measure two independently controlled directions perfectly in the [64-answer model](energyblocks.md). Keep the pure blank, the projective readout and the energy-preserving companion moves. Each detector energy has multiplicity at most 50. Only energies zero and one are initially occupied, with probabilities $49/64,15/64$. The final readout can mix energies and its implementation cost is excluded. Require the coupling to conserve total energy throughout. The data labels and the conditional data states commute with the data energy.

Consider [mean integrated squared speed](multiread.md) times duration, written $TA$. The sharp lower bounds in the two cases below permit arbitrary disturbance of the data. Both bounds can be attained with **repeatability**, meaning a fresh use gives the same answer.

| Conservation during coupling | Sharp $TA$ bound, rounded | What happens to the data in the construction |
|---|---:|---|
| Data and detector energies separately | 2.29109321 | Unchanged in each branch |
| Total energy, allowing exchange | 2.09327623 | Label retained, internal energy can change |

The [coherent examples](resonance.md) show why the input-state assumption matters. The second value is sharp over the allowed data systems. It is attained with a two-level internal degree of freedom in every data label. A given data Hamiltonian need not support the requisite exchange. The [unrestricted value](multiread.md) is about 2.08937917.

Put $f(t)=\arccos^2\sqrt t$. The exact first bound is $C(0)$ and the second is the minimum of
```math
 C(x)=\frac{49f(x/49)+15f((1-36x/35)/15)}{64},
 \qquad 0\le x\le35/36 .
```
The minimum is attained at a unique interior point near $0.74006735$. Indeed $f'(t)=-\arccos(\sqrt t)/\sqrt{t(1-t)}$ is negative and strictly increasing for $0\lt t\lt1/2$, tending to negative infinity at zero. Thus $C$ is strictly convex with opposite infinite one-sided slopes. The improvement over $C(0)$ is strict. Jensen's inequality gives $C(x)\ge f((1-x/35)/64)$, so even the improved minimum strictly exceeds $f(1/64)$.

## At most one line in each shifted pair

Let $E_e$ be a detector energy projection, zero if the energy is absent, and $W_d$ the sum of the detector spaces at $d,d+1$. Fix a unit input of definite label $i$ and data energy $g$. On projecting its final state onto data energy $g'$, every detector component lies in
```math
 \operatorname{ran} Q_i\cap W_{g-g'}.
```
This follows from perfect calibration and conservation, since the only initial total energies are $g,g+1$. For each shift $d$ the 64 intersections have a common dimension by transitivity of the companions, which preserve every $W_d$. They are mutually orthogonal and $\dim W_d\le100$. Thus whenever a shift is used, each intersection is a line.

Choose unit vectors on these 64 lines for a fixed shift. The squared norm projected onto energy $d$ is the same for all by symmetry. Summing over the orthogonal lines gives at most 50 by the rank bound. Applying this to both energies puts each of the two probabilities between $14/64$ and $50/64$.

## The central pair and the speed bound

Let $r^2$ be the endpoint probability of retaining data energy $g$. If this probability vanishes, the endpoint has zero overlap with the input separately at both total energies. The resulting bound is $\pi^2/4$. The same holds when the central line at $d=0$ is orthogonal to both blank energy components.

Otherwise the component at data energy $g$ is a data vector of norm $r$ times a unit vector $y_i$ on the central line. Choose the phases of all 64 central vectors by positive overlap with the same nonorthogonal blank energy component. This makes the vectors permute exactly under all companion moves, because that component is fixed. Consequently the [sector decomposition](energyblocks.md#arithmetic-directions-split-into-sectors) applies to the isometry $Y$ with columns $y_i$.

Write $u$ for the eigenvalue of $Y^*E_0Y$ on the uniform sector, so the corresponding eigenvalue at energy one is $1-u$. The other three sectors have dimensions $7,7,49$. Each energy must contain its fixed blank line, orthogonal to the images of the nonconstant sectors. The cap of 50 therefore forces the mixed sector into just one energy and both seven-dimensional sectors into the other. In units of $1/64$ the central probability at energy zero is either $49+u$ or $14+u$.

Set $x=r^2u$ and $y=r^2(1-u)$. Conservation gives total probability $49/64$ at total energy $g$. If the central probability uses $49+u$, all other shifts contribute at least $14/64$ per unit weight, giving
```math
 49\ge r^2(49+u)+14(1-r^2),\qquad
 \frac{36}{35}x+y\le 1 .
```
In the other orientation $49\le15r^2+50(1-r^2)$, so $r^2\le1/35$ and the same last bound holds.

Only the central component can overlap the initial data vector. Within it the normalized blank energy vector pairs only with the uniform sector of $Y$. The squared moduli of the overlaps of the normalized initial and final vectors in the two total-energy blocks are therefore at most $x/49$ and $y/15$, respectively. For example the energy-zero blank direction has overlap at most $\sqrt u/8$ with $y_i$. The central data factor has norm $r$. Dividing the final block by its norm $7/8$ thus gives an overlap with the normalized initial vector at most $r\sqrt u/7$.

The two paths remain in orthogonal total-energy blocks of fixed norm. Applying the spherical distance bound to each gives a contribution at least
```math
 \frac{49 f(x/49)+15 f(y/15)}{64}\ge C(x).
```
This applies to every definite data energy input, so average in a common energy and conditional state eigenbasis. For separate conservation $r=1$, forcing $x=0$. The [unchanged-data construction](energyblocks.md#perfect-readout-can-cost-more-motion) attains $C(0)$.

## A repeatable construction attaining the bound

Use data energies $g=0,2$ in each label. Controls permute the labels and leave this internal level unchanged. For any $x$ in the stated interval set $s=x/35$ and $u=x/(1-s)$.

Use four copies of the 64-dimensional label space for the detector. The control action is the label permutation on each copy. In the two central copies use energies zero and one on their respective uniform lines. Let the blank have the stated positive amplitudes on those lines. Put the mixed sector of the first copy at zero and the two seven-dimensional sectors of the second at one. Give the remaining central sectors fresh unused energies of their own.

Embed one label space equivariantly by sending its uniform unit vector to the combination of the two uniform lines with coefficients $\sqrt u,\sqrt{1-u}$. Send its other sectors to the sectors just assigned to zero and one. Let $y_i$ be the images of the label basis. As in the [sector construction](energyblocks.md), conjugate the usual two-copy label readout by a unitary rotating the copy index separately on each sector to realize this embedding of the first copy. This ensures answer $i$ on $y_i$.

In each of the two remaining copies, indexed by $d=-2,2$, place both seven-dimensional sectors at $d$ and the uniform and mixed sectors at $d+1$. Use the ordinary label basis $z_i^d$ and its usual readout in each copy. Combine the readouts by direct sum. The maximum energy multiplicity is 50.

On the prepared inputs prescribe the endpoint
```math
 |i,g\rangle\otimes b\longmapsto
 \sqrt{1-s}\,|i,g\rangle\otimes y_i+
 \sqrt{s}\,|i,2-g\rangle\otimes z_i^{2g-2}.
```
Both terms give the right answer and retain the label. The second term has the same two possible total energies as the first. Their combined weights are correct because
```math
 (1-s)(49+u)+14s=49,\qquad
 (1-s)(15-u)+50s=15.
```
Rotate from the normalized initial vector to the normalized endpoint separately at each total energy, at constant angular speed. The two input energies $g=0,2$ give disjoint total-energy pairs, and different labels remain in orthogonal data branches. Thus these rotations act on mutually orthogonal planes. Extend by identity. They commute with total energy and transform together under the controls. The normalized block overlaps are exactly $\sqrt{x/49}$ and $\sqrt{(1-36x/35)/15}$. This realizes $C(x)$ for every label and both data energies.

The difference comes from permitting an energy change within a label while keeping that label repeatable. The model imposes the energy spectrum, symmetry and cost. It does not derive a physical law selecting them.
