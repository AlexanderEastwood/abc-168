# What if the last readout must also respect energy?

[Checks](check_downstream.py) · [Output](downstream_results.txt) · [First detector](energyblocks.md)

The [two-direction experiment](energyblocks.md) can use as few as 50 states at its most crowded energy if the last readout can mix energies freely. Now ask a separate apparatus to read the first detector through an energy-conserving interaction. **Every occupied energy of the first detector needs at least 64 states** for perfect readout with unchanged data. This holds even when the second apparatus starts in a coherent superposition of arbitrarily many, but finitely many, energies. The same conclusion holds for the specified minimizing arcs at every calibration error strictly below random guessing.

The second apparatus reads the detector alone, without access to the original data. Its reference starts independently of the detector and label. We allow unlimited interaction strength, duration and energy multiplicities in the second apparatus. All systems are finite. We do not charge the second interaction to the first detector's action.

For a first detector optimized directly for a reader with no energy coherence, see [the conditional rule](caprule.md).

This applies known ideas from [conservation and discrimination](https://arxiv.org/abs/1209.0921) and [optimal measurements for symmetric ensembles](https://arxiv.org/abs/quant-ph/0211111). We give the argument for these experiments.

## Exact discrimination

Let $y_i$ be the possible pure detector outputs and $E_e$ its energy projections. Allow any positive measurement effects summing to identity on detector and reference, commuting with their additive energy. This includes pulling a commuting final pointer back through an energy-conserving interaction. Conversely any such effects $M_i$ can be implemented with an extra zero-energy label register. In each total-energy subspace extend the isometry
```math
 v\longmapsto\sum_i \sqrt{M_i}\,v\otimes |i\rangle
```
from a fixed register blank to a unitary there. One can use a separate blank line. The unitary permits a continuous conserving path by exponentiation inside each block.

A mixed reference can be purified with a zero-energy auxiliary system for upper bounds. Write $r_f$ for its energy probabilities. For a pure reference project the joint output vectors onto total energy $t$. The Gram matrix of the projected vectors is
```math
 C_t=\sum_e r_{t-e} B_e,\qquad (B_e)_{ij}=\langle y_i,E_e y_j\rangle ,
```
where missing probabilities are zero. Perfect discrimination requires that the projected vectors of different labels be orthogonal at every $t$. Indeed each must lie in the unit eigenspace of its own effect and the kernel of all others. These conditions also suffice by measuring the orthogonal subspaces.

If an off-diagonal entry of $B_e$ were nonzero, take its smallest such energy and add the smallest occupied reference energy. At that sum the corresponding entry of $C_t$ cannot vanish. Thus perfect reading is possible precisely when **every $B_e$ is diagonal**. Sufficiency needs no reference coherence. With unchanged data and a perfect first measurement each diagonal entry is $p_e$ by conservation on a data energy eigenvector. Hence each occupied block must have dimension at least the answer count $m$. Copies of the label space at every energy [attain it](energyblocks.md#why-every-energy-needs-room).

This obstruction also applies to the [simple-energy examples](tradeoff.md) at perfect calibration. Even their large total spaces cannot give exact readout through this second apparatus.

## Optimal success and noisy calibration

Suppose the labels are equally likely and each $B_e$ is invariant under a transitive permutation group of labels, common to all energies. For a specified pure reference the optimal mean success is
```math
 P_{\rm succ}=\sum_t \left(\frac{\operatorname{tr}\sqrt{C_t}}m\right)^2.
```
Every label attains the same success, so this also optimizes worst-label success. Within a block write $V$ for the matrix of projected columns $v_i$ and $R=\sqrt{VV^*}$. Inverses are on its support. Then $V^*R^{-1}V=\sqrt{C_t}$ by singular value decomposition. Each diagonal entry is the common value $a=\operatorname{tr}\sqrt{C_t}/m$ by transitivity. Measure the effects $R^{-1}v_i v_i^*R^{-1}$, which sum to identity on the support, distributing the orthogonal complement uniformly. They contribute $a^2$ per label. For any competing effects, $v_i v_i^*\le aR$ by Cauchy–Schwarz, giving mean contribution at most $a\operatorname{tr}R/m=a^2$. This proves the formula. For mixed references it gives an upper bound by purification.

Take the [minimum-motion model with energy-preserving companions](energyblocks.md#arithmetic-directions-split-into-sectors), with $m=8^k$ and $0\le\epsilon\lt1-1/m$. On a definite input the free optimum has pointer columns $y_i$ of $AK$, where $A$ has orthonormal columns $a_i$ and $K$ has diagonal $\sqrt{1-\epsilon}$ and other entries $\sqrt{\epsilon/(m-1)}$. Thus $K$ acts by
```math
 \kappa_\varnothing=\sqrt{1-\epsilon}+\sqrt{(m-1)\epsilon},
 \qquad \kappa_{S\ne\varnothing}=\sqrt{1-\epsilon}-\sqrt{\epsilon/(m-1)}
```
on the sectors of ranks $d_S$. Use $A^* E_e A=\sum_S\lambda_{eS}P_S$ as in the first-detector calculation. Each column $\lambda_S$ is an energy probability distribution and $\lambda_\varnothing=p$. Substitution gives
```math
 P_{\rm succ}
 =\left\|\sum_S \frac{d_S\kappa_S}{m}\sqrt{r*\lambda_S}\right\|_2^2
 \le\left(\sum_S\frac{d_S\kappa_S}{m}\right)^2=1-\epsilon .
```
Here the star is convolution and the square root inside the norm is entrywise. Every vector being combined is a unit vector and every coefficient is positive. Equality requires identical convolutions. The same smallest-energy argument on differences forces every $\lambda_S=p$. Therefore $A^* E_e A=p_e I$ and all occupied energies need at least $m$ dimensions. Conversely the copies construction achieves this with a commuting readout. This tests the prepared minimizing arcs. It does not classify all possible first interactions with different costs or disturbed data.

## Exact price of a finite reference

In the [perfect data-preserving example](energyblocks.md#perfect-readout-can-cost-more-motion) with weights $49/64,15/64$ and multiplicity cap 50, one energy carries the entire mixed sector and the other carries all remaining sectors. Thus the two Gram matrices are complementary projections of ranks 49 and 15. Write $a=49/64$, $b=15/64$, and $g>0$ for the energy gap. For a pure reference the optimal error is
```math
 1-P_{\rm succ}=2ab\left(1-\sum_f\sqrt{r_f r_{f+g}}\right).
```
Among all independent references occupying at most $N$ distinct energies the exact minimum error is
```math
 \boxed{\displaystyle 2ab\left(1-\cos\frac{\pi}{N+1}\right)} .
```
Indeed the overlap sum is the quadratic form on the unit vector $\sqrt r$ of the graph joining energies a gap $g$ apart, with edge weights $1/2$. Each component is a path. On a path with $n$ vertices the sine vectors with entries $\sin(\pi j\ell/(n+1))$ for $1\le j,\ell\le n$ give all eigenvalues $\cos(\pi\ell/(n+1))$ by the addition formulas. The largest is maximized by one path with $N$ vertices. An equally spaced ladder with amplitudes $\sqrt{2/(N+1)}\sin(\pi j/(N+1))$ attains it. Purification shows that mixing cannot improve this optimum.

With one occupied energy the best average error is about 35.89%. It first falls below 1% with 13. With 16 it is about 0.61%. It never vanishes for finite $N$. This penalty concerns reading the 64 known outputs, even without requiring the second apparatus to reproduce the first readout on arbitrary states.
