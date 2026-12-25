# Energy exchange can restore perfect repeatability at a price

[Exact examples](check_exchange.py) · [Results](exchange_results.txt)

Use the finite [many-answer experiment](multiread.md) with detector state $B$ of support $S$, possibly mixed. The calibration probability is averaged over the prepared detector. The data weights are $p_i>0$ and each branch state has full support there. The additive conserved quantity is $L=G\otimes I+I\otimes F$. Require $[U(T),L]=0$ and projective readout with $[Q_i,F]=0$. No separate conservation of data energy is required.

## When can a mixed detector reach the free minimum?

For a [pure free detector](multiread.md) let $s_i$ be the unique optimizing blank probabilities. Keep $m\ge2$ answers and $0\le\epsilon<1-1/m$. Use the [mixed cost](mixed.md), replacing $I/d$ by the prescribed data state $\rho=\sum_i p_i\rho_i$. All prior weights are positive and $\rho_i$ has support exactly $P_i$. Write $S=\operatorname{ran}B$ for the **initial** detector support. Define
```math
 r(e)=\dim(\Pi_e S),\qquad q_i(e)=\operatorname{rank}(\Pi_e Q_i)
```
using the spectral projectors of $F$. The first is a projected dimension. A single pure blank spread over several energies contributes one at every occupied energy.

**Attainment criterion.** With a freely oriented readout commuting with $F$, and energy conservation at readout time, the free pure value is attainable if and only if
```math
 [G,P_i]=0\quad\text{for every }i,\qquad
 \operatorname{rank}\Pi_e\ge m\,r(e)\quad\text{for every }e.
```
If the ranks per answer and energy are prescribed, replace the last condition by $q_i(e)\ge r(e)$ for all $i,e$, with ranks adding to the available dimension in each block. The result is the same if conservation must hold at every time. The selected conditional operations at this value are still the positive square roots in the many-answer theorem.

**Proof.** Purify $B$ with an inaccessible reference as in the [binary case](mixed.md). The lower bound and equality conditions for the pure apparatus apply. Equating coefficients of the untouched reference in the minimizing endpoint gives, for every $x\in\operatorname{ran} P_i$ and $w\in S$,
```math
 U(T)(x\otimes w)=x\otimes L_i w,\qquad
 L_i=\frac{\cos\delta}{\sqrt{s_i}}Q_i+
     \frac{\sin\delta}{\sqrt{1-s_i}}(I-Q_i),\qquad
 \delta=\arcsin\sqrt\epsilon.
```
The first coefficient exceeds one and the second is less than one. Isometry on $S$ therefore forces $\|Q_i w\|^2=s_i\|w\|^2$. For a unit $w$, the vectors $L_iw,L_jw$ differ whenever $i\ne j$ because their $Q_i$ components have different norms. Taking matrix elements of the conserved quantity between two data branches with this same $w$ gives
```math
 \langle x_i,Gx_j\rangle(1-\langle L_iw,L_jw\rangle)=0.
```
Thus the data labels commute with $G$. In each branch take a data energy eigenvector. Its data state is unchanged, so conservation of the total energy distribution gives $\|\Pi_e L_i w\|=\|\Pi_e w\|$. Since $Q_i$ commutes with $F$, this makes $L_i$ isometric on $\Pi_e S$. Repeating the norm calculation gives $\|Q_i u\|^2=s_i\|u\|^2$ on that space, hence the per-answer dimension bound.

Conversely, inside each energy choose orthonormal vectors $a_{ij}$ for all answers $i$ and $1\le j\le r(e)$ so that the vectors $\sum_i\sqrt{s_i}a_{ij}$ are a chosen orthonormal basis of $\Pi_e S$. This is possible by extending an isometry between orthonormal families. Include $a_{ij}$ in answer $i$ and fill any unused dimensions. In each of the orthogonal $m$-planes use the same branch-controlled rotations as in the pure theorem. They commute with the detector energy and with $G$ on the data, and implement the required path on each support vector by linearity. This includes coherent superpositions across energies. No assumption $[B,F]=0$ was needed.

For example, when a detector starts in a full-rank thermal state in a finite space, $r(e)=\operatorname{rank}\Pi_e$ in every block. The free minimum then fails for every nontrivial question. Exact calibration with changed data can still be possible under different resource assumptions, as in the [maximally mixed example](mixed.md).

## A different threshold for perfect answers

Consider zero error and require **repeatability**. A second use with a fresh blank must give the same answer. Equivalently, for input in branch $i$ the data stay in that branch at readout. This allows the data to change within a branch.

Write $\Pi_e$ for the spectral projections of $F$, $r(e)=\dim(\Pi_e S)$ and $q_i(e)=\operatorname{rank}(\Pi_e Q_i)$. Once $[G,P_i]=0$, let $d_i(g)$ be the multiplicity of eigenvalue $g$ of $G$ in data branch $i$. Extend all three functions by zero elsewhere.

**Criterion.** Such a measurement exists exactly when $[G,P_i]=0$ for every $i$ and
```math
 \sum_g d_i(g)r(\lambda-g)\le
 \sum_g d_i(g)q_i(\lambda-g)
 \qquad\text{for every }i,\lambda.
```
For a free readout seek nonnegative integer ranks $q_i(e)$ adding to $\operatorname{rank}\Pi_e$ at each $e$.

Indeed exact calibration forces the full space $P_i\mathcal H\otimes S$ into the pointer sector $Q_i$ by positivity of the eigenweights of $B$. Taking matrix elements of $L$ between two different branches with the same unit detector input from $S$ gives $P_i G P_j=0$, since the final pointer sectors are orthogonal and reduce $F$. This step uses only exact calibration. For repeatability the target space is $P_i\mathcal H\otimes\operatorname{ran} Q_i$, since the effects of a fresh exact detector are $P_i$.

Project the input space to each total energy $\lambda$. Its image is the orthogonal sum over $g$ of the branch eigenspace tensored with $\Pi_{\lambda-g}S$. Each summand can be obtained separately by choosing a data eigenvector. Thus the left side is the dimension of the projected input, and the right side is the dimension of the allowed output at that energy. Conservation makes the inequalities necessary. They suffice by embedding these spaces isometrically within each total energy, with mutually orthogonal sources and targets for distinct labels. Complete to a unitary in each energy block. Taking a self-adjoint logarithm of the unitary phase in each block supplies a constant generator commuting with $L$ throughout.

## Sharp example including noisy measurements

Let $m\ge2$ and give each data branch two states with energies zero and one. Use detector energies $0,1,2$ with multiplicities $m-1,1,m-1$ and a pure blank at energy one. For a binary question even the **entire detector spectrum is simple**. For uniform allowed error $0\le\epsilon<1-1/m$ set $\beta=\arccos\sqrt\epsilon$. The exact minimum under conservation and commuting readout is
```math
 TA_{\min}=(1-\max_i p_i)\beta^2.
```
Every allowed readout assigns the simple blank level to one label. For an input from any other branch its initial vector is orthogonal to the correct output sector. Its final overlap with that initial vector has magnitude at most $\sqrt\epsilon$, so the required travel angle is at least $\beta$. This proves the lower bound without imposing repeatability.

Assign the blank to a most likely branch and leave that branch untouched. For each other label $i$ assign one detector state at each of energies zero and two, denoted $l_i,h_i$. In the following ordered pairs use constant-speed plane rotations of angle $\beta$, writing the data label, data energy and detector state in that order.
```math
 (|i,0,b\rangle,|i,1,l_i\rangle),\qquad
 (|i,1,b\rangle,|i,0,h_i\rangle).
```
The planes are mutually orthogonal and each has fixed total energy. Every input in a moving branch has squared speed $\beta^2/T^2$ and correct probability $1-\epsilon$. The construction preserves data labels and is repeatable at zero error. It exchanges energy with the data, which is essential here. For instance, with two equally weighted branches and perfect readout, $TA=\pi^2/8$ instead of the unconstrained $\pi^2/16$.

This example distinguishes the dimension needed for perfect repeatability from that needed to reach the free minimum. In particular a simple occupied detector energy precludes the **free pure** value with a commuting readout. This statement compares to the optimum without the mixed-state restriction. The [optimum at a specified mixed state and dimension](mixed.md) can be higher.

## Perfect answers can conceal different data changes

Even at the **exact** constrained optimum we can get different conditional states. Augment each binary data branch above by a two-level register with zero energy. Give both branches equal weight and choose label zero for the simple blank. In the two rotations of branch one, use either
```math
 |1,g,b,z\rangle\longmapsto |1,1-g,\,f_g,z\rangle
 \quad\text{or}\quad
 |1,g,b,z\rangle\longmapsto |1,1-g,\,f_g,1-z\rangle ,
 \qquad f_0=l_1,\quad f_1=h_1 ,
```
where $g,z\in\{0,1\}$ and the register is written last. These are the forward endpoints of right-angle rotations. Each choice still pairs orthogonal states of identical total energy. The two generators have the same spectrum. Both attain $TA=\pi^2/8$, the lower bound for this detector and readout constraint. Both preserve the branch label, are repeatable with a fresh detector and give identical pointer probabilities on every input. With branch one and register zero prepared, reading the register afterwards distinguishes them with certainty.

The register can also be an existing part of the controlled device. Tensor the [joint spin test](fast.md) with the energy ladder. Use $P_1=(I-S_{12})/2$ and replace the register flip by $S_{34}$ on the clicked subspace. Now $p_1=3/8$ for uniform data. The branch-conditioned rotation commutes with all controls and sectors since the added energy factors transform trivially. The same lower bound is attained, with value $3\pi^2/32$, and the two spin expectations remain $1/2$ and zero for the test input in that note. For independent controls use its three-cycle projector and replace the register flip by $L_2$ acting on a second record. The forward pairing may use any unitary on the degeneracy space, with its adjoint for the reverse motion. Here $p_1=1/3$ and the value is $\pi^2/12$. Access to the full second label distinguishes the two updates.

The extra ladder and its exact resonance with the pointer are assumptions. These examples establish a limitation of a proposed cost principle in a finite model. They supply no mechanism for gravity.
