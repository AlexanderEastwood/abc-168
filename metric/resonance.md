# When coherence can lower the cost of a perfect measurement

[Exact checks and numerical illustration](check_resonance.py) · [Output](resonance_results.txt) · [Energy model](energyblocks.md#perfect-readout-can-cost-more-motion)

In the [two-direction experiment](energyblocks.md), a perfect detector can preserve every state of a definite label at the endpoint and still exploit the data's internal energy coherence during the measurement. This can lower the cost while leaving the calibration, the blank probabilities and the detector multiplicities unchanged.

Use the final section of the energy model, including a pure blank, equal label priors, conservation of additive energy throughout and a covariant projective readout that may mix energies. Require the final state on each definite label $i$ to be $x\otimes y_i$ for every input $x$ there. Take the duration to be one by rescaling time, so the cost below equals the original duration times the [integrated mean squared speed](multiread.md). The detector controls fix the blank and preserve detector energy. The data energy commutes with the label projections. For the criterion assume also that the data controls preserve the data energy.

## A criterion at fixed allocation

Fix a feasible allocation of the four sectors among the occupied energies under the given multiplicity cap. Let $p_e$ be the blank probabilities, $E_e$ the pointer energy projections and $\lambda_{e\varnothing}$ the amounts of the single uniform unit allocated to the energies. In particular $0\le\lambda_{e\varnothing}\le 64p_e$. Set
```math
 d_e=\arccos^2\sqrt{\frac{\lambda_{e\varnothing}}{64p_e}},\qquad
 C=\sum_e p_e d_e .
```
For this proof the column space is the span of all data vectors tensored with the normalized blank components $u_e=E_e b/\sqrt{p_e}$. Write $D$ for the operator multiplying each such column by $d_e$.

Average the prepared density $\rho\otimes |b\rangle\langle b|$ over the simultaneous control group, using the compact closure if needed. Then discard matrix entries between different **total** energies. Call this density $M$. Both steps leave the cost of every allowed motion unchanged because $\dot U^*\dot U$ commutes with the controls and total energy. The column space is invariant under these symmetries. The original data density is block diagonal in the labels, which the controls permute. Both $M$ and $D$ therefore preserve labels, commute with total energy and are control invariant. Every companion fixes each $u_e$, so the matrices in the column basis depend only on the data, data controls, occupied energies, blank weights and allocation.

**The independent rotations minimize cost at this allocation exactly when $[M,D]=0$.** Their cost is $C$. Here we optimize over all allowed detector realizations of the allocation. The independent rotations are those in the [explicit construction](energyblocks.md#perfect-readout-can-cost-more-motion) with nonnegative square roots. The criterion also applies with that construction's endpoint fixed, without asserting optimality for arbitrary prescribed endpoint vectors. In particular the earlier formula still holds with coherent data if no pair of distinct data energies within a label has a difference matching a nonzero difference of occupied detector energies.

To prove the lower bound in the commuting case, take a common orthonormal eigenbasis for $M,D$, total energy and the labels on the column space. In a basis vector of total energy $z$ and label $i$, write the components as $x_e\otimes u_e$ where $x_e$ has data energy $z-e$. Conservation and the endpoint condition force each component to end at $x_e\otimes E_e y_i/\sqrt{p_e}$. Indeed one obtains this by projecting the endpoint for $x_e\otimes b$ onto total energy $z$. Distinct data energies are orthogonal. All nonzero components have the same $d_e=d$, and the [uniform-sector bound](energyblocks.md#perfect-readout-can-cost-more-motion) gives an endpoint overlap of modulus at most $\cos\sqrt d$ in each normalized component. The same bound holds for the whole vector by averaging with weights $\|x_e\|^2$. Thus squared spherical distance gives cost at least $d$ on this vector. Averaging gives $\operatorname{tr}(MD)=C$.

For the converse let $X(t)$ be the columns of the original independent rotations. Take the columns in a data energy basis respecting the labels. Their rotation planes are mutually orthogonal, with stationary columns orthogonal to all these planes, so $X^*\dot X=0$ and $\dot X^*\dot X=D$. Put $K=[M,D]$ and $f(t)=t(1-t)$. Precompose the motion on the column space by $R(t)=\exp(s f(t)K)$ and use identity on its orthogonal complement. The additional rotation commutes with the simultaneous controls and total energy, and is identity at both endpoints. It may temporarily exchange energy between the data and detector. The cost becomes
```math
 C(s)=\int_0^1\operatorname{tr}\left(M(R^*DR+\dot R^*\dot R)\right)\,dt,
 \qquad C'(0)=\tfrac16\operatorname{tr}(K^2)
 =-\tfrac16\|K\|_{\rm HS}^2 .
```
Indeed the derivative of $R^*DR$ at zero is $f(t)[D,K]$, and $K$ is skew-adjoint. Any nonzero commutator yields a strict improvement for sufficiently small positive $s$. This criterion concerns a fixed allocation. A strict improvement at an allocation minimizing the old formula disproves that formula for the coherent input.

## A resonant doublet

Use occupied detector energies zero and one with probabilities $p=49/64$ and $q=15/64$, and largest energy multiplicity 50. The [allocation is forced](energyblocks.md#perfect-readout-can-cost-more-motion). The mixed sector goes to zero and the uniform, row and column sectors to one. In each label take two data states of energies one and zero, in that order. The controls permute labels and leave this doublet unchanged. The conditional density in each label is
```math
 \begin{pmatrix}1/2&1/4\\1/4&1/2\end{pmatrix}.
```
It has full support. In total energy one the two columns in each label have speeds $a=\pi/2$ and $b_1=\arccos(1/\sqrt{15})$. Their density, omitting the common label weight, has diagonal $p/2,q/2$ and off-diagonal $c=\sqrt{pq}/4$. Thus the commutator is nonzero.

For an explicit saving, precompose on these columns by the usual counterclockwise rotation through $\phi=h t(1-t)$ with $h=1/32$, using identity elsewhere. The change in the cost integrand, summed over labels, is
```math
 (a^2-b_1^2)\left(\frac{q-p}{2}\sin^2\phi-2c\sin\phi\cos\phi\right)
 +\frac{\dot\phi^2}{2}.
```
Since $\sin\phi\cos\phi\ge\phi/2$ on this interval, the integrated change is at most $h(h-(a^2-b_1^2)c)/6$, strictly negative. Indeed $a-b_1=\arcsin(1/\sqrt{15})>1/4$, $a+b_1>3/2$ and $c>1/10$, giving a saving strictly greater than $1/30720$. The numerical path cost is about 2.290420, compared with 2.291093 for independent rotations. Thus the conserving path beats the earlier expression while producing exactly the same perfect measurement. Separate conservation of the two energies during the motion would forbid this change of columns. The example gives a strict saving, without determining the new global minimum.

## Why coherence also matters for the exchange bound

The [sharp exchange cost](disturb.md) assumes that the conditional input states commute with the data energy. Even its optimized value can be beaten without that assumption. Denote its minimizing parameter by $x_*$ and the two block rotation angles by
```math
 a=\arccos\sqrt{x_*/49},\qquad
 b_1=\arccos\sqrt{(1-36x_*/35)/15}.
```
They satisfy $a>b_1$. Indeed at the interior point where both square-root arguments agree, $C'(x)=(1-36/35)f'(x/49)/64>0$. The minimum lies strictly to its left.

Use the exchange construction at $x_*$ on two disjoint internal doublets with data energies $(0,2)$ and $(1,3)$ in each label. The second doublet uses the same rotations with both energies shifted up by one. The doublets stay orthogonal, so the rotations still act on mutually orthogonal planes. The readout, pointer multiplicities and repeatability are unchanged. In each label give the four data energies equal probabilities and add off-diagonal entries $1/8$ between zero and one. This density has eigenvalues $1/8,3/8,1/4,1/4$.

Repeat the preceding precomposition on the two input columns with data and detector energy pairs $(1,0)$ and $(0,1)$ in each label. Both have total energy one. In this order their compressed density has diagonal $p/4,q/4$ and off-diagonal $c=\sqrt{pq}/8$, omitting the label weight. Set $h=(a^2-b_1^2)c$ and $\phi=h t(1-t)$. The integrated change in cost is
```math
 \int_0^1\left[(a^2-b_1^2)\left(\frac{q-p}4\sin^2\phi-2c\sin\phi\cos\phi\right)
 +\frac{\dot\phi^2}4\right]dt\ \le\ -\frac{h^2}{12}<0.
```
Here $0\lt h\lt 1$ gives $\sin\phi\cos\phi\ge\phi/2$. The extra rotation is identity at the endpoints and commutes with the controls and total energy. The coherent input therefore lowers the cost strictly below the sharp exchange bound for commuting inputs, even though the label remains repeatable. This example gives an upper bound on the new minimum. The computation gives a saving of roughly $6.39\times10^{-8}$, with the strict sign proved analytically.
