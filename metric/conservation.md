# Which detectors attain the same minimum under energy conservation?

[Minimum motion](action.md) · [Exact checks](check_conservation.py) · [Output](conservation_results.txt)

A detector can conserve total energy and still attain the unconstrained cost for a binary measurement. The decisive issue is which pointer readings are allowed. With a readout that itself commutes with detector energy, every occupied detector energy must have at least two independent states. Allowing a separate readout that mixes energies changes the answer. For example, a nondegenerate qubit with equal initial populations then works.

## Conditions

Keep the [mean cost, binary question and calibration](action.md) with $0\le\epsilon<1/2$. Write $P_0,P_1$ for the two data projectors, $p=\operatorname{rank}(P_1)/d$, $q=1-p$, $\delta=\arcsin\sqrt\epsilon$ and $D=\pi/2-2\delta$. The detector now has any finite dimension at least two, pure blank $b$ and freely chosen complementary orthogonal readout projectors $Q_0,Q_1$. Any auxiliary memory is counted in that detector, including its motion. Take a given additive conserved quantity
```math
 L=G\otimes I+I\otimes F,\qquad F=\sum_e e\Pi_e,
 \qquad w_e=\|\Pi_e b\|^2 ,
```
with $G,F$ self-adjoint and $\Pi_e$ the distinct spectral projections. In energy language $L$ is the bare energy, distinct from the generator charged by the cost. Require $[U(T),L]=0$. The results are identical if this must hold at every time.

**Theorem.** The unconstrained value $TA=pqD^2$ can be attained precisely when $[G,P_1]=0$ and the relevant condition below holds.

* **Readout commutes with detector energy**, $[Q_i,F]=0$. Each $e$ with $w_e>0$ has $\operatorname{rank}\Pi_e\ge2$.
* **Readout unrestricted.** Let $S$ be the set of energies whose eigenspace is one dimensional. Signs $s_e\in\{-1,1\}$ must exist with
```math
 \left|\sum_{e\in S}s_e w_e\right|\le\sum_{e\notin S}w_e .
```

The conservation law here applies to the coupling. A readout mixing detector energies might require a further resource. For background on the distinction, see the [Wigner–Araki–Yanase theorem and Yanase condition in Loveridge and Busch, p. 4](https://arxiv.org/pdf/1012.4362#page=4). The result here concerns saturation of a specified cost, including imperfect calibration. Failure of saturation by itself does not exclude other measurements.

## Why the conditions are necessary

Use $\theta_i=\arccos\|Q_i b\|$. The same angle bound as for a qubit applies by Cauchy–Schwarz on the **two ranges** of $I\otimes Q_i$. At equality put $a_i=Q_i b/\|Q_i b\|$. Both projections of the blank are nonzero since $\theta_0=\delta+pD$ and $\theta_1=\delta+qD$. Saturating the bound forces each nonzero final component for every branch basis vector $x$ to be a positive multiple of $x\otimes a_j$ in range $j$. Thus for unit inputs $x\in\operatorname{ran}P_i$,
```math
 U(T)(x\otimes b)=x\otimes y_i,\qquad
 y_0=b\cos(pD)-c\sin(pD),\qquad y_1=b\cos(qD)+c\sin(qD),
```
where $c=-a_0\sin\theta_0+a_1\cos\theta_0$ is unit and orthogonal to $b$. Indeed $y_i=\cos\delta\,a_i+\sin\delta\,a_{1-i}$. This also shows that extra pointer dimensions alone preserve the conditional rule.

Taking the matrix element of $L$ between prepared inputs $x_0,x_1$ from the two different branches gives
```math
 \langle x_0,Gx_1\rangle
 =\langle x_0,Gx_1\rangle\langle y_0,y_1\rangle
 =\langle x_0,Gx_1\rangle\cos D .
```
Thus $[G,P_1]=0$ since $D>0$. In each branch take $x$ to be a $G$ eigenvector. Its data energy is unchanged, so conservation of the full distribution of $L$ gives $\|\Pi_e y_i\|^2=w_e$ in each branch. Put $b_e=\Pi_e b$ and $c_e=\Pi_e c$. For $s=-pD,qD$ this says
```math
 (\|c_e\|^2-w_e)\sin^2 s+2\operatorname{Re}\langle b_e,c_e\rangle\sin s\cos s=0.
```
Dividing by $\sin^2 s$ gives two distinct cotangents of opposite signs. Consequently
```math
 \boxed{\|c_e\|^2=w_e,\qquad \operatorname{Re}\langle b_e,c_e\rangle=0.}
```

When $Q_i$ commute with $F$, the two vectors $\Pi_e a_0,\Pi_e a_1$ are orthogonal. Since the transformation between $b,c$ and $a_0,a_1$ is real, $\langle b_e,c_e\rangle$ is real as well and must vanish. This requires dimension at least two in each occupied block.

Without that restriction write $\langle b_e,c_e\rangle=i t_e w_e$ with $t_e\in[-1,1]$ for occupied blocks. In a one-dimensional block $t_e=\pm1$. Orthogonality of $b,c$ gives $\sum_e t_e w_e=0$, implying the stated sign condition.

## Attainment by a constant generator

For commuting readout take $t_e=0$ on every occupied block. For unrestricted readout use the chosen signs and choose $t_e\in[-1,1]$ on the remaining blocks to cancel their signed sum. In each occupied block let $u_e=b_e/\sqrt{w_e}$. With any orthogonal unit $v_e$ in the same block when needed, put
```math
 c_e=\sqrt{w_e}\left(i t_e u_e+\sqrt{1-t_e^2}\,v_e\right).
```
Omit the second term when its coefficient vanishes and set unoccupied components to zero. Then $c=\sum_e c_e$ is a unit vector orthogonal to $b$. Choose
```math
 a_0=b\cos\theta_0-c\sin\theta_0,\qquad a_1=b\sin\theta_0+c\cos\theta_0.
```
For unrestricted readout take the projection onto $a_0$ and its complement. For commuting readout project onto the span of all $\Pi_e a_0$ and its complement. The construction with $t_e=0$ makes these components orthogonal to $\Pi_e a_1$ in every block.

On $\operatorname{span}(b_e,c_e)$ set $K b_e=c_e$, $K c_e=-b_e$. This is consistent even when $c_e=\pm i b_e$. It is skew-adjoint since the norms agree and the inner product is imaginary. Set $K=0$ on the remaining directions. Then $[K,F]=0$ and the unitary path
```math
 U(t)=P_0\otimes\exp(-pDtK/T)+P_1\otimes\exp(qDtK/T)
```
commutes with $L$ at every time and follows the minimizing arcs. It respects any additional data controls commuting with $P_1$.

## What the blank supplies

* A detector prepared in a single nondegenerate energy eigenstate cannot attain this cost, even with unrestricted readout. A twofold degeneracy at that same energy suffices for commuting readout if the data condition holds.
* For a nondegenerate qubit, unrestricted readout works exactly when the two energy populations are equal, subject to the same data condition. The generator can use opposite phases on the two energy levels. The resulting pointer basis mixes the levels.
* Auxiliary energy levels count only through the combined $F$. For example two nondegenerate qubits with identical gaps have a two-dimensional one-excitation eigenspace. Starting from one excitation permits the commuting construction. An auxiliary system supplied in a coherent superposition does not help if even one occupied combined energy remains simple and the readout must commute with $F$.

The freedom to choose the readout includes access to the entire detector. A designated output qubit with a fixed energy readout or a battery required to return unchanged would be additional restrictions. The result supplies neither the measured question nor a reason to minimize the cost.

The [partition calculation](partition.md) gives a constrained optimum when no energy is exchanged. With [energy exchange](exchange.md), even perfect repeatability need not select a unique update. For [more than two outcomes](arcparity.md) conservation at all times can give a different answer from conservation at just the end.
