# Even the fastest calibrated readout leaves the dynamics open

[Exact checks](check_fast.py) · [Results](fast_results.txt) · [Earlier detector](program.md)

A two-level pointer is minimal for a perfectly distinguishable binary answer. Even with that pointer, a time-independent Hamiltonian, exact control symmetry, repeatability and the shortest possible readout time for the specified energy bound, **two detectors can leave distinguishable states after the same answer**. Both preserve all information jointly. This holds under joint controls and, with another observable, under independent controls.

## All fastest couplings on the click subspace

Use the [canonical signs](overlap.md#1-the-full-multiplication-defect-and-an-upper-bound) depending only on designated coarse directions. Use a finite data space and an orthogonal projector $P$ with both outcomes possible. Write $C=\operatorname{ran}P$. The pointer starts at $|0\rangle$. Calibration and repeatability mean that the motion at readout sends $C\otimes|0\rangle$ into $C\otimes|1\rangle$ and $C^\perp\otimes|0\rangle$ into itself. Measuring again with a fresh pointer gives the same answer. We leave open the change of data within each eigenspace. Controls and sector projections commute with $P$ and the Hamiltonian, and the pointer has trivial control action.

Choose energy units with $\hbar=1$. After removing a scalar energy, let $\|H\|\le g$ with $g>0$. For each unit vector $x\in C\otimes|0\rangle$, readout at time $T$ requires
```math
 0=\operatorname{Re}\langle x,e^{-iTH}x\rangle=\langle x,\cos(TH)x\rangle .
```
Thus $T\ge\pi/(2g)$ by strict positivity below that time. At equality, the spectral support of each such $x$ lies at $\pm g$, so $H^2x=g^2x$ and $e^{-iTH}x=-iHx/g$. The operator $H/g$ therefore takes the ready copy of $C$ isometrically onto the clicked copy. Its reverse action is the adjoint. In pointer order the restriction to these two copies is exactly
```math
 H_V=g\begin{pmatrix}0&V^*\\ V&0\end{pmatrix}
```
for a unitary $V$ on $C$ commuting with all the restricted controls and sector projections. Conversely **every** such $V$ works by extending $H_V$ by zero on the two copies of $C^\perp$. This extension has eigenvalues $+g,-g$ each with multiplicity $\dim C$ and zero otherwise. For every data input $\psi$ the probability of a click at any time $t$ is $\sin^2(gt)\|P\psi\|^2$, independent of $V$. At readout the unnormalized clicked state is $-iVP\psi$.

## A clock-dependent interaction cannot beat this time

For the estimates on vectors, fix the phase convention so the bound holds on the actual generator used in the evolution. Removing a scalar from the Hamiltonian requires rephasing the entire trajectory consistently.

Even a piecewise continuous $H(t)$ with $\|H(t)\|\le g$ has the same speed limit. Let $x$ be a unit vector in the ready copy of $C$ and $y(t)$ its evolution, with $v=y(T)$ in the clicked copy. Regard the Hilbert space as real with inner product $\operatorname{Re}\langle\cdot,\cdot\rangle$. The spherical angle traversed on any interval is at most $g$ times its duration. Indeed, for a fixed unit vector $u$ the derivative of $a=\operatorname{Re}\langle u,y\rangle$ is bounded in absolute value by $g\sqrt{1-a^2}$ by projecting $u$ perpendicular to $y$. Apply the chain rule to $\arccos((1-\epsilon)a)$ and send $\epsilon$ to zero from above. Since the endpoint angle is $\pi/2$, this proves the bound.

More precisely let $gT=\pi/2+\delta$ with $0\le\delta\le\pi/2$. For $s=gt\in[0,\pi/2]$ compare to both endpoints to get
```math
 \operatorname{Re}\langle x,y(t)\rangle\ge\cos s,\qquad
 \operatorname{Re}\langle v,y(t)\rangle\ge\sin(s-\delta).
```
Consequently
```math
 \|y(t)-x\cos s-v\sin s\|^2
 \le 2\sin s\,\big(\sin s-\sin(s-\delta)\big)\le2\delta .
```
This holds in operator norm on the ready copy of $C$, since $v$ depends linearly on $x$. The shortest trajectory is thus determined on that input space **once its endpoint map is supplied**. The endpoint map itself still admits every choice constructed above.

## Two operational tests

* **Joint controls.** Number the four slots of the [fourfold type](lifts.md) from 1 through 4. Let $S_{ij}$ exchange only their spin factors. Every such exchange commutes with the common spin action, leaving record labels and phases alone. The slots are distinguishable, with no exchange restriction on their states. Set $P=(I-S_{12})/2$. Compare $V=I$ and $V=S_{34}|_C$. Both conserve the same bare energy $aP+bS_{34}$ with a degenerate pointer, since the coupling commutes with it. For the clicked input
```math
 (e_1\otimes e_2-e_2\otimes e_1)/\sqrt2\ \otimes e_1\otimes e_3
```
in an orthonormal spin basis, the control-invariant observable $S_{13}$ has expectation $1/2$ after the first readout and $0$ after the second. Indeed the first spin has equal weights on $e_1,e_2$ and the third is independently $e_1$ or $e_3$. If a test also has to commute with $P$, compress the observable to $PS_{13}P$. Its expectations on the clicked states are unchanged. The readouts differ even with every arithmetic label left untouched.
* **Independent or joint controls.** The same spin exchange need not commute with separately addressed rotations. Instead let $L$ multiply a primitive pair by two in a single [168-state record](../arithmetic/README.md), retaining its projective direction modulo 49 and changing its pair modulo seven up to sign. Its 56 cycles have length three since $2^3=1\pmod 7$ and $2,4\ne\pm1\pmod 7$. It commutes with every linear request and preserves the coarse directions used for [phase corrections](overlap.md). On two slots use $P=(I+L_1+L_1^2)/3$ and $V=I$ or $L_2|_C$. Both conserve $aP+b(L_2+L_2^*)$ with a degenerate pointer. Prepare a normalized uniform sum on one cycle of slot one and a known record label on slot two. Both click with certainty. Reading the full second label distinguishes the implementations perfectly. This test allows coherent superpositions of record labels and access to individual labels. Reading only the coarse directions would miss the difference.

In the second example one can also test the couplings with only pointer access, provided one can stop a coupling halfway and reverse the reference coupling. Take the maximally mixed state on $C$, evolve for $T/2$, then reverse the $V=I$ motion for $T/2$. The amplitude operator for returning to the blank is $(I+V)/2$ on $C$. The probability is $(1+\operatorname{Re}\operatorname{tr}_C(V)/\dim C)/2$, equal to one for the reference and one half for $L_2$ since the cycles are fixed-point free. This is a test of the intermediate dynamics.

## Where uniqueness starts

Demanding preservation of every pure state within each outcome, up to phase, forces the corresponding data unitary to be scalar on that eigenspace. Apply linearity to sums of basis vectors. This fixes the conditional state rule, while relative phases remain accessible in a coherent experiment before the pointer is read. Even that condition leaves the full generator open, for example on the unused copy $C^\perp\otimes|1\rangle$.

There is a second way to obtain uniqueness. [Allow a free readout basis and minimize the joint motion](action.md). The distinction matters because the blank here coincides with the no-click outcome. The clicked branch always has to travel a right angle, regardless of its destination within the clicked subspace.

These examples allow additional couplings beyond the request words. The bare energies are chosen observables conserved by the couplings. No locality, universal interaction, irreversible outcome, stress tensor or spacetime dynamics follow from these finite experiments.
