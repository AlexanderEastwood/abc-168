# Approximate conservation at two times and the minimum detector size

[Exact checks](check_robustodd.py) · [Results](robustodd_results.txt) · [Exact parity theorem](arcparity.md)

Work in finite dimension and require calibration on every unit input of each label. Use the [many-answer experiment](multiread.md) with an odd number $m\ge3$ of equally probable answers, a pure detector blank $b$ and worst-case calibration error at most $\epsilon<1-1/m$. The pointer projections may mix energies. We charge only the motion on prepared inputs. Let $L=G\otimes I+I\otimes F$, with data energy $G$ commuting with the data labels. Assume the detector energy $F$ has simple spectrum with minimum gap $\Delta>0$. Put
```math
 \gamma=\arccos(1/\sqrt m)-\arcsin\sqrt\epsilon,\quad
 E=TA-\gamma^2,\quad
 h=\frac{1}{\Delta}\max_{t\in\{T/2,T\}}\|[U(t),L]\|_{\rm op}.
```
Here $\alpha=\sqrt{m(1-\epsilon)}$ and $E$ is excess over the minimum in the absence of energy constraints. If each conditional data state $\rho_i$ commutes with $G$, then
```math
 \boxed{\sqrt{\alpha E}+2h\ \ge\ \frac{1-\cos\gamma}{28m}.}
```
The constants do not depend on either Hilbert space dimension, the range of the energies, or the gaps in $G$. For general full-support branch states replace $E$ inside the square root by $E/\tau$, with $\tau=\min_i d_i\lambda_{\min}(\rho_i|_{P_i})$ and $d_i=\operatorname{rank} P_i$. If $\|[H(t),L]\|_{\rm op}\le\eta$ throughout, then $h\le T\eta/\Delta$ by integrating the derivative of $U(t)^* L U(t)$.

Thus even checking the coupling at just two times forces a strictly positive cost penalty under sufficiently accurate conservation. [Checking only the endpoint](arcparity.md) can miss it. The estimate is conservative. There is also a [stronger endpoint test](#a-readout-that-commutes-with-detector-energy) for energy-compatible readouts. The estimates before the final parity step work for even $m$ as well, giving a [robust version of the fourteen-level threshold](#stability-of-the-fourteen-level-threshold) when $m=8$.

## Stability of the prepared arcs

First suppose each branch state commutes with $G$. Write time in units of $T$, so that the mean integrated squared speed on $[0,1]$ equals $TA$. Average uniformly over branches and, within a branch, over a simultaneous eigenbasis of $G,\rho_i$ weighted by the probabilities in $\rho_i$. Denote this average by $\mathbb E$. For one such data vector $x$ in branch $i$ set
```math
 y(t)=U(Tt)(x\otimes b),\quad
 c_i=\frac{m Q_i b-b}{\sqrt{m-1}},\quad
 z_i(t)=b\cos(\gamma t)+c_i\sin(\gamma t),\quad
 d(t)=y(t)-x\otimes z_i(t),
```
where $Q_i$ are the actual detector projections. Even when the initial probabilities differ, $\sum_i c_i=0$ and $\mathbb E\|c_i\|^2=1$. Hence $\mathbb E\|z_i(t)\|^2=1$ and $\mathbb E\|z_i'(t)\|^2=\gamma^2$. The individual comparison arcs need not be normalized.

Recall $\alpha=\sqrt{m(1-\epsilon)}$, $\beta=\sqrt{m\epsilon/(m-1)}$, so $\alpha>1>\beta$ and
```math
 z_i(1)=\alpha Q_i b+\beta(I-Q_i)b.
```
The endpoint calibration implies
```math
 2\big(\cos\gamma-\mathbb E\operatorname{Re}\langle y(0),y(1)\rangle\big)
 \ \ge\ \mathbb E\|d(1)\|^2/\alpha.
```
Indeed expand the squared difference of the correct components divided by $\alpha$ and the wrong components divided by $\beta$. The terms from $y(1)$ sum to at most $(1-\epsilon)/\alpha+\epsilon/\beta=\cos\gamma$ because its wrong probability is at most $\epsilon$. The terms from $z_i(1)$ average to $\alpha/m+\beta(1-1/m)=\cos\gamma$, and the cross terms give the displayed inner product. For $\beta=0$ omit both zero wrong components. A path of unit vectors has energy at least the squared real spherical angle between endpoints. The tangent bound for $\arccos^2 u$ at $u=\cos\gamma$ now gives $\mathbb E\|d(1)\|^2\le\alpha E$. This function is convex since $\sin v-v\cos v\ge0$ for $v\in[0,\pi]$.

Expansion of the speed and integration by parts give
```math
 E=\mathbb E\int_0^1(\|d'\|^2-\gamma^2\|d\|^2)dt+
 2\mathbb E\operatorname{Re}\langle d(1),x\otimes z_i'(1)\rangle.
```
Here $z_i''=-\gamma^2 z_i$ and the equal mean squared norms of $y$ and $z_i$ give $2\mathbb E\operatorname{Re}\langle d,x\otimes z_i\rangle=-\mathbb E\|d\|^2$. Set
```math
 w(t)=d(t)-\frac{\sin(\gamma t)}{\sin\gamma}\,d(1).
```
Then $w$ vanishes at both ends. Substituting into the integral, the cross terms vanish by integration by parts and the sine term contributes $\gamma\cot\gamma\,\mathbb E\|d(1)\|^2$. This cancels the term with $z_i(1)$ in the boundary expression since $z_i'(1)=\gamma(\cos\gamma\,z_i(1)-b)/\sin\gamma$. The endpoint inequality thus gives
```math
 E\ge\mathbb E\int_0^1(\|w'\|^2-\gamma^2\|w\|^2)dt+
 \frac{\gamma}{\alpha\sin\gamma}\mathbb E\|d(1)\|^2.
```
Write $J=\mathbb E\int_0^1\|w'\|^2dt$. Since $w(t)$ is the integral of $w'(s)$ against $1_{s\le t}-t$, Cauchy–Schwarz gives $\mathbb E\|w(t)\|^2\le t(1-t)J$. Integration and $\gamma^2<3$ yield
```math
 E\ge J/2+\mathbb E\|d(1)\|^2/\alpha .
```
At the midpoint $\sin^2(\gamma/2)/\sin^2\gamma\le1/2$. Hence $\mathbb E\|d(1/2)\|^2\le J/2+\mathbb E\|d(1)\|^2$. Since $\alpha\ge1$, the mean squared deviation at either test time is at most $\alpha E$.

For noncommuting branch states take a uniform average in a data energy eigenbasis on each branch. If $\tau<1$, the original input ensemble is a mixture of these uniform densities of weight $\tau$ and residual densities of weight $1-\tau$ with the same branch priors. The residuals also obey the lower bound $TA\ge\gamma^2$ by the sphere inequality and convexity in the [many-answer proof](multiread.md#proof), even for singular residual states. Thus the uniform ensemble has excess at most $E/\tau$.

## What approximate conservation controls

Fix either test time in the rescaled coordinates. Compress $U(Tt)$ to the same data vector $x$, giving a detector contraction $B$. Since $x$ is an energy eigenvector, $\|[F,B]\|_{\rm op}\le h\Delta$. Write $B_0$ for its diagonal in energy order. Then
```math
 \|B-B_0\|_{\rm op}\le2h.
```
Indeed for every row the absolute off-diagonal row sum is bounded by the row norm of $[F,B]$ times a factor of at most $(2\sum_{j\ge1}j^{-2})^{1/2}/\Delta\le 2/\Delta$ by Cauchy–Schwarz and the gap. The same holds for columns. The two bounds imply the operator estimate by weighted Cauchy–Schwarz.

In detector energy coordinates $|B_0 b|^2\le|b|^2$ entrywise and $\|z_i(t)-B_0 b\|\le\|d(t)\|+2h$. Cauchy–Schwarz therefore bounds the mean $\ell^1$ difference of $|z_i(t)|^2$ and $|B_0 b|^2$ by $2(\sqrt{\alpha E}+2h)$. The mean total mass of $|z_i(t)|^2$ is one. Thus the mean deficit of $|B_0 b|^2$ relative to $|b|^2$ has the same upper bound. Consequently
```math
 \mathbb E\big\||z_i(t)|^2-|b|^2\big\|_1\le D=4(\sqrt{\alpha E}+2h).
```

## Rounding to signs

In each energy coordinate put $A_i=|c_i|^2-|b|^2$ and $B_i=\operatorname{Re}(\overline b c_i)$. Write $D_1,D_2$ for $|z_i(t)|^2-|b|^2$ at times $1/2,1$. The two equations give
```math
 (1-\cos\gamma)A_i=D_2-2\cos\gamma\,D_1,\qquad
 \sin\gamma\, B_i=D_1-(1-\cos\gamma)A_i/2 .
```
Thus the mean $\ell^1$ norms of $A_i,B_i$ are at most $3D/(1-\cos\gamma)$ and $5D/(2\sin\gamma)$ respectively. In each coordinate choose $\sigma_i=\pm1$ so that $\sigma_i\operatorname{Im}(\overline b c_i)\ge0$. Then
```math
 |b|\,|c_i-\mathrm{i}\sigma_i b|\le |A_i|+\sqrt2\,|B_i|.
```
To see it, when $b\ne0$ rotate $b$ onto the positive real axis. At fixed modulus the distance of $c_i$ to the nearer imaginary direction of the same modulus is at most $\sqrt2$ times its absolute real part. Correcting the modulus costs at most $|A_i|/|b|$.

Since the tangents sum to zero and an odd number of signs cannot sum to zero, summing this inequality over branches and energies gives
```math
 1\le mD\left(\frac3{1-\cos\gamma}+\frac5{\sqrt2\sin\gamma}\right)
 \le\frac{7mD}{1-\cos\gamma}.
```
Substituting the bound on $D$ proves the claim.

## Why the gap cannot be dropped

Use $m$ detector basis vectors, their uniform superposition as blank, and the exact optimal controlled rotations toward those vectors. Take $G=0$ and $F$ diagonal with distinct entries in $[0,\xi]$ in that basis. At every time $\|[U,L]\|_{\rm op}\le\xi$ by subtracting $\xi I/2$ from $L$. The pointer readout even commutes with $F$. As $\xi$ tends to zero the free value remains attained while absolute nonconservation becomes arbitrarily small. This example also satisfies $\|[H,L]\|_{\rm op}\le\xi\gamma/T$ with the constant controlled generator.

## A readout that commutes with detector energy

If the final readout projections commute with $F$, the endpoint alone suffices for **every** number $m\ge2$ of answers. Under the same assumptions, with $h_T=\|[U(T),L]\|_{\rm op}/\Delta$ and the same $E/\tau$ convention for noncommuting branch states,
```math
 1-\epsilon\le(1/\sqrt m+2h_T)^2+\alpha E.
```
Indeed write $y(1)=x\otimes B b+y_\perp$ with the second vector orthogonal to the whole subspace $x\otimes\mathcal H_{\rm detector}$. Its squared norm is at most $\|d(1)\|^2$. The readout preserves this orthogonal decomposition. Each $Q_i$ is diagonal by simplicity of $F$, so $\|Q_i B b\|\le\|Q_i b\|+2h_T$ by the compression estimate. Square, average and use $\mathbb E\|Q_i b\|^2=1/m$ and the endpoint bound. Neither step requires odd parity.

The same proof allows **approximate** commutation of the pointer projections. With $h_R=\max_i\|[Q_i,F]\|_{\rm op}/\Delta$, replace $2h_T$ by $2h_T+4h_R$. The row and column estimate puts $Q_i$ within $2h_R$ of its diagonal part. That part commutes with $B_0$, hence $\|[Q_i,B_0]\|_{\rm op}\le4h_R$. Apply this to $b$ and use that $B_0$ is contractive.

## Stability of the fourteen-level threshold

For $m=8$, suppose the pure blank has nonzero amplitudes at **at most thirteen** detector energies. Extra unoccupied levels are allowed. Keep the same simple spectrum, gap and other hypotheses, again replacing $E$ by $E/\tau$ for noncommuting branch states. Then
```math
 \boxed{\sqrt{\alpha E}+2h\ge (1-\cos\gamma)/88000.}
```
The constant is conservative. This is a quantitative version of the [fourteen-level obstruction](levels.md).

The stability and rounding estimates before using odd parity still hold. Put $u=D/(1-\cos\gamma)$ and let $r_i=c_i-\mathrm{i}\sigma_i b$ coordinatewise. Define $a_i=\sum_e |b(e)|\,|r_i(e)|$, summing over detector energies. Since $\sin\gamma\ge1-\cos\gamma$, the bounds on the two reconstructed quantities and the rounding inequality give
```math
 \sum_i\|A_i\|_1\le24u,\qquad \sum_i\|B_i\|_1\le20u,\qquad
 \sum_i a_i\le(24+20\sqrt2)u\le56u .
```
Expanding $\|c_i\|^2$ about $\mathrm{i}\sigma_i b$ gives $\sum_i\|r_i\|^2\le24u+2\sum_i a_i\le136u$.

Sample energy $e$ with probabilities $|b(e)|^2$, denoting this expectation by $\mathbb E_b$. The scalar $t_i=\langle b,c_i\rangle$ is real by the formula for $c_i$. Hence $|\mathbb E_b\sigma_i|\le a_i$ and $|t_i|\le\|B_i\|_1$. For distinct $i,j$, orthogonality of $Q_i b,Q_j b$ gives
```math
 \langle c_i,c_j\rangle=-1/7-(t_i+t_j)/\sqrt7 .
```
Substituting the rounded vectors in this inner product makes an error at most $a_i+a_j+(\|r_i\|^2+\|r_j\|^2)/2\le124u$. Thus $|\mathbb E_b\sigma_i\sigma_j+1/7|\le132u$.

Since $\sum_i c_i=0$, the expectation $\mathbb E_b|\sum_i\sigma_i|$ is at most $\sum_i a_i$. Every unbalanced list has sum of magnitude at least two. Replace such lists by a fixed balanced one. Their total probability is at most $28u$, so every first or pair moment changes by at most $56u$. The resulting random balanced list $X$ still has at most thirteen atoms, with first moments within $200u$ of zero and pair moments within $200u$ of $-1/7$.

For any atom $x$ put $Z=x\cdot X$. Then $|\mathbb E_b Z|\le8\cdot200u$ and $\mathbb E_b Z^2\le64/7+56\cdot200u$. By nonnegativity of $Z(Z+4)$ the atom has probability at most
```math
 (64/7+88\cdot200u)/96\le2/21+184u .
```
Each pair is simultaneously positive with probability at least $3/14-150u$. If $u<1/22000$ this exceeds twice the atom bound, since $518/22000<1/42$. All 28 pairs would need at least three lists each. Thirteen lists supply only $13\cdot6=78$ occurrences, a contradiction.

Without the support restriction, still replace every unbalanced list by the same balanced list. Each energy thus carries a single list, though several energies can give the same one. The same argument bounds the blank probability $\zeta$ outside **any** thirteen energy levels, even when more levels are occupied. Among the thirteen corresponding rounded lists, some pair occurs together positively at most twice. The other levels can contribute at most $\zeta$ to that event. Hence
```math
 \zeta+\frac{2072}{1-\cos\gamma}\big(\sqrt{\alpha E}+2h\big)\ge1/42.
```
This controls how close a detector can come to the free minimum while concentrating its blank on thirteen levels.
