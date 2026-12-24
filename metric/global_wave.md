# Can arbitrary phases and an infinite tail make all falls complete?

A [shared zero](barrier.md) gives an identifiable normal launch with a singular end. Arbitrarily shifting each harmonic usually removes that shared zero. There is also no highest frequency when infinitely many modes are present.

**A singular fall still exists for a generic global profile.** Fix all coefficients except the sine and cosine amplitudes of any one allowed mode, however high. For almost every choice of just this pair, some null and timelike geodesics encounter unbounded tidal curvature at finite affine parameter. The conclusion persists under small perturbations of the whole wave. The pair can be chosen so high that every prescribed finite list of metric derivatives on the central torus remains exactly fixed.

This theorem allows the falling observer to start away from the central torus. It does not decide whether any particular launch reaches the divergence. It concerns the stated full continuation of a prescribed Einstein–Hopf solution, including the causality caveat in [the finite fall](escape.md).

For the fixed Pell model a [two-mode winding proof](degenerate.md) now removes the regularity hypothesis for the existence of a singular fall. The dominant slices and generic instability results below have separate uses.

## 1. Precise statement

Use the [fixed Pell model](pell.md#2-one-fixed-model-with-unbounded-orders) with no constant curl, on the full real chart. On $s>0$ put $`x=\log s`$ and write
```math
 Q=s C=\sum_{q} A_q e^{q x}\sin(k_qY+\theta_q),\qquad
 k_q=\sqrt{q^2-1}=\sqrt2\,m_q.
```
Here $`A_q\ge0`$ and $`q=3,17,99,\ldots`$ are the allowed weights. Assume smoothness throughout the chart. In particular the series and all its derivatives converge absolutely on any bounded $x$ interval by the [Fourier bounds](barrier.md#1-the-scope-of-the-result). Use compact convergence of the profiles and derivatives as topology.

Define
```math
 V=3+Q^2/2+2Q_Y,\qquad
 H=\nabla V+\sqrt{2V}\,(1+Q_Y,-Q_x),\qquad V\ge0 .
```
For every nonzero profile with $`\nabla V\ne0`$ wherever $V=0$, the field $H$ has a zero with $V>0$. This already holds for finite sums by [the winding argument](escape.md#5-a-winding-argument-for-mixtures). We prove the infinite version below. In fact the conclusion is forced by a strictly negative boundary winding on a compact subset of the open region $V>0$.

At a zero, set $`r=\sqrt{V/2}`$. The [null Killing orbit](escape.md#1-finding-an-escaping-orbit) through $st=2+2r$ and [nearby massive observers](escape.md#4-why-massive-observers-can-fall-into-it) have
```math
 \lim_{\tau\uparrow\tau_*}(\tau_*-\tau)^2\mathrm{Ric}(T,T)
 =\frac1{2r^2}.
```
The limiting argument for timelike observers only needs the smooth local equations near that orbit. In particular it works with infinite sums. The divergence persists on the unwrapped cover.

## 2. Why the missing top mode can be replaced

Suppose infinitely many $`A_q`$ are positive. For any two occupied weights $`p\lt q`$ delete from the real axis the interval on which
```math
 \left|\log(A_q/A_p)+(q-p)x\right|\le 6\log q .
```
Its length is $`12\log q/(q-p)`$. The sum of the deleted lengths is finite. Indeed $`p/q\le3/17`$ by the [Pell ratio bound](barrier.md#3-why-at-least-one-direction-always-qualifies). At index $n$ there are at most $n-1$ earlier terms, $`q_n`$ grows at least geometrically and $`\log q_n=O(n)`$.

In fact the total length is less than eight, since $`3\cdot5^{n-1}\le q_n<6^n`$, $`\log6<2`$ and
```math
 \sum_{n\ge1}\frac{12(17/14)(n-1)2n}{3\cdot5^{n-1}}=\frac{425}{56}.
```
There are therefore arbitrarily large remaining cuts $x=R$. At such a cut let $q$ maximize $`A_p e^{pR}`$ over $p$, with $`A=A_q e^{qR}`$. The maximum exists by convergence, is unique and has $`q\to\infty`$ as $`R\to\infty`$, since any fixed term is eventually beaten by a higher term. At the cut,
```math
 A_p e^{pR}\lt A\max(p,q)^{-6}\qquad (p\ne q).
```
Comparing with the first occupied term shows $`A/q^6\to\infty`$. In a derivative of total order $`d\le2`$, all nonmaximizing terms together contribute at most $`O(A q^{d-6}(1+\log q))`$, using the count of earlier indices and the geometric bound on later ones.

Write $`k=k_q`$, $`S=\sin(kY+\theta_q)`$ and $`B=\cos(kY+\theta_q)`$. Since $`k/q\to1`$, uniformly on these cuts,
```math
 Q/A=S+o(1),\qquad Q_x/(qA)=S+o(1),\qquad Q_Y/(qA)=B+o(1),
```
and all second derivatives are $O(q^2 A)$. It matters that the frequency goes to infinity here. A bound with an unspecified constant depending on that frequency would not suffice.

## 3. The right boundary still has the required winding

At each sufficiently large remaining cut, $`V<0`$ in exactly one gap near each negative-slope node of the maximizing sinusoid. To see this, use fixed small **phase** neighborhoods of the nodes. Outside them $Q^2$ dominates since $`A/q\to\infty`$. Near a positive-slope node $`Q_Y`$ is positive. Near a negative-slope node $`Q_Y\le-cqA`$ for a fixed $c>0$, and $Q$ has one transverse zero with $`V<0`$. Wherever $`V\ge0`$ there, $`|Q|\ge c_1\sqrt{q A}`$. Thus $`V_Y=QQ_Y+2Q_{YY}`$ has sign opposite to $Q$, because $`q/|Q|\to0`$ uniformly there. This proves the claimed gap structure and transverse endpoints.

On the right cut in $`V\ge0`$, $H$ avoids the entire nonpositive horizontal ray. If this failed along a sequence of cuts, take a convergent subsequence of phases. In the next three cases $S,B$ denote the limiting sine and cosine.

* When $`S\ne0`$, $H/(q A^2)$ tends to
```math
 (S^2+|S|B,\quad S B-|S|S).
```
If the second entry is zero the first is $2S^2>0$.
* When $B=1$, $`\sqrt{2V}`$ is bounded below by a positive multiple of $`|Q|+\sqrt{q A}`$. Thus $`\sqrt{2V}(1+Q_Y)`$ is positive and dominates $`V_x=Q Q_x+2Q_{xY}`$, using $`Q_x=o(q A)`$ and $`q/\sqrt{q A}\to0`$.
* When $B=-1$, $`\sqrt{2V}=O(|Q|)`$ and $`|Q|\ge c_1\sqrt{q A}`$. Hence $`H_Y`$ has the sign of $`Q Q_Y`$, since $`Q_x=o(q A)`$ and $`Q_{YY}=O(q^2 A)`$.

At a sufficiently negative left cut $H$ points to the right throughout and $V>0$. The component of $`V\ge0`$ containing this cut reaches the right edge by the same maximum principle as [for finite sums](escape.md#5-a-winding-argument-for-mixtures). Namely $`Q_Y`$ takes positive values on the left, tends to zero at minus infinity and is negative on $V=0$. A component ending before the right edge would force an interior positive maximum, contradicting $`\Delta Q_Y=Q_Y`$.

The remaining winding calculation on the compact cylinder is unchanged. Its inward normal winds at most zero times on the full oriented boundary of that component because of the hole on the left. The directions agree on $V=0$. On every right interval the normal turns through the leftward direction at the corners while $H$ passes from upward to downward without crossing the leftward ray. This subtracts one turn per interval. The strictly negative total forces an interior zero. By regularity and compactness the boundary is piecewise smooth and $H$ is nonvanishing there. Moving it slightly into the interior preserves the winding and gives a compact region with $V$ strictly positive throughout.

## 4. What is robust, and in what sense?

On the last compact region a small perturbation in the profile through second derivatives keeps $V$ positive and preserves the nonzero boundary winding. Some singular orbit therefore persists, even if $V=0$ far away ceases to be regular. This proves openness of the property of admitting such a region.

To prove density and the asserted almost-everywhere result, hold the entire rest of the profile fixed. Vary the two real sine and cosine coefficients at just one weight. At fixed $x,Y$ these parameters vary $`(Q,Q_Y)`$ independently, so they vary $V$ with nonzero derivative. The [critical-value argument](escape.md#5-a-winding-argument-for-mixtures) applies without change. In detail, the joint zero set of $V$ is smooth and critical values of its projection onto the coefficient pair have Lebesgue measure zero. They are precisely parameter choices admitting $`\nabla V=0`$ at a zero of $V$. The identically zero profile is at most one additional choice. A pair drawn from any distribution with density therefore gives the conclusion with probability one. No random choice by nature is assumed.

Changing a pair with $q-1>N$ leaves every metric derivative through order $N$ at $s=0$ unchanged. The perturbation can be taken arbitrarily small on any finite list of compact sets, with any specified finite number of derivatives. In particular there is an open dense set with a singular fall even within each family with finitely many low coefficients held fixed.

An exceptional profile with a singular zero level may have a singular fall too. The boundary winding proof does not decide all such cases. Neither geodesic completeness nor the postulated dynamics follows from the triangle matrices.

## 5. A singular orbit that can be followed under perturbations

Vary all six coefficients of any three distinct allowed weights while holding the rest of the wave fixed. For almost every choice there is a zero of $H$ with $V>0$ and $`\det DH<0`$. Here $DH$ takes derivatives in the cylinder coordinates. Thus one particular orbit, including its rate $r$, can be followed smoothly through any small smooth finite-parameter variation by the implicit function theorem.

To see this, the previous regularity argument applies to $V$. On $V>0$ vary the six parameters at fixed $x,Y$. Each pair allows the value and first angular derivative of that harmonic to vary independently. The three values vary $`(Q,Q_x,Q_{YY})`$ through columns $(1,q,1-q^2)$, forming a nonsingular Vandermonde system. The three angular derivatives vary $`(Q_Y,Q_{xY})`$ through columns $(1,q)$ of rank two. Thus one can vary $`Q_{xY},Q_{YY}`$ independently holding all first derivatives and $Q$ fixed. The change in $H$ is twice that pair.

It follows that the joint zero set of $H$ in $V>0$ is smooth of dimension six. Singular zeros for fixed parameters are precisely the critical points of its projection onto parameter space, by differentiating $H=0$. The critical values have measure zero. For this equal-dimension case the argument is short. Cover by countably many compact coordinate boxes inside larger charts. In a cube of side $d$ meeting a critical point, the image lies within $O(d^2)$ of the translated image of its singular linearization by Taylor's theorem. The latter image has dimension at most five and diameter $O(d)$. Thus the first image has six-volume at most $O(d^7)$. Summing over $O(d^{-6})$ cubes proves the claim.

For such regular parameters there are finitely many zeros on the compact region of section 3. Each contributes winding equal to the sign of its Jacobian determinant, by replacing the map on a small circle by its linearization. These signs sum to the negative boundary winding by excising the little disks. At least one is negative.

There is a dynamical meaning. At fixed zero proper-time rate in [the reduced equations](stability.md#2-the-full-equations-near-the-orbit), with $W=P=0$, the acceleration is exactly $H/2$. This follows by $`Q_{YY}=Q-Q_{xx}`$. Its velocity derivative is $`-r\mathbf 1-Q R_0`$ with $`R_0`$ the positive quarter turn, since the velocity derivatives of $r$ from the constraint vanish there. Hence the angular growth equation has characteristic determinant
```math
 \det\!\left(\lambda^2\mathbf 1+\lambda(r\mathbf 1+Q R_0)-DH/2\right).
```
It is negative at zero and positive for large positive $`\lambda`$. At least one real direction grows exponentially in the reduced linearized equations. This does not claim that the specific central-torus launch reaches that orbit or that every such orbit has the oscillation law of [the tuned example](focus.md).

Run `python3 -I -B metric/check_global_wave.py` for [checks](check_global_wave.py) and [output](global_wave_results.txt).
