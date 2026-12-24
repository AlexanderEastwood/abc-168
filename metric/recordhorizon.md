# Can a detector supply the heat in a gravitational equation of state?

**A pair of interference tests can read the matter term in a local horizon law.** Nine such settings at an event recover the flux in every null direction. This is sharp even if the calibrated three-mode click coefficient at that event is given for free. Yet a field can pass the [quantum recovery test](gaugechannel.md) across a whole region while the physical spacetime has arbitrary Ricci contraction along a chosen null ray at one point. Even a **constant leading click coefficient across spacetime**, with physical volume used for calibration, permits source-free fields with no constant gravitational coupling compatible with the observed focusing.

The missing step is an **equilibrium law**. If every local horizon absorbs this measured flux as a change of its entropy, with a smooth scalar entropy per unit physical area and a stationary cut as specified below, the entropy density has to be constant and the Einstein equation follows. This is a measurement version of [Jacobson's horizon argument, equations (1)–(6)](https://arxiv.org/pdf/gr-qc/9504004#page=4). The balance law is a substantial physical hypothesis. It is independent of the three-mode recovery requirement.

## 1. A null measurement using only timelike paths

Work on a smooth connected four-dimensional Lorentzian region with signature $(-+++)$, unit gauge coupling and $`c=\hbar=k_B=1`$. We supply the local metric normalization, an $SU(2)$ connection and the [internal normalization](gaugesky.md#1-what-a-pair-of-paths-measures). No equation for spacetime is used here. For future null $k$ choose a future null $l$ with $g(k,l)=-1$ and orthonormal spacelike $`e_1,e_2`$ perpendicular to both. The standard gauge stress obeys
```math
 T(k,k)=\sum_{i=1}^2 \|F(k,e_i)\|^2 .
```
Indeed the metric trace term vanishes and each remaining term involving $l$ pairs with $F(k,k)=0$. Thus the sum is independent of the screen choice and of $l$. Only the gauge contribution is being measured.

Take one $`e=e_i`$. To make the signed bivector $`k\wedge e`$ use
```math
 U=k+l,\qquad V=k+2l,\qquad
 2 U\wedge(U+e)-V\wedge(V+e)=k\wedge e .
```
All four steps are future timelike, with squared lengths $-2,-1,-4,-3$. Compare two orders of the first step pair at scale $`\sqrt2 h`$, then two orders of the second at scale $h$ with opposite relative sign. Use common stage endpoints in a chart. Keep the two alternatives coherent through both stages. By the [small-loop expansion](gaugesky.md#1-what-a-pair-of-paths-measures), the relative transport is
```math
 M=I+h^2\sum_j F_j(k,e)T_j+O(h^3).
```
Offsets and conjugation by the preceding short path contribute only at higher order. This is a local reconstruction. The detector need not sit on the horizon whose flux it estimates.

Use balanced arms and a maximally mixed doublet. The probability of the antisymmetric output is
```math
 p_i=\tfrac12(1-\mathrm{tr}(M)/2)
     =\frac{h^4}{16}\|F(k,e_i)\|^2+O(h^5).
```
Use separate preparations for the two screen vectors. Keep one bit recording whether either detector clicked. The probability of no click is $`q_h=(1-p_1)(1-p_2)`$. The resulting statistic is
```math
 \boxed{L_h(k)=-\log q_h=\frac{h^4}{16}T(k,k)+O(h^5).}
```
Use natural logarithms. This is the classical relative entropy $`D(P_0\|P_h)`$ with $`P_0`$ the always-silent reference and $`P_h`$ the observed binary distribution. Reversing those arguments generally gives infinity. Among continuous scores of no-click probability additive on independent tests this choice is unique up to scale. Substituting $q=e^{-x}$ reduces additivity to the ordinary continuous additive equation on $`x\ge0`$.

It differs from the Shannon entropy of the recorded bit. If $T(k,k)>0$, that entropy is $`\tfrac14 h^4 T(k,k)\log(1/h)+O(h^4)`$ in fixed units, since the click probability is $h^4T(k,k)/16+O(h^5)$. The logarithm prevents identifying it directly with a smooth fourth-order heat term. Neither quantity is by definition the entanglement entropy of the vacuum.

### Why the same flux appears beyond this particular instrument

There is a small uniqueness statement independent of thermodynamics. Consider a local response rule with only $g,k,F$ and the orientations as inputs. Require invariance under simultaneous proper orthochronous Lorentz transformations and internal rotations. Suppose it is a homogeneous quadratic polynomial in $F$ and scales as $t^2$ when $k$ is replaced by $tk$, $t>0$. The latter weight is appropriate to the leading focusing coefficient in affine distance.

Then the response is **a constant multiple of $T(k,k)$**. To see this fix $k$ and boost so that $k$ goes to $tk$, $l$ to $l/t$, and the screen is unchanged. Pulling back $F$ by the boost must multiply the response at fixed $k$ by $t^2$. The curvature components have weights $1,0,-1$, with weight $1$ only for $`F(k,e_i)`$. Thus only products of two of these components can contribute. Internal rotation invariance reduces the products to dot products, and screen rotations leave just the trace of that symmetric two-by-two matrix. Lorentz transitivity on future null vectors fixes the same multiplier throughout the rule.

This explains why a geometric flux test with those symmetries is restrictive. It permits the zero multiplier and does not identify the flux with a change of area. An observer velocity, additional fields, field derivatives or a different response order could change the conclusion.

## 2. Nine flux settings and what the old click misses

One setting returns the exact real coefficient $`\lim_{h\to0}16L_h(k)/h^4`$ after repeated preparations. It does not mean one trial. Choose a unit time axis and put $k=(1,n)$, $`|n|=1`$ in an orthonormal frame. Take $n$ to be the six signed coordinate axes and the three positive pairwise sums of distinct axes normalized to unit length.

The opposite-axis differences give $`4T_{0i}`$. Their averages $`a_i=T_{00}+T_{ii}`$ give $`T_{00}=\sum_i a_i/4`$ by tracelessness. The three remaining readings give $`T_{ij}`$ for $`i\lt j`$ by subtraction. Thus all directions are recovered.

**Why fewer smooth scalar readings cannot generally do this.** Give the observer even the leading [calibrated click matrix](gaugechannel.md#1-a-coherent-probe-of-three-curvature-modes) $X=fJf^T$ at this event, with $f$ the curvature array. Consider source-free Yang–Mills fields on prescribed Minkowski spacetime with
```math
 A_0=0,\qquad A_i=b_i(t)T_i,\qquad
 b_i''+b_i(b_j^2+b_k^2)=0
```
for cyclic $i,j,k$. The Gauss equation holds since each electric component commutes with its potential. The spatial equations follow from $`[T_i,T_j]=\epsilon_{ijk}T_k`$ by two commutators. Smooth local solutions exist for arbitrary initial values of the profiles and their derivatives.

At time zero prescribe magnetic components $`B_i=b_j b_k>1`$ independently by setting $`b_i=\sqrt{B_jB_k/B_i}`$. Take electric components $`E_i=b_i'=1/B_i`$. Then $`f=(\mathrm{diag}(E_i),\mathrm{diag}(B_i))`$, so $X=2I$ for all choices. The stress has zero momentum density and is diagonal with
```math
 d_i=E_i^2+B_i^2,\qquad
 \rho=\tfrac12\sum_i d_i,\qquad P_i=\rho-d_i .
```
The $`d_i`$ vary independently. Take them distinct. Apply active proper Lorentz rotations and boosts to the fields while keeping the measurement axes fixed. They preserve the equations and $X$, since the latter uses the wedge pairing and the volume is unchanged. At the identity the three rotation variations have off-diagonal coefficients $`P_i-P_j`$ up to sign. The three boost variations have coefficients $`\rho+P_i=\sum_{j\ne i}d_j`$ up to sign. All six are nonzero. Together with the three diagonal variations they give full rank nine in the space of trace-free stress tensors.

Thus there is a nine-parameter patch indexed by distinct stresses, with the same $X$. Any procedure receiving fewer than nine additional real numbers, each smooth on this patch for fixed earlier answers, leaves distinct stresses unresolved. At each query keep a connected local patch where the answer is constant, taking a regular level through a point of nonzero differential if the answer varies. Each step costs at most one dimension. This also covers adaptive direction choices. The lower bound concerns reconstruction of the entire flux function, with only $X$ supplied. It does not include the frame calibration data $P$ of the earlier experiment, which can themselves reveal features of the curvature, or the full planar intensities.

### Even the whole calibrated coefficient field can be constant

There is a stronger version if only the metric at the event is fixed. The entire matrix field $X$ in **physical volume units**, with all its derivatives, can be held fixed while the nine flux parameters above vary. Here the background metrics elsewhere may vary too. We give the construction to separate information contained in the record from information supplied by calibrating it.

Use diagonal spatial scale factors $`a_i(t)>0`$ in
```math
 g=-dt^2+\sum_i a_i^2(dx^i)^2.
```
Write $`D=\sqrt{B_1B_2B_3}`$, $`C_i=D/B_i`$, $`b_i=C_i u(t)`$, $`V=\prod_i a_i`$, $`H_i=a_i'/a_i`$ and $`H=\sum_i H_i`$. The prescribed launch data are $`a_i(0)=u(0)=1`$, $u'(0)=1/D$. In an orthonormal frame the electric and magnetic coefficients become $`b_i'/a_i`$ and $`b_j b_k/(a_j a_k)`$. Hence
```math
 X=2D u^2 u' I/V.
```
The Yang–Mills equation for each spatial component is
```math
 (V b_i'/a_i^2)' + (V b_i/a_i^2)\sum_{j\ne i}b_j^2/a_j^2=0.
```
Indeed the metric factors enter through the divergence of the density $`V F^{\mu i}`$ and the same two commutators as before. Gauss still holds. Set $`W=\sum_i C_i^2/a_i^2`$. Solve the following local system,
```math
 u''=-\frac{(u')^2}{2u}-\frac{u^3 W}{2},\qquad
 H-2H_i=-\frac{u''+u^3(W-C_i^2/a_i^2)}{u'} .
```
The last three equations are exactly the spatial equations and determine the $`H_i`$ since the linear map has eigenvalues $1,-2,-2$. Summing and substituting the first equation gives $H=2u'/u+u''/u'$. Thus $X=2I$ throughout. The system is smooth locally at the prescribed data. Lorentz transformations applied to the fields **and** metrics keep the metric value at the origin and give the same full rank variation there. This construction concerns the leading coefficient field only. Access to the changing metric away from the origin or the additional apparatus settings could distinguish the examples.

### How many repetitions could reveal the difference?

Take two examples from section 2 with $X=2I$ and unequal fluxes along some $k$. Consider an observer given only the sequence of ordinary three-mode classical click bits at that event, without the calibration metadata or any quantum outputs. Assume the same ideal repeatability as in the original instrument, with a uniform $O(h^5)$ remainder in its effect. The conditional probability of a click in either example is $h^4/24+O(h^5)$ **for every input**, so this holds even given an arbitrary preceding history of flags and adaptively chosen input states.

For two conditional probabilities $p,q$ at a common history the square-root overlap of their binary laws satisfies
```math
 1-\sqrt{pq}-\sqrt{(1-p)(1-q)}
 =\tfrac12\left[(\sqrt p-\sqrt q)^2+
 (\sqrt{1-p}-\sqrt{1-q})^2\right]=O(h^6).
```
Indeed the probability difference is $O(h^5)$ and $`\sqrt p+\sqrt q`$ is of order $h^2$. The overlap $`B=\sum_x\sqrt{P(x)Q(x)}`$ of complete string laws after $N$ trials is at least $(1-C h^6)^N$, by summing the last bit conditional on each prefix and iterating. Their total variation distance is at most $`\sqrt{1-B^2}`$ by Cauchy–Schwarz on the difference and sum of square roots. Therefore **$N=o(h^{-6})$ trials cannot distinguish these fields with a nonvanishing advantage from those bits**. This is a lower bound, without a claim that the next scale suffices.

By contrast, for independent repetitions of the two-screen setting in section 1 with $`Nh^4\to t>0`$, the probability that all trials stay silent tends to $`\exp[-t T(k,k)/16]`$. The two limits differ. Thus even a single aggregate bit about this sequence retains a nonzero distinction at the shorter repetition scale.

## 3. A conditional gravitational law

At each event and null tangent $k$, choose a twist-free local congruence with zero expansion and shear there, for example the null normals to a spacelike two-plane cut in normal coordinates. Write $`\lambda`$ for affine parameter, zero at the event, with tangent $k$. Let $`a(\lambda)`$ be its central infinitesimal area ratio relative to the cut. The Raychaudhuri equation gives
```math
 a(0)=1,\qquad a'(0)=0,\qquad a''(0)=-\mathrm{Ric}(k,k).
```
All quantities below are per unit area at the cut, multiplied by the common reference area $h^2$. This order of limits avoids treating the entire transverse patch as stationary. Use the same numerical length $h$ in the path calibration and for the affine interval $[-h,0]$.

In the local boost prescription with acceleration scale $b>0$, temperature $`b/(2\pi)`$ and only this gauge matter carrying heat, [Jacobson's equations (1)–(2)](https://arxiv.org/pdf/gr-qc/9504004#page=4) give to leading order
```math
 \frac{\delta Q}{T_{\rm H}}=
 2\pi h^2\int_{-h}^0 (-\lambda) T(k,k) a(\lambda)\,d\lambda+o(h^4)
 =\pi h^4 T(k,k)\big|_0+o(h^4)
 =16\pi L_h(k)+o(h^4).
```
This identifies an observable for the boost heat under the specified inputs. The factor $`16\pi`$ uses both the arm normalization and the assumed temperature.

Suppose a smooth positive scalar $s$ assigns entropy per unit physical area, independent of the null direction. Allow it to depend on the local fields. Impose a local equilibrium postulate at every event,
```math
 h^2\left[s(0)-s(-h)a(-h)\right]=16\pi L_h(k)+o(h^4).
```
The left side is
```math
 h^3\nabla_k s + \tfrac12 h^4\big(s\,\mathrm{Ric}(k,k)-\nabla^2 s(k,k)\big)+o(h^4).
```
The cubic term forces $`\nabla s=0`$ because the null directions span the tangent space. Thus $s$ is constant on the connected region. Matching fourth orders yields $`\mathrm{Ric}(k,k)=(2\pi/s)T(k,k)`$. It even suffices to impose the postulate on the nine settings of section 2 at every event. They span all tangent directions and their null contractions determine a symmetric tensor modulo a multiple of the metric.

Consequently $`\mathrm{Ric}-(2\pi/s)T`$ is proportional to $g$. With covariantly conserved stress, as for source-free Yang–Mills by its field equation and Bianchi identity, the contracted Bianchi identity fixes the proportionality to $`R/2-\Lambda`$ for a constant $`\Lambda`$. We obtain
```math
 \boxed{\mathrm{Ric}-\tfrac12Rg+\Lambda g=\frac{2\pi}{s}T.}
```
Conversely this equation with constant $s$ gives the proposed balance. The numerical value of $s$ is an independent input or integration datum. Neither a value of Newton's constant nor the sign of $`\Lambda`$ is predicted.

This is an equivalence for the chosen entropy form, stationary cuts, heat prescription and reversible balance. Allowing a nonstationary cut to cancel $`\nabla_k s`$ or adding entropy production changes the argument, as in [Eling, Guedens and Jacobson, equations (9)–(12)](https://arxiv.org/pdf/gr-qc/0602001#page=3). The [small-ball entanglement-equilibrium hypothesis](https://arxiv.org/pdf/1505.04753#page=1) instead concerns vacuum entanglement at fixed volume. It supplies additional assumptions about quantum fields and geometry. The finite record considered here does not establish them.

## 4. Does quantum preservation force this balance?

**No, even with a perfect gauge response throughout a region.** Take the [homogeneous solution](gaugesky.md#6-the-same-loss-with-an-ordinary-yangmills-field) with $`b_i=b`$, $b(0)=b'(0)=1$. It satisfies $b''+2b^3=0$. Use the same gauge field on each prescribed metric
```math
 g_\gamma=e^{2\gamma t^2}(-dt^2+dx^2+dy^2+dz^2)
```
for real $`\gamma`$. In four dimensions $`\sqrt{|\det g_\gamma|}g_\gamma^{ac}g_\gamma^{bd}`$ is independent of the conformal factor, so the source-free Yang–Mills equation still holds. On a common short interval $X=2b'b^2 I$ in coordinate volume units. Changing to physical volume rescales it but leaves it positive scalar. Thus the calibrated three-mode test has zero fourth-order recovery loss everywhere for every $`\gamma`$. Even the full gauge transports on each common labelled path agree.

At the origin the physical metrics and first derivatives agree. For $k=(1,0,0,1)$ the gauge flux is $T(k,k)=4$, while $`\mathrm{Ric}(k,k)=-4\gamma`$. Indeed the conformal exponent has vanishing first derivatives and second time derivative $`2\gamma`$, giving the stated null contraction by the [Schouten transformation](gaugelight.md#2-the-clock-equation-and-a-null-comparison). The flux score is the same to leading order for every $`\gamma`$. The entropy change for fixed $s$ can have either sign. Even at $`\gamma=0`$, the stationary horizon has zero area change despite nonzero heat.

### Remove even the variation of the calibrated scalar

In conformal coordinates use the same $b(t)$ and now choose
```math
 g=a^2(-dt^2+dx^2+dy^2+dz^2),\qquad a=(b^2b')^{1/4}.
```
This is positive near the origin and Yang–Mills still holds. In physical units $X=2I$ identically. Could *some* coupling and cosmological constant make this example pass the horizon law? Put $`\mathcal H=a'/a`$. The conformal curvature formula and the homogeneous stress give, for the same coordinate null vector $k$,
```math
 \begin{aligned}
 \mathcal H&=\frac{b'}{2b}-\frac{b^3}{2b'},\\
 \mathrm{Ric}(k,k)&=2(\mathcal H^2-\mathcal H'),\\
 T(k,k)&=2(b'^2+b^4)/a^2.
 \end{aligned}
```
The field equation gives $`(\mathcal H,\mathcal H',\mathcal H'')(0)=(0,-4,-12)`$. The quantity $b'^2+b^4$ is constant. Consequently
```math
 \left.\frac{\mathrm{Ric}(k,k)}{T(k,k)}\right|_0=2,\qquad
 \left.\frac{d}{dt}\frac{\mathrm{Ric}(k,k)}{T(k,k)}\right|_0=6 .
```
No constant coupling works even locally. A cosmological term never enters this null contraction. Any rescaling of $k$ cancels in the ratio.

### The converse implication fails too

One can satisfy the horizon law while failing the recovery test. Use the diagonal scale factors and gauge profiles of section 2, now with independent $`b_i`$. Write $`d_i=(b_i'/a_i)^2+(b_j b_k/(a_j a_k))^2`$, $`\rho=\tfrac12\sum d_i`$ and $`P_i=\rho-d_i`$. Stress is diagonal in the orthonormal frame. Fix $`\kappa=2\pi/s>0`$ and set $`\Lambda=0`$. Evolve the same Yang–Mills equations and
```math
 a_i'=a_i H_i,\qquad H_i'=\kappa P_i-H H_i .
```
Indeed the only nonzero Christoffel types are $`\Gamma^0_{ii}=a_i^2 H_i`$ and $`\Gamma^i_{0i}=\Gamma^i_{i0}=H_i`$, giving $`\mathrm{Ric}_{ii}/a_i^2=H_i'+H H_i`$ and $`\mathrm{Ric}_{00}=-H'-\sum_i H_i^2`$. By stress conservation $`\rho'=-\sum_i H_i(\rho+P_i)`$. Therefore
```math
 C=\tfrac12(H^2-\sum_i H_i^2)-\kappa\rho,\qquad C'=-2H C.
```
At launch take $`a_i=b_i=1`$, $`(b_1',b_2',b_3')=(1,2,3)`$ and $`H_i=\sqrt{\kappa\rho/3}`$ for each $i$. The local system is smooth with $C=0$ initially, so $C=0$ persists. This gives $`\mathrm{Ric}_{00}=\kappa\rho`$ and hence the balance law by section 3. But $`X=2\,\mathrm{diag}(1,2,3)`$ at launch is definite and nonscalar. The old recovery test fails. Here we deliberately construct a gravitational solution to test the reverse logical implication.

### Can the response set the entropy density?

There is also no universal entropy density given by a varying function of the scalar calibrated response alone if the law must accommodate all the [homogeneous radiation solutions](gaugelight.md#4-why-one-calibration-can-fail-even-with-full-transport-data). To test this, take scale factor $a$ affine with $a(0)=1$ and $a'(0)>0$ fixed by that solution's constraint. Set $b(0)=r>0$, $b'(0)=r^2$. In physical volume the scalar response is $`\tau=2b'b^2/a^4`$. Then $`\tau(0)=2r^4`$ and $`\tau'(0)=-4a'(0)\tau(0)`$ since the derivative of $b'b^2$ vanishes there. If $`s=H(\tau)`$ for one smooth function on all these tests, $`\nabla s=0`$ forces $H'$ to vanish on the entire positive axis. This last family tests a proposed formula against known gravitational solutions. It is unnecessary to the derivation or the counterexample.

The record can therefore measure a source for the gravitational law. A principle relating that source to the physical area change remains to be justified independently. Neither the arithmetic of the scanner nor the cost of sharing its records supplies that principle here.

Run **python3 -I -B metric/check_recordhorizon.py** for [finite checks](check_recordhorizon.py) and [results](recordhorizon_results.txt). These test the normalizations and rank calculations. The implications for smooth fields rely on the derivations. No priority or experimental claim is made.
