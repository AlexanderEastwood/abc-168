# The same protected records can coexist with different gravitational tides

Can a law that picks the [three-mode information test](gaugechannel.md) also pick the way spacetime responds to energy? There is a direct obstacle. Compare two worlds, one obeying Einstein–Yang–Mills and one with different gravitational tides. Both obey the **same dynamical scalar law for the metric** and the same source-free Yang–Mills equation. Both pass the leading quantum recovery test throughout a common spacetime region.

Even an arbitrarily large **finite** network of ideal stations, with every clock reading for the duration of the experiment, can miss the difference. We can choose all nine trace-free Ricci components independently at any finite set of other spatial points on one time slice. The construction uses wave packets of arbitrarily small scalar wave energy. No gravitational field equation is assumed in the detector argument. We supply two candidate laws explicitly to test whether the data can distinguish them.

## 1. Exactly what agrees

Use a fixed labelled slab in four dimensions and finitely many stations at distinct, fixed spatial positions. Choose any finite derivative order $`m\ge2`$. The two worlds agree on all of the following.

* The metric and all its spacetime derivatives through order $m$ at each station throughout the slab. This fixes local clock histories, accelerations, gyroscope comparisons on the station lines and local tidal readings there.
* The light cones everywhere, all unparametrized light rays and all light travel times and redshifts between stations for fixed observer directions.
* The complete $SU(2)$ parallel transport on **every labelled path** in the same gauge. In particular all closed-path traces, mixed comparisons, the entire inferred positive area metric and the ideal calibrated quantum instruments made from these transports agree. We use matched external phases as in [the path experiment](gaugechannel.md#1-a-coherent-probe-of-three-curvature-modes).
* The classical propagation of massless Dirac test signals with this connection, with the corresponding conformal identification of states. Input and output spinors at the stations themselves require no rescaling.

It follows that **any rule using only these data** takes the same value in both worlds. This includes protocols whose later queries depend on earlier readings. The same observation applies to the arithmetic tensor cost of the [same shared indices](cost.md#2-where-atg-enters) at the same specified placement, or with identical station clock and light-time inputs to a layout rule. A proper length measured through the interior is extra input.

We compare the same labelled paths with coordinate volume $`dt\wedge dx^1\wedge dx^2\wedge dx^3`$. Local calibration against proper four-volume throughout the interior would supply extra information.

This is an ideal point-station experiment. A massive probe in the interior, an interior clock, a beam area measured along the way, an affine distance, or a physical apparatus that accumulates proper-time phases on moving arms can access other data. We make no equivalence claim for finite laboratory volumes, quantum loops or interacting quantum gravity.

## 2. A dynamical alternative with exactly the same detector

Write $`\eta=-dt^2+dx^2`$ for the flat metric with three spatial coordinates. In the trace-free matter sector of [Nordström's scalar theory in metric form, §7](https://arxiv.org/pdf/1104.4608#page=7), one can take
```math
 g=\Omega^2\eta,\qquad
 R(g)=-6\Omega^{-3}\Box_\eta\Omega=0,\qquad
 \Box_\eta=-\partial_t^2+\Delta_x .
```
The metric is conformally flat and the positive scale obeys a wave equation. Gauge radiation has zero trace in four dimensions. This is a comparison theory. Its empirical viability is not needed for the logical test.

Use the same [homogeneous gauge field](gaugesky.md#6-the-same-loss-with-an-ordinary-yangmills-field) in both worlds, with $`A_0=0`$, $`A_i=f(t)T_i`$, $f''+2f^3=0$ and $C=f'^2+f^4$. Work on a short slab around zero with $`ff'\ne0`$ and $f'>0$. For all positive $`\Omega`$, the factor $`\sqrt{|\det g|}`$ in the divergence form of the Yang–Mills equation cancels both inverse metrics raising the two curvature indices. Thus the same field solves that equation. Its wedge matrix $X=2f'f^2 I$ passes the recovery test and gives the **same** positive metric
```math
 q=(f'/f)^2dt^2+f^2 dx^2 .
```
This metric is hyperbolic. In physical volume units the response matrix would be $`\Omega^{-4}X`$. The scalar test still passes in both worlds, but the absolute interior rates in those units can differ. In particular the information and internal curvature conditions hold throughout the slab, not just at the stations.

Fix $`\kappa>0`$. For the first world use
```math
 a(t)=a_0+\sqrt{\kappa C/2}\,t,\qquad g_* = a(t)^2\eta
```
with $a$ bounded below by a positive number. This solves the scalar law **and** the Einstein equation with that coupling and zero cosmological constant, since $a''=0$ and $`3a'^2/a^4=\kappa\,3C/(2a^4)`$. For the second world set $`\Omega=a+\sigma`$ where $`\Box_\eta\sigma=0`$. The two worlds then belong to the same scalar theory, even though only one will satisfy the specified Einstein equation.

A flat null ray with constant tangent $k$ has affine tangent $`\Omega^{-2}k`$ in $g$. At either end an observer of flat unit velocity $V$ measures frequency proportional to $`-\eta(k,V)/\Omega`$ with a common proportionality constant. Thus matching $`\Omega`$ at stations suffices for the light comparisons. Coordinate paths that are timelike in one world remain so in the other. The connection and all the path controls can be held fixed.

### Propagating spinors

With frames identified by rescaling, the massless Dirac operator has the [standard conformal weights, equations (8)–(10)](https://arxiv.org/pdf/1009.2064#page=6),
```math
 D_{g,A}(\Omega^{-3/2}\psi)=\Omega^{-5/2}D_{\eta,A}\psi .
```
The connection term has the same weight since Clifford multiplication by a covector contributes $`\Omega^{-1}`$. Thus the same flat solution gives both signals. The Dirac current has weight $-4$ in contravariant components, while the covariant unit normal times hypersurface measure has weight $4$. Integrated flux inner products are preserved. Equivalently the spatial norm uses $`\Omega^3\,d^3x`$ times the squared spinor amplitude. This implements a one-particle isometry even with an untouched finite reference. Pointwise comparisons at stations use the same normalization and, through the stated finite order, the same derivatives. This statement concerns massless test propagation. We impose no equality of unscaled spinor amplitudes at interior points.

## 3. Prescribe the missing curvature

Pick finitely many distinct target positions away from all stations. At time zero require $`\sigma=d\sigma=0`$ there. Choose any symmetric tensor $H$ at each target with $`\eta^{ab}H_{ab}=0`$, possibly different at different targets. We will achieve $`\partial_a\partial_b\sigma=H_{ab}`$. Indeed this is precisely the compatibility condition from the wave equation. The conformal Ricci formula gives
```math
 \mathrm{Ric}(\Omega^2\eta)_{ab}
 =-2\Omega^{-1}\partial_a\partial_b\Omega
   +4\Omega^{-2}\partial_a\Omega\,\partial_b\Omega
   -\eta_{ab}\left(\Omega^{-1}\Box_\eta\Omega
            +\Omega^{-2}|\partial\Omega|_\eta^2\right).
```
Consequently at each target the metric, its first derivatives and the stress itself agree, but
```math
 \boxed{\mathrm{Ric}(g)-\mathrm{Ric}(g_*)=-2H/a_0.}
```
All nine trace-free components are free. In particular every independent entry in the symmetric three-by-three tidal matrix can change. In a common orthonormal frame the change is $`\Delta R_{0i0j}=(-\Delta\mathrm{Ric}_{ij}+\delta_{ij}\Delta\mathrm{Ric}_{00})/2`$ in the [curvature convention](gaugelight.md#3-how-much-of-the-derivative-is-already-known). The trace condition gives $`\Delta\mathrm{Ric}_{00}=\sum_i\Delta\mathrm{Ric}_{ii}`$, making this map on spatial blocks invertible. The Weyl tensor vanishes in both worlds. Any nonzero $H$ violates the Einstein law at that point for the given coupling, even if we permit a cosmological constant, since the scalar curvature and matter trace already force that constant to vanish.

**The [marbles in the explorer](https://abc-168.awake-rose-7336.chatgpt.site/#marbles).** Choose units and data so $`a_0=a'=1`$ and $`\kappa C=2`$. At the target the first world's Ricci matrix is $`\mathrm{diag}(3,1,1,1)`$, hence its tidal matrix is $I$. Prescribe $`H=\mathrm{diag}(3,1,1,1)`$ in the second world. Its tidal matrix is $-I$. For a pair of nearby freely falling particles with separation vector $Y$ and zero initial relative velocity, geodesic deviation gives initial relative acceleration $-Y$ in the first world and $+Y$ in the second. The diagram shows these initial accelerations. It does not extrapolate them to a finite trajectory.

### A simultaneous interpolation argument

Here are details ensuring the comparison uses smooth waves, rather than formal pointwise data. Use $`n\in S^2`$ and the flat null covector $l(n)=(1,n)$. Write $`d\omega`$ for normalized sphere area. The matrices $l(n)l(n)^T$ span the nine-dimensional space of trace-free symmetric tensors. Indeed a quadratic form vanishing on all these vectors is a multiple of the flat form, by comparing $n$ and $-n$ and then all unit spatial directions.

We need a smooth angular density $`b_\lambda(n)`$ for every sufficiently large real frequency $`\lambda`$. The desired moments at each spatial position $`x_j`$ have the form
```math
 \int b_\lambda(n)e^{i\lambda n\cdot x_j}p(n)\,d\omega .
```
At each station set these to zero for all polynomials $p$ of degree at most $m$. At each target set the moments of $`p=l_a l_b`$ to its prescribed $`H_{ab}`$. These products span the restrictions of all polynomials through degree two. Their one linear relation is exactly trace-freeness, so the requirements are consistent.

At each position take a real orthonormal basis for its polynomial space on the sphere. The moments are inner products against those basis functions multiplied by $`e^{-i\lambda n\cdot x_j}`$. Their joint Gram matrix has identity diagonal blocks. All off-diagonal entries are $`O(1/\lambda)`$. To see this rotate the polar axis to $`x_i-x_j`$. Integration in azimuth turns a polynomial into a polynomial in the axial coordinate $z$, since odd transverse powers integrate to zero and paired powers give factors of $1-z^2$. Integrate the remaining polynomial times $`e^{i\lambda|x_i-x_j|z}`$ by parts on $[-1,1]$.

Thus for high enough frequencies the joint Gram matrix has uniformly bounded inverse. Solve the finite system in this moving basis. This gives $`b_\lambda`$ smooth in both variables and uniformly bounded in magnitude, with exactly the prescribed moments.

### Finite energy and exact station histories

Choose a real smooth function $w$ supported strictly inside $(1,2)$ such that
```math
 \int w(s)\,ds=0,\qquad \int s^2w(s)\,ds=-1 .
```
For instance subtract two translates of the same small bump and rescale. For a large parameter $K$ take the real solution
```math
 \sigma(t,x)=K^{-2}\,\mathrm{Re}\int_1^2 w(s)
    \int b_{Ks}(n)e^{iKs(t+n\cdot x)}\,d\omega\,ds .
```
Every integrand wave is null. At a station every derivative through order $m$ vanishes at **all** times, by the polynomial moments at each frequency. At a target at time zero the zeroth and first angular moments are real and independent of frequency. Thus the value vanishes by the first weight identity and first derivatives vanish by taking the real part. Second derivatives give exactly $H$ by the second identity.

Uniformly, $`\sigma=O(K^{-2})`$ and $`\partial\sigma=O(K^{-1})`$, so positivity on the slab is preserved. At each time this is a spatial Fourier integral with smooth density supported inside $`K<|\xi|<2K`$ and bounded by $C K^{-5}$, using $`d^3\xi=4\pi K^3s^2ds\,d\omega`$. The real part adds the conjugate reflected density. By Plancherel the conserved flat wave energy of the **perturbation** satisfies
```math
 \int_{\mathbb R^3} (|\partial_t\sigma|^2+|\nabla_x\sigma|^2)\,d^3x=O(K^{-5}).
```
The homogeneous background itself need not have finite total energy. These examples can keep the change in the gravitational field and its first derivatives small while preserving a chosen finite tidal difference.

## 4. What a physical selection rule would have to do

The [two-clock theorem](gaugelight.md) assumes the Einstein equation. This experiment explains the force of that assumption. In its absence even complete histories at finitely many stationary observers, the gauge measurements, the calibrated recovery property and a dynamical scalar metric equation together cannot imply the Einstein response.

In particular any selection score factoring through just the listed data assigns the same score to these alternatives. Even if a perfect record were uniquely optimal among **records**, the associated spacetime would still be ambiguous. A law directly pricing gradients of the physical metric, or coupling stress to focusing on every local horizon, uses further quantities. This comparison does not exclude such laws. It isolates what they must add.

Run **python3 -I -B metric/check_recordshadow.py** for [exact identity checks](check_recordshadow.py) and [results](recordshadow_results.txt). The finite tests support the algebra. The wave packet and identifiability arguments are analytical. No priority or experimental claim is made.
