# A continuous path marker

Assume the outgoing spins are discarded as in [the path readout](discard.md). Let each marker now respond to the actual separation of the two paths, throughout each comparison. Write $`q_j(u)`$ for the angular coordinates on arm $j$ and assume the overlap

```math
\rho=\exp(-cD^2),\qquad D=\|q_1-q_0\|_{L^2(du)},\qquad c>0
```

with fixed strength. This can be realized by independent pointer states at short time steps. Two normalized Gaussian wavefunctions of position variance $b^2$, translated by different coordinates, have overlap $`\exp(-|q_1-q_0|^2/(8b^2))`$ by completing the square. Take $`1/(8b^2)=c\,\Delta u`$ and multiply overlaps. The limit gives the displayed kernel. It is a chosen recording rule in the prescribed coordinates. For instance the marker does not separately measure $v$ or the angular velocity. Overlaps, controls and marker independence are assumed, as are repeatable preparations, a calibrated path phase and no backreaction.

## 1. Rate

For either [null-wave family](silent.md) and the [velocity and smoothness budgets](precision.md), the minimax root-mean-square error for signed motion at an interior point has order

```math
\boxed{N^{-s/(2s+3)}} .
```

This holds in rank two for $`1\le p\le\infty`$, and in rank three for $`p\ge2`$ on the compact angular chart. It also holds in rank three for any $p$ if the arms are required to have the same fixed $`\theta`$ with $`\cos\theta\ne0`$. The constants depend on fixed data, including $c$. In particular, a Lipschitz profile and bounded $v$ give order $N^{-1/5}$. In this example the angular speed budget no longer sets the exponent. Arbitrary entanglement, quantum memory and classical adaptive choice of pairs are allowed as in the [discarded-spin theorem](discard.md).

## 2. Converse

For the [two profiles](precision.md) separated by order $h^s$ use just the first change of frame. The angular generators are unchanged. The added generator $B$ in $du$ and its first angular derivatives are bounded by $C h^{s+1}$ and supported on an interval of length $2h$. All arms are forward. For the two endpoints write $`A_j`$ and $`A'_j`$ for the transports before and after the change of profile in these gauges. We claim

```math
\|A'_1 A_1^{-1}-A'_0 A_0^{-1}\|\le C h^{s+3/2}D.
```

First compare the baseline transports $`P_j(u)`$ along the remaining segment from $u$ to the common end. In rank two the generator has no angular derivative term. Hence $`\|P_1(u)-P_0(u)\|\le C\int|q_1-q_0|\le C D`$ by variation of constants.

In rank three the angular generator is along a fixed imaginary quaternion $I$ and is proportional to $`\cos\theta\,d\phi`$. Its integrated difference from $u$ to the end has norm bounded by

```math
C\left(|\phi_1(u)-\phi_0(u)|+\int_u^{u_{\rm end}}
 (|\theta_1-\theta_0|\,|\dot\phi_1|+|\phi_1-\phi_0|\,|\dot\theta_0|)\,du\right).
```

Indeed subtract integrands and integrate by parts the term with $`\dot\phi_1-\dot\phi_0`$. The final boundary term is zero. The integral is bounded by $C D$ by the $L^2$ bounds on velocities. For fixed common $`\theta`$ it vanishes. Remove the angular term by a separate $I$-rotation on each arm, normalized to identity at the end. The rotations therefore differ pointwise by at most $`C(|q_1-q_0|(u)+D)`$. The remaining bounded $du$ generators differ by the same order, by smoothness on the chart. Integrate their difference, then restore the rotations. In either rank this proves

```math
\|P_1(u)-P_0(u)\|\le C(|q_1-q_0|(u)+D).
```

For each arm, $`A'_j A_j^{-1}`$ is the ordered exponential of $`P_j B(u,q_j)P_j^{-1}`$, by the interaction picture with common final frame. Taking the difference of these generators and integrating over the support gives $`C h^{s+1}(\sqrt{2h}D+2hD)`$, proving the claim. Each perturbation is individually $O(h^{s+2})$, so the same difference bound holds for their principal logarithms by the convergent power series.

Apply the [marker compression argument](discard.md) with the sharpened difference bound on $`H_1-H_0`$. The per-query deviation of the purified overlap from identity is at most

```math
C h^{2s+3}\frac{\rho^2 D^2}{1-\rho^2}
=C h^{2s+3}\frac{D^2}{e^{2cD^2}-1}\le C' h^{2s+3}.
```

When $D=0$, the two transports coincide in either input because the connection ignores $v$ and the unmonitored spectator coordinate in rank two. Thus that query yields no signal. Over $N$ queries choose $h$ a sufficiently small multiple of $N^{-1/(2s+3)}$. The testing argument gives the lower bound.

## 3. Achieving the bound

Avoid the two fixed reference excursions. Instead prepare spins along three repeatable orthogonal axes at the common source. A single uniformly random common rotation of these axes for the entire stencil makes its law invariant under a source frame change. Under a destination frame change each relative transport is unchanged. Use the same baseline, same initial and final events, and only one moving excursion per comparison. The unknown profile can be repeated across the stencil. All arms admit a common $v$ displacement by increasing $dv/du$ as needed for each pair. For bounded $v$ the time patch and excursion coefficient are chosen sufficiently small.

Take an excursion of duration $O(h)$ and height $O(h^r)$ as in [the precision construction](precision.md), where $r=1-1/p$. The marker defect $`1-\rho`$ is $O(h^{1+2r})$. In the baseline frame the relative quaternion $`G=tI+i v\cdot\sigma`$ satisfies $`\|G-I\|=O(h^{1+r})`$ by the [excursion equation](wilson.md). In particular $`t\ge1/2`$. Here $v$ denotes an imaginary vector and $I$ the identity. For axis $j$ define

```math
z_j=t+i v_j,\qquad \varphi_j=\arg z_j.
```

The internal spin defect $`1-|z_j|`$ is at most $`|v|^2=O(h^{2+2r})`$. Thus for each of the three axes the path multiplier $`\rho z_j`$ has modulus at least $1-C h^{1+2r}$.

Use the [dyadic phase protocol](discard.md) separately on each axis, with maximum power $K$ dyadic of order $`\min(N,h^{-1-2r})`$, taking a sufficiently small fixed coefficient. All stages have visibility bounded below by a positive constant. A constant fraction of $N$ probes per phase therefore gives angular root-mean-square error

```math
O((NK)^{-1/2})=O(N^{-1}+h^{r+1/2}/\sqrt N).
```

For sufficiently small $h$ all true phases lie in $`[-\pi/4,\pi/4]`$. Choose principal angles and clip to this interval, incurring at most a constant times the circular error. Recover $(t,v)$ by normalizing the vector

```math
(1,\tan\varphi_1,\tan\varphi_2,\tan\varphi_3).
```

All operations have bounded error amplification. In particular there is no systematic bias from interpreting an imperfectly aligned spin phase as the rotation angle.

This gives the moving quaternions directly in one common orientation. Fix the Pauli convention to agree with the [oriented quaternion products](wilson.md), so the vector of quaternion coefficients is $-v$ when mapping the three quaternion units to $`-i\sigma_j`$. Apply the signed [multi-scale reconstruction](precision.md) with the same scales and two signs of each excursion, now omitting the reference inversion. The largest power of noise amplification is $h^{-2-r}$. The resulting pointwise root-mean-square error is bounded by

```math
C\left(h^s+\frac1{Nh^{2+r}}+\frac1{\sqrt{N h^3}}\right).
```

Take $h$ proportional to $N^{-1/(2s+3)}$. The middle term is no larger in order than $h^s$ since $`r\le1\lt s+1`$. This proves the rate.

## 4. Reproduction and boundary

Run `python3 -I -B metric/check_distance.py` for [checks](check_distance.py) and [recorded results](distance_results.txt). The rank-three argument for general two-angle arms uses the velocity bound in $L^2$. The [two-angle argument](area.md) gives a different sharp law for $`p<2`$ with unbounded $v$ travel.
