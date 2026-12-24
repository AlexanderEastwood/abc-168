# How much can a falling clock miss?

**A pure wave and a mixture of four modes can have the same lifetime and the same leading tidal and focusing measurements.** We can prescribe any finite order of agreement of the metric derivatives at launch. With more modes we can also [match the limiting orbit geometry](#4-matching-geometry-to-arbitrary-finite-order-at-both-ends-of-the-experiment) to any finite order. The construction changes the signs of some slopes at a common node. This explains why the sign hypothesis in the [two-moment purity test](stretch.md) matters.

See [which measurements can still distinguish them](contact.md) and [the oscillation that gives the mixture away](subleading.md).

Use the [global Pell model](barrier.md#1-the-scope-of-the-result), with $`\alpha=1`$, the normal clock at the shared zero and all other conventions fixed. The equations of gravity and the full chart are assumed. Write
```math
 j(s)=\sum_{i} b_i s^{q_i},\qquad
 C(s,Y)=-\sum_i \frac{b_i}{k_i}s^{q_i-1}\sin(k_i Y),\qquad
 k_i^2=q_i^2-1 .
```
The launch derivatives use the original coordinates. Section 4 compares the limiting orbits in coordinates centered separately at each orbit.

Use finitely many positive Pell weights $`q_i\ge3`$. The independent variable $s$ here is a coordinate. The clock measures proper time $`\tau`$.

## 1. Matching the endpoint

Choose any allowed weight $`q_0`$ and three distinct, increasingly ordered higher ones $`q_1,q_2,q_3`$. First use the pure reference $`j(s)=s^{q_0}`$. The limiting coordinate $`s_0>0`$ and positive number $`c_0`$ are fixed by [the nodal calculation](escape.md#3-the-observer-launched-from-the-central-torus) as follows.
```math
 j_0=s_0^{q_0}=\frac{c_0}{q_0+c_0},\qquad
 c_0^2=3/2-j_0,\qquad c_0>1.
```
Let
```math
 v_i=\left(\prod_{\ell\ne i}(q_i-q_\ell)\right)^{-1},\qquad
 j_\theta(s)=s^{q_0}+\theta\sum_{i=0}^3 v_i(s/s_0)^{q_i}.
```
The four $`v_i`$ are nonzero, alternating in sign, and $`\sum_i v_i q_i^r`$ vanishes for $r=0,1,2$ and equals one for $r=3$. This is the leading coefficient of the four-point Lagrange interpolant of the monomial of degree $r$.

Consequently $`j,m=(s\partial_s)j,n_2=(s\partial_s)^2 j`$ at $`s_0`$ are unchanged. This exactly preserves the limiting orbit equations and
```math
 K_0=n_2+c_0m+(j_0^2-2j_0)/2
```
there. The [two tidal coefficients](stretch.md#1-two-readings) are $`I=1/(2c_0^2)`$ and $`J=K_0/c_0^2`$. In the oriented frame the limiting scaled curl is zero on the common node. Hence these waves also have identical [focusing frequency, angular growth and gyroscope drift](focus.md) provided the normal clocks really reach the intended orbit. This last qualification is important. Matching formal roots alone gives no information about the launch.

## 2. A scaling that matches actual lifetimes

For $h>0$ prescribe the physical wave
```math
 j_{\theta,h}(s)=j_\theta(s/h).
```
Its target orbit is now at $`h s_0`$, with exactly the same $`j,m,n_2`$ and $`c_0`$. We show that the actual lifetime near $h=0$ is a smooth function
```math
 \tau_*(\theta,h)=h\,\mathcal T(\theta,h^2),\qquad \mathcal T(0,0)>0 .
```
This also gives the large-amplitude asymptotic of the pure experiment. With coefficient $`A=h^{-q_0}`$ the lifetime is $`\mathcal T(0,0)A^{-1/q_0}+O(A^{-3/q_0})`$.

Apply [time rescaling](phase.md#2-the-geodesic-and-the-proper-time-powers) by $h$ to the physical clock. In the rescaled parameter the profile is $`j_\theta`$, the initial $`w=\dot u=1`$ and the squared speed is $`-\mu`$ with $`\mu=h^2`$. The dot in this section uses the rescaled parameter. Smooth dependence on $`\mu`$ at zero uses the geodesic equations before taking the logarithm of $u$. The case $`\mu=0`$ is a null launch. Its affine normalization is fixed by $w=1$ initially.

On $u>0$ put $`\xi=\log u`$, $`x=\log s`$, $W=x'$, $c=uv/2-1$ and $e=u/w$, with prime denoting differentiation in $`\xi`$. The [shared-node equations](barrier.md#2-a-sufficient-condition-in-one-direction) still hold with $`D=\mu e^2`$, so
```math
 \begin{aligned}
 x'&=W,& e'&=-ce,& W'&=-m+c(1-j-W),\\
 2c'&=\mu e^2+W^2-W(1-j),&&&
 2c^2&=3-2j-W^2-\mu e^2 .
 \end{aligned}
```
These follow by keeping the speed parameter in normalization. The Killing momentum stays zero. The rescaled elapsed affine time per $`d\xi`$ is $e$, including at $`\mu=0`$.

**Reference null launch.** Take $`\theta=\mu=0`$. Then $D=0$ and $W,c,s$ are bounded by the constraint. The increasing function $`\mathcal L=2c+x-j/q_0`$ has derivative $W^2$, and bounds $s$ away from zero after a fixed positive $u$. The bounded system continues to every increasing $`\xi`$ since $e'=-ce$ keeps $e$ finite and positive on finite intervals. Thus $`W\to0`$ by integrability of its square and bounded derivative. Every accumulation point of $(s,W,c)$ satisfies $`q_0 j=c(1-j)`$, again by time translation. Values $`j\ge1`$ are excluded, since equality is impossible and for $j>1$ the required $`|c|`$ exceeds $`q_0`$ whereas $`c^2<1/2`$. The remaining root is exactly $`(s_0,0,c_0)`$. The full trajectory therefore converges to $`(s_0,0,c_0,0)`$ in $(s,W,c,e)$, since $`c_0>0`$. Its remaining affine time is finite and strictly positive at every finite section.

**Nearby rescaled launches.** Fix a sufficiently late section $`u=u_1`$ on this null launch. Nearby $`(\theta,\mu)`$ arrive smoothly there, since $w>0$ and the preceding interval is finite. From then on use the positive square root for $c$ and the three equations for $x,W,e$. Their common fixed point is $`(\log s_0,0,0)`$. The eigenvalue in $e$ is $`-c_0`$ and the remaining linearized equation is
```math
 (\delta x)''+c_0(\delta x)'+(K_0+1/2)\delta x=0 .
```
This follows by differentiation, since $`c_x=-m/(2c_0)`$ at the orbit. All real parts are strictly negative by $`K_0>0`$. Thus nearby data follow the same orbit asymptotically **within the invariant node**, even with the mixed signs. For a direct justification use the exponentially weighted contraction in [the stable graph argument](stability.md#3-why-adjusting-the-angle-suffices) with only its stable variables. The right sides are smooth on a common neighborhood, the constants can be taken uniform and the solution depends smoothly on the parameters in that weighted norm. Integration of $e$ on the remaining half line is a bounded linear functional there. Adding the preceding affine time proves the asserted smooth positive $`\mathcal T`$. For the smooth extension one can even allow small negative $`\mu`$ in the equations. Only $h>0$ is used for the clocks.

Since $`\partial_h(h\mathcal T(\theta,h^2))`$ is positive at $(0,0)$, it remains positive nearby. For every small fixed $`h_0>0`$, the implicit function theorem gives $`h(\theta)>0`$, $`h(0)=h_0`$, with
```math
 \tau_*(\theta,h(\theta))=\tau_*(0,h_0).
```
All sufficiently small nonzero $`\theta`$ give mixtures of four modes. At each fixed $`h_0`$, these physical profiles are small perturbations of the pure profile, so [the focusing theorem](focus.md) applies to the normal nodal launches using a common sufficiently late section. The angular growth exponent is still the positive root of $p(p+1)=J$. In the separation experiment this follows also by continuity of the nonzero expanding projection for the pure launch.

For the other amplitude limit see [detecting a weak wave by the clock lifetime](lifetime.md).

## 3. What this equality covers

Take $`q_0>N+1`$. The metric derivatives on the central torus through order $N$ all agree with the zero-wave values. Thus for any prescribed finite order we have two different waves matching these launch data, the future lifetime and all the following **limits**.

* The scaled Ricci trace $I$ and transverse component $J$.
* The growth exponent $p$ and limiting ratios of consecutive focusing intervals and volume peaks.
* The signed limiting scaled curl and the gyroscope drift, both zero here.

The profiles differ in $`(s\partial_s)^3j`$ at their corresponding limiting orbits by $`\theta`$. They have different frequency support, so no relabeling or angular translation identifies them. The construction matches neither the entire records nor necessarily the subleading terms or the absolute phases of the focusing events. The [complete short-time data](phase.md) can distinguish the profiles. For a **fixed** $`q_0`$ we make no claim of hiding its first nonzero launch derivative from arbitrarily precise observations.

## 4. Matching geometry to arbitrary finite order at both ends of the experiment

A stronger version makes the local metric derivatives agree both at launch and along the limiting orbit. Fix an integer $`d\ge2`$ and use $d+2$ weights in increasing order, including the pure reference. Set
```math
 v_i=\left(\prod_{0\le\ell\le d+1,\ \ell\ne i}(q_i-q_\ell)\right)^{-1}
 \quad(0\le i\le d+1).
```
Use the same perturbation with this longer list. Lagrange interpolation now preserves the moments through degree $d$, while changing degree $d+1$ by exactly $`\theta`$. The first three preserved moments suffice for the entire launch and lifetime proof in section 2. For any separate prescribed launch order $N$, start high enough that $`q_0>N+1`$.

To see what the higher moments mean geometrically, put $`s_*=h s_0`$, $`a_i=b_i s_*^{q_i}`$ for the physical coefficients and
```math
 \chi=\log(s/s_*),\qquad H=st,\qquad Q=sC
  =-\sum_i a_i \exp(q_i\chi)\frac{\sin(k_iY)}{k_i}.
```
Identify orbit neighborhoods by the same $`(\chi,H,X,Y)`$ coordinates. The limiting orbit has $`\chi=Y=0`$, $`H=2+2c_0`$, with $X$ varying. This comparison allows different limiting values of the unmarked coordinate $s$. The only possibly nonzero derivatives of $Q$ at the orbit have an odd number of $Y$ derivatives. They are
```math
 \partial_\chi^a\partial_Y^{2b+1}Q
 =(-1)^{b+1}\sum_i a_i q_i^a(q_i^2-1)^b .
```
For total order at most $d+1$ the polynomial degree is at most $d$. Hence all the corresponding derivatives of $Q$ agree. The [orbit metric](escape.md#1-finding-an-escaping-orbit) uses only $Q$ and its first derivatives, as well as $H$ and the fixed coordinate differentials. In particular its derivatives agree through order $d$, and the curvature and its covariant derivatives agree through order $d-2$.

Conversely, in these marked coordinates $`g_{\chi X}+g_{\chi\chi}=-Q_Y`$. Its successive $`\chi`$ derivatives along the orbit recover the moments. The two metrics therefore differ at order $d+1$. More generally, if two scaled coefficient lists agree in moments through $d$ and their combined support contains at most $d+1$ weights, the Vandermonde matrix forces those lists to coincide. The $d+2$ distinct weights used here are minimal for **different scaled lists** with this agreement. No such count is asserted for data without the marked coordinates.

These orbit points lie in the original smooth coordinate chart. The singularity concerns a tangent that grows without bound during an infinite number of turns. Matching local metric derivatives at the orbit does not provide an extension of that tangent, or force matching rates of approach.

Run `python3 -I -B metric/check_impostor.py` for [checks](check_impostor.py) and [output](impostor_results.txt). The existence and tuning proof is analytic.
