# One falling gradiometer versus an array around the whole torus

For a sufficiently short observation, **one ideal observer taking one two-component tidal reading per mode can beat a whole array recording the full curvature continuously** in every competing geometry in the [fixed square comparison](select.md). More instruments cannot compensate for a signal that starts at a later power of proper time under this noise model. Giving only the competing array a growing launch advantage can overturn the comparison. We find the exact power of the time budget that separates the two regimes.

## 1. The two experiments

Compare different spacetime geometries with $p=1$, $Kp=1/2$, the primitive square torus, fixed boost in each geometry and the first $`n\ge2`$ positive nonuniform curl modes. All other profiles vanish. Use the same [coefficient disks of radius $M>0$](select.md#1-what-is-optimized) in a **common reference normalization**. Changing the observer does not change these input amplitudes.

* In the axial unit geometry, one observer launches normally from a marked point with $`ds/d\tau=1`$. Use the [two tidal components and $n$ times](tidal.md) over $`0\le\tau\le T`$.
* Competitors are inequivalent under square symmetries and must admit at least $n$ such modes. Give a competing geometry all launch points on the torus and all future unit normal launches with $`0\lt d=ds/d\tau\le D`$. Allow simultaneous continuous access to **every component of the Riemann tensor** in the respective parallel frames. At launch take the velocity, the perpendicular unit normal and the two marked angular axes. The readings are indexed by launch point, velocity and elapsed proper time. No coordinates along the flights are supplied.

Here $`\tau`$ is proper time and $`D\ge1`$. The parameter $d$ is a null-coordinate factor, not a spatial speed. Initially $`dt/d\tau=1/(2d)`$. The Lorentz factor relative to the reference launch is $(d+d^{-1})/2$, so $`\log d`$ is a signed rapidity. The upper bound on $d$ leaves even arbitrarily negative rapidities available.

At each reading allow arbitrary additive error of Euclidean norm at most $`\varepsilon`$, using all frame components for the array. Errors can be correlated across space and time. This rules out a statistical gain from averaging independent noise. Use the deterministic worst-case maximum error in the $n$ amplitude pairs, with best possible estimation for each protocol. As in [the boost comparison](select.md), compare experiments defined on the allowed inputs. There is no detector backreaction in this problem.

**Bounded launch factors.** For every fixed $M,D$ there is $`T_0(M,D)>0`$ working for all $`n\ge2`$ and all competing boosts. For $`0\lt T\lt T_0`$ the single observer has strictly smaller worst-case error at every positive noise level for which its own error is below $M$. At error $M$ both experiments have lost all guaranteed improvement over guessing zero. With exact observations the single observer recovers the inputs exactly. The same comparison holds when $D=o(T^{-1/18})$ as $`T\to0`$.

## 2. How late is the closest competitor?

Let $`b=b_n`$ be the axial unit label $q=j+1$ at rank $n$, and $`Q_*`$ the smallest corresponding label of any inequivalent competing boost.

| Rank | $b$ | $`Q_*`$ | $`\gamma_n=1-b/Q_*`$ |
|---:|---:|---:|---:|
| 2 | 17 | 18 | $1/18$ |
| 3 | 99 | 178 | $79/178$ |
| $`n\ge4`$ | $`b_n`$ | $`2b_n`$ | $1/2$ |

The [gap theorem](order.md) gives the scaled ladders with labels $`d_0 b_i`$ for positive integers $`d_0`$ and all other spectra with consecutive label ratios at least nine. Among scaled competitors $`d_0=2`$ minimizes each rank. At $`n\ge4`$ all remaining models have $`Q\ge2\cdot9^{n-1}>2b_n`$, by comparison at $n=4$ and growth of $`b_n`$ by a factor below six.

The bound at rank two is attained by the axial boost with $`a=|\eta|^2=3/4`$. At rank three outside the scaled family, the first label must be 2 to have any chance of beating 178. Then $`a\ge3/4`$, and all labels are even since they are a common integer times odd integers by the gap theorem. If the second label exceeds 18 it is at least 20, giving a third of at least 180. For second label 18 use the sharper ratio formula there. It gives
```math
 q_3/18\ge5+\sqrt{24}\sqrt{1-1/(a\cdot18^2)}\ge89/9 .
```
This proves $`q_3\ge178`$. At $a=3/4$ on an axis the pairs $(q,m)=(2,1),(18,11),(178,109)$ work.

## 3. A wave that hides from the entire array

Let the last competing label be $Q$. Excite just one amplitude of size $`z\le M`$ at that rank, with arbitrary phase. For any launch, translate its origin on the torus and normalize its velocity in the local chart by $s'=s/d$, $`t'=d\,t`$. The [launch transformation](phase.md#1-what-is-fixed-and-what-is-recovered) multiplies the amplitude by $d^Q$ and changes the phase by the spatial translation. With $X$ along the geometric boost of length $`\alpha`$, in the resulting cover coordinates the curl has the form
```math
 c=z d^Q e^{\alpha Q X} u^{Q-1}\sin(kY+\phi).
```
Here $`k,\alpha Q\le Q^2`$ by the [two-mode bound](select.md#2-high-angular-frequency-cannot-compensate-for-late-onset). Put
```math
 B_Q=Q^6 D^Q(2T)^{Q-2}.
```
Whenever $T$ and $`M B_Q`$ are sufficiently small, every recorded curvature tensor differs from the zero-wave reading by at most
```math
 C z B_Q
```
with a common constant. The estimate concerns the complete record, including the change in the trajectory and its frame.

**Proof.** Work in the box $`|u|\le2T`$, $`|v|\le1`$, $`|\alpha Q X|\le1`$, with unrestricted $Y$. The cover metric has wave terms only in $`g_{ui}=A_i`$ and $`g_{uu}`$, with $`A=J\nabla c`$ and $`g_{uu}=(c^2-v^2)/2`$. For $r$ angular derivatives and $l=0,1$ derivatives in $u$, the absolute curl derivative is bounded by a constant times
```math
 zD^Q Q^{2r+l}(2T)^{Q-1-l}.
```
The metric and first derivative differences thus cost at most $`C z B_Q/Q^2`$, and so do the connection differences by bounded invertibility. In curvature, no term with two $u$ derivatives of the wave part of the metric is needed. Indeed the four slots would contain at least three $u$ indices, forcing antisymmetric cancellation. Equivalently use the [explicit components](tidal.md#2-exact-electric-tensor-and-linear-response). Up to three angular derivatives of $c$, or two angular and one $u$ derivative, suffice. The product terms obey the same bound by smallness, yielding $`C z B_Q`$ for coordinate curvature.

The background geodesic and parallel frame in these normalized coordinates start with bounded data independent of $d$. The angular positions remain zero on the background and $`u=\tau+O(\tau^3)`$. Stop provisionally at the first exit from the box or from a fixed bounded neighborhood of the background velocities and frame entries. For position, velocity and parallel frame together, the wave and background differential equations differ at a common state by at most $`C z B_Q/Q^2`$. The background vector field has a uniform Lipschitz bound. Integrating their difference gives a state change at most $`C T z B_Q/Q^2`$, by absorbing a term proportional to $T$ times the supremum change. In particular $`|\alpha Q X|\le C T z B_Q`$. All exit bounds remain strict. Finally the background curvature is smooth with bounded derivatives there, so evaluation along the changed geodesic and in the changed frame preserves the asserted estimate.

**Consequence.** Use the zero-wave array record as common noisy data for the two input signs. The array error is at least
```math
 \min(M,\varepsilon/(C B_Q)).
```
For the single observer the [tidal comparison](tidal.md#4-why-the-same-sample-times-work) bounds the simultaneous error by
```math
 \min(M,C_M\varepsilon/T^{b-2}).
```
Here $`h(T)\ge T`$ and all polynomial prefactors in that estimate are at least one. Since $`Q-b\ge Q/18`$, the ratio of the two linear slopes is at most
```math
 C'_M Q^6(2D T^{1/18})^Q .
```
This tends to zero uniformly over $`Q\ge18`$ for $D=o(T^{-1/18})$, by the ratio test. This also verifies the smallness used in the proof. Comparing the capped bounds proves section 1.

## 4. The launch threshold is sharp

Fix $n$ and $M$. The duration threshold can depend on these and on $D(T)$. The same argument works for every $`D=o(T^{-\gamma_n})`$, since $`Q\ge Q_*`$ gives $`Q-b\ge\gamma_n Q`$. In the other direction, if $`D T^{\gamma_n}\to\infty`$, **one competing observer can beat even a full array with $`d\le1`$ in the axial unit geometry**. The comparison again holds for positive noise until the better experiment saturates. The launch advantage given to the competitor is essential.

To prove this choose a fixed geometry attaining $`Q_*`$ and set
```math
 d=\min(D,T^{-(1+\gamma_n)/2}),\qquad H=dT .
```
Then $`H\to0`$ and $`dT^{\gamma_n}\to\infty`$. Reparametrize the normal geodesic by $`\lambda=d\tau`$, keeping the original wave coefficients. The initial $u$ derivative in this parameter is one and the squared speed is $`-\mu=-1/d^2`$. The angular parallel axes remain orthonormal. The electric block formed with derivatives in $`\lambda`$ is the measured one divided by $d^2$ by bilinearity in velocity.

Here only a fixed finite number of powers $`j_i`$ is used. At times $`\lambda=x_l H`$ for any $n$ distinct fixed $`0\lt x_l\le1`$, the derivative of the rescaled two-component reading with respect to pair $i$ is
```math
 j_i (x_l H)^{j_i-1} M_{j_i}(0)+O(H^{j_i}),
```
where $`M_{j_i}`$ is the invertible [angular matrix](tidal.md#2-exact-electric-tensor-and-linear-response). This estimate holds on the entire coefficient domain, uniformly for $`0\le\mu\le1`$. Indeed the geodesic equations are smooth there near launch with $w$ close to one. Varying pair $i$ introduces a force of order $`\lambda^{j_i-1}`$, changing the state and frame by $`O(\lambda^{j_i})`$. In the electric formula only $`\partial_u S`$ has a direct variation at order $`\lambda^{j_i-1}`$, yielding the displayed leading term. The formula still holds for these parameter velocities since it uses only orthogonality and contraction, with no division by their squared speed.

Divide each block column by $`H^{j_i-1}`$. The limiting matrix is invertible by the generalized Vandermonde argument for the distinct powers $`j_i-1`$ and invertibility of the angular matrices. Integrate the derivative along the line segment between any two inputs. The leading matrix is constant and the normalized remainder is uniformly $O(H)$, so the averaged matrix stays invertible with bounded inverse. Fitting the measured samples bounds the error by
```math
 \min\!\left(M,\frac{C_n\varepsilon}{d^2 H^{Q_*-2}}\right).
```
For the axial unit array with $`d\le1`$, section 3 applied directly to its last mode gives a lower bound $`\min(M,c_n\varepsilon/T^{b-2})`$. The ratio of linear slopes is now bounded by a constant times $`(dT^{\gamma_n})^{-Q_*}`$, which tends to zero.

Thus the exponent separates two opposite outcomes. We do not decide the crossover at a fixed constant multiple of $`T^{-\gamma_n}`$. The result concerns bounded pointwise errors, ideal normal launches and parallel frames. It does not compare all conceivable experiments, assign a probability to a spacetime, or derive gravitational dynamics.

Run `python3 -I -B metric/check_fleet.py` for [checks](check_fleet.py) and [results](fleet_results.txt).
