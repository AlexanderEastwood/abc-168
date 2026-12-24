# Even if the observer knows the coupling in advance

Fix $`\Lambda=0`$ and **any** prescribed positive $`K_\star=\gamma/(\kappa\sigma^2)`$. Keep the underlying positive couplings fixed. Suppose the initial radius variable $t(0)$, direction of time along $t$ and angular momentum parameter $L$ are also given. The only unknowns are $b,m,J$. Does this remove the difficulty in distinguishing the [twisting geometries](nine.md)?

For any finite positive time budget there are common supplied values of $t(0),L$ for which the sharp thresholds still apply. In fact the same supplied values work on one compact class of unknown triples. Because the initial event is now supplied, we count only **additional** observations.

| Guarantee | Minimum additional scalar curvature readings |
|---|---|
| Every model, continuously chosen times | **Six** |
| Every model, measurable feedback | **Four** |
| Probability one for each fixed model, randomized times | **Four** |

The upper bounds apply to every regular calibration, with the [finite tree and error bounds](menu.md) available on compact classes. The stated minima mean worst case, allowing the initial conditions to vary between classes. The hard class below permits negative values of the mass parameter. The observation rule and set of observables are the same as in [the adaptive experiment](schedule.md). Given the calibration, each reading of $R$ fixes $t$ and hence the other two scalars at that event. The [fixed upper bound](seven.md) needs only six additional readings because the initial data already fix $R(0)$. The [five-time exact strategy](choices.md) and the [randomized strategy](schedule.md#2-five-randomized-times-suffice-for-each-fixed-model) likewise use only four additional readings.

See also [a polynomial control experiment](design.md) on how the number of parameters affects measurement counts.

## 1. A second rational contact

First use auxiliary variables with $t(0)=1$, $L=17/10$, $`b_1=0`$, $`b_2=B`$ and $`U_i=m_i\sqrt{1-b_i}`$. We temporarily extend the coefficient formulas to $K=0$ for an implicit-function calculation. All experiments in the proof use $`K_\star>0`$.

At $B=527/6440$ and this auxiliary $K=0$, put
```math
\begin{aligned}
J_1&=48722953221/4452651068,&
J_2&=12043094469/1113162767,\\
U_1&=-744464000/1113162767,&
U_2&=-245875471731/3584384109740 .
\end{aligned}
```
Both $`J_i`$ and both $`F_i(1)`$ are strictly positive. The Taylor coefficients of orders zero through four of $`G_1(1+z)-G_2(1+z)`$ vanish, and the coefficient of order five is nonzero. The determinant of the Jacobian of the five vanishing coefficients in the variable order $`(B,J_1,J_2,U_1,U_2)`$ is
```math
-\frac{14727795289375}{21095019070700001984}.
```
For reconstruction, expand the [same formula](sampling.md#2-six-times-can-always-be-fooled)
```math
(q_i+z)(1+z-2b_i-K/2)
 + U_i q_i(1+z/q_i)^{3/2}
 + J_i(1+z)^2(q_i+z)/(1+L+z),\qquad q_i=1-b_i.
```
The [rational checks](check_locked.py) recover the four parameters by solving the first four linear equations and verify the fifth and the determinant.

## 2. Continuously chosen times

Use the [divided differences of elapsed-time discrepancies](schedule.md#1-why-six-continuous-choices-still-fail). The nonzero determinant in section 1 persists in those equations up to an invertible triangular factor, exactly as in [the original contact calculation](sampling.md#2-six-times-can-always-be-fooled). Apply the implicit function theorem with both the five normalized alarm times and the auxiliary $K$ as inputs, at the collapsed schedule with $K=0$. The output is $`(B,J_1,J_2,U_1,U_2)`$, varying continuously. The positivity conditions persist.

Choose a sufficiently small $`\eta>0`$. Use $`K=\eta^2 K_\star`$ in that construction and normalize the five additional times to the simplex $`0\le s_1\le\cdots\le s_5\le\eta T`$, where $T$ is the physical time budget. Scale $t,b,L,K$ by $`\eta^{-2}`$, $m$ by $`\eta^{-1}`$ and leave $J$ unchanged. The new $G$ is scaled by $`\eta^{-4}`$ at corresponding arguments, and physical times are $`\eta^{-1}`$ times normalized times. In particular **every schedule** in this simplex has the very same calibration
```math
K_\star,\qquad t(0)=\eta^{-2},\qquad L=17/(10\eta^2).
```
Only $b,m,J$ can vary. The normalized equations involve the couplings through $K$ alone. At the prescribed physical coupling scale $`C=\kappa\sigma`$ realize these triples by $`n=\sqrt{Cb}`$, $`\mu=C^{3/2}m`$ and central momentum magnitude $`\sqrt{CJ}`$.

Apply the [simplex fixed-point argument](schedule.md#1-why-six-continuous-choices-still-fail) to the clock with this supplied calibration. The two geometries give identical observations at all chosen times despite $`b_1=0\lt b_2`$. This proves failure for five additional continuously chosen alarms, even with full calibration.

## 3. Bounded measurable feedback

At the auxiliary pair of section 1 the determinants of the first three coefficients of each $`G_i(1+z)`$ in its own variables $`(b_i,J_i,U_i)`$ are
```math
-\frac{4711790319565}{19475895771432},\qquad
\frac{505626423084985}{2132610586971804}.
```
Thus the [two local coordinate charts](schedule.md#two-branches-with-the-same-local-coordinates) for the first three coefficients of $t(s)-1$ again exist. The inverse function theorem with auxiliary $K$ as a parameter gives overlapping images for all sufficiently small $K$. More precisely, first at zero move the first branch slightly into $`b_1>0`$ and take a small common closed cube strictly inside both images, with
```math
0\lt b_1<1/40,\qquad b_2>1/15.
```
By continuity the very same cube with a slightly larger neighborhood works for every sufficiently small $K$, with these inequalities preserved. The divided-difference transformations converge uniformly in $C^1$ to the identity there as the observation times shrink, including along $`K=\eta^2K_\star`$.

The [three-update measure argument](schedule.md#why-arbitrary-measurable-timing-still-leaves-overlap) therefore applies without changing its conclusion. For sufficiently small $`\eta`$, any three additional alarms, even using arbitrary measurable decisions and private randomization, leave worst-case binary classification error at least $1/4$ between the two separated ranges of $b/t(0)$. The bound can be taken arbitrarily close to $1/2$ by choosing smaller $`\eta`$.

For a common compact class, take two small closed boxes of normalized triples around the auxiliary pair, intersected with $`b\ge0`$, and choose all local charts and the common cube inside them. Shrink the boxes as needed for strict positivity of $F,J$ in a common initial interval for small $K$. Both constructions then fit in their union for a single sufficiently small $`\eta`$. Scale the boxes once as in section 2. This gives the claimed compact class at fixed $`K_\star,t(0),L`$.

Run `python3 -I -B metric/check_locked.py` for [exact checks](check_locked.py) and [saved results](locked_results.txt).
