# Can the observer choose when to measure?

There are two different kinds of guarantee in the [seven-time experiment](seven.md). A clock can be designed to work for every model. Or the clock can be randomized so it works with probability one for each model fixed before the random times are drawn. They have different sharp thresholds.

| Required guarantee | Number of sampling times, including the initial event |
|---|---|
| Every admissible model, with continuous feedback inside a fixed time budget | **Seven**. Choosing later times from earlier measurements cannot improve the fixed schedule. |
| Probability one for each fixed admissible model, allowing randomized feedback inside a fixed time budget | **Five**. Random times chosen in advance suffice. |

These are exact results for the [three Ricci scalars](nine.md), with known elapsed times. A time budget $T>0$ is a common upper bound on the last proper time. Consider models regular throughout $[0,T]$. Feedback uses only preceding times and observed values, with a random seed independent of the model if allowed. The lower bounds already apply with $`\Lambda=0`$ and increasing $t$. There is no uniform lower bound here on the curvature scale. We allow zero twist and either sign of the mass parameter $m$. In the randomized lower bound, decisions and estimates are jointly measurable functions of the seed and recorded values with Borel dependence on histories. A rule defined only on admissible histories can be extended by default choices on the remaining inputs when its domain is Borel.

In the first row "continuous" means the resulting schedule varies continuously on every regular parameter neighborhood. This holds, for example, if the rule chooses each successive time as a continuous function of its recorded history. The second row allows **arbitrary measurable** timing decisions. Times can come arbitrarily close. We count every alarm and allow the observer to take all three numbers each time. The upper bounds actually use $R$ each time, the Ricci square twice and $`\mathrm{Ric}(T,T)`$ once. This gives eight scalar readings for the randomized protocol. On a given compact regular class, even a [finite menu of alarm times](menu.md) works in five steps, with error bounds. We do not optimize the number of scalar values. For a quantitative limit on all the schedules with bounded errors see the [short-window test](window.md).

Even with [fixed positive couplings and supplied calibration](locked.md), the lower bounds persist for a suitable initial radius and angular momentum at zero cosmological constant. For general background on distinguishing analytic parameter families through generic experiments, see [Sontag, Theorem 2 and Lemma 2.1](https://arxiv.org/pdf/math/0111135#page=8). The exact counts here use the clock model and depend on how the times are selected.

## 1. Why six continuous choices still fail

Use the [six-alarm contact pair](sampling.md#2-six-times-can-always-be-fooled). Recall its analytic function $`A(s,\theta)`$, equal to the difference in elapsed times at the radius reached by the first model after proper time $s$. It vanishes at $s=0$. The first five positive-order Taylor coefficients vanish at $`\theta_*`$ with invertible Jacobian in the five parameters $`\theta`$.

For a vector of small normalized times $`s=(s_1,\ldots,s_5)`$ set
```math
D_j(s,\theta)=[0,s_1,\ldots,s_j]A(\cdot,\theta),\qquad 1\le j\le5,
```
using divided differences. These functions are analytic even at coincident nodes. Indeed for the monomial of degree $n$ the divided difference is zero for $`n\lt j`$ and otherwise the sum of all monomials of degree $n-j$ in the nodes, with coefficient one. This follows by the divided-difference recursion or the generating function $`z^j/\prod_i(1-s_i z)`$ including exactly the nodes in use. Applying this to a convergent Taylor series preserves convergence near zero since the number of monomials grows only polynomially with $n$.

At the collapsed schedule $s=0$, $`D_j`$ is exactly the coefficient of order $j$. The implicit function theorem supplies a single continuous $`\theta(s)`$ solving all five equations throughout a neighborhood of zero. These equations force $A$ to vanish at each scheduled time by Newton interpolation. Both models stay regular on a common short interval. Crucially there is no condition on the separation of the times.

For sufficiently small $`\eta>0`$, the construction covers the closed simplex $`0\le s_1\le\cdots\le s_5\le\eta T`$. Scale both models by the factor $`\eta^{-2}`$ from [the contact construction](sampling.md#2-six-times-can-always-be-fooled), so physical time $`\tau`$ corresponds to normalized time $`\eta\tau`$. For each $s$, run the actual feedback clock on the scaled **first** model with parameters $`\theta(s)`$. Multiply its five chosen times after the initial event by $`\eta`$. This is a continuous map from the simplex into itself. [Brouwer's fixed point theorem, Satz 4](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/brouwer2.pdf#page=19) gives a fixed schedule.

At that schedule the shrinking and scaling cancel. The second model gives the same three readings at every alarm, so by induction the clock makes the same choices on both models. One has zero twist, the other has positive twist. A shorter continuous schedule can be padded by repeating its last time for this argument. The seven-time upper bound is the [fixed schedule](seven.md). With [discontinuous exact feedback](choices.md), five times suffice for every model.

## 2. Five randomized times suffice for each fixed model

Take time zero and four further ordered times with a joint density in the interval, independently of the model. Once the readings agree, [the algebraic calibration](sampling.md#1-eleven-numbers-at-eight-known-times) fixes the common $`\Lambda,K,L`$ and every sampled $t$, including $t(0)$. The monotonicity direction is fixed too. Only $p=(b,m,J)$ can still differ.

Hold the true model fixed. For an alternative $p$ let
```math
H(p,s)=t_{\rm alt}(s)-t_{\rm true}(s)
```
on the common regular interval. It is analytic in the parameters and time, including by local extension at zero squared parameters, by inversion of the elapsed-time integral with positive integrand. For $p$ different from the true triple, it cannot be identically zero by the [seven-time theorem](seven.md). Thus each zero has some finite multiplicity.

At an ambiguity with times $`s_1,\ldots,s_4`$ and multiplicities $`d_1,\ldots,d_4`$, solve the four equations
```math
\partial_s^{d_i-1} H(p,s_i)=0 .
```
The Jacobian with respect to the four times is diagonal and invertible. Locally all such ambiguities **of those multiplicities** are contained in the graph of a smooth map from three parameters to four times. These graphs have images of four-dimensional measure zero. On bounded cubes of bounded derivative this follows by covering the source with $`O(\epsilon^{-3})`$ cubes of side $`\epsilon`$ and each image by a ball of radius $`O(\epsilon)`$. Use countably many such cubes. For each multiplicity vector a countable subcover of the local neighborhoods suffices by second countability, and there are countably many multiplicity vectors. This proves uniqueness almost surely.

A measurable inverse exists on unique records. Exhaust the regular model and time domain by compact sets. The forward images of each compact set are compact, and the records with two fits form a countable union of compact images by bounding their separation below by $1/n$. On unique records the preimage under the inverse of a closed parameter set is obtained by imposing that closed condition before taking the compact images. Extend arbitrarily elsewhere.

This probability-one assertion fixes the model first. Every realized schedule still admits a bad pair if the pair is chosen after seeing the schedule. There is no conflict with the six-time example.

## 3. Four alarms cannot give the randomized guarantee

Even with a measurable rule using private randomness, four alarms in the bounded window cannot recover the parameters almost surely for each model. More quantitatively, for any proposed protocol and every $`\epsilon>0`$ there is an admissible model on which the proposed protocol has probability at least $`1/2-\epsilon`$ of misclassifying its twist into two separated ranges. The ranges below are fixed for the dimensionless ratio $b/t(0)$. This lower bound concerns the unrestricted scale family. It does not imply the same risk on every compact parameter set.

### Two branches with the same local coordinates

Use the unscaled [contact pair](sampling.md#2-six-times-can-always-be-fooled) with fixed
```math
\Lambda=0,\qquad L=7/5,\qquad K=625/464,\qquad t(0)=1.
```
For each branch vary $`b,J,U=m\sqrt{1-b}`$. The Jacobian determinants of the first three coefficients of $G(1+z)$, starting at degree zero, in that parameter order are respectively
```math
-159685/178176,\qquad 1866265/2138112 .
```
These are [rational calculations](check_schedule.py). By the same triangular integration and inversion as in the contact proof, the first three positive-order coefficients of $t(s)$ also provide smooth local coordinates $`y=(y_1,y_2,y_3)`$, and coincide at the pair. Explicitly the elapsed-time derivative is a known positive factor times $G^{-1/2}$, so each new coefficient enters with nonzero multiplier. Integration and series inversion retain this property.

The first branch is at $b=0$. Extend locally across this boundary for the inverse function theorem, then move its center slightly into $b>0$. The second branch's image contains a neighborhood of the original common point. We can therefore choose a common closed cube $B$ of positive volume in the interior of both images with
```math
0\lt b<1/40\quad\text{on branch one},\qquad b>1/15\quad\text{on branch two}.
```
All other regularity inequalities persist. These separated ranges for $b/t(0)$ survive scaling.

### Why arbitrary measurable timing still leaves overlap

Choose a branch with equal odds and take its coordinate $y$ uniformly in $B$, independently of the clock. Scale the model by $`\eta^{-2}`$ as in section 1. Give the clock even the common calibration and scale. Its observations then amount to evaluating the unscaled $t(s)$ at normalized times $`s_i=\eta\tau_i`$ in $`[0,\eta T]`$. The initial reading is common. Condition on the entire random seed, so the next time is a measurable function of the preceding record.

For the three later readings define
```math
z_i=[0,s_1,\ldots,s_i]t,\qquad 1\le i\le3 .
```
By Newton interpolation the recorded values and times can be reconstructed from the seed and $z$ in order. If a rule stops early, repeat the last time in the analysis and use the extended divided differences. The actual rule gets no derivative information at repeated times. It is still a function of the seed and these possibly more informative variables.

For fixed nodes in the small interval the partial coordinate transformations
```math
F_i(y)=(z_1,\ldots,z_i,y_{i+1},\ldots,y_3),\qquad F_0(y)=y
```
are uniformly $C^1$ close to the identity on a slightly larger cube, on both branches. This follows from section 1 at the collapsed schedule with parameters $y$. For sufficiently small $`\eta`$ each has a smooth inverse on a common neighborhood of $B$. For example solve $`y=x-(F_i(y)-y)`$ by contraction on the larger cube for each such $x$.

At step $i$, with earlier nodes fixed by the available prefix, the update is $`F_i\circ F_{i-1}^{-1}`$ with these nodes and the newly selected node. It changes only coordinate $i$. Along that coordinate it is uniformly close to the identity, with derivative uniformly close to one, because the node choices depend **only on the earlier coordinates**. No derivative of any scheduling rule is taken. Impossible histories may be assigned an arbitrary allowed continuation. Starting in $B$, all intermediate points remain in the common neighborhood by uniform closeness.

Here is a measure argument making the last step explicit. Each update sends the uniform law on $B$ to within $o(1)$ in total variation of that same law, uniformly in the seed. Fix all other coordinates. A uniform interval is sent by an increasing map to an interval with endpoints displaced by $o(1)$ and density changed by a factor $1+o(1)$ on the overlap. Integrate the bound over the other coordinates. The actual input after the first step need not remain uniform, but applying the same measurable map cannot increase total variation distance. Extending each update arbitrarily outside its neighborhood and iterating the triangle inequality gives the same $o(1)$ conclusion after three steps.

Thus on each branch the final law of the seed and $z$ approaches the same product of the seed law with the uniform law on $B$. The actual data are a common measurable function of these, so the two data laws differ in total variation by $o(1)$. Under equal prior odds every classifier errs with probability at least $(1-o(1))/2$, by applying the definition of total variation to its decision event. Some fixed model in these priors has error at least $`1/2-\epsilon`$ for sufficiently small $`\eta`$. This proves the lower bound, including for clocks whose random choices depend on the preceding measurements.

Run `python3 -I -B metric/check_schedule.py` for the [exact checks](check_schedule.py) and [recorded results](schedule_results.txt). The topological and measure arguments above are analytical.
