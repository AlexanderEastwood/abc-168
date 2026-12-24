# A control experiment for interpreting the counts

Can a sharp number of sampling times come from the geometry of a measurement problem alone? Yes. A whole family of examples has sharp thresholds **$2r+1$ with continuous timing** and **$r+1$ with arbitrary measurable feedback**, where $r$ is the dimension of a continuous parameter. The examples are ordinary real polynomials. They use no prime, modular reduction, detector symmetry or gravitational equation.

For $r=3$ this gives seven versus four actual calls to the measurement device. The [calibrated gravity problem](locked.md) instead gives six versus four calls after supplying an initial event. Compare the counts with the same convention about that event. The arithmetic occurrence of seven elsewhere in this project requires its own justification.

## 1. An adaptive upper bound

Let $M$ be a second-countable $r$-dimensional real analytic manifold, possibly disconnected. Let $f(p,t)$ be a scalar real analytic response on $M$ times a common open interval of times. Suppose distinct parameters define distinct time functions. We can choose $r+1$ times by Borel feedback, one in each of $r+1$ ordered open subintervals, and recover every $p$ exactly. If only a subset of $M$ is of interest we may still run the same strategy.

For context [Sontag's theorem 2](https://arxiv.org/pdf/math/0111135#page=8) gives a generic $2r+1$ bound for distinguishing all pairs simultaneously with nonadaptive analytic experiments. The adaptive argument here uses the next observed level to reduce dimension.

Start with countably many analytic coordinate boxes. At any stage cover the remaining candidates by countably many injective analytic charts with $k$ free real coordinates. The charts may include extra points. If $k>0$, pick two distinct interior points in each chart. Choose the next time so it separates every selected pair, possible because the union of their agreement sets is countable by analyticity. On each chart the response at the chosen time is nonconstant. At any point on the newly observed level some derivative of the residual of order one less than its order of vanishing is zero with nonzero gradient. Solving for one coordinate gives an analytic chart with $k-1$ free coordinates covering that part of the level. Use all derivative choices and countably many neighborhoods. These charts are still injective because the remaining coordinates are retained. Once $k=0$, use the final time to separate all pairs of distinct candidates. The [history-dependent box construction](choices.md#3-making-one-rule-for-all-histories) applies at each finite step, including earlier times in the history and using nested intervals for the countable avoidance. This gives one Borel rule for all records.

For each fixed parameter, $r+1$ times drawn with a joint density independently of the parameter also identify it almost surely. As in [the random clock proof](schedule.md#2-five-randomized-times-suffice-for-each-fixed-model), for a competing parameter and a fixed vector of contact multiplicities, the agreement times lie locally on a smooth graph over at most $r$ variables. Countable charts give a null set of such time vectors. This is a pointwise guarantee in the parameter.

## 2. Two polynomial families

For any integer $`r\ge1`$, take $`0<\rho\le1`$, times $`0\le t\le1`$ and $`x=\rho t`$. Use two copies of $`\mathbb R^r`$ with responses
```math
A_p(x)=\sum_{i=0}^{r-1}p_i x^i,\qquad
B_q(x)=(1+x^r)\sum_{i=0}^{r-1}q_i x^i+x^{2r}.
```
They are identifiable as polynomials by their coefficients. The lower bounds already hold on two closed cubes with coordinates bounded in absolute value by $M=2^{2r+1}$. The branch label adds a discrete unknown.

Any $2r+1$ distinct fixed times suffice by polynomial interpolation. For any ordered $2r$ times, allowing ties, expand
```math
\prod_{j=1}^{2r}(x-\rho t_j)=x^{2r}+\sum_{i=0}^{2r-1}c_i x^i .
```
Set $`q_i=c_{i+r}`$ and $`p_i=q_i-c_i`$. The product is exactly $`B_q-A_p`$ and all coefficients are in the cubes by the binomial bound. This gives a continuous choice of an ambiguous pair for every such schedule.

Apply any rule whose resulting ordered times depend continuously on the input model. Map the closed simplex of proposed times to the actual times used on the corresponding $`A_p`$. This is a self-map and has a fixed point by [Brouwer's theorem](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/brouwer2.pdf#page=19). At that point all readings agree with the associated $`B_q`$, so feedback selects exactly the same times on it. Fewer alarms can be padded with repeated times. Thus even continuous feedback requires $2r+1$ times.

## 3. A finite menu that works

Choose $2r+1$ distinct fixed times in advance. Use the first $r$. In each family the readings identify a unique candidate by interpolation, dividing by $1+x^r$ after subtracting $x^{2r}$ in family $B$. Take the remaining alarm at the time of greatest predicted separation among the last $r+1$ choices. The predictions cannot coincide at all of them, since the monic difference polynomial already vanishes at the first $r$ nodes. This proves the $r+1$ upper bound with a finite menu. No deterministic strategy using fewer than $2r+1$ distinct menu entries can work even with repetitions, by the prescribed-root construction.

For fixed $`\rho`$ and menu, this branch test tolerates sufficiently small bounded observation error uniformly. Indeed the difference polynomial formed from the two fits to the first $r$ noisy readings is still monic with the first $r$ roots. The leading coefficient formula for interpolation at the full set $`x_j`$ gives the separation at the selected node at least
```math
\left(\sum_{j=r+1}^{2r+1}
  \frac{1}{\left|\prod_{k\ne j}(x_j-x_k)\right|}\right)^{-1}>0 .
```
In each branch the fitted coefficients are affine in the first readings. Thus their error in the correct branch and its prediction error at every menu entry are bounded by a fixed constant times the measurement error. The final reading identifies the closer prediction for sufficiently small errors. The constants can deteriorate as $`\rho`$ decreases.

## 4. Why $r$ alarms can fail even with randomness

Choose a branch with equal odds and coefficients uniformly in $[-1,1]^r$ independently of the clock. At the $i$-th alarm use the Newton coordinate
```math
z_i=[x_1,\ldots,x_i]f,\qquad 1\le i\le r ,
```
for $`f=A_p`$ or $`B_q`$. In both families, uniformly over nodes in $`[0,\rho]`$, this equals the coefficient of degree $i-1$ plus $`O(\rho)`$, with the same estimate for first derivatives of the difference with respect to the coefficient vector. Indeed every higher degree contributes a homogeneous polynomial of positive degree in the nodes, by the [divided-difference identity](schedule.md#1-why-six-continuous-choices-still-fail). The bound holds also for repeated nodes.

The [successive coordinate argument](schedule.md#why-arbitrary-measurable-timing-still-leaves-overlap) applies in dimension $r$. Conditional on the seed, replace coordinate $i$ by $`z_i`$ successively. At fixed earlier coordinates the times used in this step are fixed, so this is a one-dimensional change of variables uniformly $C^1$ close to the identity. Each step moves the uniform cube law by $`O(\rho)`$ in total variation. The accumulated change is $`O_r(\rho)`$ by contraction under measurable maps. The observed record is reconstructed from the Newton coordinates and seed in both branches.

Consequently the two record laws differ in total variation by $`O_r(\rho)`$. For $`\rho`$ sufficiently small every randomized adaptive classifier using $r$ readings errs with probability at least $1/4$ on some fixed input. The bound is uniform over measurable policies. Together with section 3 this gives the sharp $r+1$ threshold on these examples.

Run `python3 -I -B metric/check_design.py` for [polynomial tests](check_design.py) and [results](design_results.txt).
