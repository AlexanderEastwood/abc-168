# Five times with exact, discontinuous feedback

Within the same bounded interval as the [random clock](schedule.md), an observer choosing times from earlier readings can guarantee exact recovery in **five sampling times for every admissible model**, even without randomness. Four cannot work, by the two-branch lower bound in [section 3 of that experiment](schedule.md#3-four-alarms-cannot-give-the-randomized-guarantee).

The timing rule is Borel measurable. It uses exact real observations and may be discontinuous. In particular it cannot be continuous on all regular parameter neighborhoods, by the [continuous feedback obstruction](schedule.md#1-why-six-continuous-choices-still-fail). The proof is an existence result with countable choices. A [compactness argument](menu.md) gives a finite decision tree and error bounds on any fixed compact regular class.

## 1. The choices

Fix the time budget $T>0$ and restrict to trajectories regular throughout $[0,T]$. Use time zero, one fixed positive time and then three further times, each in a separate prescribed open subinterval after the fixed time. Order these three subintervals and give each positive length. Read $R$ at all five times, the Ricci square at the first two, and $`\mathrm{Ric}(T_{\rm obs},T_{\rm obs})`$ once at the initial event with the unit tangent $`T_{\rm obs}`$. This uses eight scalar values. The guarantee concerns the number of times.

Here is the idea. After two readings the possible models lie on surfaces. The observer chooses a third time to reduce each surface to curves, a fourth to reduce the curves to a countable list, and a fifth to separate every pair on that list. The time has to be chosen **before** knowing the next reading. We therefore need a reduction valid at every possible level of that reading.

Use the [algebraic calibration](sampling.md#1-eleven-numbers-at-eight-known-times) on the first two events. It determines $`\Lambda,K,L,t(0)`$, the second radius variable and the orientation (increasing or decreasing $`t`$). Each subsequent $R$ is equivalent to a value of $t$. The remaining parameters are $b,m,J$. To include boundaries, represent
```math
b=\beta^2,\qquad J=\nu^2,\qquad \beta,\nu\in\mathbb R.
```
The extra signs do not have to be identified.

Fix a choice of orientation. The predicted value $t(s)$ is jointly real analytic in the parameters and the time near every regular trajectory, locally also for parameter variations just beyond the physical inequalities. This follows by inverting the [elapsed-time integral](nine.md#2-an-equation-for-elapsed-time) with the prescribed orientation. On the compact observation interval its smooth positive integrand is analytic in all variables with a neighborhood of regularity. For the first **positive** time $`s_1`$, the prediction has nonzero partial derivative with respect to $m$. Indeed $`\partial_m G=(t-b)^{3/2}>0`$ strictly decreases the integrand when $m$ increases, and the moving endpoint has nonzero coefficient on differentiation. This works for either orientation.

The equation for the second observed value thus solves locally for $m$ as an analytic function of $`(\beta,\nu)`$ and the previous data. Use open rectangles in $`(\beta,\nu)`$. All points in each rectangle are admissible models for the calibration, after shrinking if necessary. The signs of $`\beta,\nu`$ and the special case $L=0$ cause no difficulty. The use of squares keeps the unknown momenta and twist within their physical ranges. At each stage below candidate sets are covered by countably many charts, as justified in section 3.

## 2. From surfaces to points

For each chart select two points of its open rectangle with different $`\beta^2`$. The two underlying model trajectories are distinct by the [seven-time uniqueness theorem](seven.md). In particular their radius predictions cannot agree identically on any open time interval. Their agreement times are isolated by analyticity. Choose a time $`s_2`$ in the first available subinterval avoiding agreement for every selected pair. A countable union of discrete sets cannot fill any open interval. On every rectangle the prediction at $`s_2`$ is now a nonconstant analytic function.

After reading the third value of $t$, subtract it from that prediction on each rectangle, obtaining an analytic residual $H$. It is not identically zero. At every zero it has a finite positive order $k$ in the two free coordinates. There is a derivative $`\partial^\alpha H`$ of order $k-1$ that vanishes there and has a nonzero first derivative in some free coordinate. Solve $`\partial^\alpha H=0`$ for that coordinate locally by the analytic implicit function theorem. Doing so over all such choices gives a countable collection of analytic interval charts covering all zeros. A chart can contain extra points where $`H\ne0`$. This is harmless. Each chart still describes physical models regular in the window, and either $`\beta`$ or $`\nu`$ varies as its free coordinate.

For every interval chart take two points whose free coordinate has different squares. Their model parameters again differ, so choose time $`s_3`$ in the second subinterval avoiding every such pair's agreement times. Subtracting the fourth observed value now gives a nonconstant analytic function on each interval. Each zero is isolated, so only countably many candidate triples remain.

Choose time $`s_4`$ in the last subinterval avoiding agreement for **every pair** of distinct remaining triples, discarding sign duplicates. All choices use only the earlier record. This time every possible reading singles out at most one triple. Since the true model has remained in the list, the rule recovers it.

## 3. Making one rule for all histories

We detail measurability because an independent choice after seeing each hypothetical history would not itself give a Borel rule.

* Include the known parameters, earlier times and earlier radius values as Euclidean variables at every step. Work first with these as free variables, before substituting the timing policy. At a regular implicit-function point choose a product box in history and the still-free coordinates, with an analytic solution defined there. Restrict to the relevant orientation and admissible calibrations. The neighborhoods in the full graph variables on which these descriptions hold have countable subcovers by second countability. For the zero sets in section 2 take a separate cover for each chart, derivative and choice of solved coordinate. The zero set of a one-variable nonconstant analytic function can be described this way too, using the derivative of order one less than the multiplicity at each root. This gives a countable list of candidate functions of the history with Borel domains. One can test all earlier observations for equality to remove extra points at the last step.
* Choose the two witnesses in each fixed free rectangle or interval with rational coordinates and the required distinct squares. Each agreement test is active on a Borel domain and is continuous in time and Borel in the known history. At the last step activate a pair only if its two underlying parameter triples are distinct.
* To avoid countably many closed agreement sets within a prescribed open subinterval, start with a nondegenerate compact interval strictly inside it. At step $j$ take the first nondegenerate rational closed interval in a fixed enumeration contained in the previous interior, of length at most $2^{-j}$, where the $j$-th active test has strictly positive minimum absolute difference. If that index is inactive, omit its inequality. Such intervals exist because a nontrivial analytic difference has no interval of zeros. Each decision is Borel, since the minimum can be computed as an infimum on a countable dense subset. The unique limit time is Borel and avoids every active agreement. Finite lists can be padded with inactive indices.

Composition along this finite experiment gives the claimed rule. At the end select the first matching candidate in the enumeration. Off the set of possible records use arbitrary fallback values when tests fail. This construction resolves the discontinuous timing question only for this particular observation model. It places no constraint on the count of alarms for different observables or on the arithmetic refinement.

Run `python3 -I -B metric/check_choices.py` for [examples of the chart and selection steps](check_choices.py) and [recorded results](choices_results.txt). The analytic covering and existence proof are not numerical inferences.
