# Five alarms can tolerate measurement errors

The [exact five-time strategy](choices.md) makes countably many choices using exact data. On **any given compact regular class** one can instead preselect a finite menu of alarm times and a finite decision tree. Even if errors change the branch taken, the selected measurements determine the normalized parameters up to $`O(\epsilon)`$ for sufficiently small absolute errors $`\epsilon`$ in the eight readings. This bound concerns squared twist. For the magnitude of twist the worst-case bound is $`O(\sqrt\epsilon)`$ near zero.

The schedule may jump at decision boundaries. The estimated parameters remain accurate on both sides. We prove existence of such menus without a practical upper bound on their size, conditioning or required precision.

Use the [same experiment](schedule.md) on $[0,T]$ with data
```math
R(0),\ R(s_1),\ R(s_2),\ R(s_3),\ R(s_4),\quad
\mathrm{Ric}_{ab}\mathrm{Ric}^{ab}(0),\
\mathrm{Ric}_{ab}\mathrm{Ric}^{ab}(s_1),\
\mathrm{Ric}(T_{\rm obs},T_{\rm obs})(0).
```
Here $`T_{\rm obs}`$ is the unit tangent. The first positive time $`s_1`$ is fixed. Choose three disjoint, ordered open intervals strictly between $`s_1`$ and $T$ for the remaining alarms. A model has the seven continuous coordinates $`\lambda=(\Lambda,K,L,t(0),b,m,J)`$ and a discrete orientation. Use the ordinary parameter distance, adding one for different orientations. Require regularity throughout the window. All differential arguments use smooth extensions in the squared parameters at their zero boundaries.

## 1. Arrange local sensitivity at every candidate

Apply the [first four steps](choices.md#2-from-surfaces-to-points) with exact data. For each possible history at this point there are only countably many candidate parameters. We will choose the last time to give an injective differential at **every** such candidate as well as to separate every pair. When taking differentials we keep the alarm times fixed, regardless of the scheduling rule that chose them.

A variation in the kernel of the four-time record fixes $`\Lambda,K,L`$ and all four $t$ values to first order by [algebraic calibration](sampling.md#1-eleven-numbers-at-eight-known-times). Only the three variations $`\delta b,\delta m,\delta J`$ remain. If $`\delta b=0`$, the [elapsed-time integrals](nine.md#2-an-equation-for-elapsed-time) require three distinct zeros of
```math
\delta G(t)=(t-b)^{3/2}
\left(\delta m+\delta J\,\frac{t^2}{(t+L)\sqrt{t-b}}\right).
```
The ratio inside has at most one critical point for $t>b$. The sign of its derivative is the sign of
```math
t^2+(3L-2b)t-4Lb.
```
For $bL>0$ there is just one positive root, and for $bL=0$ one root is zero. Thus three zeros force $`\delta m=\delta J=0`$. Consequently the kernel injects into the single coordinate $`\delta b`$ and has dimension at most one.

At each candidate with a one-dimensional kernel take any spanning direction. The variation of $R(s)$ in this direction is an analytic function of $s$ which cannot vanish identically. Otherwise adding three arbitrary distinct times would contradict the [seven-time differential test](seven.md#5-the-seven-time-inverse-is-stable-too). Exclude its isolated zeros when choosing $`s_4`$, along with the usual pairwise collisions. Only countably many times are excluded. Thus every exact four-time history has at least one completion that separates all candidates and has injective differential at each.

## 2. Turn exact choices into a finite tree

Let $P$ be the compact model class. At any fixed prefix of times, write $`H_j(\lambda)`$ for the data recorded at the first $j$ alarms. This includes the initial event. All these maps are continuous on $P$ and smooth in local parameter coordinates. The set of models consistent with an exact prefix $h$ is the compact set $`P_h=\{\lambda\in P:H_j(\lambda)=h\}`$.

Consider first a four-alarm history $h$ and choose the completion in section 1. For this fixed schedule there exist a neighborhood $U$ of $h$ and a finite $C$ such that
```math
\mathrm{dist}(\lambda,\tilde\lambda)
\le C\|H_5(\lambda)-H_5(\tilde\lambda)\|_\infty
\qquad \text{if } H_4(\lambda),H_4(\tilde\lambda)\in U.
```
Otherwise there are pairs with both prefixes approaching $h$ and parameter distance exceeding $n$ times data distance. Compactness gives limit points with identical final data in $`P_h`$. They must be the same point by separation. An invertible minor of the differential there gives a local Lipschitz inverse by the inverse function theorem. This contradicts the sequence of ratios.

Now descend to earlier histories. At each prefix $h$ of length $j=2,3,4$ we will have a finite continuation tree and a radius $`\rho_h>0`$ with this property. If the recorded prefix $y$ is within $`\rho_h`$ of $h$, follow the tree on any subsequent data. All models in $P$ whose exact full data on the chosen path are within $`\rho_h`$ of the recorded full data satisfy the displayed inverse bound pairwise, with a common constant for this tree. For $j=4$ take a radius small enough that the ball of twice the radius is in $U$.

Given a shorter **exact** history in the construction, fix the next time prescribed by the exact strategy. For every possible exact child history $h'$ from $`P_h`$ there is a tree and radius by the previous step. Cover the compact set of these child histories by finitely many open balls of radii $`\rho_{h'}/2`$ centered at them. All models with exact prefixes sufficiently near $h$ have their exact child histories in this union. Indeed a contrary sequence would limit to a point in $`P_h`$ with child history outside the union. There is also a positive margin for small errors in child data, by compactness of the child set at $h$ and the same limit argument.

Choose $`\rho_h`$ smaller than every selected child radius and small enough to preserve that covering property when both the recorded prefix and a fitting model are within their indicated tolerances. More explicitly, require that $`H_j(\lambda)`$ within $`2\rho_h`$ of $h$ and a child record within $`\rho_h`$ of $`H_{j+1}(\lambda)`$ imply membership of that record in the finite union. On the observed child record choose the first covering ball that contains it and use that child's tree. Off the union use any default continuation. If a model fits at the required tolerance, the default is unnecessary and all fitting models qualify for the selected child's bound. Take the largest of the finitely many child constants. This proves the property by induction.

Finally cover all possible initial two-alarm histories by finitely many such half-radius balls. Use the same first-matching decision and a common sufficiently small tolerance. Thus the tree is finite. Every branch uses a fixed menu of times, and the decision tests are comparisons with fixed open boxes in the observed data.

## 3. Error and timing bounds

Fit a closest record over $P$ on the chosen path, allowing any model in the compact class. The true model and the fitted model are each within $`\epsilon`$ of the observations. For sufficiently small $`\epsilon`$ the tree property bounds their distance by $`2C\epsilon`$. In particular the orientation is then correct. For normalized twist magnitude $`\sqrt b`$ take square roots, improving to order $`\epsilon`$ on a compact class bounded away from zero twist.

Small absolute timing errors of size $`\delta`$ can also be included by using nominal times during reconstruction. The first time derivatives of all three observables are uniformly bounded on the compact regular domain. For actual alarms inside the window and respecting the time order, the same proof thus gives $`O(\epsilon+\delta)`$ parameter error and $`O(\sqrt{\epsilon+\delta})`$ magnitude error. Keep the initial event fixed. One may even round the finite nominal menu to nearby rational times with a small enough **fixed** perturbation. For that stronger statement, in the first compactness argument allow the five times to tend to the nominal ones as well. The inverse bound remains uniform for schedules close to the nominal one by applying the inverse function theorem to the chosen minor with the times carried along as additional output and input coordinates. In the finite cover argument use the same positive margins for the prefixes. Reconstruction in this rounded version uses the rounded times.

The square-root loss is intrinsic for a class containing a segment from $b=0$ with the other coordinates fixed. Vary $b$ by $`c\epsilon`$ for sufficiently small fixed $c>0$. Smoothness makes all three scalar histories uniformly within $`2\epsilon`$ throughout $[0,T]$. Present the midpoint of those histories to any adaptive rule. The same transcript is possible in either model, although the twist magnitudes differ by $`\sqrt{c\epsilon}`$. This bound persists even if more observations are allowed under the same deterministic error model.

## 4. One compact class can require the full counts

For any given positive time budget the distinction between five adaptive times and seven continuously chosen times already occurs on a single compact class. In unscaled coordinates take
```math
\Lambda=0,\quad L=7/5,\quad t(0)=1,\quad
4/3\le K\le11/8,\quad 0\le b\le1/8,\quad
-1/32\le m\le2,\quad 27\le J\le30
```
with increasing $t$. Scale the whole box by one sufficiently large common factor as in the [clock experiment](schedule.md#1-why-six-continuous-choices-still-fail). Regularity follows uniformly near time zero from
```math
P_b(1)+m\sqrt{1-b}\ge1-2/8-11/16-1/32=1/32.
```
The [contact pair](sampling.md#2-six-times-can-always-be-fooled) is inside, with room for the small parameter changes used in both lower bounds, keeping the first $b$ zero or increasing it slightly. Choose the factor large enough to cover the whole simplex in the six-time argument and to give a positive lower bound, say $1/4$, on the four-time worst-case classification error in the [two-branch argument](schedule.md#3-four-alarms-cannot-give-the-randomized-guarantee). Both choices can be made independently of the clock because the constructions are uniform over the schedules in the window. The scaled box is compact and contains the short segment needed for the square-root lower bound.

This proves sharp counts on that class. Smaller classes can need fewer measurements. The use of compactness in the upper bound does not supply a usable numerical value for the tolerance on this box.

Run `python3 -I -B metric/check_menu.py` for [algebra checks](check_menu.py) and [recorded results](menu_results.txt). The finite tree is proved to exist, without tabulating a tree.
