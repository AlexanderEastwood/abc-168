# Why an observer has to turn

In the [four-reading experiment](parity.md), how much of the trajectory genuinely needs to change? This note counts the inertial portions **during which samples are taken**. In the flat limiting experiment each portion follows a single straight timelike line. In the finite model the matching portions are geodesics. Smooth joining maneuvers, including initial preparation of a velocity, are allowed between sampling portions. They yield no extra data.

* A single freely falling observer cannot stably tell the handedness, however many times it samples the two-wave overlap.
* Even two sampling lines chosen in advance can miss the handedness. Three successive preset sampling lines suffice for the full orientation in an explicit family.
* If the second course can depend on the first three readings, two sampling lines and four readings suffice for the handedness in that family. The line count below and [the directional lower bound](parity.md#1-a-lower-bound-even-if-only-the-sign-matters) make both counts sharp in this adaptive setting.

These are ideal normalized scalar Ricci readings and bounded motions on compact subsets of the [controlled collision limit](collision.md#2-a-controlled-limit-through-the-collision). The lower bounds include vanishing-error obstructions to uniform noise tolerance, with no assertion of exact degeneracy at every finite scale.

## 1. Straight motion keeps the signal in a plane

In the flat limit, after calibration and subtraction of known terms, each reading is $`a^\top Cb`$, where $a,b$ are the directional derivatives of the two transverse waves. Consider a line $`y(s)=y_0+s v`$ in inertial coordinates with $`|v|<1`$. For center $c$, the isolated wave is a scalar function of time and distance times $y(s)-c$. The derivative along the line therefore lies in the fixed plane

```math
P_c=\mathrm{span}(y_0-c,v).
```

A smaller subspace may be extended to a plane. The conclusion at a center follows by continuity. The Lorentz factor converting to unit proper velocity is known and does not change the plane.

Thus an entire time record on line $i$ sees at most the two-by-two compression from $`P_{Li}`$ to $`P_{Ri}`$. For two preset lines choose a unit normal $m$ to $`P_{R1}`$ and a unit normal $n$ to $`P_{L2}`$. Choose a rotation $C$ with $Cn=m$. The other choice

```math
C'=C(I-2nn^\top)=C-2mn^\top
```

has opposite sign. On the first line $`a\cdot m=0`$ and on the second $`b\cdot n=0`$, hence every reading agrees. One line follows by using it twice. In particular, timing choices within the preset lines do not help.

For the finite experiments, uniformly bounded boosts, common bounded scaled durations, and the metric and field convergence give uniformly small differences in the two time records. Even a continuous record with a fixed positive error budget in sup norm can miss the distinction. The same statement holds for a single trajectory with vanishing integrated proper acceleration. In its parallel frame the unit velocity changes by at most a bounded multiple of the integrated acceleration, since the Lorentzian norm on velocity-tangent spaces controls the Euclidean norm uniformly at bounded boost. Integrating gives the same bound on the position change from straight motion on a fixed time interval, up to the small metric error. Smoothness of the limiting waves then gives a record difference bounded by a constant times this acceleration integral plus a term tending to zero. For feedback with a uniform acceleration budget tending to zero, feed the controller the common straight-line record. The same comparison applies to both resulting trajectories.

## 2. Three preset sampling lines suffice

Use the [rational experiment](observers.md#4-a-rational-six-observer-experiment) with common point $s=2$, $y=0$, centers $`-(14/5)e_1`$ and $`-(29/10)e_2`$. Use its smooth radial profile construction, extending the polynomial shell slightly inward to $79/100$ to give room around the first radius. Keep the two moment corrections above $9/10$ bounded away from that lower endpoint. In small neighborhoods of both sampled lower limits, the integrals and their derivatives still equal those of the linear shell.

First consider lines through the common point with spatial velocities

```math
v_u=(u,2u,1)/5,\qquad u=-1,0,1.
```

For either center with offset $`r_0 e_i`$, use $s=2+t$, $`r=|r_0 e_i+t v_u|`$, $q=r-s$. Suppress the common positive velocity scale and the known Lorentz factor. The transverse wave along the line is

```math
\begin{aligned}
I&=(1-q^2)/2-(1-q^3)/3,\\
J&=(r^2-s^2)I+(1-q^4)/4-(1-q^5)/5,\\
U_i(t)&=\frac{J}{4r^3}(r_0e_i+t v_u).
\end{aligned}
```

Write $`U_i'(t)=a_i(t)e_i+b_i(t)v_u`$. The [rational checker](check_lines.py) computes these derivative coefficients through degree three. For each velocity it verifies both

1. $`a_i(0)b_i'(0)-a_i'(0)b_i(0)\ne0`$ in each arm.
2. The four scalar functions $`a_1a_2,a_1b_2,b_1a_2,b_1b_2`$ have an invertible matrix of Taylor coefficients of orders zero through three.

Consequently four nearby distinct sample times, for instance $t=h,2h,3h,4h$ for sufficiently small $h>0$, recover the entire two-by-two compression. Indeed the first nonzero determinant term is the Taylor determinant times the nonzero Vandermonde factor of the four times. These differential conditions persist under small changes of the line and starting event.

At the coincident reference event, the three compressions together have a one-dimensional kernel. For a matrix $X$ in their kernel the four vanishing pairings per velocity are

```math
e_1^\top X e_2,\quad e_1^\top X v_u,\quad v_u^\top X e_2,\quad v_u^\top X v_u.
```

The first three force row one and column two to vanish as $u$ varies. The last is a quadratic vanishing at all three values of $u$. Its coefficients leave only multiples of $`E_{23}-2E_{31}`$, which has rank two and unequal nonzero singular values. By the [orthogonal difference criterion](event.md#why-this-is-injective) the combined projection has positive minimum gain on normalized differences of orthogonal matrices. This property persists when the three starting points are moved slightly apart.

Now use these three directions **successively**. Keep the starts within the open neighborhood where the derivative conditions and compression separation hold. This is possible by choosing a small fixed sampling spacing $h$ and short smooth joining maneuvers. The Taylor determinant estimate is uniform on a sufficiently small closed neighborhood of the reference starts. Thus the ordered trajectory works, with no need to revisit an event. Of the twelve scalar outputs, at most nine linearly independent ones span the limiting readings. They can be selected in advance. Positive minimum gain persists for small finite scales by the same $C^1$ estimate as in the [causal construction](parity.md#2-a-single-body-can-collect-the-four-answers-causally). Conditioning can deteriorate sharply with small time spacing.

## 3. Adaptation permits just one change of course

For the same setup, take the first three samples on one of the lines at $h,2h,3h$. Choose $h$ small so the last event still satisfies the open asymmetric conditions in the [one-event test](event.md#1-choosing-the-observation-event). The first derivative tests above imply that each arm supplies three pairwise distinct directions in its own plane, when directions differing only by sign are identified.

Work in orthonormal bases of the planes. Let $Q$ be the two-by-two compression. The three observed functionals on $Q$ have a one-dimensional kernel spanned by an **invertible** matrix. Indeed if $`xy^\top`$ were in their kernel, every sample would have to miss $x$ on the right arm or $y$ on the left arm. Each possibility accounts for at most one sample. For independence, restrict to matrices $`xy^\top`$ with $x$ perpendicular to the first right-arm vector, so the remaining two forms are independent as functions of $y$. Then the first form is nonzero on some other matrix.

Every feasible $Q$ has operator norm exactly one because $`C P_L`$ and $`P_R`$ intersect in at least a line. An affine line with invertible direction meets the boundary of this operator-norm ball in at most two points. Otherwise a strict convex combination of two contractions on that line has norm one. On a maximizing unit vector the two outer images must coincide by strict convexity of the Euclidean ball, making their difference singular.

Each $Q$ has at most four orthogonal completions. The missing part of the first two columns is a row whose outer product is $`I-Q^\top Q`$, giving at most two choices. The third column has at most two choices as well. Thus each first-three fiber contains at most eight orientations.

At the third event a generic fourth velocity separates every opposite-sign pair in any such fiber. The [observer result](observers.md#1-the-input-from-wave-overlap) shows that every pair excludes only the zero set of a nonzero quadratic. A fixed menu of $`7\cdot16+1=113`$ generic velocities suffices since there are at most sixteen cross-sign pairs and any eight menu functionals can be taken independent in the rank-eight family.

For each first-three output the chosen fourth measurement separates opposite signs by a positive gap throughout some neighborhood of that output. Failure would give a converging sequence of opposite-sign pairs with coincident limiting readings in the original fiber. Use a finite shrunken cover as in the [menu proof](adaptive.md#3-one-further-direction-chosen-stably). Only a positive gap is required here, so uniform convergence of values suffices. The waiting interval and controlled turn to the chosen fourth velocity can now be taken short enough to keep the gap simultaneously for all menu members. Fix these durations before taking the spacetime scaling limit. Coast briefly at the selected velocity and take the final reading. This protocol respects timelike separation and a positive processing delay, with the same physical scaling of acceleration and signal as in the [causal protocol](parity.md).

The purpose of this particular four-reading trajectory is the sign. It does not supply the earlier uniform distance guarantee for the **full** orientation. At a matrix carrying $`P_L`$ onto $`P_R`$ the first three derivatives with respect to orientation have rank at most one, since out-of-plane tilts are invisible to first order. Any one fixed fourth scalar adds at most one more derivative row.

## 4. Reproduction

Run `python3 -I -B metric/check_lines.py` for the [recorded rational ranks](lines_results.txt). These are exact Taylor checks in the limiting experiment. The bounds for finite scales are by the continuity arguments above.
