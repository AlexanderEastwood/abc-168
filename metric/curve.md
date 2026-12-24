# One limiting tidal number across different wave strengths

The leading [lifetime shift](lifetail.md) can miss infinitely many components. What if one measures just the leading tidal trace in each experiment and varies the overall strength? **This determines the entire common-node wave up to one change of radial scale.** A strong-wave lifetime calibration then fixes that scale too. No derivative of a measured curve is needed.

Use the [entire positive profile](lifetail.md#1-result-and-assumptions), finite or infinite, $j(s)=A J(s)$ in the fixed Pell model. At each known strength $A>0$ measure $`I(A)=\lim_{\Delta\to0}\Delta^2\mathrm{Ric}(T,T)`$ on the normal fall. The same information is available from [elapsed times between levels](subleading.md#7-using-the-tide-itself-to-set-the-times) since their normalized limit is $1/(2c)$. Here $`c=c_*`$ is recovered from $I=1/(2c^2)$. Varying $A$ is an external control, and the tidal numbers are ideal limits.

If the number of modes is bounded, see the exact run counts for [one reading](curvecount.md) or [two readings](curvepair.md) per fall and the [error bounds](curvemenu.md).

For a guarantee with absolute error and no upper label bound see [certifying a mode from two strengths](curvepure.md).

## 1. The curve is a radial scan

Write $`x=\log A`$ and $`y=\log s_*(A)`$, where $`s_*`$ is the limiting radius. Let $z=3/2-c^2$ and $`\mu(y)=d\log J(\exp y)/dy`$. The [limiting orbit equations](stretch.md#1-two-readings) give
```math
 z=A J(\exp y),\qquad
 \mu(y)=c(1-z)/z .
```
The normal fall is launched at the shared zero with $`b_q\ge0`$ for every weight, and some $`b_q>0`$. Since $`\mu\ge3`$, the positive root satisfies $`1\lt c<\sqrt{3/2}`$ and $`0\lt z<1/2`$. Termwise differentiation works for every finite radius. The left side of the second equation is the mean of weights with probabilities proportional to $`b_q\exp(qy)`$, so its derivative is the variance. The right side is strictly decreasing in $z$ with nonzero derivative and ranges from infinity down to one. Thus it gives a unique real analytic nonincreasing $z(y)$, strictly decreasing unless there is only one weight. Consequently $`x=\log z(y)-\log J(\exp y)`$ has derivative at most $-3$ and maps the line onto the line. It has an analytic inverse. This argument also gives uniqueness of the positive limiting orbit, reached by the [bounded nodal fall](barrier.md#2-a-sufficient-condition-in-one-direction).

Set
```math
 g(z)=\frac{z}{\sqrt{3/2-z}(1-z)},\qquad
 P(z)=\int_0^z\frac{dv}{\sqrt{3/2-v}(1-v)} .
```
Since $`dy=g(z)(d\log z-dx)`$, reconstruct
```math
 \boxed{y(x)-y(x_0)=P(z(x))-P(z(x_0))-\int_{x_0}^x g(z(t))\,dt.}
```
At every resulting radius, $`J(\exp y)=e^{-x}z(x)`$ is known. A change of the integration constant is exactly a dilation of the profile. Conversely replacing $J(s)$ by $`J(\lambda s)`$ translates the whole radial coordinate by $`-\log\lambda`$, leaving $I(A)$ unchanged. This is the only ambiguity even from an open interval of exact strengths, since two entire functions agreeing on that radial interval agree everywhere. Even a set of strengths with an interior accumulation point suffices by real analyticity in $x$.

The relative log-radius reconstruction has a simple error estimate. On $[0,1/2]$, $`P'\le2`$ and $`0\lt g'\le5`$ by differentiation. Thus a uniform error $`\epsilon`$ in $z$, clipped to this interval, changes the boxed result by at most $`(4+5|x-x_0|)\epsilon`$. This estimates relative positions on the observed interval. It makes no promise about continuation outside the interval or stable separation of tiny coefficients.

## 2. Restoring the missing scale

The reconstructed function determines the least occupied weight $q$ and all coefficients in the chosen radial convention. Equivalently $`q=\lim_{A\to\infty} c(1-z)/z`$. The [strong-wave lifetime law](lifetail.md) gives
```math
 \lim_{A\to\infty} A^{1/q}\tau_*(A)=L_q b_q^{-1/q}.
```
The positive constant $`L_q`$ depends on the pure reference launch. This single additional limit fixes $`b_q`$ and hence the dilation uniquely. The calibration is necessary unless one has independent scale information.

Run **python3 -I -B metric/check_curve.py** for [rational checks](check_curve.py) and [recorded results](curve_results.txt).
