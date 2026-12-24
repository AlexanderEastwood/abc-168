# What a bound on acceleration costs

A short, fast detour can reveal information that a smoother trajectory hides. Here both the preparation and the readout stay a fixed time away from the point being tested. **For a motion of bounded size and slope, bounding angular speed gives a fourth-root error law. Bounding angular acceleration as well gives a fifth-root law.** We give a sharp result for arbitrarily high path regularity, including noninteger orders.

## 1. Experiment

Use either [null wave](silent.md) with the same unknown profile ball of smoothness $s>0$, marked coordinates, known constants, compact patch and positive budgets as in [the precision analysis](precision.md). Work with full forward timelike transports and measurements only at their endpoints. All query endpoints must be outside a **fixed** open interval about $`u_*`$. Allow a fixed time window across that interval with room for early calibration and late readout. We can make that whole window short.

Bound the angular trajectories $q(u)$ in $`C^{j,\rho}`$, where $`j\ge1`$ is an integer and $`0<\rho\le1`$. Write $`r=j+\rho`$. The derivatives through order $j$ are bounded and the last has bounded Hölder seminorm with exponent $`\rho`$. The angular patch has interior, and bounds on the derivatives and the seminorm are fixed and positive. At $r=2$ this includes smooth trajectories with uniformly bounded first and second derivatives. The case $r=1$ was [treated separately](precision.md).

Put $d=s+2+r$. Then the optimal worst-case pointwise error for relative traces of absolute accuracy $`\varepsilon`$ has order $`\varepsilon^{s/d}`$. The following root-mean-square laws also hold.

| Observation model | Optimal scale |
|---|---|
| $N$ independent binary comparisons with classical feedback | $N^{-s/(2d)}$ |
| $N$ spins and entanglement depth at most $K$ in parallel batches | $(NK)^{-s/(2d)}$ |
| $N$ attempted probes with independent flagged whole-probe losses, unrestricted depth | $`d_N^{s/d}`$ with $`d_N`$ from [the loss law](loss.md) |

Thus for $s=1,r=2$ the independent and fully coherent exponents without loss are $1/10$ and $1/5$. These are statements about controlled test paths in a fixed background. The same $r=2$ exponents hold if the trajectories are required to have bounded proper acceleration and four-velocities in a fixed compact subset of future unit timelike vectors, **provided** the bounds leave room for the construction below. On the compact patch this velocity restriction bounds $`du/d\tau_{\rm proper}`$ above and away from zero. The positive metric on each velocity's orthogonal space controls coordinate components of proper acceleration uniformly by compactness. Bounded Christoffel symbols and reparametrization give the required two angular derivative bounds. Conversely our smooth $r=2$ excursions can use a common constant sufficiently large $dv/du$ on a short window, with fixed unused coordinates. They have two bounded derivatives and a uniform timelike margin by the [two line elements](wilson.md#7-two-forward-paths), so a finite physical bound suffices.

## 2. Reading only one rapidly varying axis

The [two-axis construction](wilson.md#8-forward-comparisons-with-bounded-travel) would amplify errors in the even part by $h^{-1-2r}$, too expensive here. Instead recover one **derivative** accurately. Use the other axis just for its sign.

Use two fixed early reference excursions to choose one common oriented frame by [trace reconstruction](wilson.md#2-what-can-be-read-from-traces-alone). For completeness use the positive and negative alternatives at the second reference time as in [the calibration argument](precision.md). Their mean and difference point to leading order along orthogonal axes with sizes of orders $`h_0^{1+2r},h_0^{1+r}`$ respectively. Indeed the even terms of order at least two start at $`h_0^{2+2r}`$ and the odd higher terms are smaller than the first. Thus one alternative has cross product bounded away from zero with the first reference for fixed sufficiently small $`h_0`$. Use the same reference choices for all test scales. Every required product is realized by optional chronological excursions on one arm against the uninterrupted baseline on the other. The arms extend to the common initial and final times.

Let $O$ denote conjugation by the inverse baseline transport. For the fine test keep $`\phi`$ fixed where applicable, and vary $`\theta`$ around a fixed $`\theta_0`$ with $`\cos\theta_0\ne0`$. Take
```math
a_\pm=\pm c h^r f((u-t)/h),\qquad \theta=\theta_0+a_\pm ,
```
where $f$ is an even nonnegative nonzero smooth bump on $(-1,1)$. The last Hölder seminorm is uniformly bounded since $`h^{r-j-\rho}=1`$. All bounds can be met by decreasing $c>0$.

* At rank two put $`L=\cos\theta_0 I+\sin\theta_0 J`$, $`P=-\sin\theta_0 I+\cos\theta_0 J`$ as [before](wilson.md#two-axes-from-short-smooth-excursions). The relative generator is $`w((\cos a-1)OL+\sin a\,OP)/2`$. Use $X=OP$, $`Y=OK=OL\times OP`$, where $K=IJ$ denotes the quaternion axis in these formulas, unrelated to entanglement depth. Then $`X'=-(w+\alpha\cos\theta_0)Y`$.
* At rank three this test varies the polar angle instead of the azimuth. The relative generator is $`w[\cos\theta_0\sin a+\sin\theta_0(\cos a-1)]OJ/2`$. Use $X=OJ$, $Y=OK$. Then $`X'=-\alpha Y`$.

In both cases divide the difference of the two imaginary excursion vectors by $`w\int\sin a_+\,du`$ with an additional factor $`\cos\theta_0`$ in the denominator at rank three. This estimates $X(t)$. Take a centered difference at $`u_*\pm h`$ and extrapolate as in [the smoothness proof](precision.md). That proof for the odd part works for all $r>1$. Specifically the first integral is a normalized even average. Each additional sine factor brings $h^{1+r}$ and each cosine difference brings $h^{1+2r}$. Only an odd number of sines survives. After division by $h^{1+r}$ and $h$, the nonconstant powers below $s$ lie among $a+2br$ for nonnegative integers $a,b$. Taylor expansion of the transported axes through order $m+1$ for $`s=m+\beta`$ has remainder $O(h^{s+1})$ before the final difference quotient. The uniformly absolutely convergent ordered series can be truncated at fixed order. The same finite extrapolation cancels the positive powers below $s$, leaving vector error
```math
O(h^s+\varepsilon h^{-2-r})
```
for $`X'(u_*)`$.

For a rough $Y$ at the target take fixed small excursions from the original two-axis construction, varying $`\phi`$ at rank three. Both odd and even estimates converge as their width shrinks, since the even quadratic product divided by its normalization is $O(h)$ for any fixed $r$. Freeze a width giving a unit direction $`\widehat Y`$ within $1/4$ of $Y$, with a fixed margin for small observation noise. These measurements use separate runs.

For $X'=aY$ and vector estimate $v$ of $X'$ use $`\widehat a=\mathrm{sign}(v\cdot\widehat Y)|v|`$ with a fixed tie rule. With correct sign the scalar error is at most $`|v-X'|`$. With incorrect sign, $`|a|\le 2|v-X'|`$ by the inner product bound on the axes, so the error is at most $`5|v-X'|`$. This includes a vanishing derivative. Solve for $`\alpha`$ using the displayed rank-specific equations. Choosing $h$ proportional to $`\varepsilon^{1/d}`$ proves the deterministic upper bound.

The same argument works with the trace estimators in the [binary](precision.md), [spin](spins.md) and [loss](loss.md) experiments. If each trace has mean-square error at most $V$, bad reference or rough-axis calibrations have probability $O(V)$ by the fixed margins. Clipping gives a total mean-square bound $C(h^{2s}+V h^{-2(2+r)})$. In particular the unknown-loss pilot argument applies unchanged. The comparisons can all be kept near the identity as required by the spin estimator.

## 3. Two motions hidden from every smooth arm

A single small bump need not give the sharp lower bound at high smoothness because nonlinear terms can dominate. We use alternating blocks in the Thue–Morse order. For related recursive unitary drives see [Zhao et al., page 2](https://arxiv.org/pdf/2007.07301#page=2). Here the arm can vary in time and the bound must hold uniformly over all admissible arms.

On a given arm the transport generator can be written in a profile-independent frame as
```math
\alpha(u)I/2+B(u),\qquad \|B\|_{C^{j,\rho}}\le C .
```
This is immediate at rank two. At rank three remove the angular term by its exponential along the arm. Its primitive is proportional to $`\int\cos\theta\,\phi'\,du`$, which is uniformly $`C^{j,\rho}`$ and multiplies the same $I$ as the profile. Its conjugation of the transverse coefficient preserves that regularity. The endpoint transformations are the same for both inputs. The same observation applies to the second active block, with the corresponding signs.

Use a cell of length $h$ starting at $x$. In the first version put
```math
\alpha(u)=h^s f'((u-x)/h),
```
where now $f$ is a smooth bump supported inside $(0,1)$ with $`f'(1/2)\ne0`$. The second version is zero. Let $`A_0(x),B_0(x)`$ be the two transfers. The following norms are in the **start variable** $x$, with the entire arm held fixed. Both transfers differ from identity by $O(h)$ in $`C^{j,\rho}`$, and
```math
\|A_0-B_0\|_{C^{j,\rho}}=O(h^{s+2}).
```
Indeed remove the profile by the exponential of $I h^{s+1} f/2$, which is identity at both ends. In cell coordinates $y=(u-x)/h$ that rotation is independent of $x$. The rotated generator differs by $O(h^{s+1})$ in the stated norm, since $B(x+hy)$ has uniformly bounded norm there. Integration supplies the extra $h$. More explicitly, take the ordered exponential series, using the product bound in the Hölder norm and the integration volumes $1/n!$ on ordered unit simplices. Subtracting the two series inserts at least one such difference in each term.

Build the next pair by concatenating in opposite orders. At level $i$ of length $l=2^ih$ set
```math
A_{i+1}(x)=B_i(x+l)A_i(x),\qquad
B_{i+1}(x)=A_i(x+l)B_i(x).
```
Both stay within $O(h)$ of identity in the original norm for this fixed number of levels. With $`\Delta_i=A_i-B_i`$ and superscript $+$ denoting translation by $l$,
```math
\Delta_{i+1}=(\Delta_i-\Delta_i^+)
 +(B_i^+-1)\Delta_i-\Delta_i^+(B_i-1).
```
The last two products gain a factor $h$ without loss of derivatives. The first gains $O(h)$ in going from $`C^{k,\rho}`$ to $`C^{k-1,\rho}`$ for $`k\ge1`$, by integrating the derivative over the translation. All norms can be taken on the subinterval where the full block fits. After $j$ levels the difference is $O(h^{s+2+j})$ in $`C^{0,\rho}`$. One final translation gains $`O(h^\rho)`$ in supremum norm. Thus
```math
\boxed{\|\Delta_{j+1}\|_\infty=O(h^{s+2+r}).}
```

Put the center of the first cell at $`u_*`$. The two smooth profiles respect the same regularity ball after a fixed rescaling of $f$, since each cell vanishes near both boundaries and the number of cells is fixed. The first cell differs by $h^s f'(1/2)$ at the target. Every allowed path either misses or traverses the entire block for small $h$, by the endpoint restriction. Multiplication by common intervening transports does not enlarge the norm difference. This is a direct operator bound with no input-dependent changes at observed endpoints. Midpoint answers at $`h\asymp\varepsilon^{1/d}`$ give the matching deterministic lower bound, choosing the constant small. The [affinity](precision.md), [depth](spins.md) and [erasure](loss.md) lower bounds use only this individual transport bound and the pointwise separation, so they give the other stated rates.

The restriction on endpoints matters. A query ending partway through the block need not exhibit the cancellation. We make no lower-bound claim here for freely placed intermediate detectors or for a protocol that can interrupt a transport and act on the probe inside the protected interval.

## 4. Reproduction

Run `python3 -I -B metric/check_smooth.py`. The [checks](check_smooth.py) test the two signed reconstructions, the translation recursion and cancellation orders for noncommuting, time-dependent generators. See the [recorded results](smooth_results.txt).
