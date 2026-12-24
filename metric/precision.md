# How many two-path observations reveal a hidden motion?

In the [two null-wave examples](silent.md), the metric and all the scalar contractions tested there miss the function $`\alpha(u)`$. Interference can reveal it. This paper asks how accurately one can read **one value** at a chosen interior time. It is an inverse problem in a prescribed classical background, with ideal quantum probes and the Born rule added in section 2. We neglect backreaction.

For example, consider functions of bounded size and slope. Send probes along labelled future timelike paths in a compact chart. Each shot yields one plus or minus outcome. If the apparatus is calibrated and the angular energy budget is fixed, even an adaptive experiment needs on the order of $2^7=128$ times as many shots to halve the asymptotic error scale. With a fixed angular speed limit the corresponding factor is $2^8=256$. These are power laws up to constants. Exact sample counts depend on the preparation.

We use the same positive budgets, common endpoints per comparison, coordinate orientation, known constants and interior room as in the [forward path construction](wilson.md#8-forward-comparisons-with-bounded-travel). All paths are prescribed independently of the unknown function except for feedback from earlier observations. The field preparation can be repeated exactly. The error is the worst case over the indicated regularity ball, minimized over the corresponding observation strategies. It suffices to consider smooth profiles satisfying the bounds. The lower bounds already hold in that class.

## 1. A joint law for velocity budgets and smoothness

On forward arms suppose $`\|\dot q\|_{L^p(du)}\le C`$ for $`1\le p\le\infty`$. Let $r=1-1/p$, including $r=1$ for bounded angular speed. For the hidden function take a fixed bounded $`C^{m,\beta}`$ class, with nonnegative integer $m$, $`0<\beta\le1`$, and $`s=m+\beta`$. These bounds mean bounded derivatives through order $m$ and a uniform Hölder bound of order $`\beta`$ on the last derivative. The arms may use as much $v$ travel as needed for their timelike lifts, or a fixed sufficiently small time patch and positive $v$ budget when $`p\ge2`$. The optimal worst-case pointwise error for absolute trace errors at most $`\varepsilon`$ scales as that error bound raised to the power

```math
\boxed{\frac{s}{s+2+r}=\frac{s}{s+3-1/p}.}
```

Constants depend on fixed $p,s$. With a finite $v$ interval use $p=2$ if the stated $p$ is smaller. In particular a hidden function with bounded first derivative has exponent $1/3$ at bounded angular variation, $2/7$ at bounded angular energy and $1/4$ at bounded angular speed. This section concerns traces of relative transports on future timelike arms as in [sections 7 and 8](wilson.md#7-two-forward-paths).

**Lower bound.** In [section 8](wilson.md#8-forward-comparisons-with-bounded-travel) take $`\eta_h=h^{s+1}f((u-u_*)/h)`$ where the smooth bump $f$ has zero integral and nonzero derivative at zero. Its derivative lies in the specified class after a fixed rescaling and changes the desired value by a constant times $h^s$. The first frame change gives a linear term proportional to $`\eta_h`$ and a remainder of order $h^{2s+2}$. The second change cancels the linear term, with its exponent and first angular derivatives of order $h^{s+2}$. Hence the remaining coefficient difference is $O(h^{s+2})$ throughout the support and zero elsewhere. Angular variation within the support is at most $C(2h)^r$ by Hölder's inequality. Including the $u$ variation, the trace change is $O(h^{s+2+r})$. Common endpoints cancel both frame changes as before. Choose $h$ proportional to $`\varepsilon^{1/(s+2+r)}`$ with a small constant. Midpoint answers agree with both inputs for every query, while the desired values differ by order $h^s$.

**Upper bound.** In [section 8](wilson.md#8-forward-comparisons-with-bounded-travel) use $`a_\pm=\pm c h^r f((u-t)/h)`$. Here use a **different** smooth bump $f$, even, nonnegative and nonzero. The angular velocity norm is independent of $h$ because $r-1+1/p=0$. Choose a fixed sufficiently small $c>0$. If $`p\ge2`$ the angular energy stays bounded, so these arms can again fit inside a positive fixed $v$ budget. The sine and cosine weights $`s_h,l_h`$ have orders $h^{1+r},h^{1+2r}$. This statement includes $r=0$ where $c$ is kept small and the angle stays on the patch.

If a finite $v$ interval is imposed with $`p<2`$, use the $p=2$ rate instead. The interval enforces an energy bound, and the $p=2$ constructions fit the weaker budget by making the fixed amplitude constant small.

For calibration take one fixed short early detour and one later detour of either sign, also of fixed short duration. For the two signs on the same interval the imaginary vectors have a common average with leading term $`l_{h_0}OL`$ and half-difference with leading term $`s_{h_0}OP`$ at the same center. The relative errors tend to zero by the ordered-integral bounds below. Thus the two possible later vectors have cross product bounded below at fixed small $`h_0`$. At least one of them has a cross product with the first nonzero reference bounded below uniformly. Indeed $`|b_+\times b_-|`$ is bounded above by $`|b_+|`$ times the distance of $`b_-`$ to the first reference line plus $`|b_-|`$ times the distance of $`b_+`$ to that line. Use the larger cross product as determined by the measured reference traces, losing at most a fixed factor for small noise. These preliminary choices are shared by every stencil and every scale.

It remains to justify higher-order accuracy for smooth $`\alpha`$. For a scale $h$ define the two exact normalized estimators $`P_h(t)`$ and $`L_h(t)`$ by the left sides of the odd and even formulas in [section 8](wilson.md#8-forward-comparisons-with-bounded-travel). Consider the three quantities

```math
P_h(u_*),\qquad L_h(u_*),\qquad
D_h=\frac{P_h(u_*+h)-P_h(u_*-h)}{2h} .
```

Each admits an expansion of the form

```math
T_h=T+\sum_{0<\lambda\lt s} c_\lambda h^\lambda+O(h^s),
\qquad T=OP(u_*),\ OL(u_*),\ (OP)'(u_*)
```

respectively, where the positive powers needed are in a known finite set. Here is a justification, including fractional $r$.

1. The baseline rotation $O$ has uniformly bounded $`C^{m+1,\beta}`$ norm by its transport equation. In each ordered integral set $u=t+h y$ and expand each moving axis at $`u_*`$ through degree $m+1$ with uniform remainder $O(h^{s+1})$, also when $`t=u_*\pm h`$.
2. Each sine factor, including its integration variable, supplies $h^{1+r}$ times a smooth analytic function of $h^{2r}$. A cosine difference supplies $h^{1+2r}$ times such a function. For $r=0$ these analytic factors are simply constants in $h$. The quantities $`s_h/h^{1+r}`$ and $`l_h/h^{1+2r}`$ are bounded away from zero and their reciprocals have the same analytic dependence. All assertions are uniform on the fixed integration domains.
3. Only products with an odd number of sines survive the odd combination. After division by $`s_h`$, the first integral has constant term $`OP(u_*)`$ and the next term for the shifted center is $`\pm h(OP)'(u_*)`$, by even weighting and exact normalization. Every product of order at least two has power at least $1+2r$ after division. At $r=0$ its possible order-one term uses frozen axes and cancels upon subtracting the two shifted centers. Thus division by $h$ for $`D_h`$ gives exactly the stated constant term and leaves the axis remainder of order $O(h^s)$.
4. The even combination keeps only products with an even number of sines. After division by $`l_h`$, the first integral has constant term $`OL(u_*)`$. Any product of at least two factors has power at least one. The zero-factor identity contributes no imaginary part. In both combinations the ordered series can be truncated to finite order for any desired remainder, since its $n$-th term has norm at most $`(C_1 h^{1+r})^n/n!`$ before normalization.
5. Consequently all needed positive powers are among $j+2kr$ for integers $`j,k\ge0`$ after dropping zero and powers at least $s$. For $r=0$ use only integer powers. There are finitely many distinct exponents.

To cancel powers take the same estimator at scales $`h, h/2,\ldots,h/2^N`$ where $N$ is the number of distinct positive powers retained. Choose weights from the coefficients of the polynomial

```math
\prod_\lambda \frac{z-2^{-\lambda}}{1-2^{-\lambda}} .
```

The weights sum to one and annihilate each retained power. Their size depends only on the specified regularity and budget exponent. The resulting axis and derivative errors are $O(h^s)$ with exact traces. Under trace errors $`\varepsilon`$, the worst amplification is $O(h^{-2-r})$ for $`D_h`$, since $`1+2r\le2+r`$ for the even estimator. Taking $`h=\varepsilon^{1/(s+2+r)}`$ and using the signed formulas of [section 8](wilson.md#8-forward-comparisons-with-bounded-travel) proves the matching upper bound.

## 2. An ideal two-path experiment and its statistical limit

The following is an instance of [mixed-state interferometry](https://arxiv.org/pdf/quant-ph/0005072#page=2) with the maximally mixed internal state. See also [Knill and Laflamme](https://arxiv.org/abs/quant-ph/9802037) on computation with a single clean qubit. Prepare a path qubit in $`(|0\rangle+|1\rangle)/\sqrt2`$ and a two-level internal register in the maximally mixed state $`\mathbf1_2/2`$. Apply the forward arm transports $U,V$ conditional on the path. With calibrated relative path phase, a final measurement in the plus and minus basis gives

```math
p_+=\frac{1+\mathrm{Re}\mathrm{tr}(U^\dagger V)/2}{2}.
```

Indeed the path off-diagonal entry after tracing out the internal register is $`\mathrm{tr}(UV^\dagger)/4`$. The mean of a single $`\pm1`$ result is the normalized Wilson trace. Thus the relative trace in the preceding analysis can be read as a two-path interference signal in an explicit model. This prescribes preparation, controlled transport and the Born rule. It makes no claim that these follow from the underlying arithmetic.

Use $N$ repetitions with freshly initialized registers and a single binary outcome in each. Choices of arms can depend on earlier classical outcomes. In the setting of section 1 the minimax root-mean-square error for the pointwise value of $`\alpha`$ is of order

```math
N^{-s/[2(s+2+r)]}.
```

For Lipschitz motion this gives $N^{-1/7}$ under bounded $v$ travel and $N^{-1/8}$ under bounded angular speed. These estimates charge one shot per comparison and assume the same external motion can be prepared repeatedly. They do not cover coherent access across trials or additional path-dependent phases.

**Achievability.** For fixed regularity and budget the number of required trace estimates is bounded independently of the scale. Divide shots into a constant number of batches, each of size proportional to $N$. Each sample mean has mean-square error at most the inverse batch size even conditionally on earlier reference choices. The reference reconstruction is uniformly Lipschitz on the good calibration region. Estimating the reference products first and choosing a nondegenerate pair as in section 1 fails only if some reference estimate differs by a fixed positive amount, which has probability $O(1/N)$ by the variance bound. Clip the final answer to the allowed range, returning zero if a needed normalization fails. On good calibrations the reconstructed quaternion difference vectors are Lipschitz functions of the trace averages. The linear axis and derivative estimates therefore have root-mean-square error $O(h^s+N^{-1/2}h^{-2-r})$. Clip those estimates as well to fixed balls containing all true axes and derivatives before the final multilinear combination. The contribution of bad calibrations to root-mean-square error is $O(N^{-1/2})$. Set $h=N^{-1/[2(s+2+r)]}$.

**Why adaptive shot allocation cannot improve the exponent.** Use the two input motions of section 1. For every permitted pair of arms, the common endpoint changes of gauge leave each input's probabilities unchanged. In those gauges the difference between the two candidate transport matrices on each arm has operator norm at most $C h^{s+2+r}$. Purify the internal mixed state using a second register in the fixed initial vector $`(|00\rangle+|11\rangle)/\sqrt2`$. The two pure output vectors then differ in norm by at most $C h^{s+2+r}$. Projecting onto the two outcomes, the reverse triangle inequality bounds the Euclidean distance between the two vectors of square-root probabilities by the same quantity. This avoids division by tiny outcome probabilities near a dark fringe.

For each possible earlier transcript the two conditional binary laws thus have affinity $`\sum_j\sqrt{p_j q_j}\ge 1-C_1 h^{2(s+2+r)}`$. Iterating the conditional sums gives full transcript affinity at least $`(1-C_1 h^{2(s+2+r)})^N`$. Independent strategy randomness may be conditioned on or included as a common seed. Take $h$ a sufficiently small constant times $N^{-1/[2(s+2+r)]}$ so the affinity stays close to one. Total variation is at most the square root of one minus squared affinity, by applying Cauchy–Schwarz to $`(\sqrt p-\sqrt q)(\sqrt p+\sqrt q)`$. The sum of the two error probabilities of any decision test is at least one minus total variation. Choosing the nearer pointwise value from an estimate converts it into such a test. An incorrect decision forces absolute error at least half the pointwise separation, of order $h^s$. This proves the lower bound.

## 3. Which-path records and lost visibility

In each shot, also correlate the two arms with pure unit marker states $`e_0,e_1`$ independent of the spin. Discard the marker and the spin. The off-diagonal path entry is now $zt/2$, where $`t=\mathrm{Re}\,\mathrm{tr}(U^\dagger V)/2`$ and $z$ includes $`\langle e_1,e_0\rangle`$ and any scalar phase. The two populations stay at $1/2$. This is ordinary interference with partial path marking. For experimental background see [Schwindt, Kwiat and Englert](https://arxiv.org/abs/quant-ph/9908072).

Suppose the modulus $`\nu=|z|`$ is common across the queries. A phase can differ between queries provided it stays fixed for the two quadratures of each repeated comparison. Allow measurement along any equatorial path axis. With $d=s+2+r$ the optimal pointwise root-mean-square error is of order

```math
\boxed{\min\{1,(\nu\sqrt N)^{-s/d}\}.}
```

Cap the reconstruction scale $h$ at a small fixed patch scale. The value at zero visibility is understood as a constant. In particular for orthogonal marker states the reduced path state is $I/2$ independent of $`\alpha`$. Even the path and spin together then give $`I_4/4`$ for the specified initial spin, if the marker is lost.

**Achieving the rate.** With known $`\nu>0`$ measure the real and imaginary quadratures on separate batches. Their means form the complex number $zt$ up to the sign convention for the second axis. Taking the modulus costs no amplification. We only need short comparisons with $`t\ge1/2`$. Indeed each excursion in the baseline frame has generator norm bounded by the fixed speed $`d_{\rm arm}`$ of [the excursion formula](wilson.md#two-axes-from-short-smooth-excursions), and the sum of their durations can be made uniformly small. Unitarity bounds distance to identity by the integral of that norm. Divide the estimated modulus by $`\nu`$ and apply the proof of section 2 with trace noise scale $`1/(\nu\sqrt N)`$. Use a constant estimator if this scale is large.

If the common visibility is unknown, assume a calibration comparison with $t=1$ and the same visibility. A constant fraction of the shots estimates $`\nu`$ by the modulus of both calibration quadratures to root-mean-square error $O(N^{-1/2})$. Use its estimate $`\widehat\nu`$ in the scale choice and denominator, returning zero for $`\widehat\nu\sqrt N`$ below a fixed positive cutoff. For large $`\nu\sqrt N`$, the chance of relative calibration error above $1/2$ is $`O(1/(N\nu^2))`$. Off that bad event the scale is within fixed factors of the target and division adds at most twice the calibration error divided by $`\nu`$. Conditional on the scale, use fresh batches for the path measurements. Clipping as in section 2 gives the same rate.

**Lower bound.** Take known real $`z=\nu`$. For $`\nu\le1/2`$ both outcome probabilities are at least $1/4$ at every equatorial angle. The difference of square roots is at most a constant times $`\nu h^d`$ by section 1. For $`\nu>1/2`$ the purification argument of section 2 gives $`O(h^d)=O(\nu h^d)`$ even with the fixed marker included. Apply the same adaptive affinity argument with $h$ a sufficiently small multiple of $`\min\{1,(\nu\sqrt N)^{-1/d}\}`$. The result holds even when the common visibility is given to the estimator.

**Why a visibility assumption matters.** Suppose instead that on a short-comparison menu with $`t\ge1/2`$ each pair of paths can have its own unknown visibility anywhere in $`[\nu_0,1]`$, $`0<\nu_0<1`$. Choose two distinct sufficiently close profiles with different values at the target. The two corresponding traces $`t_0,t_1`$ are uniformly close by unitarity and bounded forward time. Assign to input $i$ the pair-dependent visibility $`\min(t_0,t_1)/t_i`$. Both assignments lie in the allowed range and give exactly the same reduced path state on every comparison, including a $t=1$ baseline calibration. Thus no number of these observations suffices uniformly in that nuisance model. This argument concerns that restricted menu and access to the path alone.

**Recovering the record.** If the orthogonal marker is available, read it in the $`(e_0\pm e_1)/\sqrt2`$ basis with calibrated phases. Each result has probability $1/2$ and gives the old interference mean with the corresponding sign. Multiply the path result by the marker sign and retain both groups of trials. The original binary law is restored. The unconditioned path counts remain flat. This is a joint correlation measurement with no change to any earlier outcome.

[Comparing retained spins](spins.md) permits another route to the same information, even if every path is known. The [loss analysis](loss.md) treats destruction of both path and spin.

The [smooth trajectory result](smooth.md) adds bounds on acceleration and higher derivatives when endpoints stay a fixed time away from the target.

## 4. Checks

Run `python3 -I -B metric/check_wilson.py`. The [checks](check_wilson.py) integrate forward paths for both hidden motions, test multiscale cancellation at several budgets and verify the binary probabilities and the affinity inequality on 10,000 quadruples of arm transports. The [results](wilson_results.txt) concern those examples. The minimax rates are proved by the upper and lower bounds above.
