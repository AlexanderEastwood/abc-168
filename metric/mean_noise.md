# How much phase survives averaging many modes?

A [ring of seven observers](ring.md) can reconstruct a wave from the average of two tidal readings, given a perfect history. How fragile is this result when different waves are present at the same time?

**With any fixed finite number of allowed modes, the worst-case error for the whole wave has exactly a seventh-root dependence on the readout error at seven stations.** This remains true with a suitable finite sampling schedule. We also give the sharp powers of the observation duration and the corresponding results at three and five stations.

There is a related statistical problem of identifying an orbit from noisy copies under independent random group actions, studied by [Bandeira et al.](https://arxiv.org/abs/1712.10163). Here the input to the estimator is a deterministic nonlinear average with an error bound on that average. The rates below refer to this experiment.

If the stations can share individual readings, [a moving reference](device.md) changes the error law.

## 1. Experiment and result

Use the fixed [tidal model](tidal.md) with the first $`n\ge1`$ modes. Keep their complex coefficients $`z_i`$ in disks $`|z_i|\le M`$, $M>0$, with $`f_i(Y)=z_i e^{ik_iY}+\bar z_i e^{-ik_iY}`$. Measure the [complex mean](ring.md#1-the-array-and-its-linear-blind-spots) over $L=3,5$ or $7$ stations with pointwise additive errors of modulus at most $`\varepsilon`$. Error in the recovered list is the maximum absolute coefficient difference, minimized over **one common** cyclic relabeling. All sampling times and launch frames are exact.

The signed frequency labels modulo $L$ are zero or $`\pm2`$. For each index let $`q_i=j_i+1`$ as in the [ladder](ladder.md). Let $b$ be the largest $`q_i`$ with label zero and $a$ the largest with nonzero label. If there is no zero label, omit the term involving $b$. The optimal deterministic worst-case error on $`0\le\tau\le T`$ satisfies
```math
 E\asymp\min\left(M,\max\left\{\frac{\varepsilon}{T^{b-2}},
        \left(\frac{\varepsilon}{T^{L a-2}}\right)^{1/L}\right\}\right).
```
The constants and short-time threshold may depend on $n,L,M$. For $L=7$ the second term alone suffices up to constants. Indeed $`b<7a`$ even when the last mode is neutral, because adjacent labels have ratio below six. Before the root term reaches $M$, the first term is at most the root term times $M^{6}T^{7a-b}$.

For example, at seven stations, allowing the first two modes gives a root term $`(\varepsilon/T^{117})^{1/7}`$. Adding the third mode, of label $`q_3=99`$, adds a linear term $`\varepsilon/T^{97}`$. The harder worst-case signal is still the second mode. With exact data the error is zero.

## 2. An explicit sufficient number of samples

Call the label-zero modes neutral and the others charged, using the [ring convention](ring.md#2-the-grading-of-the-nonlinear-signal). Let $`\mathcal W`$ be the set of distinct integers in these three families.

* $`q_i`$ for a neutral index.
* $`q_i+q_j`$ for two charged indices, repetitions allowed.
* $`q_{i_1}+\cdots+q_{i_L}`$ for $L$ charged indices, repetitions allowed.

Use $`|\mathcal W|`$ different fixed positive fractions of $T$ up to one, for example evenly spaced with the last at $T$. This is a sufficient count. It can exceed the minimum. See [four fixed samples or three adaptive ones](few.md) for the first two modes at seven. We retain a weight only once even if many expressions yield it. The matrix evaluating the powers $t^{w-2}$ at the selected fractions is invertible by the [root argument](tidal.md#5-error-bounds-and-minimum-sample-counts).

Scale each mode coefficient by $`T^{q_i}`$ and multiply the output by $T^2$. By [time rescaling](ring.md#2-the-grading-of-the-nonlinear-signal) this gives the mean at the fixed fractions with squared-speed parameter $`\mu=T^2`$. Write $u$ for the scaled neutral vector. Write $x$ for the scaled charged vector, conjugating the coefficient whenever necessary to give it label $+2$. Then a station shift multiplies every entry of $x$ by the same $L$-th root of unity, and all such multipliers occur.

Use the following invariants of the scaled inputs.
```math
 u,\qquad P=xx^*,\qquad H=x^{\otimes L}.
```
The entries of $P$ are all products $`x_i\bar x_j`$ and those of $H$ are all products of $L$ entries without conjugation.

At the fixed sample fractions the scaled data are real analytic functions of $`\mu`$ and these invariants near zero, even if we temporarily let the invariant entries vary independently in their real vector spaces. To see this, the rescaled geodesic and frame equations have analytic right sides near the unperturbed trajectory on the unit interval. The solution depends analytically on small parameters there. One direct justification is to complexify the parameters and states, take uniformly convergent Picard iterates on a short time interval where the right sides and their first derivatives are bounded, and iterate over finitely many subintervals. The ring average removes all monomials for which the number of $x$ factors minus the number of conjugates is not a multiple of $L$. Pair factors first to form entries of $P$, then group the excess into entries of $H$ or $`\bar H`$. Fix one such grouping per monomial. Absolute convergence and convergence of the differentiated series persist on a sufficiently small polydisk of invariants, since each new factor accounts for at most $L$ old ones. We use only differences on actual invariant vectors.

## 3. Why the invariants remain stable

For two inputs put
```math
 D=\max(\|\Delta u\|,\|\Delta P\|,\|\Delta H\|),
```
with Euclidean norms on all arrays. We claim $D$ is bounded by a constant times the maximum difference of the scaled samples, uniformly for sufficiently small $T$. Suppose otherwise. Take a sequence $`T\to0`$ with $D>0$ and all such differences $o(D)$. After taking a subsequence, the three normalized differences have limits $`U,P_0,H_0`$, at least one of norm one. Since both inputs tend to zero in scaled variables, analytic expansion at zero implies that the linear map in the invariant entries at $`\mu=0`$ annihilates this triple. Its output is a polynomial in time supported on the weights in section 2, by the scaling rule. It therefore vanishes coefficient by coefficient.

There is an important restriction on $`H_0`$. If nonzero it has the form $`\gamma v^{\otimes L}`$ with $v$ a unit vector and $`\gamma`$ a nonzero complex number. Indeed, put $`r=\max(\|x\|,\|x'\|)`$, taking $`\|x\|=r`$ after a possible interchange. Choose a phase $`\lambda`$ of modulus one to make $`x^*\lambda x'`$ nonnegative. Then
```math
 \|x-\lambda x'\|\le C\|\Delta P\|/r.
```
For example, if $`\|x'\|\lt r/2`$ use $`\|\Delta P\|\ge r^2-\|x'\|^2`$. Otherwise expand
```math
 \|\Delta P\|^2=(r^2-\|x'\|^2)^2+2(r^2\|x'\|^2-|x^*x'|^2)
```
and compare with $`(r-\|x'\|)^2+2(r\|x'\|-|x^*x'|)`$. Thus by telescoping products
```math
 \Delta H=(1-\lambda^{-L})x^{\otimes L}+O(r^{L-2}D).
```
Since $L>2$, the error is $o(D)$. Taking a limit of directions proves the restriction. An arbitrary symmetric tensor would not suffice for the next argument.

We now use the coefficients from the ring calculation.

* Even weights come only from $`P_0`$. No two unordered pairs have the same sum of labels, since each successive label is greater than twice the previous one. The [quadratic coefficients](ring.md#3-quadratic-terms-reveal-complex-products) are nonzero on the diagonal and invertible as real maps of each complex off-diagonal entry. Hence $`P_0=0`$.
* If $`H_0\ne0`$, let $i$ be the smallest index with $`v_i\ne0`$. At weight $`Lq_i`$ only its pure power contributes from $`H_0`$. This cannot be a neutral weight. The next ladder label is strictly between $`5q_i`$ and $`6q_i`$, and the following one exceeds $`25q_i`$. The [pure power calculation](ring.md#4-a-pure-harmonic-cannot-lose-its-phase-forever) gives an invertible real map of $`\gamma v_i^L`$, a contradiction. This is why collisions among higher mixed weights do not spoil the bound.
* Finally the neutral terms at their distinct weights have invertible [linear response](tidal.md#2-exact-electric-tensor-and-linear-response), forcing $U=0$.

This contradicts the normalization and proves the claim.

## 4. Passing back to amplitudes

Let $`\zeta`$ be a primitive $L$-th root of unity. There is a constant depending only on vector dimension and $L$ such that
```math
 \min_k\|x-\zeta^k x'\|^L\le C\|x^{\otimes L}-(x')^{\otimes L}\|.
```
Apply a complex linear functional $f$ to each tensor slot. The resulting difference $f(x)^L-f(x')^L$ factors as the product of the $L$ evaluations on $`x-\zeta^k x'`$. The maximum modulus of a product of $L$ unit-vector evaluations over unit functionals is bounded below by a positive constant. This follows from compactness and the fact that the product of nonzero linear polynomials is nonzero. Pull out the lengths, handling a zero difference separately.

For any two inputs compatible with the readings, the scaled sample discrepancy is at most $`2T^2\varepsilon`$. The claim bounds neutral differences directly and the last inequality bounds charged differences after a single common shift. Undoing the scalings loses at most $T^{-b}$ for the neutral part and $T^{-a}$ for the charged part. A consistent fit and the option of guessing zero give the upper bound.

For the converse restrict first to the last neutral coefficient alone, when present. Its history differs from zero by at most $`C|z|T^{b-2}`$ by the same uniform analytic bound on the full rescaled interval. Two opposite inputs give the linear lower bound. Restrict next to the last charged coefficient alone. Its orbit size is $L$ since its label is $`\pm2`$ and $L$ is odd. The [equal-magnitude pair with different phases](ring.md#two-samples-and-a-sharp-error-law-for-a-single-mode) gives the root lower bound even for continuous data. Both subfamilies belong to the original disks.

These rates presume a fixed number of allowed modes and arbitrarily correlated bounded errors. They do not assert stable recovery of infinitely many modes from a fixed number of noisy measurements.

Run `python3 -I -B metric/check_mean_noise.py` for [checks](check_mean_noise.py) and [results](mean_noise_results.txt).
