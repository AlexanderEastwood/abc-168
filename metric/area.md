# When a fast turn can evade a continuous marker

For the [rank-three null wave](silent.md) the two angular controls give a second way to extract information. A small circuit encloses an area and rotates a spin. A detector recording positions over time can miss most of the circuit when the allowed speeds are high.

Use the [continuous recording experiment](distance.md) with calibrated path phases, discarded spins and $`1\le p<2`$. Keep the angular chart compact and allow unbounded displacement along $v$, with the extended spacetime and controls of [the forward-arm analysis](wilson.md#7-two-forward-paths). Fix $r=1-1/p$, so $`0\le r<1/2`$. Assume arbitrary joint preparation of path and spin at the source, including a spin rotation controlled by its path label. As before, pairs of arms are selected classically, possibly using feedback, with gauge-independent final laws. The smoothness of the profile is $s>0$.

The optimal pointwise root-mean-square error on this class has order
```math
\boxed{N^{-s/\min\{2s+3,(1+2r)(s+2)\}}.}
```
The area method improves the rate exactly when $`r<(s+1)/(2s+4)`$. For example, at $s=1$ the faster regime occurs for $`p<3/2`$. With only bounded angular variation ($`p=1`$) the exponent is $1/3$. Fixing one angular coordinate removes this advantage in the fixed-polar-angle experiment of [the earlier theorem](distance.md). A compact $v$ interval also removes it by enforcing an angular energy bound.

## 1. How much information can a single comparison carry?

Use $`D=\|q_1-q_0\|_2`$ and $`\rho=\exp(-cD^2)`$, $c>0$. Set $`\xi=4r/(1+2r)`$. The angular displacement $`f=q_1-q_0`$ vanishes at both ends. For $p>1$ we have
```math
\|f\|_\infty\le C D^{2r/(1+2r)},\qquad
\|f\|_{p'}\le C D^\xi,\qquad 1/p'=r .
```
Indeed near a maximum of magnitude $m$ the $r$-Hölder bound forces magnitude at least $m/2$ over a length comparable to $m^{1/r}$, using zero extension. Interpolate the resulting supremum bound with $L^2$ to obtain the second estimate. At $p=1$ use the diameter of the chart and $`\xi=0`$. Consider $D>0$, as $D=0$ gives no information.

Take the two inputs with pointwise separation of order $h^s$ from [the continuous marker converse](distance.md#2-converse). Its first frame change gives endpoint transports $`A_j`$ and $`e^{iH_j}A_j`$ on each arm. We use only the first frame change. The integrated angular generator estimate in that proof now uses Hölder with $p,p'$ in place of Cauchy–Schwarz. Its bound becomes $`C(|f(u)|+D^\xi)`$. Integration of the remaining regular coefficient differences still costs $`O(D+D^\xi)`$, which is $`O(D^\xi)`$ on our bounded patch and time window. Thus the same final-frame interaction equation gives
```math
\|H_1-H_0\|\le C(h^{s+3/2}D+h^{s+2}D^\xi)=:b(D).
```
The term in $D$ uses the length $2h$ of the bump support and Cauchy–Schwarz on that support. The second uses the angular integral over the remaining arm.

Split the queries at $`D_*=N^{-1/2}`$. Compare the zero input to a hybrid experiment using the other input only for $`D\ge D_*`$. For these queries the [marker compression bound](discard.md#3-a-bound-even-with-quantum-memory) gives purified overlap deviation at most $C b(D)^2/D^2$ per query. Since $`\xi<1`$, the total trace distance is at most
```math
C\sqrt N (h^{s+3/2}+h^{s+2}D_*^{\xi-1}).
```
To compare the hybrid to the second input, only $`D\lt D_*`$ matters. A common final spin rotation is invisible after tracing out that spin. Remove $`e^{iH_0}`$ on both branches to bound the norm change of a query isometry by $`\|H_1-H_0\|`$, by unitary variation of constants. Telescoping gives at most $`CN b(D_*)`$. Both comparisons use fixed endpoint gauges for each input. The hybrid is just an intermediate family of channels, with the rule applied separately on each classical history. It need not describe a field.

The sum is bounded by
```math
C\left(\sqrt N h^{s+3/2}+N^{1/(1+2r)}h^{s+2}\right).
```
Choosing $h$ a sufficiently small multiple of $`N^{-1/\min\{2s+3,(1+2r)(s+2)\}}`$ keeps the distance below $1/2$, proving the lower bound by testing.

## 2. Measuring the complete rotation near unit visibility

For the matching experiment we need an operator estimate, not just a trace. Suppose $`1-\rho\le C/N`$ and $`G=U^\dagger V`$ for two arms with common endpoints. We can estimate $G$ in one local source frame to root-mean-square error $O(1/N)$ with a fixed fraction of $N$ probes. The source axes can be randomized together once for the whole stencil. Their orientation is retained internally, so no external frame alignment is needed.

First estimate all four real coefficients of $`G=tI+i v\cdot\sigma`$ by path $X,Y$ measurements along three spin directions. The expectations form $`\rho(t,v)`$ as in [the direction pilot](discard.md#2-upper-bound-with-known-visibility). Normalize the estimate to a unit quaternion $`\widehat G`$, using identity at a zero estimate. For $N$ large $`\rho\ge1/2`$, so bounded sample fourth moments give $`\mathbb E\|\widehat G-G\|^4=O(N^{-2})`$. Indeed the normalization error is bounded by twice the vector error divided by $`\rho`$.

Before the next probes leave the source, apply $`\widehat G^{-1}`$ on the second branch only. The new relative transport is $`G\widehat G^{-1}`$. Its distance $b$ from identity has fourth moment $O(N^{-2})$. For each of the three spin axes the resulting coherence multiplier without the external marker has modulus defect at most $b^2$. Run the [dyadic phase experiment](discard.md#2-upper-bound-with-known-visibility) to a maximum power proportional to $N$, choosing the constant small enough for the marker bound. Its conditional phase mean-square error is $O(N^{-2}+b^4)$ by the first unreliable level argument. If necessary use a known upper bound on $c$. With probability $1-O(N^{-2})$ the residual is within a fixed small neighborhood of identity by the fourth moment bound. There one recovers the residual by the [three tangents and normalization](distance.md#3-achieving-the-bound), clipping the measured principal phases to $`[-\pi/4,\pi/4]`$. Outside the neighborhood use the bounded diameter in the risk estimate. Multiply back by $`\widehat G`$. This proves the operator bound with only forward passages.

## 3. A short angular loop

Take duration $`\lambda=N^{-1/(1+2r)}`$ and amplitude $`a=c_0\lambda^r`$ with $`c_0>0`$ small. On a fixed baseline $`(\theta_0,\phi_0)`$ one arm makes the excursion
```math
(\theta,\phi)=(\theta_0,\phi_0)+a(x(y),z(y)),\qquad
y=(u-t)/\lambda,\qquad 0\le y\le1 .
```
Choose smooth functions supported in $(0,1)$ of zero mean with $`\int x z'\ne0`$. The first two derivatives of one nonzero smooth bump work. The velocity norm in $L^p$ is constant in $`\lambda`$, and $`D^2=O(\lambda a^2)=O(1/N)`$. Both arms can be lifted to future timelike paths, padding the baseline in $v$ to a common endpoint. The required travel can diverge as $N$ grows.

The pure angular transport at the end is $`\exp(I\beta)`$ in [quaternion notation](wilson.md#4-rank-three-from-spatial-loops), with $`\beta=-\frac12\oint\cos\theta\,d\phi`$. Its leading coefficient is $`a^2\sin\theta_0\int x z'/2`$. Thus $`|\sin\beta|\asymp a^2`$, including fixed small $a$ when $r=0$. For the moving experiment with inverse baseline conjugation $O(t)$,
```math
G=\cos\beta+\sin\beta\,n(t)+O(\lambda a^2),\qquad n(t)=O(t)I.
```

To check the remainder, remove the angular transport during the excursion on the left. Its running angle is $`-a\cos\theta_0\,z(y)/2+O(a^2)`$ uniformly. The longitudinal generator $`\alpha I/2`$ commutes with it. Relative to the baseline, the transformed generator difference is therefore a constant linear combination of $a x(y)$ and $a z(y)$ with remainder $O(a^2)$, by expanding the sine of the polar angle and the rotation of $J$. In the baseline interaction frame the linear terms integrate to $`O(\lambda^2 a)`$ by zero mean and bounded baseline speed. Higher ordered terms cost $`O((\lambda a)^2)`$. Moving the final angular rotation from the end to the start of this interval in the baseline frame costs $`O(\lambda a^2)`$. This proves the formula since $`\lambda=O(a)`$. The relative quaternion uses the baseline as first arm, and the Pauli convention is the one in [the continuous marker calculation](distance.md).

The operator estimate from section 2 now recovers $n(t)$ to root-mean-square error $`O(\lambda+1/(Na^2))=O(\lambda)`$ in a common oriented frame. From [the exact identities](wilson.md#4-rank-three-from-spatial-loops) one has $`n''=w\sin\theta_0\,\alpha\, OJ-w^2\sin^2\theta_0\, n`$, so $n$ has bounded smoothness $s+2$. Interpolate at a fixed number of equally spaced times around $`u_*`$ with spacing $`h=\lambda^{1/(s+2)}`$. Use a polynomial of degree $m+2$ for $`s=m+\beta_{\rm reg}`$ with $`0<\beta_{\rm reg}\le1`$. Taylor's theorem through that degree bounds the error for derivatives of orders $i=0,1,2$ by $`O(h^{s+2-i}+\lambda h^{-i})`$. The weights here are derivatives of fixed Lagrange basis polynomials rescaled by $h^{-i}$. Clip each derivative estimate to a fixed ball containing its true value. The signed determinant formula for $`\alpha`$ gives error $O(h^s)$. Use this construction or the [one-angle method](distance.md) according to which exponent is larger. This proves the claimed rate.

Run `python3 -I -B metric/check_area.py` for [checks](check_area.py) and [results](area_results.txt). The controls are ideal. Nothing here asserts that such large coordinate travel is physically available.
