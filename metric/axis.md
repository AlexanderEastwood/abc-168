# Two returns rule out a parallel null vector

The [pulse construction](fit.md) can match each leg's frequency gain, elapsed time and angle between propagation directions. **Keeping all four directions in one parallel rest frame changes the answer.** For two consecutive [returns on the falling clock](flash.md), starting sufficiently late, no freely falling clock in a spacetime with a common nonzero parallel null vector field can have these directions and gains. This excludes the pulse construction, whose second null coordinate vector is parallel.

The test needs angular information across the two legs. It does not require a preferred reference axis, an elapsed time or a focusing measurement. It concerns ideal geometric optics and the specified return branch. Failure of this test alone establishes neither singularity nor any arithmetic origin.

## 1. A test using only directions and gains

Take a geodesic clock with four-velocity $V$. In a parallel orthonormal rest frame write $`o_i,h_i`$ for the unit spatial directions of propagation at emission and reception on leg $i=0,1$. Use the forward propagation direction also at reception. Let $`F_i`$ be the received frequency divided by the emitted frequency. Form
```math
 D_i=o_i-F_i h_i,\qquad b_i=1-F_i,\qquad M_{ij}=D_i\cdot D_j.
```
For independent $`D_0,D_1`$ a necessary condition for a common parallel null vector is
```math
 \boxed{\displaystyle b^{\mathsf T} M^{-1} b\le 1 .}
```
The inputs to $M$ are ordinary rest-frame dot products. An overall rotation of the frame has no effect.

Indeed orient the vector to the future and write it as $`\ell=\alpha(V+n)`$ on the clock. Since $V$ and $`\ell`$ are parallel there, $`\alpha=-g(\ell,V)>0`$ is constant and $n$ is one fixed unit spatial vector in the parallel frame. On each affinely parametrized light ray, $`g(K,\ell)`$ is constant for the tangent $K$. At either endpoint $`K=\omega(V+m)`$ with $m$ the propagation direction and $`\omega`$ the local frequency. Thus
```math
 1-o_i\cdot n=F_i(1-h_i\cdot n),\qquad D_i\cdot n=b_i.
```
The solution in the span of the two rows is $`\sum_i (M^{-1}b)_iD_i`$, of squared norm $`b^{\mathsf T}M^{-1}b`$. Every other solution adds a perpendicular vector. This proves the test. It also applies to a common parallel timelike vector. In that case the spatial vector $n$ has length strictly below one, so the same bound is strict. A value above one rules out either type of parallel causal vector. The argument needs a single parallel field along the clock and both rays. A parallel line with a possible change in normalization around a loop is a weaker assumption.

## 2. One leg in the falling-clock geometry

Keep the notation and positive profiles of [the returning ray](flash.md). The selected ray stays exactly on $Y=0$. Indeed the [common-node sine series](barrier.md#1-the-scope-of-the-result) makes $Q$ odd in $Y$. In the [metric formula](diameter.md#2-why-shorter-segments-fit), $`Q_Y`$ and $Q^2$ are even and the term $`Q_xY'`$ is invariant under simultaneous sign reversal of $Y,Y'$. The moving height uses an even $P$ in [the null lift](cutoff.md#2-measuring-the-cost-of-a-transverse-path). Reflection therefore preserves the terminal height and the first radial projection. The locally unique [critical complement at fixed projection](fold.md#1-the-reduced-arrival-height) is fixed under reflection, forcing $Y=0$. This argument takes place in the small lifted tube.

Use the parallel axes $`E_1,N`$ of [the endpoint calculation](flash.md#2-frequency-and-angles). The two radial slopes have opposite signs, positive at emission. Suppressing the leg index, we have
```math
 o=\sin\theta_{\rm out}\,E_1+\cos\theta_{\rm out}\,N,\qquad
 h=-\sin\theta_{\rm in}\,E_1+\cos\theta_{\rm in}\,N.
```
Put $`\delta=\epsilon^{1/3}`$, $`R=\exp(-CL_*)\in(0,1)`$ and
```math
 A_1=\frac{2(1+1/\sqrt R)}{v_*\Omega},\qquad
 K_1=\frac{-a_*}{v_*\Omega^2}\int_0^{L_*}\varphi_*(t)\,dt>0 .
```
Here $`a_*=j(x_*)-1<0`$ and $`\varphi_*`$ is positive in the interior. Write $`D=X E_1+Z N`$. The endpoint limits give
```math
 X=\sin\theta_{\rm out}+F\sin\theta_{\rm in}\sim A_1\delta,\qquad
 Z\longrightarrow b_*=1-R^{-1}<0.
```

The smaller quantity $Z-b$ controls the test. The exact endpoint identity $`1-\cos\theta=pe/\omega`$ yields
```math
 Z-b=F(1-\cos\theta_{\rm in})-(1-\cos\theta_{\rm out})
 =\left(\frac{(pe)_{\rm rec}}{(pe)_{\rm emit}}-1\right)(1-\cos\theta_{\rm out}).
```
By the [affine rate equation](flash.md#1-direction-of-the-ray-at-the-two-events) and $e'=-ce$,
```math
 \log\frac{(pe)_{\rm rec}}{(pe)_{\rm emit}}
 =\tfrac12\int_0^L(U+H)\,dt
 =\tfrac12 a_*v_*\delta^2\int_0^{L_*}\varphi_*(t)\,dt+o(\delta^2).
```
Indeed on the node $U=(W+j-1)w+O(w^2)$, the coefficient tends uniformly to $`a_*`$, $`w/\delta^2\to v_*\varphi_*`$ on the rescaled interval and $`H=O(\delta^4)`$. Since $`1-\cos\theta_{\rm out}\sim 2\delta^2/(v_*^2\Omega^2)`$, this gives
```math
 Z-b=-K_1\delta^4+o(\delta^4).
```
The exact product avoids subtracting separate angle expansions at fourth order.

## 3. Why the two legs are incompatible

Emit the second ray on reception of the first. Write $`\delta`$ for the initial value on the first leg and put $`\eta=R^{1/3}`$. The second value is asymptotic to $`\eta\delta`$ because the clock rate changes by a factor tending to $R$. The two legs use the same parallel axes. The row determinant
```math
 X_0Z_1-X_1Z_0\sim A_1 b_*(1-\eta)\delta
```
is nonzero. For the solution in their plane write $`n=n_1 E_1+(1+\Delta)N`$. Then
```math
 X_i n_1+Z_i\Delta=b_i-Z_i .
```
After rescaling the unknowns to $`n_1/\delta^3,\Delta/\delta^4`$ and dividing each equation by $`\delta^4`$, the matrix tends to one with rows $`(A_1,b_*)`$ and $`(\eta A_1,b_*)`$. The right side tends to $`(K_1,\eta^4 K_1)`$. Hence $`n_1=O(\delta^3)`$ and
```math
 \Delta\sim-\frac{K_1(\eta+\eta^2+\eta^3)}{b_*}\delta^4>0.
```
In particular the measured quantity satisfies
```math
 \boxed{\displaystyle b^{\mathsf T} M^{-1} b-1
 \sim\frac{2 K_1(\eta+\eta^2+\eta^3)}{R^{-1}-1}\,\epsilon^{4/3}>0 .}
```
A component perpendicular to this plane would only increase the required norm. This disproves compatibility even when the comparison geometry can choose its own axis. The excess tends to zero and the rows become nearly parallel, so the ideal test becomes sensitive to measurement error.

## 4. Numerical check on two returns

Use the [off-center launch on the lowest pure wave](rayfocus.md#6-three-returns-with-an-oscillating-clock). The shooting calculation returns the individual signed angles and the frequency gain at each leg. To reduce cancellation compute $`b_i-Z_i`$ as $`2(\sin^2(\theta_{\rm out}/2)-F_i\sin^2(\theta_{\rm in}/2))`$. Solve for $`n_1,\Delta`$ as in section 3 and evaluate the squared norm excess as $`2\Delta+\Delta^2+n_1^2`$.

After division by $`\epsilon^{4/3}`$ the predicted limit is about $0.04957861$. At $`\epsilon=10^{-8}`$ the 1200 step result is about $0.04957855$. The 600 and 1200 step estimates differ by less than $0.00002$ for each of the four recorded rates. This is a numerical consistency check without a certified error bound.

Run **python3 -I -B metric/check_axis.py** for [exact algebraic checks](check_axis.py) and [results](axis_results.txt). The finite examples test the direction formulas. The asymptotic sign for the actual rays follows from the proof.
