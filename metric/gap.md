# One directional curvature reading distinguishes the global classes

At the [observer outside the initial pulse](remote.md), a single scalar measurement suffices if one wants the setting up to target isometry and spacetime relabelling. The smallest normalized separation has a lower bound proportional to the reciprocal of the winding radius $`D_0`$. An infinite sequence of examples attains this order. This concerns known preparations, a specified axis and event, and the same calibrated short-distance regime as the two-component test.

## 1. Using a directional Ricci measurement

Keep the notation of the [travelling response](remote.md#3-the-travelling-response) and set

```math
J_\delta=\kappa\sigma c\,\epsilon_0\delta^3 G(\tau_*,0),\qquad
W_\theta=\frac{\mathrm{Ric}_{xx}(g_\theta)}{(g_\theta)_{xx}}
```

at the observation event. The second expression is Ricci applied twice to the unit vector along the marked $x$ direction. Use the predicted reading $`W_0`$ of the unrotated preparation as a common calibration. Then

```math
B_\delta(\theta)=\frac{W_\theta-W_0}{rJ_\delta}
=\cos 4\theta-1+O_{C^2(\theta)}(\delta).
```

To justify removing the residual subtraction, first compare the metrics at two angles. Their initial metric data are identical. The pullback tensors differ by $`O(|\epsilon_0|\delta^3)`$ in physical components, including two angular parameter derivatives, by the smooth dependence estimate. Here $Q$ depends on the angle only through the dynamical setting, since its value at $`\chi=\pi/4`$ is independent of orientation. The metric wave sources depend on this tensor algebraically without its derivatives. In the scaled equations for the metric components of $`(Y-Y_0)/\delta`$, the sources acquire one more factor $`\delta`$. Their difference is therefore bounded by

```math
C_1 |\epsilon_0|\delta^4+C_2\delta\,\|\text{scaled metric difference}\|_{C^1}.
```

The same estimate holds with up to two angular parameter derivatives in the norm since the coefficients and their derivatives are uniformly bounded. Apply the retarded integral estimate and absorb the second term for small $`\delta`$. Restoring the physical metric gives $`g_\theta-g_0=O(|\epsilon_0|\delta^5)`$ in the chosen coordinates. Thus the frozen-setting contribution to the directional Ricci measurement changes only at this smaller order. Also $`(g_\theta)_{xx}^{-1}=r+O(\delta)`$, using the reciprocal of this scalar component. The [two-component formula](remote.md#4-reading-the-answer-outside-the-initial-support) now gives the asserted expansion. The proof with two angular derivatives uses the same smooth parameter dependence as the proof with one.

## 2. Uniform monotonicity

The scalar is exactly periodic under $`\theta\mapsto\theta+\pi/2`$ by a target isometry. It is even under $`\theta\mapsto-\theta`$ by reversing $y$ and conjugating the second complex target component, which preserves the initial pulse and the observation direction. Thus we may restrict to $`0\le\theta\le\pi/4`$, exactly the first-octant representatives of the [global classes](torus.md#5-counting-the-unseen-alternatives).

The derivative of the remainder vanishes at both endpoints by these symmetries. Its second derivative is uniformly $`O(\delta)`$, so its first derivative has size at most a constant times $`\delta\min(\theta,\pi/4-\theta)`$. On this interval $`\sin(4\theta)\ge(8/\pi)\min(\theta,\pi/4-\theta)`$. For sufficiently small $`\delta`$ the exact response is strictly decreasing and

```math
\tfrac12 |\cos 4\theta-\cos4\theta'|
\le |B_\delta(\theta)-B_\delta(\theta')|
\le \tfrac32|\cos4\theta-\cos4\theta'|.
```

The smallness threshold is independent of the period factor. The local equations and data have no such factor, and the torus translation symmetry makes the two-dimensional reduction valid for all allowed periods. The third circle must still be large enough for the specified observation.

## 3. Arithmetic precision cost

Let $`D=D_0`$. For distinct first-octant representatives $n=x+iy$ of norm squared $D^2$, the two coordinates of the doubled-angle unit vector are

```math
u=\cos 2\theta=2x^2/D^2-1,\qquad
v=\sin 2\theta=(x+y)^2/D^2-1 .
```

Both $x$ and $x+y$ distinguish representatives in this octant. They are integers with $`x\ge D/\sqrt2`$ and $`x+y\ge D`$. Thus $`|u-u'|\ge 2/D`$ and $`|v-v'|\ge 2/D`$. The differences have opposite signs. As $`u,v\ge0`$ and $`u+v\ge1`$,

```math
|\cos4\theta-\cos4\theta'|
=|u-u'|(u+u')+|v-v'|(v+v')\ \ge\ 4/D.
```

Consequently the normalized readings have separation at least $2/D$. With exact knowledge of the calibrated finite model, an error less than $`r|J_\delta|/D`$ in the directional measurement suffices for nearest-value decoding. If one uses only the limiting formula, the model approximation error must also be accounted for.

For the reverse order bound, take any integer $`k\ge3`$, $D=k^2+1$, $n=D$ and $n'=k^2-1+2ki$. They have the same norm and are distinct first-octant representatives. Their doubled-angle sine values are zero and $4k(k^2-1)/D^2$. Thus the difference of the fourth-angle cosines is at most $32/D$. The normalized readings for this pair differ by at most $48/D$. This is a worst-case order statement over varying imposed periods, with no suggestion that every period admits a pair.

Run `python3 -I -B metric/check_gap.py` for [exact arithmetic tests](check_gap.py) of the angle gaps. The [output](gap_results.txt) checks the arithmetic part. The passage to finite spacetime data uses the preceding estimates.
