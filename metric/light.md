# Two light waves can supply the gravitational test

The [initial-data theorem](gravity.md) uses only the original fields. It deliberately changes spatial derivatives of the metric velocity. Can a propagating probe reproduce the same three responses?

**Yes, locally, with a source-free Maxwell field coupled only through the metric.** Two light waves meet. Their joint stress drives a metric perturbation. The hidden settings respond to that perturbation, and their response appears in scalar curvature. Three choices of propagation and polarization give the same three numbers as the initial-data construction at leading mixed order. All use the same sum phase at the event.

This is an added Maxwell probe, independent of the detector's internal gauge field. Gravity and its couplings are supplied. We assume local preparation of incoming data and local curvature observations. No reconstruction from a distant boundary or identification with laboratory electromagnetism is claimed.

## 1. Choose the light waves

Use the [common sphere, event, metric signature and calibrated frame](gravity.md#1-the-family-and-the-observing-frame) with $s>0$, $`k^\sharp=sT`$, $z=k^2=-s^2$ and spatial frame $E,Y,N$. The Maxwell field $`\mathscr F`$ has zero background and adds $`-\mathscr F_{\mu\nu}\mathscr F^{\mu\nu}/4`$ to the existing Lagrangian. It has no direct detector coupling.

Take two incoming solutions of the **same** Maxwell field with independent amplitude parameters. Work first with the mixed derivative at zero amplitudes. A single first derivative has zero stress, setting and metric response. In geometric optics let the positive-frequency potential components be $`a_\pm p_\pm^\flat e^{i\Lambda\phi_\pm}`$ to leading order at the event. Here $`\Lambda`$ is the carrier scale. Use

```math
\ell_\pm=d\phi_\pm=(k\pm s e^\flat)/2 ,
```

where $e$ is a unit spatial vector, and $`p_\pm`$ are unit spatial vectors orthogonal to $e$. Thus $`\ell_\pm`$ are future null. The waves travel in opposite directions in the $T$ frame.

| Spatial axis $e$ | $`p_+`$ | $`p_-`$ | Metric polarization $S$ |
|---|---|---|---|
| $Y$ | $N$ | $N$ | $A=EE-NN$ |
| $Y$ | $N$ | $-E$ | $`B_1=EN+NE`$ |
| $E$ | $N$ | $-Y$ | $`B_2=YN+NY`$ |

Products of vectors denote tensor products, with indices moved by the background metric. The two polarizations in each row are separate inputs. Extract the sum phase by taking the complex bilinear combination of experiments with the two real quadratures of each wave. This cancels the difference phase even if the latter is resonant. The $`a_\pm`$ denote the actual complex coefficients of the chosen exponentials. Each real cosine contributes a factor of $1/2$ to its positive-frequency component.

## 2. Stress and metric response

At leading order each field strength contributes $`i\Lambda a_\pm\ell_\pm\wedge p_\pm^\flat`$. Strip the common exponential. The mixed stress in the sum phase is

```math
T^{\rm mix}_{\mu\nu}=\frac{\Lambda^2 z}{2}a_+a_- S_{\mu\nu}+O(\Lambda),
\qquad
S=(p_+\cdot p_-)\Pi_e-p_+p_--p_-p_+ ,
```

where $`\Pi_e`$ is the metric on the two-plane perpendicular to $e$ and $T$. Indeed $`\ell_+\cdot\ell_-=z/2`$, both covectors kill both polarizations, and the two field-strength factors contribute $i^2=-1$. Expanding the two products in the Maxwell stress and subtracting its metric trace term gives the displayed expression. In all three rows $S$ is trace-free, $S k=0$ and $`|S|^2=2`$.

In harmonic gauge the leading mixed Ricci tensor is $`\Lambda^2 z\,h/2`$ for metric amplitude $h$. The detector stress is order one at this stage, as checked below. Since the Maxwell stress has identically zero trace, we get

```math
h=H S+O(\Lambda^{-1}),\qquad H=\kappa a_+a_- .
```

Sign and normalization matter because the experiment uses signed cross responses. The [exact frame checks](check_light.py) evaluate all tensor components. With a transported observer frame, $H$ can also be obtained from the leading curvature response by contracting the mixed Ricci tensor with $S$ and dividing by $`\Lambda^2 z`$. This uses the same sum-phase convention. Changes in the transported frame acting on background curvature are lower order.

## 3. Why the same detector channels appear

The leading scalar kinetic source from the metric vanishes because the variation of $`\sqrt{-g}\,g^{\mu\nu}`$ contracted with $`k_\mu`$ vanishes. For the internal curvature term, raise indices on $F$ with the spacetime metric. We have

```math
k_\mu F^{\mu\nu}=-C E^\nu-D Y^\nu,\qquad
k_\mu\,\delta_g(\sqrt{-g}\, F^{\mu\nu})/\sqrt{-g}
=H S^\nu{}_\beta(C E^\beta+D Y^\beta)
```

at leading order. Only the second raised index varies in the contraction because the perturbation is transverse and trace-free. Pairing with the setting maps $`L_\nu`$ gives exactly the three [gravitational drives](gravity.md#3-what-the-curvature-measures)

```math
p_A=L_x^*C,\qquad p_{B_1}=L^*C/s,\qquad p_{B_2}=L^*D/s .
```

With the displayed phase convention the leading mixed setting equation and amplitude are

```math
-\Lambda^2 P(k)w+i\Lambda\gamma H p_S=0,\qquad
w=\frac{i\gamma H}{\Lambda}P(k)^{-1}p_S+O(\Lambda^{-2}).
```

This is nonsingular because $k$ is timelike. The first derivatives of the settings respond at order one, so their change of stress cannot affect the order-$`\Lambda^2`$ metric equation. The argument uses the actual composite equation. Requiring the perturbed internal field to solve a separate source-free Yang–Mills equation would change the problem.

Both gauge stresses are traceless. Use the *exact* trace $`R=\alpha g^{\mu\nu}Q_{\mu\nu}`$, where $`\alpha=\kappa\sigma`$. This avoids trying to resolve a small Ricci trace by subtracting large leading Ricci components. At the marked event we obtain

```math
\boxed{\quad
\frac{R^{\rm mix}}{H}
=-\alpha\left[S:Q+2\gamma\langle X_k,P(k)^{-1}p_S\rangle\right]
+O(\Lambda^{-1})
=\mathcal H(S)+O(\Lambda^{-1}).
\quad}
```

The direct metric change contributes the first term and $`2i\Lambda\langle X_k,w\rangle`$ the second. Thus the three sum-phase coefficients, normalized by $H$, can be used directly in the [finite decoder](gravity.md#4-decode-the-readings). For $`\gamma=\sigma`$ one may use $s=8$ or $s=16$ as [certified there](gravity.md#6-a-smaller-finite-choice). The carrier scale $`\Lambda`$ is a different parameter.

**Gauge of the curvature reading.** In a description with zero first-order response of the metric and settings, the ordinary mixed $R$ at the marked event suffices. For a scalar with no coordinate-identification ambiguity even at mixed order use

```math
\mathcal I=R\exp\!\left[-\frac{\nabla_\mu R\,\nabla^\mu R}{2R^3}\right].
```

On the beam $`R=4\alpha e^{2\alpha y^2}`$ and $`|\nabla R|_g^2=2R^3\log(R/(4\alpha))`$, so $`\mathcal I=4\alpha`$ is constant. Its two individual first variations vanish. Its mixed derivative is therefore gauge invariant by the second-order transformation law, see [Bruni and collaborators, equations 1.2–1.5](https://arxiv.org/pdf/gr-qc/9609040#page=2). At $y=0$, $dR=0$ as well. In the zero-first-response description $`\mathcal I^{\rm mix}=R^{\rm mix}`$ exactly at that event, before taking any high-frequency limit. These statements concern the Maxwell test. The curvature Hessian in the initial-data test is a different observable.

## 4. Incoming packets and constraint data

Here is a local way to realize the mixed source without prescribing a timelike stress by hand.

**Free waves.** Work in a small region before any caustic. Extend the two null covectors to local wave phases. Their backward rays from the event meet a slightly earlier spacelike slice at distinct points. Choose compact envelopes near those points with disjoint initial supports and nonzero transported values at the event. Shrink the region so that wherever the two transported amplitudes meet the sum covector remains timelike.

Free Maxwell constraints can be enforced exactly. Let $`\delta`$ be the spacetime codifferential, $`\Pi`$ a two-form solving the normally hyperbolic equation $`(d\delta+\delta d)\Pi=0`$, and take the potential $`\delta\Pi`$. Then $`\mathscr F=d\delta\Pi`$ satisfies both Maxwell equations since $`d^2=\delta^2=0`$. For the convention $`\delta\Pi=-\nabla^\mu\Pi_{\mu\nu}`$, a leading two-form amplitude $`i a\,b^\flat\wedge p^\flat/\Lambda`$ with $`\ell(b)=1`$, $`\ell(p)=0`$ produces potential amplitude $`a p^\flat`$. The transport is invertible along each ray, so the starting amplitude can be chosen to give the prescribed value. Take compact initial data from geometric-optics expansions to arbitrary fixed order. The exact free wave solutions have the same expansion to any requested finite precision on the smaller patch by increasing that order. This follows by solving the eikonal equation, then the linear transport equation at each order and applying local wave energy estimates to the remainder. See [Dolan on geometric optics for electromagnetic waves](https://arxiv.org/abs/1801.02273) for related expansions.

**Coupled constraints.** At the initial slice hold $`h,q,\partial_tq`$ fixed and prescribe the two divergence-free Maxwell electric and magnetic data with their respective amplitudes. Their joint stress starts quadratically and its mixed derivative vanishes there by disjointness. The exact constraints can be solved locally for $K$ with the [smooth sign choice](gravity.md#a-smooth-version-with-a-different-initial-slice). Choose the slice curved so the sign is strict on a patch covering the backward domain of interest. Keep the free components and two-surface data equal to their original values. The extra matter sources are algebraic in the supplied electric and magnetic data and fixed spatial metric. For each finite $`\Lambda`$ and sufficiently small amplitudes the same symmetric hyperbolic constraint system applies. By differentiation and uniqueness, first and mixed changes of $K$ vanish on the initial patch. Pure second derivatives of $K$ need not vanish.

Use compatible lapse and shift data for the reduced Einstein evolution. The physical first-order variations are just the two source-free Maxwell waves, and the mixed metric and setting equations are the linearized coupled equations forced by their cross stress with zero mixed initial data. The cross stress is conserved by the two free equations. This is a local Cauchy construction. No matching to a prescribed exterior is required.

**Control of the leading phase.** After phase selection, the source has the sum phase to arbitrary finite order. Its coefficients vanish near the initial slice. On their overlap both reduced second-order symbols are invertible at the sum covector. Starting with metric order one and setting order $`\Lambda^{-1}`$, solve recursively for the next amplitudes. At each step the metric equation is solved first, as first derivatives of the setting response enter two powers below the leading stress. The setting equation then uses the just-computed metric coefficient. Derivatives preserve support. The result vanishes initially and leaves a residual of arbitrarily negative order. In any fixed Sobolev order spatial differentiation costs at most one power of $`\Lambda`$ per derivative. Taking enough further terms and applying the local linear hyperbolic energy estimate makes the exact remainder negligible through the derivatives used in the trace formula. This separates the timelike forced response from free characteristic signals.

## 5. What is finite here?

The leading result is a **mixed derivative** followed by a large-carrier limit. It is essential to take the limits in that order. Fixed incident potential amplitudes have stress growing like $`\Lambda^2`$. At fixed incident field strengths the unnormalized mixed scalar response instead scales as $`\Lambda^{-2}`$. Neither convention supplies a sensitivity guarantee.

For the calibrated compact sphere there is also an existence argument for finite probes. Fix $s$ with a strict lower Lipschitz margin in the [gravitational test](gravity.md#5-a-finite-preparation-that-works). The background metric is common. The observer test for the settings is strict uniformly after one sufficiently large fixed boost on a small compact patch. The coefficients depend smoothly on the hidden sphere coordinates. Differentiate the mixed equations once in those coordinates and take extra terms in the packet expansion to absorb the extra derivatives in the source. The same energy estimates give convergence of the three processed responses in $C^1$ on the sphere. Thus, for sufficiently large fixed finite carrier, the change in the processed map has Lipschitz constant below the original lower bound, using the ratio of arc to chord length at most $`\pi/2`$.

At that fixed carrier, replace each mixed derivative by a centered mixed difference, with the real quadrature combinations described above. Evaluate $`\mathcal I`$ at a marked proper time on an observer geodesic from specified initial data. Moving the event has no mixed effect since $`\mathcal I`$ is constant on the background and its first variations vanish. Smooth local dependence on the parameters, at sufficiently high regularity, gives $C^1$ convergence on the sphere as the amplitude steps go to zero. Hence sufficiently small finite steps also preserve injectivity. This is an existence statement involving multiple local preparations. There is no quantitative bound here on carrier, amplitude, packet size or noise.

Related work by [Lassas, Uhlmann and Wang](https://arxiv.org/pdf/1703.10704#page=5) studies gravitational inverse problems via nonlinear electromagnetic waves. Their four-wave construction concerns determination of spacetime geometry. Here the background metric is common and the unknown is a detector parameter, with two incoming waves per mixed response. We make no priority claim. The [code](check_light.py) and [output](light_results.txt) check the stress, normalization and detector contractions. The packet and evolution arguments are analytic.
