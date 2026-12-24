# One scalar can reveal a whole sphere of hidden settings

The [gravitational preparation](gravity.md) addresses the same hidden family using only the original coupled fields and local curvature measurements.

Two apparatuses can make **the same gravitational field, the same gauge field and the same stress everywhere in a region**. Even the gauge scalar measured here is initially zero on every one of them. We can nevertheless tell them apart in the model by gently changing one coupling and measuring how that same scalar responds.

There is a sphere of possible settings in this example. With calibrated parameters, **three real response values suffice and two cannot** for continuous probes of the stated kind. Five suffice when a positive coupling ratio and a common gain are unknown within compact ranges. No measurement of individual wave speeds, internal colors or polarization multiplicities is needed.

These counts refer to local, noiseless, high-frequency **principal responses**, one real number per prescribed wave covector. Extracting one number can require many observations. The three- and five-reading results are existence theorems for sufficiently small positive sampling parameters. We assume access to a chosen interaction, knowledge of the family and wave geometry, and a common normalization. This is an inverse problem in an illustrative action, with no claim of an existing experimental device.

## 1. An exactly matched family

Keep the [full-holonomy gravitating beam](beam.md#both-blocks-in-the-coupled-model) and the [event and normalization](characteristics.md#4-resolving-the-difference) used in the speed test. Enlarge the circle there to a sphere. In the first frame exponential replace $M$ by $M+H$, where $H$ has support on levels 4 and 5 with block

```math
H=\begin{pmatrix}d&a+i b\\ a-i b&-d\end{pmatrix},
\qquad n=(a,b,d),\quad |n|=1 .
```

The letter $b$ here is a coordinate of the unknown, separate from the fixed pulse profile. Every such $H$ is traceless Hermitian, has squared norm 2, commutes with $T$ and annihilates the first two basis vectors. The [matched-background argument](characteristics.md#3-two-beams-indistinguishable-by-background-data) works without further changes. The added horizontal derivative is orthogonal to the old one. It has no vertical projection and all its contributions to the background stress are independent of $n$. This includes the optional phase comparison, whose extra target curvature vanishes at the chosen event.

Use the null frame with metric $`-2\,du\,dv+dx^2+dy^2`$ there. Write

```math
C=F_{xu},\quad D=F_{yu},\quad
X_v=0,\quad X_x=T,\quad X_y=iT,\quad X_u=X_{u,0}+H .
```

The only nonzero gauge curvature components are $C,D$ and their antisymmetric partners. All beams have the same $C,D$ and obey the [local hyperbolicity test](characteristics.md#2-a-sufficient-condition-for-causal-evolution).

The axes can be specified using the common background. The positive eigenspace of the Ricci endomorphism is the transverse plane, since its transverse block is $`2\kappa\sigma I`$ and its longitudinal block is nilpotent. The common curvature annihilator is the line of $`\partial_v`$ because $C,D$ are independent. Take the other future null direction in the longitudinal plane and normalize its vector $N$ so that the transverse covector $`e\mapsto-i\mathrm{tr}_2 F(e,N)`$ has norm one. Here $`\mathrm{tr}_2`$ is the trace in the two-level block. Its dual gives $`\partial_x`$. Choose the other unit transverse axis so $`-i\mathrm{tr}([C,D]^3)=6`$ with $`C=F(\partial_x,N)`$ and $`D=F(\partial_y,N)`$. The [matrix check](check_probe.py) verifies this sign. Thus $`N=\partial_u`$ and the remaining null vector is fixed by their pairing. This is calibration on the unperturbed beam.

## 2. Drive and read the same scalar

In the [composite Einstein action](beam.md#1-the-coupled-model) put

```math
\mathcal O=-\tfrac14\langle F_{\mu\nu},F^{\mu\nu}\rangle,\qquad
\gamma\mathcal O\longmapsto(\gamma+j)\mathcal O .
```

The drive $j$ is a small prescribed scalar for this linear test. The readout is $`\delta\mathcal O`$. Both are internal gauge singlets. The scalar $`\mathcal O`$ vanishes on an open set of the background because the field is null, despite its nonzero gauge stress. Hence its first variation is unchanged by an infinitesimal diffeomorphism, which only adds the Lie derivative of zero. This uses the [Stewart–Walker observation](https://arxiv.org/pdf/1801.02632#page=9).

**Consistency with gravity.** Include the variation of the stress from the changed coefficient. The external contribution to the divergence identity is proportional to $`\mathcal O\,\mathrm d j`$, zero at first order. No uncompensated force remains in the linear Einstein constraints. Finite external driving would require accounting for the source dynamics. Section 6 gives a dynamical alternative at mixed perturbative order.

Take the derivative in drive amplitude first. For an oscillating drive with local phase gradient $`\Lambda k`$ let $`\Lambda`$ tend to infinity with the covector $k$ fixed and timelike. Use

```math
k^\sharp=\partial_u+\eta\partial_x+\xi\partial_y+h\partial_v,\qquad
z=k^2=\eta^2+\xi^2-2h<0 .
```

In particular $`k_v=-1`$. These are driven disturbances away from all characteristic cones. Define $`L_i w=B(w,X_i)`$ as in the [symbol proof](characteristics.md#1-which-waves-are-we-testing). For setting amplitude $w$, the leading curvature variation is $`i\Lambda k\wedge L(w)`$. Hence the leading scalar readout is $`i\Lambda\langle p,w\rangle`$, where

```math
p=L_x^* C+L_y^*D=-P_\perp X_{u,0},\qquad
P_\perp=L_x^*L_x+L_y^*L_y .
```

Indeed $F^{vx}=C$, $F^{vy}=D$ and $`L_v=0`$. Also $`C=-L_x X_u`$, $`D=-L_y X_u`$ and $`P_\perp H=0`$. The leading driven equation is $`-\Lambda^2 P(k)w-i\Lambda p\, j=0`$. Solving yields the real in-phase coefficient

```math
\mathcal R(k)=\frac{\delta\mathcal O}{j}\Big|_{\text{principal}}
=\langle p,P(k)^{-1}p\rangle .
```

The ratio is between local amplitudes. In harmonic gauge the metric wave operator is invertible at this timelike $k$. Its drive is order one from $j$ and from $`\Lambda w`$. Thus the setting response is order $`\Lambda^{-1}`$ and the metric response order $`\Lambda^{-2}`$. First derivatives of the latter in the setting equation and undifferentiated metric changes in the readout cannot enter the displayed coefficient. This is the local forced symbol, separated from free characteristic waves. We make no assertion of reconstructing it from distant boundary data.

## 3. The first setting-dependent term

Let $`\rho=\gamma/\sigma>0`$ and define

```math
U=(I+\rho P_\perp)^{-1},\quad
L=L_u+\eta L_x+\xi L_y,\quad t=LUp,\quad K=LUL^*.
```

Here $`P(k)=\sigma(zU^{-1}-\rho L^*L)`$. The rectangular inverse identity gives the **exact principal transfer** at each $`z<0`$,

```math
\sigma\mathcal R=\frac{A}{z}+\frac{\rho}{z}
\langle t,(zI-\rho K)^{-1}t\rangle,\qquad A=\langle p,Up\rangle .
```

Use three transverse choices $j=1,2,3$ in the order $(1,0),(-1,0),(1,1)$, using $j$ as a row index from here on. The $z$ variable is changed by adjusting $h$. Expand the principal response only after taking its high-frequency limit,

```math
\sigma\mathcal R_j(z)=\frac A z+\frac{\rho B_j}{z^2}
+\frac{\rho^2 C_j(n)}{z^3}+O(z^{-4}),\qquad
B_j=|t_j|^2,\quad C_j=\langle t_j,K_j t_j\rangle .
```

Here $`C_j`$ is a scalar coefficient distinct from the curvature matrix $C$. Write $`D_\rho=(1+\rho)(1+4\rho)`$. Direct evaluation gives

```math
A=\frac{6(8\rho+3)}{D_\rho},\qquad
B_1=B_2=\frac{3(32\rho^2+32\rho+15)}{D_\rho^2},\qquad
B_3=\frac{3(64\rho^2+32\rho+13)}{D_\rho^2}.
```

Thus the response through second order contains **no information** about which point on the sphere was prepared. At third order set $`\bar C_j`$ equal to the mean calculated for the two known reference vectors $`(\pm1,0,0)`$. Then

```math
\begin{pmatrix}C_1-\bar C_1\\ C_2-\bar C_2\\ C_3-\bar C_3\end{pmatrix}
=M_\rho n,\qquad
M_\rho=\frac{1}{(1+\rho)(1+4\rho)^2}
\begin{pmatrix}
m&-7&32\\
m&7&-32\\
m&104\rho+19&-2(100\rho-23)/3
\end{pmatrix},\qquad
m=-14(1+4\rho)/3 .
```

The determinant is $`-60088/[9(1+\rho)^3(1+4\rho)^4]`$. Thus all three signed coordinates are identifiable for every positive ratio. The barred quantities are computed in the known family, so no preparation of physical reference beams is required.

**Proof by exact finite algebra.** Write $`L=L_0+\sum n_i L_{H_i}`$ where $`L_0`$ includes the tilt and the $`H_i`$ are the three coordinate generators. The [script](check_probe.py) works with the actual Gram matrices of both spaces. It checks $`P_\perp(P_\perp-I)(P_\perp-4I)=0`$ and $`L_{H_i}P_\perp=0`$. Hence $U$ has denominator $`D_\rho`$ and numerator of degree at most two. Since $p$ is in the image of $`P_\perp`$, all $`t_j`$ are independent of $n$. In $`C_j`$ put $`s_i=L_{H_i}^* t_j`$, $`s_0=L_0^*t_j`$. Then $`Us_i=s_i`$ for the added directions, so the varying part is

```math
2\sum_i n_i\langle s_i,s_0\rangle+\sum_{i,l}n_i n_l\langle s_i,s_l\rangle .
```

The script verifies that the last Gram matrix is scalar and the linear coefficients are the row displayed above. The quadratic term is therefore constant on the sphere. All tested identities after multiplying by $`D_\rho^2`$ have polynomial degree at most four, so the five exact checks at $`\rho=1,2,3,4,5`$ prove them for every positive $`\rho`$. The [recorded checks](probe_results.txt) also compare direct 36-variable solves with the reduced formula.

**A direction that fails.** With $`\eta=0`$, even all values of $`z,\xi`$ miss the reflection $`(a,b,d)\mapsto(a,-b,-d)`$. The [real isometry](characteristics.md#6-one-direction-misses-a-sign-that-a-second-measurement-recovers) negates the real symmetric 45 addition and preserves the other two generators. It takes $`X_u`$ to the negative reflected tangent, $T$ to $T$, $iT$ to $-iT$ and $p$ to $-p$. Thus $`\mathcal R_{\eta,\xi}(a,b,d)=\mathcal R_{-\eta,\xi}(a,-b,-d)`$. An oriented transverse choice matters. A [different measurement with more channels](axial.md) can use just the axis.

## 4. Finite measurements at principal order

Resonance scans and large-$`|z|`$ limits are unnecessary for identifiability. Put $x=-1/z>0$, let $`g_0>0`$ be a common gain and form

```math
Y_j(x)=z g_0\mathcal R_j(z)
=q\,[A-\rho B_j x+\rho^2 C_j(n)x^2+O(x^3)],\qquad q=g_0/\sigma .
```

Only $q$ and $`\rho`$ enter. A known absolute gain allows both couplings to be inferred. Without it the physical scale of both remains ambiguous. On compact positive ranges of $`q,\rho`$, the expansions including first parameter derivatives are uniform at $x=0$, by the resolvent formula.

**Known $`q,\rho`$.** Use one common sufficiently small $x>0$ and the three tilts. Remove the known constant and linear terms, divide by $`q\rho^2 x^2`$, subtract $`\bar C`$ and apply $`M_\rho^{-1}`$. The resulting map converges in $C^1$ on the sphere to the identity as $`x\downarrow0`$. It is injective for every sufficiently small fixed $x$. Indeed, an error with tangential derivative bounded by $`\delta`$ has Lipschitz constant at most $`\pi\delta/2`$ for chord distance, by using shorter great-circle arcs. Once that is less than one the exact map has a positive lower Lipschitz bound. Invert the **exact** response, since the truncated formula alone has a finite-$`x`$ bias.

Two fixed continuous real readings cannot separate all points of a sphere by the [Borsuk–Ulam theorem](https://www.impan.pl/en/publishing-house/journals-and-series/fundamenta-mathematicae/all/20/0/93008/drei-satze-uber-die-n-dimensionale-euklidische-sphare). Thus three is sharp in this measurement class. A complex measurement giving two independent quadratures would count as two real readings.

**Unknown $`q,\rho`$ in fixed compact positive intervals.** Five scalar values suffice at every sufficiently small fixed $x>0$. Use

```math
Y_1(x),\quad Y_1(2x),\quad Y_1(3x),\quad Y_2(x),\quad Y_3(x).
```

Fit the first three by a quadratic in the argument with coefficients $`\alpha,\beta,\delta`$. Its coefficients are $q A+O(x^3)$, $`-q\rho B_1+O(x^2)`$ and $`q\rho^2 C_1+O(x)`$ respectively, including first parameter derivatives. Therefore $`-\beta/\alpha`$ estimates the strictly increasing function

```math
f(\rho)=\rho B_1/A=\frac{\rho(32\rho^2+32\rho+15)}{2(1+\rho)(1+4\rho)(8\rho+3)} .
```

Its derivative has numerator $`640\rho^4+512\rho^3+244\rho^2+192\rho+45`$ over $`2D_\rho^2(8\rho+3)^2`$. Put $`\hat\rho=f^{-1}(-\beta/\alpha)`$ and $`\hat q=\alpha/A(\hat\rho)`$, both accurate to $O(x^2)$. Extend the compact intervals a little for the inversion. Estimate the last two quadratic coefficients by

```math
\frac{Y_j(x)-\alpha+\hat q\,\hat\rho B_j(\hat\rho)x}{x^2},
\qquad j=2,3 .
```

They are accurate to $O(x)$ since the subtracted intercept has the stronger $O(x^3)$ error. Using all three quadratic estimates in section 3 gives a processed map converging in $C^1$ to $`(n,q,\rho)`$. On the product of the sphere and two intervals the same short-arc argument, combined with straight segments in the intervals, gives injectivity and an inverse Lipschitz bound at each sufficiently small fixed $x$. This proves sufficiency, with no general minimality claim for five.

There is also an exact reconstruction with a larger number of samples and **no compact range assumption**. At each tilt the rational response in $z$ has numerator degree at most 12 and denominator degree at most 13. Two candidates agreeing at 26 distinct negative $z$ values per tilt must coincide by cross multiplication, since the difference numerator has degree at most 25. No negative $z$ is a pole. Their first three coefficients then determine $`q,\rho,n`$ as above. This uses 78 readings in total.

## 5. What the counts leave out

The fixed-sample statements concern ideal local response coefficients. As $x$ decreases the separation in the raw response shrinks like $x^3$. Measurement error, higher derivative corrections and finite carrier frequency may overwhelm it. The order of limits matters. Fix each timelike covector first, isolate the high-frequency coefficient, then compare those coefficients. No uniform wave experiment at arbitrary resolution is assumed.

The result shows that a specific hidden parameter survives in the response of the gauge sector. It gives neither a general reconstruction theorem for the 36 settings nor a proof of quantum information recovery. All couplings, field equations and the particular family were supplied in the model. The sample lower bound is for fixed continuous readings. We have not analyzed adaptive protocols. The finite algebra and representative response solves are checked by code. The perturbation, injectivity and mixed-variation arguments are analytic.

## 6. Can dynamical waves supply the drive?

At the level of mixed variations, yes, with additional fields. Add two independent, canonically normalized, minimally coupled massless scalar probes $`r_1,r_2`$ with zero background. Replace the gauge coefficient by $`\gamma\exp(\lambda r_1r_2/\gamma)`$, where $`\lambda\ne0`$ is known. This is an extra interaction assumption. At first order each probe satisfies the ordinary scalar wave equation because $`\mathcal O=0`$. A pure probe has no first-order metric or setting source.

Vary one incoming probe with amplitude $`\epsilon_1`$ and the other with $`\epsilon_2`$. At the mixed derivative $`\partial_{\epsilon_1}\partial_{\epsilon_2}`$ the canonical kinetic stresses have no cross term, since the fields are distinct. The change in the gauge coefficient is exactly $`\lambda\,\delta r_1\,\delta r_2`$. Thus the mixed metric and setting equations, including the stress from this coefficient, are precisely the driven linear equations of section 2. The separate squared-amplitude gravitational effects are absent from this mixed derivative.

The mixed scalar readout is gauge invariant because its background and both first variations vanish. Every future timelike covector $k$ here can be written as the sum of two future null ones. Take $`k/2\pm e\sqrt{-k^2}/2`$ with $e$ a unit spacelike covector orthogonal to $k$. Local wave phases with these gradients give the desired timelike phase in their product. For real waves the difference phase is spacelike and separate. One may isolate the sum by varying the phases of the incident waves and extracting the bilinear coefficient of their positive-frequency parts. This linear combination removes the difference drive even if it is resonant. Divide out the known product amplitude at the event. This gives the same principal response at the sum phase using two on-shell incident waves. It is a local mixed-order calculation. It does not establish controllability from a distant source or an exact nonlinear scattering experiment.

For the broader use of wave interactions in inverse problems see [Kurylev, Lassas and Uhlmann on active measurements](https://arxiv.org/abs/1405.3386) and their [Einstein–scalar analysis](https://arxiv.org/abs/1405.4503). These references concern different inverse problems. The particular beam, probes and algebraic identities here require their own checks.
