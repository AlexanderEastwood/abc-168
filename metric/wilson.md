# Reading a hidden motion with closed paths

The [two null-wave solutions](silent.md) can carry an arbitrary smooth function $`\alpha(u)`$ without changing the gravitational field or any of the scalar polynomial contractions studied there. **The traces of finite closed transports in just the two-level band recover the whole signed function.** This works on an arbitrarily small open coordinate patch, with a known orientation and labelled paths.

The cost of precision depends on which paths are allowed. Suppose every reported normalized trace has absolute error at most $`\varepsilon`$, and $`\alpha`$ and its first derivative have fixed positive upper bounds. The best possible worst-case pointwise error, up to fixed factors for small $`\varepsilon`$, is

| Allowed variation of each queried path | Error scale |
|---|---|
| All coordinates bounded in total variation | $`\varepsilon^{1/3}`$ |
| Only $u$ bounded in total variation, with arbitrary angular travel | $`\varepsilon^{1/2}`$ |
| Two forward timelike paths, unrestricted $v$ range | $`\varepsilon^{1/3}`$ |
| Two forward timelike paths in a compact chart with bounded angular energy | $`\varepsilon^{2/7}`$ |

The budgets are fixed and positive. The preparation including $w$ and the chosen angles is known. The metric is independent of $`\alpha`$, so admissible paths are the same for the compared inputs. Use a compact interval inside the patch. The last two rows compare transports on two arms with common endpoints. The unrestricted case uses the extension to all real $v$. These are local statements with constants depending on the preparation, budgets and a priori bounds. The second row allows many windings **before** a trace is measured. The noise bound is on the final scalar for each path. Errors accumulated during transport, costs of preparing paths and statistical noise models could change the conclusion.

A Wilson loop here is a mathematical closed path and may run backward in the coordinate $u$. The data could be assembled from known parallel transports. No closed future-directed trajectory is required. Einstein dynamics are an input in the two solutions. All identifiability results below refer to these particular families.

## 1. The two connections

Write $i,j,k$ for quaternion units, with $k=ij$. Unit quaternions act on the imaginary three-space by conjugation. For pure imaginary vectors $a,b$,

```math
ab=-a\cdot b+a\times b .
```

Use the [Hopf convention](winding.md#2-which-part-of-the-curvature-does-gravity-see). In a positive tangent frame, a tangent vector is represented by a quaternion $X$ and its connection term is $`A_3 X-X A_2`$. The fixed spectator in the second band is understood throughout. This rule follows by differentiating the transformation of the lower off-diagonal block. The block connection gives the round Levi-Civita connection because it is metric and the horizontal Maurer–Cartan equation has zero torsion. Thus we can solve for the two imaginary quaternion potentials directly from the tangent frame. Use local spin lifts on a contractible patch. Transport solves $`U'=-A(\dot c)U`$ and the normalized coarse trace is $`\tfrac12\mathrm{tr}(U)=\mathrm{Re} U`$.

**Rank two.** Write $`\theta`$ for the logarithmic angle of the first solution. Use the positive tangent frame $(P,E,F,N)$ with $`P=-\sin\theta A+\cos\theta B`$, identified in order with $1,i,j,k$. It is parallel in $`\theta`$. In the $u$ direction the frame rotates by

```math
-w\sin\theta\,J_{12}+w\cos\theta\,J_{13}+\alpha J_{24},
```

where $`J_{rs}`$ sends basis vector $r$ to $s$ and $s$ to minus $r$. For example $`J_{24}X=(Xj-jX)/2`$. Hence

```math
A_2=\tfrac12[w\sin\theta\,i-(w\cos\theta+\alpha)j]du,\quad
A_3=\tfrac12[-w\sin\theta\,i+(w\cos\theta-\alpha)j]du .
```

Set $I=j$, $J=-i$, $K=IJ$. For coarse transport at fixed $`\theta`$ this is

```math
U'=b_\theta U/2,\qquad
b_\theta=\alpha I+w(\cos\theta\,I+\sin\theta\,J).
```

**Rank three.** Use the positive tangent frame $`(\Phi_\theta,-\sin\phi B+\cos\phi C,D,E)`$. It is parallel in $`\theta`$ and rotates by $`-w\sin\theta\,J_{13}+\alpha J_{34}`$ in $u$, and by $`\cos\theta\,J_{12}`$ in $`\phi`$. Thus

```math
A_2=\tfrac12(\alpha i+w\sin\theta\,j)du-\tfrac12\cos\theta\,i\,d\phi,\quad
A_3=\tfrac12(\alpha i-w\sin\theta\,j)du+\tfrac12\cos\theta\,i\,d\phi .
```

Here set $I=-i$, $J=-j$, $K=IJ$. At fixed angles, coarse transport satisfies

```math
U'=(\alpha I+\delta J)U/2,\qquad \delta=w\sin\theta>0 .
```

## 2. What can be read from traces alone?

All products below use loops at one base point. Order the concatenated paths so the rightmost quaternion acts first. Under a change of base frame all quaternions are conjugated together.

Choose two reference loops with transports $`A=a_0+a`$, $`B=b_0+b`$ and nonparallel imaginary parts. Their traces and the trace of $AB$ determine $`a_0,b_0,|a|,|b|,a\cdot b`$. For any unknown loop $Z=r+z$ use four normalized traces

```math
\mathrm{Re} Z,\qquad \mathrm{Re}(AZ),\qquad
\mathrm{Re}(BZ),\qquad \mathrm{Re}(ABZ).
```

The first three give $`r,a\cdot z,b\cdot z`$. The last gives $`(a\times b)\cdot z`$ because the imaginary part of $AB$ is $`a_0 b+b_0 a+a\times b`$. Thus every $Z$ is recovered in the same oriented orthonormal basis constructed from $a,b$. The only common ambiguity is rotation. This reconstruction is smooth with bounded error amplification when $`|a\times b|`$ has a positive lower bound. Indeed align $a$ along the first axis and $b$ in the first two axes with positive second component, then solve the triangular equations. The same formulas apply to sufficiently small errors in the reference traces.

## 3. Rank two from rectangles

Choose three different angles $`\theta_0,\theta_1,\theta_2`$ in a small interval of length less than $`2\pi`$. At a fixed base time $s$ let $`U_l(t)`$ transport from $s$ to $t$ at angle $`\theta_l`$. The $`\theta`$ edges have identity transport. Use the two families of rectangles

```math
Z_l(t)=U_0(t)^{-1}U_l(t),\quad
d_l=b_{\theta_l}-b_{\theta_0},\qquad l=1,2.
```

The two $`d_l`$ are known constant independent vectors in the $I,J$ plane, since a line cannot intersect a circle at three distinct points. Define $`O(t)X=U_0(t)^{-1}XU_0(t)`$. Direct differentiation gives

```math
g_l=Z_l'Z_l^{-1}=O(t)d_l/2,\qquad
(OX)'=O(X\times b_{\theta_0})
```

for constant $X$. Two reference rectangles $`Z_1(s+\tau),Z_2(s+\tau)`$ work for every sufficiently small fixed $`\tau>0`$. Their imaginary parts are $`\tau d_l/2+O(\tau^2)`$, uniformly under the stated bounds. In particular the cross product has a positive lower bound for fixed small $`\tau`$.

From the two $`g_l`$ recover $OI,OJ$ by a known linear system. Set $`OK=OI\times OJ`$. This yields an exact formula throughout the time interval,

```math
\boxed{\alpha=-(OJ)'\cdot OK-w\cos\theta_0.}
```

A common unknown rotation of the recovered axes drops out. The angle differences and reference rectangles are fixed. Only the time endpoint of the two families varies.

## 4. Rank three from spatial loops

At fixed $u$ a spatial rectangle in $`\theta,\phi`$ has coarse transport

```math
S=\exp(I\beta),\qquad \beta=-\tfrac12\oint\cos\theta\,d\phi .
```

Choose any small fixed rectangle with $`\sin\beta\ne0`$. Such rectangles exist because $`\sin\theta>0`$ on the patch. Carry the rectangle to time $t$ by a connector from $s$ at fixed angular base point, then return on the reversed connector. Its based transport is

```math
Z(t)=U(t)^{-1}SU(t)=\cos\beta+n(t)\sin\beta,\qquad n=OI ,
```

where $O(t)X=U(t)^{-1}XU(t)$. We have

```math
n'=\delta OK,\qquad n''=\delta\alpha OJ-\delta^2 n,
\qquad
\boxed{\alpha=-\det(n,n',n'')/\delta^2.}
```

Use $Z(s)$ and $`Z(s+\tau)`$ as references. Their imaginary cross product has magnitude $`(\sin^2\beta)(\delta\tau+O(\tau^2))`$, uniformly positive for fixed sufficiently small $`\tau`$. Thus the traces determine $n$ in one common orientation and the displayed formula recovers both signs of $`\alpha`$.

## 5. Error bounds from a finite set of paths

All coordinates here are the displayed calibrated chart coordinates. The two solutions are considered on fixed compact subpatches with interior room for the paths. The bounds are pointwise at an interior $`u_*`$ and uniform on smaller compact intervals by using local base times. The angles, rectangles and reference time separation can be chosen small enough for any fixed positive budget. Constants may become large.

Both reconstructions use curves $Z$ with uniformly bounded first three derivatives given bounds on $`|\alpha|,|\alpha'|`$. In rank two, $`Z_l'=g_l Z_l`$ and $`g_l=Od_l/2`$ has two bounded derivatives. In rank three this follows from the formula for $n''$. The reference measurements are held fixed across the estimation stencil.

**Bounded total coordinate variation.** Reconstruct each curve at $`u_*-h,u_*,u_*+h`$. Central first and second differences introduce errors $`O(h^2+\varepsilon/h)`$ and $`O(h+\varepsilon/h^2)`$ respectively. Rank two uses $`g_l'=Z_l''Z_l^{-1}-g_l^2`$, and rank three uses the displayed determinant. All operations have fixed bounded amplification near the true values. Taking $`h=\varepsilon^{1/3}`$ gives error $`O(\varepsilon^{1/3})`$ using finitely many traces. The lengths of these paths stay bounded even as $h$ goes to zero.

**Bounded $u$ travel alone.** For either curve use $g=Z' Z^{-1}$. Fix $t$ near $`u_*`$ and set

```math
P=Z(t+h)Z(t-h)^{-1},\qquad
\log P=2h g(t)+O(h^3).
```

Taylor expansion gives $P=1+2h g(t)+2h^2g(t)^2+O(h^3)$, proving the formula near the identity. Choose $`m=\lfloor c/h\rfloor`$ for small fixed $c>0$ so $`m\log P`$ stays strictly inside the principal quaternion logarithm ball of radius $`\pi`$, for example within $`\pi/2`$. Query the four traces for $P^m$ in section 2. Normalize the reconstructed quaternion to unit norm if necessary. Then $`\log(P^m)/(2mh)`$ estimates $g(t)$ with error $`O(h^2+\varepsilon)`$, since $mh$ stays bounded away from zero. Use these estimates at $`u_*`$ and $`u_*\pm h`$ to obtain $`g'(u_*)`$ to $`O(h+\varepsilon/h)`$.

The repeated loop can be realized with only bounded total $u$ travel. Cancel the common connector before repeating. In rank two $P$ is the short rectangle from $t-h$ to $t+h$ conjugated by $`U_0(t-h)`$, with inverse on the left. In rank three it is the product of a transported spatial loop and its inverse at the earlier time, conjugated by $U(t-h)$. Thus only one long connector and its reverse are needed, and the repeated part costs $4mh$ in $u$ variation. Angular travel can grow as $1/h$.

Rank two now uses $`g_l,g_l'`$ directly. Rank three uses $Z'=g Z$, $Z''=(g'+g^2)Z$ and one additional ordinary measurement of $`Z(u_*)`$. Taking $`h=\sqrt\varepsilon`$ gives error $`O(\sqrt\varepsilon)`$.

## 6. Matching lower bounds

Let $f$ be a fixed smooth bump on $(-1,1)$ with $`f'(0)\ne0`$. Compare zero motion parameter to

```math
\eta_h(u)=h^2 f((u-u_*)/h),\qquad \alpha_h=\eta_h'.
```

By rescaling $f$ these functions meet any fixed positive upper bounds on $`|\alpha|,|\alpha'|`$ for small $h$. The two values at $`u_*`$ differ by $`h|f'(0)|`$.

In each active block the transport generator along $du$ contains $`\alpha_h I/2`$. Factor out the gauge rotation $`\exp(\eta_h I/2)`$ on the left, which preserves all closed traces. The angular generators commute with $I$. Compared with the zero case, the remaining generator differs only by $`B_h(u,\theta)du`$ where

```math
|B_h|+|\partial_\theta B_h|=O(h^2),\qquad
B_h=0\quad\text{for } |u-u_*|\ge h.
```

Indeed only a bounded term in the transverse imaginary direction and its bounded angular derivative have been rotated by $O(h^2)$. Unitary transport and the variation-of-constants formula bound every trace change by $O(h^2)$ when total $u$ travel is bounded.

For loops with bounded variation in **all** coordinates, take the primitive $`G_h(u,\theta)=\int_{-\infty}^u B_h(r,\theta)dr`$, using zero extension of the perturbation. Both $`G_h`$ and $`\partial_\theta G_h`$ are $O(h^3)$. Along a piecewise smooth path with parameter $r$,

```math
B_h\dot u=\tfrac{d}{dr}G_h-(\partial_\theta G_h)\dot\theta .
```

The exact transport difference is the integral of this expression between a final-segment transport and an initial-segment transport for the two connections. Integrate the total derivative by parts. Both transport factors have norm one and bounded total variation because the generators are uniformly bounded and the total coordinate variation is bounded. The endpoint terms, derivative terms and angular term are therefore all $O(h^3)$, regardless of the number of reversals.

Choose $h$ proportional to $`\varepsilon^{1/2}`$ for the first bound or $`\varepsilon^{1/3}`$ for the second, with a sufficiently small constant. Every allowed trace, even in both blocks, differs by at most $`2\varepsilon`$. An adversary can answer with the midpoint for each query, including adaptive ones. Hence every estimator incurs at least half the pointwise separation for one of the two inputs. These bounds match section 5.

Finally, a fixed finite list of exact real traces cannot determine an unrestricted smooth function on an interval. For $N$ traces take $N+1$ disjoint smooth bumps and vary their coefficients on a small $N$-sphere respecting the bounds. The trace list is continuous by the transport equation. The [Borsuk–Ulam theorem](https://doi.org/10.4064/fm-20-1-177-190) gives opposite coefficients with identical readings. Exact reconstruction above uses functions of an endpoint, while approximation at a desired accuracy needs only finitely many paths.

## 7. Two forward paths

The cube-root result has a causal implementation as an ideal comparison of transports. Assume the displayed metrics and fields are used on their extension to all real $v$. Allow two piecewise smooth **future timelike** arms with shared endpoints. Measure the normalized trace of one endpoint transport relative to the other. There is no bound here on displacement in $v$ or angular speed. Orient time so future timelike vectors have increasing $u$.

First use ideal arms with instantaneous angular moves. Let $U(t)$ be the transport on a fixed angular baseline from the initial event to coordinate $u=t$. Changing the baseline on one interval $[a,b]$ to a segment with transport $V$ joining the same angular endpoints contributes the based factor

```math
D=U(b)^{-1} V U(a).
```

A spatial detour at a single time has this formula with $a=b$. For disjoint excursions in chronological order $`D_1,D_2,\ldots`$, the relative final transport is their product $`\cdots D_2 D_1`$, by cancelling baseline segments.

In rank two take the baseline at $`\theta_0`$. Use two disjoint short reference intervals early in the experiment, first at $`\theta_1`$, then at $`\theta_2`$, rejoining the baseline at the end of each. The factors $A,B$ have nonparallel imaginary parts. For consecutive intervals of duration $`\tau`$, at the start of the baseline they have imaginary parts $`\tau d_1/2+O(\tau^2)`$ and $`\tau d_2/2+O(\tau^2)`$. For later measurements choose a fixed start after the references and make an excursion to $`\theta_l`$ until time $t$. Its factor $Z$ is the rectangle of section 3 conjugated by a fixed baseline transport. In rank three, use two early spatial rectangles for $A,B$ and a third at the measurement time for $Z$ as in section 4.

Use optional combinations of excursions on one arm and the unchanged baseline on the other. This gives the reference traces of $A,B,BA$ and the moving traces of $Z,ZA,ZB,ZBA$. Cyclicity gives the reconstruction of section 2 with $A,B$ interchanged. No simultaneous noncommuting measurements are assumed. The preparation is reproducible.

To make the arms timelike, round each instantaneous angular section into an increasing-$`u`$ section of width $`\lambda`$. Allocate disjoint sections and shorten adjacent baseline or fixed-angle intervals by $`O(\lambda)`$. Angular transport is unchanged by reparametrization. The extra bounded $du$ generator perturbs the result by $`O(\lambda)`$ by unitarity. On the rank-two paths fix $y$ and use $`x=\exp(\theta/k)`$, where $k$ is the logarithmic scale parameter of that solution. On either solution, choose a common derivative $dv/du$ on both arms larger than

```math
C\big(1+|\dot q_1|^2+|\dot q_2|^2\big),
```

where $`q_i`$ denotes the angular coordinates of arm $i$ and dots denote $u$ derivatives. A sufficiently large fixed $C$ works on the compact angular patch, directly by the two line elements. In rank three the extra $-K v^2 du^2$ term only helps. Both arms now have the same endpoints and are future timelike. The connections are independent of $v$ and have no $dv$ component. The required $v$ displacement can be $`O(1/\lambda)`$.

Exact causal data determine the ideal traces by a limit. For error bound $`\varepsilon`$ take $`\lambda`$ proportional to $`\varepsilon`$, retaining the cube-root upper bound. The lower bound follows from the bump in section 6. After the gauge change, each monotone arm crosses the support at most once, so its perturbation is $O(h^2)$ integrated over at most $2h$ in $u$. The relative trace changes by $O(h^3)$ even with unbounded angular travel. Thus the cube-root rate is sharp for these causal comparisons. This argument does not establish the same result with bounded displacement in $v$, actual interferometer dynamics, or quantum path amplitudes.

## 8. Forward comparisons with bounded travel

On a fixed compact chart a different sharp exponent applies. Impose a positive fixed bound on the angular cost per arm,

```math
\int |\dot q|^2\,du \le E_0 ,
```

with the coordinates of section 7. Use smooth or piecewise smooth future timelike arms. The sharp worst-case pointwise error is then **of order $`\varepsilon^{2/7}`$**. This rate also applies when the only extra restriction in section 7 is to keep $v$ in a fixed finite interval with nonempty interior containing the experiment.

Indeed, on a compact angular and $v$ patch the timelike condition gives

```math
c_0 |\dot q|^2 \le 2\dot v+C_0
```

for fixed $`c_0>0,C_0<\infty`$. In rank two divide the metric by $x^{2/3}$ and use $`x=\exp(\theta/k)`$. In rank three use $`\sin\theta`$ bounded away from zero and bounded $v$. Integrating gives the cost bound on any fixed compact time interval. Conversely, by the common-$`v`$ construction of section 7, all pairs with sufficiently small time duration and sufficiently small total angular cost fit any prescribed positive $v$ budget, starting in its interior. The constants in the estimator are allowed to depend on that budget.

### Two axes from short smooth excursions

Choose an interior angular baseline. The following two cases have a common description. Write $L,P$ for orthogonal imaginary unit vectors and $d>0$ for a speed. Relative to the baseline, an angular perturbation with control angle $a$ changes the generator by

```math
\frac d2\big[(\cos a-1)L+\sin a\,P\big].
```

* In rank two take $`a=\theta-\theta_0`$, $d=w$, $`L=\cos\theta_0 I+\sin\theta_0 J`$, $`P=-\sin\theta_0 I+\cos\theta_0 J`$. Choose $`\cos\theta_0\ne0`$.
* In rank three choose $`\cos\theta\ne0`$ and fix $`\theta`$ and vary $`\phi`$. Write the transport as $`\exp(-Ia/2)\widetilde U`$ with $`a=\cos\theta(\phi-\phi_0)`$. This exactly removes the angular generator and rotates $J$ into $`\cos a\,J+\sin a\,K`$. The extra factor is identity at both ends of each excursion. Use $`d=\delta`$, $L=J$, $P=K$.

Let $O$ be conjugation by the inverse baseline transport as before. In its moving frame the relative equation on the excursion is $Z'=W Z$, starting at identity, where

```math
W=\frac d2\big[(\cos a-1)OL+\sin a\,OP\big] .
```

Outside the excursion relative transport stays constant in this frame. Consecutive excursions therefore compose exactly as in section 7. Use two early, fixed, disjoint reference excursions. For example, choose duration $`2h_0`$ each, one positive and one negative as specified below, with fixed small $`h_0`$. Their imaginary parts have leading terms in the same $OP$ axis of opposite signs and order $`h_0^{3/2}`$, plus terms along $OL$ of the same sign and order $`h_0^2`$. Their centers are only $`O(h_0)`$ apart. The resulting cross product has a nonzero leading term of order $`h_0^{7/2}`$, uniformly for bounded $`\alpha,\alpha'`$. This gives stable calibration at fixed $`h_0`$.

Take a fixed even nonnegative smooth bump $f$ supported in $(-1,1)$ with positive integral. At center $t$ compare the two excursions

```math
a_\pm(u)=\pm c\sqrt h\, f((u-t)/h).
```

Their angular costs are $`c^2\int(f')^2`$ in rank two and that quantity divided by $`\cos^2\theta`$ in rank three. Choose $c>0$ small enough to include both reference excursions and one test excursion within the prescribed cost. Shrink the time patch and $`h_0`$ as needed. The moving excursions can be made arbitrarily short with that same $c$.

Write $`Z_\pm`$ for the resulting relative factors recovered by chronological traces, and set

```math
s_h=\tfrac d2\int\sin a_+(u)\,du,\quad
l_h=\tfrac d2\int(\cos a_+(u)-1)\,du .
```

These are known, of orders $h^{3/2}$ and $h^2$ respectively, with nonzero leading coefficients. For exact values,

```math
\frac{\mathrm{Im}(Z_+-Z_-)}{2s_h}=OP(t)+O(h^2),\qquad
\frac{\mathrm{Im}(Z_++Z_-)}{2l_h}=OL(t)+O(h).
```

For the first integrals of $W$ this follows from the even weights, since the axes have bounded second derivatives. The sum of the higher ordered integrals is $O(h^3)$ by $`\int|W|=O(h^{3/2})`$. In the difference, the quadratic term only keeps products with one sine and one cosine difference. Its size is $O(h^{7/2})$, and terms of order three and higher are $O(h^{9/2})$. These estimates also justify the reference cross product above. An alternative view is to expand each reference vector as $`\pm s_{h_0} OP(t_0)+l_{h_0} OL(t_0)+O(h_0^{5/2})`$ at one common time $`t_0`$.

Use $`h=\varepsilon^{2/7}`$. Trace errors add $`O(\varepsilon/h^{3/2})=O(h^2)`$ to $OP$ and $`O(\varepsilon/h^2)=O(h^{3/2})`$ to $OL$. A centered difference of $OP$ at $`t=u_*\pm h`$ now gives $`(OP)'(u_*)`$ to $O(h)$ by bounded second derivatives. Use the central values of the axes at $`u_*`$. From $`(OX)'=O(X\times b)`$ for the baseline generator $b/2$, the signed reconstructions are

```math
\alpha=\frac{-(OP)'\cdot(OL\times OP)-w}{\cos\theta_0}
\quad\text{in rank two},\qquad
\alpha=(OP)'\cdot OL
\quad\text{in rank three}.
```

This proves the stated upper bound. Each comparison uses a new pair of arms carrying at most the two references and one moving excursion. The construction does not take any limit of infinite $v$ displacement.

### Why no bounded-cost comparison improves the exponent

Use the bump pair of section 6, choosing the smooth bump defining $`\eta_h`$ to have **zero integral** and nonzero derivative at zero, for instance an odd bump linear near zero. After the first gauge rotation the residual generator has the expansion

```math
B_h(u,\theta)\,du=\eta_h(u)C(\theta)\,du+O(h^4)\,du
```

on the support, and vanishes elsewhere. Here $C$ and its angular derivatives are bounded. Perform a second change of frame by factoring out $`\exp G_h`$ on the left with

```math
G_h(u,\theta)=C(\theta)\int_{-\infty}^u\eta_h(s)\,ds.
```

The primitive is supported in the same interval of length $2h$ by the zero integral. Both $`G_h`$ and its angular derivative are $O(h^3)$. In the $u$ direction the derivative of this exponential cancels the leading perturbation, since $`G_h`$ commutes with its $u$ derivative. Conjugating the bounded baseline coefficients changes them by $O(h^3)$, and the angular derivative of the exponential also contributes $O(h^3)$. Thus every remaining generator difference is $O(h^3)$ and supported in that interval. The two frame changes preserve the relative trace exactly, even if either endpoint is **inside** the support, since the arms share both endpoints.

The $u$ travel within the interval is at most $2h$ and angular travel is at most $`\sqrt{2h E_0}`$ by Cauchy–Schwarz. Unitarity bounds the trace change by $O(h^{7/2})$ for every comparison in either block. The indistinguishability argument of section 6 with $h$ proportional to $`\varepsilon^{2/7}`$ gives the matching lower bound.

The [statistical analysis](precision.md) extends the sharp exponent to other smoothness and speed bounds, then determines the cost of noise in individual quantum measurements.

## 9. Reproduction

Run `python3 -I -B metric/check_wilson.py`. The [script](check_wilson.py) verifies the spin conventions, trace reconstruction, finite differences, coherent repetition and the bounded-travel estimates on representative examples. See the [recorded output](wilson_results.txt). The uniform bounds are the analytical arguments above.
