# How many light directions suffice when the areas themselves are noisy?

The [feedback theorem](skyfeedback.md) treats the leading area coefficient as one reading. A real estimate of that coefficient has to separate the small tidal effect from changes along the ray. In an ideal parallel-beam model we can account for both errors.

**Thirteen adaptively chosen directions suffice for the optimal uniform accuracy** on a fixed band of nonzero vacuum curvature. If screen curvature has $r$ bounded derivatives, the error rate from absolute area errors $`\eta`$ is
```math
 \boxed{\eta^{r/(r+4)}}.
```
Even recording the entire area curve in every direction cannot improve this rate in general. A separate lower bound in section 4 explains when twelve directions are insufficient under a weaker field assumption. The [vacuum extension](conestrip.md) proves the same obstruction for metrics vacuum on an open neighborhood of the observed cone.

## 1. Observations and hypotheses

At one event of a four-dimensional Ricci-flat metric, use a calibrated unit observer frame. Launch infinitesimal initially parallel beams at unit energy. Along each central ray the observable is $`D(t)=\det J(t)`$, where $t$ is affine length,
```math
 J''=-S(t)J,\qquad J(0)=I,\qquad J'(0)=0
```
in a parallel orthonormal screen. Here $S$ is symmetric and trace-free. Take a fixed interval $[0,L]$ and assume no focal point through $L$. Each reported area ratio can be in error by at most $`\eta`$, with arbitrary dependence between errors. The aim is to recover the [launch polynomial](nullsky.md#2-the-sky-as-a-spinor) $P$ of degree four in the phase distance of the feedback theorem.

Fix $`r\ge1`$ integral. Assume smooth metrics with a common bound on $`\|S\|_{C^r[0,L]}`$ in every direction, and a known band $`0\lt a\le\|P\|\le b`$ with $`a\lt b`$. For the lower examples take bounds admitting the indicated constant profiles in their interior and a common interval sufficiently short to avoid focuses. Constants can depend on these fixed choices. Data along a null cone mean Jacobi data computed along the cone as in [the cone construction](nullsky.md#6-any-four-rays-in-a-one-sided-vacuum), with a smooth ambient metric and vacuum on and inside the local future cone. All directions are labelled.

## 2. A finite upper bound

For small $t$ the deformation matrix $B=J'J^{-1}$ satisfies $B'=-B^2-S$ and $B(0)=0$. A common short interval of bounded $B$ follows directly from the equation and the uniform bound on $S$. Differentiating bounds $B$ through order $r+1$. Thus $B$ has a uniform Taylor expansion through degree $r$ with error $O(t^{r+1})$ and starts with $-tS(0)$. In the [area identity](invisible.md#from-one-area-ratio-to-a-transverse-curvature),
```math
 -\log D(t)=\int_0^t(t-s)\|B(s)\|_F^2\,ds ,
```
the square has a polynomial expansion through degree $r+1$ with remainder $O(s^{r+2})$ because $B(0)=0$. Therefore $`-6\log D(t)/t^4`$ is a polynomial through degree $r-1$ up to $O(t^r)$, with constant term $`|P(u)|^2`$ for the unit direction spinor $u$.

Use the $r$ distances $`h,2h,\ldots,rh`$. Interpolation of this last expression to zero gives intensity error $`O(h^r+\eta/h^4)`$ since all these determinants stay near one and the extrapolation weights are fixed. Choose $h$ proportional to $`\eta^{1/(r+4)}`$. Apply [the stable thirteen-direction experiment](skyfeedback.md#4-a-stable-two-stage-protocol). This requires at most $13r$ area samples. The argument uses only the specified along-ray smoothness.

## 3. Matching lower bound in open vacuum regions

Use [exact plane waves](polarwaves.md#2-how-one-event-can-miss-a-changing-polarization) with
```math
 g=-2\,du\,dv+dx^{\mathsf T}dx+x^{\mathsf T}H(u)x\,du^2,\qquad
 H(u)=\left(\mu+\epsilon h^r f(u/h)\right)\mathrm{diag}(1,-1).
```
Here $`\mu>0`$ is fixed, $`\epsilon`$ is small and fixed, and $f$ is a real smooth compactly supported function with $f(0)=1$, supported for positive arguments in $[0,1)$, and
```math
 \int_0^1 s^j f(s)\,ds=0,\qquad 0\le j\le2 .
```
For example take the third derivative of the product of $s^3/6$ with a smooth cutoff equal to one near zero and supported strictly inside $(-1,1)$. Integrate by parts. The comparison wave has $`\epsilon=0`$. At the origin their launch tensors differ by a positive fractional change $`\epsilon h^r/\mu`$ in amplitude, hence phase distance of order $h^r$. The derivative bounds hold uniformly. Choose the observer so that future rays have $u=ct$ with $`0\le c\le C`$. For $c>0$ the transverse equation in $u$ is $J''=HJ$. The $c=0$ ray has zero screen curvature. It suffices to compare the two area functions on $`0\le u\le CL`$.

Let $`J_0`$ be the parallel solution for constant $`H_0`$ and $`B_0`$ its point-source propagator. With $`\Delta H=H-H_0`$, the first variation is
```math
 V(u)=\int_0^u B_0(u-z)\Delta H(z)J_0(z)\,dz .
```
For $`u\ge h`$, Taylor expansion of the smooth factors in $z$ through degree two and the moment cancellations give $V=O(h^{r+4})$. For $`u\le h`$, $`B_0(u-z)=(u-z)I+O(h^3)`$ and $`J_0(z)=I+O(h^2)`$. Thus $V=O(h^{r+2})$ there, but its trace is $O(h^{r+4})$ since $`\Delta H`$ has zero trace. Multiplying by $`\mathrm{adj}(J_0(u))=I+O(h^2)`$ before taking the trace preserves this improved bound.

The exact difference uses $J$ in place of $`J_0`$ inside the integral. Bounded solutions give $`J-J_0=O(h^{r+2})`$ inside the pulse. Reinserting this estimate gives $`J-J_0-V=O(h^{2r+3})`$ uniformly, including after the pulse. Since $`r\ge1`$, this is $O(h^{r+4})$. The quadratic determinant remainder is at most $O(h^{2r+4})$. Thus all area curves differ by $O(h^{r+4})$ uniformly over distances and directions. Take $h$ a sufficiently small multiple of $`\eta^{1/(r+4)}`$ and give the same answers in both waves. This proves the obstruction, without any restriction on the number of queries.

## 4. A direction obstruction with only the optical trace condition

Here we **weaken the field assumption**. Require a smooth metric with Ricci-flat launch event and $`\mathrm{Ric}(k,k)=0`$ along every generator of its observed future cone. These assumptions make $S$ trace-free throughout, so section 2 still applies. In this class any deterministic rule using at most twelve directions has worst-case error at least a constant times
```math
 \eta^{r/(2r+3)}.
```
For $`r\ge2`$ the exponent is strictly smaller than $r/(r+4)$. Thus **thirteen directions are minimal for the optimal rate in this class** for those $r$. We allow even one query to return a whole noisy curve.

### Realizing the profiles

Let $W(s)$ be a smooth family of algebraic Weyl tensors in a fixed Minkowski frame with metric $`\eta_0`$ and time coordinate $x^0$. Along $x=tk$ with $k^0=1$ prescribe screen curvature $W(t)(X,k,Z,k)$ in a parallel frame. For each $x$ solve on $`0\le s\le1`$
```math
 F_x''=-A_{s,x}F_x,\qquad F_x(0)=0,\quad F_x'(0)=I,\qquad
 \eta_0(A_{s,x}X,Z)=W(sx^0)(X,x,Z,x).
```
Define $`g_x(X,Z)=\eta_0(F_x(1)X,F_x(1)Z)`$. This metric is smooth by smooth dependence and Lorentzian in a common small ball since $`A_{s,x}=O(|x|^2)`$ uniformly for bounded $W$. The identity $`g_x(x,\cdot)=\eta_0(x,\cdot)`$ follows since $`A_{s,x}`$ kills $x$ and has image orthogonal to $x$. These are normal coordinates as in the [constant screen construction](nullsky.md#building-admissible-cone-data). The quadratic metric term is $-W(0)(X,x,Z,x)/3$ by the integral equation. It gives precisely $W(0)$ at the origin. Indeed along each radial geodesic the coefficient of $t^2$ in the inner product of two point-source Jacobi fields each divided by $t$ is $-g(R(X,k)k,Z)/3$ by the Jacobi equation. This works for non-null tangents too, so polarization determines the curvature.

On the null screen at $x=tk$, the map induced by $`tF_{tk}(1)`$ solves the desired point-source equation by changing the time variable from $s$ to $st$. Its Gram matrix is the angular metric. The actual point-source matrix in a parallel frame therefore agrees with it. Their ratio is orthogonal, tends to the identity and has zero derivative by symmetry of both logarithmic derivatives. This is the [orthogonal-factor argument](nullsky.md#why-the-vacuum-solution-realizes-the-whole-matrix) with no conformal adjustment. The prescribed screen curvature is exact. Small fixed radius and bounded $W$ suffice, by the integral equation.

### Two indistinguishable choices

As in [the coefficient obstruction](skyfeedback.md#3-linear-accuracy-requires-extra-directions), answer the first four directions with flat area curves. Choose an interior-norm quartic $P$ vanishing there, and answer the remaining directions by the exact curves of the constant family $`W_P`$ associated to $P$. Choose a unit quartic $v$ real-orthogonal to $iP$ that annihilates all queried intensity derivatives at $P$. Use instead
```math
 W(t)=W_P+\epsilon h^r f(t/h)W_v
```
with the pulse of section 3. The launch separation is $`\epsilon h^r`$. Choose the bounds with room for these constant profiles and the interval sufficiently short, uniformly by compactness.

At each queried ray the two component screen matrices are Frobenius-orthogonal by the derivative condition. In axes diagonalizing the first, the second is off-diagonal if the first is nonzero. Then both unperturbed propagators are diagonal and the first variation of $J$ is off-diagonal. At zero the propagators are scalar and the variation has trace zero. Thus in either case the first variation of the determinant is **identically zero**.

The estimates in section 3 apply to these symmetric matrix pulses since the cancellation uses only the scalar moments. The first variation of $J$ is $O(h^{r+2})$ uniformly and the nonlinear remainder is $O(h^{2r+3})$. Thus determinants change by at most $O(h^{2r+3})$ throughout. Choosing $h$ a sufficiently small multiple of $`\eta^{1/(2r+3)}`$ gives the same allowed replies for both metrics. This proves the obstruction.

This last argument makes no assertion of full vacuum on a common fixed neighborhood. The [extension](conestrip.md) holds the affine length fixed and allows the open neighborhood to vary. The [characteristic theorem](nullsky.md#6-any-four-rays-in-a-one-sided-vacuum) is local. Its separate application to each narrowing pulse would not alone establish a uniform vacuum radius. Section 3 needs no such theorem because the plane waves are explicit on an open slab.

Run **python3 -I -B metric/check_rawarea.py** for [algebra checks](check_rawarea.py) and [results](rawarea_results.txt). The rate estimates rest on the proof. No experimental or priority claim is made.
