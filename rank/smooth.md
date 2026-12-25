# Local rigidity of smooth solutions on a fixed three-torus

[Coordinate normalization](formal.md) · [Residual estimate](residual.md) · [Homogeneous equations](ranks-review.md) · [Algebra checks](smooth.py) · [Output](smooth_results.txt)

**Local theorem, conditional on the [computer-assisted rank theorem](README.md).** Fix a regular positive diagonal Bianchi I solution of the [specified covariant determinant equations](formal.md) on a neighborhood of a compact time interval $I$ times the whole fixed three-torus. Work on the same trivial internal bundle. The reference solution has unit densitized lapse, zero shift and temporal potential, and normalized entries $d_i=E_iX_i/\det X$ which are never all equal. A repeated pair is allowed. Fix a closed interval $I'$ inside the interior of $I$.

There are a finite integer $L$ and $\epsilon>0$ with the following property. Consider a smooth exact solution on the same larger cylinder whose fields $(A,\psi,\varphi)$ in some representative differ by less than $\epsilon$ in $C^L$ from the reference fields. There are smooth choices of time, torus coordinates and internal $\mathrm{SO}(3,\mathbb C)$ frame making **all fields spatially homogeneous** over $I'$ in the new time. The changes are connected to the identity. We impose no boundary frame or fixed slicing. Stay on the positive branch with real nonvanishing multiplier four-form and nonsingular spatial fields.

No parameter family or analyticity is required. The [homogeneous solutions](normal.md) can still vary in time and differ from the reference solution. The [explicit derivative bound](four.md) is extremely conservative. The argument supplies no existence theorem for freely chosen initial data.

**Idea.** Choose a clock, spatial coordinates and an internal frame. The rank calculation then controls every nonconstant spatial mode, with a possible loss of derivatives. The spatial average may itself move away from the background. Move the comparison point to a nearby homogeneous solution before estimating the nonlinear error. This makes the error quadratic in the spatial variation alone.

## 1. Normalize each solution, then test one slice

Use the same time scalar, harmonic coordinates and symmetric electric frame as in the [formal argument](formal.md). These are smooth and close to their background values in any prescribed finite norm when the original solution is sufficiently close in sufficiently many derivatives. For time inversion, work inside a compact subinterval and use the strictly positive background derivative to control the inverse at every spatial point. In the harmonic step replace the exponential Fourier weight by $(1+|k|)^l$ for any sufficiently large integer $l$. This weight is submultiplicative and the same Neumann series converges. Smallness in weighted absolute Fourier norm follows from smallness of $l+4$ spatial derivatives, by integration by parts. Parameter differentiation of the inverse yields control of any prescribed finite number of time derivatives. To see smoothness without assuming smallness at *all* higher orders, translate the coefficients in space by a constant vector and solve in this fixed Banach algebra. Translation acts smoothly on the given smooth coefficients there. The inverse depends smoothly on those coefficients by the convergent series. Uniqueness identifies the solutions with translates of the original gradient, yielding smoothness of all spatial derivatives. The square root and inverse coordinate changes are smooth near the background.

**Temporary chart lemma.** Write $N$ for the densitized lapse. We claim that the spatial data $z=(X,E)$ at **each** normalized slice solve the nonlinear fixed-multiplier equations for the canonical constraints and metric reality through derivative three. The actual normalized lapse, shift and temporal connection need not have their background values. To prove the claim make a temporary further spacetime change equal to the identity on the chosen slice. It preserves the spatial data, because the pullback of a spatial connection or a two-form to the slice is unchanged. At that slice let the old-coordinate velocity of the new time lines be $\alpha\partial_t+\beta$ with $\alpha>0$. The transformed lapse density, shift and temporal connection there are

```math
 N'=\alpha N,\qquad s'=\alpha s+\beta,\qquad A'_0=\alpha A_0+\beta^a A_a
```

before an internal transformation. Indeed the spatial Jacobian on the slice is identity, the four-form coefficient scales by $\alpha$, and contraction of spatial curvature with $\beta$ gives $-[\beta]_\times B$. Choose $\alpha=1/N$, $\beta=-\alpha s$. A gauge rotation equal to identity on the slice has a free time derivative in the complex orthogonal Lie algebra, which cancels the resulting temporal connection.

For $j=1,2$ in succession, use the **current** chart with the chosen slice at $t=0$. Pull back the fields by the map

```math
 (t,y)\longmapsto(t,y)+\frac{t^{j+1}}{(j+1)!}(a(y),b(y)).
```

Evaluation at the displaced point and changes in the spatial Jacobian start at order $j+1$. This statement survives any number of spatial differentiations. Only the velocity correction contributes at order $j$. The changes in the $j$-th time derivatives of $(N,s,A_0)$ are therefore

```math
 (aN,\ as+b,\ aA_0+b^i A_i)\big|_{t=0}=(a,b,b^i A_i)\big|_{t=0}.
```

Choose $a,b$ to cancel the lapse and shift derivatives at this order. For the temporal connection, use the convention $A\mapsto gAg^{-1}-dg\,g^{-1}$ in Lie algebra notation. Taking $g=\exp(t^{j+1}\xi/(j+1)!)$ subtracts $\xi$ from this remaining temporal jet. Neither change modifies lower jets. All maps are smooth with periodic coefficients and are invertible on a neighborhood of the entire slice. See [sample pullback checks](jets.py) with [recorded results](jets_results.txt).

Metric reality holds in the temporary chart throughout a short interval by covariance and branch continuity. The evolution uses the multipliers and their spatial derivatives. Differentiating it twice uses their time derivatives only through order two. Thus the first three time derivatives of the fields, and hence the reality tests, on this slice are exactly those obtained from fixed background multipliers. The normalization conditions are needed only on the slice in this temporary chart.

**The slice operator.** To specify the extension away from the constraints use $B=i\operatorname{curl}X-\operatorname{cof}X$, $J(X)=D\operatorname{cof}(X)$ and the formal time derivation commuting with spatial derivatives

```math
 X'=\operatorname{cof} E,\qquad
 E'=-(i\operatorname{curl}-J(X))\operatorname{cof} B.
```

Take the [canonical rows](ranks-review.md) and orders zero through three of $\operatorname{Im}\operatorname{sym}(-EB^T)$ under this derivation. These are precisely the fixed-multiplier tests. No field equation for off-constraint data is asserted.

Define $F(z)$ to consist of these fixed-multiplier tests, the antisymmetric entries of $E$, the harmonic divergence and the spatial gradient of $\operatorname{Re}\operatorname{tr}(E^{-1}B)$. Use real and imaginary parts where appropriate. For the harmonic function use the real symmetric part of $-EB^T$ off the reality constraint to define the real positive matrix density smoothly. The extra gradient imposes spatial constancy, leaving the homogeneous value free. All normalized slices therefore satisfy $F(z)=0$. This is a translation-invariant smooth differential expression of order at most $r=4$ by the [augmented evolution](effective.md) near the background with algebraic dependence on its arguments.

## 2. A nearby homogeneous center

On constant fields put $P=XX^T$, $m=\det X$ and $q=m E X^{-1}$. At the background the first canonical, reality and first-derivative tests have real rank 19 by the [homogeneous calculation](ranks-review.md). Adding the three complex antisymmetry equations for $E$ gives rank 25. Indeed the previous rows vanish on the six real infinitesimal internal rotations, while the new rows map these rotations invertibly by the positive sums $E_i+E_j$. Here the rank at frequency zero of the doubled system is precisely the real rank before complexification.

There is an 11-dimensional embedded family of homogeneous zeros of $F$. Take real positive definite symmetric $P,q$ with $\det q=(\det P)^2$ near the background and set

```math
 m=\sqrt{\det P},\qquad E=\left(qPq/m^2\right)^{1/2},\qquad X=m q^{-1}E .
```

Then $\det E=m^2$, $\det X=m$, $XX^T=P$ and $mEX^{-1}=q$. The construction has a smooth inverse onto its image given by $P,q$, and the determinant relation is regular. The homogeneous equations preserve real $P,q$ and ensure every reality derivative vanishes. Spatial gradients vanish, and $E$ is symmetric on the tested slice. This family therefore fills the local zero manifold of any selected 25 independent components on constants, by the inverse function theorem. In particular any nearby constant $a$ is within $C|F(a)|$ of a homogeneous zero $h$ on that manifold, by using these 25 components as part of a smooth coordinate chart.

## 3. Uniform estimates at the homogeneous centers

At every such $h$ close enough to the background, the symbol of $DF(h)$ has full column rank at every real $k\ne0$. To see this first reduce the canonical and reality tests by a constant spatial coordinate change with matrix $D=X^T$. Then $X'=D^{-T}X=I$ and $E'=DE/\det D=E q^{-1} E$ is real symmetric positive definite with determinant one. A simultaneous proper rotation diagonalizes it, and anisotropy persists by continuity. The fixed change of time by $\det D$ restores unit densitized lapse. These changes intertwine the field equations by the cofactor and cross product laws, or by factoring $D$ into proper rotations and a positive diagonal scaling as in [the frame argument](rechart.md). The frequency is transformed as a covector. This change applies to the symbol for real frequencies and need not preserve the period lattice. The [rank theorem](README.md) applies to all these positive normalized entries and all nonzero real frequencies, including eigenvectors. It gives rank 26 on the 36 columns of the doubled mode. The canonical and reality tests through order three therefore leave precisely the ten generator columns in the original coordinates as well. The interpretation as internal and spacetime infinitesimal transformations is invariant under these constant changes. The [independence proof](transport.md#independence-at-every-nonzero-real-wave-vector) holds for every nonzero real covector in the diagonal frame and transfers by the invertible field and parameter maps. The extra gauge rows act triangularly on this span. The trace is invariant under internal rotations and its spatial Lie derivative vanishes at a homogeneous center. The harmonic row is invariant under internal rotations since $EB^T$ is unchanged, even before imposing reality. These facts allow us to test normal, spatial and internal variations in that order.

In the original chart the spatial gradient of the trace scalar kills the normal displacement since $k\ne0$ and the background time derivative stays nonzero by continuity. The harmonic symbol then kills the shift by positivity. The antisymmetric part of $E$ kills the remaining internal rotations since $E$ is symmetric positive definite, as seen in an orthonormal eigenbasis. These are the same three symbol tests as in the [normalization proof](formal.md). For the normal transformation one may use the homogeneous canonical evolution through $h$, which is the constant-frame transform of a positive diagonal solution. This evolution need not remain in the symmetric electric gauge at other times.

Shrink to a compact semialgebraic patch of these centers around the reference event. The real and imaginary parts of the doubled symbol have polynomial dependence on $k$ and semialgebraic dependence on the center. In the [semialgebraic estimate](residual.md) minimize over the patch as well as unit directions and unit input vectors, with no projection condition. The same proof gives a uniform finite loss $b\ge0$ on the fixed torus, since its nonzero frequencies are bounded away from zero. Thus on mean-zero fields

```math
 \|w\|_{H^s}\le C\|DF(h)w\|_{H^{s+b}}.
```

The patch can be taken as the explicit image of a closed bounded positive neighborhood in $P,q$ satisfying the determinant equation. Shrink the neighborhood of the average so its corrected center lies inside this patch. For a compact time subinterval take a finite cover, increasing the integer loss if needed.

## 4. Absorbing the nonlinear remainder

Write $a$ for the spatial average of $z$ and $w=z-a$. Fix $s>3/2$ an integer, enlarge $b$ to an integer and let $d=b+r$. In the Fourier Sobolev norms of the fixed torus, derivatives through order $r$ map $H^{s+d}$ boundedly to $H^{s+b}$. The latter is a Banach algebra up to a constant factor by Fourier convolution, using Cauchy--Schwarz to bound the sum of absolute Fourier coefficients. The analytic expressions defining $F$ near the constant background therefore have uniformly bounded first and second derivatives as maps between these spaces on a small ball, by local power series.

Since $DF(a)$ has constant coefficients, its action on $w$ has zero average. Taylor expansion of $F(a+w)=0$ and averaging show

```math
 |F(a)|\le C\|w\|_{H^{s+d}}^2,\qquad
 |a-h|\le C'\|w\|_{H^{s+d}}^2.
```

Here $h$ is the nearby homogeneous center from step 2. Removing the average in the expansion bounds $DF(a)w$ in $H^{s+b}$ by the same quadratic error. Replacing $a$ by $h$ introduces at most $C|a-h|\|w\|_{H^{s+d}}$. Step 3 and Cauchy--Schwarz on the weighted Fourier coefficients give

```math
 \|w\|_{H^s}\le C\|w\|_{H^{s+d}}^2
 \le C\|w\|_{H^s}\|w\|_{H^{s+2d}} .
```

Sufficient smallness in $H^{s+2d}$ forces $w=0$. This holds uniformly throughout the inner time interval. The [finite margin estimate](effective.md) shows that $s=2$ and $L=2b+16$ suffice for integer loss $b$. Only smallness of the normalized spatial fields in the indicated spatial norm is used at this step.

## 5. Recovering the multipliers

The spatial fields and their time derivatives are now homogeneous. The preceding description of constant zeros shows that $X$ is real and $E$ real symmetric positive definite. In the formula $\dot\psi=E^{-1}(\dot B-\dot E\psi)$ the lapse gradient term vanishes identically, since

```math
 i E^{-1}[\nabla N]_\times(\operatorname{cof}E+\operatorname{cof}B\,\psi)=0
```

by $B=E\psi$, symmetry and $\det\psi=-1$. Spatial transport and internal commutators do not affect the homogeneous trace. Thus $\dot\tau=Nc$ pointwise, with $c$ the positive homogeneous [unit densitized lapse rate](normal.md). This forces $N$ to be spatially constant. The only nonconstant source for $\dot K$ is now the Lie derivative along the shift. The divergence of this source is $-K^{ac}\partial_a\partial_c s^b$ by the [harmonic calculation](formal.md). Positivity and periodicity force the shift to be spatially constant. The skew part of $\dot E$ then fixes the internal generator uniquely by the positive sums of eigenvalues of $E$. This makes $A_0$ homogeneous too. The remaining fields follow algebraically.

This argument needs the entire covariant solution on an interval to justify the temporary changes of slicing. It does not justify the same conclusion from approximate residuals, from a low norm alone, on noncompact space or at isotropy.

The [effective estimate](effective.md) uses only the symbol result of section 3. The [clock rate](normal.md) follows from the homogeneous equations independently of the classification. An [independent recurrence](noncommuting.py) checks [three nondiagonal examples](noncommuting_results.txt) in the original coordinates. The scripts check local algebra and examples. The uniformity, inequalities and coordinate arguments are written proofs subject to review.
