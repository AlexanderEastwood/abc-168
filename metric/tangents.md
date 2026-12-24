# Combining local Einstein disturbances

The [crossing test](wavepair.md) asks whether two weak disturbances that occur separately can occur together to first order. For the Einstein member we can do more. Near one event we can preserve both exact one-parameter experiments along their respective axes. This is a local analytic existence result. It gives no rule for generating a spacetime from records.

## 1. Statement and scope

Work with real analytic germs at one event in four dimensions. This means we may shrink to a smaller common neighborhood at any step. Fix an analytic Lorentzian metric $`g_0`$ satisfying

```math
 E(g_0)=0,\qquad E(g)=\mathrm{Ric}(g)-3g .
```

This includes the de Sitter background of the [common waves](commonwave.md). Fix the same coordinates and background identification for all disturbances.

* Given finitely many analytic symmetric tensors $`h_a`$ with $`DE_{g_0}h_a=0`$, there is a jointly analytic family $g(s)$ of exact solutions through $`g_0`$ with $`\partial_{s_a} g(0)=h_a`$. In particular $`s_a=t b_a`$ realizes any linear combination with real coefficients $`b_a`$.
* If instead we start with jointly analytic one-parameter exact families $`g_a(t)`$ through $`g_0`$, we can arrange the stronger identities $`g(t e_a)=g_a(t)`$ for every small $t$. Here $`e_a`$ are the parameter axes.

This concerns linearization stability on an open patch. Compare [Fischer and Marsden on linearization stability](https://www.cds.caltech.edu/~marsden/bib/1973/07-FiMa1973/) and the [compact setting with Killing fields](https://www.numdam.org/item/AIHPA_1980__33_2_147_0.pdf#page=3). The proof leaves boundary values free. It makes no assertion for an entire compact Cauchy surface or data with prescribed support. We use the analytic Cauchy method, closely related to [Dahia and Romero, section II A and the constraint construction](https://arxiv.org/pdf/gr-qc/0109076#page=10). The particular choice of unknowns below works even when the extrinsic curvature vanishes.

## 2. Put the trial metrics in one gauge

Form the trial family

```math
 \widetilde g(s)=g_0+\sum_a s_a h_a
 \quad\text{or}\quad
 \widetilde g(s)=g_0+\sum_a [g_a(s_a)-g_0].
```

It stays Lorentzian on a sufficiently small patch. In the first case $`E(\widetilde g)=O(\|s\|^2)`$. In the second it vanishes on each axis. Choose one analytic hypersurface through the event spacelike for $`g_0`$ and hence for nearby trial metrics. Fix spatial coordinates $x^1,x^2,z=x^3$ on it. The normal geodesics for each trial metric give analytic local maps $`\phi_s`$ from Gaussian coordinates $`(\tau,x)`$ to the original patch. They depend analytically on $s$ by analytic ordinary differential equations, and agree on the initial surface. Then

```math
 \phi_s^*\widetilde g(s)=-d\tau^2+\widetilde q(\tau,x,s),\qquad
 \widetilde K=\tfrac12\partial_\tau\widetilde q .
```

Covariance preserves the same defect order or exact axis property. Keep the maps to undo this gauge change at the end.

## 3. Correct the initial data by solving in one spatial direction

On $`\tau=0`$ we need a positive metric $q$ and a symmetric tensor $K$ satisfying

```math
 R(q)+(\mathrm{tr}_q K)^2-|K|_q^2=6,\qquad
 \nabla^j K_{ij}-\partial_i\mathrm{tr}_q K=0 .
```

The trial data already satisfy these equations through first order, or exactly along each axis, by the normal projections of the Einstein equations. Let $Q^{ij}$ denote the entries of $q^{-1}$. Prescribe all components from the trial data except $`u=q_{11}`$ and $`k=(K_{13},K_{23},K_{11})`$. Solve for $`u_{zz}`$ and $`\partial_z k`$.

The part of scalar curvature with two $z$ derivatives is

```math
 \sum_{i,j}(Q^{3i}Q^{3j}-Q^{33}Q^{ij})\partial_z^2 q_{ij}.
```

It follows by retaining second derivatives in the Christoffel formula for Ricci. Thus the coefficient of $`u_{zz}`$ is $-D$ where $D=Q^{33}Q^{11}-(Q^{13})^2>0$. The normal derivative terms of the momentum equations are $`Q^{3j}\partial_z K_{ij}-\delta_{i3}Q^{jk}\partial_z K_{jk}`$. Their matrix on the chosen unknowns is

```math
 \begin{pmatrix}
 Q^{33}&0&Q^{13}\\
 0&Q^{33}&0\\
 -Q^{13}&-Q^{23}&-Q^{11}
 \end{pmatrix},
 \qquad \det=-Q^{33}D\ne0 .
```

The scalar constraint contains no derivatives of $K$ and the momentum constraints use at most first derivatives of $q$. This gives analytic equations solved for the desired derivatives.

For an explicit first-order Cauchy–Kowalevski system take unknowns $`u,p=u_z,r_A=\partial_Au`$ for $A=1,2$, and $k$. Evolve $`u_z=p`$, $`\partial_z r_A=\partial_A p`$, with $`p_z`$ from scalar curvature and $`k_z`$ from momentum. The remaining second derivatives of $u$ are tangential derivatives of $`p,r_A`$. On $z=0$ use trial values for all unknowns. The differences $`r_A-\partial_Au`$ stay zero. Treat the parameters as extra tangential variables with no parameter derivatives in the equations. Analytic existence and uniqueness give exact constraint data, jointly analytic in $x,s$ and positive in the metric component after shrinking.

At $s=0$ uniqueness recovers the background. On every exact trial axis uniqueness recovers the trial data. For the linearized assertion, differentiate this solved system at zero. The trial first derivatives solve precisely the same linear analytic system with the same traces on $z=0$ since the trial constraint defect is quadratic. Uniqueness gives equality of the first derivatives throughout the patch.

**A small example.** Take spatially constant $q=I$ and $`K=\mathrm{diag}(a,b,c)`$ with $b=1+s$, $c=1+t$. The momentum constraints vanish. The scalar constraint reduces to $ab+bc+ca=3$, giving

```math
 a=\frac{3-bc}{b+c}=1-s-t+\tfrac12(s^2+st+t^2)+O((|s|+|t|)^3).
```

Adding the two exact axis profiles for $a$ and subtracting the common background would miss the mixed term $st/2$. The combined experiment preserves the axes while allowing nonlinear corrections away from them.

## 4. Evolve and return to the original coordinates

With these corrected data solve

```math
 \partial_\tau q=2K,\qquad
 \partial_\tau K=3q-\mathrm{Ric}(q)-(\mathrm{tr}_qK)K+2Kq^{-1}K .
```

These are the spatial equations in Gaussian time. Substitution gives an analytic system solved for the second time derivatives of $q$. Cauchy–Kowalevski gives a jointly analytic metric $`g^*=-d\tau^2+q`$. For $`Z=\mathrm{Ein}(g^*)+3g^*`$ the spatial equations imply $`Z_{ij}=q_{ij}Z_{00}`$. The four constraints give zero initial $`Z_{0\mu}`$. Contracted Bianchi $`\nabla^\nu Z_{\nu\mu}=0`$ is then a homogeneous linear system solved for $`\partial_\tau Z_{0\mu}`$, so these components stay zero. See also the [explicit initial-data example](metricreality.md#3-an-explicit-family-realizing-a-nonzero-reading).

The same uniqueness argument as in the spatial step preserves the trial axes, or all trial first derivatives. Set $`g(s)=(\phi_s^{-1})^*g^*(s)`$. Both the trial and corrected Gaussian metrics undergo this same inverse transformation, so even the coordinate contributions to the first derivatives agree. This proves the statements for the actual metric germs before dividing out coordinate changes. A prescribed analytic displacement of the marked event may likewise be included by pullback.

## 5. Transfer to the chiral fields

Choose orientation, time orientation and a local analytic orthonormal frame depending on the metric, for example by orthogonalizing a fixed frame. Form the chiral Levi-Civita connection. These operations are analytic in the metric and its first derivatives. Around de Sitter the Einstein curvature has $`F=N\Sigma`$ with $N$ near $-I$ and $`\mathrm{tr}N=-3`$. With $X=N^2$ take $`\sqrt X=-N`$. On the normalized square-root branch $P-2I=2N^{-1}$, hence

```math
 d_A[(P-2I)F]=2d_A\Sigma=0,\qquad d_AF=0 .
```

The [metric normalization](metricreality.md#3-an-explicit-family-realizing-a-nonzero-reading) recovers the original real Einstein metric. Thus the exact Einstein families give exact chiral solutions near this background. Conversely, on this nondegenerate branch an exact analytic chiral solution with the prescribed real metric gives

```math
 \Sigma=\tfrac12(P-2I)F,\qquad N=2(P-2I)^{-1},\qquad
 F=N\Sigma,\qquad \mathrm{tr}N=-3.
```

Indeed the [square-root gradient](nullscore.md#4-one-cubic-coefficient-fixes-the-remaining-parameter) makes the wedge matrix of $`\Sigma`$ scalar and fixes that trace. The stationary equation and Bianchi give $`d_A\Sigma=0`$. By the [chiral reconstruction in Krasnov, equations (7)–(10)](https://arxiv.org/pdf/1103.4498#page=2), this determines the compatible chiral spin connection. The curvature has no opposite-chirality block, giving the Einstein condition, with the trace fixing $`\mathrm{Ric}=3g`$ here. We impose reality of the reconstructed metric including its volume, as in the [reality test](metricreality.md). The reconstruction is analytic near de Sitter since all matrices are regular and the local scale and orientation branches are fixed. Thus we can also begin with analytic axes of exact chiral solutions and apply the result to their reconstructed metrics.

If the given waves use other analytic frames, first align the background frames. The remaining internal rotations $`R_a(t,x)`$ are the identity at $t=0$. The ordered product of $`R_a(s_a,x)`$ agrees with each desired rotation on its own axis. Transforming the family by that product restores the specified connection representatives.

This suffices for the wave comparison. General relativity supplies the branch on which we prove compatibility. The argument assumes its equations here and does not derive them from a measurement protocol.

The [finite check](check_tangents.py) verifies the normal derivative coefficients and nonsingularity on positive rational metrics, plus the spatially constant example. See [output](tangents_results.txt). Analytic existence and uniqueness are the ingredients that turn the calculation into a local family.
