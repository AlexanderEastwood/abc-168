# Angular twists that pass the linear test and fail at second order

Small angular twists can solve **every linearized equation** around the [warped geometries](mass.md). Yet no nonzero finite sum of those modes can be the first derivative of a smooth family of solutions in the scalar-strain Clifford sector. Even allowing unrestricted second-order corrections within this sector does not fix the problem.

This is a linearization instability for a constrained system. For precedent on this distinction see [Brill and Vishveshwara on joint linearization instabilities](https://doi.org/10.1063/1.527049). The result here does not concern unrestricted Einstein evolution. Allowing the two setting strains to separate changes the question.

A [different argument near a simple horizon](horizon.md) treats infinite angular support under additional hypotheses.

## 1. Statement and first-order classification

Fix the positive couplings, cosmological constant and Clifford setting in [setting coordinates](criterion.md). Put $`C=\kappa\sigma`$, $`D=\kappa\gamma/2`$. Use the metric
```math
g_0=-dr^2/f+f dz^2+r^2(dx^2+dy^2),\qquad
f=C+\mu/r-D/r^2+\Lambda r^2/3
```
on an open rectangle in $r,z$ times the full angular torus, with $r>0$ and $`f\ne0`$. Take smooth metric variations satisfying the Einstein and setting equations and $`g^{-1}|_{dx,dy}=p^{-1}I`$ through order two in a parameter $`\epsilon`$. The angular periods are fixed. The radius, Lorentzian block and cross terms may all vary in all four coordinates.

**If the first variation has finite angular Fourier support, it is angularly independent up to an infinitesimal coordinate change along the fibers.** No Fourier cutoff on the second-order term is imposed. This is a statement about the first variation, with no conclusion yet for infinite support or higher-order symmetry breaking.

To prove it, work at each nonzero angular frequency and rotate axes so its character is $e^{ikx}$, $k>0$. This is a coordinate calculation on a lifted patch. It requires no rotational symmetry of the torus lattice or of the target setting. The reduced field equations use the setting through $Q=dx^2+dy^2$ and the two tangential fluxes. Write
```math
g=B_{AB}(dz^A+A_i^A dx^i)(dz^B+A_j^B dx^j)+pQ,\quad (z^1,z^2)=(r,z).
```
At the background $A=0$. A vertical vector field with the same frequency changes the first-order $`A_x^A`$ by $ik$ times its components, so set this shift to zero. The two parities under reversal of the transverse $y$ axis decouple in the linearized equations.

**Even part.** This part has no shifts. Write $b=-dr^2/f+f dz^2$ and let $T$ and $2r^2u$ be the perturbations of $B$ and $p$ with the character suppressed. The angular trace-free Ricci equation gives $`\mathrm{tr}_b T=0`$, since its linear term is the trace-free angular Hessian of $`-\mathrm{tr}_b T/2`$. The setting equation
```math
\partial_i\left[\sqrt{-\det B}(\sigma+\gamma/p)\right]=0
```
then gives $u=0$. The mixed equation now gives $`\mathrm{div}_b T=0`$, and the angular diagonal equation gives $T(V,V)=0$, $`V=\nabla_b r`$. Indeed the linear mixed term is $`ik(\mathrm{div}_b T)_A/2`$, and the variation of $`-r\Box_b r-|dr|^2_b`$ is
```math
r\langle T,\nabla^2_b r\rangle+r(\mathrm{div}_b T)(V)+T(V,V)
```
when the trace vanishes. The first term vanishes by $`\nabla_b^2r=-f'b/2`$. The angular derivative terms in this diagonal equation involve only the trace and $u$. Consequently both diagonal entries of $T$ vanish. The $r$ divergence equation gives $`\partial_z T_{rz}=0`$. At fixed angles such a cross term is a change $`z\mapsto z+\epsilon H(r)`$ with $`fH'=T_{rz}`$. Thus all terms without angular derivatives in the linearized base equation vanish. Its only remaining term is $`-\Delta_{x,y} T/(2r^2)`$ from differentiating $`\Gamma^i_{AB}`$. Hence $`T_{rz}=0`$ as well.

**Odd part.** Only the first-order $`A_y^A`$ remains. The [horizontal Hessian identity](criterion.md#1-the-vertical-shape-operators) gives $`A_y^r=0`$ to first order. Indeed the trace-free vertical shape operators vanish at the background and the mixed horizontal Hessian of $`Z=(\sigma+\gamma/p)^{-1/2}`$ varies by $`-ik A_y^r Z'(r)/2`$. Here $`Z'(r)\ne0`$ and the horizontal fields are $`\partial_i-A_i^A\partial_A`$. The $y$ flux equation is $`\partial_z A_y^z=0`$ to first order. Write the surviving shift as $h(r)e^{ikx}$. The only remaining linear equation is
```math
(f^2h')'+\frac{Kf}{r^2}h=0,\qquad K=k^2 .
```
For example substituting $`f(dz+\epsilon h e^{ikx}dy)^2`$ for $f dz^2$ leaves the setting equation unchanged. In the Einstein residual only the $zy$ component and its transpose have a linear term, half the displayed left side times the character. Every nonzero solution gives a genuine linearized twist, since the horizontal bracket varies by $`-ik h e^{ikx}\partial_z`$.

## 2. The doubled angular frequency

Suppose some nonzero first-order frequency remains in this gauge. Choose one of maximal Euclidean length. Rotate as above. Only its product with itself can contribute to the quadratic forcing at twice that frequency, by equality in the triangle inequality. There is no complex conjugation in that product.

At the doubled frequency set the second-order $x$ shifts to zero by the same coordinate freedom. The forcing is even under reversal of $y$. In this even part the second-order unknowns are unique if they exist, because their difference satisfies the homogeneous even problem just solved. They must be independent of $z$ because their $z$ derivative solves that homogeneous problem. Also the $rz$ entry vanishes by reflection of $z$ about the midpoint of a smaller interval. The forcing is invariant since the first-order mode changes sign. Thus we may compute the required coefficients using
```math
g=-\frac{1+2n e^2}{f}dr^2+ f(1+2b_1 e^2)(dz+e h\,dy)^2
     +r^2(1+2u e^2)Q,\qquad e=\epsilon e^{ikx}.
```
Here $`n,b_1,u`$ depend on $r$. The notation singles out the first-order mode and the even second-order term at twice its frequency. Other modes or parities cannot affect these equations.

Put $`t=n+b_1`$. The flux equation, the difference $xx-yy$, the mixed $rx$ equation, and the $xx$ equation respectively require
```math
\begin{aligned}
t &= \frac{4D}{Cr^2+2D}\,u, \qquad 4K t=\frac{f^2 (h')^2}{2},\\
(fn)' &= f(t'+u')+(f'/2-f/r)t+\frac{f^2 hh'}{4r^2},\\
0 &= (2C+4D/r^2+4K)u+4Kt-2(f+rf')n-2rf n'\\
  &\qquad +rf t'+r(4f+rf')u'+r^2f u''+\frac{fK h^2}{2r^2}.
\end{aligned}
```
These follow by extracting the $e^2$ terms of the metric above with $`\partial_x e=ik e`$. For another way to check the cross terms, write the metric as a three-dimensional block plus $B^2(dz+w)^2$ with signed $`B^2=f(1+2b_1 e^2)`$ and $`w=e h\,dy`$. In the frame orthogonal to $`\partial_z`$, the extra horizontal Ricci term from $w$ is $`-B^2(dw)_{ac}(dw)_b{}^c/2`$, giving the three terms quadratic in $h,h'$ above. The coordinate difference from this projected equation vanishes to the required order by the background and first-order equations. The [independent checks](check_harmonic.py) use direct four-dimensional Ricci differentiation.

## 3. A radial identity that cannot hold

Normalize $C=D=1$ in these equations by replacing $`r,f,h,K,\mu,\Lambda/3`$ respectively by
```math
r\sqrt{C/D},\quad f/C,\quad C h/\sqrt D,\quad K/C,\quad
M=\mu/\sqrt{CD},\quad L=\Lambda D/(3C^2).
```
Use these normalized variables from now on. Define
```math
E=r\partial_r,\quad F=r^2f=-1+Mr+r^2+Lr^4,\quad
J=F^2r^{-2}E h,\quad T=r^2t=\frac{F^2(E h)^2}{8K r^4},
\quad U=r^2u=(2+r^2)T/4 .
```
The linear equation is $(E-3)J+KFh=0$. Eliminating $(fn)'$ from the last equation in section 2 gives $N=r^4 fn$ explicitly. The mixed equation then requires the residual $`\mathcal R`$ below to vanish:
```math
\begin{aligned}
2N={}&[4+(2+4K)r^2]U+[4Kr^2+4F-EF]T\\
&+(EF)(E-2)U+F(E-3)(E-2)U-F(E-2)T-Jh/2+FKh^2/2,\\
\mathcal R={}&(E-4)N-F(E-2)(T+U)-\big((EF)/2-2F\big)T-hJ/4.
\end{aligned}
```

Only $h$ and rational functions enter this identity. Solutions of the linear ordinary differential equation continue analytically along complex paths avoiding $0$ and the finitely many roots of $F$. Consequently the identity continues to a sector near $r=0$. This does not assume that the spacetime or even its second variation extends through any horizon.

There is a convergent solution $`h_5=r^5(1+O(r))`$. In the equation $(E-3)J+KFh=0$ the coefficient of $r^{j-2}$ multiplies the new $r^j$ coefficient of $h$ by $j(j-5)$. For $j>5$ this determines the next coefficient. The finite number of earlier coefficients in each step have multipliers bounded after division by $j(j-5)$, giving a geometric majorant. A second solution is $`h_5\int dr/(f^2 h_5^2)`$, with nonzero constant leading term. After normalizing this constant to one its first terms are $1-Kr^2/6+O(r^3)$, with any logarithm first possible at order five.

If $h$ has nonzero constant leading term, scale it to one. Substitution gives $`\mathcal R=7K/8+o(1)`$, impossible. Otherwise a nonzero solution is proportional to $`h_5`$. With its indicated normalization the recurrence gives
```math
\mathcal R=-\frac{25M}{2K}r^7+
 \frac{25(-57+14K-30M^2)}{16K}r^8+O(r^9).
```
The sole remaining case is $`M=0,\ K=57/14`$. Here
```math
\mathcal R=-\frac{7700L+3657}{114}r^{10}
-\frac{36509900L+13874367}{89376}r^{12}+O(r^{13}).
```
The coefficients cannot both vanish. This eliminates every possible nonzero maximal mode and proves the assertion. The test does not classify the remaining angularly constant first variations.

Run `python3 -I -B metric/check_harmonic.py` for the [Ricci and exact series checks](check_harmonic.py) and [recorded results](harmonic_results.txt).
