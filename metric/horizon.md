# Infinite angular support across a simple horizon

The [doubled harmonic obstruction](harmonic.md) assumes finite first-order angular support. Here we can remove that assumption if the first variation has zero angular average and is regular at a simple horizon. We also give a separate corollary for formal expansions.

To drop smoothness at the endpoint see the [singular endpoint argument](singular.md), the [test for finite longitudinal spectra](mean.md) and [all smooth periodic variations](periodic.md).

## 1. The horizon theorem

Use the same assumptions on the setting, couplings, torus and field equations through order two as in [the finite test](harmonic.md#1-statement-and-first-order-classification). Suppose $`f(r_0)=0`$ and $`a=f'(r_0)\ne0`$ with $`r_0>0`$. Work in the regular chart $`2dr\,dZ+f\,dZ^2+r^2Q`$ around the horizon. Require smooth variations in that chart. **If the first variation has zero angular average, it is a pure coordinate change along the setting fibers.** The second variation may have arbitrary angular support and nonzero average. No analyticity is required.

For $`\Lambda\ge0`$ every background here has exactly one such positive zero. The polynomial $`r^2 f=\Lambda r^4/3+Cr^2+\mu r-D`$ is strictly convex, is negative at zero and tends to positive infinity. Its derivative at the crossing is strictly positive by comparison with the secant from zero. Smoothness of a perturbation there remains an additional condition.

On the side $`f\ne0`$ use $`z=Z+\int dr/f`$. In the first variation remove the longitudinal angular shifts by a vertical vector field. This is the flat torus projection obtained by applying the inverse angular Laplacian on zero-mean functions to the divergence of the shifts. The projection commutes with the base coordinate change and is smooth in the regular chart. The [linear classification](harmonic.md#1-statement-and-first-order-classification) applies separately at every frequency. Thus the remaining first variation is obtained by substituting
```math
dz\ \mapsto\ dz+\epsilon w_i(r,x,y)dx^i,\qquad
\partial_i w_i=0,\qquad
(f^2 w')'=f\Delta w/r^2.
```
The one-form $w$ has zero angular mean. It extends smoothly to $`r_0`$, since its coefficients are the surviving shifts along $`\partial_z=\partial_Z`$, with zero radial shift. The prime denotes $`\partial_r`$. Put $`B=\partial_x w_y-\partial_y w_x`$. Dividing the equation by $f$ on the regular side and taking the limit gives
```math
w'(r_0)=\frac{(-B_y,B_x)}{2a r_0^2}
```
where the right side is evaluated at the horizon.

## 2. The quadratic constraint at the horizon

At each nonzero output frequency choose rotated axes with character $e^{ikx}$, $k>0$, and write $K=k^2$. Brackets $`[\,\cdot\,]`$ denote this Fourier coefficient of the full product. Use the same second-order longitudinal gauge as in [the doubled calculation](harmonic.md#2-the-doubled-angular-frequency), keeping the even part under transverse reflection. The source is independent of $z$ and even under reversal of $z$, since $w$ is independent of $z$ and changes sign under this reflection as a shift. The same uniqueness argument forces this even correction to be independent of $z$ with vanishing $rz$ entry. The gauge and this argument need only hold off the horizon. In the diagonal chart one may work on small rectangles there and use uniqueness on overlaps.

Write $`n,b_1,u`$ for the even coefficients of the second-order correction in the notation of that calculation, with the quadratic term from $`f(dz+\epsilon w)^2`$ already included separately. The setting equation and the angular difference give
```math
t=n+b_1=\frac{f^2}{2K}[(w_y')^2-(w_x')^2],\qquad
u=\frac{Cr^2+2D}{4D} t .
```
The mixed and $xx$ equations become
```math
\begin{aligned}
(fn)'&=f(t'+u')+(f'/2-f/r)t+\frac{f^2}{2ikr^2}[w_y'B],\\
0&=(2C+4D/r^2+K)u+K t-2 fn-2r(fn)'\\
&\quad+rf t'+r(4f+rf')u'+r^2 f u''
     +\frac{f^2}{2}[(w_x')^2]-\frac{f}{2r^2}[B^2].
\end{aligned}
```
Indeed the first-order shift terms enter only through the horizontal Ricci correction $`-f(dw)_{ac}(dw)_b{}^c/2`$ derived by the same connection calculation. Orthogonal projection removes the $`w_iw_j`$ term from the background source. The flux equation retains its form because the shifts at first order are along $`\partial_z`$ with $z$-independent coefficients.

We have $t,u=O(f^2)$ with smooth coefficients. Thus $(fn)'=O(f^2)$, and $fn$ has a finite limit, which the $xx$ equation sets to zero. In particular $fn=O(f^3)$. The remaining terms of order $f$ require
```math
r^2(fu')'-\frac{f}{2r^2}[B^2]=O(f^2).
```
Writing $u=f^2 U$ gives $`(fu')'/f\to 4a^2 U(r_0)`$. Substitute the value of $`w'(r_0)`$ above. We obtain for every nonzero output frequency
```math
[B_x^2-B_y^2]=cK[B^2],\qquad c=\frac{4D}{Cr_0^2+2D}>0 .
```

## 3. A positive integral

Return to fixed axes and take $B$ on the horizon. The last identity in all rotated frames says
```math
-\partial_i\partial_j(2B_i B_j-\delta_{ij}|\nabla B|^2)=c\Delta^2(B^2).
```
Both sides have zero mean. The inner divergence on the left before the minus sign is $`2 B_i\Delta B`$. Test the equation against $`|B|^m`$ with $`m=\max(2,1/c)`$, which is $C^2$ even at zeros of $B$. Integration by parts on the torus gives
```math
0=\int |B|^{m-2}
 \left[c X^2+(cm-1)XY+c(m-1)Y^2\right],
\qquad X=B\Delta B,\quad Y=|\nabla B|^2 .
```
If $`c\le1/2`$ the mixed coefficient vanishes. Otherwise $m=2$ and $`|2c-1|<2c`$. Thus $B$ is constant on its nonzero set, and by continuity on the connected torus. A periodic curl has zero mean, so $B=0$. Since $w$ is divergence-free and has zero mean, $`w(r_0)=0`$.

For each Fourier coefficient $h$ the linear equation and boundedness of $h'$ give
```math
f^2(r) h'(r)=-K\int_{r_0}^{r}\frac{f(s)}{s^2}h(s)\,ds .
```
A simple zero of $f$ therefore bounds $`|h'|`$ by a fixed multiple of the running supremum of $`|h|`$ near $`r_0`$ for this frequency. With $`h(r_0)=0`$ this forces $h=0$ on both sides and then throughout the regular intervals by ordinary uniqueness. No uniform frequency estimate is needed. Smoothness gives the conclusion across the horizon.

## 4. A separate consequence for parameter series

On any regular patch with $`f\ne0`$, impose the angular gauge $`\partial_i A_i^A=0`$ in the notation of [the finite test](harmonic.md) at every positive order of a formal series of solutions. Measure Fourier support in $`B_{AB},p,A_i^A`$ in this gauge. If any nonzero angular frequency occurs, the ratios
```math
\frac{|\xi|}{j},\qquad \xi\ne0\ \text{at order } j>0
```
cannot attain a maximum. In particular a family with finite bandwidth at every order and maximum frequency growing sublinearly in $j$ is angularly independent at every order. For convergent parameter series this gives exact angular independence near the background in this gauge.

Indeed choose a maximum attained first at order $m$ by frequency $`\xi`$. In any product at $`(m,\xi)`$, all positive-order factors would have to achieve this same ratio in the same direction by equality in the triangle inequality. Therefore the coefficient solves the linear equations. At $`(2m,2\xi)`$ the only nonlinear input can be the product of $`(m,\xi)`$ with itself. The contradiction of [the radial calculation](harmonic.md#3-a-radial-identity-that-cannot-hold) applies unchanged. The frequency-growth assumption is made in the specified gauge. No general assertion that an arbitrary formal family obeys it is needed.

## 5. If the third spatial coordinate is periodic

When $Z$ is periodic as well, drop the zero-angular-mean restriction from section 1. The conclusion is that **the first variation is angularly independent modulo vertical coordinate changes**. This is a statement for a smooth periodic extension to a simple horizon. A periodic coordinate that becomes timelike beyond it produces closed timelike curves there. The calculation only needs smoothness up to the horizon from the side on which this direction is spacelike.

Indeed after the first-order gauge choice the nonzero angular modes still give the $z$-independent shifts $w$. In the second-order equations at a nonzero angular frequency take the average in $z$ first. This is the same average as in $Z$ because the two coordinates differ by a translation on every circle. Besides $w$ paired with itself, the only possible forcing now comes from pairing $w$ with the full spatial average of the first variation. This average solves the linear equations by translation invariance.

In that homogeneous variation the shifts $`A_i^r`$ vanish. In fact the momentum components $`\mathrm{Ric}(\nabla r,\partial_i)`$ vanish identically for any metric depending only on $r$ with non-null $dr$. To see this, translate the three other coordinates separately on each slice to remove radial cross terms. The metric is then invariant under simultaneous reversal of all three coordinates, forcing those mixed components to vanish. The Einstein source evaluates on these arguments to
```math
\kappa(\sigma+\gamma/p)\,g^{-1}(dr,dx^i)
=-\kappa(\sigma+\gamma/p)A_i^r/p .
```
This identity forces the stated vanishing already at first order. Hence the averaged $`A_i^z`$ also stay bounded at the horizon, since $`A_i^z=A_i^Z+A_i^r/f`$. The $zi$ equations give $`(f^2(A_i^z)')'=0`$ just as for the angular twists at zero frequency. Boundedness forces both shifts to be constant.

At the selected output frequency with axis $x$, the term involving $w$ and a homogeneous scalar or base variation is odd under $y$ reversal, so does not enter the even equations. The same holds for the homogeneous $x$ shift. The homogeneous $y$ shift adds only a constant to $`w_y`$. Its derivatives and curl vanish, and the projected equations of section 2 are unchanged. Equivalently, this constant can be removed locally by a shift of $z$ linear in $y$ when evaluating the cross term, since $w$ is independent of $z$. Thus all the nonzero angular modes still obey the same horizon obstruction. No periodicity of a potential used for that last local calculation is required.
