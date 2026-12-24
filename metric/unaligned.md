# A falling detector can recover its angular alignment

Suppose we know which two-dimensional plane the gyroscopes start in, but lose their initial directions relative to the model. A fixed unknown orthogonal transformation then acts on the [two-component curve](selftime.md). We still have no timestamps. Assume the launch is normalized and the curve is exact near launch. Start with readings in the original units. Section 4 also allows an unknown common gain.

**Result.** If any cosine component is present relative to the launch point, the curve determines the proper times, all wave coefficients and the angular alignment, up to simultaneous reflection in $Y$. The reflection sends $`a_i\mapsto-a_i`$ for all cosine amplitudes, leaves the sine amplitudes unchanged and reverses the second angular direction. Pure sines still give a straight ray and cannot be reconstructed this way.

For a fixed nonzero wave, the exceptional launches have area zero. Pick any one occupied mode. Its cosine coefficient after translating the origin to $`Y_0`$ equals $`f_j(Y_0)`$, which has finitely many zeros around the circle. The exceptional set is contained in the corresponding finite collection of circles in the $X$ direction.

## 1. The first two departures from a straight line

As in [the clock argument](selftime.md#1-what-can-be-read-from-the-shape), let $e$ be the initial ray direction, $`z=e\cdot R`$ and $`y=\det(e,R)`$. The observed $y(z)$ is now known up to a single sign. Write $j$ for the first occupied power, $q=j+1$, $U=(p,r)$ for its launch vector, $N=p^2+r^2$, $`L=\sqrt N`$, and $`\lambda=r^2/N`$. The first exponent of $y(z)$ identifies the case.

* If the cosine is present at the first power, the exponent is $`2+1/j<3`$.
* If the cosine first appears at $`\ell>j`$, the exponent is $`\ell/j>5`$.

In the second case [the first two terms](selftime.md#3-when-the-first-cosine-arrives-later) already give $`j,\ell,L=|p|`$ and $`|r_\ell|`$ without using the sign of $y$. We handle its remaining sign in section 3.

In the first case we claim
```math
 y(z)=-rL D_{jj}(z/L)^{2+1/j}
 \left[1-\frac{(2j+1)(j+1)}{8j(2j+3)}(z/L)^{2/j}
 +o(z^{2/j})\right],\quad
 D_{jj}=-\frac{j}{2j+1}\left(1+\frac{1/2-\lambda}{q^2}\right).
```
The ratio of the first two coefficients fixes $L$. The absolute leading coefficient then gives $`\lambda`$, since $x(1+(1/2-x^2)/q^2)$ is strictly increasing for $`0\le x\le1`$, $`q\ge3`$. Take $`x=|r|/L`$. Thus both $`|r|`$ and $`|p|`$ are known.

**Derivation.** Use the [geodesic notation](phase.md#2-the-geodesic-and-the-proper-time-powers) with angular momentum $D=P+wA$, here using the null coordinate $u$ as parameter. Then
```math
 \frac{dD}{du}=-\frac w2 c J A+(\partial_x A)^\top P,\qquad
 \frac{dx}{du}=P/w,\qquad
 R=\exp\left(J\int_0^u c\,du/2\right)P .
```
These follow from the angular Euler equations and the parallel-frame equation. The background has $`w_0=1+u^2/8`$ by substitution in the geodesic equations. At linear order in amplitude $`P_1=-w_0u^jU`$ and $`x_1=-u^qU/q`$. Keeping terms quadratic in that amplitude gives
```math
 \frac{dD_2}{du}=w_0u^{2j}
 \binom{-qN+r^2/(2q)}{pr/(2q)},\qquad
 A_2=u^{j+q}(-H,0),\quad H=N-r^2/q^2.
```
Here subscripts on $A,P,D,x$ denote amplitude degree, including the effects of moving along the trajectory. The frame angle at linear order is $ru^q/(2q^2)$. Combining these formulas and writing $`G=1+(1/2-\lambda)/q^2`$ yields
```math
 \frac{\det(U,R_2)}{rN}
 =-G\left[w_0u^{2j+1}-q\int_0^u (1+v^2/8)v^{2j}\,dv\right].
```
To the required relative order two, $z=L(1+u^2/8)u^j(1+O(u^q))$. Substitution gives the displayed two terms. The cubic terms, of relative order $q>2$, cannot affect them.

## 2. The sign of the first component when the first cosine is present

With $`\xi=(z/L)^{1/j}`$, write $[n]y$ for the coefficient of $`\xi^n`$ in $y$. Then
```math
 \frac{[3j+2]y}{[2j+1]y}=\frac{p E}{D_{jj}},\qquad
 E=-\frac{(q^2-\lambda)
   [4q^4-4q^3-q^2-q-(12q^2-16q+4)\lambda]}
 {4q^4(2q-1)(3q-1)}<0.
```
Indeed the bracket in the numerator is smallest at $`\lambda=1`$. At this value it equals $4t^4+44t^3+167t^2+261t+140$ with $`t=q-3\ge0`$. The coefficient ratio gives $p$ including its sign, independently of the unknown reflection.

For details of the cubic calculation, the target order $3j+2$ is even. The quadratic terms before the nonlinear radial substitution have odd powers only, by the [weight rule](selftime.md#1-what-can-be-read-from-the-shape). The purely linear change from time to radial parameter is odd, since $`L_j(t)/t^j`$ is even. Thus only the leading cubic and the first quadratic correction to the radial substitution matter. No later mode enters since its power exceeds $5j$. For these leading terms one may set the squared-speed parameter $`\mu=0`$ as in [the power-counting argument](phase.md#2-the-geodesic-and-the-proper-time-powers).

Write $U'=((q-1/q)r,-qp)$, and let
```math
 W=\frac1{2j+1}\binom{jH-r^2/(2q)}{pr/(2q)},\qquad
 Z=W-\frac r{2q^2}JU .
```
These are the coefficients of $u^{2j+1}$ in $`P_2,R_2`$ at $`\mu=0`$. We have $`x_2=u^{2q}W/(2q)`$ and $`c_2=0`$ because the first displacement is perpendicular to the gradient of $c$. In the momentum equation the first spatial derivative matrix for $A$ has columns $qU,U'$ after removing $u^j$. The first displacement changes those columns by $u^{j+q}$ times the columns of $`\mathrm{diag}(-qH,qH)`$. Thus the coefficient of $u^{3j+2}$ in $`D_3`$ is
```math
 D_*=\frac{(0,rH/(2q))+(q U\cdot W,U'\cdot W)+(qHp,-qHr)}{3j+2}.
```
In $`R_3`$ the corresponding coefficient $`Z_*`$ is, up to terms parallel to $U$,
```math
 Z_*=D_*-\left(\frac{W_y}{2q}+\frac{pr}{q}\right)U'
             +\frac r{2q^2}JW .
```
The middle term comes from expanding $A$ in the second displacement and the product of the first displacements in $X,Y$. The last term is the frame rotation. Changes of $w$ at degree two multiply the first vector and drop out transversely. Finally the radial substitution contributes the second term on the left below,
```math
 \det(U,Z_*)+
 \frac{2j+1}{j}\frac{U\cdot W}{N}\det(U,Z)
 =prN E ,
```
by expansion. Since $`\det(U,Z)=rN D_{jj}`$, this gives the claimed ratio, including when $p=0$.

## 3. The sign when the first cosine is delayed

Here $U=(p,0)$ and the first cosine has vector component $`r_\ell`$ with $`Q=\ell+1`$. The first odd relative power of $y$ in $`\xi`$ is $q$. Its ratio to the leading term is
```math
 \frac{[\ell+q]y}{[\ell]y}
 =p\left(\frac{\ell}{2j+1}-K\right),\qquad
 K=\frac{-jq/Q+\ell Q/q+1/(2Q)}{j+\ell+1}-\frac1{2Q^2}.
```
To see this, the mixed term in the second component is $`p r_\ell K t^{\ell+q}`$ by the [mixed angular velocity coefficient](phase.md#3-the-quadratic-and-cubic-information) and frame rotation. The relative radial correction in $z$ at power $q$ is $-jp/(2j+1)$. The linear corrections are even, and the gaps exclude any other mode at this order. In fact $`K>\ell/(2j+1)`$. Dividing by $`\ell/q`$ gives a leading term $Q/(j+Q)>5/6$ and negative terms bounded in magnitude by $`jq^2/(\ell Q^2)<1/45`$ and $`q/(2\ell Q^2)<1/100`$. Compare with $`q/(2j+1)\le3/5`$. Hence the ratio again fixes $p$.

We may now choose the first nonzero cosine coefficient positive by the allowed reflection. In either case the full initial vector $U$ and the sign of the first bend are known. The ray and that transverse sign specify the orthogonal alignment uniquely. The [aligned reconstruction](selftime.md) then recovers the wave and the proper times.

## 4. Even a common unknown gain can be recovered

Suppose both channels are multiplied by the same unknown positive constant $g$, with no offsets. Then $`z_{\rm obs}=gz`$ and $`y_{\rm obs}=\pm gy`$. The first even relative correction in either case determines $gL$ exactly as it previously determined $L$. Hence $`\xi=(z_{\rm obs}/(gL))^{1/j}`$ is available. All coefficient ratios in this variable are unaffected by the gain.

For a delayed cosine the ratio in section 3 gives $p$ directly, so $`g=(gL)/|p|`$. For an immediate cosine take
```math
 A=\frac{|[2j+1]y_{\rm obs}|}{gL}=|r D_{jj}|,\qquad
 B=\frac{[3j+2]y_{\rm obs}}{[2j+1]y_{\rm obs}}=\frac{pE}{D_{jj}}.
```
Then
```math
 \frac{|B|}{A}=\sqrt{\frac{1-\lambda}{\lambda}}\,
                  \frac{|E|}{D_{jj}^2}.
```
The right side decreases strictly on $`0<\lambda\le1`$. Indeed the square root has logarithmic derivative $`-1/[2\lambda(1-\lambda)]\le-2`$ in the interior. The remaining factor has logarithmic derivative less than
```math
 -\frac1{q^2-\lambda}+\frac2{q^2+1/2-\lambda}
 <\frac1{q^2-\lambda}\le\frac18
```
because the bracketed polynomial in $E$ is positive and decreasing in $`\lambda`$. At $`\lambda=1`$ the ratio is zero. Thus $`\lambda`$ is determined, and $`A=L\sqrt\lambda\,|D_{jj}|`$ gives $L$ and then $g$. Removing the gain reduces to the reconstruction above. This extension assumes a common constant multiplier. Independent channel distortions are outside its scope.

Run `python3 -I -B metric/check_unaligned.py` for [checks](check_unaligned.py) and [results](unaligned_results.txt). The script reuses the Taylor integrator from [the clock checks](check_selftime.py).
