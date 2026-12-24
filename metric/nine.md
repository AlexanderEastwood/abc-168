# Nine readings by one freely falling observer

There is a finite way to tell the [twisting geometries](nut.md) apart, including the [untwisted case](mass.md). **Nine readings along any one timelike geodesic suffice to recover the normalized twist and mass, even with unknown couplings, cosmological constant and velocity.** No pulse is required. This concerns the unperturbed family on $v>0,F>0$, with positive $`\kappa,\sigma,\gamma`$. The result is a sufficient count with exact data. We make no optimality or noise-stability claim.

At nine distinct ordered proper times record three scalars, with $T$ the unit tangent,
```math
R,\qquad \mathrm{Ric}_{ab}\mathrm{Ric}^{ab},\qquad
\mathrm{Ric}(T,T).
```
In fact the Ricci square is needed only at the first three times and $`\mathrm{Ric}(T,T)`$ only once. This gives 13 scalar values and eight elapsed times. No gyroscope, spatial directions, derivatives of curvature, initial velocity estimate or knowledge of the torus periods is needed. Access to Ricci is an ideal local gravity measurement, beyond simply reading a wristwatch. As in [geometric matter reconstruction](https://arxiv.org/abs/1503.06311), a matter model is specified.

The [sharper sampling test](sampling.md) lowers this to eleven numbers at eight known times, gives stability bounds and shows why six times can fail. The [final threshold](seven.md) is ten numbers at seven times.

## 1. The observable parameters

Use the notation of the [twisting solution](nut.md). Put
```math
C=\kappa\sigma,\qquad K=\gamma/(\kappa\sigma^2),\qquad
t=p/C,\qquad b=n^2/C,\qquad m=\mu/C^{3/2}.
```
We recover $`\Lambda,K,b,m`$ and two squared momentum parameters below. These determine the local geometry at the sampled values of $t$. If $C$ is supplied we also obtain $`n\ge0`$ and $`\mu`$. The unknown scale is real freedom in the inference. Write the metric locally as
```math
g=-dv^2/F+F(dz+2n x\,dy)^2+p(dx^2+dy^2).
```
This uses the shifted coordinate $z$ without dividing by $n$. With $`v=\sqrt C\,\sqrt{t-b}`$, $`\widetilde z=\sqrt C\,z`$ and $`(\widetilde x,\widetilde y)=\sqrt C(x,y)`$ the factor $C$ drops out. Thus the measured geometry alone cannot fix that normalization locally across models with different couplings. The metric on a specified quotient or the full setting may give more information.

The two mixed Ricci eigenvalues $`\lambda_-,\lambda_+`$ each have multiplicity two. Their sum and sum of squares are half the respective first two observed scalars, so they are known in increasing order. As in [the drift test](drift.md#1-the-homogeneous-record),
```math
\lambda_-=\Lambda-\tfrac K8(R-4\Lambda)^2,\qquad
t=2/(R-4\Lambda).
```
Since $v$ is a time coordinate and $v>0$, the values of $R$ are distinct. Three samples fix the quadratic and hence $`\Lambda,K`$. All nine $t$ values are now known. Orient the record by increasing $t$.

Use a dot for proper-time derivative. Conservation of central momentum gives $`j=F(\dot z+2n x\dot y)`$. Put $J=j^2/C$. The horizontal squared speed is
```math
w=p(\dot x^2+\dot y^2)
=\frac{\mathrm{Ric}(T,T)+\lambda_-}{\lambda_+-\lambda_-}.
```
Set $L=tw$. This is constant because the angular geodesic equations give $`(p\dot x)^{\cdot}=2nj\dot y`$ and $`(p\dot y)^{\cdot}=-2nj\dot x`$. So even one such measurement fixes $`L\ge0`$. The remaining velocity normalization gives $`\dot v^2=F(1+L/t)+j^2`$.

## 2. An equation for elapsed time

Define
```math
P_b(t)=\tfrac{\Lambda}{3}(t^2+4bt-8b^2)+t-2b-K/2.
```
Then $`tF/C=P_b(t)+m\sqrt{t-b}`$. In particular, with $t>b$,
```math
G(t)=\frac{t^2\dot t^2}{4(t+L)}
=(t-b)P_b(t)+m(t-b)^{3/2}+J\frac{t^2(t-b)}{t+L}.
```
All candidates must have $F>0$ throughout the observation interval. Proper time between consecutive samples equals
```math
\int_{t_i}^{t_{i+1}}\frac{t\,dt}{2\sqrt{(t+L)G(t)}}.
```
Two fits give the same eight integrals. By continuity their two $G$ functions agree at least once in each open interval. They must therefore agree at eight distinct arguments.

## 3. Why eight coincidences force an identity

The difference of two candidate curves has the form
```math
q_2(t)+d/(t+L)+m_1(t-b_1)^{3/2}-m_2(t-b_2)^{3/2}
```
with $`q_2`$ a polynomial of degree at most two. The common cubic cancels. If $`b_1=b_2`$, dividing the difference by $`(t-b_1)^{3/2}`$ leaves a constant plus a multiple of $`t^2/((t+L)\sqrt{t-b_1})`$. Its logarithmic derivative vanishes only when $`t^2+(3L-2b_1)t-4Lb_1=0`$, giving at most two critical points. It is nonconstant. Thus eight coincidences already force equal $J,m$.

Suppose $`b_1\ne b_2`$. After three derivatives and division by $`(t-b_2)^{-3/2}`$ we have a linear combination of
```math
1,\qquad f=\left(\frac{t-b_2}{t-b_1}\right)^{3/2},\qquad
g=\frac{(t-b_2)^{3/2}}{(t+L)^4}.
```
On the common interval $f'$ never vanishes. Up to a nonzero constant,
```math
g'/f'=\frac{(t-b_1)^{5/2}}{(t+L)^5}(-5t+3L+8b_2).
```
Its derivative is a nowhere-zero factor times a nonzero quadratic, so has at most two zeros. Eight original zeros give at least five after three derivatives, then at least four after another derivative and division by $f'$. A nonzero $g$ coefficient would force at least three zeros of $(g'/f')'$ by Rolle's theorem, a contradiction. The $f$ and constant coefficients must also vanish. Thus $`d=m_1=m_2=0`$, and $`q_2`$ vanishes by the original coincidences.

## 4. Can two massless curves agree?

With $m=0$ the three coefficients of $G$ below its common cubic, in descending order, are
```math
1+\Lambda b+J,\qquad
-4\Lambda b^2-3b-K/2-(b+L)J,\qquad
8\Lambda b^3/3+2b^2+Kb/2+L(b+L)J.
```
The coefficient of $1/(t+L)$ is $-L^2(b+L)J$.

For $L>0$, the pole fixes $(b+L)J$. If $`b_1\ne b_2`$, the linear coefficient then forces $`\Lambda=-3/[4(b_1+b_2)]`$. The difference of constant coefficients divided by $`b_1-b_2`$ becomes $`2b_1 b_2/(b_1+b_2)+K/2>0`$, a contradiction.

For $L=0$ the common constant coefficient already excludes distinct $b$ if $`\Lambda\ge0`$. Otherwise write $`h=-\Lambda>0`$ and order $`A=h b_1\lt B=h b_2`$. Equality of constant coefficients requires
```math
hK/2=\tfrac83(A^2+AB+B^2)-2(A+B)>0 .
```
Since $`A^2+AB+B^2\le3B(A+B)/2`$, this implies $B>1/2$. In the larger-twist solution the polynomial $`hP_{b_2}`$ as a function of $x=ht>B$ is
```math
-(x^2+4Bx-8B^2)/3+x-2B-hK/2.
```
It is strictly decreasing there. At $x=B$ its value is $`B^2-B-hK/2<0`$. This follows immediately for $`B\le1`$, and for $B>1$ the preceding identity gives $`hK/2\ge8B^2/3-2B>B^2-B`$. Hence $F$ would be negative, outside this experiment. This rules out the last degeneracy.

The proof establishes uniqueness among admissible fits to the elapsed times. It does not identify the global quotient, the signed direction of the conserved central momentum or the Clifford angle. In particular all the [different winding classes](torus.md#5-counting-the-unseen-alternatives) still give exactly the same gravity record.

Run `python3 -I -B metric/check_nine.py` for [checks](check_nine.py) and [results](nine_results.txt).
