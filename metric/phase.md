# One freely falling observer can read the hidden waves

All scalar polynomial curvature invariants agree in the [Pell wave family](pell.md). Give an observer a velocity $T$ and the story changes. **One exact scalar history $`\mathrm{Ric}(T,T)`$ in free fall recovers the entire wave in this family up to a reflection.** The initial motion is normal to the central torus. No angular axes need to be carried. The scalar is the trace of the tidal tensor in the observer's rest space, so measuring it presumes an ideal tidal instrument. A clock reading alone would give only elapsed proper time.

An unexpected part of this test is that the **nonlinear** motion resolves an ambiguity. The first visible term measures a squared length. A later odd power tells which way the motion points, up to the reflection that the measurement cannot break. For a separate [precision bound with two measured components](flight.md), the cost grows very rapidly high on the ladder.

There is established background for the scalar invariants. [Coley, Hervik and Pelavas, Theorem II.7](https://arxiv.org/pdf/1003.2373#page=3) give a general reason they agree for this type of degenerate Kundt geometry. In the metric below the angular cross terms are independent of $v$ and the coefficient of $du^2$ is quadratic in $v$. The [direct limit argument](pell.md#3-how-to-tell-the-metrics-apart) also includes the other fields. The inverse question here concerns a history measured along a geodesic, which supplies a timelike direction.

For a two-channel experiment based directly on test-body acceleration, see the [tidal stretch and shear theorem](tidal.md).

## 1. What is fixed and what is recovered

Use [the fixed model](pell.md#2-one-fixed-model-with-unbounded-orders) with $C(0,Y)=0$. Write
```math
 C(s,Y)=\sum_j s^j f_j(Y),\qquad
 f_j(Y)=a_j\cos(k_jY)+b_j\sin(k_jY),\qquad
 q_j=j+1,\qquad k_j=\sqrt2\,m_j=\sqrt{q_j^2-1}.
```
Here $j$ runs through the [positive powers](ladder.md) $`2,16,98,\ldots`$. They are all even by the recurrence starting at $q=3$. Consecutive powers have ratio greater than $`3+2\sqrt2`$, since the next power is $`3j+2+4m_j`$ and $`m_j>j/\sqrt2`$. Every smooth solution in the stated chart has such an expansion. Evaluating Fourier coefficients at any small fixed $`s=\rho>0`$ gives $`\|(a_j,b_j)\|\le M\rho^{-j}`$ for some $M$. All fixed derivatives of the series then converge normally on smaller real intervals. Coefficients on both sides agree by smoothness.

Use the launch event as $X=Y=0$ on the central torus. Set $`ds/d\tau=1`$ initially, where $`\tau`$ is proper time. For a general timelike unit normal with initial $`ds/d\tau=\beta\ne0`$, put $`\tilde s=s/\beta,\ \tilde t=\beta t`$. This normalizes the launch and multiplies the coefficient pair of each mode by $`\beta^{q_j}`$. The result concerns these launch-normalized amplitudes and phases relative to the launch point.

With these conventions the record on any sufficiently short interval from zero determines all the pairs $`(a_j,b_j)`$ up to
```math
 (a_j,b_j)\longmapsto(-a_j,b_j)\quad\text{for every }j\text{ simultaneously}.
```
Indeed reflecting $`Y\mapsto-Y`$ sends the profile to $-C(s,-Y)$ in the metric formula and preserves the record. The zero wave is recognized too. This is a statement within a specified ansatz and launch protocol. It assumes neither an operational measurement of a modular label nor a dynamical transition between modes.

## 2. The geodesic and the proper-time powers

On the cover put $u=e^{-X}s$, $v=e^Xt$, $x=(X,Y)$ and
```math
 c=e^X C,\qquad A=e^X\sum_j s^j U_j(Y),\qquad
 U_j(Y)=(-f_j'(Y),q_j f_j(Y)),\qquad F=(c^2-v^2)/2.
```
Then $`g=-2\,du\,dv+F\,du^2+2\,du\, A\cdot dx+|dx|^2`$. Write $J(p,r)=(-r,p)$, $`w=\dot u`$, $`P=\dot x`$. A dot denotes the geodesic parameter derivative. For squared speed $`-\mu`$ the equations are
```math
\begin{aligned}
 \dot w &=v w^2/2,\\
 \dot v &=(\mu+|P|^2+F w^2+2w A\cdot P)/(2w),\\
 \dot P &=-w^2 A_u-v w^2 A/2-w^2 c JA/2-w c JP .
\end{aligned}
```
Initially $u=v=X=Y=0$, $w=1$, $P=0$. The first equation comes from variation of $v$ and the second from normalization. For the third, the angular momentum in the Lagrangian is $P+wA$. Use $`\nabla_x F=-cJA`$ and $`\partial_X A_2-\partial_Y A_1=c`$ at fixed $u,v$. Along the unit geodesic, $`\mu=1`$. Since [the Ricci tensor](null.md#2-the-affine-coordinate) is $-(g-dX^2-dY^2)/2$, the data give
```math
 S(\tau)=2\mathrm{Ric}(T,T)-1=|P|^2.
```

For power counting replace $`\tau`$ by $`\lambda z`$ and set
```math
 (\bar u,\bar v,\bar x,\bar w,\bar P)(z)
 =(u/\lambda,\lambda v,x,w,\lambda P)(\lambda z).
```
The same equations hold with $`\mu=\lambda^2`$ and every amplitude pair multiplied by $`\lambda^{q_j}`$. Thus $`|\bar P(1)|^2=\lambda^2 S(\lambda)`$. In a Taylor coefficient of $S$, a monomial containing modes $`i_1,\ldots,i_l`$ with repetitions has order
```math
 q_{i_1}+\cdots+q_{i_l}+2d-2,\qquad d\ge0,\quad l\ge2.
```
Here $d$ counts factors of $`\mu`$. The rescaled zero-parameter solution is $`\bar u=z,\bar w=1`$, with all remaining variables zero. Ordinary smooth dependence near it on $`0\le z\le1`$ justifies Taylor expansion, and $P$ vanishes when the amplitudes vanish. At each fixed order one can truncate the profile first, since the discarded terms have zero jets to that order in the rescaled equations.

## 3. The quadratic and cubic information

Let $j$ be the first occupied power, $q=j+1$, and write
```math
 U=U_j(0)=(p,r)=(-k_j b_j,q a_j),\qquad
 U'=U_j'(0)=((q-1/q)r,-qp).
```
For a higher power $h$ write $Q=h+1$, $`V=(x_1,z_1)=U_h(0)`$ and $`V'=((Q-1/Q)z_1,-Qx_1)`$.

Only the terms with $d=0$ are needed for the following calculations. At $`\mu=0`$, the linear contributions of the first mode to $P$ and the angular position are $`-U\tau^j`$ and $`-U\tau^{j+1}/q`$. The corrections to $v,w,u$ begin at degree two in amplitudes. In the term $`A_u`$, the $j$ contribution is $`j u^{j-1} e^{qX} U_j(Y)`$. Expanding this once in the linear angular displacement and adding the two terms involving $c$ in $`\dot P`$ gives the following self and mixed quadratic terms in $P$.
```math
\begin{aligned}
 W_{jj}\tau^{2j+1},\qquad
 W_{jj}&=\frac{j(pU+rU'/q)+(r/2q)JU}{2j+1},\\
 W_{jh}\tau^{j+h+1},\qquad
 W_{jh}&=\frac{(j/Q)(q x_1 U+z_1 U')+(h/q)(Q p V+r V')
              +(r/q)JV/2+(z_1/Q)JU/2}{j+h+1}.
\end{aligned}
```
The second line includes both orders of the two inputs.

The first nonzero term of $S$ is $`N\tau^{2j}`$ with $`N=|U|^2`$. Thus $j$, $q$ and $`m_j`$ are read from the record. Next,
```math
 [\tau^{3j+1}]S=-2U\cdot W_{jj}
 =-\frac{2j}{2j+1}\, p\left[(1-1/q^2)N+p^2/q^2\right].
```
Indeed the quadratic terms can only have even order, and the next allowed power is too large to contribute. The expression in $p$ is strictly monotone for $N>0$. It gives $p$ and hence $`|r|`$. When $`r\ne0`$, use the reflection to choose $r>0$.

For example, try $j=2$ with either $`f_2=-\sin(\sqrt8Y)/\sqrt8`$ or $`f_2=\cos(\sqrt8Y)/3`$. The two launches give $U=(1,0)$ and $(0,1)$. The first signal in both cases is $`\tau^4`$. The coefficient at $`\tau^7`$ is $-4/5$ in the first case and zero in the second. This is a distinction in the observer's tidal record even though the curvature invariants agree everywhere.

## 4. Resolving every later pair

Compare two records with identical coefficients below $h$. Let $V$ now denote the difference at $h$. At order $j+h$ the difference of $S$ is $`2U\cdot V`$. If the histories agree, the difference vector must be a multiple of $JU$.

Suppose first $`r\ne0`$. At order $2j+h+1$, the difference is
```math
 -2(U\cdot W_{jh}+V\cdot W_{jj}).
```
By the weight rule, a contributing difference at this odd order needs at least three inputs, one of them at or above $h$. Only $j,j,h$ fit. For $V=JU$, substitution gives
```math
\frac{U\cdot W_{jh}+V\cdot W_{jj}}{rN}
 =
 \frac{hQ/q-jq/Q-1/(2q)-(j+h)p^2/(qQN)}{j+h+1}
 +\frac{-j+jr^2/(q^2N)+1/(2q)}{2j+1}.
```
This is positive. Indeed $h>5j$, $Q/q>3$ and $`(j+h)/(qQ)<2/q`$, so the first numerator exceeds $3h-j-1>j+h+1$, while the second fraction exceeds $-1/2$. Therefore the remaining multiple is fixed too.

If $r=0$, then $`p\ne0`$ and the first comparison fixes the first component at each new $h$. Reflection forces only even total degrees in all second components together. While all earlier second components vanish, the first possible difference involving the second component at $h$ is the difference of its squares at order $2h$. No higher power fits, by the gaps. Choose the reflection once at the first nonzero second component, say at $`\ell`$. For all subsequent $h$ the difference at order $`\ell+h`$ after matching the first component is exactly twice that known second component at $`\ell`$ times the unknown second-component difference at $h$. Again the weights exclude any other surviving difference.

This proves the assertion by induction. Each comparison can be used constructively by subtracting the record predicted from the already recovered modes. The proof uses arbitrarily high Taylor orders. An exact record here is a mathematical idealization.

## 5. Classification without a marked launch

There is a geometric consequence for neighborhoods of the **whole** central torus. Two such metric germs in this family are isometric if and only if their profiles differ by
```math
 \widetilde C(s,Y)=\beta\,\epsilon\, C(\beta s,Y_0+\epsilon Y),
 \qquad \beta\ne0,\quad \epsilon=\pm1
```
for some angular translation $`Y_0`$. Here isometries concern the metric alone and need not preserve a time orientation.

First, the central torus is intrinsic. It is the unique connected compact integral surface without boundary of the larger Ricci eigenplane. On any such surface the [angular vector field](pell.md#3-how-to-tell-the-metrics-apart) $`E_X`$ is tangent and complete. Along its full flow $s'=s$, which forces $s=0$ by boundedness. Then $`C=A_1=0`$ there, so $t'=-t$ forces $t=0$ as well. The surface fills the torus by openness and compactness.

An isometry of neighborhoods therefore sends the normalized launch at the origin for $`\widetilde C`$ to a unit normal launch for $C$. Let its angular coordinate be $`Y_0`$ and its initial $s$ derivative be $`\beta`$. The two tidal records agree. Normalizing the second launch and applying sections 1–4 gives precisely the displayed alternatives. Conversely the coordinate map
```math
 (s,t,X,Y)\longmapsto(\beta s,t/\beta,X,Y_0+\epsilon Y)
```
pulls the metric for $C$ back to the metric for $`\widetilde C`$, as one sees in the periodic formula. Thus the occupied powers and frequencies are genuine invariants of these metric germs, even though every scalar polynomial curvature invariant misses them.

### Which maps can actually be isometries?

For a nonzero profile, every isometry germ along the torus is the displayed coordinate map, allowing also an arbitrary $X$ translation. To see this, the projected angular bracket has image $`\mathbb R\partial_t`$ wherever $`C\ne0`$. This set is dense because the series is real analytic near zero, by the coefficient bound and $`k_j\le j+1`$ (shrink $`|s|`$ and allow a small complex strip in $`Y`$). Thus the null line extends intrinsically over the torus.

Let $f$ be an isometry from the tilde metric to the other one and $F$ its restriction to the torus. As the other normal null line is preserved too, on the torus $`f_*\partial_s=\beta\,\partial_s`$ and $`f_*\partial_t=\beta^{-1}\partial_t`$ for some nonvanishing function $`\beta`$. The normal connection there satisfies
```math
 \nabla^\perp\partial_s=-dX\otimes\partial_s.
```
Indeed the cover metric has vanishing first derivatives there and $`\partial_s=e^{-X}\partial_u`$. Invariance of the connection gives
```math
 d\log|\beta|=F^*dX-dX.
```
The right side is parallel for the flat torus metric. A parallel exact form vanishes on a compact torus, by evaluating it at an extremum of its primitive. Therefore $`\beta`$ is constant and $`F^*dX=dX`$. Orthogonality forces $`F^*dY=\epsilon dY`$ for a constant sign. This fixes the whole first derivative of $f$ there.

The proposed coordinate map with these constants and translations has the same first derivative and values as $f$ on the torus. Pull back the target metric by this coordinate map. There is now an isometry from the tilde metric to the pulled-back metric fixing the launch event and its entire frame. The [two-component exact comparison](flight.md#2-what-the-moving-frame-measures) forces the profiles to agree without any further reflection. Thus the coordinate map really is an isometry. Equality with $f$ near the torus follows by uniqueness of geodesics with given initial data.

In particular a nonzero wave permits only $`|\beta|=1`$ for a self-isometry, by comparing a nonzero Fourier amplitude. Distinct occupied powers cannot be exchanged by such a symmetry. The argument fixing a null line does not apply to the product.

Run `python3 -I -B metric/check_phase.py` for [checks](check_phase.py) and [results](phase_results.txt). The all-order and stability arguments are analytical.
