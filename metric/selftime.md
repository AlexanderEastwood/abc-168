# When a wave reveals its own clock

Discard all timestamps from an ideal free-fall experiment. Keep the order of the readings and the path traced by the two curvature components. Can we recover the wave and put the proper times back?

**Theorem.** Use the [two marked gyroscope axes](flight.md#2-what-the-moving-frame-measures) and the [normalized launch](phase.md#1-what-is-fixed-and-what-is-recovered) in the fixed Pell model. The germ at launch of the unparameterized curve
```math
 R=(2\mathrm{Ric}(V,F_1),\,2\mathrm{Ric}(V,F_2))
```
determines **all coefficients and the proper-time parameter** whenever at least one cosine coefficient $`a_i`$ is nonzero. This includes a cosine first appearing at an arbitrarily high power. The criterion refers to coordinates centered at the launch point. The experiment measures the two components in their original units with the two axes distinguished.

The zero wave gives a point. A nonzero wave made entirely of sines gives a straight ray on the first axis. Every such ray germ is shared by infinitely many different profiles. Even if the unknown clock is required to be smooth with positive initial rate, any two of these profiles with the same first power and initial direction give the same curve germ after a smooth change of clock.

The result concerns an exact curve including arbitrarily small departures from a straight line. It gives no stable procedure near the exceptional sine profiles. The [timing bounds](timing.md) quantify the worst case with bounded clock uncertainty.

See also [unknown angular alignment and gain](unaligned.md) and [optimal placement of two launches](pair.md).

## 1. What can be read from the shape?

Use $t$ for true proper time. For the first occupied power $j$, put
```math
 q=j+1,\qquad U=U_j(0)=(p,r)=(-k_j b_j,q a_j),\qquad N=|U|^2 .
```
Use $J(p,r)=(-r,p)$. The leading term of $R$ is $-Ut^j$, even when the first occupied power is much higher than two. Thus the initial unit direction $`e=-U/\sqrt N`$ is known from the curve. Set
```math
 z=e\cdot R,\qquad y=\det(e,R).
```
Here $z$ increases strictly for small positive $t$. We can use $y(z)$ without knowing any proper times.

We use the [geodesic expansion](phase.md#2-the-geodesic-and-the-proper-time-powers). Under its scaling the frame equation $`\dot B=-(wc/2)JB`$ leaves $B$ unchanged as a matrix after the parameter and amplitudes are rescaled. Consequently a monomial with mode indices $`i_1,\ldots,i_l`$ in $`R=B^\top P`$ has order
```math
 \sum_\nu (i_\nu+1)+2d-1,\qquad d\ge0,\quad l\ge1 .
```
The full term linear in a mode $i$ is $`-U_i(0)L_i(t)`$, where
```math
 L_i(t)=w_0(t)u_0(t)^i
       =t^i\left(1+\frac{i+3}{24}t^2+O(t^4)\right).
```
Indeed at first order the angular momentum $P+wA$ is constant by the [linearized Euler equation](flight.md#5-how-many-readings-are-necessary), with $`u_0=t+t^3/24+O(t^5)`$ and $`w_0=1+t^2/8+O(t^4)`$ on the background. Reflection in $Y$ reverses all cosine coefficients and the second component of $R$. Thus every monomial in that component has an odd number of cosine factors. We use as well that the next allowed power after $i$ is greater than $5i$.

## 2. When the initial direction is off the first axis

Suppose $`r\ne0`$, a condition visible from $e$. All linear terms of the first mode are parallel to $U$. The first possible bend is the quadratic term $`Z_{jj}t^{2j+1}`$. Write $`W_{jj}`$ for the [quadratic angular velocity coefficient](phase.md#3-the-quadratic-and-cubic-information). The rotation of the parallel frame gives
```math
 Z_{jj}=W_{jj}-\frac r{2q^2}JU
```
since $`B^\top=I+rJt^{j+1}/(2q^2)+o(t^{j+1})`$. Substitution gives, with $`\lambda=r^2/N`$,
```math
 D_{jj}:=\frac{\det(U,Z_{jj})}{rN}
 =\frac{j}{2j+1}\left[-1+\frac{\lambda-1/2}{q^2}\right]<0.
```
In particular,
```math
 y(z)\sim \frac{\det(e,Z_{jj})}{|U|^{2+1/j}} z^{2+1/j}.
```
The exponent gives $j$. Since $`Z_{jj}`$ is homogeneous of degree two in $U$, the leading coefficient is a known nonzero factor from $j,e$ times $`|U|^{-1/j}`$. This recovers the full first vector.

### Could an error in a higher mode be disguised by changing time?

Suppose two profiles give the same curve but first differ at $h>j$. Write $Q=h+1$ and $`V=U_{1h}(0)-U_{2h}(0)`$ for that difference. Match points by equal $z$, writing $`R_1(t)=R_2(\psi(t))`$. The recovered leading vector gives $`\psi(t)/t\to1`$. At equal true times,
```math
 R_1(t)-R_2(t)=-V t^h+o(t^h).
```
The mean value theorem in the $z$ coordinate gives $`\psi(t)-t=O(t^{h-j+1})`$. Comparing the leading vectors forces
```math
 V=bU,\qquad \psi(t)-t\sim (b/j)t^{h-j+1}
```
for some nonzero $b$. Only a discrepancy parallel to the first vector remains possible.

At equal times project the difference by taking determinant with $U$. The linear term $`-V L_h`$ disappears. The first possible transverse difference occurs at $t^{j+h+1}$. By the weight rule only the mixed quadratic term involving $j,h$ contributes there. A change of time would instead give the derivative of the first bend times $`\psi(t)-t`$. Hence
```math
 D_{jh}=\frac{2j+1}{j}D_{jj}
```
would be necessary. Here $`D_{jh}`$ is the transverse coefficient for $V=U$ divided by $rN$. More explicitly, using the [mixed coefficient](phase.md#3-the-quadratic-and-cubic-information) $`W_{jh}`$ with $V=U$ and adding the two frame rotations gives
```math
\begin{aligned}
 Z_{jh}&=W_{jh}-\frac{r}{2q^2}JU-\frac{r}{2Q^2}JU,\\
 D_{jh}&=\frac{\det(U,Z_{jh})}{rN}\\
 &=\frac{(j/Q)(-q+\lambda/q)+(h/q)(-Q+\lambda/Q)+1/(2q)+1/(2Q)}
 {j+h+1}-\frac1{2q^2}-\frac1{2Q^2}.
\end{aligned}
```
But $`D_{jh}<-2`$. Indeed $Q/q>3$, $`h>5j\ge10`$, $`j+h+1<1.3h`$, and the numerator of the first fraction is less than $-(3-1/9)h+1/3$. The required right side is at least $-1-1/18$. This contradiction rules out a higher difference.

## 3. When the first cosine arrives later

Now $r=0$. Suppose the first nonzero cosine occurs at $`\ell>j`$, with $`r_\ell=(\ell+1)a_\ell\ne0`$. All earlier powers are sines. By reflection and the weight rule, the first nonlinear term that can enter the second component has order at least $`\ell+j+1>\ell+2`$. Therefore
```math
 z=|p| t^j(1+(j+3)t^2/24+o(t^2)),\qquad
 y=-e_1 r_\ell t^\ell(1+(\ell+3)t^2/24+o(t^2)),
```
where $`e_1=\pm1`$ is the first component of $e$. Put $`\gamma=\ell/j`$. Eliminating $t$ gives
```math
 y(z)=-e_1 r_\ell |p|^{-\gamma} z^\gamma
 \left(1+\frac{1-\gamma}{8}|p|^{-2/j} z^{2/j}
       +o(z^{2/j})\right).
```
The first exponent gives $`\gamma>1`$ and the gap to the second gives $2/j$. Neither coefficient vanishes. The relative correction gives $`|p|`$, then the leading coefficient gives $`r_\ell`$. Thus $`j,\ell,p,r_\ell`$ are known.

Suppose again the first difference occurs at $h>j$. Matching $z$ gives $`\psi(t)-t=O(t^{h-j+1})`$. The resulting second-component difference can be at most of order $`t^{\ell+h-j}`$, so the coefficient difference at $h$ must be purely in the first component. As it is nonzero, $`\psi(t)-t`$ has a nonzero leading term of exact order $h-j+1$. Its effect on the second component therefore has a nonzero leading term of exact order $`\ell+h-j`$.

No such difference is possible at equal times. Any differing nonlinear monomial in the second component must contain a cosine at or above $`\ell`$ and a differing factor at or above $h$. If they are distinct factors, its order is at least $`\ell+h+1`$. A differing cosine factor itself can first occur strictly above both $h$ and $`\ell`$, since the cosine at $`\ell`$ is already known and the difference at $h$ is purely in the first component. By the gaps its power exceeds $`\ell+h-j`$, excluding both linear and nonlinear contributions. This proves uniqueness also in this case.

## 4. Recovering time and identifying the exception

Once the wave is fixed, integrating its known equations gives the strictly increasing $z(t)$ near launch, which assigns proper time to every point of the observed curve there.

If all cosine coefficients vanish, the geodesic stays at $Y=0$ with $`P_Y=c=0`$ and the frame matrix stays identity by the equations. Then $`R=(P_X,0)`$ exactly. For a nonzero wave its first component is strictly monotone near launch, with initial sign determined by the first sine coefficient. With the same sign and first power $j$, taking the positive $j$-th root of its absolute value yields a smooth parameter with nonzero derivative at zero. Matching these parameters gives the smooth change of clock claimed in the theorem. The other two cases both have a nonzero bend, and the only wave producing a point is zero.

**If just the clock rate is unknown**, with true time $`t=\alpha t_{\rm dial}`$ and constant $`\alpha>0`$, even the straight-ray exception is resolved for every nonzero wave. The first power of $z$ on the dial gives $j$. The ratio of the coefficients at powers $j+2$ and $j$ is $`(j+3)\alpha^2/24`$. Nonlinear terms start at $2j+1>j+2$. This gives the rate. The same reasoning with $`|R|^2=2\mathrm{Ric}(V,V)-1`$ doubles the coefficient ratio and applies to the [scalar protocol](phase.md) with its original reflection ambiguity.

Run `python3 -I -B metric/check_selftime.py` for [checks](check_selftime.py) and [results](selftime_results.txt). The identifiability proof is analytical.
