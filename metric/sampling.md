# How many clock readings suffice, and what happens with noise?

In the [freely falling observer experiment](nine.md) on the unperturbed expanding branch, **eight distinct proper times suffice**. Even if the observer records all three scalars every time, **any prescribed six times can fail to tell an untwisted geometry from a twisting one**, already with zero cosmological constant. The [sharp threshold proof](seven.md) closes the gap at seven times and retains the stability conclusion. These claims concern the specified Ricci scalars along one observer. Other measurements can give different counts.

On each compact regular class the eight-time inverse is Lipschitz in the squared normalized twist, normalized mass and the other observable parameters. Near zero twist this gives a sharp square-root law for the magnitude of the twist itself.

## 1. Eleven numbers at eight known times

Keep the notation, positive couplings and hypotheses of [the geodesic calculation](nine.md#1-the-observable-parameters). Take $R$ at all eight times, the Ricci square at any two, and $`\mathrm{Ric}(T,T)`$ once. For the two samples let
```math
h=R/2-2\Lambda=1/t,\qquad \Delta=\lambda_+-\lambda_-=h+Kh^2 .
```
Order these samples so $`h_2=h_1+\delta`$, where $`\delta=(R_2-R_1)/2>0`$ is known. Both gaps are measured. Then
```math
d=(\Delta_2-\Delta_1)/\delta-1=K(2h_1+\delta)>0,\qquad
\Delta_1=h_1+d h_1^2/(2h_1+\delta).
```
The right side increases strictly from zero for $`h_1>0`$, with derivative at least one. This fixes $`h_1,K,\Lambda`$, thus all $t$ values and the momentum $L$ from the remaining observation.

Seven elapsed-time integrals give seven zeros of the difference of the [two curves](nine.md#2-an-equation-for-elapsed-time) $G$. When $`b_1=b_2`$ this already suffices by [the equal-twist argument](nine.md#3-why-eight-coincidences-force-an-identity). For $`b_1\lt b_2`$, follow the same differentiation and use $`x=t-b_2>0`$, $`q=b_2-b_1>0`$, $`B=b_2+L>0`$. Seven zeros give at least four after three derivatives and hence three after dividing by $`(t-b_2)^{-3/2}`$, differentiating and dividing by $f'$. The result is a constant plus a multiple of
```math
H(x)=\frac{(x+q)^{5/2}}{(x+B)^5}(3B-5x).
```
Every horizontal line cuts this graph at most twice. Indeed $H'$ has the sign of
```math
3x^2+(8q-10B)x+3B^2-8qB,
```
negative at $x=3B/5$ and positive for large $x$. Thus on each side of $3B/5$ there is at most one critical point. The two sides have opposite signs of $H$, and zero occurs only once. Consequently the multiple of $H$ and the constant both vanish. As in the [massless calculation](nine.md#4-can-two-massless-curves-agree), this forces equality of all the remaining parameters.

## 2. Six times can always be fooled

Fix $C=1$, $`\Lambda=0`$, $`b_1=0`$, $`b_2=1/10`$ and $L=7/5$. At $t=1$ write $`U_i=m_i\sqrt{1-b_i}`$. Allow the five parameters $`\theta=(K,J_1,J_2,U_1,U_2)`$ to vary, with $K$ shared. All these choices correspond to actual local models and geodesics as long as $`K,J_i,F_i`$ are positive. For example choose $`\kappa=\sigma=1`$, $`\gamma=K`$ and the prescribed momentum magnitudes with increasing $t$.

The key is the following contact of order five. At
```math
\theta_*=\left(\frac{625}{464},\frac{52497}{1856},\frac{25881}{928},0,\frac{3969}{2320}\right)
```
we have $`F_1(1)=303/928`$, $`F_2(1)=1705/928`$, and
```math
G_1(1+u)-G_2(1+u)=\frac{6125}{801792}u^5+O(u^6).
```
The determinant of the Jacobian of the five coefficients of $u^0$ through $u^4$ with respect to $`\theta`$, in the order stated, is $-29/214990848$. To check these rational numbers, expand
```math
(q_i+u)(1+u-2b_i-K/2)+U_i q_i(1+u/q_i)^{3/2}
+J_i\frac{(1+u)^2(q_i+u)}{1+L+u},\qquad q_i=1-b_i .
```
This is $`G_i(1+u)`$. The [exact checks](check_sampling.py) also compute the determinant.

Define the difference of elapsed times from radius variable $1$ to $t$ by
```math
D(t,\theta)=\int_1^t\frac{s}{2\sqrt{s+L}}(G_1(s)^{-1/2}-G_2(s)^{-1/2})\,ds .
```
All functions are analytic near $`(1,\theta_*)`$. The integrand is the difference $`G_1-G_2`$ multiplied by a smooth nonvanishing factor. Thus the five coefficients of $`D(1+u,\theta)`$ at orders 1 through 5 vanish at $`\theta_*`$ with invertible Jacobian. Multiplication and integration act by a lower triangular matrix with nonzero diagonal on those five coefficients, and derivatives of the matrix multiply zero there.

Take any prescribed sampling times $`0=\tau_0<\tau_1<\cdots<\tau_5`$ after a translation. Let $`t_1(s,\theta)`$ be the first model's radius variable after proper time $s$, starting at $t=1$. Its analytic dependence follows by inverting the first elapsed-time integral, whose derivative is positive. Put
```math
A(s,\theta)=D(t_1(s,\theta),\theta).
```
The first five positive-order Taylor coefficients of $A$ again vanish with invertible Jacobian, since $`t_1'(0,\theta_*)>0`$ and composition has the same triangular property.

For sufficiently small $h>0$, choose $`\theta`$ near $`\theta_*`$ so that $`A(h\tau_i,\theta)=0`$ for all five positive times. To see this, multiply this column of five values by the inverse of the fixed Vandermonde-type matrix $`(\tau_i^j)_{1\le i,j\le5}`$ and divide component $j$ by $h^j$. This transformed system extends analytically to $h=0$, with values precisely the first five positive-order coefficients above. The implicit function theorem applies. Positivity persists on the short observation interval.

The two models now have the same $t$ at all six times $`h\tau_i`$, giving identical records of all three scalars since $`K,\Lambda,L`$ are shared. Finally, for $a>0$ scale $t,b,L,K$ by $a$, $m$ by $`\sqrt a`$ and keep $J$ fixed. With $`\Lambda=0`$ this scales $G$ by $a^2$, keeps $F$ unchanged at corresponding arguments and scales proper times by $`\sqrt a`$. Taking $a=h^{-2}$ produces the originally requested times. The two records still agree and the second model still has strictly positive twist. This argument allows the common coupling to depend on the schedule and makes no assertion that every prescribed narrow parameter range contains such a pair.

## 3. Uniform stability on compact regular classes

Fix eight distinct proper times on an increasing record, or reverse the orientation first. Use as coordinates $`\Lambda,K,L,b,m,J`$ and the first value of $t$. Take any compact subset of the regular domain where $K>0$, $`L,b,J\ge0`$, $t>b$ and $F>0$ throughout the interval. We use absolute errors in the eleven scalar readings, with the times exactly known.

The forward map is smooth, including by extension to small neighborhoods of points with zero squared parameters. We show its derivative has trivial kernel. A variation with zero first-order data fixes $`\Lambda,K,L`$ and all eight values of $t$ to first order by section 1. The seven elapsed-time integrals thus give seven integrals of $`\delta G`$ with strictly positive weight and value zero. Hence $`\delta G`$ vanishes at seven distinct points. Writing $`x=\sqrt{t-b}`$, the expression $`(t+L)\delta G`$ is a polynomial of degree at most six in $x$, since
```math
\delta G=(t-b)^{3/2}\delta m+\frac{t^2(t-b)}{t+L}\delta J
+\left(\Lambda t^2-(8\Lambda b+3)t+8\Lambda b^2+4b+K/2
-\frac32m\sqrt{t-b}-\frac{Jt^2}{t+L}\right)\delta b.
```
It must vanish identically. The odd powers force $`\delta m=m\delta b=0`$.

If $`\delta b\ne0`$, then $m=0$. Dividing by $`\delta b`$ and comparing the leading coefficient gives $`\delta J/\delta b=-\Lambda`$. If $L>0$, the pole implies $`\delta((b+L)J)=0`$. The linear coefficient then requires $`8\Lambda b+3=0`$. The constant coefficient would require $`8\Lambda b^2+4b+K/2=b+K/2=0`$, impossible.

If $L=0$, the constant coefficient gives $`8\Lambda b^2+4b+K/2=0`$, so $b>0$ and $`-\Lambda b>1/2`$. Now $`P_b'(t)<0`$ for $t>b$ and
```math
P_b(b)=-\Lambda b^2-b-K/2=-b/2-7K/16<0.
```
This contradicts $F>0$ since $m=0$. Hence $`\delta b=0`$ and then $`\delta J=0`$.

At each point an invertible minor supplies a local Lipschitz inverse. Global injectivity and compactness give a uniform Lipschitz bound. Otherwise there would be pairs with unbounded ratio of parameter to data distance. Subsequences must tend to the same point by continuity and injectivity, violating the local bound. This gives $`O(\varepsilon)`$ worst-case error for all seven coordinates by fitting a closest admissible record to data with errors at most $`\varepsilon`$.

For the twist magnitude $`n/\sqrt C=\sqrt b`$, the corresponding bound is $`O(\sqrt\varepsilon)`$, improving to $`O(\varepsilon)`$ away from zero. The square-root rate is sharp on any such class containing a segment $`0\le b\le b_0`$ with the other coordinates fixed. Forward smoothness gives data distance $`O(\varepsilon)`$ between $b=0$ and $`b=c\varepsilon`$ for small fixed $c>0$. The midpoint data can come from either model with allowed errors, forcing a twist error at least $`\sqrt{c\varepsilon}/2`$ for one of them. This applies also if $m=0$. The constants need not stay bounded when the times coalesce or the class approaches a boundary of the regular domain.

Run `python3 -I -B metric/check_sampling.py` for the [checks](check_sampling.py) and [results](sampling_results.txt).
