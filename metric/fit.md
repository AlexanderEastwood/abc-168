# A complete observer can match five readings on every leg

**Even the [three-return experiment](flash.md#4-three-consecutive-returns) can be imitated exactly.** Take a falling clock in the model. Choose a sequence of increasingly late starts. At each start follow any finite number of consecutive flashes, with immediate re-emission at each reception. The number of flashes may grow without bound from one experiment to the next.

For all sufficiently late experiments, one smooth, geodesically complete, globally hyperbolic spacetime with one freely falling observer can reproduce all five numbers on every leg exactly.

* $T$ is the elapsed proper time between emission and reception.
* $F$ is the received frequency divided by the emitted frequency.
* $`\Theta`$ is the angle between the two propagation directions in a parallel rest frame.
* $G$ is the time from reception to the clock's first conjugate event measured from that emission.
* $D$ is the affine span from the [ray's first conjugate event](rayfocus.md) to reception, at unit emitted frequency.

The observer and light paths lie inside a common vacuum tube, with nonnegative null dust outside as in [the vacuum example](echovacuum.md). We prescribe the spacetime using the requested readings. This is an existence proof about what those readings can distinguish. The experiments start at unbounded proper times and may be separated by long gaps. We do not match a finite accumulation time, the full directions across different legs, or the entire curvature history.

There is a way to separate these examples. [Keep the directions across two consecutive returns](axis.md), including the relative orientations between legs. Every pulse in this construction has the same parallel null vector. The original readings violate a necessary condition for such a vector.

## 1. General data that can be fitted

For each experiment take a finite list of positive data. Suppose as the experiment index increases, uniformly over its legs,
```math
 T\to0,\qquad F\to F_*>0,\qquad \Theta^3/T\to J_*>0,\qquad
 P:=\frac{(1+\sqrt F)^2G}{T\Theta^2}\to\frac34,\qquad
 Q:=\frac{FD}{T}\to\frac32.
```
Assume $`T\Theta^2=o(T_{\rm next})`$ uniformly over legs with a successor. We prove the result for any such data after discarding a finite initial set of experiments.

For the [original flashes](flash.md), with the notation there, $`F_*=1/R`$ and $`J_*=4(1+\sqrt R)^3/(A v_*^3\Omega^3)`$. The subsequent duration divided by the current one tends to $R>0$. The estimates apply uniformly because every subsequent emission is later on the same clock. Matching the actual gains and angles therefore copies the limit $5/4$ too. The hypotheses above by themselves do not force that last limit.

## 2. One pulse with four adjustable parameters

Use the [wave coordinates and observer](echocontrol.md#1-one-model-pulse). Fix $L>0$. For $r$ near $`\sqrt{F_*}`$ take $`p_r`$ to be $1+r$ times a translated smooth even nonnegative bump of integral one, centered at $rL/(1+r)$, with fixed sufficiently small support radius. Define
```math
 f(u)=u-\int_0^u (u-t)p_r(t)\,dt,\qquad k=p_r/f .
```
Near zero $f=u$ and near $L$ it is $r(L-u)$ by the two moments. Concavity gives strict positivity in between. Extend $k$ by zero off the support, giving a smooth nonnegative function supported strictly inside $(0,L)$. Thus $f''+kf=0$ and $f'(L)=-r$.

Choose a common nonzero smooth nonnegative bump $w$ strictly inside $(0,L)$. Set $`\beta_j=h_j w/\int_0^L w f^j`$ for $j=3,4,5$, with $`h_3=1`$ and $`h_4,h_5`$ near zero. Use amplitude $a>0$ small. The inner profile is
```math
 H=-k(x^2-y^2)-2\sum_{j=3}^5 a^{3-j}\beta_j\,\Re((x+iy)^j).
```
It is harmonic and even in $y$. All coefficients vanish in fixed collars of both endpoints. Large coefficients away from the ray are allowed. The four parameters are $`r,a,h_4,h_5`$.

On the invariant axis $y=0$ write $x=a z$, with $`z(0)=0,z'(0)=\eta`$ near one. The equation is
```math
 z''+kz=-a\sum_{j=3}^5 j\beta_j z^{j-1}.
```
Solutions on a slightly extended interval depend smoothly on all parameters through $a=0$ by this scaled equation, whose limiting solution is $`\eta f`$. The ray uses $`\eta=1`$. At $`\eta=1`$ write $`L_a`$ for the first positive zero of $z$ and $`L_b`$ for the first positive zero of $`\partial_\eta z`$. The variation in $`\eta`$ holds the metric fixed. Both zeros are simple and smooth near $L$ by the implicit function theorem and positivity before that zero, with free motion near launch.

These are the radial return and light focus of [the pulse calculation](echocontrol.md#2-a-light-ray-that-returns-before-first-clock-focusing). The clock first focuses at $L$. No other direction gives an earlier focus. Indeed, the second transverse equation on the ray has coefficient
```math
 Y''=\left(k+a\sum_{j=3}^5 j(j-1)\beta_j z^{j-2}\right)Y .
```
The coefficient is nonnegative up to return since $z$ is nonnegative and uniformly bounded there, and the small higher terms contain the same bump as the cubic. On the clock it is just $k$. The orthogonality argument in the pulse calculation deals with the other coordinates.

## 3. Solving for the readings

Put
```math
 C=\sum(j-2)h_j,\qquad B=\sum j h_j,\qquad K=\sum j(j-2)h_j
```
over $j=3,4,5$. At $a=0$ the variation $`Z=\partial_a z`$ has zero initial data and $`(fZ'-f'Z)'=-\sum j\beta_j\eta^{j-1} f^j`$. Thus $`Z(L)=-\sum j h_j\eta^{j-1}/r`$. Differentiating the zero conditions, using the $`\eta`$ derivative for the second one, gives
```math
 L-L_a=aB/r^2+O(a^2),\qquad L_a-L_b=aK/r^2+O(a^2).
```
Both gaps are positive. Set $`b=-z'(L_a)`$ and
```math
 c=\frac1{L_a}\sum(j-2)\int_0^{L_a}\beta_j z^j\,du,\qquad
 \epsilon^2=a^3 c.
```
Then $`b\to r`$ and $`c\to C/L>0`$. Indeed integrating $2v'=(x')^2+H$ by parts with $x=0$ at both ends gives $`2v(L_a)=a^3cL_a`$. The ray therefore meets the clock $`v=\epsilon^2u/2`$ exactly.

The [endpoint frequency and angle calculation](echocontrol.md#3-the-four-limits) now gives
```math
 F=\frac{b^2+ac}{1+ac},\qquad
 q:=\frac{\Theta^2}{a}=4c\left[M(ac)+\frac{M(ac/b^2)}b\right]^2,
 \qquad M(t)=\int_0^1\frac{dx}{1+tx^2}.
```
Here $`M(t)=\arctan(\sqrt t)/\sqrt t`$ for $t>0$. The integral extends smoothly near zero. Since $`du/d\lambda=2\epsilon/(\epsilon^2+a^2)`$ and the clock duration is $`\epsilon L_a`$, the two normalized readings are
```math
 P=\frac{(1+\sqrt F)^2}{L_a q}\frac{L-L_a}{a},
 \qquad Q=\frac{F(1+ac)}{2c L_a}\frac{L_a-L_b}{a}.
```
Both divided differences are smooth through zero because the numerators vanish there. This extends the output map smoothly to a neighborhood of the base point, without needing a physical pulse at zero or negative amplitude.

At $a=0$ the output $`(F,\Theta^2,P,Q)`$ equals $(r^2,0,B/(4C),K/(2C))$. In particular at $`h_4=h_5=0`$ the last pair is $(3/4,3/2)$. The Jacobian is block lower triangular. Its first block for $(r,a)$ has determinant $8r(1+1/r)^2/L$. The last block for $`(h_4,h_5)`$ is
```math
 \begin{pmatrix}-2/4&-4/4\\2/2&6/2\end{pmatrix}
```
with determinant $-1/2$. The inverse function theorem gives exact parameters for every sufficiently close target, and $`\Theta^2>0`$ forces $a>0$ because $q>0$.

## 4. Scaling and joining the pulses

Use the [vacuum extension](echovacuum.md#2-extending-the-pulse-with-a-nonnegative-source) separately on each pulse. In its notation use $`\chi H+M_a\zeta B(\rho)`$, where $`\zeta`$ is smooth, nonnegative, equal to one on the union of the coefficient supports and compactly supported strictly inside the interval, leaving fixed flat endpoint collars. Choose $`M_a`$ sufficiently large on each pulse to dominate the annular Laplacian. The entire profile is flat in those collars and has nonpositive transverse Laplacian. No uniform bound on $`M_a`$ is needed.

Scale lengths by
```math
 s=T/(\epsilon L_a),\qquad s\longrightarrow
 \frac{8(1+1/\sqrt{F_*})^3}{L^2 J_*}>0
```
using $`\Theta^2=aq`$. To start at observer time $`U_i`$ use
```math
 U=U_i+s\epsilon u,\quad V_0=U_i/2+s v/\epsilon,\quad
 (X,Y)=s(x,y),\qquad
 H_i(U,X,Y)=\epsilon^{-2}H(u,X/s,Y/s).
```
Here $H$ denotes the extended profile. The metric pulls back to $s^2$ times the pulse metric, so clock durations and the affine span at unit emitted frequency scale by $s$. The latter follows by scaling the affine and proper parameters by $s$ together. Angles and gains stay fixed. Thus all five target readings agree exactly.

Make each return the next launch in its experiment. The supports are disjoint since $`L_a\to L`$ and there are fixed flat collars. Clock focusing occurs after reception by $`G=O(T\Theta^2)`$, inside the next flat collar by hypothesis. Between finite experiments leave at least one unit of observer time and room for the last focus. The sum of profiles is locally finite, even with unbounded numbers of legs per experiment. All experiments occur on $`X=Y=0,V_0=U/2`$. The positive lower bound for $s$ gives a common vacuum tube. The rays stay inside it after omitting sufficiently early experiments since $x=O(a)$.

The transverse gradients are bounded on each bounded $U$ interval and the profiles grow at most logarithmically with transverse radius there. The [same completeness, global hyperbolicity and stress argument](echovacuum.md#2-extending-the-pulse-with-a-nonnegative-source) applies. This construction still needs arbitrarily strong tides by [the conjugate interval bound](echocontrol.md#5-what-the-clock-can-still-establish).

Run **python3 -I -B metric/check_fit.py** for [algebra checks](check_fit.py) and [output](fit_results.txt). The checks also differentiate the fifth output $`\Theta^3/T`$ in the scaling parameter and allow a general positive third moment. The existence proof uses the analytic arguments above.
