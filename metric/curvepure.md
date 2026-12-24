# Two strengths can certify a label in an unknown mixture

Suppose a measurement looks like a single wave of weight $q$. Could that weight be missing entirely?

* **One run can be imitated.** For arbitrarily high target labels, the two neighboring labels can mimic both readings to arbitrarily small absolute error.
* **Two runs suffice uniformly.** At strengths $A$ and $2A$, if both tidal numbers are within $0.004$ of the pure prediction in each run, the target weight must be present. It carries [more than 95% of the positive profile](#3-a-bound-on-the-actual-wave-contribution) at some intermediate strength, evaluated at that fall’s limiting radius. There is no upper cutoff on the labels.

Use [the same positive profile](curve.md) in both experiments, with finite or entire infinite support. Keep the units, normal launch, common node with negative occupied slopes and fixed gravitational model. Take the two ideal limits
```math
 I=\lim_{\Delta\to0}\Delta^2\mathrm{Ric}(T,T),\qquad
 E=-\lim_{\Delta\to0}\Delta^2 E_{YY}.
```
The error bound is on these dimensionless numbers. For example a measurement error at most $0.002$ and an observed discrepancy at most $0.002$ suffice. This certifies presence. It cannot certify purity with positive tolerance since one can add an arbitrarily small extra term. No claim about attainable experimental accuracy is made.

## 1. Why the promise of a pure wave matters

Write $`c=c_*`$, $z=3/2-c^2$ with $`1\lt c<\sqrt{3/2}`$, $`0\lt z<1/2`$. For a pure weight $q$ the [two endpoint formulas](stretch.md#1-two-readings) give
```math
 z_q=\frac{c_q}{q+c_q},\qquad I_q=\frac1{3-2z_q},\qquad
 E_q=\frac{q}{c_q}+\frac{z_q^2-2z_q}{2c_q^2}.
```
They are independent of overall strength. As $q$ increases, $`I_q`$ tends to $1/3$. With any fixed positive error, all sufficiently high pure labels can therefore give the same scalar answer $1/3$ at every strength, even under adaptive choices. Even if a reported answer must lie strictly above $1/3$, a common answer sufficiently close to that endpoint works.

By contrast,
```math
 q/\sqrt{3/2}-3/8\lt E_q\lt q .
```
Consecutive [ladder weights](ladder.md) start at 3 and 17, then obey $`q_{n+1}=6q_n-q_{n-1}`$. Thus $`q_{n+1}/q_n\ge17/3`$ by induction. The gaps in $`E_q`$ exceed 10, since even $`17/\sqrt{3/2}-3/8-3>10`$. Under a purity promise one transverse reading with absolute error at most 5 identifies the label.

Remove that promise. For an interior weight $q$ with neighbors $a,b$, vary the two coefficients continuously from pure $a$ to pure $b$ at any one fixed strength, using normalized coefficients with sum one. The readings vary continuously by [the endpoint equations](curve.md#1-the-curve-is-a-radial-scan). Thus some mixture has exactly $`E=E_q`$. Its mean weight lies between $a$ and $b$, so $`I_b\le I\le I_a`$. The error $`|I-I_q|`$ tends to zero as $q$ increases. The mixture entirely omits $q$.

## 2. What changes between two runs

Use $`y=\log s_*`$ and $`x=\log A`$. At the limiting radius let
```math
 p_j=\frac{b_j\exp(jy)}{\sum_k b_k\exp(ky)},\qquad
 m=\sum_j j p_j,\qquad w_j=\frac{j p_j}{m},\qquad
 L=\sum_j j w_j .
```
Here $`w_j`$ is the fraction contributed by weight $j$ to the radial logarithmic derivative $sJ'(s)$, evaluated at $`s=s_*`$. Both lists are probability distributions. The formulas for finite profiles extend by termwise differentiation on compact radii for entire series. The two measurements satisfy
```math
 I=\frac1{3-2z},\qquad E=g(z)L+h(z),\qquad
 g(z)=\frac{1-z}{c},\qquad h(z)=1-z+\frac{z^2-2z}{2c^2}.
```
Indeed $mz=c(1-z)$ and the second moment of $p$ is $mL$. On $`0\le z\le1/2`$ we have
```math
 g\ge1/\sqrt6,\qquad |g'|\le1,\qquad |h'|\le3
```
by differentiation using $`c=\sqrt{3/2-z}`$. If $I,E$ are each within $`\epsilon`$ of $`I_q,E_q`$, then
```math
 |z-z_q|\le(9/2)\epsilon,\qquad
 |L-q|\le\sqrt6(1+(q+3)9/2)\epsilon\le25q\epsilon .
```
The last inequality uses $`q\ge3`$. Take $`\epsilon=1/250`$. Thus $`0.9q\le L\le1.1q`$ at both strengths.

Differentiating the weights gives
```math
 L_y=\mathrm{Var}_w(j),\quad
 m_y=m(L-m),\qquad
 -x_y=m+\beta(L-m)\le L,\quad
 \beta=\left(1+\frac{z}{1-z}+\frac{z}{2c^2}\right)^{-1}.
```
The third identity follows from $`x=\log z-\log J(\exp y)`$ and $m=c(1-z)/z$. Here $`0<\beta<1`$ and $`L\ge m`$ by the variance of $p$. Therefore $L$ is nonincreasing in $x$ and stays in the stated band throughout the twofold change of strength.

Every weight $`j\ne q`$ lies outside $(q/5,5q)$, so $`(j-q/5)(j-5q)\ge0`$ there. At $q$ this product is $-3.2q^2$. Taking expectation gives
```math
 \mathrm{Var}_w(j)\ge(L-q/5)(5q-L)-3.2q^2 w_q
 \ge (2.73-3.2w_q)q^2 .
```
If $`w_q\le0.70`$ throughout the open interval, then
```math
 -L_x=\frac{\mathrm{Var}_w(j)}{-x_y}
 \ge\frac{0.49}{1.1}q .
```
Across the interval of length $`\log 2>1/2`$ this forces a drop larger than $0.2q$, impossible. This proves both assertions. It is the spacing of the allowed labels that converts the two approximate matches into a lower bound on the target contribution.

## 3. A bound on the actual wave contribution

The target contributes **over two thirds of the derivative signal throughout** the interval, and **over 95% of the positive profile at some intermediate strength**. These shares apply at the respective limiting radii. They are not statements about the coefficients at every radius.

Indeed $`w_q>0`$ by section 2. On any portion with $`w_q\le0.70`$ leading to a crossing of $0.70$, we have $`L_y\ge0.49q^2`$ and $`|(\log w_q)_y|=|q-L|\le0.1q`$. The total change of $L$ is at most $0.2q$. Hence the logarithm changes by at most $2/49$ on that portion. Thus $`w_q\ge0.70\exp(-2/49)>2/3`$ at every strength in the interval.

In fact $z$ is nondecreasing in $x$, and both $g$ and $h$ are decreasing in $z$. Consequently the drop in $E$ is at least the drop in $L$ divided by $`\sqrt6`$. So $L$ drops by at most $`2\sqrt6/250<0.02`$ in all. Since $`\log 2>1/2`$, at some intermediate point $`-L_x<0.04`$. At this point
```math
 0.64 q^2 w_q(1-w_q)
 \le \mathrm{Var}_w(j)=(-x_y)(-L_x)<1.1q(0.04).
```
The first inequality keeps only pairs involving $q$ in the pairwise formula for variance, using $`|j-q|\ge0.8q`$ for every other weight. It follows that $`1-w_q<0.104/q`$. Converting back to $p$ gives
```math
 \frac{1-p_q}{p_q}\le\frac{q(1-w_q)}{3w_q}<0.052,
 \qquad p_q>0.95 .
```
This uses the minimum occupied weight bound of three.

Run **python3 -I -B metric/check_curvepure.py** for [rational checks](check_curvepure.py) and [recorded output](curvepure_results.txt). The uniform bounds follow from the inequalities, independently of that finite check.
