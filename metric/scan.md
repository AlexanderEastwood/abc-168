# Can a measurement tell whether a chosen wave is there?

Yes, with a restriction on how weak individual components can be. For a concrete example use the [clock lifetime experiment](lifetail.md) on the fixed infinite Pell ladder and suppose each allowed coefficient is either absent or satisfies
```math
 \exp(-\gamma q^2)\le b_q\le \exp(-q^2),
 \qquad 1\le\gamma<5.
```
There must be infinitely many occupied weights. These assumptions on the amplitudes are additional inputs. Then **one choice of strength per candidate weight** suffices to identify every sufficiently high occupied weight and exclude every sufficiently high missing one in any fixed such profile. The threshold for “sufficiently high” may depend on the profile. The number 5 comes from the spacing in the [middle triangle move](ladder.md). It is a sharp threshold for identification from the leading deficit alone under these coefficient bounds.

The cost is severe. For example even at $`\gamma=1`$ the precision needed for one simple version scales exponentially in the weight, while weights themselves increase approximately sixfold at each step. We treat the strength as an external control and the time and the launch normalization as calibrated. No ability to build this experiment in our universe is known.

## 1. A simple rule

Let the candidate weight be $`q=q_n`$ with $`n\ge2`$, and let $a,b$ be its two ladder neighbors. Then
```math
 a+b=6q,\qquad ab=q^2+8 .
```
Pick $`A=\exp(-ab)`$, and write $`D=\pi\sqrt2-\tau_*(A)`$ for the lifetime deficit. Define
```math
 U=C_\infty\exp(-\gamma q-ab/q),\qquad V=C_\infty\exp(-6q).
```
Pass the candidate if the measured deficit exceeds $(U+V)/2$. This works eventually with any absolute measurement error at most $`(1-\delta)(U-V)/2`$ for fixed $`0<\delta<1`$.

Indeed put $`L=\log(1/A)`$ and $`w_p=-\log b_p`$, taking $`+\infty`$ at a missing weight. By the [reflection limit](lifetail.md#6-a-clock-signal-carrying-the-recurrence-of-the-middle-move),
```math
 D=(1+o(1))D_0(L),\qquad
 D_0(L)=C_\infty\exp\left(-\min_p\frac{w_p+L}{p}\right).
```
Every competing weight $`p\ne q`$ satisfies
```math
 (w_p+ab)/p\ \ge\ p+ab/p\ \ge\ a+b
```
since $`(p-a)(p-b)\ge0`$. An absent weight thus gives $`D_0\le V`$, whereas a present one gives $`D_0\ge U`$. Moreover $`V/U\to0`$. The claimed error tolerance follows. The same test even works with fixed unknown multiplicative errors bounded above and below by positive constants if the threshold is instead $`\sqrt{UV}`$ and there is no additive noise. When the weight is present, exact data give
```math
 w_q=q\log(C_\infty/D)-ab+o(q).
```
This accuracy in the logarithm need not give small relative error in $`b_q`$.

At $`\gamma=5`$ the [insertion example](lifetail.md#6-a-clock-signal-carrying-the-recurrence-of-the-middle-move) gives identical $`D_0(L)`$ for **every** $L$ in two spectra with infinitely many different occupied weights. The same pair is permitted at any larger $`\gamma`$. This is an obstruction to a robust decision at leading order. It leaves open a test based on finer terms of the true lifetime.

## 2. A less demanding measurement

We now optimize the absolute noise tolerance for a **single** reading in the leading formula $`D_0`$, allowing the other coefficients to vary independently under the stated bounds. We then transfer the sufficient guarantee to the true deficit. For fixed $q,L$ the smallest possible present reading and the largest possible absent reading are
```math
 U(L)=C_\infty\exp(-\gamma q-L/q),\qquad
 V(L)=C_\infty\exp\left(-\min_{p\ne q}(p+L/p)\right).
```
For the first, keep the candidate at its minimum strength and add infinitely many sufficiently distant higher modes. For the second include every other weight at its maximum strength. If $`U\le V`$, exact ambiguity follows by adding the weakest candidate to the latter profile. Otherwise the best separation is $U-V$ and the midpoint is optimal. Error at or above half the gap permits indistinguishable answers. This optimization is over the specified undetermined profiles at each weight.

The largest possible absent reading is at least $`V_a(L)=C_\infty\exp(-a-L/a)`$. The difference $`U-V_a`$ has a unique maximum at
```math
 L_*=\frac{\gamma q-a+\log(q/a)}{1/a-1/q},\qquad V_a(L_*)=(a/q)U(L_*).
```
Indeed its derivative has the sign of $`V_a/U-a/q`$, which falls strictly through zero. At the maximizing point $`V=V_a`$ for all sufficiently large $q$. To check this write $`\rho=3+2\sqrt2`$. Then
```math
 L_*/q^2\to r=\frac{\gamma-\rho^{-1}}{\rho-1}\in[\rho^{-1},1).
```
In particular $`a^2\lt L_*\lt ab`$ eventually, and comparison of $`a+L_*/a`$ with $`p+L_*/p`$ shows that $a$ beats every competitor $`p\ne q,a`$. Thus this is the global optimum.

For the true deficit use this strength $`A=\exp(-L_*)`$ and threshold $`(1+a/q)U(L_*)/2`$. The proof of section 1 still works for absolute errors at most
```math
 (1-\delta)(1-a/q)U(L_*)/2 .
```
Here the competing bound is a fixed fraction away from the threshold since $`a/q\to1/\rho`$. The guaranteed error scale now has logarithm $`-(\gamma+r)q+o(q)`$ in place of $`-(\gamma+1)q+o(q)`$. This is a significant improvement even though the needed precision is still severe. Optimality pertains to the leading formula, with no uniform rate for the true lifetime remainder assumed.

Run **python3 -I -B metric/check_scan.py** for [the finite checks](check_scan.py) and [output](scan_results.txt).
