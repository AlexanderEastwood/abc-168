# Can one globally hyperbolic region contain the whole fall?

**No, even with both angles unwrapped.** Start sufficiently late on a normal fall at a shared zero with all occupied slopes negative. Follow the clock until just **one tenth** of its then-remaining lifetime remains. No globally hyperbolic open subset of the model can contain even this segment. The same is true of the angularly periodic quotient.

Why does this matter? In a globally hyperbolic spacetime the possible routes between two events are confined to a compact causal diamond. Here the clock travels between two fixed events in a short time. Its path can be continuously deformed, with endpoints fixed, into timelike routes reaching arbitrarily large radii and lasting arbitrarily long. A neighborhood keeping only the original path would lose compactness at its own boundary. The obstruction thus goes beyond the [pathologies of the entire chart](causal.md).

We assume the prescribed [full Einstein–Hopf metric](pell.md) and the [positive finite or infinite profile](lifetail.md#1-result-and-assumptions) in its fixed units. At least one coefficient is positive. The result concerns **open subsets with the inherited metric**. It does not rule out a different global spacetime agreeing just along a narrow tube, with different equations or data outside. It also leaves intact short local experiments.

The [sharp time window](diameter.md) identifies the exact limiting ratio for this test.

## 1. A compactness test

Use the characterization of global hyperbolicity by causality and compact diamonds, see [Bernal and Sánchez, Theorem 3.2](https://arxiv.org/pdf/gr-qc/0611138#page=3). Suppose an open set $O$ contains a future timelike path from $p$ to $q$ and its intrinsic causal diamond $`J_O^+(p)\cap J_O^-(q)`$ is compact. In a jointly continuous family of future timelike paths in the ambient spacetime with those endpoints, parametrized by $`d\in[0,\infty)`$ and starting at the given path, **every path stays in $O$**. Indeed the set of such parameters is open by compactness of the path interval. It is closed because the images for those parameters lie in the intrinsic diamond, a compact and hence closed set in the ambient spacetime. Connectedness finishes the proof. In particular no continuous real coordinate can become unbounded on the family.

## 2. A deformation on the node

Write $`\xi=\log u`$, $`x=\log s`$, $h=uv$, $Y=0$, $`j(x)=\sum_q b_q\exp(qx)`$ with $`b_q\ge0`$ including the strength factor. Use $`j_x,j_{xx}`$ for derivatives in $x$ and a prime for derivatives along a path in $`\xi`$. On this node $Q=0$ and $`Q_Y=-j`$. Using $`X=x-\xi`$ in the [metric](escape.md#1-finding-an-escaping-orbit) gives the half squared speed for any such path,
```math
 E=\tfrac12 g(\gamma',\gamma')=
 \tfrac32-j(x)-\tfrac14(h-2)^2+\tfrac12(x')^2
 +(j(x)-1)x'-h' .
```
Negative $E$ is timelike, automatically future since $u$ increases. Use the subscript 0 for the actual clock. Then $`E_0=-e^2/2`$ with $`e=d\tau/d\xi>0`$. Set $`W=x_0'`$, $`c=(h_0-2)/2`$. By the [geodesic equations](barrier.md#2-a-sufficient-condition-in-one-direction),
```math
 W'+cW=-j_x(x_0)-c(j(x_0)-1).
```

Choose a late interval $`[\xi_0,\xi_0+L]`$ where $c>0$. Let $`P_x=j-1`$, choose smooth $`\phi\ge0`$ and $H$ both zero at the two ends, and set for each $`d\ge0`$
```math
 x=x_0+d\phi,\qquad
 h=h_0+P(x)-P(x_0)+d W\phi+d^2 H .
```
The antiderivative cancels the term linear in $x'$ in $E$. The term $`d W\phi`$ then cancels the entire first variation by the equation for $W$. More precisely write $`B=h-h_0`$, $`w=d\phi`$, and denote the Taylor remainder by $`R_f=f(x_0+w)-f(x_0)-f_x(x_0)w`$. Directly,
```math
 E-E_0=d^2\left(\tfrac12(\phi')^2-H'-cH\right)
       -R_j-c R_P-\tfrac14 B^2 .
```
Since both $`j_{xx}`$ and $`P_{xx}=j_x`$ are positive and increasing and $`w\ge0`$, this implies
```math
 E-E_0\le d^2(F-H'-cH),\qquad
 F=\tfrac12\big((\phi')^2-k\phi^2\big),\quad
 k=j_{xx}(x_0)+c j_x(x_0).
```
There is no smallness restriction on $d$. Positivity is doing essential work here.

## 3. Finding a shape that works at every size

Put $`b(\xi)=\exp(\int_{\xi_0}^\xi c)`$, $`f=\sin(\pi(\xi-\xi_0)/L)`$ and $`\phi=b^{-1/2} f`$. Integration by parts gives
```math
 2\int b F=\int f^2\left(\frac{\pi^2}{L^2}+\frac{c^2}4+\frac{c'}2-k\right).
```
Integrals with unspecified limits here are over the chosen interval. Suppose this is negative. Set $`\eta=-\int bF/\int b>0`$ and
```math
 H(\xi)=b(\xi)^{-1}\int_{\xi_0}^{\xi} b(t)(F(t)+\eta)\,dt .
```
Then $H$ vanishes at both ends and $`H'+cH=F+\eta`$. All the paths are timelike, with $`E\le E_0-\eta d^2`$. Their durations are at least $`L\sqrt{2\eta}\,d`$. At the midpoint $`s=\exp(x_0+d\phi)`$ is unbounded as $d$ increases. This coordinate descends even to the angularly periodic quotient. Section 1 gives the obstruction in either spacetime.

## 4. How late and how long?

By the [convergence theorem](barrier.md#2-a-sufficient-condition-in-one-direction), $`x_0\to x_*`$, $`c\to c_*>0`$, $`c'\to0`$, $`W,e\to0`$. The limiting moments $`M_i=\sum_q q^i b_q\exp(qx_*)`$ satisfy
```math
 M_1=c_*(1-M_0),\quad c_*^2=3/2-M_0,\quad
 k\to k_*=M_2+c_* M_1 .
```
For $`\mu=M_1/M_0\ge3`$, the variance inequality gives
```math
 k_*\ge(\mu+c_*)M_1=\mu c_*\ge3c_* .
```
Thus any fixed $`L>\pi/\sqrt{k_*-c_*^2/4}`$ gives the required negative integral on every sufficiently late interval. This is a sufficient length. We discarded a square, and we do not assert a sharp threshold.

In remaining proper time $`\Delta`$, the ratio of final to initial remaining time on such intervals tends to $`\exp(-c_* L)`$. Indeed $`\Delta/e\to1/c_*`$ and $e'=-ce$. We have
```math
 \pi/\sqrt{k_*/c_*^2-1/4}
 \le \pi/\sqrt{\sqrt6-1/4}<\log 10 .
```
Choose $L$ strictly between the length threshold and $`(\log 10)/c_*`$. The final remaining time will then exceed a tenth of the initial one, so the segment specified in the introduction contains the obstructing interval. The starting point beyond which this works may depend on the whole wave.

In particular [a time function can coexist with this obstruction](causal.md#4-how-much-of-a-fall-can-be-kept-with-a-time-function). Its existence and compactness of causal diamonds are different requirements. The argument allows arbitrary timelike travel and does not bound the acceleration or resources needed to follow the deformed paths.

Run **python3 -I -B metric/check_diamond.py** for [exact checks](check_diamond.py) and [results](diamond_results.txt).
