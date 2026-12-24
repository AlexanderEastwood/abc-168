# Can extra modes rescue the falling clock?

**A nonzero wave with a common node always ends the normal clock's fall in at least one time direction.** This holds in the fixed Pell model even for infinitely many modes with arbitrarily chosen signs. In a natural infinite random-sign experiment, the same clock encounters unbounded tides in **both** time directions with probability one.

There is also a limitation on prediction. Fix any number of derivatives of the metric on the launch torus. One can keep them unchanged while switching a normal clock's future from infinite proper time to a divergence in finite proper time. The lifetime in the second case can exceed any prescribed finite time.

## 1. The scope of the result

Use the [fixed wave model](pell.md#2-one-fixed-model-with-unbounded-orders) with its prescribed Einstein–Hopf equations, boost $`\alpha=1`$, no constant curl and the full real $s,t$ chart. Set a common angular zero at $Y=0$, choose $`k_q=\sqrt{q^2-1}`$ and write
```math
 C(s,Y)=-\sum_q\frac{b_q}{k_q}s^{q-1}\sin(k_q Y),\qquad
 j(s)=\sum_q b_q s^q .
```
The indices $`q=3,17,99,\ldots`$ are the [Pell weights](ladder.md), and $`b_q`$ are signed real numbers, not all zero. Use any smooth such profile on the entire chart. This includes every finite sum. For a smooth global profile the series for $j$ is entire. At each fixed $R>0$ bounded Fourier coefficients of $C(R,Y)$ give $`|b_q| R^q\le C_R k_q`$. Taking a larger radius gives absolute convergence with all derivatives on compact intervals. Conversely an entire series of this form gives a smooth global profile by the same bounds.

The clock is the [unit normal launch](escape.md#3-the-observer-launched-from-the-central-torus) at $s=t=X=Y=0$. A singular end means finite proper time with $`\mathrm{Ric}(T,T)`$ diverging like a positive multiple of the reciprocal square of the remaining time. This excludes continuing that geodesic through its endpoint in a twice continuously differentiable metric. The full compact angular quotient also has closed timelike curves. The result applies on unwrapping the angles as well. It concerns this particular extension of a local solution and a common node. Arbitrary phases are outside this theorem.

## 2. A sufficient condition in one direction

**If $`j(S)\ge3/2`$ at any positive $S$, the future end is singular.** If $`j(S)\le-3/2`$, the past end is singular, since [time reversal](escape.md#time-reversal-and-what-the-divergence-measures) negates all the odd-weight coefficients. These conditions need not be necessary.

Here is the future proof. Use the exact [nodal equations](escape.md#3-the-observer-launched-from-the-central-torus), valid also for mixed signs by substitution and local convergence of all derivatives. With $`\xi=\log u`$, prime denoting its derivative, $`W=(\log s)'`$, $c=uv/2-1$, $`D=(u/\dot u)^2`$ and $`m=s\,dj/ds`$, they are
```math
 \begin{aligned}
 D+W^2+2c^2&=3-2j(s), &D'&=-2cD,\\
 W'&=-m+c(1-j-W),&2c'&=D+W^2-W(1-j).
 \end{aligned}
```
After launch $s,D>0$. Therefore $s$ stays strictly below the first positive root $`S_0`$ of $j=3/2$, even if that root is multiple. The constraint bounds $W,c,D$. The following increasing quantity is bounded above,
```math
 \mathcal L=2c+P(s),\qquad
 P(s)=\log s-\sum_q b_q s^q/q,\qquad
 \mathcal L'=D+W^2 .
```
Since $P$ tends to minus infinity at zero, $s$ stays bounded away from zero after any fixed positive $u$. These bounds give continuation to all increasing $`\xi`$, with $D$ remaining positive on finite intervals. Bounded derivatives and integrability imply $`D,W\to0`$. Every accumulation point therefore satisfies
```math
 m=c(1-j),\qquad c^2=3/2-j .
```
Indeed a trajectory starting at an accumulation point has $W=D=0$ by continuous dependence under finite time translation.

The analytic function $m^2-(3/2-j)(1-j)^2$ is nonzero at zero, so its zeros on the compact range of $s$ are finite. The limiting set is connected as the intersection of nested compact connected closures of trajectory tails. Thus the trajectory converges to one point. Its $`c_*`$ cannot be negative by the equation for $D$. If $`c_*=0`$ then $`s\to S_0`$ from below. Near $`S_0`$ the function $P$ decreases strictly since $sP'(s)$ with the derivative taken in $s$ is $`1-j<0`$. Thus $`P(s)>P(S_0)`$ there. Since $`\mathcal L`$ increases to $`P(S_0)`$, we must have $`c<0`$ on the tail. Again $D$ could not decrease to zero.

Consequently $`c_*>0`$. As $`d\tau/d\xi=\sqrt D`$ and $`(\log\sqrt D)'=-c`$, the remaining proper time is finite and asymptotic to $`\sqrt D/c_*`$. Since $`2\mathrm{Ric}(T,T)=1+(1-W)^2/D`$,
```math
 \lim_{\tau\to\tau_*}(\tau_*-\tau)^2\mathrm{Ric}(T,T)=\frac1{2c_*^2}.
```
The same reasoning proves that **any bounded $s$ trajectory has a singular end**, since $`c_*=0`$ would require a first positive root and the same argument applies.

## 3. Why at least one direction always qualifies

A finite nonzero polynomial grows in absolute value on the positive axis. An entire function can instead decay along that axis. The gaps in the allowed powers rule that out here.

For $R>0$ set $`A_R=\max_q |b_q|R^q`$, attained by convergence. We prove the uniform estimate
```math
 \boxed{\displaystyle \max_{0\lt s\le R}|j(s)|> A_R/20 .}
```
This is a coefficient estimate for a sparse system of powers. For background on approximation by powers see [Borwein and Erdélyi](https://people.tamu.edu/~terdelyi/papers-online/Fullmuntz.pdf). The elementary argument here uses just the specific ratio bound.

Let $q$ attain the maximum. Evaluate the difference between $j$ at $R e^{-1/(2q)}$ and $R e^{-3/(2q)}$. Weight $p$ contributes $`b_p R^p d(p/q)`$ with $d(t)=e^{-t/2}-e^{-3t/2}$. The term at $q$ alone has magnitude greater than $`0.38 A_R`$.

Successive ratios are at least $r=17/3$ by the recurrence $`q_{n+2}=6q_{n+1}-q_n`$, starting at equality. For smaller weights, $`d(t)\le t`$ bounds the sum of magnitudes by $`A_R/(r-1)=3A_R/14`$. For larger weights it is bounded by
```math
 A_R\sum_{h\ge1}e^{-r^h/2}
 \le A_R\frac{e^{-r/2}}{1-e^{-r(r-1)/2}}<0.06 A_R .
```
The difference therefore exceeds $`0.1 A_R`$ in absolute value. One of the two evaluations has magnitude above $`A_R/20`$. The rational checks below include the exponential inequalities.

In particular any single occupied weight $p$ gives a radius
```math
 R=(30/|b_p|)^{1/p}
```
within which either the future or the past condition holds, regardless of all other coefficients. This radius bounds a coordinate value where the obstruction occurs. It does not bound the elapsed proper time.

## 4. Both ends and the information missing at launch

**An explicit two-mode example.** Take $j(s)=2s^3-s^{17}/4$. Then $j(1)=7/4$ and $`j(2)<-3/2`$. The same normal clock has two singular ends. In contrast, each nonzero pure mode has [one infinite and one finite end](escape.md#time-reversal-and-what-the-divergence-measures).

**No finite list of derivatives suffices.** Start with $j=-s^3$. Its future is complete by the [positive-slope calculation](escape.md#reversing-the-slope-changes-the-outcome). Add $`\delta s^q`$ with $`\delta>0`$ and $q$ an arbitrarily large allowed weight. Its future is now singular. For small $`\delta`$ the past is still singular, by evaluating at $s=2$. Taking $q-1>N$ preserves every metric derivative through order $N$ along the central torus by the [metric formula](pell.md#1-the-mass-term-in-the-mode-equation). With $q$ fixed, on any prescribed compact proper-time interval of the unperturbed fall, smooth dependence of the geodesic equations gives existence and convergence of the perturbed trajectories there for sufficiently small $`\delta`$. Thus the finite future lifetime tends to infinity as $`\delta`$ decreases to zero. This argument also preserves any desired finite order of tidal derivatives at launch by increasing $N$.

**Both ends on an open dense set.** Use the topology given by $`\sum |b_q|R^q`$ for integer radii $`R\ge1`$. Having two positive arguments where $j$ takes values strictly above $3/2$ and below $-3/2$ respectively is open. It is dense even after fixing finitely many coefficients. Indeed truncate an entire series far enough to approximate at any finite list of radii and retain the fixed entries. Add a positive term of higher weight small enough for the desired accuracy there. Farther out it gives a value above $3/2$. Add a still higher negative term sufficiently small to preserve that inequality and the approximation. Eventually this last term wins.

**Random signs.** Fix infinitely many nonzero magnitudes giving an entire series and choose independent fair signs. Then almost surely both ends are singular. In fact, with probability one, for every integer $`k\ge0`$,
```math
 \limsup_{s\to\infty} j(s)/s^k=+\infty,\qquad
 \liminf_{s\to\infty} j(s)/s^k=-\infty .
```
To prove this, the estimate of section 3 and a nonzero term of degree above $k$ imply $`\limsup |j(s)|/s^k=\infty`$. Otherwise the maximum on $[0,R]$ would be $O(1+R^k)$. At least one sign thus works simultaneously for all $k$, since the requirements for each sign become stronger with increasing $k$. The two events are measurable using rational arguments and unchanged by any finite sign changes, which add only a polynomial. Each is a tail event and has probability zero or one by [Kolmogorov's zero-one law](https://liyingli-math.github.io/teaching/mat8030-2024f/Kolmogorov1933.pdf#page=81). Equivalently each event is independent of every finite cylinder and hence of itself by extension to the generated sigma field. Sign symmetry gives equal probabilities, so both are one. The conclusion survives any finite number of prescribed signs.

The random-sign rule is an additional mathematical experiment. The arithmetic and field equations supply no such probability law.

Run `python3 -I -B metric/check_barrier.py` for [checks](check_barrier.py) and [output](barrier_results.txt).
