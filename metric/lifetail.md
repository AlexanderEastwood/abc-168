# A weak infinite wave can change a clock by more than any power

In the [single-mode experiment](lifetime.md) the weak-wave exponent is $1/q$. What if the allowed frequencies have no upper limit?

**With all slopes negative at the common zero, the highest occupied weight sets the weak-wave exponent, and the lowest sets the strong-wave exponent.** With infinitely many occupied weights the deficit in proper time tends to zero more slowly than every positive power of the amplitude. In this limit the rescaled trajectories follow a universal reflection law. It fixes the leading numerical constant, independently of how rapidly the wave coefficients decrease.

See [what the lifetime can identify under coefficient bounds](scan.md) and [how a tidal curve can recover the whole profile](curve.md).

## 1. Result and assumptions

Use the normal clock of [the full-chart model](barrier.md#1-the-scope-of-the-result) at $Y=0$, with boost one, $`\dot u(0)=1`$ and the prescribed Einstein–Hopf equations. For a fixed entire series
```math
 J(s)=\sum_q b_q s^q,\qquad b_q\ge0,
```
with at least one nonzero coefficient on the positive Pell weights, take $j(s)=A J(s)$, $A>0$. Thus every occupied sinusoid vanishes with negative slope at the clock. Only the scalar amplitude $A$ is varied. The smooth full continuation and its causality qualifications are the same as in [the singularity test](escape.md). In particular, a claim about the lifetime to a singular end uses a global extension of a local solution.

Let $S=S(A)>0$ be the unique root of $A J(S)=1$. Let $`q_-`$ be the least occupied weight. If there is a largest one call it $`q_+`$, otherwise put $`q_+=\infty`$. In this family
```math
 \begin{aligned}
 \pi\sqrt2-\tau_*(A)&\sim C_{q_+}/S(A) &&(A\downarrow0),\\
 \tau_*(A)&\sim L_{q_-} S(A) &&(A\to\infty).
 \end{aligned}
```
The finite-index constants are the positive numbers of [the pure-mode theorem](lifetime.md#1-experiment-and-result). The new one satisfies
```math
 \boxed{\quad 1.1927524\lt C_\infty=\lim_{q\to\infty}C_q<1.1927525.\quad}
```
The limit is along the allowed weights. At fixed $`q_+<\infty`$ the weak-wave term is asymptotic to $`C_{q_+}(A b_{q_+})^{1/q_+}`$. At the strong end it is $`L_{q_-}(A b_{q_-})^{-1/q_-}`$ for the lifetime. These follow by the first or last monomial dominating $J(S)$ at the respective extreme. If $`q_+=\infty`$, then $`1/S\to0`$ but for any $`\eta>0`$ one can choose an occupied $`q>1/\eta`$. Then
```math
 1/S\ge (A b_q)^{1/q},\qquad
 (\pi\sqrt2-\tau_*(A))/A^\eta\longrightarrow\infty .
```
[Section 7](#7-exactly-what-the-weak-wave-measurement-retains) gives a complete criterion for matching leading weak-wave deficits of infinite spectra. Even spectra with disjoint tails can match.

The number $`\pi\sqrt2`$ is the zero-wave chart time from [the background calculation](lifetime.md#2-why-the-small-amplitude-limit-needs-a-different-light-ray).

## 2. Scaling the wave

Write $h=1/S$ and
```math
 J_A(y)= A J(Sy)=\sum_q \beta_q y^q,qquad
 \beta_q=A b_q S^q,\qquad \sum_q\beta_q=1 .
```
At large $A$, $`S\to0`$, so $`J_A`$ tends to $`y^{q_-}`$ with every fixed number of derivatives on bounded sets. This follows also by writing $`J_A=J(Sy)/J(S)`$ and canceling $`S^{q_-}`$ in the two series. Apply [the strong-wave scaling](impostor.md#2-a-scaling-that-matches-actual-lifetimes) with physical time divided by $S$. The squared speed in the rescaled problem is $-S^2$. Its incoming data and equations extend smoothly to the pure null limit, including as functions of $S$. The limiting positive root is a stable fixed point in the nodal equations. The same late-section integration gives convergence of the rescaled lifetime to $`L_{q_-}`$.

At small $A$, $`S\to\infty`$. Use $r=hu$, $`t=\log r`$, $`x=\log r+X=\log(s/S)`$, $W=dx/dt$, $z=1-W$ and put
```math
 j=J_A(\exp x),\qquad m=\partial_x j,\qquad
 \delta=z-j,\qquad c=uv/2-1,\qquad p=\frac{u}{8h\dot u}.
```
Primes mean $d/dt$. By the [nodal equations](escape.md#3-the-observer-launched-from-the-central-torus),
```math
 \begin{aligned}
 x'&=W,& W'&=-m+c(1-j-W),& p'&=-cp,\\
 2c'&=(8hp)^2+\delta(z-1),&
 \delta'&=mz-c\delta,&
 W^2+2c^2+(8hp)^2&=3-2j .
 \end{aligned}
```
In particular $`m\ge3j`$. The proper-time deficit divided by $h$ is
```math
 8\int_{-\infty}^{\infty}(p_b-p)\,dt,\qquad
 p_b=\frac{r}{r^2+8h^2}.
```

For the incoming range $`r\le r_0`$ use the [integral equations at small radius](lifetime.md#3-uniform-control-at-the-incoming-end), replacing $qjz$ by $mz$. Their contraction and bounds hold uniformly over all probability weights $`\beta_q`$ using the exponents $3,6,6$ in place of $q,2q,2q$ in the weighted norms. Indeed for $`y=\exp x`$ small,
```math
 j\le y^3,\qquad m\le3 y^3,\qquad \partial_xm\le9 y^3 ,
```
by taking the maximum of each summand's multiplier $q^d y^q$ over $`q\ge3`$, $d=0,1,2$. This gives $`|p-p_b|=O(r^5)`$ uniformly. At each fixed $`0\lt r\le r_0`$ the iteration converges to the corresponding limiting solution by dominated convergence. The actual nodal trajectories reach every finite $`t`$: the threshold $j=3/2$ bounds $x$ above and the [signed barrier argument](barrier.md#2-a-sufficient-condition-in-one-direction) applies.

For a finite highest weight the limiting profile is $`y^{q_+}`$ on every bounded set. Ordinary continuous dependence and the positive-root stable neighborhood then give the weak-wave formula exactly as in [the integral limit](lifetime.md#5-passing-the-estimates-through-the-endpoint). No derivative estimate in $A$ is needed here.

## 3. An infinitely steep boundary

Suppose $`q_+=\infty`$. For each fixed finite index $q$, $`\beta_q\to0`$, since a higher occupied weight eventually dominates it. Thus $`J_A(y)`$ and its first two logarithmic derivatives tend to zero uniformly on $`0\le y\le b<1`$, whereas $`J_A(y)\to\infty`$ for every $y>1$. All that follows also applies to a sequence of single weights $`q\to\infty`$ in the **limiting null system**, meaning $h=0$ in the equations and $`p_b=1/r`$. This will identify the limit of $`C_q`$.

For $`t<0`$ fixed the incoming limit and ordinary continuation give
```math
 x(t)\to t,\qquad W(t)\to1,\qquad c(t)\to1,\qquad p(t)\to\exp(-t).
```
Indeed this is the zero-profile solution on $`x<0`$. We will show that the limiting motion thereafter is confined to $`x\le0`$ with elastic reflection of $W$ at zero.

**Uniform bounds.** We have $`\delta\ge0`$ by $`\delta'=mj+(m-c)\delta`$ and the incoming condition. For $h>0$ a positive homogeneous solution for this linear equation along the solution is proportional to $r$ at the incoming end, and $`\delta=O(r^6)`$. For the limiting null pure profiles the assertion follows from [the sign argument](lifetime.md#4-the-limiting-orbit-and-the-sign-of-the-correction).

For all sufficiently small $h$ we have $c>7/10$ on $`t\ge-1`$. Here are details to handle the nonzero speed term. At $t=-1$ put
```math
 \eta=|1-c(-1)|+(8h p(-1))^2+h .
```
This tends to zero. While $c>7/10$ the speed term is at most $`\eta`$ since $p$ decreases. At any first contact $`c-1+\delta/4+\eta=0`$ we have $`c\le1-\eta`$, hence $`\delta\le z^2/2`$ by the constraint. The derivative of the left side is positive. In fact when $`0\lt z\le3/2`$, $`jz\ge(2-z)\delta`$, so
```math
 4c'+\delta'\ge\delta\big(2(z-1)+3(2-z)-c\big)>0 .
```
For $z>3/2$ use $`2(z-1)>1\ge c`$ directly. Here $`\delta>0`$ for nonzero waves. At a first contact $c=7/10$ with the previous bound intact, $`\delta\ge4(3/10-\eta)>1`$, so $c'>0$ as well. This proves the claim. For the varying pure null limit the bound $c>3/4$ already holds. In particular $p$ has a common integrable upper bound at $`+\infty`$.

**Taking limits.** On each compact time interval from $-1$ onward, $x,c,p$ are bounded and equicontinuous by the displayed system. The velocity $W$ is bounded and has a uniform upper derivative bound $`W'\le C`$ because $`m\ge0`$. Thus after extraction $x,c,p$ converge uniformly on compact intervals, and $W$ converges almost everywhere to a function of locally bounded variation. For example, take subsequences on the rationals for the monotone functions $W-Ct$, then use their one-sided limits at all continuity points. Take a diagonal subsequence on increasing compact intervals.

The integral of $m$ on each such interval is bounded independently of the profile by the equation for $W'$. Hence $`j\to0`$ in the integral norm there. To see this, split at a fixed large weight $N$. The terms of weight less than $N$ vanish uniformly because $x$ is bounded above and their coefficients vanish. The rest sum to at most $m/N$. We can also take $`j\to0`$ almost everywhere by further extraction.

Write $x,W,c,p$ now for limiting functions. Since $`j\le3/2`$, growth of the profile above one forces $`x\le0`$. Passing to the limit in the integrals for $x,p$ and in the constraint gives
```math
 x'=W,\qquad p'=-cp,\qquad W^2+2c^2=3
```
almost everywhere. In particular $W^2$ has a continuous representative. On $`x<0`$ we have smooth evolution
```math
 W'=c(1-W),\qquad c=\sqrt{(3-W^2)/2},
```
by uniform vanishing of $j,m$ away from the boundary. At a hit of $x=0$ with positive incoming speed $a$, the left and right velocities exist by bounded variation. Their magnitudes agree by continuity of $W^2$. The right velocity cannot be positive since $`x\le0`$, so it is $-a$. The motion immediately reenters the interior. This argument starts at $t=0$ with incoming speed one.

## 4. Computing the reflection law

After a reflection with $W=-a$, $`0\lt a\le1`$, the free motion reaches the next reflection with incoming velocity $b$ determined by
```math
 \int_{-a}^{b}\frac{w\,dw}{(1-w)c(w)}=0,\qquad
 c(w)=\sqrt{(3-w^2)/2}.
```
The integral is negative at $b=0$, strictly increasing for $`0\lt b<1`$ and positive at $b=a$, diverging there if $a=1$. The positive side outweighs the negative side of the same length because $c$ is even. Thus $`0\lt b\lt a`$. The elapsed time in $t$ and the new value of $p$ are
```math
 T(a,b)=\int_{-a}^b\frac{dw}{c(w)},\qquad
 p_{\rm next}=p_{\rm start}\frac{1-b}{1+a}.
```
The first formula uses the zero-displacement identity in the time integral. The second follows since $p/(1-W)$ is constant between reflections. In particular the integral of $p$ on this interval is $`p_{\rm start}T(a,b)/(1+a)`$.

There is no accumulation of reflections at finite $t$. Indeed if the decreasing speeds tend to zero, expansion of the displacement integral gives $a^2-b^2=O(a^3)$ and hence $`b\ge a-Ca^2`$ near zero. Thus the reciprocals grow at most linearly in the reflection count, while $T(a,b)$ is bounded below by a constant times $a$. Their sum diverges. A positive limiting speed would also give divergence. This determines a unique limiting motion at all finite times, so the full family converges in $x,c,p$ without subsequence choices.

By the two integrable bounds of sections 2 and 3 the rescaled deficit converges to
```math
 C_\infty=8\int_0^\infty(\exp(-t)-p(t))\,dt .
```
In the limiting trajectory $`1\le c\le\sqrt{3/2}`$ with strict lower inequality between hits. Hence this constant is positive. The argument applies to both families of section 3, proving both asserted limits. Reflections belong to the limiting equations. Each original wave gives a smooth trajectory before its singular endpoint.

## 5. Exact certificate for the number

For $`|w|\le1`$ use $`y=w/(1+\sqrt{1-w^2/3})`$. Let
```math
 U(v)=\sum_{n\ge0}\frac{v(2v^2/3)^n}{2n+1},\qquad
 B(y)=\sum_{n\ge0}\frac{y(-y^2/3)^n}{2n+1}.
```
For the return calculation only the convergent range of these series is needed. With $w=2y/(1+y^2/3)$ the displacement primitive, vanishing at zero, is
```math
 2\sqrt{2/3}\left[U\left(\frac{y}{1-y}\right)-B(y)\right].
```
The time primitive for $dw/c(w)$ is $`2\sqrt{2/3} B(y)`$. Both follow by differentiation. On the positive branch the displacement primitive increases strictly. On the negative branch its value increases with the magnitude of the negative velocity.

The [checker](check_lifetail.py) brackets 50 successive reflections by monotone bisection and outward rational bounds. It checks the series ratios and uses a geometric tail bound. After a reflection of speed $a$, all later speeds have magnitude at most $a$. Thus the remaining integral of $p$ lies between $`p\sqrt{2/3}`$ and $p/c(a)$. These bounds suffice for the interval above.

Run `python3 -I -B metric/check_lifetail.py` for the [recorded output](lifetail_results.txt).

## 6. A clock signal carrying the recurrence of the middle move

For any infinite support as in section 1 there is an explicit leading formula without solving for $S$. Put $`L=\log(1/A)`$ and
```math
 M(L)=\min_{q\,\colon\, b_q>0} \frac{L-\log b_q}{q},\qquad
 D=\pi\sqrt2-\tau_*(A).
```
Then $`D\sim C_\infty\exp(-M(L))`$ as $`A\downarrow0`$. Entire convergence ensures $`-(\log b_q)/q\to\infty`$ on the support, so the minimum is attained. Testing arbitrarily large fixed weights gives $M=o(L)$. At $`\log S=M`$ at least one term of $A J(S)$ is one. At $`\log S=M-\epsilon`$ for any fixed $`\epsilon>0`$, every term is at most $`\exp(-\epsilon q)`$ and each fixed term tends to zero since $M=o(L)$. Hence the sum tends to zero, proving $`\log S(A)=M+o(1)`$. Section 1 gives the formula.

Multiplying the coefficients on the same support by $`\exp(o(q))`$ leaves $D$ unchanged to leading relative order. Indeed the minimizing indices of both profiles tend to infinity since $M=o(L)$. Evaluating each minimum at the other's minimizing index bounds their difference by $o(1)$. Thus even unbounded coefficient ratios such as $`\exp(\sqrt q)`$ can be invisible at this precision.

Take the explicit entire profile $`b_q=\exp(-q^2)`$ on every weight of [the Pell ladder](ladder.md#1-the-same-integer-matrix). This coefficient law is an extra choice. The index spacing comes from the matrix shared with the middle triangle move. Write $`\rho=3+2\sqrt2`$ for its larger eigenvalue and put
```math
 d(L)=\mathrm{dist}\left(\tfrac12\log L+\log 2,
             (\log\rho)\mathbb Z\right).
```
Then
```math
 \boxed{D\sim C_\infty \exp\left(-2\sqrt L\cosh d(L)\right).}
```
Thus $`\log(1/D)/\sqrt L`$ follows a repeating curve with vanishing error. Its period in $`\log L`$ is $`2\log\rho`$ and its limiting low and high values are $2$ and $`2\sqrt2`$. In this model one clock can carry a signature of the arithmetic spacing when the experiment is repeated at different amplitudes.

Here $`M=\min_q(q+L/q)`$, so
```math
 M/\sqrt L=2\cosh\!\left(\min_q |\log q-\tfrac12\log L|\right).
```
By the recurrence $`q_n=(\rho^n+\rho^{-n})/2`$ for $`n\ge1`$. The log weights differ from $`n\log\rho-\log 2`$ by $`\log(1+\rho^{-2n})`$. The nearest indices in either sequence satisfy $`n\log\rho=\tfrac12\log L+O(1)`$ because both sequences have bounded gaps. Hence at either minimizing index the spacing error is $O(1/L)$. The two minimum distances differ by at most that amount, so $`M=2\sqrt L\cosh d(L)+O(L^{-1/2})`$.

The extremes follow from $`2\cosh((\log\rho)/2)=\sqrt\rho+1/\sqrt\rho=2\sqrt2`$. For a finite check, the leading envelope $`M/\sqrt L`$ reaches a local peak at $L=ab$ for each pair of adjacent weights $a,b$. Its square there is $(a+b)^2/(ab)=8-8/(ab)$ by the recurrence. If only even indices are occupied the very same calculation replaces $`\rho`$ by $`\rho^2`$ and the high value becomes $6$. This sensitivity to the occupied spectrum limits any inference about nature.

**Can the two extremes determine which modes are present?** Even the full leading formulas at both ends can miss infinitely many modes. Start with the even-index profile above. Add any subset of the odd indices $`n\ge3`$ with coefficients $`\exp(-5q_n^2)`$. The least occupied weight and coefficient are unchanged, so the strong-wave asymptotic stays the same. For an added $`q=q_n`$ let $`a=q_{n-1}`$ and $`b=q_{n+1}`$. The recurrence gives $a+b=6q$ and $ab=q^2+8$. Then
```math
 \min(a+L/a,b+L/b)-L/q
 \le a+b-ab/q=5q-8/q<5q.
```
Indeed the left side increases up to $L=ab$ and decreases thereafter. Hence none of the new terms ever lowers $M(L)$, and the weak-wave deficits have ratio tending to one as well. Finer measurements may still distinguish these profiles.

## 7. Exactly what the weak-wave measurement retains

There is a simple test for when two infinite spectra have the same leading deficit. Plot each occupied weight $q$ horizontally against its cost $`w_q=-\log b_q`$ vertically. Stretch a taut string **under** the points to obtain their lower convex boundary $H(x)$. We only use it at large $x$. For two such spectra, with the same fixed launch convention,
```math
 \boxed{\displaystyle
 \limsup_{A\downarrow0}\log\frac{D_2(A)}{D_1(A)}
 =\limsup_{x\to\infty}\frac{H_1(x)-H_2(x)}{x}.}
```
One may take $x$ continuous or restrict to the Pell weights. In particular the leading deficits agree to vanishing relative error exactly when the two lower boundaries differ by $o(x)$. An isolated displacement of a point already above the string may have no effect at all.

The construction uses standard convex duality. See [Boyd and Vandenberghe, section 3.3](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf#page=108) for background on conjugation. Here is a direct proof. For $x$ above the first weight set
```math
 H(x)=\max_{L\in\mathbb R}\{x M(L)-L\}.
```
The maximum exists. The expression tends to minus infinity at both ends by testing the first weight and any occupied weight above $x$. The minimum defining $M$ uses only finitely many candidates locally by the convergence assumption. Each line of slope $M(L)$ and intercept $-L$ lies under every data point, and increasing the slope of any such lower line until a point is met gives precisely this slope. Thus this is the lower convex boundary. More explicitly at a maximizing $L$, the one-sided derivatives in $L$ require that $x$ lie between the smallest and largest active weights in $M(L)$. Linear interpolation between those points realizes $H(x)$. Maximizing $L$ therefore tends to infinity with $x$, since active weights stay bounded for $L$ bounded above.

By section 6 the left side is $`\limsup_{L\to\infty}(M_1-M_2)`$. Choose an active weight $q$ of the second spectrum at $L$. It tends to infinity and $`H_2(q)=qM_2(L)-L`$, while $`H_1(q)\ge qM_1(L)-L`$. This proves one inequality even on the discrete ladder. Conversely choose a maximizing $L$ for $`H_1(x)`$ and use $`H_2(x)\ge xM_2(L)-L`$. This proves the reverse inequality on the larger continuous domain. Interchanging the two experiments gives the criterion.

**Even completely different tails can agree.** Give both spectra the same first mode $`q_1=3`$ with coefficient one. For $`n\ge2`$ use $`b_{q_n}=n^{-q_n}`$, retaining just even indices in the first and just odd ones in the second. Both series are entire. At an omitted index $n$ sufficiently large, interpolate the neighboring costs $`q_{n\pm1}\log(n\pm1)`$. Dividing by $`q_n`$ gives a convex combination of the two logarithms, at most $`\log n+O(1/n)`$. At a retained index the cost divided by the weight is exactly $`\log n`$. Hence at each active weight of either spectrum the other boundary exceeds its cost by at most $`o(q_n)`$. The first inequality of the proof in both directions gives $`D_2/D_1\to1`$. The strong-wave lifetimes agree to leading order too. No shared tail is necessary.

**When the spacing is detectable.** For the full Gaussian choice in section 6 the lower boundary at each $q$ is $q^2$ by convexity. If another infinite profile satisfies $`b_q\le\exp(-q^2)`$ and omits an unbounded list of weights, its boundary at each sufficiently large missing $q$ lies at least $(q-a)(b-q)$ above $q^2$, where $a,b$ are the two nearest ladder neighbors. The line through $(a,a^2),(b,b^2)$ lies below every other allowed point. Since $(q-a)(b-q)=4q^2-8$, the ratio of the full to sparse deficits is unbounded. Conversely for the even spectrum with the insertions of section 6 the coefficient 5 in the exponent is sharp. Replacing it by any fixed $`0<\gamma<5`$ at infinitely many odd weights gives $`M_{\rm added}\le(\gamma+1)q+8/q`$ at $L=ab$ where $`M_{\rm even}=6q`$. The ratio of the augmented to even deficits is unbounded as well.
