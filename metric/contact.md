# Can two different waves hide from a clock until the very end?

A [single wave and a mixture](impostor.md) can have exactly the same lifetime, leading tidal divergence and several other limiting measurements. Is their difference smaller than **every** power of the remaining time?

**No, under the conditions below.** A scalar tidal measurement suffices. There is no need to assume a common node or an expansion in powers of time. On bounded families with a fixed maximum number of modes and known lifetime (or [common elapsed times](#5-sampling-without-knowing-when-the-fall-ends)), a finite number of exact readings in a sufficiently narrow late window determines the entire wave up to reflection.

The argument gives an existence result. It supplies neither a small number of readings nor practical precision guarantees. The assumptions include the [Einstein–Hopf model](pell.md#2-one-fixed-model-with-unbounded-orders), its continuation and the launch normalization. A clock alone measures proper time. The experiment also needs the trace of the tidal tensor.

At a shared node, [explicit sampling times and reconstruction orders](subleading.md) are available under extra hypotheses.

## 1. Statements

Use the [normal central launch and marked coordinates](phase.md#1-what-is-fixed-and-what-is-recovered) in the fixed Pell model with no constant curl. Write $`\Delta=\tau_*-\tau`$ for the remaining proper time to a finite endpoint and $T$ for the timelike unit tangent. Observe
```math
 F(\Delta)=\Delta^2\mathrm{Ric}(T,T).
```
Compare launches with **equal given lifetime** $`\tau_*`$. They can be in different waves. Mark each launch as $X=Y=0$ and normalize the initial $`ds/d\tau=1`$. Reconstruction uses only $`\mathrm{Ric}(T,T)`$ and gives phases relative to this mark. Keep the scaled states of section 2 bounded at late times. This includes the tuned clocks in [the stability theorem](stability.md) and the normal clocks in [the matched mixtures](impostor.md).

* For any pair of smooth global profiles, even infinite sums, if $`F_1-F_2=o(\Delta^k)`$ for every positive integer $k$, the waves coincide up to the reflection $`C(s,Y)\mapsto-C(s,-Y)`$. Thus matching all orders of an endpoint expansion, when it exists, suffices.
* If each wave has at most $N$ modes, there is a **single finite integer $m(N)$** independent of their weights and coefficients. On any class with common bounds on the finite state in section 2 throughout a late interval, equality at any $m(N)$ distinct instants in that interval within a sufficiently short span of $`-\log\Delta`$ gives the same conclusion. The permitted span depends on the bounds, including the frequency bound. The count is not claimed optimal.
* More quantitatively, there is a fixed sufficiently small step $h>0$ and a finite $L>0$ such that for two inequivalent waves, for all sufficiently small $`\Delta>0`$,
```math
 \max_{0\le i\lt m}\big|F_1(\Delta\exp(-ih))-F_2(\Delta\exp(-ih))\big|
 \ \ge\ c_{12}\Delta^L,\qquad c_{12}>0 .
```
Here $i$ is an integer index. The constant $`c_{12}`$ can depend on the two waves. For an infinite pair the integer $m$ and the other constants can also depend on that pair. In particular, for arbitrary infinite profiles this does not exhibit a finite universal schedule. Even in the finite class the signal bound can be extremely small.

## 2. An autonomous equation in logarithmic time

On the cover use $`\xi=\log u`$ once $u>0$. Use a prime for $`d/d\xi`$. Let
```math
 s=\exp(X+\xi),\qquad V=(X',Y')^\top,\qquad
 e=\frac{u}{\dot u}=\frac{d\tau}{d\xi},\qquad c=uv/2-1,\qquad
 \rho=\Delta/e .
```
The dot denotes proper-time differentiation. Initially $`\dot u=1`$ and it stays positive by [the geodesic equations](phase.md#2-the-geodesic-and-the-proper-time-powers). With the rotation $R(a,b)=(-b,a)$, write
```math
 Q=sC(s,Y),\qquad \partial_x=s\partial_s,\qquad
 M=R(\partial_x Q,\partial_Y Q)^\top .
```
The cover curl and one-form have components $Q/u$ and $M/u$. The [scaled angular equations](stability.md#2-the-full-equations-near-the-orbit), together with normalization, give
```math
 \begin{aligned}
 s'&=(1+V_1)s, &Y'&=V_2,\\
 e'&=-ce, &\rho'&=c\rho-1,\\
 V'&=-c(V+M)-\partial_x M-Q R(V+M/2),\\
 2c'&=1-c^2+Q^2/4+(e^2+|V|^2+2M\cdot V)/2 .
 \end{aligned}
```
In particular the last equation follows by differentiating $uv/2-1$ and using $`2\dot u\dot v=1+|V/e|^2+(Q^2-v^2 u^2)/(2e^2)+2M\cdot V/e^2`$. There is no division by $c$. Put $`t=-\log\Delta`$ in the model units. Then $`d/dt=\rho\,d/d\xi`$. The output is
```math
 F=\tfrac12 \rho^2(e^2+|V|^2).
```
It follows from [the Ricci formula](phase.md#2-the-geodesic-and-the-proper-time-powers). The state needed for a fixed profile consists of $s,Y$ modulo its angular period, $`V,e,c,\rho`$, with only $Y$ periodic. The boundedness assumption means containment in a compact subset of their analytic domain, allowing zero values of $`s,e,\rho`$ in the closure. In particular the [tuned fall](stability.md#3-why-adjusting-the-angle-suffices) has $s$ converging to a positive number, $`V\to(-1,0)`$, $`e\to0`$, $`c\to c_*>0`$ and $`\rho\to1/c_*`$.

For a smooth global profile the vector field in $t$ is real analytic. Indeed the Fourier series has terms $s^q$ times a sinusoid of frequency $`\sqrt{q^2-1}`$ in $Q$. Bounded Fourier coefficients at any fixed large radius bound the two amplitudes by a constant times that radius to power $-q$. Choosing the radius sufficiently large gives absolute local convergence even for complex $s,Y$ near any compact real set. The same argument works for a local profile when a larger radius than all visited $s$ is available.

**Finite profiles.** There is a more useful polynomial system. For each mode include the constant $q$ and variables $`A_q=s^q f_q(Y)`$ and $`B_q=s^q f'_q(Y)`$ where $`f_q`$ denotes its sinusoid. They obey
```math
 A_q'=q(1+V_1)A_q+V_2 B_q,\qquad
 B_q'=q(1+V_1)B_q-(q^2-1)V_2 A_q .
```
Use $`Q=\sum A_q`$, $`M=\sum(-B_q,q A_q)^\top`$ and $`\partial_x M=\sum q(-B_q,q A_q)^\top`$. Omit $s,Y$ from the state. With $`V,e,c,\rho`$ this gives $5+3N$ real coordinates, padding by zero amplitudes if needed. A common bound for this finite state includes bounds on all the $q$. The equations in $t$ and output are rational-coefficient polynomials in these coordinates, exactly the same for all lists of that length. The multiplicative time factor $`\rho`$ is important here.

## 3. Why finitely many derivatives control the difference

Take the product of the two state systems in the same $t$. Let $`f_0`$ be the output difference as a function on this product. Let $`f_{i+1}`$ be the derivative of $`f_i`$ along the product vector field, so on any paired trajectory $`f_i(t)=d^i f_0(t)/dt^i`$. Keep the notation $`f_i`$ for the restricted functions as well.

For at most $N$ modes the increasing chain of ideals generated by
```math
 (f_0),\quad (f_0,f_1),\quad (f_0,f_1,f_2),\ldots
```
stops in the polynomial ring by the Hilbert basis theorem. Thus at some $`m=m(N)\ge1`$,
```math
 f_m=\sum_{i=0}^{m-1}a_i f_i
```
with polynomial $`a_i`$. The same identity handles all the waves because the weights are coordinates of the universal system. The use of ideals of successive derivatives is classical in polynomial differential systems. See [Ghorbal and Platzer](https://www.lfcps.org/pub/diffradicalinv.pdf#page=6). Here we need control as a trajectory approaches an endpoint.

For two fixed analytic profiles the corresponding identity holds locally with analytic coefficients, by the Noetherian property of convergent power series. See [Wehler, Theorem 4.13](https://www.math.lmu.de/~wehler/20190530_Stein_Manifolds_script.pdf#page=131). One can work in complexified local coordinates and take real parts on the real domain. A short proof is as follows. Given a nonzero ideal choose an element $g$ made regular in the last variable $z$ by a linear change of coordinates, so on that axis it starts with $z^d$ after normalization. Division of any analytic germ by $g$ leaves a polynomial in $z$ of degree below $d$ with analytic coefficients in the other variables. Indeed in a sufficiently small polydisk of last radius $r$, making the other radii small enough gives $`\|g-z^d\|\lt r^d`$ for the sum of absolute coefficients weighted by the polyradii. The space of series with finite such norm is complete. If $P$ discards powers below $d$ in $z$ then divides by $z^d$, the quotient for a germ $h$ is the unique fixed point of $`b\mapsto P(h-(g-z^d)b)`$ by contraction, shrinking the radii to accommodate $h$. Remainders of ideal elements belong to the ideal. Their coefficient vectors form a submodule over the ring in one fewer variable, finitely generated by induction on the variable count and the number of vector entries. For the latter project to one coordinate and use the kernel. Together with $g$ these finitely many remainder generators suffice.

Cover the compact closure of the late paired trajectory by finitely many smaller charts with bounded coefficients. Differentiate each local identity as needed to use the maximum $m$ of the local orders. All coefficients needed in the differentiated identities stay bounded on the smaller charts. Thus in either setting for some finite $`L\ge1`$ we have the pointwise estimate
```math
 U=(f_0,\ldots,f_{m-1}),\qquad
 \|U'\|_\infty\le L\|U\|_\infty ,
```
where here and in the rest of the argument the derivative is in $t$. Integrating the inequality in both directions gives
```math
 \exp(-L|t-t_0|)\|U(t_0)\|_\infty
 \le\|U(t)\|_\infty\le
 \exp(L|t-t_0|)\|U(t_0)\|_\infty .
```

## 4. From derivatives to readings

Suppose $`f_0`$ vanishes at $m$ distinct times in an interval of width $`b<1/L`$. Repeated Rolle gives a zero of every entry of $U$ there. By integration,
```math
 \sup\|U\|_\infty\le bL\sup\|U\|_\infty,
```
so all entries vanish on that interval. The same conclusion is immediate at any one zero for $m=1$ by the two-sided estimate.

For the quantitative statement, take $m$ readings with spacing $h$ in $t$, starting at $`t_0`$. Their vector is the matrix $`((ih)^j/j!)_{0\le i,j\lt m}`$ applied to $`U(t_0)`$, plus an error of norm at most
```math
 \frac{(mh)^m}{m!}\,L\exp(Lmh)\|U(t_0)\|_\infty .
```
This follows from Taylor's theorem and the bound on $`f_m`$. For $`0\lt h\le1`$ the inverse matrix has norm at most $`C_m h^{1-m}`$ by the fixed Vandermonde matrix at integer points. Thus a sufficiently small fixed $h$ makes the error after inversion at most half of $`\|U(t_0)\|_\infty`$. The largest reading difference is at least a positive constant times $`\|U(t_0)\|_\infty`$. Fix a reference time in the bounded tail and use the two-sided estimate from there to $`t_0`$. This proves the power bound with $`\Delta=\exp(-t_0)`$ whenever the derivative vector is nonzero at the reference time.

Finally, if $U$ vanishes anywhere on the tail, the records agree on a whole interval. Real analyticity along the two geodesics extends this equality to every interior time back to launch. Equality of endpoint times is used here to compare identical elapsed times. The [launch reconstruction theorem](phase.md#1-what-is-fixed-and-what-is-recovered) identifies the two profiles up to reflection. This proves every claim in section 1. Without the bounded analytic state, super-fast invisibility is possible in other systems, for example $`f(t)=\exp(-\exp t)`$ generated by $`x'=x,\ f'=-xf`$ with unbounded $`x=\exp t`$.

## 5. Sampling without knowing when the fall ends

When the instruments report **elapsed** proper time from launch, even the common lifetime input can be dropped for finite sampling. Fix a common reference instant $`\tau_c`$ later than the observations. It need not be reached by either trajectory. Throughout the comparison replace $`\Delta`$ by $`\tau_c-\tau`$ and $`\rho`$ by $`(\tau_c-\tau)/e`$. The equation $`\rho'=c\rho-1`$ is unchanged. Equality of the raw tidal traces at the same elapsed time is equivalent to equality after multiplication by the common $`(\tau_c-\tau)^2`$.

Thus the same $m(N)$ works on any regular observation interval with $u>0$ and common bounds on the modified polynomial states. For example, bound the other coordinates and bound $e$ away from zero on a fixed window, and take a fixed reference just beyond it. No endpoint or singularity is required. If the last reading is at least $D>0$ before the reference, an elapsed span $b$ with $`\log(1+b/D)<1/L`$ suffices. The proof above gives agreement on an interval and then all the way back to launch, hence identical waves up to reflection.

Alternatively, for two bounded late trajectories of possibly different lifetime use the earlier endpoint as the reference. The modified $`\rho`$ is no larger than its original value in either system. The bounds apply on the common sampled interval and a lower bound on the time still available there suffices. The observer need never supply the exact endpoint. This reasoning uses synchronized elapsed times. Comparing records indexed separately by time **remaining** as in section 1 still uses the equal-lifetime hypothesis.

Run `python3 -I -B metric/check_contact.py` for [rational checks](check_contact.py) and [output](contact_results.txt). The finite-count and all-orders assertions use the proof. The checks do not compute a practical value of $m(N)$.
