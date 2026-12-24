# The price of reading a high mode in free fall

[One exact scalar history](phase.md) identifies a Pell wave up to reflection. Here we give the observer two initially marked angular axes and measure two mixed Ricci components. That makes a different experiment in which the precision cost can be bounded **uniformly even with infinitely many unknown modes**. For a wave of power $98$, halving the transverse span costs a factor of $2^{98}$ in the precision scale. Yet the **number of readings** can stay small.

## 1. Experiment and sharp error rate

Use [the same normalized launch and notation](phase.md#1-what-is-fixed-and-what-is-recovered). Fix $`M,\rho>0`$. Allow every sequence of coefficient pairs $`\theta_j=(a_j,b_j)`$ with
```math
 |\theta_j|\le M\rho^{-j}.
```
We also consider a finite class where only the first $N$ powers are allowed. On the open strip $`|s|<\rho`$ these define smooth solutions. Observe over exact proper times $`0\le\tau\le T`$ with unit velocity $V$. Let $`F_1,F_2`$ be parallel transports of the two marked angular unit vectors at launch. At each chosen time the measurement is the two-vector
```math
 R_a(\tau)=2\mathrm{Ric}(V,F_a),\qquad a=1,2
```
with arbitrary additive error of Euclidean norm at most $`\varepsilon`$ at each time. The initial normalization and frame transport are treated as exact. Use the smallest transverse span reached by the models in the chosen class,
```math
 h(T)=\min_{\theta} s_\theta(T)=T+T^3/24+O(T^4).
```
This is a quantity in the error law. The observer need not measure $s$.

For all sufficiently small $T>0$ the optimal worst-case error for any allowed coefficient pair satisfies
```math
 \boxed{\displaystyle
 \mathcal E_j(T,\varepsilon)\ \asymp\ \min\!\left(M\rho^{-j},\frac{\varepsilon}{(j+1)h(T)^j}\right).}
```
Both constants and the short-time threshold depend at most on $`M,\rho`$ in these units. They are independent of the mode, duration, error level and cutoff. The guarantees concern deterministic estimators. For fixed $j$, one may replace $h(T)$ by $T$ in the short-duration asymptotic. That substitution need not be uniform in $j$.

The lower bound holds even with a continuous record. For simultaneous upper bounds, sample at
```math
 \tau_j=T e^{-1/(3j)}
```
for successive allowed powers $j$. The finite class needs exactly $N$ such two-component readings for noiseless recovery, even allowing deterministic adaptive designs. In the infinite class, **any positive error level permits a finite schedule** achieving all the bounds. For fixed small $T$ the optimal deterministic worst-case count for simultaneous bounds as $`\varepsilon\to0`$ is
```math
 \frac{\log\log(1/\varepsilon)}{\log(3+2\sqrt2)}+O(1).
```
In the count the additive constant can depend on $`T,M,\rho`$ and the chosen error factor, taken large enough for the upper guarantee. The count assumes exact timing. The readings crowd together near $T$. This theorem gives no noise bound for the single-scalar experiment.

[Clock errors](timing.md) can hide a second mode even with perfect curvature readings. Most profiles can nevertheless [reveal their own clock](selftime.md) with exact data.

## 2. What the moving frame measures

Use the [geodesic equations](phase.md#2-the-geodesic-and-the-proper-time-powers) with $`\mu=1`$. Set $`K=\partial_v`$, $`E_i=\partial_{x^i}+A_i K`$ and $`B_{ia}=g(E_i,F_a)`$. Directly from the metric,
```math
 \nabla_V K=(vw/2)K,\qquad [E_1,E_2]=cK .
```
Thus $`g(K,F_a)=0`$ throughout the flight. Each $`F_a`$ has only $`E_i,K`$ components. Its inner products with the other transported vectors involve only its angular components, so $B$ is orthogonal. Since $`g(V,F_a)=0`$, the Ricci formula gives $`R=B^\top P`$. The Koszul formula gives $`g(\nabla_V E_1,E_2)=wc/2`$, so
```math
 \dot B=-(wc/2)JB,\qquad B(0)=I .
```
In particular for two profiles first differing at $j$, the proper-time data differ at order $j$ by
```math
 [\tau^j]\,\Delta R=-\Delta U_j(0)=(k_j\Delta b_j,-q_j\Delta a_j).
```
This follows immediately from the leading $`-w^2 A_u`$ force and the rotation equation. The exact inversion in this experiment needs no nonlinear phase comparison.

## 3. A bound that survives unknown lower and higher modes

Write
```math
 U(s,Y)=\sum_j s^j U_j(Y),\qquad y=(u,v,w,X,Y,B).
```
The equations have the form
```math
 \dot y=G(y,P,U,C),\qquad
 \dot P=-e^{2X}w^2 U_s(s,Y)+G_0(y,P,U,C),\qquad s=e^X u,
```
with smooth $`G,G_0`$ on a common neighborhood of the launch. All fixed profile derivatives there are bounded uniformly by the coefficient envelope, on taking $`|s|\le\rho/2`$. Solutions exist on a common short interval with $`w,\dot s`$ close to one. In fact $`P=O(\tau^2)`$, $`X=O(\tau^3)`$, $`v=\tau/2+O(\tau^3)`$ and $`\dot w=\tau/4+O(\tau^3)`$, giving the stated expansion of $s$. The minimum is attained by taking a coefficientwise convergent subsequence. The differentiated series converge uniformly there and the ODE solutions depend continuously on them.

Take any two models, using subscripts 1 and 2. Set
```math
 \begin{aligned}
 H&=s_1(T), &D&=\max_j q_j H^j|\theta_{1j}-\theta_{2j}|,\\
 E&=\|y_1-y_2\|_\infty, &L&=\int_0^T |P_1-P_2|\,d\tau .
 \end{aligned}
```
The maximum exists by the envelope. Constants below depend at most on $`M,\rho`$ in these fixed units. Write $`\Delta U=U_1-U_2`$ at a common argument, and likewise for $C$. Along model 1,
```math
 \int_0^T \left(|\Delta U|+|\Delta C|+(T-\tau)|\Delta U_s|\right)(s_1,Y_1)\,d\tau
 \ \lesssim\ H D\sum_j\frac1{j+1}\ \lesssim\ H D.
```
Indeed $`|U_j|\le q_j|\theta_j|`$, changing variable to $`s_1`$ has bounded Jacobian, and $`T-\tau\lesssim H-s_1`$. The derivative term uses $`\int_0^H (H-s)j s^{j-1}ds=H^{j+1}/(j+1)`$. The reciprocals are summable by the gaps. When comparing the two actual trajectories, evaluating model 2 at different arguments adds at most a constant times $E$ pointwise, including for its derivative $`U_{2,s}`$. Hence
```math
 E\lesssim H(E+D)+L,\qquad
 L\lesssim HD+H^2 E+HL .
```
For the first inequality integrate the $y$ equations. For the second, use $`L\le\int_0^T (T-\tau)|\dot P_1-\dot P_2|\,d\tau`$. Thus $`L+E\lesssim HD`$ for small $H$.

Let $`\delta`$ be the supremum of the norms of the differences of $R$ at the sampled times, taking $`\delta=0`$ for no samples. At each sample, $`|P_1-P_2|\le\delta+O(HD)`$ since $`P_i=B_iR_i`$. At time zero both velocities are known. Between any two such times, integration of the difference of the $`\dot P`$ equations now gives
```math
 \left|\int_{s_-}^{s_+} b(s)\,\Delta U_s(s,Y_1(s))\,ds\right|
 \le 2\delta+O(HD),\qquad b=e^{2X_1} w_1^2/\dot s_1=1+O(H).
```
Here $`s_\pm`$ are the endpoint values of $`s_1`$ and $`Y_1,b`$ are read along trajectory 1 using its increasing $s$. Only the proof changes variables. The actual samples are simultaneous in proper time.

### Separating one power with two successive readings

Suppose $D>0$ and a maximizing $j$ is among the sampled initial segment of powers. Use its time and the preceding time, starting from zero for the first power. Each endpoint for power $i$ satisfies
```math
 s_1(\tau_i)=H e^{-a_i/i},\qquad
 a_-=\frac{0.99}{3}\le a_i\le\frac{1.01}{3}=a_+ .
```
Indeed $`\dot s_1=1+O(H)`$ implies $`\log(H/s_1(\tau_i))=(1+O(H))\log(T/\tau_i)`$ uniformly by integrating $`\dot s_1/s_1`$.

Consecutive powers have ratio between $`R_0=29/5`$ and $8$, using $`j/\sqrt2\lt m_j\le j`$. Thus the interval width is $O(H/j)$. In the contribution of $j$, freeze $`Y_1`$ at the right endpoint and put $b=1$. The error is $O(HD)$ since $`|dY_1/ds|`$ is bounded and $`|\partial_Y\Delta U_j|\le k_j q_j|\Delta\theta_j|`$ with $`k_j/j`$ bounded. At any fixed $Y$, the map from $`\theta_j`$ to $`U_j(Y)`$ has singular values $`k_j,q_j`$. Therefore this contribution has norm at least
```math
 \frac{\sqrt8}{3}(e^{-a_+}-e^{-R_0 a_-})D-O(HD)>0.53D-O(HD).
```
Each other power $i$ costs at most $(1+O(H))D$ times $`(s_+/H)^i-(s_-/H)^i`$. Summing those factors over all other powers gives at most
```math
 1-e^{-a_+}+\frac{a_+}{R_0-1}
       +\frac{e^{-a_- R_0}}{1-e^{-a_- R_0(R_0-1)}}
 \ <\ 0.51.
```
The first term bounds the immediate predecessor $k$ if present. For still smaller powers use $`1-e^{-a_k i/k}\le a_+i/k`$ and sum the geometric series. For larger powers use $`i/j\ge R_0^n`$ at distance $n$, then $`R_0^n\ge R_0+(n-1)R_0(R_0-1)`$. The gap between $0.53$ and $0.51$ absorbs the $O(H)$ errors for a sufficiently short experiment. This proves $`D\lesssim\delta`$ whenever a maximizing power was sampled.

## 4. Why no estimator can improve the order

Any admissible fit to the noisy data differs from the true record by at most $`2\varepsilon`$ at each sample. If all powers are sampled we have $`D\lesssim\varepsilon`$. In the infinite class with $`\varepsilon>0`$, use just the initial segment through the last power for which
```math
 2M q_j(2T/\rho)^j>\varepsilon .
```
For small $T$ we have $`H\le 2T`$. If a maximizing power is omitted, then $`D\le\varepsilon`$ directly. Since $`H\ge h(T)`$, these bounds and the coefficient envelope give the claimed upper estimate.

For the other direction, take model 1 to minimize $`s_1(T)`$, and change only the desired pair by distance $`d\le M\rho^{-j}`$ within its disk. This is always possible by moving toward and if necessary through its center. Now
```math
 \int_0^T |\Delta U_s(s_1,Y_1)|\,d\tau\ \lesssim\
 q_j d\int_0^H j s^{j-1}\,ds=D.
```
The integrated $`\dot P`$ comparison now gives $`\|P_1-P_2\|_\infty\lesssim D`$, hence $`\|R_1-R_2\|_\infty\lesssim D`$. Choose $d$ a sufficiently small fixed multiple of the boxed rate. The midpoint of the two complete records is consistent with both models. Every estimator then makes an error at least $d/2$ on one of them.

This is a bound on estimating a vector of amplitudes. Near zero amplitude a phase by itself is unstable. A data error threshold can hide a nonzero mode entirely.

## 5. How many readings are necessary?

**Finite spectrum, exact data.** Run any deterministic adaptive procedure on the zero record. Suppose it uses fewer than $N$ samples. Discard time zero and duplicates, leaving $`k\lt N`$ fixed positive times. At the zero profile $P=0$, $B=I$ and the first variation in a mode is
```math
 \delta R(\tau)=-w_0(\tau)u_0(\tau)^j\,\delta U_j(0).
```
Indeed at first order the angular momentum $P+wA$ is constant, by the Euler equation, and $X=Y=0$ on the background. The Jacobian of the $k$ readings has rank $2k$. The two channels are independent and each row is scaled by nonzero $`w_0`$. The first $k$ powers evaluated at the distinct positive $`u_0`$ values form an invertible matrix. A nonzero combination of $k$ distinct powers has at most $k-1$ distinct positive zeros, by dividing out its lowest power, differentiating and applying Rolle's theorem inductively.

By the implicit function theorem the zero readings persist on a local manifold of dimension $2N-2k>0$ through the zero profile. A different profile there follows exactly the same decision path. This proves necessity, including when the procedure can stop early.

**Infinite spectrum, bounded error.** Fix $T$ small and a uniform constant in the simultaneous error target. Put $`Z=\log(1/\varepsilon)`$ and $h=h(T)$. The number $n$ of powers with $`j\log(\rho/h)\le Z`$ is
```math
 n=\frac{\log Z}{\log(3+2\sqrt2)}+O(1)
```
by $`j+1=((3+2\sqrt2)^l+(3-2\sqrt2)^l)/2`$ at index $l$. The sufficient schedule in section 4 has that count up to $O(1)$ too, since $`\log q_j=o(j)`$.

In each of these first $n$ disks choose a grid with separation strictly larger than twice the target error, using at least one point. All later coefficients are zero. The logarithm of the number of product choices is at least
```math
 2\sum_{j\ \mathrm{among\ first}\ n}\big[Z-j\log(\rho/h)-O(1)\big]
 \ \ge\ 2nZ-O(Z).
```
Indeed a square inside each disk accommodates on the order of its area divided by the squared separation whenever that ratio is large. Use spacing a fixed multiple of $`\varepsilon/(q_j h^j)`$ and drop the favorable $`\log q_j`$ terms. The sum of those powers is $O(Z)$ by the geometric gaps.

An adversary can round every bounded two-vector to a square grid of mesh $`\varepsilon`$ within the permitted error. At each query there are then at most $`O(\varepsilon^{-2})`$ replies, independently of how times are chosen from previous answers. A deterministic procedure using at most $k$ readings has at most $`\exp(k(2Z+O(1)))`$ possible transcripts, allowing early stops by padding. Every product choice requires a distinct transcript. Thus $`k\ge n-O(1)`$, giving the claimed count.

Run `python3 -I -B metric/check_phase.py` for [checks](check_phase.py) and [results](phase_results.txt).
