# Reading a hidden wave through tidal stretch and shear

An ideal observer can detect the wave one power earlier in proper time by comparing the relative acceleration of nearby freely falling test bodies. In the [fixed wave family](pell.md#2-one-fixed-model-with-unbounded-orders), a mode whose first effect on the [mixed Ricci readings](flight.md) is proportional to $`\tau^{98}`$ first affects the angular tidal tensor at $`\tau^{97}`$. The same times work for both experiments. For the first $N$ possible modes, **$N$ two-component tidal readings are necessary and sufficient** with exact data.

[Averaging these measurements around the torus](ring.md) raises a different question about losing and recovering phase.

## 1. What is measured

Use the [normal launch, chart and mode coefficients](phase.md#1-what-is-fixed-and-what-is-recovered) with $K=1/2$, boost length one and zero curl on the central torus. Write $V$ for unit velocity and $`F_1,F_2`$ for the parallel transports of the initially marked angular axes. Define
```math
 E_{ab}=g(F_a,R(F_b,V)V),\qquad
 \mathcal D(E)=\big((E_{11}-E_{22})/2,E_{12}\big),\qquad
 Z=\mathcal D(E).
```
Here $`R(U,V)=[\nabla_U,\nabla_V]-\nabla_{[U,V]}`$. The projected relative acceleration per unit infinitesimal separation along $`F_b`$ is $`-E_{ab}`$. Thus the two numbers compare stretching along the two axes and measure transverse shear. We use the full Riemann tensor and remove the trace of just this two-dimensional block. For background on geodesic deviation in Kundt geometries see [Podolský and Švarc](https://arxiv.org/abs/1306.6554). This protocol assumes local tidal measurements. A physical device would also have errors due to the finite separation and motion of its test bodies.

Use the [same bounded class and minimum span](flight.md#1-experiment-and-sharp-error-rate) with fixed $`M,\rho>0`$ and $`|\theta_j|=|(a_j,b_j)|\le M\rho^{-j}`$ at powers $`j=2,16,98,\ldots`$, either through a cutoff or with infinitely many powers allowed. Put
```math
 q_j=j+1,\qquad k_j^2=q_j^2-1,\qquad L_j=k_j^2+1/2,\qquad
 h(T)=\min_\theta s_\theta(T)=T+T^3/24+O(T^4).
```
At each sample of $Z$ allow arbitrary additive error of Euclidean norm at most $`\varepsilon`$, with exact proper times, initial normalization and parallel transport.

For all sufficiently small $T>0$ the optimal deterministic worst-case error in a coefficient pair satisfies
```math
 \boxed{\displaystyle
 \mathcal E_j(T,\varepsilon)\ \asymp\
 \min\!\left(M\rho^{-j},\frac{\varepsilon}{j L_j h(T)^{j-1}}\right).}
```
The constants and duration threshold can depend on $`M,\rho`$, uniformly in the mode, cutoff and noise level. The lower bound holds even for continuous histories. For simultaneous upper bounds use one sample per power at
```math
 \tau_j=T e^{-1/(3j)}.
```
With infinitely many unknown modes and positive error, a finite initial segment suffices. The same count as for the mixed Ricci experiment holds up to a bounded additive term. The comparison concerns specified errors in the two readings. It does not assign equal hardware costs or sensitivities to the instruments.

## 2. Exact electric tensor and linear response

In this section also allow an arbitrary positive boost length $`\alpha`$ along $X$, with axes chosen on the cover, $K=1/2$, zero harmonic profile and $`s=e^{\alpha X}u`$. For a nonuniform mode let $q=j+1$, $`\ell=\alpha q`$, $`k^2=\ell^2-1>0`$, $`f(Y)=a\cos(kY)+b\sin(kY)`$. Use the [cover metric and geodesic equations](phase.md#2-the-geodesic-and-the-proper-time-powers) with
```math
 c=\sum_j e^{\ell_j X}u^j f_j(Y),\qquad
 A=J\nabla c,\quad J(x,y)=(-y,x),\qquad F=(c^2-v^2)/2 .
```
In this section all spatial derivatives hold $u,v$ fixed. Write $`P=(\dot X,\dot Y)`$, $`w=\dot u`$ and $d=A+P/w$. Orthogonality to $V$ and to the recurrent null line gives
```math
 F_a=\sum_i B_{ia}(\partial_i+d_i\partial_v),
 \qquad \dot B=-(wc/2)JB,\quad B(0)=I ,
```
with orthogonal $B$ as in the [frame calculation](flight.md#2-what-the-moving-frame-measures). With $`S_{ij}=(\partial_i A_j+\partial_j A_i)/2`$ and $`\mathrm{sym}(D)=(D+D^\top)/2`$, the exact block is
```math
 E=B^\top\!\left[
 w^2\left((\partial_u+v/2)S-\tfrac12\nabla^2 F
                   +\tfrac14 c^2 I+\tfrac12 dd^\top\right)
 +w\mathrm{sym}\big((\nabla c)(JP)^\top\big)
 \right] B.
```
Indeed for $`R_{abcd}=g(\partial_a,R(\partial_c,\partial_d)\partial_b)`$ the independent coordinate components, up to symmetries, are
```math
 R_{iuju}=(\partial_u+v/2)S_{ij}-F_{ij}/2+c^2\delta_{ij}/4,\qquad
 R_{iujk}=(\partial_i c)J_{jk}/2,\qquad R_{vuvu}=1/2.
```
The $`v S_{ij}/2`$ and $`c^2\delta_{ij}/4`$ terms come from the connection products in $`R_{iuju}`$. In lowered-first-index notation $`\Gamma_{vuu}=v/2`$, $`\Gamma_{uij}=S_{ij}`$ and $`\Gamma_{iuj}=cJ_{ij}/2`$. Contraction with the displayed frame yields the formula. Its trace is $`|P|^2/2`$, using $`\nabla c=-JA`$ and $`\Delta F=|A|^2+c^2`$. In particular the trace can miss everything at first order in the wave amplitude.

For one mode the contribution to $`\mathcal D(S)`$ is $`e^{\ell X}u^j M_j(Y)\theta_j`$ where
```math
 M_j(Y)\theta_j=\left(-\ell f'(Y),(k^2+1/2)f(Y)\right).
```
Its singular values at every $Y$ are $`\ell k`$ and $k^2+1/2$. At zero wave, $P=0$, $X=Y=0$, $B=I$. All terms in the block except $`(\partial_u+v/2)S`$ have zero first variation there. Hence a mode perturbation gives
```math
 \boxed{\displaystyle
 \delta Z(\tau)=w_0^2 u_0^{j-1}(j+v_0u_0/2)\,
                   M_j(0)\,\delta\theta_j .}
```
Here $`u_0=\sqrt8\tan(\tau/\sqrt8)`$, $`w_0=1+u_0^2/8`$ and $`v_0=u_0/(2w_0)`$, by direct substitution in the geodesic equations. In particular the first sine channel has factor $`-\ell k`$, and the second cosine channel has factor $k^2+1/2$.

## 3. Controlling nonlinear changes

Return to the unit boost. For two inputs define
```math
 H=s_1(T),\qquad
 D=\max_j j L_j H^{j-1}|\theta_{1j}-\theta_{2j}|.
```
The maximum exists by the envelope. All profile derivatives of any fixed order are uniformly bounded for $`|s|\le\rho/2`$ in a common neighborhood. The two trajectories stay there for a common short duration by the [geodesic bounds](flight.md#3-a-bound-that-survives-unknown-lower-and-higher-modes). In particular $`H\asymp T`$.

First compare profiles at the same point along trajectory 1. Each spatial derivative of order $r$ through order two of their curl difference is bounded in absolute value by a constant times
```math
 \sum_j q_j^r H^j |\theta_{1j}-\theta_{2j}|
 \lesssim HD\sum_j \frac1j\lesssim HD .
```
The reciprocal powers are summable by their geometric growth. The difference in $`A_u`$ costs at most a constant times $`D\sum_j q_j/L_j\lesssim D`$. Subtracting the geodesic and frame equations therefore bounds the supremum of all differences in $u,v,X,Y,w,P,B$ by $O(HD)$. Indeed the forcing difference is $O(D)$ at identical arguments, and each vector field has a uniform Lipschitz constant by the envelope. Integration over $`T\asymp H`$ absorbs the term proportional to the state difference.

In the electric block evaluate the second model first at trajectory 1, using the first state and rotation. The resulting error is $O(HD)$ even in $`\partial_u S`$, by bounded derivatives of the second profile. All direct profile differences except in $`\partial_u S`$ are also $O(HD)$. At common arguments $`\partial_u S`$ contributes a common factor $`e^{2X_1}`$ times the sum of the differentiated powers, since $`e^{q_j X_1}u_1^{j-1}=e^{2X_1}s_1^{j-1}`$. Orthogonal conjugation acts isometrically on the two entries of $`\mathcal D`$. Thus if the differences in readings have norm at most $`\delta`$ at the samples, then at each such time
```math
 \left|\sum_i i\,s_1^{i-1} M_i(Y_1)\Delta\theta_i\right|
 \le C\delta+O(HD).
```
Here $`w_1^2 e^{2X_1}`$ is bounded away from zero. This comparison undoes a rotation and a scale separately at each sample for the proof only. It requires no measurements of those quantities.

## 4. Why the same sample times work

Write $G=29/5$, $R=(15/16)G$ and $`a_-=0.99/3`$, $`a_+=1.01/3`$. For consecutive powers $`p\lt j`$, $j/p>G$ and $(j-1)/p>R$, since $`j\ge16`$. The [timing estimate](flight.md#3-a-bound-that-survives-unknown-lower-and-higher-modes) gives
```math
 s_1(\tau_i)/H=\exp(-a_i/i),\qquad a_-\le a_i\le a_+
```
uniformly for a short enough fall. Suppose $D>0$ and a maximizing power $j$ in $D$ belongs to the sampled initial segment. Subtract the displayed comparison sums at $`\tau_j`$ and the preceding sample $`\tau_p`$, using zero for the first predecessor. In units of $D$ the contribution from $j$ has norm at least
```math
 \frac{\sqrt{288}}{17}e^{-a_+}-e^{-a_-R}>0.54 .
```
This is the reverse triangle inequality, since $`\ell k/L_j\ge\sqrt{288}/17`$ when $`\ell=q_j\ge3`$. In particular no bound on the phase change of this mode is needed.

For lower powers, freeze each $`M_i(Y_1)`$ at the later endpoint in the subtraction. When a predecessor exists, the endpoints are at most $O(H/p)$ apart in proper time. The cost is at most $`O(H)\sum_{i\le p} k_i/p=O(H)`$ in units of $D$, since the normalized map $`M_i/L_i`$ varies at rate at most $`k_i`$ in $Y$. The preceding mode then contributes at most $`1-e^{-a_+}`$, and the still smaller powers together at most $`a_+/(G-1)`$ by geometric summation.

For higher modes bound both endpoint sums separately, without freezing phases. At distance $`n\ge1`$ above $j$ the later exponent ratio is at least $RG^{n-1}$, and the earlier ratio at least $RG^n$ when a predecessor exists. Use $`G^m\ge1+m(G-1)`$. Thus all other powers together contribute at most
```math
 1-e^{-a_+}+\frac{a_+}{G-1}
 +e^{-a_-R}\frac{1+e^{-a_-R(G-1)}}{1-e^{-a_-R(G-1)}}
 +O(H)<0.53+O(H).
```
This proves $`D\lesssim\delta`$ for a common sufficiently small $T$. The gap is uniform over all the allowed powers.

## 5. Error bounds and minimum sample counts

Any model consistent with the noisy data has sample differences at most $`2\varepsilon`$ from the true one. If all powers are sampled this gives $`D\lesssim\varepsilon`$. With infinitely many allowed modes and positive noise, take the initial segment through the last $j$ satisfying
```math
 2M j L_j (2T)^{j-1}\rho^{-j}>\varepsilon ,
```
or no samples if none qualifies. Any omitted maximizing mode already gives $`D\le\varepsilon`$ since $`H\le2T`$. The upper bound follows using $`H\ge h(T)`$.

For the lower bound use a model attaining $H=h(T)$ and change just the chosen pair by distance $`d_0\le M\rho^{-j}`$ within its disk. The same state comparison holds, and now the single term in $`\partial_u S`$ is bounded by a constant times $`D=j L_j H^{j-1}d_0`$ everywhere. Hence the full histories differ by at most a constant times $D$. Taking $`d_0`$ a sufficiently small fixed multiple of the claimed error scale allows their midpoint record to represent both models. One error must be at least $`d_0/2`$.

**Finite cutoff and exact data.** Consider a deterministic adaptive procedure on the zero record with fewer than $N$ queries. Remove duplicates and time zero, leaving $`m\lt N`$ distinct positive times. The linear response in section 2 gives a Jacobian of rank $2m$. Indeed the two channels separate. After removing nonzero column and row factors, the first $m$ modes give the functions of $`u=u_0(\tau)`$
```math
 u^{j-1}\big(8j+(j+2)u^2\big).
```
Their evaluation determinant at increasing positive arguments is strictly positive. Expand by columns. All choices of exponents $j-1$ or $j+1$ remain strictly increasing, so each determinant is a positive generalized Vandermonde determinant. For completeness, dividing by the lowest power and applying Rolle's theorem inductively shows it never vanishes. The sign follows inductively by sending the smallest argument toward zero after factoring that lowest power. The implicit function theorem now gives nonzero inputs arbitrarily near zero with those same readings. They follow the same decision path. Thus at least $N$ samples are necessary even allowing adaptation.

**Infinite class and positive noise.** For fixed small $T$, the number of samples needed for simultaneous bounds with a sufficiently large fixed uniform constant is
```math
 \frac{\log\log(1/\varepsilon)}{\log(3+2\sqrt2)}+O(1)
 \qquad (\varepsilon\to0).
```
The upper count follows from the truncation rule, since $`jL_j`$ grows polynomially in $j$ and the powers grow geometrically. For the lower count apply the [grid and transcript argument](flight.md#5-how-many-readings-are-necessary) directly. The target error is at most a fixed multiple of the mixed Ricci target for each mode since $`q_j h(T)/(jL_j)`$ is bounded. Hence the same separated amplitude grids work with a constant adjustment. The new readings are uniformly bounded too, so rounding within noise again allows only $`O(\varepsilon^{-2})`$ replies per query.

Run `python3 -I -B metric/check_tidal.py` for [checks](check_tidal.py) and [results](tidal_results.txt). The code differentiates the connection independently, projects the full curvature and verifies the separation inequalities by rational bounds. The common-duration and all-mode estimates use the proofs above.
