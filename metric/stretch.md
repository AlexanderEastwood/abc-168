# Can a falling clock tell one wave from a mixture?

The [finite fall](escape.md#3-the-observer-launched-from-the-central-torus) has an unexpected feature. The leading divergence of the tidal trace identifies the mode when a single sinusoid is present. Yet a mixture can imitate the same trace coefficient perfectly.

**At a common node with negative slopes, one additional tidal component decides whether the signal is pure.** [Mixed signs can defeat this test](impostor.md). In fact these two endpoint readings give exactly the first two moments of a probability distribution on the allowed ladder weights. Every finite distribution can occur. The weights describe the wave at the limiting orbit, so they depend on the amplitudes as well as the frequencies.

In the fixed Pell model a neighboring launch also has a growing infinitesimal separation field. We obtain its exact growth exponent. Everything below concerns the full continuation of the prescribed Einstein–Hopf metric. A finite experiment cannot observe the singular limit exactly.

## 1. Two readings

Use only the normal launch at a shared node $Y=0$ where **all occupied slopes are negative**, with finitely many modes, a fixed known boost $`\alpha>0`$, known metric normalization and $B=0$. Allowed weights are the integers $`q\ge2`$ with $`\alpha q>1`$ whose frequencies $`k_q=\sqrt{\alpha^2 q^2-1}`$ fit the given periodic quotient. Keep the notation of [the launch calculation](escape.md#3-the-observer-launched-from-the-central-torus).
```math
 a=\alpha^2,\quad j_q=-\alpha f'_q(0)s^q,\quad
 j=\sum j_q,\quad m=\sum qj_q,\quad n_2=\sum q^2j_q .
```
Write $`\xi=\log u`$, $`w=\dot u`$, $`z=-\alpha u\dot X/w`$, $c=uv/2-1$, $D=a(u/w)^2$. The scalar $c$ here denotes the time coordinate combination, so denote the curl field by $`\mathcal C`$. Let $`\Delta=\tau_*-\tau`$ and $T$ be the timelike unit tangent. Subscript $`*`$ indicates the limit at the proper-time endpoint. In particular $`z_*=1`$, $`D_*=0`$, $`c_*>0`$, $`s_*>0`$ and $`\Delta\sim\sqrt D/(\alpha c_*)`$.

Let $`E_{YY}`$ be the electric component on the parallel unit axis $`\partial_Y`$. This axis stays parallel because the curl, $Y$ velocity and $Y$ component of the metric one-form vanish along the trajectory. The [electric tensor formula](tidal.md#2-exact-electric-tensor-and-linear-response) gives
```math
 E_{YY}=-\frac{a}{D}\,\mathcal K,\qquad
 \mathcal K=n_2+c m+\frac{j^2-2jz}{2a}.
```
Indeed $`S_{YY}=-m/u`$ and $`\partial_u S_{YY}=-(n_2-m)/u^2`$ at fixed $X$. Also $`\partial_Y\mathcal C=-j/(\alpha u)`$, $`\partial_{YY} F=j^2/(a u^2)`$ and the velocity term is $`w(\partial_Y\mathcal C)\dot X=w^2 jz/(a u^2)`$. All other terms in this component vanish.

The two measurable limit coefficients are
```math
 I=\lim\Delta^2\mathrm{Ric}(T,T)=\frac1{2a c_*^2},\qquad
 J=-\lim\Delta^2 E_{YY}=\frac{\mathcal K_*}{c_*^2}.
```
Thus in sequence recover
```math
 \begin{aligned}
 c_*&=(2aI)^{-1/2},& j_*&=\tfrac12+a(1-c_*^2),\\
 m_*&=c_*(1-j_*),&
 n_{2*}&=c_*^2J-c_*m_*-\frac{j_*^2-2j_*}{2a}.
 \end{aligned}
```
The middle equations are the two limiting orbit equations. Since each occupied $`j_{q*}`$ is positive, $`p_q=j_{q*}/j_*`$ gives probabilities, with
```math
 \mu=\sum q p_q=m_*/j_*,\qquad
 \nu=\sum q^2 p_q=n_{2*}/j_*.
```
In particular $`\nu-\mu^2`$ is zero exactly for a pure mode.

## 2. Which readings can occur?

Conversely, fix any finite distribution on the allowed weights of this model. Given its mean $`\mu`$, solve
```math
 a c_*^2+\frac{c_*}{\mu+c_*}=a+\frac12,\qquad
 j_*=\frac{c_*}{\mu+c_*}.
```
The left side increases strictly for positive $`c_*`$ and crosses the target between $1$ and $`\sqrt{1+1/(2a)}`$, since $`\mu\ge2`$. This fixes $I$ and then the second moment fixes $J$. For any chosen $`s_*>0`$ take
```math
 f_q(Y)=-\frac{p_q j_*}{\alpha k_q s_*^q}\sin(k_qY).
```
The limiting orbit equations are satisfied at this $`s_*`$. The unique-limit proof for the launch shows the trajectory actually goes there.

Consequently the attainable $`(\mu,\nu)`$ are exactly the finite convex combinations of points $(q,q^2)$. For any specified finite list with at least two elements and a mean between its extremes, the least variance is $`(\mu-l)(h-\mu)`$ for neighboring allowed weights $l,h$ bracketing the mean. The greatest is the same expression with the extreme weights. Indeed the expectation of $(q-l)(q-h)$ is nonnegative in the first case and nonpositive in the second. Distributions on the two endpoints give equality, and mixing them fills the interval. On an infinite unbounded ladder the variance has no upper bound at any fixed mean strictly above its least weight.

For any three known distinct allowed weights the probabilities are unique by the Vandermonde determinant. Even then the unknown $`s_*`$ prevents recovery of absolute amplitudes. For four or more weights different distributions can produce the same two readings. On four distinct weights the three moment rows of orders zero, one and two have a nonzero kernel vector. Add and subtract small multiples of it from a strictly positive distribution.

**Example.** At $`\alpha=1`$ take weights $3,17,99$. The pure mode at $17$ and a mixture with probabilities $41/48$ at $3$ and $7/48$ at $99$ have the same $I$. Their variances are $0$ and $1148$. The mixture increases $J$ by $`1148 j_*/c_*^2`$.

### Which reading best separates pure modes?

In terms of the variance $`V_p=\nu-\mu^2`$, simplify with $`(\mu+c_*)j_*=c_*`$ to get
```math
 J=\frac{\mu}{c_*}-\frac{j_*(2-j_*)}{2a c_*^2}+\frac{j_*}{c_*^2}V_p .
```
As $`\mu`$ increases, the root $`c_*`$ strictly increases, so $`j_*=\tfrac12+a(1-c_*^2)`$ strictly decreases within $(0,1/2)$. Consequently $`\mu/c_*=(1-j_*)/j_*`$ increases and the magnitude of the subtracted term decreases. **Either limit alone identifies a pure mode if purity is promised.** The pair also tests that promise on the stated class of launches.

The two readings give very different separation. In the fixed model $a=1$, for a single large $q$,
```math
 I=\frac13+\frac{2\sqrt{3/2}}{9q}+O(q^{-2}),\qquad
 J=\sqrt{\frac23}\,q+O(1).
```
Indeed $`j_*=O(1/q)`$ and $`c_*=\sqrt{3/2}+O(1/q)`$, with the trace expansion given in [the endpoint calculation](escape.md#time-reversal-and-what-the-divergence-measures). Because adjacent Pell weights have ratio tending to $`3+2\sqrt2`$, their gaps in $I$ decrease as $1/q$ while those in $J$ grow as $q$. This compares absolute errors on the ideal coefficients. It assumes no particular instrument can survive or resolve the tides.

## 3. Sensitivity to the launch point

In the fixed Pell model $`\alpha=1`$, all $`q\ge3`$. The constraint $(z-1)^2+2c^2+D+2j=3$ yields
```math
 \mathcal K=\sum_q j_q(q^2+qc-z+j/2)
 \ge\sum_q j_q\left(q^2-1-\sqrt{3(1+q^2/2)}\right)>0.
```
The first inequality is Cauchy–Schwarz on $`(z-1,\sqrt2 c)`$, the second follows by squaring for $`q\ge3`$.

Vary the starting angle $Y$ smoothly, keeping the same normal initial velocity. At the nodal trajectory reflection symmetry forces the variations of $u,v,X$ to vanish. Hence the Jacobi field is $`y(\tau)\partial_Y`$. The initial angular velocity is zero for the whole family. For background on this use of geodesic deviation see [Podolský and Švarc, section 4](https://arxiv.org/abs/1210.3261). With the above parallel axis the geodesic deviation equation becomes
```math
 \ddot y=-E_{YY}y,\qquad y(0)=1,\qquad\dot y(0)=0.
```
Thus $y$ stays positive and increases for positive proper time. Put $`t=-\log\Delta`$ and $`b=d\log y/dt`$. Then
```math
 db/dt=-\Delta^2 E_{YY}-b-b^2,\qquad b\ge0 .
```
The forcing tends to $J>0$. For any sufficiently small $`\delta>0`$ the equation eventually points strictly inward at and outside the two nonnegative roots of $`b+b^2=J\pm\delta`$, with speed bounded away from zero until entry. Letting $`\delta\to0`$ gives
```math
 \boxed{\displaystyle
 \lim_{\tau\uparrow\tau_*}\frac{\log y}{-\log\Delta}
   =\frac{\sqrt{1+4J}-1}{2}.}
```
This is a claim about the derivative of the flow along one launch. [Finite changes of launch angle](stability.md) have a related power law up to departure from the orbit neighborhood.

Run `python3 -I -B metric/check_stretch.py` for [rational checks](check_stretch.py) and [results](stretch_results.txt).
