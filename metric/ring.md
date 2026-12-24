# Seven falling observers can average away the linear signal and still recover the wave

Launch equally spaced copies of the [tidal experiment](tidal.md) around one angular circle of the [fixed wave model](pell.md#2-one-fixed-model-with-unbounded-orders). Keep only the two **averaged** readings at each exact proper time. In a ring of seven, the linear response loses two of every three possible modes.

**The complete nonlinear mean history nevertheless determines every amplitude and phase, up to a common cyclic shift of the seven stations.** This holds even when many modes are present simultaneously. The distinction can be extremely delicate. When only the lowest mode is present, changing its phase can leave the mean unchanged through order 18 of proper time, first appearing at order 19. When the second mode is present too, a cross term can reveal a change at order 18. The [finite multimode error bound](mean_noise.md) quantifies this sensitivity.

For a larger ring see [what survives averaging 49 stations](orbit49.md).

## 1. The array and its linear blind spots

Take the launch normalization and marked parallel axes of the [two-component tidal experiment](tidal.md#1-what-is-measured). Each observer measures the same two angular components of the electric tidal tensor, removing the trace of the angular block. Identify the pair with
```math
 Z=(E_{11}-E_{22})/2+i E_{12}.
```
Start all observers at $X=0$ on the central torus, with $`Y=2\pi r/(\sqrt2 L)`$ for $`r=0,\ldots,L-1`$. They use common axis conventions and elapsed proper time. Average $Z$ with equal weights. The data here are exact histories on any sufficiently short interval from launch.

At ladder index $n$, write $`q=q_n=j_n+1`$, $`m=m_n>0`$, $`k=\sqrt2 m`$, with
```math
 f(Y)=z e^{ikY}+\bar z e^{-ikY},\qquad z=(a-ib)/2 .
```
Changing the launch point to station $r$ multiplies $z$ by $`\exp(2\pi i r m/L)`$. This follows from translation of the profile in the cover equations. Thus the two-component linear response at a station is a fixed invertible real map of this rotated coefficient at every sufficiently small positive time. The mean keeps it exactly when $`L\mid m`$, otherwise it vanishes.

For $L=7^e$, $`e\ge1`$, the [valuation formula](ladder.md#3-why-seven-and-forty-nine-occur-together-here) gives transmission precisely at indices divisible by $`3\cdot7^{e-1}`$. The **signed spatial Fourier labels** of individual complex harmonics repeat every three steps at exactly one odd array size greater than one. Indeed $`m_0=0,m_1=2,m_3=70,m_4=408`$. A three-step return requires $L$ to divide $`\gcd(70,406)=14`$ and this suffices by $`m_{n+2}=6m_{n+1}-m_n`$, which is reversible. At seven the residues are $0,2,-2$ cyclically from index zero. Looking only at which terms pass the mean gives a weaker criterion. For example five also passes exactly every third index, with the signed labels reversing after three.

## 2. The grading of the nonlinear signal

Call an input $z$ or $`\bar z`$ of this mode a signed harmonic, with signed frequency $k$ or $-k$ respectively. In the Taylor coefficient of $`\tau^{W-2}`$, a monomial of signed harmonics has
```math
 W=q_{n_1}+\cdots+q_{n_d}+2b,\qquad b\ge0 .
```
Here $b$ is the power of the squared-speed parameter $`\mu`$ of the [rescaled geodesic equations](phase.md#2-the-geodesic-and-the-proper-time-powers). Under that rescaling $B$ is unchanged, each mode coefficient is multiplied by $`\lambda^q`$, $`\mu`$ becomes $`\lambda^2`$, and the [exact tidal expression](tidal.md#2-exact-electric-tensor-and-linear-response) becomes $`\lambda^2 Z(\lambda t)`$. This gives the rule by Taylor expansion about the trivial rescaled solution. Only finitely many input powers enter at each order, including for the smooth infinite series by its coefficient bound. The mean discards precisely the monomials with nonzero total signed frequency label modulo $L$, apart from any cancellations already in the signal. In particular, for terms with $b=0$ we can calculate at $`\mu=0`$.

At $L=7$ call a mode neutral when its label is zero modulo seven. Assign each nonneutral signed harmonic a charge $+1$ or $-1$ according as its label is $2$ or $-2$ modulo seven, with conjugation reversing charge. A surviving term has charge divisible by seven. If the lowest occupied nonneutral mode has label $`q_*`$ in the power sequence, all surviving terms of weight below $`7q_*`$ have charge zero. They are unchanged by **any** rotation of the charge-one coefficients by a common phase and of the opposite coefficients by its inverse. At weight exactly $`7q_*`$ the only new terms breaking this continuous ambiguity are the two pure seventh powers of that lowest pair.

We need two facts. Quadratic terms measure relative phases, and these seventh powers really occur.

## 3. Quadratic terms reveal complex products

Take signed harmonics of weights $q,Q$ with signed spatial frequencies $k,l$ where $k^2=q^2-1$, $l^2=Q^2-1$. Let $t=q-k$, $u=Q-l$, $D=ql-kQ$. The coefficient in $Z$ of their product at weight $q+Q$, for distinct signed inputs, is real and equals
```math
 B(k,l)=-\frac{(t-u)^2}{4}
 -\frac12\left(\frac{q-1}{Q}t^2(1+D)
              +\frac{Q-1}{q}u^2(1-D)\right).
```

Here is a derivation. Set $r=(q,ik)$, $s=(Q,il)$, using bilinear dot products. At $`\mu=0`$, the first input with coefficient one gives $`c=\tau^{q-1}`$ to first order, $`P=-Jr\,\tau^{q-1}`$ and angular displacement $`-Jr\,\tau^q/q`$. There is no first-order change of the two null coordinates. In the tidal formula $d=A+P/w$ vanishes to first order. The Hessian term and the term containing $JP$ together contribute the trace-free part of $`-(r-s)(r-s)^\top/2`$ to the product, giving the first term above. The leading complex shear from the first input is $`i(q-1)t^2\tau^{q-2}/2`$. The displacement due to the second input multiplies this by an additional $`iD\,\tau^Q/Q`$ in the product. Rotation into the parallel frame contributes another $`i\,\tau^Q/Q`$, since conjugation by the frame multiplies the complex shear by $`\exp(i\int wc\,d\tau)`$. Interchange the inputs to obtain the final term.

For a mode and its own conjugate, $Q=q,l=-k$, the coefficient is strictly negative. Indeed the bracket is proportional to
```math
 (q-k)^2+(q+k)^2+2qk\big((q+k)^2-(q-k)^2\big)>0.
```
So the first nonneutral amplitude can be read in magnitude at weight $`2q_*`$ after subtracting known terms.

For $Q>q$, take $k>0$ and choose the sign of $l$ so the labels cancel modulo seven. If $`z_1,z_2`$ are these signed coefficients, the two surviving cross terms give
```math
 B(k,l) z_1 z_2+B(-k,-l)\overline{z_1 z_2}.
```
This determines the complex product. To see invertibility put $a=(q-1)/Q$, $b=(Q-1)/q$, so $b>a>0$. The sum of the two multipliers is
```math
 -\frac{(q-Q)^2+(k-l)^2}{2}
 -a(q^2+k^2)-b(Q^2+l^2)+2D(aqk-bQl),
```
which is strictly negative since $D$ has the sign of $l$ and $`bQ|l|>aqk`$. Their difference is
```math
 (q-Q)(k-l)+2(aqk+bQl)+D\big(b(Q^2+l^2)-a(q^2+k^2)\big).
```
All three terms have the sign of $l$. Thus both real and imaginary parts can be recovered.

## 4. A pure harmonic cannot lose its phase forever

For a pure real mode on any odd ring let $`d=L/\gcd(L,m)`$. Assume first $d>1$ and a nonzero amplitude. The first possible phase-dependent term of the mean has weight $dq$. It is nonzero as a map of the phase, and in fact determines $z^d$. We prove the needed nonvanishing for arbitrary degree.

To compute the pure $z^d$ coefficient, set the conjugate input formally to zero, use $`\mu=0`$, and put $z=i a$ for a formal parameter $a$. Use the complex orthonormal angular basis $r=(q,ik)$, $Jr=(-ik,q)$, with coordinates $`\xi,\chi`$. This is an algebraic change of basis preserving the bilinear metric, used only for Taylor coefficients. Then $`c=i a u^{q-1}e^\xi`$ and $`A=c\,Jr`$. The $`\chi`$ coordinate is cyclic, hence $`\dot\chi=-wc`$. Put $`p=\dot\xi`$, $h=wv$, $U=-iwc$. The [geodesic equations](phase.md#2-the-geodesic-and-the-proper-time-powers) reduce to
```math
 \dot u=w,\quad \dot w=hw/2,\quad \dot \xi=p,\quad
 \dot p=U^2/2,\quad
 \dot h=p^2/2+(h^2+U^2)/4,\quad
 U=a w u^{q-1}e^\xi.
```
All variables start at zero except $w(0)=1$. All Taylor coefficients in $`a,\tau`$ are nonnegative by recursion. In particular $U$ starts with $`a\tau^{q-1}`$.

In this basis before frame rotation the half diagonal difference is $p^2/4$ and the off-diagonal component is $`(wc)^{\displaystyle\cdot}/2`$. Indeed $`d_{\rm vec}=A+P/w=(p/w,0)`$, the $c^2$ term from the Hessian cancels the corresponding term involving $JP$, and the surviving off-diagonal entries combine by the product rule. Transforming back to the original marked axes and including parallel transport gives
```math
 Z=(q-k)^2 \left(p^2/4-\dot U/2\right)
               \exp\!\left(-\int_0^\tau U\,dt\right).
```
The basis factor follows since the first column has complex angular component $q+i(ik)=q-k$ and the trace-free tensor transforms by its square.

The series
```math
 \left(p^2/4+\dot U/2\right)\exp\!\left(\int_0^\tau U\,dt\right)
```
has a strictly positive coefficient $`P_d`$ at $`a^d\tau^{dq-2}`$. The leading term of $`\dot U/2`$ times the $(d-1)$-st power from the exponential already gives at least $(q-1)/(2q^{d-1}(d-1)!)$. Reversing $a$ negates $U$ and preserves $p$. Restoring $z=i a$, the pure terms of the real profile at this weight are therefore
```math
 i^d P_d\big((q-k)^2 z^d+(q+k)^2\bar z^d\big).
```
Here the conjugate harmonic uses the same calculation with $k$ negated. The unequal positive multipliers imply invertibility as a real map of $z^d$. For one mode alone at this weight, any surviving non-pure terms are phase independent and can be subtracted using the magnitude from weight $2q$. Earlier weights cannot depend on phase since a nonzero imbalance needs at least $d$ copies. The remaining $d$ choices are exactly cyclic station shifts. When $d=1$, linear recovery at weight $q$ already suffices.

## 5. Recovering a mixture at seven

For clarity, compare two waves with the same mean and let $`q_*`$ be the first nonneutral weight occupied by either. If there is no such weight, compare neutral coefficients successively by linear response. Otherwise perform the comparisons in order of the following **measurement weights**.

* For each neutral mode of weight $Q$, use weight $Q$. Its first occurrence is the invertible linear term.
* At $`2q_*`$, the quadratic term of section 3 fixes the nonzero magnitude in both waves. Temporarily use the continuous rotation of charge to align these coefficients.
* For each later nonneutral weight $Q$, use $`Q+q_*`$. The first surviving terms containing the new pair are its products with the lowest nonneutral pair. Section 3 then fixes the new pair relative to the first.

These weights are distinct since neutral weights are odd and the other comparison weights are even. In a surviving term a nonneutral factor always needs another nonneutral factor, of weight at least $`q_*`$. This proves that later unknowns cannot enter any earlier comparison. Previously known terms, including speed corrections, can be subtracted.

The temporary continuous alignment works below $`7q_*`$. At $`7q_*`$ there can be no new comparison weight. It is odd, and $`7q_*`$ cannot be a ladder weight since the next weight is below $`6q_*`$ and the one after it exceeds $`25q_*`$ by the [recurrence](ladder.md). All terms of charge zero already agree. Section 4 forces the two original lowest coefficients to have equal seventh powers. Thus the alignment can actually be achieved by a station shift, since either nonzero charge has order seven. Such a shift preserves the complete mean exactly by permutation of the stations. Continue the same comparisons at every later weight with this single shift fixed. This proves uniqueness, and the comparisons give an inversion using exact Taylor data.

## 6. What the average costs

With just the lowest mode, the first phase information for seven stations has order $`7\cdot3-2=19`$. For the lowest mode on 49 stations it has order $`49\cdot3-2=145`$. The coefficient is proportional to the corresponding high power of the amplitude. Thus the exact inverse can be extremely sensitive to error. If each station retains its own labeled readings the [single-observer theorem](tidal.md) already suffices.

The array geometry, equal weighting, launch convention and gravity equations are supplied. The exact computation distinguishes a three-step return of spatial labels from a choice of which labels are physically stored. It gives no dynamical law selecting seven stations or 168 states.

### Does recoverability single out seven stations?

No. At three and five stations all signed spatial labels are also zero or $`\pm 2`$ modulo the ring size. Indeed the sequences starting at $`m_0=0`$ repeat the blocks $(0,2,0,-2)$ and $(0,2,2,0,-2,-2)$ respectively by the same recurrence. Repeat the proof of section 5 with $L=3$ or $5$ in place of seven. The first possible nonzero total charge now occurs at $`Lq_*`$, still odd and below the next ladder weight since $`q_{n+1}>5q_n`$ for $`n\ge1`$. The same quadratic argument aligns the coefficients provisionally. The pure term of section 4 at $`Lq_*`$ then leaves just a station shift. Thus all three rings admit the exact recovery theorem. They exhaust the odd sizes above one with this particular residue pattern, since $`m_2=12`$ must reduce to $0,2$ or $-2$. This does not rule out recovery by a different argument on larger rings.

### Exact Taylor cutoff for any finite prefix

For $L=3,5,7$ let $`d_i=1`$ on neutral modes and $`d_i=L`$ otherwise. The first $N$ coefficients, up to a common shift, need precisely the following Taylor order in the worst case, even with arbitrary unknown higher modes.
```math
 \max_{i\le N} d_i q_i -2.
```
Indeed all neutral comparisons in the requested list cost at most this maximum weight before subtracting two. If the list has a first occupied charged weight $`q_*`$, its phase requires $`Lq_*`$ and every requested later charged weight $Q$ costs $`Q+q_*\le LQ`$. Include any earlier comparisons involving higher modes as in section 5. To detect absence of charged modes through $N$ just test magnitudes in succession at twice their weights, with no interference from later charged modes until the first occupied one is found. The lower bound follows by varying the phase of one maximizing mode alone. The [49-station result](orbit49.md#7-the-exact-worst-case-taylor-order) proves the same formula with the actual orders of the charges, allowing three different orders.

### Two samples and a sharp error law for a single mode

Fix one known mode, a ring with odd $`d=L/\gcd(L,m)>1`$, and a disk $`|z|\le M`$ with $M>0$. Measure error by the shortest distance between coefficients after allowing the $d$ station shifts acting on this mode. For all sufficiently short durations $T>0$, **two mean samples are necessary and sufficient** for deterministic exact recovery on this disk. With arbitrary error of norm at most $`\varepsilon`$ in each complex reading, the optimal deterministic worst-case error is
```math
 \asymp\ \min\!\left(M,\left(\frac{\varepsilon}{T^{dq-2}}\right)^{1/d}\right).
```
Constants and the duration threshold may depend on the fixed mode, ring and amplitude bound. The upper bound uses only $T/2$ and $T$. The lower bound allows a continuous history.

To see this, write $`x=|z|^2`$ and $y=z^d$. The mean is analytic in these invariants and the time near launch, with an expansion of the form
```math
 \overline Z(t)=t^{2q-2}\big(c_0 x+t^2 A(t,x)\big)
      +t^{dq-2}\big(H(y)+t^2 B(t,x,y)\big).
```
The bar here denotes the mean. By sections 3 and 4, $`c_0<0`$ is real and $H$ is an invertible real-linear map of the complex plane. The functions $A,B$ and their first derivatives are bounded for short times and the whole invariant range, with $B(t,x,0)=0$. Indeed for a single mode the rescaled equations are analytic in $`t^q z,t^q\bar z,t^2`$ near zero. Their solutions remain near the zero-parameter trajectory on the rescaled unit interval. The convergent series retains only monomials $`z^a\bar z^b`$ with $`d\mid(a-b)`$. Factor them as $`x^{\min(a,b)}`$ times the appropriate power of $y$ or its conjugate. Absolute convergence with first derivatives follows on any fixed bounded set of the invariants by choosing the time small enough. Every phase-dependent monomial after the leading pair has at least two more powers of time. The same holds for the phase-independent terms after $`c_0 x`$.

For two inputs put $`X=T^{2q-2}\Delta x`$, $`Y=T^{dq-2}\Delta y`$. The two sample differences at fractions $s=1/2,1$ of $T$ are
```math
 s^{2q-2}c_0 X+s^{dq-2}H(Y)+O(T^2)(|X|+|Y|).
```
The leading map has a bounded left inverse because the two time powers differ. Absorb the remainder for short durations. A consistent fit to noisy samples then has $`|\Delta y|\lesssim\varepsilon/T^{dq-2}`$. The orbit distance is at most $`|\Delta y|^{1/d}`$, by factoring the difference of the two $d$-th powers into the product of the $d$ shifted differences.

For the matching lower bound take $z=r$ and $`z'=r\exp(i\pi/d)`$ with $r$ a sufficiently small fixed multiple of the displayed rate. Their orbit distance is $`2r\sin(\pi/(2d))`$. Their $x$ values agree, so the full mean histories differ by at most a constant times $r^d T^{dq-2}$. The midpoint history fits both models within the error allowance.

Finally, a single positive sample at any sufficiently small time cannot be injective. Divide by its time factor $t^{2q-2}$ and take the real part. On the annulus $`M/3\le |z|\le 2M/3`$ this function is uniformly close in first derivatives and values to $`c_0 |z|^2`$. Thus the level $`c_0 M^2/4`$ is attained at a unique radius depending continuously on each phase modulo shifts. On that circle the imaginary part is a continuous real function, so two distinct phases give the same value. A time-zero sample is constant.

Run `python3 -I -B metric/check_ring.py` for [checks](check_ring.py) and [results](ring_results.txt).
