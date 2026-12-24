# The best detector changes when we ask for one more mode

At one fixed coupling the [middle recurrence wins](select.md) for any number of unknown modes from two onward. What if we let the coupling vary too? In a small interval around that value, the best short-fall design for **two** modes is still the middle recurrence. For **three or four**, another design wins. The same competitor beats the middle recurrence for every fixed number of modes from three onward.

The mechanism is simple. A detector may reveal the first two modes later, yet expose the third so much earlier that recovering all three is easier.

## 1. The comparison

Keep the primitive square, $p=1$, positive nonuniform curl powers and the central leaf from the [two-component free-fall protocol](select.md). Vary $S=Kp$ as well as the boost, writing $`a=|\eta|^2`$ for its squared length and $N$ for the squared length of the primitive integer frequency direction. Every positive $S$ is realizable by the [constant-radius equations](early.md#3-the-exact-interval-and-its-limits). The detector knows its design, including $S$. We are **comparing** several possible sets of couplings. We do not ask one estimator to handle an uncalibrated geometry.

Use the first $n$ allowed modes, each amplitude pair in the same disk of radius $M$, and all other modes absent. Measure the mixed Ricci pair in the transported frame, with bounded additive error $`\varepsilon`$ per reading. Minimize worst-case error in the maximum of the coefficient-pair norms. In the interval
```math
 I=\left(\frac{38}{77},\frac{79}{153}\right)
```
the optimal designs for sufficiently short falls are as follows, up to square symmetries. Only designs admitting at least $n$ modes and a full record for every allowed input enter the comparison.

| Unknown modes $n$ | $S$ | $a$ | $N$ | Powers $j$ used |
|---:|---:|---:|---:|---|
| 2 | $1/2$ | $1$ | 1 | 2, 16 |
| 3 | $57/112$ | $1/56$ | 1 | 12, 42, 84 |
| 4 | $57/112$ | $1/56$ | 1 | 12, 42, 84, 306 |

In each case $n$ predetermined two-component readings suffice to beat every other design, even if the latter receives a continuous record. This is strict for all positive noise levels unless even the winning schedule only guarantees the trivial error $M$, in which case all designs have that error. At zero noise the winning schedule gives exact recovery. The winners are also strict for the [inverse amplification](select.md#1-what-is-optimized).

**Sharp intervals around $1/2$.** For two modes, $I$ is the largest open interval on which the middle design wins. For each of three and four modes the largest such interval is
```math
 J=\left(\frac{85}{171},\frac{57}{112}\right).
```
A competitor with an earlier last power occurs at each of the two respective endpoints.

## 2. Turning a finite ordering into a uniform measurement guarantee

For a fixed design the [sharp precision formula](condition.md) first favors the smallest last power $b$, and at a tie the largest product $`k_nD`$, where $`k_n`$ is the last angular frequency and $D$ measures uniform approximation of the last power by the earlier ones. We need control over infinitely many competing boosts to use this rule. Here is a uniform argument for any $S$ in a compact positive interval.

Write $`q\lt Q`$ for the first and last labels, with $q=j+1$, and $m,m'$ for the corresponding positive spatial indices. The [elimination identity](early.md#2-optimizing-over-the-boost) gives
```math
 N\delta(2Qm+\delta)=S(Q^2-q^2),\qquad\delta=qm'-Qm\ge1 .
```
Thus $`Nm\lt SQ/2`$, and $a=2(S+Nm^2)/q^2$. For $`\alpha=\sqrt a`$ the last frequency satisfies $`k_n<\alpha Q\le C Q^2`$, with $C$ independent of the design.

For any $`0\lt d\le M`$ excite just the last sine coefficient at $`\pm d`$. On the cover the orbit stays at $Y=0$ by reflection. Writing $`P=\dot X`$, $`w=\dot u`$, the [geodesic equations](phase.md#2-the-geodesic-and-the-proper-time-powers) there are
```math
 A_X=\mp\frac{d k_n}{2S} e^{\alpha Q X}u^{Q-1},\qquad
 \dot P=-w^2\partial_u A_X-\dot w A_X,\qquad
 \dot w=S v w^2,\qquad
 2w\dot v=1+P^2-Sv^2w^2+2wA_X P .
```
Here $`A_X`$ denotes the angular one-form component. The readout has norm $`2S|P|`$. As in the [fixed-coupling estimate](select.md), temporarily bound $`1/2\le w\le2`$, $`|v|\le2T`$, $`|P|\le1/4`$ and $`|\alpha QX|\le1`$, all strict at launch. Then $`|\dot w|\le C T`$ and $`u\le2T`$. Integration using $`du=w\,d\tau`$ yields
```math
 |A_X|+|P|\le C d Q^2(2T)^{Q-1},\qquad
 |\alpha QX|\le C d T Q^4(2T)^{Q-1}.
```
Constants here can change from line to line. Both bounds tend uniformly to zero since $`Q\ge3`$. For small $T$ we then have $`|\dot v|<2`$ and $`|w-1|\le C T^2`$, closing the bounds by continuation.

Both signs can therefore give the zero record under the noise bound if
```math
 d=\min\left(M,\frac{\varepsilon}{C Q^2(2T)^{Q-1}}\right).
```
This is a lower bound on worst-case error. The corresponding lower bound on inverse amplification is $1/(C Q^2(2T)^{Q-1})$. For a fixed winning last power $b$, all later powers have $`Q\ge b+2`$. The supremum of $C Q^2(2T)^{Q-1}/T^b$ over these integers tends to zero, by taking the first term once $T$ is small. Thus the winning design has a strictly smaller linear error bound than all such competing lower bounds. This proves the comparison uniformly over late powers. At the tied power only finitely many designs occur, as shown next, so strict differences of the constants suffice.

## 3. Exhausting the early powers

For a cutoff $`Q\le H`$ and $`S\le79/153`$ the identity in section 2 gives
```math
 N\delta m<\frac{79 Q}{306}.
```
Enumerate primitive sums of two squares $N$ in this bound, then $`m,\delta\ge1`$. For each, $q$ must be a divisor of $`Qm+\delta`$ strictly between one and $Q$. Set $`m'=(Qm+\delta)/q`$ and recover $S$ from the identity. Keep $`38/77\le S\le79/153`$. Group the resulting earlier modes by $(Q,N,m',S)$, which fixes $a$ too. This finds **all** earlier modes at each retained final label, without assuming a frequency cutoff.

These are the complete lists with exactly $n-1$ earlier modes for the respective cutoffs. Entries give $q$ labels, one above the corresponding powers.

| $n$ | $H$ | $S$ | $a$ | $N$ | First $n$ labels |
|---:|---:|---:|---:|---:|---|
| 2 | 17 | $38/77$ | $96/77$ | 2 | 2, 9 |
| 2 | 17 | $1/2$ | $1$ | 1 | 3, 17 |
| 2 | 17 | $20/39$ | $22/39$ | 1 | 4, 17 |
| 2 | 17 | $79/153$ | $182/153$ | 1 | 4, 13 |
| 3 | 99 | $85/171$ | $2/171$ | 1 | 16, 79, 92 |
| 3 | 99 | $1/2$ | $1$ | 1 | 3, 17, 99 |
| 3 | 99 | $57/112$ | $1/56$ | 1 | 13, 43, 85 |
| 4 | 577 | $85/171$ | $2/171$ | 1 | 16, 79, 92, 497 |
| 4 | 577 | $1/2$ | $1$ | 1 | 3, 17, 99, 577 |
| 4 | 577 | $57/112$ | $1/56$ | 1 | 13, 43, 85, 307 |
| 4 | 577 | $41/80$ | $1/40$ | 1 | 11, 19, 179, 331 |

**Breaking the tie.** At $S=20/39$ the second label ties the middle recurrence at 17. The last angular frequencies are $`9\sqrt2`$ and $`12\sqrt2`$, respectively. The approximation factor $D$ also favors the middle recurrence. For $`0\lt h\lt b`$, approximating $t^b$ by $c t^h$ on $[0,1]$ requires balancing the two extreme errors
```math
 1-c=\max_{0\le t\le1}(c t^h-t^b),\qquad 0\lt c<1 .
```
Indeed the positive error is maximized at one, the negative extreme increases strictly with $c$ in this range and moving outside the range never improves the fit. For fixed $c$ the right side strictly decreases as $h$ increases, since its maximum occurs in the open interval. So the optimal $c$ increases and $D=1-c$ decreases. Taking $h=2$ instead of 3 and $b=16$ gives the stronger signal on both counts. This explains the wider upper endpoint here compared with [the test on powers alone](early.md#3-the-exact-interval-and-its-limits).

## 4. The switch persists beyond the table

For $S=57/112$, $a=1/56$, $N=1$ the modes satisfy $q^2-112m^2=57$. The increasing list starts with the four solutions
```math
 (13,1),\ (43,4),\ (85,8),\ (307,29).
```
Multiply $`q+m\sqrt{112}`$ repeatedly by $`127+12\sqrt{112}`$ of norm one. This gives successive blocks of four solutions with first coordinates increasing even across blocks, since the first coordinate after one multiplication starts at 2995. Each coordinate grows by a factor below 254 per block. The first four entries in this constructed subsequence from rank three are
```math
 85,\quad307,\quad2995,\quad10837 .
```
Each beats the corresponding middle label $99,577,3363,19601$. The middle labels grow by more than five per step by their recurrence, hence by more than $5^4>254$ over four steps. This proves strict superiority at **every rank from three onward**, since any omitted solutions only lower the true ordered labels.

Consequently for each fixed $`n\ge3`$ this competitor beats the middle design for sufficiently short falls whenever the error comparison is informative. The threshold may depend on $n$. We do not assert it is the best possible competitor beyond rank four. Optimizing this detector does not force a universal coupling.

Run `python3 -I -B metric/check_coupling.py` for the [integer and rational checks](check_coupling.py) and [results](coupling_results.txt).
