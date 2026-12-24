# Two falling clocks that match six times

Imagine a falling clock that also measures gravity. Each time it rings, record how strongly space and time are curved, using three particular numbers. Can we tell whether the surrounding geometry twists?

![Six crossings of the time difference between two falling observers](crossings.svg)

In this example, **one geometry twists and the other does not**. Each clock passes through the same range of scalar curvature. The line shows how much earlier or later clock 1 reads a given curvature level compared with clock 2. A white circle means both clocks show the same time when they encounter that curvature. At each circle all three gravity readings agree.

Set the alarms at those six common times. Even a perfect comparison of the three readings cannot tell which geometry the observer is in. The orange mark gives one way to tell. At the time clock 1 reaches this level, clock 2 has not reached it yet. Add an alarm there and the two records differ.

This picture illustrates [the sharp seven-time theorem](seven.md) for a fixed schedule. There is even a [different pair for any six preset times](sampling.md#2-six-times-can-always-be-fooled). The proof for arbitrary schedules does not depend on the plot.

## 1. The models behind the picture

Use [the normalized clock equations](nine.md#2-an-equation-for-elapsed-time) with $C=1$, $`\Lambda=0`$, $L=1.4$ and $K=0.55775825694331$. Treat the finite decimals as exact. Our two freely falling observers have

| Clock | Squared twist $b$ | Momentum parameter $J$ | Mass parameter $m$ |
|---|---:|---:|---:|
| 1 | 0 | 19.55850629488360 | −0.46718221623053 |
| 2 | 0.1 | 19.27247815388472 | 0.82819791258475 |

The horizontal axis is $t=2/R$, a radius variable increasing with proper time. Throughout $`0.7\le t\le1.3`$ each $`t-2b-K/2+m\sqrt{t-b}`$ is positive. Both are increasing and positive at the left endpoint. For each row put
```math
H_i(t)=(t-b)\left[(t+L)(t-2b-K/2+m\sqrt{t-b})+Jt^2\right].
```
This equals $`(t+L)G_i(t)`$. The clock reading difference in the plot, in model units before magnification, is
```math
D(t)=-1.1\times10^{-10}
+\int_{0.7}^t\frac{s}{2}\left(H_1(s)^{-1/2}-H_2(s)^{-1/2}\right)\,ds .
```
The additive constant sets the relative clock origins once. One can subtract the first common time from both to start the experiment at zero. The three scalar measurements are functions of $`t,\Lambda,K,L`$ as in [the calibration](nine.md#1-the-observable-parameters), which explains why matching the time at a given $t$ matches them all.

To find the example, we first matched instantaneous clock rates at five points, then adjusted the five parameters $`K,J_1,J_2,m_1,m_2`$ numerically to alternate the accumulated delays near seven chosen levels. The proof below uses only the rounded parameters in the table and rigorous error bounds.

## 2. Certifying the crossings

The [check](check_crossings.py) bounds $D$ by integer arithmetic. At $0.70,0.72,0.81,0.95,1.12,1.25,1.30$ the signs alternate and every magnitude exceeds $10^{-10}$. Thus six distinct crossings exist by continuity. The [recorded intervals](crossings_results.txt) enclose them much more tightly. A seventh crossing is excluded by the seven-time theorem, since the models differ in $b$.

Here are details of the integration error bound. On every complex disk of radius $0.02$ around this real range take the positive branch of $`\sqrt{t-b}`$ on the real axis. On the disk $`|t|\le1.32`$, $`0.58\le |t-b|\le1.32`$, and $`|\sqrt{t-b}|`$ lies between $0.76$ and $1.15$. Thus the absolute value of $`A=t-2b-K/2+m\sqrt{t-b}`$ is below $2.8$ and $`|A'|<1.55`$. Differentiating $`H_i`$ gives
```math
|H_i'|\le 2.72\cdot2.8+20\cdot1.32^2+
1.32(2.8+2.72\cdot1.55+40\cdot1.32)<130 .
```
At the disk center $`H_i>0.6\cdot19\cdot0.7^2>5.5`$, so throughout it $`\Re H_i>2.9`$. Both inverse square roots are analytic and the difference integrand has modulus below one.

Use Simpson panels of half-width $10^{-5}$. By Cauchy's derivative estimate the fourth derivative is bounded by $4!/(0.02)^4$ on the real range. The cubic Taylor remainder on each panel is at most $2000^{-4}$. Simpson integration with positive weights is exact on cubics, so the total error up to each panel endpoint is bounded by
```math
2\cdot0.6\cdot 2000^{-4}=7.5\times10^{-14}.
```
The script rounds square roots and quotients outward on an integer grid, reverses endpoints for negative mass where required and adds this analytic error to both sides of every integral. The drawn line interpolates selected enclosure midpoints. The white circles use the midpoints of the crossing brackets.

The tiny separation is intentional. The [short-window bound](window.md) explains why small changes in clock data can conceal large changes in geometry. This is an idealized inverse problem under assumed Einstein dynamics.

Run `python3 -I -B metric/check_crossings.py` to verify the chart. Add `--write` to regenerate it.
