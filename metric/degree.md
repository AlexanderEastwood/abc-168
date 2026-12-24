# How many sheets should the detector have?

At fixed $S=1/2$ the [middle recurrence wins the two-mode experiment](select.md) on a primitive square. The conclusion changes even on a two-sheet cover. Here we solve the comparison for **every finite degree budget**. An eight-sheet cover is the first to allow both of the earliest possible powers, one and two. After that, frequency breaks the tie. The best direction is usually axial, with one short range of exceptions.

## 1. Design and result

Hold $p=1$, $S=Kp=1/2$ and the [two-component free-fall experiment](condition.md#1-experiment-and-result) fixed with the first two positive nonuniform curl modes and no other profile. Permit any boost and any connected finite cover of the square Clifford torus with degree at most a positive integer $D$. The degree counts how many times the angular torus covers the original one. Allowing more sheets increases the area and changes the spatial frequencies. No cost is imposed here except the degree bound.

Use a primitive vector $w=(r,s)/d$ of the [dual lattice](transport.md#3-when-can-a-cover-display-the-exact-middle-recurrence), with $`\gcd(r,s)=1`$, and write $J=r^2+s^2$. The smallest degree realizing this primitive vector is $d$. Indeed its class modulo $`\mathbb Z^2`$ has order $d$ in a quotient with size equal to the degree. Conversely adding this vector to $`\mathbb Z^2`$ gives a dual lattice of index $d$ over the original, with the vector primitive by extending $(r,s)$ to an integer basis.

Write $`q\lt Q`$ for the two labels, so the powers are $q-1,Q-1$. The positive spatial labels $m,M$ specify the vectors $m w,M w$. The physical frequencies are $`\sqrt{2J}m/d`$ and $`\sqrt{2J}M/d`$. The boost is perpendicular to $w$, with squared length $a=(1+2Jm^2/d^2)/q^2$.

| Degree budget $D$ | Winning denominator $d$ | $J$ | $(q,Q)$ | $(m,M)$ |
|---|---:|---:|---|---|
| 1 | 1 | 1 | $(3,17)$ | $(2,12)$ |
| 2 to 3 | 2 | 1 | $(2,6)$ | $(1,5)$ |
| 4 to 7 | 4 | 2 | $(2,4)$ | $(1,4)$ |
| 28 to 31 | 28 | 10 | $(2,3)$ | $(16,25)$ |
| All other $`D\ge8`$ | $8t$ | 1 | $(2,3)$ | $`((20t^2-2)/3,\,1+10t^2)`$ |

In the last row choose the largest $t$ with $`8t\le D`$ and $`3\nmid t`$. In the exceptional row use $(r,s)=(1,3)$ up to square symmetries.

For every fixed budget, at sufficiently short duration the table gives the best inverse amplification. The winning tuple, with two appropriately chosen readings, also beats all other tuples with continuous records for deterministic worst-case error at every positive noise level up to saturation. Once the winning error equals the amplitude bound, every design ties. Coverings giving the same physical frequencies and boost in the marked frame yield the same local experiment. We make no uniqueness assertion about the rest of the lattice.

## 2. Why it is enough to compare powers and frequencies

The [sharp short-time constant](condition.md) first favors smaller $Q$. For the same $q,Q$ it favors the larger final frequency. The proof uses only the local cover equations and is unchanged on these tori. These rules suffice for all ties at the best $Q$ in the table.

For uniformity against arbitrarily late powers, apply the [uniform comparison](coupling.md#2-turning-a-finite-ordering-into-a-uniform-measurement-guarantee) with $N=J/d^2$. The only change in the frequency bound is that $`N\ge D^{-2}`$, so $`Nm\lt Q/4`$ implies $`Nm^2\le D^2Q^2/16`$. The constants can depend on the budget, and the same argument gives a uniform comparison over all later $Q$ for each fixed budget. For bounded $Q$ only finitely many tuples are possible.

In fact every pair satisfies
```math
 2J\delta(2Qm+\delta)=d^2(Q^2-q^2),\qquad
 \delta=qM-Qm\ge1 .
```
For $`d\le7`$ the [check](check_degree.py) enumerates $`3\le Q\le17`$, $`2\le q\lt Q`$ and all primitive sums of two squares $J$ and positive $m$ with $`4Jm\lt d^2 Q`$. The displayed equation then fixes $M^2$, tested by integer square root. The smallest possible $Q$ for each **individual denominator** $`1,\ldots,7`$ is respectively
```math
 17,\quad 6,\quad 13,\quad 4,\quad 5,\quad 6,\quad 6.
```
Taking successive minima gives the first three rows, each with one best tuple.

## 3. All larger budgets

It suffices to examine $q=2,Q=3$, since the last row already realizes them at $d=8$. Set
```math
 u=2M-3m,\qquad v=2M+3m,\qquad 2Juv=5d^2 .
```
We have $`0\lt u\lt v`$, $`4\mid u+v`$ and $`6\mid v-u`$. Conversely these conditions recover positive integral $m,M$. For $`z=\sqrt{2J}\,u/d`$ the final frequency is
```math
 k_2=\frac{z+5/z}{4},\qquad 0\lt z<\sqrt5 .
```
Hence maximizing it means minimizing $`u\sqrt J/d`$.

A primitive sum of two squares is either odd with $`J\equiv1\bmod4`$, or twice an odd number congruent to one modulo four. The latter follows from odd squares modulo eight. The relation $`4\mid u+v`$ forces equal parity. Both $u,v$ must be even. Indeed if both were odd, $`uv\equiv3\bmod4`$. For odd $J$ the exponent of two on the left of $2Juv=5d^2$ would be one. For even $J$ dividing by four would give $(J/2)uv=5(d/2)^2$, impossible modulo four.

* For odd $J$, if $`u\equiv2\bmod4`$ then so is $v$ and the exponent of two on the left is three, again impossible. Thus $`4\mid u`$. To have $`u\sqrt J<8`$ requires $J=1$, $u=4$. Then $`4\mid v`$ forces $d=8t$, $v=40t^2$ and integrality of $m$ requires $`3\nmid t`$. This is precisely the last row.
* For $J=2$, reduction modulo three gives $`u^2\equiv 2d^2\bmod3`$, so $`3\mid u`$ and $`u\sqrt J\ge6\sqrt2>8`$. The next possible even $J$ is 10. Thus the only remaining case with $`u\sqrt J<8`$ has $J=10$, $u=2$. Here $d=4l$, $v=2l^2$ with $l>1$ odd and coprime to three. The labels are $m=(l^2-1)/3$, $M=(l^2+1)/2$.

Let $`d_0`$ be the last row's chosen denominator. The next eligible denominator is at most $`2d_0`$, so $`D<2d_0`$. This eliminates every candidate with $`u\sqrt J\ge8`$. For $`d_0\ge32`$ the next eligible denominator is at most $`d_0+16`$, so $`D/d_0<3/2<\sqrt{10}/2`$. The $J=10$ candidate cannot improve on $`4/d_0`$ in this case. Below 32 its only possible denominators are 20 and 28. Both compete with $`d_0=16`$. Only 28 wins, proving the exceptional row.

The [joint limit](joint_budget.md) also controls increasing budgets when the time interval shrinks sufficiently quickly.

## 4. Increasing the budget without a limit

All winning designs still have unbounded allowed powers. For the first four rows this follows directly from the [nonsquare criterion](pell.md#4-which-fixed-rates-permit-unbounded-orders-of-curl) applied to $a d^2/(2J)$ or its reciprocal. In the last row
```math
 \frac{a d^2}{2J}=\frac{100t^4+52t^2+1}{9}.
```
The numerator lies strictly between $(10t^2+2)^2$ and $(10t^2+3)^2$, so this too is a nonsquare.

The optimized last frequency grows without bound, asymptotic to $`5\sqrt2\,D/32`$. Thus the best leading short-time error constant for powers one and two tends to zero with increasing budget. This takes the short-time limit **first at fixed degree**. A bound uniform in an unbounded degree at fixed observation duration would require additional analysis. The result also requires reoptimizing the boost. A [fixed middle boost](transport.md#3-when-can-a-cover-display-the-exact-middle-recurrence) acquires no new physical frequencies on a further cover.

Run `python3 -I -B metric/check_degree.py` for [checks](check_degree.py) and [results](degree_results.txt).
