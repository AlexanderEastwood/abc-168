# A sign estimate independent of the number of primes

[Theorem](README.md) · [Formal proof](proof/Growth.lean) · [Independent regrouping](Independent.md)

We specialize the [earlier reduction](../farey-pairs/Proof.md) to the pair $(11,q)$. All decimals are exact.

## From actual walks to a sign calculation

Keep the simultaneous sign quotient throughout. For a prime $r$ set

$$
u_r=\frac{r(r-3)}{r^2-1},\quad v_r=\frac1{r+1},\quad w_r=\frac r{r-1},\quad a=\frac{19}{2}.
$$

For a base pair $(p,q)$ use the tents and arms

$$
T_p(x,t)=\max\left(0,\min\left((1-1/p)(x-at),\frac{(a+w_p)t-x}{p}\right)\right),
$$

$$
A_{p,q}(x)=\frac{u_q T_p(x,1)+v_q T_p(x,w_q)}{p^6-p^4},
\qquad K(x)=A_{p,q}(x)-A_{q,p}(x).
$$

Set $H_1=K$. Appending a new prime $r$ to a block $M$ gives, for $x\le12$,

$$
H_{rM}(x)=u_r H_M(x)+v_r w_r H_M(x/w_r).
$$

This is [H_cons](../farey-pairs/proof/PairBridge.lean). The underlying distance identity is [difference](../farey-pairs/proof/PairGaps.lean), using [arm_lift](../farey-blocks/proof/SweepArm.lean) separately for both primes. In particular the gap at $T$ equals $H_T(z_{p,q}(T))$ times the positive factor $3F(3p^6q^6T)/8$ for eligible $T$ in the window. Evaluating $H_M$ at a freely chosen real argument still requires a passage back to integer starts.

Two facts in [PairTransfer](../farey-pairs/proof/PairTransfer.lean) make that passage.

1. If $H_M$ is nonnegative on $[0,12]$ and positive on $(19/2,12)$, every allowed final comparison has positive gap. Each fold has positive weights and retains a strictly positive unshifted term.
2. Suppose $z<12$, $F(M)z>19/2$, $K(F(M)z)>0$ and $H_M(z)<0$. Then for every cutoff there is an actual reversal. The same argument with $H_M(z)>0$ gives a start with both gaps positive.

For the second fact, $z_{p,q}(S)=F(M)z_{p,q}(MS)$ exactly. The [starting coefficient](../farey-pairs/proof/PairBound.lean) is below $19/2$. The [squarefree density construction](../farey-blocks/proof/CrossFloor.lean) gives one $S$ making the final score approach $z$ from below, with every new prime arbitrarily large and $\sum_{r\mid S}r^{-2}$ arbitrarily small. [Stability of the signed average](../farey-pairs/proof/PairGaps.lean) preserves both strict signs in this limit.

## Control near the first zero

Write $F=F(R)$ and $W=\prod_{r\mid R}w_r$ over primes. The [root lemma](../farey-pairs/proof/PairRoot.lean) and [lower interval estimate](proof/KernelBounds.lean) give $10.6<\rho\le10.7$ with $K(\rho)=0$, $K>0$ on $(9.5,\rho)$ and $K<0$ on $(\rho,11.4]$.

If $\rho W\le x\le11.4$, every argument in the recursion is at least $\rho$. The term with no shifts is strictly negative because $W>1$. This is [spread_negative](../farey-pairs/proof/PairEscape.lean). For a large product, $\rho W$ can exceed 12. We need a second argument that handles shifts past the zero.

## Control the positive terms from large shifts

Put $n=3q$, $m=1/(240q^7)$ and $C=4\cdot10^{-10}$. For $0<x\le11.5$ the [base estimate](proof/SharpBase.lean) is

$$
K(x)\le -m+C(10.7/x)^n.
$$

On $[10.7,11.5]$ the two positive tents vanish and the shifted negative tent gives $K\le-m$. Below 10.7, a positive tent with right endpoint $b$ is bounded by $(b-x)/11$ on $x\le b$ and vanishes above $b$. Multiplying by $(x/10.7)^n$ lets us use $(1-t)t^n\le1/382$ for $0\le t\le1$, $n\ge381$, with $t=x/b$. The first endpoint is 10.6 and $(106/107)^{381}<0.03$. The other endpoint is $10.6w_q\le10.7$, and its coefficient $v_q$ is at most $1/128$. After division by $11^6-11^4$ these bounds leave room for $m$.

The [two scalar estimates](proof/SharpWeights.lean) needed for each prime $r>q$ are

$$
F(r)^3\le u_r+v_rw_r,\qquad
F(r)^{19}(u_r+v_rw_r^{n+1})\le1.
$$

For the latter, $w_r^q\le e<11/4$. Hence the parenthesis is at most $1+19/r\le(1+1/r)^{19}$ and $F(r)(1+1/r)\le1$. Apply the recursion to obtain the [inductive estimate](proof/SharpEnvelope.lean)

$$
F^{19}H_R(x)\le -m F^{22}+C(10.7/x)^n.
$$

The first scalar estimate keeps the negative term large enough in magnitude. The second absorbs the extra power $w_r^n$ from evaluating at the shifted argument. At $q=127$ the ratio $C(107/114)^{3q}/(m(19/24)^{22})$ is below 0.286. Each integer increment multiplies it by at most $(128/127)^7(107/114)^3<1$. Thus $H_R(x)<0$ on $[11.4,11.5]$ whenever $F>19/24$.

## Extend up to the top of the window

Above 11.5 the base function is nonpositive. Follow the recursion until an argument first reaches 11.5 or below. Each step divides by at most $128/127$, so that argument still exceeds 11.4. The remaining product has density at least $F$. Its contribution is strictly negative by the preceding estimate. Paths never reaching the interval contribute at most zero. If $x\le11.5W$, taking every shift until the first crossing guarantees at least one strictly negative contribution with positive weight. This proves [landing](proof/SharpEnvelope.lean) for $11.4\le x\le\min(12,11.5W)$.

## A target exists for every feasible product

We have $W\ge1$ and $\sqrt F\le FW<1$, by multiplying the primewise inequalities $F(r)\le(1-1/r^2)^2$ and using $R>1$. In particular $FW>5/6$. The [target lemma](proof/SharpTarget.lean) shows the interval

$$
\max(9.5/F,\min(\rho W,11.4))<x<
\min(12,\rho/F,11.5W)
$$

is nonempty. For the first lower candidate use $F>19/24$, $\rho>9.5$ and $11.5FW>9.5$. For the second use $11.4<12$, $\rho W<\rho/F$ and $11.4<11.5W$. Every point in the interval has $9.5<Fx<\rho$ and satisfies either $x\ge11.4$ or $x\ge\rho W$ with $x<11.4$. This supplies the two strict signs. [Growth.lean](proof/Growth.lean) applies the transfer lemma for the given cutoff.

## What the size bound measures

If empty windows count, blocking is equivalent to $F\le19/24$. For $\log q\ge13000$, [ThinPrimes](proof/ThinPrimes.lean) bounds the reciprocal sum by $1/20$ for any set of $k$ primes above $q$ with $k^{21}\le q^{22}$. Using $F\ge1-2\sum_{r\mid R}1/r$ then [forces feasibility](proof/OrdinaryGrowth.lean). Consequently every such blocker has $k>q^{22/21}$ in this range. The threshold is enormous. The [sharper asymptotic](Prior.md) is a separate argument using classical prime estimates.
