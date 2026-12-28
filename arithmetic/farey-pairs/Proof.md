# Why the missing sizes depend on the two primes

[Statement and definitions](README.md) · [Formal comparison](proof/PairChange.lean) · [Infinite family](proof/PairFamily.lean)

**Follow-up.** The [complete criterion](../farey-growth/Proof.md) now covers every eligible multiplier at $(11,q)$ for prime $q\ge127$. This page preserves the earlier short-list argument and the proof for $(7,17)$.

The argument has one part shared by all pairs and two ways to control the sign. At $(7,17)$ we bound a function on eight closed intervals and check each proper subset separately. At $(11,q)$ we can choose a reversal point by formula for every sufficiently short list of primes.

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

This is [H_cons](proof/PairBridge.lean). The underlying distance identity is [difference](proof/PairGaps.lean), using [arm_lift](../farey-blocks/proof/SweepArm.lean) separately for both primes. In particular the gap at $T$ equals $H_T(z_{p,q}(T))$ times the positive factor $3F(3p^6q^6T)/8$ for eligible $T$ in the window. Evaluating $H_M$ at a freely chosen real argument still requires a passage back to integer starts.

Two facts in [PairTransfer](proof/PairTransfer.lean) make that passage.

1. If $H_M$ is nonnegative on $[0,12]$ and positive on $(19/2,12)$, every allowed final comparison has positive gap. Each fold has positive weights and retains a strictly positive unshifted term.
2. Suppose $z<12$, $F(M)z>19/2$, $K(F(M)z)>0$ and $H_M(z)<0$. Then for every cutoff there is an actual reversal. The same argument with $H_M(z)>0$ gives a start with both gaps positive.

For the second fact, $z_{p,q}(S)=F(M)z_{p,q}(MS)$ exactly. The [starting coefficient](proof/PairBound.lean) is below $19/2$. The [squarefree density construction](../farey-blocks/proof/CrossFloor.lean) gives one $S$ making the final score approach $z$ from below, with every new prime arbitrarily large and $\sum_{r\mid S}r^{-2}$ arbitrarily small. [Stability of the signed average](proof/PairGaps.lean) preserves both strict signs in this limit. The decimal targets below are exact rational numbers. The actual integer scores need only be near them.

## Why three is the first possible size at (7,17)

On $x\ge10.8$, the [base function](proof/PairSmall.lean) is

$$
K(x)=\max\left(0,\frac{34/3-x}{14521248}\right)
-\max\left(0,\min\left(\frac{16(x-133/12)}{3271350528},\frac{1183/96-x}{3271350528}\right)\right).
$$

It is positive from 10.8 up to the zero $\rho=2459757457/217121952$, then negative through 12. For a single prime $r\ge19$, take $z=\rho w_r<12$. The shifted term vanishes and the unshifted term is negative. The initial argument is $\rho(1-1/r^2)$, strictly below $\rho$ and above 10.8.

For two primes $r<s$ take $z=\min(11.99,\rho w_r w_s)$. The initial argument stays in $[10.8,\rho)$. If the second expression is smaller, every argument in the four-term expansion is at least $\rho$ and the unshifted one is larger. If the cap applies, each of the three terms with at most one shift has base value at most $-98\cdot10^{-12}$. The double shift leaves an argument at least 10.86, where the value is at most $34000\cdot10^{-12}$. After division by a positive common factor, the three negative terms have weights $(r-3)(s-3),r-3,s-3$ and the remaining term has weight 1. Since $r\ge19$ and $s\ge23$,

$$
34000-98(16\cdot20+16+20)=-888<0.
$$

Thus [every one- or two-prime multiplier](proof/PairLower.lean) permits a reversal. No finite search bound is used.

## Three examples with no smaller obstruction

Use the three lists in the [statement](README.md). [PairLow](proof/PairLow.lean) and positive folding cover the base of the interval through 10. To bound a tent on $[b,c]$ from below, put $b$ in its increasing expression and $c$ in its decreasing expression. For an upper bound interchange $b,c$. Use the lower bound for the positive arm and the upper bound for the subtracted arm. Positive folding preserves the bounds.

[PairBox](proof/PairBox.lean) proves monotonicity of this two-argument expression and equality with the profile, up to a positive factor, on the diagonal. After clearing denominators the comparisons use natural numbers only. The eight intervals have consecutive endpoints

$$
(640,704,736,752,760,764,766,767,768)/64.
$$

All lower bounds are strictly positive. The last subdivision matters. For the five-prime example the bound across the combined last two intervals is negative, while the two separate bounds are positive. [Exact interval audit](checks/Intervals.txt)

For each nonempty proper subset $M$ choose the final target by its smallest prime.

| Smallest prime | 19 | 23 | 29 | Greater than 29 |
|---|---:|---:|---:|---:|
| $z$ | 11.99 | 11.83 | 11.70 | 11.49 |

[PairCert](proof/PairCert.lean) checks the signs at $F(M)z$ and $z$. [PairDivisors](proof/PairDivisors.lean) proves the sublists include every divisor, and [PairExamples](proof/PairExamples.lean) verifies distinct primes above 17, cardinalities, strict signs and the full-block target 11.50. [PairChange](proof/PairChange.lean) identifies the earlier definitions at $(7,11)$ with the variable-pair definitions and combines the proofs.

A check at 12 alone can fail. For $(11,13)$ and $M=17$, $H_M(12)>0$ yet $H_M(11.5)<0$ and the corresponding initial sign is positive. [Lean proves an actual reversal for every cutoff](proof/PairEndpoint.lean).


## An infinite family where the exclusion grows

Fix $p=11$ and prime $q\ge127$. We exhibit a reversal for **every** nonempty block $M$ of $n$ primes above $q$ with $20n\le q$. There is no upper bound on those primes.

### Locate the zero

On $[10.55,11.4]$ define

$$
c=10.6w_q,\quad k=1.1(9.5+w_q),\quad
L=11(11^6-11^4)(q+1),\quad J=12q(q^6-q^4).
$$

[PairRoot](proof/PairRoot.lean) shows

$$
K(x)=\frac{u_q T_{11}(x,1)}{11^6-11^4}
+\frac{\max(0,c-x)}{L}-\frac{k-x}{J}.
$$

The first term is nonnegative and vanishes from 10.6 onward. We have $10.6<c\le10.7$, $11.4<k\le12$ and $J\ge(q-1)L>L$. At $x=10.6$ the positive contribution dominates since $(c-10.6)J\ge10.6L>(k-10.6)L$. Hence

$$
\rho=\frac{cJ-kL}{J-L}\in(10.6,c).
$$

The two linear terms cross at $\rho$. Thus $K$ is positive on $[10.55,\rho)$ and negative on $(\rho,11.4]$.

### Put the last shifted argument exactly at the zero

Let $W=\prod_{r\mid M}w_r$ and choose $z=\rho W$. Every argument in the expansion of $H_M(z)$ lies between $\rho$ and $z$. Taking every shift gives exactly $\rho$, hence zero. Taking no shifts gives $z>\rho$. Provided $z\le11.4$, all contributions are nonpositive and at least one is strictly negative. This is the induction in [PairEscape](proof/PairEscape.lean).

The same choice makes the initial argument

$$
F(M)z=\rho\prod_{r\mid M}(1-1/r^2)<\rho.
$$

The product stays close enough to 1. Bernoulli's inequality gives

$$
\frac1W\ge (1-1/q)^n\ge1-\frac nq\ge\frac{19}{20},
\qquad
F(M)W\ge(1-1/q^2)^n\ge1-\frac{n}{q^2}\ge\frac{2539}{2540}.
$$

Therefore $z\le10.7(20/19)<11.4$ and $F(M)z>10.6(2539/2540)>10.55$. Both score tests hold with strict signs. [PairLinear](proof/PairLinear.lean) proves the inequalities. [PairFamily](proof/PairFamily.lean) applies the transfer theorem for every cutoff.

### What the lower bound means

Write $\omega(M)$ for the number of distinct prime factors. **Every blocker** in this family satisfies $20\omega(M)>q$. The proof constructs reversals throughout the excluded range. It does not rely on an absence of allowed comparisons there.

For the ordinary minimum, [PairExistence](proof/PairExistence.lean) supplies the additional existence argument. Choose squarefree $R$ on primes above $q$ with $1/2<F(R)<3/4$. For any proposed allowed start, the initial score would be $F(R)$ times a number below 12 and consequently below 9, which is impossible. Some blocker therefore exists. The least blocking product has no smaller blocking divisor. For any prescribed $N$, choose a prime $q\ge\max(127,20N)$. All minimal blockers have more than $N$ factors, for every cutoff. The existence step allows an empty set of admissible comparisons. The [full criterion](../farey-growth/proof/Growth.lean) shows that a nonvacuous example is impossible throughout this family.

