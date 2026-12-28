# Why three, four and five are missing

[Exact statement](README.md) · [Lean classification](proof/BlockClassification.lean) · [Larger construction](Proof.md) · [Independent check](checks/GapAttack.py)

A block is a nonempty product of distinct primes above 11. In the specified 7/11 comparison it is **minimal** if it prevents a reversal, but every proper divisor greater than one permits one. Starting levels can depend on the divisor. Write $F$ for the density, $H$ for the folded sign function and $K=H_1$ for the base function defined in the [construction guide](Proof.md).

## 1. The five divisors

For blocks on at most five primes, the question has a short answer. Test divisibility by

$$
13,\quad 17,\quad 19\cdot23,\quad 19\cdot29,\quad 19\cdot31.
$$

If any divides the block, every regular final comparison has positive gap. If none divides the block, some allowed comparison has positive initial gap and negative final gap, for every prescribed cutoff on the auxiliary primes. This is [walk_test](proof/BlockClassification.lean). The test has no upper bound on the primes themselves.

The one-prime criterion allows a reversal exactly from 19 onward. For two primes $p<q$, it requires $p\ge19$ and, if $p=19$, also $q\ge37$. The [one- and two-prime proofs](proof/GapSmall.lean) give precisely the five listed minimal cases, each with a strict nonvacuous witness. [GapForbidden](proof/GapForbidden.lean) proves that the positive final sign persists under multiplication by more primes, with no bound on the size of the resulting block. For a pair dividing $R$, absorb the remaining factors into the final comparison and apply the pair bound with cutoff **zero**. The bound uses only regularity of the final level. This avoids imposing the original auxiliary cutoff on primes already in $R$.

It remains to show that any block of size three, four or five avoiding all five divisors permits a reversal. This would rule out minimality, since each of those five divisors would be a proper subblock.

For example, $19\cdot23\cdot37$ is blocked by the smaller pair $19\cdot23$. Replace 23 with 41 and the new triple $19\cdot37\cdot41$ admits a reversal. Neither triple is a minimal blocker.

## 2. Two lists cover infinitely many candidates

Sort the prime factors. If 19 is present, it is the smallest factor, and its forbidden partners force the others to start at 37. Otherwise the smallest factor is at least 23. The [sorting lemma](proof/GapSort.lean) gives these two possibilities.

| Fixed prime | Remaining primes bounded below in order | Lower bound on $F(R)$ | Upper bound on $10^9 G_R(12)$ |
|---|---|---:|---:|
| 19 | 37, 41, 43, 47 | 0.855 | −0.0261 |
| None | 23, 29, 31, 37, 41 | 0.843 | −0.0094 |

A shorter list uses only its initial positions. The bounds are rounded outwards from the [exact fractions](checks/GapAttack.txt). Here $G_R$ is $H_R$ divided by the positive product of the sums of the two branch weights $u_p+v_p$. The density increases when a prime is enlarged or removed. For the endpoint this substitution is unsafe on its own. In fact, replacing 47 by 53 **increases** the normalized singleton endpoint.

## 3. The comparison that works

For each remaining prime $p$, select a multiplier $w_p=p/(p-1)$ with probability $\mu_p=(p-1)/(p^2-2p-1)$ and select 1 otherwise. The choices are independent. Put $W$ equal to their product. By [normalizing the fold](proof/GapMean.lean), the endpoint is the average of one of two functions of $W$.

$$
J(t)=tK(12/t),\qquad
J_{19}(t)=(1-\mu_{19})J(t)+\mu_{19}J(tw_{19}).
$$

Use $J_{19}$ when 19 is present. For either function $f$, take the running maximum

$$
U_f(t)=\max_{1\le s\le t} f(s).
$$

Pair each actual prime $p$ with its lower bound $b$. Both $w_p$ and $\mu_p$ decrease with $p$. Split the two decisions into three cases.

| Probability | Actual multiplier | Bounding multiplier |
|---|---:|---:|
| $1-\mu_b$ | 1 | 1 |
| $\mu_b-\mu_p$ | 1 | $w_b$ |
| $\mu_p$ | $w_p$ | $w_b$ |

The actual product is always at most the bounding product. For unused positions the actual multiplier is 1. Hence the actual average of $f$ is at most the average of $U_f$ on the bounding list. This discrete argument is formalized in [mean_compare](proof/GapMean.lean).

**Why is the running maximum easy to compute?** On an affine piece $K(x)=A-Cx$, the transformed function is $At-12C$. [GapShapes](proof/GapShapes.lean) proves the following using the exact line coefficients.

| Function | Decreasing up to | Increasing from there through | Smallest nonunit product on the bounding list |
|---|---:|---:|---:|
| $J$ | $45/44$ | $6/5$ | $41/40$ |
| $J_{19}$ | $135/133$ | $10/9$ | $47/46$ |

In each row the smallest nonunit product has already recovered to at least the value at 1. The largest possible product is inside the stated interval. Thus $U_f=f$ on every product that the bounding list can give, including 1. [GapEnvelope](proof/GapEnvelope.lean) proves this equality of averages. The two exact endpoint computations in [GapCompare](proof/GapCompare.lean) therefore suffice for arbitrarily large primes.

For 19, the order of these operations matters. Averaging over 19 **before** taking the maximum gives the negative first bound. Including 19 among the movable primes gives an upper bound of about $+0.01930$ in the same scaled units, too weak to decide the sign.

## 4. Return to the actual walks

Both rows have negative endpoint and density above $19/24$. Consequently [reverse_endpoint](proof/BlockReverse.lean) supplies an allowed reversal with strict inequalities. The endpoint 12 itself is excluded. Continuity moves a negative endpoint inside the window, and a separate near-root construction handles the case where the starting score would otherwise be too high. The [density argument](proof/BlockRange.lean) gives an integer cofactor beyond the prescribed prime cutoff.

Thus a block of size three through five either contains a smaller obstruction or permits a reversal. Neither case is minimal. This proof does not require an endpoint criterion for general blocks. In particular, a negative endpoint alone can be misleading when $12F(R)\le19/2$. The [independent checks](checks/GapAttack.txt) include such an example.

## 5. Exact scope of the classification

The [large construction](Proof.md) supplies strict examples of every size at least six. The [joint witness](proof/BlockClassification.lean) attains every possible size with the same block working for all cutoffs. Lean separately proves the classification for the real sign profile. A sign obstruction means $H_R(x)\ge0$ on the whole open interval. This property passes to multiples by positive folding. A reversal rules it out by the sign transfer theorem. [GapSign](proof/GapSign.lean) checks that the constructed large blocks satisfy both notions.

The five-divisor test is sharp. At every size at least six there is a minimal blocker containing none of the five divisors. Conversely, [reversing_examples](proof/GapEscape.lean) gives blocks that permit reversals at **every** positive size, even when all their primes must exceed an arbitrarily chosen bound. The number of primes determines which sizes can be minimal. Deciding every individual larger block is a separate question.
