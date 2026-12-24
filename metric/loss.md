# How much coherent advantage survives lost probes?

**The crossover occurs when the expected number of losses is of order one.** This statement is about a particular physical error model. A lost particle takes its path register **and** internal spin with it. An accessible flag reports the loss, but the environment is inaccessible. The loss occurs after the chosen forward transport, independently with the same probability $`\eta`$ on every attempted probe. There is no herald before transport, no extra passage for a surviving probe and no retry outside the budget.

## 1. Sharp rate

Take the [two null-wave families](silent.md) with the [smoothness and velocity budgets](precision.md). Use $`s=m+\beta`$, $r=1-1/p$ (replace $`p<2`$ by $2$ for a finite $v$ interval), $a=s+2+r$ and $N$ attempted probes. Set $`q=1-\eta`$ and

```math
d_N=\min\left\{1,\max\left\{N^{-1},\sqrt{\frac{\eta}{qN}}\right\}\right\},
```

taking $`d_N=1`$ if $q=0$. The minimax root-mean-square error for the signed motion at an interior point has order

```math
\boxed{d_N^{s/a}.}
```

The constants are uniform over $`0\le\eta\le1`$, including $N$-dependent losses. The upper bound can be attained **without knowing the loss probability**. For a Lipschitz function with bounded angular energy this gives order $N^{-2/7}$ if $`N\eta`$ stays bounded and $N^{-1/7}$ at a fixed nonzero loss strictly below one. If only a bounded expected number survive, uniform consistency fails.

Allow arbitrary probe entanglement, reference systems, quantum memory, sequential decisions and controlled choices among allowed arms, subject to the following conditions.

* Each query applies one complete transport. All route information used coherently *in the query* and its two-level spin undergo the same whole-probe erasure. Retained memory can be correlated with them. No extra register receives the result before the erasure.
* As in [the forward experiment](wilson.md), the field is reproducible, arms are labelled and gauge choices at endpoints are unobservable. More precisely the strategy's outcome law is unchanged under a common local change of frame at all endpoints, or all query endpoints are outside a fixed neighborhood of the test time. In the latter case the two lower-bound frame changes are identity there. Choose that neighborhood small enough to contain the local test but leave room for the calibration. There are no intermediate field samples, probe backreaction, or other channels reporting the profile.
* The achieving scheme uses prescribed routes, spin preparation and collective readout. Even completely recording every path in a separate environment is harmless to it, provided that recording acts only on the route and leaves the spin unchanged. This assumption differs from erasing the whole probe.

For context, the [qudit erasure model of Albarelli and Demkowicz-Dobrzański, Eq. 29](https://arxiv.org/pdf/2104.11264#page=9) uses the opposite convention for the loss parameter. [Kurdziałek and collaborators](https://arxiv.org/abs/2212.08106) give general adaptive metrology bounds. We give a direct finite two-input argument for this inverse problem.

## 2. Why adaptive strategies cannot beat this rate

Use the two profiles from [the smoothness lower bound](precision.md) differing by a constant times $h^s$ at the test point. After the two frame changes, every allowed arm has transport matrices differing by at most $C h^a$ in operator norm. The same holds for a direct sum controlled by route. The changes of frame are common functions of spacetime position. The operational assumptions therefore allow this comparison for an entire strategy.

Write $`A_0,A_1`$ for the two query unitaries, $`W=A_0^\dagger A_1=\exp(iH)`$, with $H$ Hermitian of norm $O(h^a)$ from the principal logarithm. For $`0<\eta\le1`$ purify the channels by the two isometries

```math
V_b|x\rangle=\sqrt q\,A_b|x\rangle |0\rangle_E
+\sqrt{\eta}\,|\mathrm{lost}\rangle R_b |x\rangle_E,
\qquad R_0=1,\quad R_1=\exp(-iqH/\eta).
```

The environmental copy of the input is orthogonal to the success flag $`|0\rangle_E`$. On erasure, tracing the environment removes every effect of $`R_b`$, even on entangled inputs. The orthogonal loss flag in the output gives

```math
\left\|V_0^\dagger V_1-I\right\|
=\left\|q e^{iH}+\eta e^{-iqH/\eta}-I\right\|
\le \frac{q}{2\eta}\|H\|^2 .
```

The linear terms cancel and $`|e^{ix}-1-ix|\le x^2/2`$. This bound holds without requiring $`h^a/\eta`$ to be small.

Purify the intervening operations as common isometries, retaining classical histories in orthogonal registers. At each step the overlap of the two global states changes by at most the displayed bound, by inserting $`V_0^\dagger V_1-I`$ on the active query. This works for adaptively chosen routes by taking a controlled direct sum and the corresponding blockwise $`R_b`$. Earlier environments never interact again. Consequently the final vector distance is at most $`C\sqrt{Nq/\eta}\,h^a`$. A separate hybrid bound $CNh^a$ holds for all losses by using identical $`R_b`$ and adding the distances one query at a time, also for $`\eta=0`$ by dropping the erased branch.

For $`h=c d_N^{1/a}`$ and sufficiently small fixed $c$, the better bound is below $1/2$. Total variation for any final readout is at most the purified vector distance. Thus the two input values cannot be distinguished with vanishing total testing error. Classifying by the closer of the two values yields the claimed root-mean-square lower bound.

## 3. Two constructions for reading one trace

Let $`G=U^\dagger V`$ be the relative transport, $`t=\mathrm{tr}(G)/2`$, $x=t^2$. All the finite stencils used in [the forward reconstruction](precision.md) may be confined to $`t\ge1/2`$. Indeed shorten the reference and test intervals so each of the finitely many relative products is uniformly close to identity, preserving the strictly positive calibration separation at a fixed small reference scale. Clip an estimate of $x$ to $[1/4,1]$ and take the positive square root, a Lipschitz operation there.

**Small and moderate losses.** We use the [fixed-route spin construction](spins.md). With $m$ odd probes on each arm and no losses it gives an unbiased estimate of $x$ with variance at most $C/m^2$. In the presence of losses take a dyadic integer $K$ (a power of two) and use independent blocks at

```math
k_i=K/2^i,\qquad m_i=2k_i-1,\qquad 0\le i\le\log_2 K .
```

Use the first block in which every probe survives. This costs less than $8K$ attempted probes even if all blocks are sent. Suppose $`q\ge1/4`$. A usable block occurs with probability at least $1/16$ because the last block uses two probes. Conditional on the entire loss pattern, each selected estimate is unbiased since the blocks were independently prepared and losses are state-independent.

Write $J$ for the selected index. Then

```math
\mathbb E[k_J^{-2}\,;\,\text{success}]+\Pr(\text{all blocks fail})
\le C(K^{-2}+\eta^2).
```

To see this, a block fails with probability at most $`4\eta k_i`$. Start at the first index $`i_0`$ with $`4\eta k_{i_0}\le1/2`$, or at the last index if none qualifies. Then $`k_{i_0}^{-1}\le K^{-1}+16\eta`$. Through $`i_0`$ sum the geometric costs $`k_i^{-2}`$. The probability of reaching $`i_0+d`$ is at most $2^{-d(d+1)/2}$, so the remaining costs sum to at most a constant times $`k_{i_0}^{-2}`$. The probability all fail is at most that of reaching the last index, whose cost is one.

Repeat this set of blocks independently $R$ times. Average the usable outputs, returning zero if none succeeds. For $B$ binomial with $R$ trials of success probability $`\pi`$, one has $`\mathbb E[1/B\,;\,B>0]\le2/((R+1)\pi)`$ by summing $2/(B+1)$. Also $`(1-\pi)^R\le C(1-\pi)/R`$ for $`\pi\ge1/16`$. Thus the mean-square error in $x$ is at most

```math
C(K^{-2}+\eta^2)/R .
```

Discarding an entire large experiment at the first erasure would miss this bound when the expected number of losses is of order one.

**Large losses.** Here a different preparation avoids needing two particular particles to survive together. For each group send $m$ probes on each arm, all in the same pure spin state with uniformly random Bloch vector $n$. This ensemble can be prepared by averaging over a common rotation. If both arms have survivors, use one survivor on each side and measure the swap operator $S$ on that pair, with outcomes $`\pm1`$. Select indices using only the flags. The conditional mean, averaged over the initial spin, is

```math
\mathbb E S = \mathbb E_n |\langle n|G|n\rangle|^2
=t^2+\tfrac13(1-t^2).
```

Indeed $`G=tI+i v\cdot\sigma`$ for the Pauli matrices $`\sigma`$, $`|v|^2=1-t^2`$, and $`\mathbb E_n(n\cdot v)^2=|v|^2/3`$. Hence $(3S-1)/2$ is unbiased and bounded. The group succeeds with probability $`(1-\eta^m)^2\ge c\min(1,m^2q^2)`$. Repeat $R$ independently randomized groups and average successful ones, with zero as fallback. The same binomial calculation and $`(1-\pi)^R\le1/(R\pi)`$ bound the mean-square error by

```math
\frac C R\max\{1,(mq)^{-2}\}.
```

Thus choosing a group size of order $1/q$ requires only order $1/q$ attempts per successful comparison even with fully marked paths.

## 4. Choosing scales without knowing the loss

Use a pilot of $n$ probes to count losses $L$ and survivors $S=n-L$. The pilot is independent of all subsequent groups. Allow up to $8n$ additional probes for each of the bounded number of required traces, including all calibration choices. Then $n$ can be taken proportional to $N$ with a fixed total budget. Bounded small budgets can use a constant estimate.

Set

```math
D^2=\frac{1+L}{n(1+S)},\qquad h=c D^{1/a}
```

with $c$ fixed and small. The maximum $D^2$ is at most two. If $`L\le n/2`$, take $K$ the largest dyadic integer at most $n/(1+L)$, $`R=\lfloor n/K\rfloor`$. Otherwise take the random spin groups with $`m=\lceil n/(1+S)\rceil`$, $`R=\lfloor n/m\rfloor`$. Allow $`n\ge2`$. Denote the conditional mean-square bound for each trace by $V$.

For completeness put

```math
d^2=\frac{1+n\eta}{n(1+nq)},\quad
A=\frac{1+L}{1+n\eta},\quad B=\frac{1+S}{1+nq}.
```

Then $d$ is comparable to $`d_N`$, $D^2=d^2 A/B$. All fixed positive and negative moments of $A,B$ are uniformly bounded. For any binomial $X$ of mean $`\mu`$, expand integer moments via factorial moments at most $`\mu^j`$. For inverse moments use $`\Pr[X<\mu/2]\le e^{-\mu/8}`$, obtained by applying Markov to $2^{-X}$. These suffice also for products by Hölder's inequality.

* In the first branch with $`q\ge1/4`$, the conditional bound is $`V\le C(1/(nK)+\eta^2 K/n)\le C d^2(A+A^{-1})`$.
* In the second branch with $`q\le3/4`$ and $`nq\ge1`$, it is $`V\le C(m/n+1/(nmq^2))\le C d^2(B+B^{-1})`$.
* If $`nq<1`$, the target error is of constant order and global clipping suffices. Selecting the first branch when $`q<1/4`$ or the second when $q>3/4$ has probability exponentially small in $n$ by a binomial tail bound. For example use the exponential moment at $`\log 3`$ of the rarer count for the upper tail at $n/2$.

By the [clipped reconstruction](precision.md) the conditional mean-square error outside these exceptional pilots is at most

```math
C\left(h^{2s}+V h^{-2(2+r)}\right).
```

This uses the same conditional variance bounds for each new calibration or stencil estimate. A calibration error of fixed positive size has probability $O(V)$, covered by clipping. Substitute $h=cD^{1/a}$ and average using the moment bounds to get $O(d^{2s/a})$, proving the upper bound.

## 5. Simultaneous limits on loss and entanglement

In the [parallel batch model with entanglement depth](spins.md) let the depth cap be $`1\le T\le N`$. Then the same theorem holds with $`d_N`$ replaced by

```math
\max\left\{d_N,(NT)^{-1/2}\right\}.
```

The two lower bounds apply individually. One may simulate erasures locally just before measurement in the lossless depth model, and the erasure lower bound already allows unrestricted depth.

For the upper bound use the versions of the fixed-route estimates separable across arms in [sections 3 and 5](spins.md), including the single-spin case. In the first branch cap the dyadic choice $K$ by $`\lfloor(T+1)/2\rfloor`$ before rounding down to a power of two, so $`2K-1\le T`$. In the second branch the random spin groups are already mixtures of products. Replace $d^2,D^2$ by their respective maxima with $1/(nT)$. Indeed capping $K$ adds at most $C/(nT)$ to the bound for $V$, and taking these maxima moves the ratio $D^2/d^2$ toward one. The same averaging argument gives the claimed order.

## 6. What is actually lost?

A detector that forgets only the outgoing spin while preserving the coherent path label is a different channel. Even a fresh mixed spin then leaves the normalized trace in the path interference signal, as in [the binary experiment](precision.md). The whole-probe lower bound cannot be used for this case. See the [retained-path theorem](discard.md) for the sharp result. The model also makes no prediction for unflagged or correlated loss without further analysis.

Run `python3 -I -B metric/check_loss.py` for [numerical and algebraic checks](check_loss.py) and see the [recorded results](loss_results.txt). The risk estimates and uniform bounds rely on the proofs above.
