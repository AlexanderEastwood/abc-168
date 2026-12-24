# How many messages make coherent sharing reliable?

The [quantum filter test](filter.md) allowed independent quantum sources between pairs of stations, with no messages during preparation. Now let the stations send classical messages while they work. There is a sharp threshold.

* To produce the coherent uniform label on $Q$ values with certainty takes exactly $`\lceil\log_2 Q\rceil`$ bits of worst-case classical communication. One sender and a single recipient suffice.
* If preparation uses at most $C$ bits, the probability of success $p$ and the accepted overlap $F$ with the desired pure state obey
```math
 \boxed{p F\le\min\{1,\sqrt{2^C/Q}\}.}
```
* This is sharp in its exponential rate even for perfect accepted states at every intermediate communication rate. It also holds for interactive protocols and arbitrary finite pair dimensions.

For the [minimal phase records](overlap.md), $Q=8^k$. Thus $3k$ bits of communication are necessary and sufficient for deterministic preparation of the **coherent** shared state. This assumes the desired label set. It does not assert a need for coherence in the phase correction task. For ten independent records with no communication the success ceiling is $1/32768$. Fifteen bits give a ceiling of $2^{-15/2}$. Thirty bits suffice for certainty.

## What counts as a message

We take each output register to have $Q$ levels. If extra levels are present, a local channel can preserve the target subspace and send the complement to a fixed label in a separate branch. This can only add target overlap.

The three stations may use public classical randomness. Their bipartite quantum sources must be independent conditional on that randomness. The overlap is the expectation of the target projector. Set $pF=0$ when $p=0$. Condition on this randomness first. The protocol is a finite classical communication tree with local quantum operations. Senders, recipients and the end of the protocol are specified by the public tree or charged as part of the transmitted information. There is no free signaling by silence, routing or timing. Private messages can be made public for an upper bound, with additional listeners ignoring them. No quantum systems travel once the sources have been distributed. A binary tree of depth $C$ has at most $2^C$ possible complete transcripts. After fixing all quantum outputs an observer may accept or reject runs by flags, with no further corrections. If flags are used during preparation they must be counted as messages.

## A comparison experiment that accounts for all branches at once

The product-input comparison and the decomposition into local maps along a fixed transcript follow [Sun, Sections 2 and 3](https://arxiv.org/pdf/2611.32886#page=8). Here we combine that comparison with the quantum Finner inequality and count the possible transcripts explicitly.

First ignore final acceptance. For each transcript $t$ write $`\sigma_t`$ for the unnormalized output, with trace $`p_t`$, and
```math
 g_t=\langle G_Q|\sigma_t|G_Q\rangle,\qquad
 |G_Q\rangle=Q^{-1/2}\sum_{j=1}^Q |j,j,j\rangle .
```
Compare the protocol to the same tree run on the product of the three local input marginals. This removes correlations across stations while preserving exactly what each one sees locally before any communication. Write $`q_t`$ for the transcript probability in that experiment. Both transcript distributions sum to one.

**For every transcript, $`Q g_t^2\le q_t`$.** To see this, freeze the incoming messages of each station to their prescribed values on that path. Each station now works locally, declaring failure if any of its own outgoing messages disagrees with the transcript. Keep private histories and sum over all uncommunicated outcomes. The three success maps are trace nonincreasing local maps whose product on the original sources gives $`\sigma_t`$. This follows by composing the local operations along the path, since operations on different stations commute. A trace-preserving experiment adds a local failure symbol at each station.

Measure the successful outputs in the label basis. Write $`a_j,b_j,c_j`$ for the unconditional local probabilities of success and label $j$ in this frozen experiment. Each sum may be below one because a station can reject its own path. Their sums $A,B,D$ are precisely the three local success probabilities on the product input too. Thus $`q_t=ABD`$. On the original pair sources the [quantum Finner inequality, Theorem 2](https://arxiv.org/pdf/1901.08287#page=3) bounds the probability of three successes all with label $j$ by $`\sqrt{a_j b_j c_j}`$. Positivity and Hölder, just as in the [filter proof](filter.md#upper-bound), give
```math
 g_t\le Q^{-1}\left(\sum_j (a_j b_j c_j)^{1/4}\right)^2
 \le \sqrt{ABD/Q}=\sqrt{q_t/Q}.
```
The product-input experiment is essential to the count. It makes the squared bounds sum to at most one after multiplying by $Q$.

For $K$ possible transcripts, Cauchy–Schwarz now gives
```math
 pF\le \sum_t g_t\le \sqrt{K\sum_t g_t^2}\le\sqrt{K/Q}.
```
The first inequality follows by dropping only a positive rejected contribution. Average over the public random seed to get the same conclusion. The seed by itself cannot remove the bound.

## Random lengths and equality

If the output is perfect with certainty, positivity forces $`g_t=p_t`$ for every transcript and almost every public seed. Consequently
```math
 \sum_t p_t^2\le 1/Q,\qquad
 \mathsf H(t)\ge-\log_2\sum_t p_t^2\ge\log_2 Q.
```
Here $`\mathsf H`$ is the Shannon entropy for the fixed seed, with the first comparison by Jensen. Prefix-free binary transcripts therefore need at least $`\log_2 Q`$ bits on average, by the Kraft inequality. If $K=Q$ then every transcript has probability $1/Q$ and also $`q_t=1/Q`$. This gives a necessary test for an optimal protocol.

## A matching preparation

One station holds one half of each of two independent maximally entangled pairs of dimension $Q$. The other stations hold the remaining halves. In the notation of the two indices $i,j$ at the central station, apply the reversible map $`(i,j)\mapsto(i,j-i\bmod Q)`$ and measure its second register. Send that difference to the station holding the other $j$. Subtracting it there leaves the normalized uniform coherent sum over $(i,i,i)$. The transmitted value takes exactly $Q$ possibilities. This proves the deterministic claim without a third edge.

For $Q=2^b$ and an integer budget $`0\le C\le b`$, split the label into $C$ bits and $b-C$ bits. Prepare the first part by this protocol and the rest by [independent local filtering](filter.md#matching-the-exponent). Their tensor product gives the desired state exactly on acceptance. Thus
```math
 -\log_2 p=(b-C)/2+O(\sqrt{b-C}+1).
```
If $C=b$ take only the deterministic step. This proves sharpness in the leading exponent, with no claim to the best finite constants. This construction optimizes the communication exponent with unrestricted pair dimensions. The [weighted cost](price.md) and [individual edge budgets](frontier.md) give simultaneous limits on pair capacity, success probability and messages.

Run **python3 -I -B metric/check_messages.py** for [finite checks](check_messages.py) and [results](messages_results.txt).
