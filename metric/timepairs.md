# When a slow link and a quiet station cost separate factors

Seven stations on a line want a shared coherent label with eight values. Signals take one tick per link. Give them one tick. Also limit the **second** station to one outgoing bit. The others have ample bandwidth.

| Constraint | Best probability of a perfect accepted state |
| --- | ---: |
| Deadline alone | $1/8$ |
| Sender limit alone | $1/4$ |
| Both | **$1/32$** |

Move that same limit to the **fourth** station. With both constraints the answer becomes **$1/8$**. Its position determines whether one cut can account for both obstacles.

## 1. The experiment and the answer

Use the [deadline experiment](deadline.md#1-model-and-result). Stations on a line have independent pairs on neighboring links, conditional on public randomness. They have finite local quantum operations, no processing before time zero, instantaneous local computation and positive link delays, possibly asymmetric. An observer can select runs by classical records **after** the outputs are frozen at time $T$. Sending the result back to fix an output is forbidden. The desired state is $`Q^{-1/2}\sum_j |j\rangle^{\otimes n}`$ with $Q=2^b$, $b$ a positive integer.

Cap station $i$ at $`C_i`$ outgoing classical bits on every run, with integer caps. Take public fixed transmission slots along neighboring links, with arbitrary adaptive contents. One charged slot can broadcast its bit to both neighbors at the corresponding link delays. The same slot is never forwarded automatically beyond those neighbors. The construction uses only point-to-point slots. It imposes no aggregate cap beyond the individual ones. The upper bound also allows adaptive schedules with the following explicit no-free-signaling property. Replacing the outgoing bits of any chosen group by prearranged streams can be implemented with **no signals from that group**. Each recipient can simulate the corresponding incoming messages from those streams, the public schedule and its own available history. In particular timing, message count, silence or routing cannot convey extra information. A blind guess of the bit contents alone would fail if any such signal were available. Forwarded bits count at the relay too.

Label stations consecutively from left to right. Use the following intervals of **links**. Write $[a,c)$ for the links between stations $a$ and $c$, namely $`(a,a+1),\ldots,(c-1,c)`$.

* **Deadline.** If no pair source has an endpoint within directed delay $T$ of $a$ and an endpoint within directed delay $T$ of $c$, give $[a,c)$ weight $b$. The endpoints used may differ.
* **Budget.** For every interior station $i$ give $[i-1,i+1)$ weight $`(b-C_i)_+`$. Both kinds of interval can occur at the same location.

Let $L(b)$ be the maximum sum of weights of **link-disjoint** intervals. They may touch at a station. The empty choice is allowed. Then
```math
 \boxed{\max_{F=1} p=2^{-L(b)} .}
```
Here $p$ is acceptance probability and $F$ the accepted expectation of the target projector. Arbitrarily large initial pairs do not improve the bound. One maximally entangled pair of local dimension $Q$ on each link suffices. As usual pair rank below $Q$ across even one link makes exact success impossible, since each fixed local branch can only decrease Schmidt rank across that cut.

**A new input.** The same formula gives the best exact probability of [coherently encoding an unknown input](encoding.md#1-the-experiment) injected at either endpoint. Put the origin at the left end and prepend one fictitious station $R$. Its only pair is the reference-input pair on the new first link. No messages may traverse this link. Its directed delays are infinite. Compute the intervals on the extended line, including the budget of the origin, now an interior station. A cover using the first pair can still move right from the origin. The construction acts only on the actual stations.

For the original seven-site example number the sites $`1,\ldots,7`$. In one tick a pair can cover four consecutive sites. Thus $[3,7)$ has weight three. The sender interval $[1,3)$ has weight two and fits next to it. Moving the limit to station four puts $[3,5)$ across every four-link deadline obstruction. In that case the maximum weight stays three.

The timing model is related to the [hyperedge radius of Xu, de Vicente, Sun and Yu](https://arxiv.org/pdf/2311.13945#page=4). The input version uses [Harrow's coherent bit](https://arxiv.org/pdf/quant-ph/0307091#page=1). The result here concerns postselection and prescribed local bit budgets. It assumes signal delays and makes no priority claim.

## 2. Silencing senders in the converse

Choose a set $D$ of stations. Replace all their outgoing bits with independent fair guesses, known in advance to those who simulate the messages. The simulated stations otherwise use the original protocol, ignoring extra knowledge. Each replaced sender flags any disagreement with what it would actually send. The observer requires all these checks as well as original acceptance. On runs with fewer than $`C_i`$ bits from $i$, check extra guessed bits against zero locally so that exactly $`C_i`$ guesses must match. For each original path, precisely one string of checked guesses works. Induction along the protocol therefore gives the original unnormalized accepted operation multiplied by $`2^{-\sum_{i\in D}C_i}`$. The flags affect no output before selection. If an inconsistent history would request extra bits beyond a cap, prescribe a fixed continuation without further signals. Such a history cannot pass all checks.

In this simulation give all outgoing directions from $D$ infinite travel time. Incoming messages are still allowed. Initial pairs incident to $D$ are untouched. For any output, its possible sources are all links incident to stations that can reach it by $T$ in the modified line. These links form an interval. Condition on the seed and the guessed streams before applying any independence argument.

Take an optimal packing with zero weights omitted. Silence the center of every selected budget interval. Each selected interval now has endpoints with disjoint past source sets. For a deadline interval this was already true. For a budget interval a source reaching the left neighbor of a silent center cannot reach the right one. On a line the left and right boundaries of the possible-source intervals are both nondecreasing as the output moves right, because all paths to a farther output pass through the intervening sites. The fictitious reference also obeys this rule.

Consequently $k$ selected intervals give $k+1$ output stations with pairwise disjoint past source sets. Take the first left endpoint followed by all selected right endpoints in order. These outputs have independent unconditional label distributions at fixed seed and guesses. All systems in their pasts are separate and operations outside the union of pasts disappear by trace preservation. This includes $R$ in the input test if selected, with the normalized maximally entangled input and reference initially treated as one more independent source.

For $`k\ge1`$ the [disjoint past inequality](deadline.md#3-what-selection-can-buy) now gives
```math
 2^{-\sum_{i\in D} C_i}p(QF)^k\le1 .
```
It applies even when conditional success depends on the random guesses. In the input case $F$ denotes Choi overlap. At $F=1$ the inequality gives exactly the sum of the chosen weights as a lower bound on $`-\log_2 p`$. For an empty packing use $`p\le1`$.

## 3. Turning the packing into a protocol

For each station index $j$ let $`d_j`$ be the maximum packing weight among intervals ending at or before $j$. It starts at zero. At each subsequent station take the maximum of $`d_{j-1}`$ and $`d_a+w`$ for each interval $[a,j)$ of weight $w$. The recurrence follows by considering the last selected interval. Place $`d_{i+1}-d_i`$ cut marks on link $(i,i+1)$. They are nonnegative integers at most $b$. Every listed interval contains at least its weight in marks and the total is $L(b)$.

Read the marks from left to right, assigning them cyclically to digits $`1,\ldots,b`$. No link gets the same digit twice. A run of at least $`r\le b`$ consecutive marks always uses at least $r$ distinct digits. For each digit split the line at its marks into consecutive blocks.

* No block contains a deadline interval. Its extreme stations can therefore be reached from a common pair. For a nonsingleton one may choose that pair **inside** the block. If the source lies outside, the boundary link just inside on that side does at least as well. Its endpoints cover the entire block since propagation follows the line. A singleton uses an incident pair.
* Each interior station $i$ is on the boundary of a block or is a singleton for at least $`(b-C_i)_+`$ digits, since that many digits cut at least one adjacent link.

Apply the [difference measurements](deadline.md#4-a-protocol-attaining-the-bound) separately for each digit, including link pairs at the cuts. Keep one incident register and measure only the differences to the others. Within each nonsingleton block propagate cumulative corrections outwards from the chosen pair. This produces its digit everywhere in the block by $T$. Each station strictly inside that block sends one bit, and block endpoints send none. A singleton needs no message. Thus every station meets its cap.

All relative differences between chosen pairs can be inferred later from the local records, including across cuts. The observer accepts exactly when all block digits match, separately for each digit. For $s$ blocks this costs at most $s-1$ independent binary equalities, since some blocks could choose the same pair. Conditioning on these differences leaves a uniform coherent digit. Across all digits the probability is at least $2^{-L(b)}$, which matches the converse.

With the reference station present, its block must use the first pair even if $R$ is alone. No transmission to or from $R$ is needed. At the origin include the actual input in the local differences. The proof on a maximally entangled input gives the ideal pure Choi state on acceptance. By [the Choi argument](encoding.md#1-the-experiment) the same success probability holds for every input and the accepted channel is exactly the desired isometry. Thus the fictitious pair serves only to analyze the protocol.

## 4. Some exact points with errors allowed

For the **known state**, replace $b$ by $h$ in all interval weights, keeping the same physical caps and deadline. For any real $`0\le h\le b`$ and $`F\ge 2^{h-b}`$, the converse in section 2 gives $`p\le2^{-L(h)}`$. For integral $h$ this is attained. Apply the protocol to the first $h$ digits and set the other outputs to zero. Its squared overlap is $2^{h-b}$. In particular the maximum unconditional overlap is $1/Q$ whenever the deadline alone prevents certainty. Otherwise it is $`2^{\min(b,\min_{i\;\mathrm{interior}} C_i)-b}`$, taking an empty minimum to be infinite. These integer points alone do not determine the entire tradeoff curve.

If the maximum permitted log pair dimension on link $e$ is $`u_e`$, we additionally need $`h\le\min_e u_e`$. Across that link each branch has Schmidt rank at most $`2^{u_e}`$. Its squared overlap with the target is at most $`2^{u_e}/Q`$ by projecting the target onto the branch support on one side of the cut. Averaging preserves this inequality. The extra condition suffices at integral $h$ because the smaller construction needs only rank $2^h$ per link.

There is therefore an exact limiting tradeoff for this choice of resources. Hold the layout and deadline fixed, and allow a jointly processed block of $N$ rounds' worth of resources at time zero. Give link $e$ a log dimension budget $`N u_e`$, sender $i$ at most $`\lfloor N c_i\rfloor`$ bits and the target $`\lfloor N R\rfloor`$ bits. For nonnegative $`\Lambda,\Gamma`$, require $`p\ge 2^{-N\Lambda-o(N)}`$ and $`F\ge 2^{-N\Gamma-o(N)}`$. The exact conditions are
```math
 h=(R-\Gamma)_+\le\min_e u_e,\qquad
 \Lambda\ge L_c(h).
```
Here $`L_c`$ uses $`c_i`$ for the caps. Necessity follows by dividing the inequalities by $N$, since the maximum over finitely many packings is continuous in all the rates. For sufficiency round $Nh$ down. This changes the required exponent by at most a constant after also rounding the capacities. This rate statement lets us choose the initial pairs. Prescribing nonuniform spectra would be a different experiment.

## 5. Unknown input without selection

Here is a separate exact formula for the **channel** on a line. Return to freely sized pairs and require $p=1$. Assume the endpoint input can reach every station by $T$. On the extended line, write $`d_i=(b-C_i)_+`$ for each interior station, including the origin. Set
```math
 D_2=\max\left(\{0\}\cup\{d_i\}_i\cup
 \{d_i+d_j: |i-j|\ge2\}\right).
```
Then
```math
 \boxed{\max F=\max F_{\min}=2^{-D_2},\qquad
 \min\delta=1-2^{-D_2}}
```
with [Choi overlap, worst-case overlap and half diamond error](encoding.md#1-the-experiment). In particular **two separated deficits** can cost twice as much as one even when the deadline is generous.

For one deficit the upper bound follows by silencing its sender as in section 2 and applying the two-past bound. For two nonadjacent deficient senders $`i\lt j`$, silence both. Take $R$ and the two stations immediately right of $i,j$. Their pasts are disjoint. The two ordinary stations' unconditional label laws before selection at fixed guesses are independent of one another and of the uniform reference. For their probabilities $`a_l,b_l`$ on label $l$, the selected mass with all outputs and reference reading $l$ is at most $`a_l b_l/Q`$. The [Choi positivity argument](encoding.md#why-the-fixed-input-changes-the-bound) yields
```math
 2^{-C_i-C_j} F\le Q^{-2}\left(\sum_l\sqrt{a_lb_l}\right)^2\le Q^{-2}.
```
This proves the remaining upper tests. Choi overlap bounds the worst input from above, and its complement bounds the half diamond error from below.

To attain the formula, keep $h$ input digits and use the exact channel protocol on them, ignoring the acceptance flag. Reset the remaining $b-h$ digits at every output to the same public uniform random string, discarding those input digits. On the kept digits the full channel contains the ideal channel with weight $2^{-L(h)}$. Indeed the successful subchannel is this multiple of the ideal channel and the complementary subchannel has constant trace on normalized inputs. On each discarded digit the output is ideal encoding after complete depolarization, a uniform mixture of the four Pauli conjugations before encoding. The overall weight of the ideal channel is at least
```math
 2^{-2(b-h)-L(h)}.
```
At $h=0$ discard everything. An ideal weight $w$ guarantees worst-case overlap at least $w$ and half diamond error at most $1-w$ by convexity.

We prove that some integer $`0\le h\le b`$ gives $`2(b-h)+L(h)=D_2`$. There are no deadline intervals because the input edge covers every site. The budget intervals are pairs of consecutive links. Regarding the links as vertices of a new path makes the chosen intervals a matching. Let $`M_k`$ be the least sum of sender caps in a size-$`k`$ matching, $`M_0=0`$. Then
```math
 L(h)=\max_k(kh-M_k),\qquad D_2=\max_{k\le2}(kb-M_k)
```
over available sizes. Dropping negative-weight choices explains why the positive parts can be omitted. The increments $`M_k-M_{k-1}`$ are nondecreasing. Superimpose optimal matchings of sizes $k-1,k+1$. One alternating component contains one more edge of the larger matching. Swapping it gives two size-$`k`$ matchings with the same total cost. Thus $`2M_k\le M_{k-1}+M_{k+1}`$.

For maximum matching size below two take $h=b$. Otherwise take $`h=\min(b,M_2-M_1)`$. If $h=b$, some maximizing size in $L(b)$ is at most two. If $`h\lt b`$, size two maximizes $L(h)$ and also the truncated maximum defining $`D_2`$ at $b$. This gives the claimed identity and the simultaneous channel guarantees.

The constructive bound using $2(b-h)+L(h)$ remains available at earlier deadlines. The matching argument for equality used only two-link intervals, so we make no claim here that this bound always gives the unconditional optimum with both distant stations and partial budgets.

## 6. When some stations are completely silent on a tree

One part generalizes to arbitrary trees, arbitrary injection site and even $Q$ not a power of two. Give each station either **zero** outgoing capacity or at least $`(\deg(i)-1)\lceil\log_2 Q\rceil`$ bits. In the input task use the degree in the tree extended by the fictitious reference leaf. Leaves can be treated as silent if necessary. Set outgoing delays from the silent stations to infinity. Then the full [state tradeoff](deadline.md#1-model-and-result) or [channel tradeoff](encoding.md#2-exact-answer-on-trees) holds with the **modified** source sets. For the channel formulas count remote stations only in the actual tree, without the fictitious leaf.

The upper proofs use subtree packing and disjoint pasts, both unchanged with infinite directed delays. For attainment it is important to avoid flooding the tree with difference records. Fix any minimum set of covering sources. In the channel case include the fictitious input edge together with the minimum sources covering the remote sites. Assign each station to a closest chosen edge in directed delay from its endpoints, resolving ties by one global order with the input edge first when present. Every station along the path from a chosen endpoint to its assignee makes the same choice, since a closer source or a preferred tie there would also win at the destination.

Thus one cumulative correction per outward link suffices. A station reached by a correction has at most $`\deg(i)-1`$ onward recipients. A station incident to its chosen source never has to send over that source link, even when the other endpoint chose a different source. Again at most $`\deg(i)-1`$ transmissions are needed. No silent station can occur on a positive-length forwarding path except as the final recipient. The separating pair itself carries no message, so its use is still permitted at a silent endpoint. All packet slots can be fixed in advance, and a residue for any alphabet of size $`r\le Q`$ fits the allocated packet length. The observer uses the same pooled differences as before. The original mixture and subset constructions now give the tradeoffs, including the channel's worst-input and diamond-error guarantees. As elsewhere here the communication schedule may depend on a public seed.

Run **python3 -I -B metric/check_timepairs.py** for [finite checks](check_timepairs.py) and [results](timepairs_results.txt). These check the combinatorics and protocols, independently of the quantum upper proof.
