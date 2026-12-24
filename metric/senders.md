# Does it matter who can send the message?

Suppose the first station shares an entangled pair with each of the others, and those two stations have no pair of their own. For a coherent label of $b$ bits, even unlimited classical messages from the two outer stations leave the probability of a perfect accepted state at most $2^{-b}$ **if the first station cannot speak**. Give that station $b$ outgoing bits and two pairs of dimension $2^b$, and it can make the preparation certain.

Here is a three-station formula allowing different pair capacities, limits on who can send, and a tradeoff between accuracy and success. The budget constraints are derived for the preparation of coherent labels. The [perfect-output result](frontier.md) covers the case with a total message budget alone. The additional ingredients are [counting the sender and using an imperfect silent state](many.md#7-three-stations-with-imperfect-accepted-labels).

## 1. Test the budgets

Use the [message model](messages.md#what-counts-as-a-message), with no free channels for signaling. Limit the total number of classical bits to $C$ and each station's outgoing bits to $`C_i`$. Both limits apply to every possible transcript. Each sender may choose either recipient. We also allow broadcasts counted once, although they will not be needed. Let $`U_i`$ be the log dimension available on the pair **opposite** station $i$. All logarithms are in base two.

For a uniform target on $Q=2^b$ labels write $F$ for the required overlap on acceptance and $`2^{-\lambda}`$ for the required probability of acceptance, with $`\lambda\ge0`$. Put
```math
 f=-\log_2 F,\quad h=b-f,\quad
 c=\min\{C,\sum_i C_i\},\quad
 D_i=(h-\lambda-U_i)_+ .
```
Assume $`0\le f\le b`$, since a product basis state achieves overlap $1/Q$ without resources. For all distinct $i,j$ the following conditions are necessary at finite sizes.
```math
 \boxed{\begin{aligned}
 U_i+U_j&\ge h,&\sum_i U_i&\ge2h-\lambda,\\
 c&\ge h-f-2\lambda,&\sum_i D_i&\le c,\qquad D_i\le C_i .
 \end{aligned}}
```
They are sufficient at leading order. For integer $b$ we obtain overlap at least $F$ with the stated integer communication budgets, at most $`O(\sqrt b+1)`$ extra pair bits on each edge and at most $`O(\sqrt b+1)`$ extra negative log success. With perfect deterministic outputs and integer capacities even these overheads can be removed.

The first line follows from [the wire and cut comparisons](price.md#2-a-bound-that-remembers-the-success-probability). The total communication constraint follows from [the transcript inequality](messages.md). For the last two bounds, weight a transcript by its contribution to the accepted overlap, normalized to a probability. Under that same distribution, the [sender inequality](many.md#charging-the-missing-stations-messages) requires a mean of at least $`D_i`$ bits sent by each station $i$. Any better actual success or overlap only raises these lower bounds. Each mean is at most $`C_i`$ and their sum is at most $c$.

## 2. Construct the protocol

First use real block sizes to specify the rates. Choose independent label blocks, concatenate the outputs locally, and accept only if every filter succeeds. Overlaps and probabilities multiply, so their negative logarithms add. All regular stars here are centered at the station opposite the omitted edge. That station sends the correcting message to one of the leaves.

### Every pair can support the filter

Let $`x=\min(\lambda,h/2)`$ and suppose $`U_i\ge x`$ for all three edges.

Use the [silent exact filter](filter.md#matching-the-exponent) on $2x$ bits, costing $x$ on each edge to leading order with negative log success $x$. Put $H=h-2x$. For this case set
```math
 R_i=(h-x-U_i)_+,\qquad
 s=\min(c,H).
```
We can allocate $s$ bits of deterministic star preparation to senders in amounts $`s_i`$ with $`R_i\le s_i\le C_i`$. If $x=h/2$ then all $`R_i`$ vanish. Otherwise $`R_i=D_i`$. Their sum is at most $c$, and at most $H$ as follows.

* For one positive deficit, use $`U_i\ge x`$.
* For two, use the corresponding pair sum $`U_i+U_j\ge h`$.
* For three, use $`\sum_i U_i\ge2h-x`$ since here $`x=\lambda`$.

Thus the lower bounds fit and the total available outgoing capacity is at least $s$. Assign the minima first and distribute any remainder.

Set $y=H-s$. The communication constraint gives $`0\le y\le f`$. Use $2y$ bits of the unfiltered local permutations from [the imperfect triangle construction](many.md#attaining-all-three-length-regimes), costing $y$ on each edge and losing $y$ in log overlap. Supply $f-y$ bits by a product basis state. The total target length is $2x+s+2y+f-y=b$, the overlap is $2^{-f}$, and edge $i$ uses
```math
 x+s-s_i+y=h-x-s_i\le U_i.
```

### One pair is too small for that filter

Write $`m=\min_i U_i\lt x`$ and let $i$ be that weakest edge's opposite station. The two other edges each have at least $h-m$ available. Use the exact filter on $2m$ bits and a star centered at $i$ on the remaining $h-2m$ coherent bits. Only $`s=(h-\lambda-m)_+=D_i`$ of those star bits use messages. Since $`m<\lambda`$, this fits the star size. The budgets guarantee it fits both $`C_i`$ and $c$. On the rest of the star accept only if the difference is zero. Use a product state for the remaining $f$ target bits.

The weak edge uses $m$ and the others $h-m$ each. The total negative log success is $`m+(h-2m-s)\le\lambda`$ and the overlap is $2^{-f}$.

### Rounding and exact endpoints

Round each sender's star block and any silent star block down to whole bits. Round the unfiltered permutation block down to an even number of bits, and the product block down to a whole number. Put all leftover bits in the exact filter. This never lowers overlap or increases communication. At most a bounded number of target bits moved, so the only growing slack comes from the filter overhead.

For $`f=\lambda=0`$, all $b$ bits in the first case use deterministic stars. With integer budgets and capacities choose $`s_i`$ integrally by the same lower-bound allocation. There are no other blocks. This proves exact sufficiency. For the silent center example at the start, $`U_i=C_i=0`$ gives $`\lambda\ge b`$ at $F=1$. The silent star reaches equality.

Run **python3 -I -B metric/check_senders.py** for [exact allocation checks](check_senders.py) and [results](senders_results.txt).
