# Can more prime digits turn the triangle moves into spacetime?

[Triangle moves](README.md) · [The calibration theorem](bridge.md) · [The clock theorem](intervals.md) · [The exact limit](limit.md)

**Short answer.** Turning up the precision alone gives a finer record. To get a real light cone we also chose how to interpret a change, which integer representatives to keep and how to measure their size. Under these choices we can keep every odd-prime residue on a dense set of events and recover a **2+1** causal cone. The exact additive encoding stops at the continuous completion. A second experiment with a fourth coordinate admits a step and its opposite even at the shortest height.

## An example at seven

Write each displacement as the three entries $(a,b,c)$ of a symmetric matrix, with $b$ off the diagonal. One elementary candidate is $(1,2,4)$, the products $1^2,1\cdot2,2^2$. We can read this candidate modulo 49. At seven its centered reading is $(1,2,-3)$. Reducing the digits works perfectly. The short integer test for a forward step changes its answer.

Suppose instead that the same three entries are required to stay short at **every** successive precision. Eventually they cannot change at all. Each change would have to be a multiple of the prior modulus, larger than both short representatives combined. On dividing by a growing real scale the result tends to zero.

Here is a way around that constraint. Wait for sufficiently many new digits before applying the shortness test again. That gives room to move in real coordinates while matching every earlier residue.

## The same threshold appears in three questions

For a prime $p\equiv3\pmod4$ use scale $p^{n/3}$ at depth $n$. Let $k$ be the previous sampled depth. Under the [short primitive rule](window.md), the condition

```math
 n-3k\longrightarrow+\infty
```

is necessary and sufficient for each of the following tests along an increasing sequence of sample depths.

| Test | What succeeds |
|---|---|
| [One compatible history per target](sampling.md) | Every real displacement inside or on the future cone can be approached while retaining the preceding digits. |
| [One common calibration](bridge.md) | A single additive encoding works on every matrix of fractions with power-of-two denominators. It commutes with all three branches and preserves comparisons, including the light cone boundary. |
| [A clock from counting](intervals.md) | For an endpoint strictly inside the cone, counting the possible intermediate events gives the same limiting proper time uniformly over every choice of the earlier digits. |

For example, going from $k$ to $4k$ works. Going from $k$ to exactly $3k$ leaves only integral targets for the first test. The factor three comes from the **chosen** scale. It is not an independent measurement of the dimension of space. The common calibration also works along [one chain that includes every odd prime](bridge.md#keeping-all-odd-primes-at-once).

**What the clock counts.** Take an endpoint with diagonal entries 49 and off-diagonal entry zero. There are 61,444 intermediate matrices including the endpoints. Sorting by three residues modulo seven gives 160 to 200 per class. Sorting by three residues modulo 49 leaves some classes empty. The [finite estimates](intervals.md#finite-bound) say exactly when these class differences wash out after normalization. Estimating time by counting intervals has [precedent in causal set theory](https://arxiv.org/pdf/0810.1768#page=5). The test here concerns uniform recovery across digit classes in a deterministic arithmetic model.

**How much does the real answer hide?** For the sample depths $3,12,48,192,\ldots$ there are uncountably many [prime histories for the very same displacement](fibers.md). In the digit metric this set has dimension $1/3$, compared with $3$ for the whole three-entry record space. A different schedule can leave the clock unchanged while reducing that dimension to zero.

## What we can and cannot keep

* **Exact digits and deterministic evolution.** On one jointly moved orbit [every continuous deterministic readout](limit.md) remains totally disconnected. A closed invariant partial order is equality. Even a sparse finite order loses a fixed positive fraction of its ordered pairs on average over the three branches. The constant in this last bound is not evaluated numerically.
* **Approximate evolution.** For one primitive or mixed record at powers of seven, [bounded affine prediction](stability.md) in up to five real coordinates cannot have vanishing mean-square error while keeping a nonvanishing spread under uniform sampling. The rare short records used for scaling escape that hypothesis.
* **An order on the integer displacements.** Assume some nonzero differences count as forward, require translation invariance and let the three branches preserve the order. If even one nonempty word also reflects it, the [closed real cone](orders.md) is forced up to reversal. In coordinates $t=(a+c)/2$, $x=(a-c)/2$, $y=b$ it is $t\ge\sqrt{x^2+y^2}$. Preservation only in the forward direction permits a different cone. The classical relation between triangle matrices and Lorentz geometry is [already known](https://arxiv.org/pdf/1201.4418#page=11).
* **Continuity and separate digit labels.** A real limit can hide any finite pattern of digits, even at zero real displacement. Keeping these histories distinct in the closed limiting relation allows travel both ways between different labels at one location. [Charging for a label change](labels.md) restores a partial order at the price of a new rule. Any such closed additive order requires an indivisible jump to change a detectable digit.
* **A fourth coordinate.** Two independently variable columns and their oriented area give a [conditional 3+1 construction](area.md). Each allowed modular output has its opposite. A [shared-index calculation](framecost.md) measures how much extra information an independent trial requires. Equal costs for opposite choices leave the direction of time undecided.

## Three different actions

The points, the transformations moving them and the additive displacements have different symmetry tests. In particular B contributes a minus sign when passing from the original triple action to conjugation of motions. [Counting fixed directions](arrow.md) detects exactly null motions at unlimited precision, without choosing a future. [Four conjugates](motions.md) can cancel any motion in the principal congruence subgroup. In the short integer model the [first loop](threshold.md) occurs at height six modulo 49 and at height nineteen modulo 343.

These are written arguments with reproducible finite checks. The [Lean classification](Guide.md) concerns the earlier finite records. No physical law selecting the sampling schedule, the calibration, the pulse rule or the weighting of events has been established. Deriving a continuum with three spatial dimensions, actual propagation or gravity requires further input.
