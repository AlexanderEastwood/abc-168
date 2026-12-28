# The missing sizes in three-step Farey walks

**A minimal set of primes blocking a reversal can have 1, 2 or any number of primes from 6 onward. Sizes 3, 4 and 5 are impossible.** This is a complete classification of sizes for the two graph families and score window below.

[Why the gap occurs](Classification.md) · [Lean theorem](proof/BlockClassification.lean) · [Construction for every larger size](Proof.md) · [Related work](Prior.md) · [Verification](Verification.md)

We rank two random walks by how close each is to uniform after three steps. Multiplying both graph levels by the same product of primes can reverse their ranking. A **minimal blocker** prevents that reversal, while every smaller nonempty subset of its primes allows a reversal for some suitable starting levels.

| Number of primes | Minimal blockers |
|---|---|
| 1 | Exactly 13 and 17 |
| 2 | Exactly $19\cdot23$, $19\cdot29$ and $19\cdot31$ |
| 3, 4, 5 | None |
| Every size from 6 on | At least one at each size |

**Why the gap?** For every cutoff, a block of up to five primes prevents a reversal exactly when one of the five products listed above divides it. So every blocker of size three, four or five already contains a smaller one. The proof reduces infinitely many prime choices to two finite inequalities. The five-divisor test first fails at six and has counterexamples at every larger size.

## The six-prime example

Take the primes **23, 29, 31, 37, 41, 43**. Multiply the two graph levels by the same product of primes from this list.

| Multiplier | What is possible in the score window below? |
|---|---|
| Any one through five of the six primes | Some starting pair changes from the right walk being closer to the left walk being closer. |
| All six together | The right walk always ends closer. Starting pairs with both comparisons in the window exist. |
| A single starting pair used for all 62 proper subsets | Impossible. The multipliers 29 and $23\cdot29$ already conflict. |

[GapSix.lean](proof/GapSix.lean) proves the strict, nonvacuous statement for this exact product in `explicit_six`. Its theorem `incompatible_starts` proves the conflict for 29 and $23\cdot29$.

The example shows why checking only multipliers with a bounded number of prime factors can miss an obstruction. Given any bound, choose a larger block from the construction. Every smaller nonempty part permits a reversal in its own comparison.

## Exact statement

At level $m$, the vertices are primitive pairs modulo $m$ with $(a,b)$ identified with $(-a,-b)$. Vertices are adjacent when their determinant is $\pm1$ modulo $m$. Start at the class of $(1,0)$ and take three uniform neighbor steps. Let $D(m)$ be the total variation distance of the endpoint distribution from uniform. Smaller means closer to uniform. The [digit formulation](proof/Digits.lean) uses independent uniform negative continued-fraction digits modulo $m$.

For a positive squarefree integer $T$ with all primes above 11, set

$$
a(T)=3\cdot7^7\cdot11^6 T,\qquad b(T)=3\cdot7^6\cdot11^7 T,\qquad
\Delta(T)=D(a(T))-D(b(T)).
$$

Define the density and score by

$$
F(T)=\prod_{p\mid T}(1-1/p)(1-1/p^2),\qquad
z(T)=\frac{456533}{102400 F(T)}.
$$

Here and below products indexed by $p$ are over distinct primes. The window is $19/2<z(T)<12$. For a multiplier $M$ and a cutoff $B$, call $S$ allowed if $S$ and $MS$ satisfy the arithmetic and window conditions above, $S$ is coprime to $M$, and all primes in $S$ exceed $B$. A reversal means $\Delta(S)>0>\Delta(MS)$.

**Classification theorem.** Fix a natural cutoff $B$. Consider a squarefree $R>1$ all of whose prime factors exceed 11. It is minimal at $B$ if no allowed $S$ gives a reversal for $R$, and for every divisor $1<M<R$ of $R$ there is an allowed $S$ giving a reversal for $M$. Such a block with $n$ prime factors exists exactly when

$$
n=1\quad\text{or}\quad n=2\quad\text{or}\quad n\ge6.
$$

The same sizes occur if we require one block to work for every cutoff, a strictly positive final gap for every allowed full comparison and at least one allowed comparison with both gaps positive. This rules out examples that would block reversals only because the window admits no starting pair. The same sizes also occur for minimal nonnegative real profiles on the full open window.

[BlockClassification.lean](proof/BlockClassification.lean) proves these statements as `minimal_sizes`, `strong_sizes` and `sign_sizes`. The declarations `walk_test`, `minimal_through_five` and `five_test_fails_iff` give the exact small-block decision and its sharp limit. [GapEscape.lean](proof/GapEscape.lean) shows that blocks permitting reversals exist at every positive size.

**Construction theorem.** For each integer $n\ge6$ there is a squarefree $R$ with exactly $n$ distinct prime factors, all above 11, including 23 and 29, with $F(R)>19/24$. The same $R$ works for every natural number $B$.

1. Every allowed $S$ for $R$ satisfies $\Delta(RS)>0$.
2. Some allowed $S$ for $R$ has $\Delta(S)>0$ as well.
3. For every divisor $1<M<R$ of $R$, some allowed $S$ for $M$ gives a reversal.
4. No single $S$ witnesses all the reversals in part 3.

The Lean theorem [gap_as_distance](proof/ArbitraryBlocks.lean) identifies `swapGap T` with the displayed difference, in that order. It expands the [two levels](proof/CrossCap.lean) and uses [walk3_eq](proof/CapEdge.lean). The [canonical pairs and determinant test](proof/FareyTrace.lean) define the [adjacency matrix and base vertex](proof/Fourth.lean). The [step matrix](proof/Bounds.lean) divides adjacency by the level. The [distance definition](proof/FourBounds.lean) compares the three-step row from the base vertex to the uniform law using [half the sum of absolute differences](proof/TV.lean). A positive gap means the right walk is closer.

The construction is formalized in [FareyProfile.Seed.arbitrary_blocks](proof/ArbitraryBlocks.lean). The file also proves that the score and squarefreeness conditions suffice for the internal regularity predicate. [The score identity](proof/BlockTarget.lean) relates the displayed formula to the implementation.

## Scope and attribution

The construction concerns these two level families, three steps and the specified open window. The theorem lists every possible size. It does not enumerate every individual blocker with six or more prime factors. No generalization to arbitrary graph families or other score windows is claimed. The existence proof allows very large auxiliary factors. It gives no practical bound on the smallest witness.

Codex and its agents developed the mathematics, generated the Lean proofs and wrote this note. Claude reviewed the arguments and excerpts from the source files. It did not run the build. This is an AI-generated research note without independent human peer review. A closely related prime-selection method appears in [Amato, Hasler, Melfi and Parton, Corollary 3.5](https://arxiv.org/pdf/1802.07178#page=9). Priority for the Farey result remains open.
