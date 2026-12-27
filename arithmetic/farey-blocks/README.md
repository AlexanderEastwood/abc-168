# Arbitrarily large minimal obstructions in three-step Farey walks

**Six primes can block a reversal that all 62 nonempty proper subsets can produce. The same phenomenon occurs at every size from six onward.** Each smaller set needs a suitable starting comparison. We also prove that one starting comparison cannot work for all the smaller sets.

[Main theorem in Lean](proof/ArbitraryBlocks.lean) · [Proof guide](Proof.md) · [Related work](Prior.md) · [Reproduce the checks](Verification.md)

## The six-prime example

Take the primes **23, 29, 31, 37, 41, 43**. We compare two random walks by asking which is closer to uniform after three steps. Multiply the two graph levels by the same product of primes from this list.

| Multiplier | What is possible in the score window below? |
|---|---|
| Any one through five of the six primes | Some starting pair changes from the right walk being closer to the left walk being closer. |
| All six together | The right walk always ends closer. Starting pairs with both comparisons in the window exist. |
| A single starting pair used for all 62 proper subsets | Impossible. The multipliers 29 and $23\cdot29$ already conflict. |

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

**Theorem.** For each integer $n\ge6$ there is a squarefree $R$ with exactly $n$ distinct prime factors, all above 11, including 23 and 29, with $F(R)>19/24$. The same $R$ works for every natural number $B$.

1. Every allowed $S$ for $R$ satisfies $\Delta(RS)>0$.
2. Some allowed $S$ for $R$ has $\Delta(S)>0$ as well.
3. For every divisor $1<M<R$ of $R$, some allowed $S$ for $M$ gives a reversal.
4. No single $S$ witnesses all the reversals in part 3.

The Lean theorem [gap_as_distance](proof/ArbitraryBlocks.lean) identifies `swapGap T` with the displayed difference, in that order. It expands the [two levels](proof/CrossCap.lean) and uses [walk3_eq](proof/CapEdge.lean). The [canonical pairs and determinant test](proof/FareyTrace.lean) define the [adjacency matrix and base vertex](proof/Fourth.lean). The [step matrix](proof/Bounds.lean) divides adjacency by the level. The [distance definition](proof/FourBounds.lean) compares the three-step row from the base vertex to the uniform law using [half the sum of absolute differences](proof/TV.lean). A positive gap means the right walk is closer.

The main declaration is [FareyProfile.Seed.arbitrary_blocks](proof/ArbitraryBlocks.lean). The file also proves that the score and squarefreeness conditions suffice for the internal regularity predicate. [The score identity](proof/BlockTarget.lean) relates the displayed formula to the implementation.

## Scope and attribution

The construction concerns these two level families, three steps and the specified open window. It makes no claim about sizes below six, arbitrary graph families, other score ranges, uniqueness or frequency of the examples. The existence proof allows very large auxiliary factors. It gives no practical bound on the smallest witness.

Codex and its agents developed the mathematics, generated the Lean proofs and wrote this note. Claude reviewed the argument and excerpts from the source files. It did not run the build. This is an AI-generated research note without independent human peer review. A closely related prime-selection method appears in [Amato, Hasler, Melfi and Parton, Corollary 3.5](https://arxiv.org/pdf/1802.07178#page=9). Priority for the Farey result remains open.
