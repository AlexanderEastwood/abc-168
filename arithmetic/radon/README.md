# 8,232 distinct image scores, linear rank exactly 7,560

**[Extension to all positive side lengths](composite/README.md)** · [Lean proof](composite/Main.lean) · [24 × 24 decoder](composite/decoder24.py)

**[General theorem for all odd prime powers](prime-powers/README.md)** · [Lean proof](prime-powers/Main.lean) · [Recursive decoder](prime-powers/decoder.py)

**7,559 real numbers cannot recover every score in this family by a fixed linear decoder. 7,560 suffice.** This holds even if the only allowed images contain zeros and ones. The encoder can compute any real-valued features it wants. Each output must be a linear combination of those features with coefficients fixed before seeing the image.

[Lean theorem](Main.lean) · [Compiler output](verified.txt) · [Exact numerical check](check.py) · [Prior work](prior-work.md) · [Replay](#replay)

## The measurement

Take a $343\times343$ image with wraparound in both directions. Label each pixel $z=(x,y)$ by $v\cdot z$ modulo 343, using a normal $v$ with at least one coordinate indivisible by seven. Sum the pixels with the same label. The score measures how much those sums change over a shift of seven bins.

$$
P_v(t)=\sum_{v\cdot z=t} I(z),\qquad
E_v(I)=\sum_{t\bmod343}\left(P_v(t+7)-P_v(t)\right)^2.
$$

For example, two unit pixels in one bin give a score of 8. Separate the bins by seven and the score is 2. Any other separation apart from minus seven gives 4. A single constant image makes every score zero. Distinctness here means **different functions of the image**.

| Quantity | Count | Reason |
|---|---:|---|
| Primitive normals up to sign | 57,624 | $(343^2-49^2)/2$ |
| Different score functions | 8,232 | 392 normalized directions, each with 21 effective lags |
| Independent relations among those functions | 672 | 56 groups with 12 relations each |
| Minimum for exact linear reconstruction | 7,560 | All remaining scores are linearly independent |

This is an output-dimension theorem. It says nothing about the minimum number of bits, a faster program, recovering the original picture or improving recognition accuracy. A nonlinear decoder can evade the bound. For instance one integer can encode the bits of an entire binary image if extracting digits is permitted. The 7,560 count refers to retained scores. All scores can be computed from 392 directional profiles.

## Why two reductions are possible

**First, remove duplicates.** Normalize a unit coordinate of $v$ to one, preferring the first. The directions are $(1,t)$ for $0\le t<343$ and $(7t,1)$ for $0\le t<49$. Multiplying by a unit $u$ permutes bins, so the effective lag in the normalized direction becomes $7u^{-1}$ up to sign. This gives exactly 21 lags. They have the form $7b+49j$ with $b\in\{1,2,3\}$ and $0\le j<7$. Negative lags give the same sum of squares. Lean checks that these indices give exactly the original score family and are pairwise distinct as real-image functions. [Scaling](Scaling.lean) · [Distinctness](Distinct.lean)

This is the link to the [prime-power records](../tables/General.md). The effective lag remembers the unit multiplier modulo 49 up to sign. Together with direction modulo 343 this also determines the generating triple modulo 49. The earlier theorem counts independently updated labels. The question here is how many real scalars suffice for a linear readout after equal functions have been merged.

**Second, recover 672 different functions by addition and subtraction.** Group directions by reduction modulo 49. Each group has seven lifts, numbered $l=0,\ldots,6$ by adding $49l$ to the varying coordinate of a representative. Within one group write $E_{lbj}$ for the energy at lag $7b+49j$, and let $S_{lb}=\sum_j E_{lbj}$.

The difference $S_{lb}-S_{l1}$ is the same for all seven lifts. To see why, expand the squares. The terms containing only sums of squares cancel. The correlation terms sum over all shifts congruent to $7b$ or $7$ modulo 49. They depend only on the profile folded into 49 bins, which is identical across the group.

For lifts $l=1,\ldots,6$ and $b=2,3$, remove the entry with $j=6$. Recover it by

$$
E_{lb6}= S_{l1}+S_{0b}-S_{01}-\sum_{j=0}^{5}E_{lbj}.
$$

All 27 terms on the right are retained. There are $56\cdot6\cdot2=672$ such equations. Each has its own omitted entry, so they are independent. This decoder uses one omission pattern. The lower bound holds for every choice of features. In Lean the index for $b$ is zero-based. [Folding identity and decoder](Fold.lean)

## Why 7,559 cannot work

Each score expands into a quadratic form with an even kernel on pixel displacements. One- and two-pixel images determine that kernel. Thus any relation holding on all binary images already holds between the kernels.

Take an arbitrary vanishing combination of kernels. Sum it over a line perpendicular to one chosen normal. Compare with the line 49 bins farther along. For every different normalized direction, translation reindexes the sum, so those contributions cancel. The chosen direction's combination must therefore repeat with period 49. Applying the same test after grouping the seven lifts yields period seven for the sum over the lifts. [Line sums](Spatial.lean) · [Kernel expansion](Kernels.lean) · [Necessary conditions](Isolate.lean)

Consequently the coefficients in a relation are constant in $j$. Within each group they form a seven-by-three array with zero row and column sums. In a relation among the retained scores, the omitted coefficients are zero. Constancy in $j$ then makes all $6\times2$ entries with $l\ge1$ and $b=2,3$ vanish. The row and column sums force the rest to vanish. This proves independence of the retained scores. Any fixed linear decoder using $n$ real features puts all outputs in a space of dimension at most $n$, even if the features are nonlinear. [Independence](Retained.lean) · [Rank and nullity](Rank.lean) · [Binary lower bound](Binary.lean)

## Replay

With Elan and Python 3.9 or later installed, run from this directory.

~~~sh
lake update
lake exe cache get
sh verify.sh
~~~

Alternatively set `MATHLIB_PROJECT` to an existing Lean 4.35.0 project with the [specified Mathlib revision](lakefile.toml) cached and run `sh verify.sh`. The verifier compiles all ten modules from source in an empty temporary directory. It prints the definitions, checks the reported axioms against `propext`, `Classical.choice` and `Quot.sound`, then runs [index enumeration](indexing.py) and an independent sparse integer Gram-matrix calculation. The latter checks one representative group and selected cross-group products. Its `total_rank` is the representative rank multiplied by the number of groups. The Lean proof covers the full family. [Recorded run](verified.txt)

This AI-assisted research note is a reproducible special case. The underlying projection identities and related graph spectra have substantial [precedent](prior-work.md). No priority or peer-review claim is made.
