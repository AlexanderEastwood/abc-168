# How much has to be shared across the three branches?

Give each of three stations its own copy of the same summary, updated by A, B or C respectively. Which common summary can run the [spinor experiment](spinlift.md) at the lowest geometric cost? Fix the rotations, independent moves on each copy of the experiment, a deterministic summary of the 168-state records and phase-only control with no extra memory. A station can update its own summary without seeing the other two. We require exact operator equalities on the joint spinor space, including relative signs in coherent comparisons.

**For a block of $n$ independent records, the minimum summary has exactly $8^n$ values.** Put the stations at the vertices of a unit equilateral triangle. In the shared-index model of [Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md), the minimum target cost is therefore
```math
 \boxed{w_{\min}=\frac32\log_2(8^n)=\frac92 n.}
```
Sharing every full record would cost $`\tfrac32 n\log_2 168`$. These costs refer to reproducing a tensor. They are neither physical energies nor estimates of the storage in a particular detector.

## 1. Why coding several records together cannot save a direction

Let $G$ be the matrix group of [the single-record proof](spinlift.md#3-minimality-among-summaries-of-the-168-states). Require the summary to update under A, B and C in any one slot with the other slots unchanged. A scalar phase for each requested spinor operation may depend on the whole summary. Each slot must obey the original relations. Thus $G^n$ acts on the summaries by the same finiteness argument as for one record.

Take the stabilizer $H$ of the summary of the tuple of first coordinate vectors. If any two equally summarized tuples differ in direction modulo seven in slot $i$, translate the first tuple to the base tuple. By transitivity there is then an element of $H$ moving the base direction in that slot. The argument with upper shears now works **entirely in slot $i$**. Indeed $H$ contains all upper shears and the reflection supported in that slot alone, since they fix the base tuple. Multiply the moving element by such a shear to send the first axis to the second in slot $i$. Conjugating the single-slot upper shears gives every lower shear in just that slot. Other components cancel in conjugation. Hence $H$ contains the full $i$-th factor.

That factor is normal in $G^n$, so it fixes every summary by transitivity. The two operations $S,D$ in slot $i$ would then have constant scalar corrections throughout the two orders at any given summary. Those scalars commute and cannot repair the spinor minus sign. This contradiction proves that the entire tuple of directions is determined. Keeping just those directions works by applying the single-record construction separately. This also proves uniqueness of a smallest summary up to relabeling.

## 2. Where ATG enters

Write $Q$ for the set of summary values and $`A_Q,B_Q,C_Q`$ for the three componentwise updates. For example, station A applies the A update in every slot. The target is a formal tensor in a product of three local vector spaces, with **one term per summary**,
```math
 T=\sum_{q\in Q}e_{A_Q q}\otimes e_{B_Q q}\otimes e_{C_Q q}.
```
The updates permute the labels. Undo them at their respective stations and the target is a single shared index. Its value is half the perimeter of the triangle times $`\log_2 |Q|`$, directly by the [ATG definition of cost](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L175-L204). This also works for unequal side lengths with their actual perimeter.

### What the implementation bound says

Let $Y$ be the optimal one-record tensor. At the minimum, the $n$-record target is $`Y^{\otimes n}`$ up to local permutation of labels. Local permutations preserve the integer grids, Frobenius norm and availability of local linear maps. Apply [ATG, Theorem 1.1 and Corollary 1.2](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L288) in the following setting.

* Decompose $`Y^{\otimes n}=Z_n+G_n+L_n`$ with entries of $`Z_n`$ in $`2^{-b_n}\mathbb Z`$ and of $`G_n`$ in $`2^{q_n}\mathbb Z`$, for integers $`b_n\ge0,q_n\ge1`$.
* Require $`b_n/q_n\to0`$ and $`\|L_n\|_F/\|Y\|_F^n\to0`$ in Frobenius norm.
* Write $`Z_n`$ as a sum of $2^{o(n)}$ terms, each obtained by local linear maps from a product of pairwise wires among the three stations.

Then some product has weighted wire length at least $9n/2-o(n)$ for the unit equilateral layout. The exact minimum above is over target values. The statement about implementations is an asymptotic lower bound. It does not by itself supply a network attaining that bound.

The lower bound still holds if the chosen summaries have more than the minimum number of values. Undo the permutations on all three sites. Write $`N\ge d=8^n`$ for the resulting diagonal size, allowing both $N$ and the summary to vary with $n$. Assume the same hypotheses, with relative error measured against $`\sqrt N`$, the norm of this larger target. Keep the same uniformly random $d$-element subset of labels at all three sites. Every error entry survives with probability at most $d/N$ since at least its first index must be kept. Therefore some subset has projected squared error at most $`(d/N)\|L_n\|_F^2`$, giving relative error at most $`\|L_n\|_F/\sqrt N`$ for the projected target. Projection and relabeling preserve both grids and only compose the local maps. The new diagonal is exactly the required tensor power, so the bound applies to the original wires.

## 3. Reaching the rate with three wires

There is a matching upper bound. Thus **$9/2$ is the optimal limiting weighted wire length per independent record** for this target and approximation model. This is an application of [an existing diagonal extraction](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L888-L907). Here are the integer choices and the construction.

Let $d$ be the smallest positive integer with $`2^{2d^2-d}\ge d\,8^n`$. Set $b=2^d$ and $L=(2b)^d$. Encode the vectors in $`\{0,\ldots,b-1\}^d`$ as base-$`2b`$ integers. Choose the most frequent squared Euclidean norm and let $P$ contain the encodings at that norm. There are at most $db^2$ possible norms, so
```math
 L |P|\ge \frac{L b^d}{db^2}=\frac{2^{2d^2-d}}d\ge 8^n .
```
If $p+q=2r$ for $`p,q,r\in P`$, no carries occur, and the vector for $r$ is the midpoint of the two others. Strict convexity of squared norm forces $p=q=r$. This is [Behrend's argument](https://doi.org/10.1073/pnas.32.12.331).

Use a wire of dimension $3L$ on each edge. The three local pairs are $(i,j),(j,k),(i,k)$ with indices starting at zero. Mark any $8^n$ triples of the form
```math
 (i,j,k)=(x,x+p,x+2p),\qquad 0\le x\lt L,\quad p\in P.
```
Each local pair determines its marked triple uniquely if one exists. Each station deletes unmarked pairs by mapping them to zero and sends each marked pair to the label of its triple. A surviving term requires $j-i$, $k-j$ and $(k-i)/2$ all in $P$. The progression property makes them equal, so the three labels must agree. Conversely each marked triple contributes coefficient one. Apply the three local branch permutations to obtain the requested tensor.

This is a single restriction using only zeros and ones, with both errors zero. Minimality of $d$ gives $`d=\sqrt{3n/2}+O(1)`$, so the length is
```math
 3\log_2(3L)=3(d^2+d+\log_2 3)=\frac92 n+O(\sqrt n).
```
For any fixed triangle replace the factor $3$ by its perimeter. The construction allows local deletion. It is an algebraic transformation, with no assertion of deterministic physical transmission or measurement success probability.

## 4. A control that changes the answer

Suppose instead that slots are partitioned into groups. Each group can be moved independently of the other groups, but all its members always receive the same operation. Impose the relations on the tensor product for that group with one adjustable scalar phase. Let $b$ count the groups of **odd** size. Then the smallest summary has exactly $8^b$ values. In particular, a pair moving together needs only a constant summary for this task. The same two slots moving independently need 64 values.

Indeed rephase the two lifts for $S,D$ by $i$ so they square to the identity. The inversion relation holds and the two lifts still anticommute. On a group of $m$ slots their tensor powers have commutator sign $(-1)^m$. For an even group all relations hold. For an odd group correct the remaining sign with the direction of one chosen member, using $s(t),d(t)$ from [the one-record construction](spinlift.md#2-a-joint-action-with-no-sign-ambiguity). These operations on distinct groups commute.

For the lower bound restrict inputs to records equal within each group and fix the even groups at arbitrary such records. Vary only the odd groups and use only their moves. The argument of section 1 applies verbatim because each odd group still has the negative commutator sign. Thus every summary on the full space needs at least $8^b$ values. Different choices of representative may give different minimizing summaries outside the restricted inputs.

The arithmetic argument selects a minimum summary for specified controls. ATG prices sharing it in a specified layout. The layout, control rule and rotations are inputs. This test leaves the extra information modulo 49 unnecessary.

When controls can overlap, [the sharp count](overlap.md) depends on which combinations of controls can act on a slot.

Run **python3 -I -B metric/check_cost.py** for [finite checks](check_cost.py) and [results](cost_results.txt). The all-block bound uses the proof above.
