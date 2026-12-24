# When can a decoder learn the triangle schedule?

One complete [ABC tour](arithscore.md#are-the-weights-forced) samples the right 24 preparations. Two successive trials already create a problem. **Remembering just one bit from the first signal can raise the second score from $1/3$ to over $0.41$ even if the second signal is lost.** A private uniform starting position on the seven-repeat tour of all 168 records gives the same vulnerability.

There is an exact repair for repeated *individual* scores. Choose one of eight orthonormal bases privately. At each use pick one of its three states independently with equal probabilities. Sample a fresh independent basis whenever the verifier publicly reports a pass or failure. In the model below each scheduled public report before the end costs exactly three more bits of private randomness, whether the answer is yes or no.

## 1. What the decoder sees

Use the 24 complex projectors $`P_x`$ of the [explicit construction](arithscore.md#explicit-preparations). Each nonzero pair modulo seven up to simultaneous sign gives a different ray. Each of eight lines contains an orthonormal basis. Distinct lines have no orthogonal pairs. In fact for pairs on different lines, with $`d=\det(x,y)`$ and $`\zeta=e^{2\pi i/7}`$,

```math
 D(x,y)=\mathrm{tr}(P_xP_y)
 =\frac{2-\zeta^{2/d}-\zeta^{-2/d}}7 .
```

Take $x$ to $(1,0)$ by a determinant-one matrix. The second coordinate of $y$ becomes $d$. In the odd Fourier basis the overlap amplitude, up to phase, is $`(\zeta^{1/d}-\zeta^{-1/d})/\sqrt7`$.

Draw a private word of $n$ labels from a fixed law, without adapting to outcomes. Send one pure state at a time. A causal device may apply arbitrary quantum channels with memory, returning a three-level system each time. The verifier tests the returned system against the original projector. On a fixed set $F$ of $r$ slots before the last, it immediately reports the pass bit to the device. All other results stay private. There is no label or controller access. The verifier has no side channel to the device apart from the specified reports and input states. The device can include a noisy channel and decoder together.

Require the **unconditional probability of passing at each slot**, for every such device, to equal what the same device would achieve on independently uniform labels. This tests all possible input-output procedures. In particular the device may sacrifice earlier trials. It is stronger than testing one optimized recovery channel. When all outcomes stay private and there are at least two trials, it is weaker than matching the entire pass string.

**Theorem.** The minimum word support is

```math
 S=24^{r+1}3^{n-r-1}=8^{r+1}3^n.
```

Word support counts distinct positive-probability label sequences. Every individual word has probability at most $1/S$. The minimum Shannon entropy is $`\log_2 S`$ bits. For a source using only one uniform seed of size $M$ with deterministic processing, exact agreement is possible if and only if $S$ divides $M$. Here the labels may be freely prepared. Section 5 gives the additional ABC movement constraint.

## 2. Why the earlier signals matter

For any one-use channel $`\Phi`$, write $`f_\Phi(x)=\mathrm{tr}(P_x\Phi(P_x))`$. These functions span all real functions of $x$. Indeed the identity gives the constant one. A real vector orthogonal to every score would have sum zero. Adding a small multiple to uniform weights would preserve all scores while changing the weights. This contradicts the [one-use converse and unique weights](arithscore.md). The differences $`f_\Phi-1/3`$ also span, since the identity gives a nonzero constant after subtraction.

At slot $t$, let $R$ consist of the earlier reported slots and $t$ itself. Let $H$ consist of the earlier hidden slots. For any prescribed label tuple $y$ on $R$ the exact condition is

```math
 \sum_{x_R=y}\Pr(x)\bigotimes_{j\in H}P_{x_j}
 =24^{-|R|}\frac{I}{3^{|H|}} .
 \tag{1}
```

An empty tensor product is one. This is an equality of unnormalized states. It says that the prior hidden signals, taken together, are maximally mixed even after fixing the reported-slot labels and current label. The device need not be able to observe those labels.

For necessity, store every hidden input without alteration, returning arbitrary substitutes. At each prior reported slot $j$, use a fixed channel $`\Phi_j`$. At $t$ test the stored inputs with any binary effect $E$. If the effect succeeds and every earlier report was a pass, apply a channel $`\Phi_t`$ to the current input. Otherwise return $I/3$. Subtracting $1/3$ from the current pass probability gives the expectation of

```math
 \mathrm{tr}\!\left(E\bigotimes_{j\in H}P_{x_j}\right)
 \left(\prod_{j\in R\setminus\{t\}} f_{\Phi_j}(x_j)\right)
 (f_{\Phi_t}(x_t)-1/3).
```

Vary the channels independently. Linear combinations of the products isolate each $y$, and the effects distinguish Hermitian matrices. This proves (1).

**One bit of classical memory suffices to witness any violation.** In the necessity argument it even suffices to use product effects $E$, since rank-one projectors span the Hermitian matrices in each factor. Measure a local binary effect as each hidden signal arrives. Remember one bit recording whether all these tests and all required reports have succeeded so far. This bit selects the final channel. The device uses a preset schedule, with no quantum memory across trials. Thus matching those individual scores for every such one-bit device already gives (1).

For sufficiency fix $y$. Average over the hidden test results. Measuring and discarding a returned system with the result hidden acts on the remaining memory exactly as tracing that system out. Thus no hidden projector enters a second time through its verification measurement. With the other labels fixed, the final pass probability is a linear functional of the joint hidden input state, including the sum over every reported history. Equation (1) gives precisely the independent experiment for that functional. Sum over $y$.

The same criterion holds if only the expected **sum** of passes must match for every device. Compare devices differing only in that slot $t$ uses the chosen procedure or returns $I/3$, with all subsequent outputs fixed at $I/3$. The difference isolates the individual score relative to $1/3$. In contrast, if the probability of passing **all** trials must match for every device, even with no reports, the source must use independent uniform labels. Independent channel choices give all products of the functions $`f_\Phi`$, spanning every function on words.

Apply (1) at $t=n$. Each term on the left is a nonnegative multiple of a rank-one projector. Taking its expectation in its own unit vector shows $`\Pr(x)\le1/S`$. This proves the support and entropy lower bounds. For equality, partition the trials into $r+1$ successive blocks ending at the reported slots and the final slot. Independently choose a uniform line per block and an independent uniform basis index per slot. The labels on $R$ are independent uniform. Even conditional on all lines, the hidden inputs average independently to $I/3$. This proves (1) at every time. All $S$ resulting words have equal weight.

## 3. Why a seed of size 168 fails even for two uses

At $t=n$ each $y$ has seed count $m=M/24^{r+1}$ by tracing (1). Put $h=n-r-1$. Multiplying (1) by $M$ and looking at one computational diagonal entry gives a sum with integer multiplicities of products of $h$ diagonal entries of the $`P_x`$, equal to $m/3^h$.

Each diagonal entry is an integer polynomial in $`\zeta`$ divided by seven, by the odd Fourier formula. Hence $7^h m/3^h$ is a rational number expressible as an integer polynomial in $`\zeta`$. It is an integer. Indeed that polynomial evaluated on the seven-cycle permutation matrix has this number as an eigenvalue, and a rational root of a monic integer polynomial must be integral. Coprimality gives $`3^h\mid m`$, proving $`S\mid M`$. Conversely use equal numbers of seeds per word in the optimal construction.

With no reports the two-use minimum is 72. It does not divide 168. Even arbitrary deterministic processing of a single uniform 168-record seed cannot pass this test. The upper digits at modulus 49 do not repair the dependence.

**An explicit one-bit witness.** Let $`x_j`$ be the labels along the balanced tour starting at $`x_0=(1,3)`$, with indices cyclic modulo 24. Measure the first signal with the binary test $`P_{x_2}`$ and store its answer. Ignore the second signal completely. Return $`P_{x_3}`$ on success and $`P_{x_7}`$ otherwise. For independent uniform inputs the second score is $1/3$. For a uniform starting phase the second score is

```math
 \frac{1}{24}\sum_{j=0}^{23}
 \left[D(x_2,x_j)D(x_3,x_{j+1})
 +(1-D(x_2,x_j))D(x_7,x_{j+1})\right]
 \in (0.41061,0.41063).
```

The [checker](check_tourscore.py) bounds this with rational intervals. The number $`c=\zeta+\zeta^{-1}`$ satisfies $c^3+c^2-2c-1=0$ by summing the seventh roots of unity. It is the unique positive root, since the derivative changes sign once on the positive axis and the cubic is negative at zero. The other two real sums are $c^2-2$ and $c^3-3c$.

## 4. A sharing cost for the three stations

Suppose three stations must reproduce the **same selected label word**, each followed by its own known invertible ABC relabeling. Use one term per possible word in the [shared-index tensor](cost.md#2-where-atg-enters). The output labels determine the word, so at least $S$ terms are needed, and the construction attains $S$. Undoing the local relabelings gives a diagonal tensor. On the unit equilateral triangle its minimum [ATG value](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L175-L204) is therefore

```math
 \frac32\log_2 S=\frac32 n\log_2 3+\frac92(r+1).
```

The construction is also closed under arbitrary simultaneous ABC updates within each block. They permute lines and their basis elements. If updates must act independently on every slot and the set of words must be closed under them, transitivity forces all $24^n$ words even with no reports. Independent uniform labels attain that bound. This comparison concerns a prescribed common classical record. It does not price private randomness as physical energy or implement the antiunitary move on unknown signals.

## 5. How many actual moves between scored preparations?

Take $`n\ge2`$ and allow exactly $`d\ge1`$ ABC moves between scored labels, with the path chosen privately for each transition. Intermediate states and move choices stay hidden. We count support of the scored words. The controller prepares known states from classical labels.

* **Without reports, four moves are necessary and sufficient to attain minimum support.** One move per trial fails even with unrestricted support. The one-step predecessors of $(0,1)$ are only $(0,1)$ and $(1,0)$. Equation (1) at the second trial requires the previous average conditioned on that label to have rank three.
* **With any report before the last, five moves are necessary and sufficient even with arbitrary support.** At the slot just after a report, tracing (1) forces every ordered pair across that transition to occur. The respective numbers of reachable ordered pairs after exactly one through five moves are $60,150,360,570,576$. Five moves allow every word.

For the four-move lower bound assume no reports and support $S$. Conditional on any last label, the previous $n-1$ inputs form a complete orthonormal product basis. Indeed (1) is a sum of exactly $3^{n-1}$ equally weighted pure terms giving the maximally mixed state after normalization. The square matrix of unit vectors has product with its adjoint equal to identity.

Such a product basis must include all three rays of at least one line at its last factor. Group its vectors according to that line. For two different lines, the last factors have nonzero inner products. Hence the spans of the preceding factors for the two groups are orthogonal. Within each nonempty group, a missing ray would leave a nonzero preceding vector from the group tensored with that ray orthogonal to the entire basis. This is impossible. The argument includes an empty preceding product.

For last label $(1,4)$, the predecessor sets at exactly one, two and three moves each lack a full line. At four moves the only missing transitions are six self-loops, on lines of slopes four and five. These are finite checks by iterating the three updates on 24 labels. To attain the bound, choose a uniform initial line, advance the line cyclically through the eight slopes in the order $`0,1,\ldots,6,\infty`$, and use independent uniform trits within the lines. Consecutive lines differ. The conditional mixture argument of Section 2 still holds, and every transition has a four-move route. This schedule supplies a minimum-size preparation law without requiring closure under simultaneous updates of the controller.

**Requiring common-move closure raises four to five.** Suppose there are no reports, the word support is minimum and it must now be closed under simultaneous ABC relabelings of all slots. Choose the final label $y=(1,4)$. At four moves the self-loop $y$ to $y$ is missing. No penultimate label on its line can occur, because the product-basis argument forces all three rays of every line used there to occur.

The [ABC group](../arithmetic/README.md) contains the determinant-one shear fixing $y$ given by $`x\mapsto x+\det(y,x)y`$. Closure under the forward moves suffices since they are permutations of a finite set. The shear preserves the set of words ending at $y$. Each such word has orbit size seven, since the penultimate label is off the line of $y$ and no nonidentity shear power can fix that label even up to sign. But there are exactly $3^{n-1}$ words ending at $y$, by (1) and minimum support. This is a contradiction. Five moves suffice using the original common-line construction. Here the factor seven enters as a divisibility obstruction, with no need for modulus 49.

The results concern the operational meaning of an averaged score. They supply no principle requiring a stationary integrated score or Lorentzian gravitational dynamics.

Run [check_tourscore.py](check_tourscore.py) for the [finite results](tourscore_results.txt).
