# How much memory must steer the beams and correct the signs?

**A one-lap scanner needs exactly 56 states when it may forget the base triple.** This lower bound holds even when the scanner may use arbitrarily many digits at the prime seven. Those same 56 states suffice to repair the internal spinor sign. Retaining the full base triple raises the minimum to 168.

The result changes when several controls share one detector. A fine direction stored in one slot can serve multiple scans. Conversely a pair of synchronized spinors can cancel each other's sign and still need 56 states to steer the beams. The formula below solves both tasks with one shared memory, including overlapping controls.

## 1. The two requirements

We put two previous experiments on one instrument. They use the same letter requests. The following choices are inputs to the model.

* **Arithmetic.** At an arbitrary finite depth $`k\ge2`$ each of $n$ slots holds a primitive pair modulo $7^k$ up to simultaneous sign, equivalently the [full triangle reading](../arithmetic/README.md) there. Our memory is any deterministic summary of all tuples. It must update under each allowed request, so two tuples with the same summary must still agree after the request. We count its possible values over **all inputs**, even when a scan starts at a particular one. Increasing the available depth is allowed.
* **Control sets.** Each of $m$ controls acts on a fixed nonempty set of slots. It applies the same letter simultaneously to those slots. All other slots are untouched. Ignore slots that never move. As in [the overlap problem](overlap.md), a type $t$ is a distinct nonempty set of controls containing a slot. Write $I$ for the types present, $`v_t`$ for their binary indicator columns and $`n_t`$ for the number of slots of that type.
* **Signs.** Require the exact relations on the joint arithmetic and internal spinor system from [the overlap problem](overlap.md#1-the-full-multiplication-defect-and-an-upper-bound). Each operation uses the prescribed tensor of lifts, with one scalar phase allowed to depend on the request and the whole current summary. This applies for arbitrary sequences and inputs. Reversible access to $A,S,D$ on a control and to $A,B,C$ on it are equivalent here.
* **Beams.** Specify the set $U$ of controls that must each be able to run the [two-pass experiment](skyrecord.md#3-an-arithmetic-realization). Test one such control at a time from all slots initialized at $(1,3)$. Its eight-letter forward word must make one closed lap of the eight coarse directions. Repeat that word without a reset. Immediately before each letter query a fixed positive slope lookup on the **joint summary**. The meridian changes after eight readings. For each control, require recovery of every vacuum curvature spinor up to phase from the sixteen ideal leading beam-area coefficients. The word sequencer and change of meridian are external. Even allowing different lookups and words for different controls gives the same minimum. Each lookup must be unchanged across the two passes.
* **Optional records.** For each type in a chosen set $`B_0\subseteq I`$, the summary must also recover the full base triple modulo seven of one designated representative. For the variant requiring every individual base triple, see section 5.

The steering task uses an externally chosen relation between stored arithmetic and sky directions. It does not identify the detector's internal Spin representation with the spacetime Weyl spinor. It counts the controller, excluding any storage used to collect beam data or solve the inverse problem.

## 2. Exact minimum

Compute the binary matrix
```math
 M=\sum_{t\in I} n_t v_t v_t^{\mathsf T}
 \quad\text{over }\mathbb F_2 .
```
Choose subsets $`J,F\subseteq I`$ subject to
```math
 \sum_{t\in J}v_t v_t^{\mathsf T}=M,\qquad
 U\subseteq\bigcup_{t\in F}t.
```
The first is a sign constraint. The second asks for at least one fine direction under each scanning control. A feasible choice always exists by taking the odd-multiplicity types for $J$ and taking $F=I$. Put $`R=B_0\cup J\cup F`$. Then the exact number of summary values required is
```math
 \boxed{N_{\min}=3^{|B_0|}\min_{J,F}8^{|R|}\,7^{|F|}.}
```

**Construction.** Keep a direction modulo seven from one representative of every type in $R$. For types in $F$ keep the direction modulo 49 instead, costing a further factor seven per type. For types in $`B_0`$ use the designated representative and retain its base triple, costing a further factor three. This is possible because a coarse direction has three nonzero scales up to sign. Each of its seven projective lifts combines with each scale. All retained data update deterministically. Apply the [signs for the chosen types](overlap.md#1-the-full-multiplication-defect-and-an-upper-bound) in $J$. No new sign memory is needed.

Use the word $CCCCCCAB$ for every scanning control, reading letters from left to right. Give each retained fine direction the [same table](skyrecord.md#3-an-arithmetic-realization) with outputs $`1,2,\ldots,8`$ on the first pass and $`9,2,\ldots,8`$ on the second. It is well defined on the sixteen distinct fine directions used by this word and can be completed by ones. The **single common lookup** is the maximum of one and the table outputs over $F$. A scanning control meets at least one of those types. All representatives that move follow the same path from the root. The others stay there at value one. The actual slopes are exactly the displayed ones no matter how many types move. They are distinct within each meridian and the products have ratio nine. The [two-meridian criterion](skyrecord.md#2-exactly-when-two-sets-of-eight-work) proves recovery.

The same nine positive slope values suffice for all the controls. This is an exact recovery claim. It gives no assurance of good conditioning in noise.

## 3. Why a joint code cannot hide which fine directions matter

The main issue in proving necessity is that the summary need not split into independent registers. It could a priori keep only a *combination* of fine digits. We prove a structural result that rules this out.

Restrict inputs to tuples identical within each type. This invariant set is a product of one full record per type and includes the scan initialization. On a finite set, update compatibility also holds for inverse permutations. Let $G$ be the group of tuple matrices generated by the requests on this product over $`A_k=\mathbb Z/7^k`$. We can use matrix representatives before dividing by signs. Put $`e=(1,0)^{\mathsf T}`$, take the tuple of $e$ as base, and let $H$ stabilize its summary.

The group $G$ contains $`\mathrm{SL}_2(A_k)^I`$. Indeed the [localized commutator argument](overlap.md#2-independent-localized-operations-in-the-infinite-group) works without change. Conjugation by $`\mathrm{diag}(2,2^{-1})`$ multiplies upper shear parameters by four, and three is invertible at every depth. This proves perfectness for the shear-generated special linear group as before. In particular the product acts transitively, and every upper shear on a single type belongs to $H$.

If some $`h\in H`$ moves the base coarse direction in one type, the entire special linear group on that type lies in $H$. To see this, make its first column $(0,c)$ with $c$ a unit by an upper shear. Conjugating the localized upper shear group by this adjusted element gives the localized lower shear group. The full localized factor is normal and therefore fixes every summary. Thus that coordinate is ignored. Remove the ignored coordinates and write $`R_*`$ for the remaining types. We use $G,H$ henceforth for the induced action on these types and the corresponding stabilizer. Every coarse direction in $`R_*`$ is recoverable, by transitivity. In particular $`B_0\subseteq R_*`$.

### Fine digits separate even when reflections are synchronized

For $`h\in H`$ write the first column at type $t$ as $`(a_t,c_t)^{\mathsf T}`$ and set $`\tau_t=c_t/a_t`$. Here $`a_t`$ is a unit and $7$ divides $`c_t`$. Let $`L(\tau)`$ denote the tuple of lower shears with parameters $`\tau_t`$. By right multiplication by localized upper shears we can put $h$ in the form
```math
 L(\tau)\,\mathrm{diag}(a_t,\epsilon_t/a_t)_{t\in R_*},
 \qquad \epsilon_t\in\{1,-1\}.
```

For each binary vector $y$ of control choices, the product $`D_y`$ of their reflections belongs to $H$, fixing the base up to sign. It commutes with all diagonal factors and acts on the shear parameters by $`\chi_t(y)=(-1)^{y^{\mathsf T}v_t}`$. Taking the displayed element times the inverse of its conjugate by $`D_y`$ gives
```math
 L\big(((1-\chi_t(y))\tau_t)_t\big)\in H .
```
The allowed lower shear tuples are closed under addition and multiplication by integers. For a fixed $`s\in R_*`$ sum the parameter vectors with weights $`-\chi_s(y)`$ over all $y$. The nontrivial characters are distinct, so the result is $`2^m\tau_s`$ at $s$ and zero elsewhere. Division by $2^m$ is available in $`A_k`$. **Each individual lower shear with parameter $`\tau_s`$ thus belongs to $H$.**

Let $`7^{r_t} A_k`$ be the ideal generated by all such parameters at $t$, with $`r_t=k`$ when every parameter is zero. Then $`1\le r_t\le k`$. All localized lower shears with step in this ideal belong to $H$. Every element stabilizing the base summary preserves the individual line modulo $`7^{r_t}`$. By transitivity each such line is determined by the summary.

### What can still be combined

Let $`P\le G`$ preserve the base lines modulo $`7^{r_t}`$ at all retained types. It contains $H$. On $P$ the upper left entries define a surjective homomorphism
```math
 \sigma:P\longrightarrow
 \prod_{t\in R_*}\left((\mathbb Z/7^{r_t})^\times/\{\pm1\}\right).
```
Indeed the lower left entries vanish at the corresponding precisions, and localized determinant-one diagonals give all scales. Here the sign quotient is taken separately at every type.

We claim $`\ker\sigma\subseteq H`$. Write a one-type upper shear as $V(x)$ and its lower counterpart as $L(y)$. For $`y\in7^{r_t}A_k`$, $a=1+y$, the factorization
```math
 V(1)L(y)=L(y/a)\,\mathrm{diag}(a,a^{-1})\,V(1/a)
```
shows that every localized determinant-one diagonal with $`a\equiv1\bmod 7^{r_t}`$ belongs to $H$. The sign $-I$ fixes records. In the previous triangular factorization of a kernel element the lower and upper factors therefore belong to $H$, and so do its determinant-one diagonal factors after signs. The remaining tuple of $`\mathrm{diag}(1,\epsilon_t)`$ lies in $G$ by taking the product with inverses of those factors. It fixes the base and lies in $H$. This proves the claim.

Consequently the summary size on this restriction is exactly
```math
 [G:H]=
 \left(\prod_{t\in R_*}(8\cdot7^{r_t-1})\right)
 [\mathrm{im}\,\sigma:\sigma(H)].
```
The first factor counts primitive lines at the individual precisions. Each line modulo seven has seven lifts at each step. The second counts a quotient of the scale group. Scales may be combined across types, but a lost fine direction cannot be recovered from such combinations. In particular the second factor is at least $`3^{|B_0|}`$ because the designated base triples determine the corresponding scales modulo seven.

## 4. Completing the lower bound

Set $`F_*=\{t\in R_*:r_t\ge2\}`$. If a scanning control misses $`F_*`$, its first lap returns the same summary. Indeed [all closed eight-stop words](skyrecord.md#why-a-different-word-cannot-save-the-base-memory) return the root pair to itself up to sign modulo seven. At the moved retained types we have $`r_t=1`$. Elsewhere the records do not change. Translate the starting tuple to the base tuple. The relative motion belongs to $`\ker\sigma`$ because the pairs agree up to sign at each required precision. More explicitly, if $g$ sends the base to the starting tuple and $w$ is the word action, then $`g^{-1}wg\in\ker\sigma\subseteq H`$. The preceding proof gives summary equality. All corresponding stops on the two passes must then have the same slope, violating the product test. Hence $`F_*`$ covers $U$.

Finally [the two-axis argument](overlap.md#4-a-test-on-just-two-records-per-type) and [matching of the commutator signs](overlap.md#5-matching-the-commutator-signs) apply at every depth. On the two axes, the correction characters for products of $D$ requests are binary. A localized quarter turn at type $t$ can change the character vector only by zero or $`v_t`$, since every reflection missing that type commutes with the turn. Mixed binary differences vanish for distinct types because their nonzero columns differ. Hence these changes are constant, and comparing $S$ with $D$ gives $`\sum_{t\in J}v_tv_t^{\mathsf T}=M`$ for some $`J\subseteq R_*`$. Ignored types cannot change any correction. The cited argument uses only the localized operations, signs and binary axes, all available here.

The index bound now gives at least $`8^{|R_*|}7^{|F_*|}3^{|B_0|}`$ states, with $`R_*\supseteq B_0\cup F_*\cup J`$. This proves the minimum in section 2, including against summaries of records at higher precision.

## 5. Examples and a different retention rule

* **One scanning slot.** Its minimum is $`8\cdot7=56`$ or $`3\cdot56=168`$ with the full base triple. The same count applies if the sign requirement is removed. Without that requirement drop the constraint on $J$ and take $J$ empty throughout.
* **Independent and synchronized.** Two independently scanned slots need $56^2=3136$ states without mandatory triples. One common control operating on two slots needs just 56. For the latter, signs alone would require one state, since the two signs cancel.
* **The smallest fine cover can cost more.** Use $`m\ge2`$ controls, one slot unique to each and two more slots common to all. Require every scan, no mandatory triples. The sign constraint forces all singleton types into $J$ and excludes the common type by the off-diagonal entries. Either store a fine direction at every singleton or store it only at the common type, adding a coarse direction there as well. Thus the optimum is $`8^m\min(7^m,56)`$. For two controls it is cheaper to keep **two** fine directions than one. From three controls onward the single common direction wins.

### If every slot must keep its own base triple

Here even slots of the same type must report separate triples for arbitrary inputs. Take all $n$ slots active. Let $h$ be the smallest number of types covering $U$. The exact minimum under this stronger requirement is
```math
 24^n+24^{|I|}(7^h-1).
```
There are $24^n$ possible tuples of base triples. Of these $`24^{|I|}`$ are constant within each type. On that subset we need at least $`24^{|I|}7^h`$ distinct summaries by the previous proof on fully equal records within each type. Each other tuple needs at least one distinct summary.

To attain the bound, always retain all base triples and use their directions for signs. If the base triples are constant within each type, also retain fine directions on representatives of a minimum cover. This condition is invariant because slots of each type undergo the same permutations. Every scan starts in that subset. Elsewhere the base triples suffice. For two synchronized slots with a scan this gives $576+144=720$ states. The result uses the specified root initialization for the scan. A requirement to scan correctly from every input would be a different problem.

## 6. Sharing one device or many

Place three stations at a triangle of perimeter $`P_{\rm tri}`$. The target has one common index per attainable summary and allows each station a fixed local permutation of that index. For either retention rule the arithmetic tensor geometry value in bits times length is exactly
```math
 w_{\min}=\tfrac12 P_{\rm tri}\log_2 N_{\min}.
```
This follows from [the diagonal definition in Arithmetic Tensor Geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L164-L190). This prices a specified shared tensor. It gives no physical energy scale or gravitational equation.

For the representative rule of section 2, take $`\ell`$ copies of the device with disjoint control sets. Both the sign matrix equation and the cover constraints separate by copy. Thus even with joint coding the minimum number of states is $`N_{\min}^\ell`$. This remains true whether all copies are reset to root before each scan, or only the one being scanned must start at root. The latter is more demanding, but the product of separate controllers works with a lookup for each control.

### The cost of being able to start independently

Under the **every-slot** rule of section 5, allowing a common reset can lower even the limiting cost per copy. Write
```math
 a=24^n,\qquad b=24^{|I|},\qquad c=7^h,\qquad N=a+b(c-1).
```
There are $a$ possible base configurations, $b$ of them constant within each type.

**Common reset.** If every scan starts with *all* copies at root, apply section 5 to the union of the devices. The minimum number of summary values is
```math
 N_\ell=a^\ell+b^\ell(c^\ell-1).
```
Indeed the number of types and the cover minimum add, and the fine data only have to be stored on configurations constant within every type of every copy. The limiting number of bits per copy is $`\log_2\max(a,bc)`$.

**Separate starts.** If every scan must work from the root of its own copy with all other copies arbitrary, the exact minimum is $`N^\ell`$. Separate controllers attain it. For necessity, choose the subset of $j$ copies that have base configurations constant within each type. On each of the remaining copies fix a base configuration outside that class and a full input above it. Moving only the chosen copies preserves these fixed inputs. Scans in those chosen copies must work in particular when all chosen copies start at root. Restricting to identical full records within each type on the chosen copies therefore requires at least $(bc)^j$ summary values by section 2. Distinct choices of the subset or the other fixed **base configurations** are distinguishable by the mandatory reports. Summing yields
```math
 \sum_{j=0}^{\ell}\binom{\ell}{j}(a-b)^{\ell-j}(bc)^j
 =N^\ell .
```

For two synchronized slots in each copy, $a=576$, $b=24$ and $c=7$. Common reset reduces the limiting cost from $`\log_2 720`$ to $`\log_2 576`$ bits per copy. In fact the extra cost of supporting the scans beyond keeping the base triples tends to zero even in **total** bits, since $`N_\ell/576^\ell\to1`$. Memory must still suffice for every input. The ready-to-scan input class grows more slowly than the set of all inputs.

### From target values to limiting wire lengths

In each case the count lies between $`d^\ell`$ and $`2d^\ell`$ for a fixed integer $d$, namely the single-device minimum for multiplicative counts or $`\max(a,bc)`$ under common reset in the every-slot variant. Under [the same grid, approximation and restriction hypotheses as the three-station implementation theorem](cost.md#2-where-atg-enters), the optimal limiting weighted wire length per copy is $`\tfrac12 P_{\rm tri}\log_2 d`$. Indeed random common projection to $`d^\ell`$ labels as in that proof preserves the relative error bound for some projection and produces a fixed diagonal tensor power. For attainment, [the matching extraction](cost.md#3-reaching-the-rate-with-three-wires) with target size $`2d^\ell`$ suffices, deleting any extra labels. Its rounding overhead is $`O(\sqrt\ell)`$ in total. If $d=1$ a constant target suffices for the trivial task.

Run **python3 -I -B metric/check_scanmemory.py** for [finite algebra and control tests](check_scanmemory.py) and [results](scanmemory_results.txt). The proof gives the general count.
