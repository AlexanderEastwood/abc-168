# How much memory can a single yes or no require?

One detector points along a signed tetrahedral direction. A second version also follows the 168-state triangle record. We ask just one question after any sequence of moves. **Does any active slot match its reference?** For one slot, eight states are necessary in the first version and 1,344 in the second. The bit reported now can hide distinctions that a later question exposes.

The rule below is chosen for controlling the [spinor flux test](spinflux.md). The spatial sign distinguishes opposite directions of a current. It is different from a global minus sign on a spinor, which has no effect on that current. The [internal rotation problem](overlap.md) counts a different task.

## 1. Label, controls and result

Use the [triangle updates](../arithmetic/README.md) on column pairs starting at $`(1,3)`$:

```math
 A(u,v)=(u,2u+v),\quad B(u,v)=(v,u+2v),\quad C(u,v)=(v,2v-u).
```

Read words from left to right. A slot has the following data.

* Its line $x=[u:v]$ modulo three, labeled by $v/u$ or $`\infty`$ if $u=0$ modulo three.
* The bit $b$ counting its B moves modulo two, initially zero. The eight outputs are the unit spatial directions $`(-1)^b n_x`$ for regular tetrahedral vertices $`n_x`$. They are all different. Each move permutes the vertices and toggles the bit exactly when the permutation is odd. The resulting transformations of the eight directions are proper rotations. See [the single-prime analysis](spinrays.md).
* Optionally its [168-state reading](../arithmetic/README.md#all-branch-compatible-refinements-at-one-odd-prime), consisting of the triangle modulo seven and pair direction modulo 49. Requiring this is an extra decision. One signed direction already uses information beyond that reading.

Each of $m$ controls acts on a specified set of slots. A request chooses one control and applies one of A, B or C to **all** its slots. Other slots remain fixed. The type $t$ of a slot is the set of controls containing it. Discard inactive slots. Let $r$ be the number of distinct nonempty types, and $k$ the rank over $`\mathbb F_2`$ of the matrix with one row for each type and one column for each control, with entry one for membership.

Let $L=4$ if only signed directions count, or $`L=4\cdot168=672`$ if the combined data count. The reference in each case is the initial value, including the initial bit. At the end of any finite request sequence output one bit saying whether **at least one** active slot matches its reference in all the required data. The controller has no external history or feedback from a separate copy of the system. Its memory includes all retained information, even if distributed over several registers.

**Theorem.** The exact minimum number of deterministic controller states and the exact minimum Hilbert-space dimension of a quantum controller are both

```math
 \boxed{N=L^r 2^k.}
```

This is also the size of the entire reachable tuple set. It remains necessary if the elapsed number of requests to each control is supplied for free. Giving the parity of the B requests to each control for free instead reduces both minima to $L^r$.

All slots start at the common root. This is a reachable-state result. In a model with independently supplied initial labels, identical control histories need not imply equal current labels.

| Slot types | $r$ | $k$ | Signed only | Combined |
|---|---:|---:|---:|---:|
| Any positive number, one shared control | 1 | 1 | 8 | 1,344 |
| Three independent controls, one per slot | 3 | 3 | 512 | 2,427,715,584 |
| First only, second only, both | 3 | 2 | 256 | 1,213,857,792 |

The overlap in the last row saves exactly one bit relative to three independent slots. It only ties the orientation parities together.

## 2. Reachability with linked controls

Use the finite single-slot group $G$ on pairs modulo $`147=3\cdot49`$. Every inverse is a positive power. The only generator with determinant minus one is B. The determinant-one subgroup is

```math
 K=SL_2(\mathbb F_3)\times SL_2(\mathbb Z/49).
```

Indeed powers of A give all lower shears modulo 147, and $A^{-1}B$ is the swap, giving the upper shears by conjugation. The Chinese remainder theorem lets us set the shear parameters independently at the two primes. Over each local ring these shears generate by row elimination, as in the [one-prime proof](../arithmetic/README.md#all-branch-compatible-refinements-at-one-odd-prime). The determinant has a common sign in the two factors.

A useful identity is

```math
 [G,K]=K .
```

To check it, the reflection $`\mathrm{diag}(-1,1)`$ belongs to $G$ because it differs from the swap by a determinant-one matrix. It negates the parameter of each upper or lower shear by conjugation. The commutator with a shear of parameter $a$ therefore gives one of parameter $-2a$. Two is invertible in both rings. This proof does not require the factor at three to be perfect.

Any intersection of one or more control sets supports the same operation from $K$ on every slot of that intersection and identity elsewhere. For one control this is given. For an additional control, commute the old intersection operation from $K$ with an arbitrary operation from $G$ on the new control. The commutator acts only on the smaller intersection. Products realize every element of $K$ there by the identity above.

For a fixed type $t$ and $`h\in K`$, use the intersection operations for $`t\cup J`$ with powers $`h^{(-1)^{|J|}}`$, for all subsets $J$ of the controls outside $t$. At any type $s$ containing $t$ the exponent sums to

```math
 \sum_{J\subseteq s\setminus t}(-1)^{|J|}=\mathbf 1_{s=t}.
```

At other types every operation is the identity. This [localization by intersections](overlap.md#2-independent-localized-operations-in-the-infinite-group) makes the $K$ actions independent across distinct types.

The group $K$ is transitive on the $L$ possible non-bit data in a slot. Each primitive column can be completed to a determinant-one matrix at its prime. Any line modulo three and any allowed triangle record at seven can be chosen independently. Meanwhile the bit vector over types is the binary incidence matrix times the vector of B parities of the controls. Each of the $2^k$ results can be set by B requests. The localized $K$ operations then set all $L^r$ other data without changing any bit. Identical types have identical histories, proving the exact count. Storing the tuple gives the upper bound since its updates are permutations.

## 3. Why one output bit needs all those states

Take two different reachable tuples. Choose a type where they differ. If necessary, use a B request on one control containing that type to make its bit zero in the first tuple. The type's data still differ between the tuples. Apply a localized $K$ action there taking the first tuple's value to the reference. The second tuple's value must miss it by injectivity. At each other type choose a localized action making the second tuple miss. This is possible since $L>1$. The first tuple still has at least one hit. Thus **the same future requests** give opposite answers from the two starting tuples.

Two histories reaching different tuples therefore need distinct deterministic states. For a quantum controller a common continuation and terminal test amount to a single effect $`0\le E\le I`$ on the retained memory. The two states must have probabilities one and zero for that effect. Their supports lie in the one and zero eigenspaces, respectively. Choosing one history per tuple gives $N$ mutually orthogonal nonzero supports. Basis states and permutation updates attain the bound. This argument concerns exact answers with no free side information. It does not estimate the entropy under any particular random walk.

**Free elapsed counts.** Two positive identity words on a control have coprime lengths 147 and 64. They are $A^{147}$ and $(ABBB)^{16}$. Indeed the latter uses the matrix $B^3A$ and

```math
 B^3A=\begin{pmatrix}12&5\\29&12\end{pmatrix},\qquad
 (B^3A)^8\equiv97 I\pmod{147},\qquad 97^2\equiv1\pmod{147}.
```

Both words contain an even number of B moves. Every sufficiently large length is available by concatenation, since multiples of 64 meet every residue modulo 147. Pad one chosen history per tuple independently on each control to the same sufficiently large vector of counts. These histories remain distinguishable and have identical clock data even throughout any common continuation.

**Free B parities.** Every type bit is now available externally, so storing just the non-bit data suffices. For the lower bound take the $L^r$ tuples reached using only the localized $K$ constructions. Each intersection operation can be made with zero B parity on every control. For a single control this follows from determinant one, and a commutator has cancelling parities on each control separately. When spelling inverses by positive powers, the inverse word has the same parity vector, using the finite single-slot group for inversions. The distinguishing argument still works since these histories and all common continuations give equal side data. Padding preserves this equality.

## 4. If the bit can sometimes be wrong

Even allowing worst-case error $`\epsilon<1/2`$, a controller with $D$ quantum dimensions requires

```math
 \log_2 D\ \ge\ r\big(1-h_2(\epsilon)\big),
```

where $`h_2`$ is binary entropy. This bound holds even with both types of side data above.

To encode $r$ arbitrary bits, set all orientation parities to zero and choose one of two non-bit values per type. All these tuples are reachable with the same elapsed counts and zero B parities per control. To read a chosen bit, move its value for one to the reference by a localized permutation, so zero misses. For every other type arrange that the preimage of its reference is a third value, which the code never uses. These requests depend only on the chosen bit position. The terminal answer now reads that bit with the promised accuracy. No earlier answer is required.

This is a quantum random access code. Apply [Nayak's bound, theorem 2.3](https://arxiv.org/pdf/quant-ph/9904093#page=2) to $j$ independent copies encoding $jr$ bits in $`\lceil j\log_2 D\rceil`$ qubits, then divide by $j$ and take the limit. This removes rounding for arbitrary memory dimensions. The exact-answer result is stronger at zero error. We make no claim of an optimal noisy rate.

## 5. What arithmetic tensor geometry charges

If three stations must each hold this same controller state, form the shared-index tensor with one term per state. Station-specific fixed sequences of updates merely permute its local bases. For triangle perimeter $P$ the [ATG cost definition](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L175-L204) gives

```math
 w=\frac P2\log_2 N=\frac P2(r\log_2 L+k).
```

At unit equilateral separation, the signed-only costs for the three cases in the table are $9/2$, $27/2$ and $12$. For $n$ independent repetitions of any one layout the target cost multiplies by $n$. Under the specific [asymptotic implementation assumptions](cost.md#2-where-atg-enters), the same rate is sharp. Apply the diagonal lower bound to fixed dimension $N$ and in the [matching construction](cost.md#3-reaching-the-rate-with-three-wires) replace $8^n$ by $N^n$. For $N=1$ no wire is needed.

This cost applies to sharing the exact memory label. Sharing only a finished answer is a different task. It gives no physical energy, no reason that the detector must use this schedule and no derivation of the 168-state requirement.

Run [the finite checks](check_raymemory.py) for the [results](raymemory_results.txt). They enumerate small control layouts and refine the one-bit response partitions until every reachable state is distinguished. The billion-state example uses the proved formula.
