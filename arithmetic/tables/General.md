# Exact two-table cost for every odd prime power

**The 343 example is one member of an infinite family.** The optimal tables have equal sizes for a cube. For higher powers, the optimal split for the largest proper summary has unequal sizes.

## The model

Choose an odd prime $p$, an integer $k\ge 0$, and modulus $n=p^{k+1}$. Start at $(3,4,5)$ and apply the three Berggren moves in [PrimeABC.lean](../PrimeABC.lean). Each component assigns a label to each reachable triple. Its label must determine the triple modulo $p$ and must determine the next label for each of the three input moves without consulting the other component. The pair of labels must determine the requested target on every reachable triple. We minimize the **sum of the numbers of labels attained by the two components**. Both components are compulsory.

The earlier classification in `completeABC` identifies a record, up to renaming on the orbit, by two extra-digit depths $(u,v)$ with $0\le u\le v\le k$. It retains the triple modulo $p^{u+1}$ and its generating pair's projective direction modulo $p^{v+1}$. The Lean predicate `Reads` uses the actual depths $u+1,v+1$. Put

```math
B=\lfloor p/2\rfloor(p+1)=(p^2-1)/2,\qquad N(u,v)=B p^{u+v}.
```

There are $N(u,v)$ target states. The result counts one explicit row per local state in a dense transition table. Decoder memory, live-register width, direct arithmetic, shared storage, and coupled updates lie outside this cost model.

## The theorem

[General.lean](General.lean) proves the optimal combined row count

```math
M(u,v)=\min\{N(u,v)+B,\ N(u,u)+N(0,v)\}.
```

* For $0\lt u\lt v$, the minimum is $B(p^{2u}+p^v)$ and is strictly below $N(u,v)$. Retain $(u,u)$ on one side and $(0,v)$ on the other.
* For $u=0$ or $u=v$, the minimum is $N(u,v)+B$. One component must already determine the target alone. If only a single component is required, one table with $N(u,v)$ rows suffices. Neither the first nor the second prime power has an interior target.
* The theorem concerns two compulsory records satisfying both requirements individually. It does not make a claim about unrestricted information compression.

**Why the lower bound is sharp.** Two readouts together take the larger depth in each coordinate. For recovery, one component must supply at least $u$ extra triple digits, and one must supply at least $v$ extra direction digits. If a single component supplies both, it costs at least $N(u,v)$ and the other costs at least $B$. Otherwise the triple component must also have at least $u$ extra direction digits, so costs at least $N(u,u)$. The other costs at least $N(0,v)$. Both candidate constructions are realized by the original classification. When $0\lt u\lt v$, each split component has at most $1/p$ of the target's state count. Odd primes have $p\ge 3$.

## Saturation and the largest proper target

For $k\ge 1$, the full orbit has $B p^{2k}$ distinct triples. Any compatible summary either determines the full triple or is determined by the single largest proper summary $(k-1,k)$. Even collecting many proper summaries cannot separate two states identified by that one. The reason is the depth constraint $u\le v\le k$. If $u=k$ then $v=k$, so every proper summary has $u\le k-1$.

For $k\ge 2$, the largest proper summary is an interior target. The split retains triple and direction modulo $p^k$ in one record, and the triple modulo $p$ plus direction modulo $p^{k+1}$ in the other. The fractional row saving against one table for **that same summary** is

```math
1-\frac{B(p^{2k-2}+p^k)}{B p^{2k-1}}
=1-\frac1p-\frac1{p^{k-1}}.
```

| Modulus | Target rows | Component rows | Total | Saving |
|---|---:|---:|---:|---:|
| $3^3=27$ | 108 | 36 + 36 | 72 | 33.33% |
| $3^4=81$ | 972 | 324 + 108 | 432 | 55.56% |
| $5^3=125$ | 1,500 | 300 + 300 | 600 | 60.00% |
| $5^4=625$ | 37,500 | 7,500 + 1,500 | 9,000 | 76.00% |
| $7^3=343$ | 8,232 | 1,176 + 1,176 | 2,352 | 71.43% |
| $7^4=2,401$ | 403,368 | 57,624 + 8,232 | 65,856 | 83.67% |
| $11^3=1,331$ | 79,860 | 7,260 + 7,260 | 14,520 | 81.82% |

The figures are evaluations of the proved formulas. With a common fixed entry width, the same fractions apply to the transition payload alone. The two updates can require two lookups and more bits of live state. No speedup follows from the row count.

## Lean map

In namespace `ABC168.Power`, `joinReads` proves the maxima rule, `minimumRows` the lower bound, and `attained` the matching construction. `split_attained`, `saving`, `minimum_interior`, and `minimum_boundary` cover the two regimes. `allPositions`, `saturated`, `dichotomy`, `factor_p`, and `topProper` give the full count and the largest proper summary. The assumptions include an odd prime-power modulus and a modular inverse of 2, whose existence for every odd modulus is proved by `ABC168.twiceInverse`. The `base` definition uses floor division.

Run `sh arithmetic/tables/verify.sh` from the repository root to compile the [source files](README.md#replay) together in a fresh directory with Lean 4.37.0. [Verification transcript](verified.txt)

This is a mathematical consequence of the earlier classification. The formalization does not decide priority or validate a physical or industrial application.
