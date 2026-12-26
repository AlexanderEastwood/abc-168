# An exact cost for two independently updated triangle records

**2,352 rows suffice. No smaller pair works under the stated rules.** This is a result about the Berggren triangle moves modulo 343. The target is the triple modulo 49 together with its direction modulo 343. Compared with 8,232 rows for that target in a single dense table, the split saves exactly five sevenths (71.43%). Each table must update independently under A, B and C, and each must retain the triple modulo 7. We count one row per attained label.

[Lean proof of the optimum](Optimal.lean) · [Odd prime powers](General.md) · [Finite families](Family.md) · [Verification log](verified.txt) · [ABC benchmark](benchmark/README.md) · [Real data test](calendar/README.md)

## What is stored?

Start at (3,4,5). Apply any word in A, B and C, reducing each coordinate modulo 343. There are 57,624 reachable triples. A record assigns a label to each visited triple. Every label must reveal its three remainders modulo 7. Given the label and the next move, it must be possible to update the label without consulting the other record. The count always refers to labels actually attained.

A triple has an underlying pair (x,y) with coordinates xy, (y²−x²)/2, (y²+x²)/2 in modular arithmetic. At least one entry of the pair is invertible. Direction here means the ratio of the pair, using the other coordinate as denominator when necessary. Equivalently two directions agree at a given modulus when their two-by-two determinant vanishes there. This is a direction in modular arithmetic, with no physical space assumed.

* The first record keeps the whole triple modulo 49. This already determines the pair direction modulo 49.
* The second keeps the triple modulo 7 and the direction modulo 343.
* Their joint reading keeps the whole triple modulo 49 and the direction modulo 343. There are 8,232 joint readings. The remaining information distinguishing all 57,624 triples is discarded.

Each separate record has 1,176 labels. The following residues show why neither alone is enough. Label numbers are illustrative IDs from [the executable test](tables.py).

| Generating pair mod 343 | Triple mod 343 | First ID | Second ID |
|---|---|---:|---:|
| (1,3) | (3,4,5) | 0 | 0 |
| (8,24) | (192,256,320) | 633 | 0 |
| (1,52) | (52,151,152) | 0 | 1021 |

The first and second rows look identical to one observer. The first and third rows look identical to the other. Together the observers can tell all three apart.

## What we proved

[PrimeABC.lean](../PrimeABC.lean) supplies the earlier classification. For this modulus the possible depth pairs of a compatible record are (1,1), (1,2), (1,3), (2,2), (2,3), (3,3). Each pair records the number of base-7 digits retained in the triple and in the direction. Two records are ordered by refinement precisely when both depths are ordered. Their label counts are 24, 168, 1,176, 1,176, 8,232 and 57,624.

1. [Compression.lean](Compression.lean), theorem sevenfold, constructs the two records and proves the exact joint count. Theorem thirdTestRedundant shows that preserving label agreement under A and B forces it under C for any positive odd modulus.
2. [Limit.lean](Limit.lean), theorem saturated, proves every compatible record with fewer than 57,624 labels is determined by the joint reading. Even an arbitrary collection of such records cannot separate anything further. This uses the coordinate order of the six depth pairs.
3. [Optimal.lean](Optimal.lean), theorems `minimumRows`, `attained` and `savings343`, prove the 2,352 minimum over any two compatible records sufficient to recover the joint reading. If their sum were smaller, both would have fewer than 2,352 labels and one would have fewer than 1,176. The smaller one could be reconstructed from either of the two proposed records. The other could be reconstructed from at least one. This would make the entire joint reading recoverable from one proposed record, contradicting incomparability.
4. [Examples.lean](Examples.lean) and theorem noHundred in Compression.lean check reachability and rule out exactly 100 compatible labels at modulus 49.

The construction and lower bound count distinct local states. For explicit dense tables having one row per state and three transitions per row, this is also the row count. They do not minimize RAM for arithmetic implementations, shared tables, arbitrary encodings, cross-coupled updates or other tasks.

## Which assumption matters?

**Let the second table forget the triple modulo 7 and 1,568 rows suffice.** Keep the first table with 1,176 labels. Replace the second with the 392 possible directions modulo 343. It still updates independently and the pair still recovers the target. Each direction now merges three different triples modulo 7. [Enumeration](tables.py) checks every transition and the joint decoder. This gives an upper bound in the relaxed model. The 2,352 lower bound in Lean requires both tables to answer the coarse question independently.

## Does it generalize?

For [every odd prime power](General.md), two numbers describe a compatible record on the reachable orbit. They measure how many digits of the triple and its direction survive. A pair of records keeps the larger of the two depths in each coordinate. This yields two consequences.

* [Exact cost](General.lean). Splitting saves rows exactly when the triple depth exceeds one and is strictly smaller than the direction depth. For the largest proper summary at an odd prime cubed, the saving is `1 − 2/p`. At a prime squared a compulsory second table only adds rows.
* [Two members suffice](Family.lean). In every finite family of at least two compatible records, some two members determine every other one on all reachable triples. Pick a record of greatest triple depth and a record of greatest direction depth. If one attains both, any second member works. Requiring more records cannot improve the minimum. The exact cost for a fixed number of components permits repeated base records.

[Even.lean](Even.lean) proves both entries of every reachable generating pair stay odd at **every even modulus**. Thus the primitive pair (1,0) is missed. This disproves the direct extension of the reachability criterion. A separate classification at powers of two remains open here.

[Independent Python check](prime_test.py) starts from the three matrices on triples. It covers 15 odd prime powers, 117,760 visited triples in total, and 33,956 distinct subfamilies. For the ten tested moduli at most 81 it also constructs all compatible partitions without assuming the depth formula. See [the transcript](prime_test.txt) for the exact grid and the five even controls.

## What it costs to run

A small controller or program processing a stream of A/B/C events can store two smaller transition tables. Both receive the same input. Their current IDs together give the desired reading. Each can also provide the mod-7 output independently. This is a concrete exact test case for parallel finite-state machine decomposition.

| Dense layout | Rows | 16-bit transition entries | Table bytes | Reads per step | Minimum fixed bits for current IDs |
|---|---:|---:|---:|---:|---:|
| Single joint table | 8,232 | 24,696 | 49,392 | 1 | 14 |
| Two tables | 2 × 1,176 | 7,056 | 14,112 | 2 | 22 |

[Exhaustive check](tables.txt) verifies all 172,872 raw triple transitions and all 24,696 joint transitions. The saving is 35,280 bytes, or 71.43% of the single table. This compares transition arrays alone. Decoding, machine instructions and live registers are separate costs. Including the shared side decoder, the [ABC benchmark](benchmark/README.md) used 18,816 versus 54,096 bytes, a 65.2% reduction. The fastest tested layout when emitting many outputs used a larger decoder. Direct calculation can avoid transition tables altogether.

[Gregorian date processing](calendar/README.md) tests the same design idea on 1,591 real USGS earthquake timestamps. A separate Lean proof gives the minimum for a pair of residue counters whose moduli divide 400. Direct arithmetic was faster than the split on this machine. The date calculation is an analogy, since 400 is composite with two prime factors.

## Prior art

* [Hartmanis, 1962](https://www.sciencedirect.com/science/article/pii/S0019995862901936) already related smaller sequential machines to partitions compatible with the input transitions. This is the direct conceptual precedent. Our target machine is the 8,232-state quotient.
* [Jecker, Mazzocchi and Wolf, 2021](https://arxiv.org/abs/2107.04683) study decomposition of permutation automata via intersections of recognized languages. Our criterion recovers specified state information after every word. There is no acceptance set.
* [Goyal, 2001](https://www.vivekgoyal.org/documents/Goyal_SigProcMag2001_MD.pdf) describes multiple-description coding, where two streams can make a better reconstruction together. Our label requirement also preserves deterministic updates.
* [Public source and original depth classification](https://github.com/AlexanderEastwood/abc-168/blob/f3acbc1cf542d129ca29aa76ad334d65a589c2e8/arithmetic/Guide.md). The 343 results are specific corollaries of the existing classification, formalized explicitly here. Searches for Berggren residue orbits, intermediate subgroups, parallel machine decompositions and multiple descriptions did not establish who first proved this specific optimum.

## Replay

Run the following from the repository root with Python 3.9 or later, elan, Lean 4.37.0 and, for the last two commands, a C++17 compiler.

~~~sh
sh arithmetic/tables/verify.sh
python3 -IB -S arithmetic/tables/prime_test.py
sh arithmetic/tables/benchmark/run.sh --check
sh arithmetic/tables/calendar/replay.sh
~~~

[verify.sh](verify.sh) copies all Lean sources, including [PrimeABC.lean](../PrimeABC.lean) and [Calendar.lean](calendar/Calendar.lean), to a clean temporary directory. It prints source hashes, compiles with the standard library and checks that the requested declarations use only the allowed standard axioms. [Recorded output](verified.txt) also includes two Python counts and the transition check. Timings vary across runs. This work is AI-assisted. The proofs establish no claim to historical priority or performance in a deployed system.
