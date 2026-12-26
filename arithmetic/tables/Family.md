# Two members recover every record in a finite family

**Choose any finite family of at least two compatible records of the same triangle position. Two members already determine all the others.** Which two work depends on the family. Once selected, the same two work for every reachable position.

This is about the particular compatible records of the Berggren moves modulo an odd prime power. As in [the two-table theorem](General.md), each record by itself must preserve the base triple modulo the prime and admit deterministic updates under A, B, and C. Different records may use different label sets.

## Why two suffice

Each record has a triple depth and a direction depth. Choose a record with the greatest triple depth and one with the greatest direction depth. If both maxima occur in one record, keep it and any other member. The two chosen records determine the same information as the entire family because the pair takes the larger depth in each coordinate. Every other record is therefore a function of the pair on the reachable orbit.

The proof identifies a pair with the required property. It does not measure the cost of finding those indices from black-box data, building a decoder, or surviving the loss of a component. Other records may be useful for reliability, speed or communication.

## Consequence for explicit tables

For a target with extra depths $(u,v)$, write $B=(p^2-1)/2$ and let $M(u,v)$ be the exact two-component minimum in [General.md](General.md). For a fixed number $q\ge 2$ of compulsory records the least possible total row count is

```math
M(u,v)+(q-2)B.
```

Two members must already recover the target, which costs at least $M(u,v)$ rows. Each of the other $q-2$ components must retain at least the base reading. Appending that many copies of the base record realizes the bound. This permits redundant components. If a design requires distinct partitions or resilience to an outage, the same lower bound applies and the attainment argument may no longer suffice.

At modulus 343 with the 8,232-state target, the minimum is 2,352 for two components, 2,376 for three and 2,400 for four. Extra compatible tables cannot reduce the row count.

## Verification

[Family.lean](Family.lean) proves `ABC168.Power.twoSuffice`, `familyLower` and `familyAttained`. The Lean index type is `Fin (r+2)`, so the displayed $q$ is $r+2$. Run `sh arithmetic/tables/verify.sh` from the repository root to compile the [source files](README.md#replay) together in a fresh directory with Lean 4.37.0. [Verification transcript](verified.txt)
