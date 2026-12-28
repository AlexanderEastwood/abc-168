# Verification

[Statement](README.md) · [Lean classification](proof/BlockClassification.lean) · [Checksums](SHA256SUMS)

## Full replay

Install Lean through elan, Lake, Git and Python 3.9 or later. From the root of this note, prepare the pinned dependency and run the checks.

```sh
cd proof
lake update
lake exe cache get
cd ..
sh verify.sh
```

If the matching Mathlib project is already prepared, set `MATHLIB_PROJECT` to its absolute directory. The verifier uses the Lean binary and path from that environment. Set `JOBS=1` on a memory-constrained machine. The default is two workers. Compilation takes several minutes with cached dependencies.

The script verifies the file hashes, reproduces both rational test outputs byte for byte and compiles the [ordered local sources](proof/order.txt) in an empty temporary directory. It treats warnings as errors and checks the output of every requested axiom audit.

## Build record

The release sources were checked with **Lean 4.35.0** on Apple silicon and [Mathlib revision 56a005855ea17e0b0958f73ec801ae140b0a1679](https://github.com/leanprover-community/mathlib4/commit/56a005855ea17e0b0958f73ec801ae140b0a1679). The clean build used two stages in one fresh directory, 178 modules followed by six more as dependencies became available. Every Lean source was compared byte for byte with the release. All 184 compiled. The audit covered 486 distinct named declarations and found only the standard axioms `propext`, `Classical.choice` and `Quot.sound`. The main result has no additional axioms, prime-supply hypothesis or external numerical assumption.

```text
'FareyProfile.Seed.seed_line' does not depend on any axioms
'FareyProfile.Seed.seed_cuts' does not depend on any axioms
'FareyProfile.Seed.arbitrary_blocks' depends on axioms: [propext, Classical.choice, Quot.sound]
'FareyProfile.Seed.minimal_sizes' depends on axioms: [propext, Classical.choice, Quot.sound]
'FareyProfile.Seed.strong_sizes' depends on axioms: [propext, Classical.choice, Quot.sound]
'FareyProfile.Seed.sign_sizes' depends on axioms: [propext, Classical.choice, Quot.sound]
```

## Independent search for a counterexample

Run `python3 -IB -S checks/GapAttack.py`. [The exact output](checks/GapAttack.txt) covers every nonempty subset of at most five of the 21 primes from 13 through 101. The script evaluates 27,895 endpoints with integer tent formulas. It separately verifies the two rational envelope bounds, shows what goes wrong if 19 is allowed to move, and tests lack of room for both scores.

The only inclusion-minimal positive endpoints in the sweep were 13, 17 and 19 paired with 23, 29 or 31. The 264 blocks with insufficient room for both scores already contained a smaller blocker. The finite sweep is a cross-check. The [formal proof](proof/GapFive.lean) covers unbounded primes and actual reversals. It does not infer a reversal from a negative endpoint alone.

## Construction checks and failed extensions

Run `python3 -IB -S checks/SwarmAttack.py` for a quick check using only the Python standard library. [The expected output](checks/SwarmAttack.txt) includes the ten-prime residual and the additional primes for a concrete example of size 20. It recomputes the min–max formulas with rational arithmetic and combines branches only where a single affine piece covers their full range.

* For sizes 6 through 10 it checks all five endpoints and all 40 one-prime deletions.
* For the ten-prime prefix it covers 1,024 shift choices in 59 terminal regions and verifies the deletion margins. It separately checks all 20 deletions in the size-20 example.
* The one-prime version of the upper-interval monotonicity argument fails for 23. The profile increases from 11.99 to 12.
* The [common-witness extension](proof/SeedCommon.lean) is false. The Lean proof also covers blocks of at least three distinct primes with a prime factor between 13 and 37.

This script is a cross-check. The arbitrary-size theorem is proved entirely in Lean. The specific twenty-prime list is an illustration checked by Python. The general existence theorem in Lean covers size twenty without specifying that list. The proof and code were AI-generated. The review by Claude was a mathematical critique of supplied material, without independent execution or human peer review.
