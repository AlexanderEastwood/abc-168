# Verification and scope

[Research note](README.md) · [Proof guide](Proof.md) · [Related work](Prior.md)

## Run the checks

Keep this directory beside [farey-blocks](../farey-blocks/README.md) in the repository. The earlier package is the source library. Its 184 Lean files match [commit 1fb9cb8](https://github.com/AlexanderEastwood/abc-168/commit/1fb9cb883bee5d1ac7f59e30d671299549906f81). The [manifest](SHA256SUMS) pins those inputs under the virtual prefix `base/`, together with all 19 additional Lean sources, both source lists, the verification scripts and the deterministic rational replays.

From this directory with Python 3.10 or later, the fast checks require only the standard library.

```sh
python3 -IB -S checks/PairAttack.py
python3 -IB -S checks/Intervals.py
python3 -IB -S checks/Boundary.py
```

The full run needs Lean 4.35.0 and Mathlib [56a0058](https://github.com/leanprover-community/mathlib4/commit/56a005855ea17e0b0958f73ec801ae140b0a1679). With a prepared checkout using those versions, set `MATHLIB_PROJECT` to the absolute path to its Lake project. Alternatively, prepare the included [companion project](../farey-blocks/proof/lakefile.toml) once.

```sh
(cd ../farey-blocks/proof && lake update && lake exe cache get)
JOBS=4 sh verify.sh
```

If the companion directory has a different name, set `FAREY_BASE` to its absolute path. The script verifies input digests and checks the PairAttack and Intervals outputs against their transcripts. It then stages the combined source closure and compiles into a fresh temporary directory, using warnings as errors and auditing printed axioms. Only the external Mathlib environment needs to have been built in advance.

## What passed

* **203 Lean source files** with **534 distinct axiom reports**, including 48 in the new modules. The audit permits only `propext`, `Classical.choice` and `Quot.sound`. The finite certificates use kernel reduction. The audit also requires reports for the principal results.
* [PairAttack](checks/PairAttack.py) expands the signed tents using rational arithmetic. It checks 63, 126 and 246 affine intervals for the three examples, with an extra split at 11.3. It checks all 6, 14 and 30 nonempty proper subsets respectively, and one admissible target for each full block. [Output](checks/PairAttack.txt)
* [Intervals](checks/Intervals.py) independently evaluates the bounds on all eight closed intervals used in Lean. In the five-prime case the weakest lower bound exceeds $1.32\cdot10^{-12}$. Merging the last two intervals loses the certificate. It also checks the root construction on the first five prefixes above each of 127, 131, 257 and 1009. [Output](checks/Intervals.txt)
* [Boundary](checks/Boundary.py) is a separate stress test at $n=\lfloor q/20\rfloor$ for 16 primes from 127 to 5003. It uses the first $n$ primes above each $q$, checks the sign over the entire shifted range via the base knots, and also expands the full sum through size 10. [Output](checks/Boundary.txt)

The numerical checks concern the real profiles. The Lean proof supplies the link to actual graph distances and the quantifiers over unbounded primes. No exhaustive simulation on the large graphs is involved.

## Attempts to break the argument

| Test | Outcome |
|---|---|
| Use just the endpoint at 12 | Fails at $(11,13)$ with 17. The endpoint is positive while a reversal exists. [Formal counterexample](proof/PairEndpoint.lean) |
| Use 11.99 as the target for every proper divisor | The starting sign is already wrong for 23 alone. |
| Remove a prime or pass to any smaller nonempty subset | Every proper subset permits a reversal for each cutoff. The auxiliary start can change. |
| Restrict the scan to a finite prime list | The [proof for one and two primes](proof/PairSmall.lean) and the [large-pair proof](proof/PairFamily.lean) cover unbounded prime choices. |
| Treat existence of a blocker as proof of a strict example | The [ordinary existence proof](proof/PairExistence.lean) allows an empty score window for the multiplier. The three [explicit examples](proof/PairExamples.lean) separately prove strictness and existence of a start. |

## Review

Codex and three agents developed the proof and checks. Claude reviewed the mathematics and selected source excerpts twice without running the build. Its first review questioned whether the last interval was narrow enough and asked for explicit prime, window and nonvacuity checks. A second review considered the exact interval bounds, the completed subset argument and the growing lower bound. It found no refutation and recommended keeping the ordinary existence claim separate from strict examples. This is AI review. No independent human peer review or priority determination has taken place.

