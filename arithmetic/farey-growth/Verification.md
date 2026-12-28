# How to check the result

[Main theorem](proof/Growth.lean) · [Small-prime counterexample](proof/SmallCounter.lean) · [Complete build record](checks/Build.txt) · [Manifest](SHA256SUMS)

## Reproduce

Run the following from the farey-growth directory. The quick checks use only the Python standard library.

```sh
python3 -IB -S checks/GrowthAttack.py
python3 -IB -S checks/BoundaryAttack.py
```

The complete proof uses Lean 4.35.0 and Mathlib [56a0058](https://github.com/leanprover-community/mathlib4/commit/56a005855ea17e0b0958f73ec801ae140b0a1679). Keep [farey-blocks](../farey-blocks/README.md), [farey-pairs](../farey-pairs/README.md) and this directory side by side. Python 3.9 or later suffices. With the Lean toolchain available, run

```sh
(cd env && lake exe cache get)
JOBS=4 sh verify.sh
```

For an already prepared Mathlib environment, set `MATHLIB_PROJECT` to its absolute project directory and skip the first command. The [Lake project](env/lakefile.toml) and [manifest](env/lake-manifest.json) pin the external dependencies. The three proof directories share flat imports. [verify.py](verify.py) stages them together using the three source lists and [build.py](../farey-blocks/proof/build.py). The verifier checks every listed digest, reproduces both numerical outputs, stages all source files, and rebuilds the combined import graph in a fresh directory with warnings treated as errors. It audits all requested axiom reports. The manifest uses `base/` for farey-blocks and `pairs/` for farey-pairs. Its archived Build.txt is a record of one run. A rebuild can differ in compilation order or platform.

## What passed

The clean build ran in three stages in one initially empty directory. The [184 original modules](../farey-blocks/proof/order.txt) and [19 pair modules](../farey-pairs/proof/order.txt) matched the sources at [89aa6e6](https://github.com/AlexanderEastwood/abc-168/commit/89aa6e6a2faeb73dab99bfa286af20d0a54abaa9). We compiled [nine new modules](proof/order.txt) against that build. All 212 sources matched the files in the build directory. All 558 distinct requested declarations, including 24 in the new files, passed the audit. The 559 reports include two requests for `FareyProfile.fourCRT`. Only `propext`, `Classical.choice` and `Quot.sound` were permitted. The [build record](checks/Build.txt) collects the successful module list and axiom output.

## Attempts to falsify the claim

* **At the feasibility boundary.** [BoundaryAttack](checks/BoundaryAttack.py) constructs eight products of 62 to 135 primes. For $q=149$, the density exceeds $19/24$ by about $1.42\cdot10^{-12}$. Dividing each recursion by the sum of its two weights makes the shift probability $1/(r-2)$. The test bounds every positive contribution together by a moment of order $5q$ and exhibits one negative path of greater magnitude. It also checks the initial sign. All decisions use rational arithmetic or outward rounding. Decimal conversions are for the [report](checks/BoundaryAttack.txt) only.
* **Small primes.** [GrowthAttack](checks/GrowthAttack.py) expands and sweeps every affine interval of the profile from 0 to 12. The three full products at $q=13,17,19$ have density above the cutoff, zero profile through 9.5 and positive profile thereafter. The 22 proper nonempty subproducts pass strict reversal tests. The [transfer lemmas](../farey-pairs/proof/PairTransfer.lean) give the interpretation for actual walks. [Lean separately proves](proof/SmallCounter.lean) that the full product at $q=13$ is a nonvacuous blocker. The remaining small-prime certificates are numerical.
* **Size alone.** GrowthAttack uses 120-bit outward bounds and rejects ambiguous comparisons. At $q=127$ the first 61 primes above 127 close the window. BoundaryAttack constructs a larger product that still admits a reversal. [Crossing table](checks/GrowthAttack.txt)
* **Endpoint tests.** The profile at 12 alone cannot decide whether a reversal exists. [A formal example](../farey-pairs/proof/PairEndpoint.lean) has positive endpoint and admits a reversal at an interior target.
* **Alternative proof.** The [prefix argument](Independent.md) groups paths by their first crossing and uses a factorial tail bound. Its numerical constants are checked by GrowthAttack. This second argument and the [sharp prime-product asymptotic](Prior.md) are outside the Lean proof.

## Review

Codex and three agents developed the mathematics, source and exposition. An adversarial check found that clipping a tent to integer zero in an early boundary script could introduce floating-point division. With rational zero and type checks, all eight cases passed with unchanged printed results. Claude reviewed the mathematical argument and selected source files with tools disabled. The first review flagged the superseded growth question in the earlier note and requested a clearer separation of reversal from window exhaustion. We revised the statements and added the build record. A second review examined the revised note, main dependencies, counterexample and build output. Claude found no substantive mathematical objection and recommended tightening the title and documenting the dependency versions and duplicated axiom report. We made those edits. This is AI review. No independent human peer review has taken place.
