# Spectra of Farey graphs at coprime products

This archive accompanies Alexander Eastwood, *When does the two-root product formula hold for Farey graphs?* The hypotheses are coprime integers $\ell,m>2$. The basic graph is the determinant-$\pm1$ graph of primitive pairs modulo one simultaneous sign. Equalities of spectra include algebraic multiplicity.

## Read the result

[Correction.lean](Correction.lean) proves the matrix formula, the spectral formula and its exact range of simplification. `FareyMoment.corrected_spectrum` adds the roots of the signed Kronecker product to the products of the two ordinary spectra. `FareyMoment.prescription_iff` proves that replacing the signed part by equally many copies of $\pm\sqrt{\ell m}$ is correct exactly when each factor is prime or four. The proposed count for each sign is one quarter of the full vertex count. The theorem also covers factors greater than two that are congruent to two modulo four, outside the printed hypothesis.

The comparison is with [Stanier, 2022, pp. 3, 5–6, 11 and 14](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=6). See also [Nica, Section 8](https://arxiv.org/pdf/1505.05034v2#page=18) on the parity decomposition for odd residue fields. Identifying the formal statement with the paper is a mathematical reading of the sources. No priority claim is made.

## Run a clean verification

Install Lean via elan, Python 3.9 or later, and Git. From this directory use

```sh
lake update
lake exe cache get
sh verify.sh
```

The toolchain and Mathlib commit are pinned. With an existing matching Mathlib installation, run `MATHLIB_PROJECT=/absolute/path/to/project sh verify.sh`. The script builds the proof files in a fresh directory in dependency order, treats warnings as errors, checks the axiom lists of the audited declarations, prints SHA-256 source fingerprints and compares the independent exact computations to the supplied text files. See [recorded verification](verified.txt). Only `propext`, `Classical.choice` and `Quot.sound` occur in the audited declarations.

## Proof map

| Files | Content |
|---|---|
| [Farey](Farey.lean), [FareyTrace](FareyTrace.lean), [Fourth](Fourth.lean), [Spectrum](Spectrum.lean) | Independent level-24 witness, primitive representatives, transitivity, fourth trace and spectral contradiction |
| [FareyCRT](FareyCRT.lean) | Full vertex equivalence with a pair of local vertices and a relative sign, including the edge rule |
| [Block](Block.lean), [Scalar](Scalar.lean) | Two-sheet conjugation, multiset product, scalar-square criterion for a real symmetric trace-zero matrix |
| [Signed](Signed.lean), [Row](Row.lean), [Criterion](Criterion.lean) | Skew determinant matrix, signed common-neighbor sum and the prime-or-four test |
| [TensorCriterion](TensorCriterion.lean), [Correction](Correction.lean) | Exact criterion, general product theorem, controls and explicit counterexamples |
| [Consequences](Consequences.lean) | Additional examples at 20 and 36. Explicit eigenvalues above the proposed nontrivial bound at 15 and 21, where the product rule succeeds. A 16-step return-probability witness at 15 |

The last module supplements the paper. It proves the existence of eigenvalues in the open intervals $(5,15)$ and $(7,21)$ respectively. It also proves that at some level-15 vertex the 16-step return probability exceeds the proposed coordinate bound above stationarity. See the [impact assessment](../impact/README.md) for an independent hand proof of the exact extrema, the Ramanujan list and other consequences.

## Independent integer checks

Run `python3 -IB -S poly24.py --include-45` for the full characteristic polynomial checks at levels 24, 15 and 45. The script constructs the original graph directly, checks a polynomial annihilator on every column and recovers the characteristic polynomial with power traces and Newton identities. The corrected blocks are constructed separately. [Recorded results](poly24.txt)

Run `python3 -IB -S moments.py` to reproduce the direct paired-row tests and the divisor-sum check over 887 unordered pairs satisfying the printed restrictions with factors greater than two and product at most 1,000. The latter is an arithmetic sweep, not 887 full matrix calculations. [Recorded results](moments.txt)

The polynomial factorizations, parameter sweep and the hand calculation in Section 4 are independent checks outside Lean. The general theorem and the level-24 trace contradiction have separate Lean proofs.
