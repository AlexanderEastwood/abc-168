# Short-time mixing of modular continued fractions on Farey graphs

**Alexander Eastwood · Research preprint · 27 December 2026**

[Paper](Farey-walks.pdf) · [LaTeX](Farey-walks.tex) · [Prior work](PRIOR-WORK.md) · [Lean transcript](proof/verified.txt)

## The exact transition

**A fourth random digit can take a distribution from almost as far from uniform as possible to almost uniform.** For any sequence of odd moduli greater than two this happens if and only if both of the following hold.

1. The smallest prime divisor tends to infinity.
2. The sum of the reciprocals of the distinct prime divisors tends to infinity.

The first condition alone characterizes convergence at step four. The second alone allows multiples of 3, whose distance at step four is at least 1/108.

For a finite example, take the product of all 77,649 primes from 151 through 988,661. The modulus has 428,697 decimal digits. The [integer bounds](checks/challenge_transition.txt) give a total variation distance between 25.33% and 25.41% after three digits, and below 0.111% after four. This example tests the profile near a reciprocal sum of one. The limit from one to zero is a separate theorem.

[Read the main Lean statements](proof/Transition.lean) · [Check the prime obstruction](proof/FourNecessary.lean) · [Inspect the large finite cases](checks/challenge_transition.py)

## What changes

Choose each digit independently and uniformly modulo the same integer n. A state is a primitive pair of residues up to simultaneous sign. Changing signs separately for different primes changes the process. Repeating a deterministic sequence of digits need not produce uniform frequencies.

* For fixed n greater than two, every start reaches every sign class by at least two three-digit words. The resulting convergence guarantee includes even n.
* For odd levels with growing least prime factor, a more precise description is possible. At three steps two independent Poisson variables describe the effect of the two possible orientations. On suitable sequences the distance to uniform tends to one at three steps and to zero at four. Both the number of prime divisors and their exponents can vary.
* At level 15 the Euclidean tolerance 0.0045 is first met at six steps. Using the smallest-prime rate as an upper bound would certify five. The corrected spectral upper bound certifies seven. The exact return test decides the first time.

## What Lean verifies

The proof uses finite words, matrices with real entries and total variation defined as half the sum of absolute differences. The following files are useful starting points. Each depends on other modules in the same folder.

| Claim | Entry point | Scope |
| --- | --- | --- |
| Uniform digit words have the walk law | [Digits.lean](proof/Digits.lean), `probability_eq_walk` | Every length and starting frame for n greater than two. |
| All-level convergence | [Convergence.lean](proof/Convergence.lean), `three_lower`, `word_tv_bound`, `word_tv_tendsto` | The lower bound 2/n³ and a geometric bound in blocks of three. No spectral premise. |
| Corrected Euclidean and coordinate estimates | [Convergence.lean](proof/Convergence.lean), `rate_range`, `corrected_euclidean`, `corrected_coordinate`, `corrected_tolerance` | The rate is the maximum absolute eigenvalue of the centered transition matrix. It is strictly below one. The strict tolerance test is an equivalence. The prime-divisor evaluation in Theorem 5 has a paper proof. |
| Three-step profile in Theorem 2 | [Assembly.lean](proof/Assembly.lean), `FareyProfile.odd_farey_three` and `FareyProfile.odd_digit_three` | Unconditional for every odd n greater than two from the specified base. The expression `phi` in [Addition.lean](proof/Addition.lean) uses one minus expected overlap, equal to the mean positive deficit in (1). No squarefreeness or bound on the number of primes. |
| Fourth-step bounds | [FourBounds.lean](proof/FourBounds.lean), [FourEvent.lean](proof/FourEvent.lean), [FourProjection.lean](proof/FourProjection.lean) | Both product bounds and finite error for every odd level above two. [FourLaw.lean](proof/FourLaw.lean) identifies arithmetic counts with the actual graph row. |
| Limit and converse | [Transition.lean](proof/Transition.lean), [PoissonLimit.lean](proof/PoissonLimit.lean), [PoissonNecessary.lean](proof/PoissonNecessary.lean) | Theorem 1, both directions, for graph walks and for uniformly sampled words from any frame. Also the sharp fourth-step ratio in Theorem 2. |
| Existence and a failed weakening | [PoissonLimitExistence.lean](proof/PoissonLimitExistence.lean), [FourCounter.lean](proof/FourCounter.lean) | A sequence satisfying both growth conditions exists. A retained factor 3 can prevent mixing even for arbitrarily large reciprocal sums. |
| Two steps | [Two.lean](proof/Two.lean) | Support and unit calculations, bounds conditional on remaining masses supplied in Section 3. |
| Counterexamples | [Consequences.lean](proof/Consequences.lean), [Return.lean](proof/Return.lean) | Bad spectral rates at 15 and 21. At 15 every start violates the claimed coordinate bound at sixteen steps and the Euclidean bound at eight. Earlier failure times are checked by exact enumeration below. |

The finite equality criterion in Theorem 4 is proved in the paper and tested in Python. It is separate from the transition criterion in Theorem 1. Lean verification of the other statements does not establish priority. Automated review is separate from journal peer review.

## Reproduce

A clean rebuild uses Lean 4.35.0, Mathlib revision `56a005855ea17e0b0958f73ec801ae140b0a1679`, a POSIX shell and Python 3. The recorded run used Apple Silicon and Python 3.9.6. With Elan and Lake installed, work in a copy of this folder and run

```sh
cd proof
lake update
lake exe cache get
sh verify.sh
```

The first two Lake commands fetch the pinned dependencies and cached Mathlib build. If the same Mathlib revision is already built in another Lake project, use `MATHLIB_PROJECT=/absolute/path/to/project sh verify.sh` from the proof folder instead. The supplied transcript used this second approach. The script rebuilds the local modules in an empty temporary directory with warnings treated as errors. It checks the named axiom reports for use of only `propext`, `Classical.choice` and `Quot.sound`, records source hashes, and reruns the four Python checks against their expected text. It does not need any previously compiled local theorem file.

For a quick independent replay from the root of the supplement, the following requires only the Python standard library.

```sh
cd checks
for test in mixing profiles fourth_check challenge_transition
do
    python3 -IB -S "$test.py" | diff -u "$test.txt" -
done
```

* [mixing](checks/mixing.txt) tests every starting point and endpoint at levels 15 and 21 through times 14 and 30, respectively.
* [profiles](checks/profiles.txt) compares full adjacency propagation with arithmetic counts at every endpoint for 27 levels. It checks 32 levels in total with rational enclosures for the exponentials. At 45 the true three-step distance is 653/5400. Independently taking signs gives 47/400. The large example also falsifies the single-orientation substitute at the stated error tolerance.
* [fourth check](checks/fourth_check.txt) compares direct word enumeration through level 17 at odd levels, a separate recurrence through 201 at odd levels, and the fourth-step criterion at 110 levels. The lower bound is strict at 9 and 175.

* [Large examples](checks/challenge_transition.txt) use integer rounding bounds and two tables of mark counts. No full level is enumerated and no Poisson approximation enters these intervals.

To build the paper run `tectonic Farey-walks.tex` from the root of this folder. The included vector graphic suffices. To regenerate the illustration first run `python3 figure.py` with ReportLab installed. The supplied build used Tectonic 0.17.0 and ReportLab 4.4.10. Only the illustration uses floating-point sampling of the curves.

Verify the supplied files before rebuilding with `shasum -a 256 -c SHA256SUMS` from the root of this folder.

## Audit notes

The clean run covered 51 Lean modules and 134 selected axiom reports. The formal proof includes the existence of admissible sequences, the obstruction from any prime divisor and the limits in both directions. Formula (1) uses the joint Poisson distribution. The code in [Profile.lean](proof/Profile.lean) defines `flag i j` as the arithmetic mean of two powers of two. The two entire products are averaged under a single sign.

OpenAI Codex agents developed the arguments, formalization, tests and manuscript. Claude reviewed the mathematics and selected theorem statements with tools disabled. The executable checks were run separately. No claim of priority or journal peer review is made.
