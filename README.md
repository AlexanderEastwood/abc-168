# ABC-168

**Can a physical principle select 168 arithmetic states?** Two measurement models select the same record without assuming a particle symmetry. They impose different experimental goals. The three arithmetic moves alone leave the choice open.

This is an exploratory, AI-assisted research note with reproducible checks. The 168-state candidate was known before these tests were designed. The results are conditional mathematical statements. They carry no claim of experimental confirmation, peer review or priority.

## The experiment in one picture

Imagine a dial with seven positions. A hidden setting controls how far the pointer jumps when a detector taps it. The sign of the jump is random. Starting from zero, a single tap reveals the setting because the three possible pairs of landing points never overlap.

![The three possible walks on a seven-position dial. Starting from zero the possible outputs are one or six, two or five, and three or four.](probes/cycles.svg)

The dial represents seven nearby directions. The hidden setting is the scale of a triangle as recorded by modular arithmetic. There are eight coarse directions, each with seven finer positions and three scale settings. That gives **168 states**. This tap is an extra interaction. A fixed sequence of A, B and C moves by itself reveals no hidden scale through a direction change.

## The main results

| Question | Result | What must be assumed |
|---|---|---|
| [Which record best separates response rates?](response/README.md) | The unique winner among all eligible odd prime-power refinements is the triple modulo 7 and direction modulo 49. | Equal attempt rates, a branch-covariant local probe, and the worst separation over resolved angular modes and scale pairs. |
| [Which one-step probe gives the most information per mode?](probes/README.md) | The same record uniquely maximizes bits per state, up to redundant parity. This comparison includes composite moduli. | Every distinguishable state costs one unit. If storage costs bits, a 660-state competitor beats 168. |
| [Which waves have zero quadratic invariant?](dynamics/README.md) | At seven the 24 coarse modes and 144 additional null modes span precisely the mixed record. | Invisible increments act through commuting phases. The same construction works at other odd primes. |
| [Can a surface energy pick the record?](surface/README.md) | Yes under one completion. Another gives 60. Removing a topological constant gives 108 without changing the local equations. | An internal surface, metric energy and a rule comparing different topologies. |
| [Does the detector keep the candidate symmetry?](symmetry/README.md) | A fixed scale-revealing probe cannot commute with the full threefold rotation group. Averaging can restore it and erases the information. | Complex amplitudes and the definition of symmetry as a unitary commuting with the specified operators. |

### A quantitative prediction and its limit

At equal attempt rates the optimized model predicts three dimensionless rates near **0.47716, 1.16667 and 1.85618** for its first angular mode. The closest spacing is about 0.68951. All primes at least 11 have a spacing bound of 0.5 in the same test. At 7 the next direction level, 343, has bound 0.34476. The proof covers arbitrary finite depths. The corresponding observable is a finite analogue of a Fourier displacement measurement, as used in [surface diffusion](https://pubs.rsc.org/en/content/articlehtml/2026/cp/d5cp04053a). These numbers apply to the specified detector. They are not measured particle properties.

For the simplest tap in the picture, the spacing is already about 0.67845. A small mixture of two tap lengths raises the worst separation to the optimum. Measuring a full jump histogram, measuring a single Fourier mode, and averaging all frequencies are three different experiments.

## What the matrices provide

The [arithmetic note](arithmetic/README.md) starts with the classical Berggren matrices at the primitive triangle (3, 4, 5). It proves the earliest partial return at seven and classifies every branch-compatible refinement retaining the base triple at one odd prime. The same note gives a counterexample to unique selection by equilibrium alone.

On complex amplitudes the three moves admit a commuting group with repeated factors of sizes two and three. A fixed optimal readout splits the three equivalent fine components, reducing the dimension of the commuting algebra from 15 to 9. Treating the readout as an external measurement is physically different from making it an ever-present interaction. No argument here supplies a local gauge principle, observed matter content or gravitational dynamics.

A useful next test would be an independently specified physical system with the same branch symmetries. Its admissible noises, measured modes and costs should be fixed before looking at the preferred state count. Without that independent step, the optimization explains how to build a sensor.

## Reproduce

Use Python 3.10 or later with the standard library. Run from the repository root without optimization.

```sh
python3 verify.py
```

The runner executes each study, compares its output with the committed results and checks that the diagram matches its generator. Integer and rational checks cover the actions, partitions, covariance, commutant dimensions, and surface counts. Numerical response checks complement the analytic proof. No network, account or external data are needed.

For an independent worksheet in Maxima, start in the repository root and run

```maxima
batchload("arithmetic/ABC_Seven.mac")$
```

This worksheet covers the initial returns, the two frames, and the three record sizes. The Python checks cover the additional physical models.

## Background

- [Quadratic forms and their Berggren trees](https://www.sciencedirect.com/science/article/pii/S0022314X1730344X) gives the original matrix convention.
- [Zywina, Example 1.5](https://pi.math.cornell.edu/~zywina/papers/AtkinLehner/AtkinLehner.pdf#page=5) studies the related level 49 and 7 modular curve. Its 168 automorphisms and this 168-element record are distinct actions.
- [Nevins on branching rules](https://doi.org/10.4153/CJM-2005-026-1) provides context for the repeated representation layers.
- [Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md) motivated the question of what arithmetic information to retain. Neither optimization criterion is taken from that framework.
