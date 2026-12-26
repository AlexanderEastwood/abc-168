# What Lean verifies about the three branches

The [table decomposition proofs](tables/README.md) extend the classification below. They give the minimum number of labels for two records at any odd prime power and show why two members suffice in every finite family of at least two compatible records.

[PrimeABC.lean](PrimeABC.lean) uses the Lean standard library. The following command type-checks every proof from source.

```sh
lean +leanprover/lean4:v4.37.0 PrimeABC.lean
```

The final declarations print their axiom dependencies. In the tested build each reported only `propext`, `Classical.choice` and `Quot.sound`. No search through a finite collection of primes is used in the general proof.

## Main statement

Start at $(3,4,5)$, apply any finite word in the [three triangle matrices](README.md), and keep the triple modulo $p^{k+1}$ for an odd prime $p$. Label these visited triples any way you like. Require two properties.

1. Equal labels must specify the same triple modulo $p$.
2. Applying any one branch to equally labelled inputs must leave their new labels equal.

Then the labels, up to renaming, keep the triple modulo $p^{s+1}$ and the direction of its generating pair modulo $p^{d+1}$ for unique extra-digit counts $0\le s\le d\le k$. The number of labels attained is

```math
\left\lfloor\frac{p}{2}\right\rfloor p^s\left(p^{d+1}+p^d\right).
```

At modulus $49$, the only possible counts are $24$, $168$ and $1{,}176$. All three occur. The assumptions leave the choice open.

## Where to inspect the proof

| Lean declaration | Meaning |
|---|---|
| `A₃`, `B₃`, `C₃`, `Visit` | Original matrices, seed and positive words, including the empty word |
| `reach_iff`, `reachableTriples` | The pair coordinates run through exactly the primitive pairs and map onto precisely the visited triples |
| `Compatible` | The two requirements, imposed only on visited triples |
| `FLine`, `Reads` | Label agreement stated using the three triangle coordinates and divisibility of the pair determinant |
| `iffABC`, `allDepths` | Classification in both directions, including a construction at every allowed resolution |
| `orderABC` | A readout refines another exactly when both of its resolutions are at least as precise |
| `gridCount`, `countABC` | A finite indexing of every attained label exactly once |
| `completeABC` | Classification, uniqueness and count together |
| `counts49`, `only49` | Explicit constructions and exhaustive trichotomy for modulus 49 |

Here $n=p^{k+1}$, $t$ is an inverse of two in $\mathbb Z/n$, and `Prime` means $p>1$ plus Euclid's lemma. The one-based depths in `Reads` are the paper's actual resolutions. The zero-based arguments of `labelCount` count digits beyond the first. The formalization covers one odd prime at a time. It makes no statement about physical dimensions or dynamics.
