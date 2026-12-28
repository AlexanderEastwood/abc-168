# What the literature establishes

[Research note](README.md) · [Proof guide](Proof.md)

**The prime-selection idea has a clear precedent.** This note classifies the possible sizes of minimal obstructions for a specified comparison of three-step total variation distances. Its exclusion of sizes three through five uses two bounds for a running maximum after fixing the small prime configuration. We did not locate this statement in the sources reviewed. The search does not establish priority.

## Prime products

Amato, Hasler, Melfi and Parton show how to extend a suitable deficient integer by a prescribed number of increasing primes so that abundance is reached only at the final step. For squarefree integers, deleting the largest prime leaves the largest surviving abundancy ratio among one-prime deletions. See [*Primitive abundant and weird numbers with many prime factors*, Theorem 3.3 and Corollary 3.5](https://arxiv.org/pdf/1802.07178#page=9).

The analogous step here uses $1+1/(q^2-2q-1)$ in place of $1+1/q$. The increments are summable. A prefix must get close enough to the threshold for large primes to bridge the gap. Simultaneously the sum of reciprocal primes must stay small enough to keep the shifted arguments on the same affine piece. We check all ten deletions from the prefix separately. An abundance inequality alone gives no ordering of these two walks.

The short-interval prime estimate is classical. Nagura's [*On The Interval Containing At Least One Prime Number* (1952)](https://www.jstage.jst.go.jp/article/pjab1945/28/4/28_4_177/_pdf#page=1) gives a stronger interval. We include a [Lean derivation](proof/Supply.lean) of the weaker bound needed here to keep the formal result independent of an assumed prime-gap theorem.

## Walks on finite graphs

* Nica studies the same determinant graph under the name Platonic graph. The spectral analysis accounts for a global sign when decomposing by prime powers. See [*Unimodular graphs and Eisenstein sums*, §1.3 and §8](https://arxiv.org/pdf/1505.05034#page=5).
* Stanier treats coverings of Farey maps and the connection between random walks, spectra and modular convergents. See [*Regular coverings and parallel products of Farey maps*, Theorem 1.2](https://arxiv.org/pdf/2104.03905#page=4) and [*Farey maps, spectra and integer continued fractions*, Chapter 6](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=107). A mixing estimate alone does not give the sign of a difference of two exact distances at step three.
* Benzaira, Short, van Son and Zabolotskii use coprime products of directed Farey graphs and path counting in [*Enumerating tame friezes over the integers modulo n*, Lemmas 2.1–2.2](https://arxiv.org/pdf/2410.23400#page=3). The comparison in this note uses the full endpoint law after opposite orientations are paired.
* Borda studies convergents of random real numbers for a fixed modulus in [*Equidistribution of continued fraction convergents*](https://arxiv.org/abs/2303.08504). Here the digit law is uniform on residues, the time is fixed, and the levels vary.

The targeted search covered Farey and Platonic graphs, finite-ring walks, modular continued fractions, product total variation, prime-product thresholds and primitive abundant numbers. Alternative formulations, unindexed work and unpublished results remain possible. There is no claim of a new prime interval theorem, a general mixing law or an enumeration of all individual larger blocks.
