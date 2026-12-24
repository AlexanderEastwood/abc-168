# What if the wires are quantum pairs?

The [ATG construction](cost.md#3-reaching-the-rate-with-three-wires) uses maps that can delete basis vectors. What happens if the stations are physical quantum systems and a deleted outcome counts as a failed trial?

## Model and answer

Give each pair of stations an independent bipartite quantum source. Allow local operations and prearranged classical randomness. The stations send no messages during preparation. After each has fixed its quantum output and local flag, an observer may select runs by the flags. The outputs cannot be corrected by exchanging the flags. We add a requirement to the sign task by making the target a coherent common label
```math
 |G_Q\rangle=Q^{-1/2}\sum_{j=1}^Q |j,j,j\rangle .
```
Local A, B and C permutations can be applied or undone freely. Let $p$ be the chance of acceptance and $F$ the overlap $`\langle G_Q|\rho_{\rm accepted}|G_Q\rangle`$ on accepted trials. Set $pF=0$ if there are none. Then
```math
 \boxed{p F\le Q^{-1/2}.}
```
For the independently controlled spinor labels $Q=8^n$ and perfect accepted outputs, this is $`p\le 2^{-3n/2}`$. At ten records the chance is at most one in 32,768. The number is a ceiling. The filters below achieve the same leading exponent while using the optimal asymptotic wire length for exact label extraction. Even unlimited pair dimensions cannot improve that exponent.

This concerns a coherent quantum state. Classical labels can be agreed in advance with shared randomness. The [classical communication test](messages.md) covers corrections based on messages.

## Upper bound

Use the [quantum Finner inequality of Renou and collaborators, Theorem 2](https://arxiv.org/pdf/1901.08287#page=3). For related sharp bounds and constructions for the unconditioned overlap see [Zhou and collaborators](https://www.nature.com/articles/s42005-025-02435-0). We spell out how the bound enters a test with flags.

First hold all shared classical randomness fixed. The pair sources must be independent conditional on that seed. Averaging over the seed before applying the inequality could introduce correlations. Ignore the flags and call the resulting state $`\sigma`$. If each output is measured in the label basis, the probability $`P_j`$ of $(j,j,j)$ is at most $`\sqrt{a_j b_j c_j}`$ for the three marginal probabilities of $j$. Positivity bounds the magnitude of each corresponding matrix element by $`\sqrt{P_iP_j}`$. Thus
```math
 \langle G_Q|\sigma|G_Q\rangle
 \le Q^{-1}\left(\sum_j\sqrt{P_j}\right)^2
 \le Q^{-1}\left(\sum_j(a_jb_jc_j)^{1/4}\right)^2
 \le Q^{-1/2}.
```
The last inequality is Hölder with a fourth factor of ones. Average over classical randomness. The result is still an upper bound on $p F$, since the rejected contribution is positive semidefinite. No independence of the flags is needed.

## Matching the exponent

Use three maximally entangled pairs, one on each edge, each of local dimension $M=3L$ from the [integer extraction](cost.md#3-reaching-the-rate-with-three-wires). The incoming state is a sum of $M^3$ orthogonal terms of equal amplitude $M^{-3/2}$. At each station the marked pairs of indices map one-to-one onto the common labels. The success map is therefore a partial isometry. It can be completed to a local quantum instrument with a failure flag by testing the complementary subspace. Accept when all three flags indicate success.

The progression argument leaves exactly $Q$ equal-amplitude terms with matching labels. Thus
```math
 F=1,\qquad p=Q/M^3,\qquad
 -\log_2 p=\tfrac12\log_2 Q+O(\sqrt{\log_2 Q}).
```
For an arbitrary $`Q\ge2`$ use the construction for $`\lceil(\log_2 Q)/3\rceil`$ records and keep just $Q$ marked triples. The wire dimensions still satisfy $`\log_2 M=\tfrac12\log_2 Q+O(\sqrt{\log_2 Q})`$. This proves the optimal success exponent. The overhead can be large at small sizes.

For [joint controls](overlap.md), substitute $Q=8^k$ for the minimal deterministic sign summary. A synchronized pair with $k=0$ needs no entangled label for this sign. A classically stored summary is a different task throughout.

Run **python3 -I -B metric/check_filter.py** for [finite tests](check_filter.py) and [output](filter_results.txt).
