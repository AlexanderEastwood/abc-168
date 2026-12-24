# How many preparations does it take to read a quantum label?

In [the two-control example](qproj.md#4-three-slots-with-two-overlapping-requests), a 256-dimensional memory holds one of 512 known pure states with equal probabilities. What if we try to identify the label?

* With one preparation the best guess succeeds half the time.
* With two preparations the best guess succeeds about **99.78%** of the time. Yet no measurement can ever name even one label without some risk of error.
* With three preparations we can name the label whenever the test succeeds and declare other outcomes inconclusive. The best such test succeeds with probability $342/343$.

Use **the same label** for all preparations. We allow independent preparation of that state and a joint measurement on the resulting systems. The goal is to identify the selected directions. The test assumes the encoder, known pure states and a uniform prior. It requires no operation that copies unknown quantum states.

## 1. Two operational scores

Use the [projected encoding](qproj.md#3-selecting-the-joint-spaces) with $k$ selected types. Let $N=8^k$. For $`h\ge1`$ let $V$ have columns $`\phi_q=\psi_q^{\otimes h}`$, and let $`G_h=V^*V`$. The optimal probabilities are
```math
 P_{\rm guess}=\left(\frac{\mathrm{tr}\sqrt{G_h}}N\right)^2,\qquad
 P_{\rm conclusive}=\lambda_{\min}(G_h).
```
The first permits errors. The second forbids errors but permits inconclusive answers. For the underlying methods see [Eldar and Forney on the square-root measurement](https://arxiv.org/abs/quant-ph/0005132) and [Eldar on unambiguous discrimination](https://arxiv.org/abs/quant-ph/0206093).

Here the localized updates act transitively on all direction tuples. Their memory operators permute the states up to phases. This follows from independent localized operations on the selected types in [the overlap proof](overlap.md#2-independent-localized-operations-in-the-infinite-group). The same symmetry holds for $h$ copies, so $`\sqrt{G_h}`$ has constant diagonal $`a=\mathrm{tr}(\sqrt{G_h})/N`$.

**Guessing.** Work on the span of the columns and put $`B=(VV^*)^{1/2}`$. The vectors $`B^{-1}\phi_q`$ define a measurement since their outer products sum to the identity. Each success amplitude is $a$ because $`V^*B^{-1}V=\sqrt{G_h}`$ by singular value decomposition. For any other measurement with positive effects $`E_q`$ summing to identity, Cauchy–Schwarz gives $`\phi_q\phi_q^*\le aB`$. Thus the mean success is at most $`a\,\mathrm{tr}(B)/N=a^2`$.

**Conclusive answers.** Averaging an error-free test over the finite transitive permutation action, with a corresponding unitary for each permutation, makes the success probability the same $p$ for each label. This leaves its mean unchanged. The conclusive effects obey $`V^* E_q V=p\,e_q e_q^*`$ since a positive effect giving probability zero annihilates the corresponding vector. Summing gives $`pI\le G_h`$. For independent columns one attains the largest permitted $p$ by taking the effects to be $p$ times the outer products of the columns of $`V G_h^{-1}`$. Their sum is bounded by identity by singular value decomposition. Add the remaining effect for inconclusive outcomes. If $`G_h`$ is singular, the uniform upper bound is zero and no label can have positive success under an error-free test, since that would give a positive mean.

## 2. All control patterns

Let $R$ be the binary row space for the selected columns, and $C$ its orthogonal complement. Put $`Z=iC_0/\sqrt7`$ for the [one-direction Hermitian involution](qproj.md#2-two-four-dimensional-spaces-inside-one-register), with $`C_0`$ denoting the real determinant-character matrix. Write $`Z_c`$ for the tensor product with $Z$ in every slot of the support of $c$ and identity in the other slots. Then
```math
 G_1=\sum_{c\in C} Z_c.
```
Indeed the joint projector is the average of these operators by binary character orthogonality. The normalization of the projected states cancels the averaging factor.

The summands have disjoint entry supports. For a pair of labels only the word marking the differing coordinates can contribute, since $Z$ has zero diagonal and the identity has no off-diagonal entries. Taking entrywise powers therefore gives the spectrum explicitly. Put $`z=(-1/7)^{\lfloor h/2\rfloor}`$. For odd $h$ the entrywise power of $Z$ is $z Z$. For even $h$ it is $z$ times the matrix with ones off the diagonal and zeros on the diagonal.

For every tuple of local eigenvalues $`d_i`$ in the following table, use the product of their multiplicities.

| $h$ | Local eigenvalues | Multiplicities |
|---|---|---|
| Odd | $+1,-1$ | $4,4$ |
| Even | $7,-1$ | $1,7$ |

The associated eigenvalue of $`G_h`$ is
```math
 \sum_{c\in C}\prod_{i:c_i=1}z d_i
 =\frac1{|R|}\sum_{y\in R}\prod_{i=1}^k (1+(-1)^{y_i}z d_i).
```
Expanding the product and using character orthogonality proves the equality. Consequently the minimum number of identical preparations for **any positive error-free success** is

1. One if $R$ is the entire binary space. Only then are the original labels linearly independent.
2. Two otherwise if the all-ones word belongs to $R$. At $h=2$ every factor is nonnegative and the all-ones term is strictly positive. If this word is absent, the tuple with every $`d_i=7`$ gives zero.
3. Three in all remaining cases. For $`h\ge3`$ every factor is strictly positive.

This classifies the particular projected encodings. Other ways of preparing the labels may have different readout properties.

## 3. The three-slot experiment

Here $`C=\{000,111\}`$. For odd $h$ the two eigenvalues are $`1\pm343^{-(h-1)/2}`$ with equal multiplicity. For even $h$ they are
```math
 1+(-1)^{h/2}343^{-h/2}(-1)^j7^{3-j},
 \qquad\text{with multiplicity }\binom3j7^j,\quad j=0,1,2,3 .
```
In particular $`G_2`$ has rank 511. Its one missing dimension prevents every conclusive identification. The smallest eigenvalue of $`G_3`$ is $342/343$. The conclusive probability can stay unchanged for an extra preparation. At both $4t+1$ and $4t+2$ copies it is $1-343^{-2t}$ for every integer $`t\ge0`$. No finite number of preparations gives perfect deterministic identification because some original inner products are nonzero and remain so under every finite power.

Run **python3 -I -B metric/check_decode.py** for [checks](check_decode.py) and the [two success probabilities](decode_results.txt).
