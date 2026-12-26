# Exact linear compression of periodic Radon energies at every odd prime power

**On a 343 × 343 periodic grid at lag seven, 7,560 of 8,232 distinct scores suffice. On a 625 × 625 grid at lag one, 156,996 of 187,500 suffice.** We give the minimum for this family at every odd prime power, specify which scores to keep and recover the rest using only addition and subtraction.

[Lean statements](Main.lean) · [Proof](proof.md) · [Working decoder](decoder.py) · [Prior art](prior-art.md) · [Verification log](verified.txt) · [Replay](#replay)

## What is measured?

Pick an odd prime $p$, integers $r\ge 0$, $s\ge 1$, and a square of side $N=p^{r+s}$. Coordinates wrap around modulo $N$. Fix one lag $h=c p^r$ with $c$ a unit modulo $N$. This covers each nonzero lag separately. A primitive normal $v$ has at least one coordinate indivisible by $p$.

For each such normal, sum image intensities $I(z)$ in bins indexed by $v\cdot z$. Measure how much these sums change over $h$ bins.

$$
P_v(t)=\sum_{v\cdot z=t} I(z),\qquad
E_v(I)=\sum_{t\bmod N}(P_v(t+h)-P_v(t))^2.
$$

A score is a function of the image. Distinct scores can give the same number on a particular image. For example, a uniform image gives zero throughout.

## The theorem

With $q=p^{s-1}$ there are $F$ distinct scores. Exactly $M$ independent linear identities remain after merging duplicates.

$$
F=\frac{p^r(p^2-1)q^2}{2},\qquad
M=\frac{p^r(q-1)((p-1)(q-1)-4)}{2}.
$$

The **minimum is $R=F-M$**. We exhibit a choice of $R$ raw scores that works. No choice of fewer real features, even nonlinear features, works if every output must be a fixed linear combination of those features for every image. Even restricting the input to zero-one images leaves the minimum unchanged.

| Side | Lag | Distinct scores $F$ | Omitted $M$ | Required $R$ |
|---:|---:|---:|---:|---:|
| 9 | 1 | 36 | 0 | 36 |
| 25 | 1 | 300 | 24 | 276 |
| 81 | 3 | 972 | 144 | 828 |
| 343 | 7 | 8,232 | 672 | 7,560 |
| 625 | 5 | 37,500 | 5,520 | 31,980 |
| 625 | 1 | 187,500 | 30,504 | 156,996 |

There are **no further savings** exactly when $s=1$ or when $p=3$ and $s=2$. In all cases the fraction $M/F$ is strictly below $1/(p+1)$ and tends to that value as $s$ grows for fixed $p$. At $p=7$ it can approach 12.5%. This fraction excludes the initial removal of duplicate functions.

This theorem concerns exact measurement recovery. It gives no guarantee about bytes, runtime, image recovery or accuracy on a restricted dataset. A nonlinear decoder can beat a count of real coordinates. For instance one unrestricted integer can store every bit of a binary image.

## How to reconstruct the missing scores

Normalize a unit coordinate of $v$ to one, preferring the first coordinate. Scaling the normal permutes bins and changes the effective lag. Up to sign, the resulting lags are $p^r(b+pj)$ for $1\le b\le(p-1)/2$ and $0\le j<q$. In the two charts the normalized directions are

$$
(1,a+p^{r+1}\ell)\quad(0\le a<p^{r+1}),\qquad
(pa+p^{r+1}\ell,1)\quad(0\le a<p^r),
$$

where $0\le\ell<q$. Work separately for each chart and base $a$.

1. **Store every score at lift $\ell=0$.** For $\ell>0$, choose the largest power $d$ of $p$ with $d\le\ell$. The earlier lift is $t=\ell\bmod d$.
2. **Group lags by $(b,j\bmod d)$.** Keep the entire reference group $(1,0)$. In every other group omit just the entry with $j<d$.
3. **Decode in increasing order of $\ell$.** Write $S_\ell(g)$ for the sum in group $g$ at lift $\ell$. For every group, $S_\ell(g)-S_t(g)$ equals the change in the reference sum. Add this change to the earlier group sum and subtract the other entries of the current group. The remainder is the missing score.

The choice of earlier lift matters. At side 81 with lag 3 and two lit pixels at $(0,0)$ and $(3,1)$, lift 4 uses lift 1. Substituting lift 0 reconstructs 8 where the correct score is 4. The [decoder test](decoder.py) reproduces this failure. The [343 special case](../README.md) omits the last member of each selected class instead of the first. Either convention works there.

## What survived attempts to disprove it?

- [All-grid tests](stress.txt) checked 40 lags across seven small grids. [Eleven additional cases](stress.py) used a representative block and the proved block count.
- A [separate whole-grid certificate](whole.md) at side 81, lag 3 used all 6,561 displacement columns. It recovered rank 828 from exact upper and lower bounds.
- The [decoder transcript](decoder.txt) covers 10 parameter choices, each on a sparse binary image and a weighted image. The implementation recovered all 92,112 omitted values among 554,072 scores. The executable tests complement the general Lean proof. The Python implementation itself has no formal verification.
- Allowing nonprimitive normals at side 27, lag 3 raises the measured rank from 108 to 148. Extending the formula by naively substituting the composite base 15 predicts 112 instead of the observed 96. The even-prime extrapolation also fails.

## Replay

With Elan and Python 3.9+ available, run in this directory.

~~~sh
lake update
lake exe cache get
sh verify.sh
~~~

Alternatively set `MATHLIB_PROJECT` to an existing project with the same [Mathlib revision](lakefile.toml) and Lean 4.35.0 before running `sh verify.sh`. The script compiles in a fresh directory, treats warnings as errors, checks the reported axioms and compares all three test transcripts. [Recorded run](verified.txt)

[Main.lean](Main.lean) collects the claims. [General.lean](General.lean) proves the sharp minimum for the original measurements. [Recursive.lean](Recursive.lean) proves generation over the integers. [KeepCount.lean](KeepCount.lean) counts the retained scores. [Readout.lean](Readout.lean) tests all dependencies and selects the minimum-norm coefficients for each linear combination on the **distinct, normalized scores**. [Transport.lean](Transport.lean) identifies exactly which original scores to store at every allowed lag.

## Priority

The rank can also be deduced from earlier graph spectra after two reductions. The explicit choice of a smallest subset and its recursive integer decoder deserve separate comparison. We found no earlier statement of this particular rule in the material checked. [Literature and limitations](prior-art.md)

This is AI-assisted research with reproducible formal proofs. We make no claim of historical priority or independent peer review.
