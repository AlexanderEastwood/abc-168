# When does the two-root product formula hold for Farey graphs?

**Alexander Eastwood · Research draft · 26 December 2026**

[Paper (PDF)](Farey-products.pdf) · [LaTeX source](Farey-products.tex) · [Full Lean proof](proof/README.md) · [Verification log](proof/verified.txt) · [Impact on other results](impact/README.md)

**[Follow-up on random walks and modular continued fractions](../farey-walks/README.md)** · [Transition theorem in Lean](../farey-walks/proof/Transition.lean)

For coprime integers $\ell,m>2$, the shortcut that adds equal numbers of the two roots $\pm\sqrt{\ell m}$ works **if and only if each factor is an odd prime or 4**. The first failure within the printed restrictions and this range is $24=8\cdot3$. The graph has 534,528 closed walks of length four, counting all starting vertices. The shortcut gives 506,880.

## What gets lost?

The vertices at level $n$ are primitive pairs modulo $n$ up to simultaneous negation. The edge test is determinant $+1$ or $-1$. Reducing a vertex to the two factors and then forgetting each local sign separately loses one bit. That bit says whether the two local signs agree. Its contribution to the spectrum varies with the arithmetic of the factors.

Let $A_n$ be the ordinary adjacency matrix. Choose one representative per vertex and let $S_n$ put $+1$ on determinant $1$, $-1$ on determinant $-1$, and zero elsewhere. For $N=\ell m$, the corrected multiset identity is

$$
\mathrm{Spec}(A_N)
=\bigl(\mathrm{Spec}(A_\ell)\cdot\mathrm{Spec}(A_m)\bigr)
\uplus\mathrm{Spec}(S_\ell\otimes S_m).
$$

The dot forms every pairwise product and $\uplus$ adds multiplicities, including overlaps. Flipping representatives only conjugates the signed matrix by diagonal signs. The last term simplifies to $|V_N|/4$ copies of **each** of $\pm\sqrt N$ exactly in the cases above.

[Stanier’s Theorem 1.4(ii)](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=6) excludes factors congruent to 2 modulo 4. The corrected formula covers all coprime factors greater than two. The special product with a factor 2 is a separate case. [Nica, §8](https://arxiv.org/pdf/1505.05034v2#page=18) already gives the parity decomposition in the odd setting. No claim of priority or official erratum is made here.

## What has been checked?

- [Correction.lean](proof/Correction.lean) proves the characteristic-polynomial factorization, the spectrum and the exact criterion. [Spectrum.lean](proof/Spectrum.lean) gives an independent fourth-trace contradiction at 24.
- [Consequences.lean](proof/Consequences.lean) verifies further examples and a return-probability counterexample at 15. The [downstream assessment](impact/README.md) distinguishes the product error from a separate error in the rate of convergence to uniformity.
- [Replay instructions](proof/README.md) cover all 13 Lean modules and exact integer checks. [Additional scripts](impact/README.md#reproduce-the-checks) compare spectra at all levels from 2 through 50 and count random walks by two methods.

The paper is the original four-page draft. The impact notes and final Lean module are supplements. AI tools assisted with mathematics, writing, code and review. Neither formal checking nor model review constitutes independent peer review.

[Earlier paired-row calculation](../radon/composite/farey-note.md) · [Repository overview](../../README.md)
