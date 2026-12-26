# Which results change?

The product correction changes two identifiable rows in Margaret Stanier’s thesis and any calculation using those rows. A separate eigenvalue error affects the thesis’s random-walk and continued-fraction estimates. **The published list of Ramanujan Farey graphs survives.** We found no independent paper whose conclusion demonstrably requires the disputed formula in the [works reviewed](external.md). Citation coverage is incomplete.

[Product theorem and paper](../README.md) · [Exact computations](computations.md) · [Proof of the Ramanujan classification](ramanujan.md) · [Walks and continued fractions](walks.md) · [Literature audit](external.md)

## 1. Total and additional multiplicities

Use the published restrictions on coprime factors, with both factors greater than two. The following are different assertions.

| Source | What fails first | Why |
|---|---|---|
| [Journal Lemma 7.1](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=14) | Level 20 | It says “total multiplicity equal to half the number of its vertices.” The combined total is 84, exceeding 72. The product sector already contributes 12. |
| [Thesis Lemma 4.5.1](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=75) | Level 24 | The thesis gives a lower bound. At 192 vertices the two roots have combined multiplicity 48, below 96. Level 20 satisfies this weaker bound. |
| [Journal Theorem 1.4(ii)](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=6) and [thesis Theorem 4.1.2(ii)](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=62) | Level 24 | Replacing the signed contribution by the two roots gives an incorrect full spectrum. The level-20 product formula still works. |

The [thesis example at 20](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=76) itself counts 42 copies per sign, illustrating the overlap. The [journal example at 28](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=6) has the same phenomenon. The prime-power and twice-odd formulas do not require the disputed step. They pass [direct tests through 50](computations.md).

## 2. Two rows in Appendix A

We compared [Appendix A, printed p. 124](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=126) with exact characteristic polynomials obtained directly from determinant adjacency. In the range through 36 these are the two levels where the product prescription fails. The count changes below reproduce the spectra without using the table as an input.

| Level | Zero multiplicity in table | Correct zero multiplicity | Other changes |
|---|---:|---:|---|
| 24 | 36 | 60 | Each of $\pm\sqrt{24}$ drops from 48 to 24 copies. Each of $\pm\sqrt{48}$ gains 12. |
| 36 | 132 | 180 | $+6$ and $-6$ lose 36 copies each, leaving 102 and 96 respectively. Each of $\pm\sqrt{108}$ gains 12. |

[Complete polynomials and fourth traces](examples.txt) agree with the signed formula coefficient by coefficient. The comparison concentrates on consequences of the product rule. It does not certify every other entry.

## 3. Rates versus classification

[Journal Lemma 8.1](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=14) and [thesis Lemma 4.7.1](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=77) give an incorrect second-largest modulus exactly at odd multiples of 15 or 21. Already at 15, multiplying the trivial eigenvalue 3 by $\sqrt5$ gives $3\sqrt5>5$. The product rule works here. The error comes from choosing the smallest prime divisor before comparing the candidate ratios. [Nica, Theorems 1.12–1.13](https://arxiv.org/pdf/1505.05034v2#page=6) already supplies the odd-level result.

- [Journal Corollary 8.2](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=15) and [thesis Corollary 4.7.2](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=78) retain their classifications by the [independent proof](ramanujan.md).
- [Thesis Theorem 6.1.1](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=110) invokes Lemma 4.7.1. [Corollary 6.2.3](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=112) invokes that theorem. The rate used in both fails even for independent uniform continued-fraction digits. At 15 the actual Euclidean error first exceeds the purported bound at step five. [Corrected estimates and exact counterexamples](walks.md)
- The full spectrum also determines the exact squared error for random walks. Even at level 24, where the extremal rate remains correct, the corrected two-step squared error is larger by $1/2304$.

## 4. Hecke graphs

[Journal §9](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=16) and [thesis Theorem 4.6.1](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=77) give the multiset union of the Farey spectrum and its negative. Under the stated hypotheses of odd level for $M_4$ and level coprime to 3 for $M_6$, the [rescaled double-cover proof](ramanujan.md) justifies that rule. It requires the correct input spectrum. The fourth trace is twice the Farey fourth trace.

| Graph | Direct fourth trace | If the two-root input were used |
|---|---:|---:|
| $M_4(45)$ | 16,562,880 | 15,396,480 |
| $M_6(40)$ | 9,768,960 | 9,308,160 |

We computed these comparisons from the two alternative inputs. The article gives the general rule. The [small diameter checks](computations.md) concern a separate assertion independent of the spectral argument.

## Reproduce the checks

From this directory use Python 3.9 or newer. The scripts use only the standard library. Each successful comparison prints nothing.

~~~sh
set -e
for name in impact examples mixing; do
  python3 -IB -S "$name.py" | diff -u "$name.txt" -
done
~~~

[impact.py](impact.py) reconstructs spectra by integer elimination. [examples.py](examples.py) loads the [independent characteristic-polynomial routine](../proof/poly24.py) and checks the Hecke edge rule. [mixing.py](mixing.py) compares walk counts with modular matrix products. See the [Lean replay](../proof/README.md) for the product theorem, levels 15, 20, 21 and 36, and the separate 16-step return witness. The full classification, source comparisons and numerical tables are outside Lean.
