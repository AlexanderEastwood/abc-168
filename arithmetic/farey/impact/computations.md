# Direct checks of Farey spectra at levels 2 through 50

Three different claims first fail at **15, 20 and 24**. The level-15 graph exposes an incorrect extremal eigenvalue. Level 20 distinguishes total from additional multiplicity. Level 24 disproves the proposed multiset itself. These comparisons use [Stanier’s journal version, Theorems 1.3 and 1.4](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=5).

## What the counts mean

For the mixed-level tests, take $2<l<m$, $\gcd(l,m)=1$, $n=lm$, and exclude factors congruent to $2$ modulo $4$ as in Theorem 1.4(ii). Write $H$ for half the vertex count. The middle three columns count both signs of $\sqrt n$ together. The product column counts occurrences already present among all products of the two local spectra. Subtracting that column from the full count gives the additional multiplicity.

| Level | $H$ | Product | Full | Additional | Proposed full spectrum agrees |
|---|---:|---:|---:|---:|---|
| 12 | 24 | 0 | 24 | 24 | Yes |
| 15 | 48 | 0 | 48 | 48 | Yes |
| 20 | 72 | 12 | 84 | 72 | Yes |
| 21 | 96 | 0 | 96 | 96 | Yes |
| 24 | 96 | 0 | 48 | 48 | No |
| 28 | 144 | 32 | 176 | 144 | Yes |
| 35 | 288 | 96 | 384 | 288 | Yes |
| 36 | 216 | 54 | 198 | 144 | No |
| 45 | 432 | 162 | 450 | 288 | No |

- [Lemma 7.1, p. 14](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=14) states an equality for the **total**. At 20, the products of $-2$ at level 4 with $\pm\sqrt 5$ at level 5 already contribute six of each sign. The total is 42 per sign, also shown by [Stanier’s thesis, Example 4.5.3, p. 74](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=76). The journal’s own example at 28 shows the same overlap.
- At 24 even a lower bound of $H$ fails. The fourth trace is 534,528 against 506,880 predicted. Zero has multiplicity 60, compared with 36 in [the thesis, Appendix A, p. 124](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=126).
- At 45 the full count exceeds $H$ but the additional count still falls short. The fourth trace is 8,281,440 against 7,698,240. Across all eligible splits through 50, the full multiset fails at 24, 36, 40, 45 and 48.

## Other checks

**Prime powers.** The prime spectra and prime-power recurrence agree in the tested range, with the recurrence applied for exponent at least two and level above four. All twice-odd products in Theorem 1.4(i) agree too. The two-step counts from the first vertex match the modular congruences in [§6, p. 11](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=11). At level two the two signs coincide and the congruences count once.

**Ramanujan threshold.** [Lemma 8.1, pp. 14–15](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=14) gives incorrect squared nontrivial moduli at exactly three tested levels. At 15 the value is 45 versus 25, at 21 it is 63 versus 49, and at 45 it is 405 versus 225. The strict squared thresholds $4(n-1)$ are 56, 80 and 176 respectively. Corollary 8.2 classifies all tested levels correctly. The first two discrepancies occur even with a correct product spectrum. The odd-level extremal formula and classification appear in [Nica, Theorems 1.12–1.13, pp. 5–6](https://arxiv.org/pdf/1505.05034v2#page=6). The finite checks also agree with the [general proof](ramanujan.md), including attainment at a negative root.

**Small Hecke levels.** The diameter-four statement in [Theorem 9.4, p. 17](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=17) needs small-level exceptions. All-pairs breadth-first search gives diameter three for $M_4(3)$, $M_6(2)$ and $M_6(4)$. Every other tested level from 2 to 12 satisfying the stated coprimality conditions has diameter four. The script uses the two vertex colors and the original cross-color determinant test $ad-jbc=\pm1$, with $j=2$ or $3$. This check is independent of spectral products.

## Exact method and replay

The [standalone Python script](impact.py) builds every adjacency directly from primitive pairs modulo simultaneous sign, testing each unordered pair. A determinant-one completion carries $(1,0)$ to any chosen vertex and preserves adjacency after sign normalization. Thus all diagonal entries of each power agree. A polynomial in $A^2$ killing one coordinate vector kills every one.

Integer elimination on $e,A^2e,A^4e,\ldots$ finds a monic polynomial $f$. The script verifies the zero residual and checks that $f$ has as many distinct integer roots in $[0,n^2]$ as its degree. For each root $s$, put $g_s(t)=f(t)/(t-s)$. The trace of $g_s(A^2)/g_s(s)$ counts the eigenspace for $s$. Multiplying by $A$ before tracing supplies the signed sum of the eigenvalues there. These two numbers determine the positive and negative multiplicities. Every division must be exact. Independent common-neighbor counts check the fourth traces.

Run the following command here with Python 3.9 or newer. A successful comparison prints nothing. The [saved output](impact.txt) encodes an eigenvalue by its signed square followed by its multiplicity. For example, the entry −45 with count three means three copies of $-3\sqrt 5$. No eigensolver or external packages are used. The finite sweep alone makes no claim beyond the tested levels.

```sh
python3 -IB -S impact.py | diff -u impact.txt -
```
