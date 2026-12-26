# The exact minimum for periodic Radon energies on any square grid

**At 24 × 24 and lag one, 168 of the 192 distinct readings suffice. No fixed linear decoder can recover the full set from 167 real features, even when every pixel is zero or one.** This removes 24 readings, or 12.5%, *after* accounting for duplicates. At side 15 with the same lag all 96 distinct readings are necessary.

[General Lean theorem](Main.lean) · [24 × 24 minimum](Example.lean) · [192 distinct functions](Distinct24.lean) · [Calculator](minimum.py) · [Rebuild log](verified.txt) · [Prior work](prior-work.md) · [Separate graph result](farey-note.md)

## What is being measured?

Wrap both axes of an $N\times N$ grid. For a normal $v=(a,b)$ with $\gcd(a,b,N)=1$, sum pixels with the same bin label $ax+by\bmod N$. Measure how much the bin sums change under a cyclic shift of $h$.

$$
P_v(t)=\sum_{v\cdot x=t} I(x),\qquad
E_v(I)=\sum_{t\in\mathbb Z/N}\big(P_v(t+h)-P_v(t)\big)^2.
$$

Request this score for **every primitive normal**, using the same lag. Distinct means different as functions of the image. Several scores may happen to agree on one picture.

By Bézout, the primitive condition above is equivalent to `IsCoprime` on the two coordinates in $\mathbb Z/N$, as used in [ChartDefs.lean](ChartDefs.lean).

The encoder may compute arbitrary real-valued features. Each requested score must be a linear combination of them with coefficients chosen independently of the image. The minimum is the same if the features have to be original scores, and the same on real and binary images. This concerns exact arithmetic and the number of features. It gives no general lower bound on bits, runtime, noise sensitivity or nonlinear decoding. The input domain is a periodic square. Unequal side lengths require a separate model.

| Side | Lag | Distinct | Minimum | Can omit |
|---:|---:|---:|---:|---:|
| 15 | 1 | 96 | 96 | 0 |
| 24 | 1 | 192 | 168 | 24 |
| 24 | 3 | 96 | 96 | 0 |
| 24 | 12 | 48 | 48 | 0 |
| 40 | 2 | 288 | 252 | 36 |
| 60 | 1 | 1,152 | 936 | 216 |
| 343 | 7 | 8,232 | 7,560 | 672 |
| 360 | 6 | 6,912 | 5,616 | 1,296 |

## Try the 24 × 24 decoder

The [decoder](decoder24.py) keeps a basis of 168 readings and produces [24 exact rules](decoder24.txt). Each omitted score uses seven retained scores with coefficients $+1$ or $-1$. For example, at lag one,

$$
E_{(6,23)}=E_{(6,1)}-E_{(6,5)}+E_{(6,7)}-E_{(6,11)}+E_{(6,13)}-E_{(6,17)}+E_{(6,19)}.
$$

Run `python3 -IB -S decoder24.py --relations`. Keep the lexicographically earlier of $v,-v$ and omit the 24 normals on the left of these rules. The script verifies each identity on all 576 displacement coefficients, then checks two images by direct bin summation. This is a separate exact computation for this grid. The Lean theorem establishes the minimum for arbitrary side length. It does not assert that every side has seven-term rules.

## Calculate the minimum

Run `python3 -IB -S minimum.py 24 1`. The two arguments are the side and lag. The [calculator](minimum.py) uses trial division and integer arithmetic. It never builds the image grid.

For $h=0\bmod N$ all readings vanish and the answer is zero. Otherwise take each exact prime power $p^a$ in $N$, including powers of two. Write $r$ for the exponent of $p$ in $\gcd(p^a,h)$. Define the direction count $D(p^k)=(p+1)p^{k-1}$ for $k\ge1$, with $D(1)=1$ and multiplicative extension to coprime products. Set

$$
Z_p=D(p^a),\quad C_p=D(p^{\min(a,r+1)}),\quad
U(k,j)=D(p^k)\varphi(p^j),\quad V(k,j)=U(k,j)[p^j\mid2].
$$

Here $\varphi(1)=1$ and brackets denote a truth value of zero or one. Compute two local quantities by the same rule.

$$
L(W)=C_p+\sum_{k=r+1}^{a}\big(W(k,k-r)-W(k,k-r-1)\big),
\qquad B_p=L(U),\quad T_p=L(V).
$$

An empty sum is zero. A locally zero lag gives $Z_p=C_p=B_p=T_p$. The minimum for a globally nonzero lag is

$$
\boxed{R=\prod_p Z_p-\prod_p C_p+\frac{\prod_p B_p+\prod_p T_p}{2}}.
$$

At zero lag there is one distinct function, identically zero. For $h\ne 0\bmod N$ the distinct count is $F=D(N)H(m)$, where $m=N/\gcd(N,h)$, $H(2)=1$ and $H(m)=\varphi(m)/2$ for $m>2$. The [distinct-count proof](prior-work.md) uses the free action of units. [Main.lean](Main.lean) proves the formula for $R$ with $U$ expressed as a ratio of class sizes. [Distinct24.lean](Distinct24.lean) checks the count $F$ at side 24 and lag one.

## Why separate signs give the wrong answer

At side 12, 5 is $+1$ modulo 4 and $-1$ modulo 3. Identifying each factor up to sign would merge $(1,0)$ and $(5,0)$. Light two pixels at $(0,0)$ and $(1,0)$ and leave the rest dark. At lag one the first normal gives energy **2** and the second gives **4**. The distinction survives even on a binary image.

For side $24=8\cdot3$ the local tuples $(Z_p,C_p,B_p,T_p)$ are $(12,3,33,-3)$ and $(4,4,8,0)$. Both factors can change sign together and preserve the global measurement. Pairing two sign-changing subspaces contributes $18\cdot4=72$ dimensions. The formula gives $48-12+(264+0)/2=168$. Independent sign reduction would predict 96.

The Lean structure `Profile` in [Combine.lean](Combine.lean) stores $(Z,B,C,e)$ where $e$ is the even rank. Its signed trace is $T=2e-B$. The product formula uses $(Z,C,B,T)$.

## How the proof works

1. **Test on one or two pixels.** Expanding the square gives the displacement kernel $2[v\cdot z=0]-[v\cdot z=h]-[v\cdot z=-h]$. Singletons and pairs recover its coefficients. Thus the span of the quadratic functions has the same dimension as the kernel row space. A basis selected from those rows achieves the lower bound. [Images.lean](Images.lean)
2. **Separate directions from lag information.** The incidence matrix has entries $[v\cdot z=h]$. Its unit average accounts for the $C$ term. A Ramanujan sum isolates each primitive direction in the energy column space at nonzero lag, giving the $Z$ term. The remaining dimension comes from the sign-invariant part of incidence. [Chart.lean](Chart.lean) · [Orbit.lean](Orbit.lean) · [Split.lean](Split.lean)
3. **Count locally.** The incidence Gram matrix counts intersections of two modular lines. An expansion in nested congruence classes gives its range projection. Tracing that projection and its product with sign reversal gives $B_p$ and $T_p$. The test $p^j\mid2$ handles the exceptional first binary digit. [LocalGram.lean](LocalGram.lean) · [LocalExpansion.lean](LocalExpansion.lean) · [LocalRank.lean](LocalRank.lean)
4. **Combine all prime powers.** Incidence and sign reversal factor under the Chinese remainder theorem. Trace multiplies, and simultaneous sign invariance gives the half-sum in the formula. Induction on $N$ yields `CR.exact_minimum` for every positive side and every natural lag. [Combine.lean](Combine.lean) · [Arithmetic.lean](Arithmetic.lean) · [Main.lean](Main.lean)

## Prior work and a separate counterexample

The parity decomposition has prior art in [Nica, §8](https://arxiv.org/pdf/1505.05034v2#page=18). For odd effective modulus the energy count has a short reduction to established graph spectra. The [literature review and second derivation](prior-work.md) explain this overlap, the character formula and search limitations. No priority claim is made.

For the determinant graph in [Stanier, Theorem 1.4(ii)](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=6), the factors 8 and 3 give a counterexample to the stated product spectrum. The proposed fourth moment is 506,880. The actual trace is 534,528. [Spectrum.lean](Spectrum.lean) proves inequality of the eigenvalue multisets. The graph has adjacency rank 132 by exact elimination. The image-energy minimum is 168. The energy proof is independent of this graph calculation. [Details and scope](farey-note.md)

## Reproduce

Use Lean 4.35.0, the Mathlib commit in [lakefile.toml](lakefile.toml) and Python 3.9 or later. From this directory run

```sh
lake update
lake exe cache get
sh verify.sh
```

With an existing matching Mathlib environment, run `MATHLIB_PROJECT=/absolute/path/to/project sh verify.sh`. The [script](verify.sh) compiles the Lean sources in an empty temporary directory with warnings treated as errors, audits theorem dependencies, prints source hashes and compares five Python runs to their committed outputs.

- [Direct tests](composite.txt) cover 923 nonzero lags on 41 sides, with exact integer elimination for 149 side and lag-gcd combinations. They include deliberately incorrect sign and conductor rules.
- [Arithmetic cross-check](minimum.txt) compares two formulas for 130,816 nonzero lags through side 512. These are formula comparisons, separate from direct elimination.
- [Graph ranks](farey.txt) and [fourth moments](fourth.txt) use independent scripts.

[Earlier side 343 result](../README.md) · [Constructive odd-prime-power decoder](../prime-powers/README.md)
