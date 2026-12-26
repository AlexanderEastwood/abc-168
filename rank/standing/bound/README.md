# How close can the standing wave come to passing both tests?

**Changing the phase can cancel one cubic term. It cannot make both arbitrarily small at a fixed positive scale.** For this wave in chiral determinant gravity, we can now bound the smallest combined error across *all* positive scales. The [earlier calculation](../cubic_witness.md) showed only that the two terms never vanish together.

[Lean proof](WaveBound.lean) · [Axiom report](lean.txt) · [Independent calculation](offshell.py) · [Literature comparison](prior-work.md) · [Reproduction](#reproduce)

## The statement

Take the prescribed linearly polarized standing wave on the periodic flat slicing of de Sitter space. Use the [same gauge, positive branch, initial spatial constraints and evolution equations](../cubic_witness.md#setup-and-scope-of-the-reduction). Write $p=-k\eta_0>0$ for the dimensionless wavenumber on a slice. We rescale the spatial coordinates by the slice scale factor and multiply the linear seed by $k^3$ as in the earlier calculation.

The two tests are linear combinations of the third spatial harmonic of the metric reality equation at cubic order in the wave amplitude. They use its ordinary time Taylor coefficients through degree three. A real continuation would require **both** to be zero. In the notation below $s$ denotes the sine, called $r$ in the earlier note. We hold the offset $\delta$ fixed when differentiating.

```math
\begin{aligned}
s&=\sin(p+\delta),\qquad c=\cos(p+\delta),\\
f&=(2p^2+3s^2)c-5ps,\qquad g=\partial_p f=-pc+(1-2p^2-9s^2)s,\\
A&=-4p^6 f,\qquad B=-p\,\partial_p A=-6A+4p^7g,\\
m(p)&=\min_{\delta\in\mathbb R}\sqrt{A^2+B^2}.
\end{aligned}
```

**For every positive $p$ the minimum exists and satisfies**

```math
\boxed{\displaystyle
\frac{4}{\sqrt{50}}\frac{p^{10}}{1+p^2}
\ \le\ m(p)\ \le\
152\frac{p^{10}}{1+p^2}.}
```

The powers match on both sides. The minimum has order $p^{10}$ near zero and $p^8$ at large $p$. The constants are sufficient and may admit improvement. The minimizing phase may change with $p$. This describes a family of possible initial waves, so it gives no such upper estimate for every fixed phase near zero.

**Why this matters.** A candidate theory intended to recover the real Einstein wave in this limit needs to explain why this incompatibility disappears or why its description of reality changes. [Einstein gravity passes the same continuation test through cubic order](../einstein.md). The inequality measures two specific combinations, with the derivative weighted by $-p$. Undoing the seed rescaling divides both combinations by $k^9$. At fixed $\eta_0$ this changes the formal powers to $1$ near zero and $-1$ at large $p$, while preserving nonvanishing at every positive $p$. Their norm depends on this convention and on the size of the seed. It measures neither an observable strain nor the distance to an exact solution. It gives a classical consistency test. It does not derive gravity or address quantization.

## Proof in brief

**Lower bound.** Project the pair $f,g$ onto the unit vector with components $c,-s$. Call this projection $H$ and set $X=(1+p^2)H$. Completing squares on the unit circle gives

```math
\begin{aligned}
H&=cf-sg=2(p-sc)^2+8s^4,\\
X-p^4&=(pc-(1+p^2)s)^2+(1+p^2)(pc-s)^2+p^2s^2+6(1+p^2)s^4.
\end{aligned}
```

Thus $X^2\ge p^8$ and $X^2\ge p^6s^2$. For the second claim, use the first when $s^2\le p^2$ and use $X\ge s^4$ otherwise. Write $T=7p^2+43s^2$. We have

```math
\begin{aligned}
(pc+6s)A+sB&=-4p^7 H,\\
T-(pc+6s)^2-s^2&=7p^2s^2+6(pc-s)^2,\\
p^6T&\le 50X^2.
\end{aligned}
```

Cauchy–Schwarz gives $16p^{14}H^2\le T(A^2+B^2)$. The last estimate and strict positivity of $H$ give the lower bound after cancellation.

**Upper bound.** First take the derivative at fixed offset. Then evaluate both terms at $\delta=2\arctan(p/2)-p$. This choice gives $s=4p/(4+p^2)$ and $c=(4-p^2)/(4+p^2)$. Substituting gives

```math
(A,B)=\frac{4p^{10}}{(p^2+4)^3}
\left(2(p^4+14p^2+88),\;-(19p^4+224p^2+1744)\right).
```

After squaring and clearing denominators, the upper estimate follows from a polynomial in $p^2$ with positive coefficients. The phase is a witness and need not be a minimizer. The original seed factor $s-pc$ itself equals $p^3/(4+p^2)$ here. This is one reason the normalization matters. Continuity and periodicity in the offset ensure that a minimum is attained.

**What Lean proves.** [WaveBound.minimum](WaveBound.lean) proves attainment and both estimates in squared form. Lean also checks the fixed-offset derivative, the sum of squares and the explicit phase. The link from the field equations to these functions is a separate mathematical argument with computational checks.

## An attempt to break the argument

The [matrix derivation](../cubic_witness.md#how-the-identities-are-built) uses selected spatial equations at quadratic order. The [independent polynomial program](offshell.py) rebuilds the evolution for the third harmonic using 108 free correction entries in both sectors. It imports no project code. Both programs share the seed, gauge and evolution equations, so agreement cannot independently validate those inputs. Only the quadratic modes at $2k,4k$ and the cubic mode at $3k$ can enter this projection. It uses different elimination pivots from the [original program](../cubic_witness.py) and retains the spatial errors explicitly.

Let $R$ contain the four third-harmonic time coefficients and let $C$ collect the twelve spatial equations at those two quadratic modes. With $D$ the two metric rows of the earlier calculation, the program recovers the identity

```math
DR=\begin{pmatrix}A\\B\end{pmatrix}+WC.
```

The [transcript](offshell.txt) lists every coefficient of $W$. The program labels the two entries of $DR$ as `row0` and `row1`. The transcript prints the forcing before reducing by the circle equation. At $s^2+c^2=1$ with $C=0$ the two rows reproduce both inputs to the estimate.

**Dropping the spatial equations really does break the conclusion about $R$.** Take $p=1$ and $\delta=-1$. In both sectors set the electric corrections, labeled by amplitude and harmonic, to

```math
E_{2,2}=\mathrm{diag}(-8/5,0,-8/5),\qquad
E_{3,3}=\mathrm{diag}(-8/5,0,0).
```

Set the other relevant corrections to zero and supply negative modes by conjugacy. All four entries of $R$ vanish even though the forced pair is $(-8,44)$. In sector $h=\pm1$ the spatial errors are $G_{h,2}=-16h/5$ and $H_{h,2}=14/5$. The data violate the hypotheses. This counterexample to the relaxed claim explains why the spatial constraints must accompany the evolution test.

## Reproduce

Use Lean 4.35.0 with [mathlib v4.35.0](https://github.com/leanprover-community/mathlib4/commit/56a005855ea17e0b0958f73ec801ae140b0a1679) built as a Lake dependency. Use Python 3.12 with SymPy 1.14.0 and python-flint 0.9.0. From this directory, set `MATHLIB_PROJECT` to the absolute path of the project containing `.lake/packages/mathlib`.

```sh
export MATHLIB_PROJECT=/absolute/path/to/project
sh verify.sh
```

The script checks the Lean source in a fresh directory, compares the axiom report, runs the [endpoint controls](endpoints.py) and independent reconstruction, then compares all five [standing-wave checks](../check.py) with their saved results. Set `PYTHON` to select a Python executable. The broader field-equation reduction, gauge choice and physical interpretation remain outside Lean.

AI-assisted working note, 25 December 2026. The [search](prior-work.md) found precedents for the obstruction and proof techniques. Priority of this particular estimate remains open. The note has not been peer reviewed.
