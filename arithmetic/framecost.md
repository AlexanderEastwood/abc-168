# What can one extra triangle move recover?

[Exhaustive checks](check_framecost.py) · [Output](framecost_results.txt) · [Two-column construction](area.md)

Take an odd modulus $q>1$. Start with the identity frame and run the same word on both columns. The possible starting frames for the experiment are all $U=(u,v)$ with determinant $1$ or $-1$ modulo $q$ by the [branch argument](README.md). A single choice of determinant sign applies across all prime factors. The measured pulse is

```math
 F(U)=(S,z)=(uu^T+vv^T,\det U).
```

It already requires a relative column sign. If only separately unsigned records are available, the [reflection obstruction](area.md) applies.

**One extra query suffices.** Knowing $F(U)$ predicts every pulse after a common word by covariance. If we can additionally ask for the symmetric part of the pulse after moving the first column alone by A, these two readings determine the entire frame up to a simultaneous sign at each prime. Thus they predict every future pulse under independently chosen words, even if a moved frame becomes singular.

Work at one prime power. Suppose two frames agree on both answers. Write $D=uu^T-u'u'^T=v'v'^T-vv^T$. The second answer implies $ADA^T=D$. For $A=\left(\begin{smallmatrix}1&0\\2&1\end{smallmatrix}\right)$ this forces the first row and column of $D$ to vanish, by comparing the off-diagonal and then the lower diagonal entries. At least one of $u,v$ has a unit first coordinate since the frame is invertible. Its first-row products recover both entries up to simultaneous sign. Indeed a unit has at most two square roots, opposite each other, and division recovers the other entry. Thus $D=0$. The remaining primitive column is likewise determined up to sign. The unit area fixes the relative sign. These simultaneous signs are invisible under every later word and may be chosen independently by the Chinese remainder theorem.

**If the area was never recorded**, the two symmetric readings still recover both separately unsigned columns by the same argument through $D=0$. Within the specified starting set exactly two area choices remain. The signs of the determinant must agree across the primes, and negating one whole column exchanges the two choices. Thus no sequence of symmetric readings alone can recover this final bit.

With only the two symmetric answers, flipping one column leaves both answers unchanged. The proof above recovers the two columns up to their separate local signs. Since the determinant is a common sign across primes, exactly one extra bit then distinguishes the two signed-area possibilities.

## Exact number of labels

Let $p^n$ run over the exact prime-power factors of $q$, write $r$ for their number, and put $\chi_p=1$ for $p\equiv1\pmod 4$ and $-1$ otherwise. The total frame count and the number of frames per pulse are

```math
 N=2\prod_{p^n\parallel q}p^{3n-2}(p^2-1),\qquad
 H=\prod_{p^n\parallel q}p^{n-1}(p-\chi_p).
```

Indeed for fixed determinant at one prime power there are $p^{2n}-p^{2n-2}$ primitive first columns, each with $p^n$ second columns by solving one linear equation with a unit coefficient. Two frames have the same pulse precisely when they differ by right multiplication by a determinant-one orthogonal matrix. These matrices are parametrized by $a^2+b^2=1$, with rows $(a,b),(-b,a)$. Over the prime field each of the $p+1$ lines through $(1,0)$ has a second intersection with the circle except the two isotropic directions when $-1$ is a square. The tangent supplies $(1,0)$ itself. Each solution has $p$ lifts to the next digit by choosing one new digit freely and solving linearly for the other using a unit derivative. This proves the counts.

| Starting modulus | Signed frames | Common words only | One extra A trial or independent words |
|---|---:|---:|---:|
| 7 | 672 | 84 | 336 |
| 49 | 230,496 | 4,116 | 115,248 |
| General | $N$ | $N/H$ | $N/2^r$ |

These columns count minimum exact label alphabets on the specified starting set. Each distinguishable answer pattern needs a distinct label, and that pattern itself suffices. At a fixed prime, each extra digit multiplies the joint pulse count by $p^2$, the independent answer count by $p^3$.

## What the sharing cost can distinguish

Suppose three stations must share the very same label, with optional known local permutations. For a triangle of perimeter $P$ and $M$ labels, the [ATG shared-index definition](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L174-L186) assigns $(P/2)\log_2 M$. Thus the extra query increases the cost by $(P/2)\log_2(H/2^r)$, or $(P/2)\log_2 28$ at 49. Successive precisions refer to one compatible frame. Their joint label is already encoded by the deepest one. Multiplying all these label counts would charge for independent experiments.

**Every pulse has its opposite.** Choose $V$ with $VV^T=-I$ and $\det V=-1$ as in the [height-one example](area.md), combining local solutions across primes. Right multiplication by $V$ stays in the starting set and gives $F(UV)=-F(U)$ for every frame. This negation commutes with common branch evolution. The two pulses are distinct since the area is a unit and the modulus is odd. At every precision exactly half the pulses can be picked by any rule selecting one from each opposite pair. All such selections have the same diagonal label cost. In fact no selection is invariant under all common words because the pulse set is transitive. The sharing formula measures distinguishable information for a specified task and placement. It supplies no criterion for picking a future.
