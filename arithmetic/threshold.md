# When does the first loop appear?

Use the [short primitive pulse rule](window.md), a centered box of radius $H$ and an odd prime power $P=p^n$. The height rule is an extra choice. At any given depth the box need not be preserved by A, B or C. The quarter turn below does preserve the box.

## Exact finite test

A nonempty loop from zero inside this box exists **if and only if** some admissible pulse $S$ has trace at most zero. A zero sum must contain such a pulse. Conversely, rotation by a quarter turn gives another pulse $S'=\operatorname{tr}(S)I-S$. Apply $S$, then $-\operatorname{tr}(S)$ unit pulses on each diagonal, arriving at $-S'$. During these corrections each entry remains between its two endpoint values, hence inside the box. Finish with $S'$. The unit pulses are available whenever a nonzero pulse is, since $H\ge1$ in that case.

At $P=49$ the first loop occurs at $H=6$ via the three entries $(-6,-5,4)$. At $P=343$ the first pulse outside the real positive semidefinite cone occurs at $H=17$ via $(-6,-17,9)$, while the first loop occurs at $H=19$ via $(-19,-18,1)$. Thus loss of the intended cone can precede loss of acyclicity. These minima follow by exhaustive enumeration in [the check](check_threshold.py).

## All precision levels

For every fixed prime $p\equiv3\pmod4$, write $H_n$ for the smallest integer height giving a loop whenever it exists. For all sufficiently large $n$ it exists and satisfies

```math
 \frac{1}{\sqrt2}\lt\frac{H_n}{\sqrt P}
 \le\frac{1}{\sqrt2}+O_p(P^{-1/8}).
```

The lower bound follows from $2H^2\lt P$ and oddness of $P$. For the upper bound write $n=4m+b$ with $1\le b\le4$, and put $R=p^{b/2}$, $h=\lfloor m/2\rfloor$, $\epsilon=p^{-h}$ and $t=1/\sqrt2$. Choose $d=t+C\epsilon$ with a sufficiently large fixed $C$ depending only on $p$. For large $m$ we have $t\le d\le 1$. Define

```math
 \beta=\sqrt{R^2-Rd},\qquad
 \alpha=\frac{\beta-Rt}{Rd},\qquad
 D(\alpha,\beta)=\begin{pmatrix}1+\alpha\beta&\alpha\\\beta&1\end{pmatrix}.
```

Set $T=\operatorname{diag}(1,-p^b)$. Direct multiplication gives

```math
 R^{-1}D(\alpha,\beta)T D(\alpha,\beta)^T
 =\begin{pmatrix}1/(2d)&t\\t&-d\end{pmatrix}.
```

Indeed the bottom row follows immediately and the determinant is $-1$. Approximate $\alpha,\beta$ by $r/p^h,s/p^{m-h}$ respectively with integer numerators prime to $p$. Each error is at most $\epsilon$, since the largest gap between consecutive permitted numerators is two. Let $D'$ denote the approximated matrix. Changes of the three normalized entries are bounded by $K_p\epsilon$, since the substitution is polynomial on bounded parameters and there are four possible $R$. The constant $K_p$ can be chosen uniformly on $t\le d\le1$ before $C$ is fixed. The original trace is at most $-C\epsilon$ because $1/(2d)\le t$. Choosing $C>2K_p$ makes the new trace strictly negative.

Now $G=p^mD'$ is integral of determinant $p^{2m}$. Its upper-left entry is $p^m+rs$, a unit modulo $p$, and its remaining entries vanish modulo $p$ for $m\ge2$. Hence $S=GTG^T$ has determinant $-P$ and upper-left entry a nonzero square modulo $p$. Any common divisor of its entries would have each of its prime factors dividing $P$, impossible. The upper-left entry has a square root $u$ modulo $P$ by successive lifting. If $v$ is the off-diagonal entry divided by $u$ modulo $P$, the vanishing determinant modulo $P$ gives $S=(u,v)^T(u,v)$ modulo $P$.

Finally $S/\sqrt P=R^{-1}D'T(D')^T$. All entries of $S$ are inside the centered interval for large $m$, and their absolute values are at most $\sqrt P(t+(C+K_p)\epsilon)$. The trace test gives a loop. Since $\epsilon=O_p(P^{-1/8})$, this proves the bound. The exponent is an upper error estimate only. Its optimality is open here.

The same proof works at $p\equiv1\pmod4$ as a construction of large loops, but opposite unit pulses already give $H_n=1$. The asymptotic threshold is specific to the one-sided sign case and the chosen maximum-entry norm.

[Expected check output](threshold_results.txt)
