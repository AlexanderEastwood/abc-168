# What if a second model shares only scattered wave powers?

Suppose two choices of the physical parameters are compared by listing the possible positive powers of a nonuniform curl. There is a sharp alternative for the [middle-move sequence](ladder.md). Either the other list meets it only finitely often, **or the entire other list is obtained by taking every $e$-th entry** for some fixed integer $`e\ge1`$. Every spacing occurs. No assumption on how far apart the shared powers are is needed.

## 1. The finite-or-periodic alternative

Fix one boost and its perpendicular frequency line in the other model. If it permits no nonuniform modes there are no matches. Otherwise use [the dimensionless ratios](spectrum.md) $A,B>0$ for the other model. It admits $`q=j+1\ge2`$ if and only if $m^2=Aq^2-B$ for a positive integer $m$. The comparison list is $`q_n`$ from
```math
 (q_n,h_n)^\top=T_0^n(1,0)^\top,\qquad
 T_0=\begin{pmatrix}3&8\\1&3\end{pmatrix},\quad q_n^2-8h_n^2=1,\quad n\ge1.
```
If two distinct entries agree between the lists, subtraction already makes $A,B$ rational. For each shared entry there is an integral solution
```math
 Z^2=\frac{(q^2-1)(Aq^2-B)}8,\qquad Z=h_n m.
```
If $`A\ne B`$ the polynomial on the right has four simple roots. Therefore there are only finitely many integer solutions, by [Baker's bound](https://doi.org/10.1017/S0305004100044418) in the formulation of [Bilu et al., Lemma 3.3](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/E32E13FAFBCCE39C6E0BD3D3DD26EE7C/S0010437X02000234a.pdf/diophantine_equations_and_bernoulli_polynomials.pdf#page=6). This step uses an external finiteness theorem. It gives no small experimental cutoff here.

Suppose instead $A=B$ and there is a common entry. Then $`c=\sqrt{8A}=m/h_n`$ is positive rational. Write $c=a/b$ in lowest terms. For **any** allowed entry of the other model, $(2m/c)^2=(q^2-1)/2$. The reduced denominator on the right divides two. The denominator of a reduced rational square is a square, so $2m/c$ is integral. By [Pell descent](ladder.md#1-the-same-integer-matrix), $`q=q_n`$ and $`m=c h_n`$. Conversely this works at every $n$ with $`b\mid h_n`$.

The condition is periodic with just one residue class. In fact
```math
 T_0^n=\begin{pmatrix}q_n&8h_n\\h_n&q_n\end{pmatrix}.
```
Thus $`b\mid h_n`$ precisely when this power is scalar modulo $b$. The powers giving scalars form a subgroup of the integer exponents, containing a positive integer by finiteness and invertibility. Write it as $`e\mathbb Z`$, with $e=1$ for $b=1$. Conversely every rational $c>0$ gives infinitely many matches this way. Taking $`b=h_e`$ and $a=1$ realizes any prescribed spacing, since $`h_n`$ is strictly increasing for $`n\ge1`$. These ratios are realizable on an axis by the [parameter choices](early.md#3-the-exact-interval-and-its-limits).

This also explains the [neighboring-pair result](spectrum.md#3-infinitely-many-neighboring-pairs), which has an elementary proof. If there are infinitely many matches and even one matched pair with consecutive original indices, $e=1$.

## 2. Which triangle positions survive?

Decode the shared powers by the **original** labels $`(q_n,2h_n)`$ and any of the [eight minimum-index maps](words.md). Its cycle on the 168 records has length 21. Taking every $e$-th step therefore visits $`21/\gcd(21,e)`$ positions. For example,

| Denominator $b$ | Spacing $e$ | First shared power | Positions per encoding |
|---:|---:|---:|---:|
| 1 | 1 | 2 | 21 |
| 2 | 2 | 16 | 21 |
| 7 | 3 | 98 | 7 |
| 49 | 21 | $`q_{21}-1`$ | 1 |

The last two spacings follow from the [valuation formula](ladder.md#3-why-seven-and-forty-nine-occur-together-here). The table illustrates a limit of reconstructing records from powers. An infinite sequence can repeatedly visit a single position. The other model has physical frequency labels $`c h_n`$, so using the original labels is a choice of decoding. A particular solution can also leave any allowed mode unexcited. This theorem compares the complete sets allowed by the equations.

Run `python3 -I -B metric/check_sparse.py` for [exact checks](check_sparse.py) and [results](sparse_results.txt).
