# When does a random Farey walk approach uniformity?

At level 15, a walk starting from a single vertex has Euclidean error **0.004604** after five steps. The rate used in the thesis would bound it by **0.004115**. For tolerance $0.0045$, the first successful step is six. Correcting the direction of the tolerance inequality alone would still allow a premature stop.

This is a consequence of the extremal eigenvalue issue. The two-root product formula itself works at 15. The errors can occur separately or together.

| Level | Two-root formula gives the spectrum | Rate in the thesis | Correct rate |
|---|---|---|---|
| 15 | Yes | $1/3$ | $1/\sqrt5$ |
| 21 | Yes | $1/3$ | $1/\sqrt7$ |
| 24 | No | $1/2$ | $1/2$ |
| 45 | No | $1/3$ | $1/\sqrt5$ |

## Which result uses the rate?

Margaret Stanier’s [thesis, §6.1, printed pp. 106–108](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=108) defines a uniform-neighbor walk and uses Euclidean distance to stationarity. Equation (6.1.2) bounds this distance by the nontrivial eigenvalue modulus of the transition matrix raised to the step count. That inequality stands. [Theorem 6.1.1](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=110) invokes Lemma 4.7.1 for the rate. There are two separate problems.

1. The displayed test $\delta\le C^t$ points the wrong way for guaranteeing strict error below $\delta$. With the corrected constant, a sufficient test using (6.1.2) is $C^t<\delta$.
2. The constant $1/3$ for odd levels with smallest prime factor 3 is too small when 5 or 7 also divides the level. The correct constants at 15 and 21 are $1/\sqrt5$ and $1/\sqrt7$.

The tests below address the intended upper bound. We distinguish a sufficient step count from the exact Euclidean threshold time. These distances do not represent total variation or a confidence level.

## Correct bound and exact error

Put $N=|V_n|$, $P=A_n/n$ and $\pi=\mathbf1/N$. Start at vertex $x$. By [the extremal formula](ramanujan.md) the operator norm of $P$ on vectors of sum zero is

$$
C=\max_{p\mid n} r_p,\qquad
r_2=1/2,\quad r_3=1/3,\quad r_p=1/\sqrt p\quad(p\ge5).
$$

Since $P$ is symmetric and preserves $\pi$, applying it to $e_x-\pi$ yields

$$
\lVert P^te_x-\pi\rVert_2\le\sqrt{1-1/N}\,C^t,\qquad
\left|P^t(y,x)-1/N\right|\le(1-1/N)C^t .
$$

The coordinate bound follows by pairing with $e_y-\pi$. The norm bound supplies a sufficient stopping rule when its right side is below the tolerance. Even levels have the largest value of $C$, hence the slowest exponential rate in this comparison.

An exact alternative is available. Symmetry gives the first equality below. The determinant-one group acts transitively on primitive sign classes, so all diagonal entries coincide, giving the second. The final sum omits one copy of the trivial root.

$$
\lVert P^t e_x-\pi\rVert_2^2
=P^{2t}(x,x)-1/N
=\frac{\mathrm{tr}(P^{2t})-1}{N}
=\frac1N\sum_{\lambda\ne n}(\lambda/n)^{2t}.
$$

Thus the full corrected spectrum matters for exact errors even at levels where the extremal rate is unchanged. At level 24, for example, the two-step squared error uses the fourth trace. Substituting 534,528 for 506,880 raises that squared error by $27{,}648/(192\cdot24^4)=1/2304$.

## Two independent disproofs at 15

**Direct counting.** Exactly 6,018,996,435 of the $15^{10}$ walks from any fixed start return there in ten steps. Hence

$$
\lVert P^5e_x-\pi\rVert_2^2=P^{10}(x,x)-1/96
=\frac{26072603}{1230187500000}>\frac1{59049}=3^{-10}.
$$

This refutes both the five-step Euclidean bound and the ten-step coordinate bound. At six steps the squared error is $1135660091/276792187500000$, below $0.0045^2$. Monotonicity follows from the spectral sum. The simpler sufficient rule $C^t<0.0045$ with $C=1/\sqrt5$ first applies at seven steps. At level 21 the first Euclidean violation occurs at ten steps and the first coordinate violation at twenty. [Exact counts for every start and endpoint](mixing.txt)

**One-eigenvalue proof.** The ordinary product sector contains $3\sqrt5$. Keeping only that eigenvalue and the top eigenvalue in the sixteenth trace gives a mean excess return probability of at least

$$
\frac{1}{96}\left(\frac{3\sqrt5}{15}\right)^{16}
=\frac{1}{96\cdot5^8}>3^{-16}.
$$

[Lean, return_rate_fails](../proof/Consequences.lean) proves that some vertex exceeds this proposed $3^{-16}$ bound above stationarity. The Lean argument uses the trace average and needs neither transitivity nor the computed multiplicity. By the return identity above this implies an eight-step Euclidean violation. That last implication is a hand deduction. The sharper five- and ten-step counts above are independent integer computations.

## Continued fractions need a probability law

[Definition 6.2.1](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=111) works with the matrices $s(b)=\left(\begin{smallmatrix}b&-1\\1&0\end{smallmatrix}\right)$ modulo $n$. [Corollary 6.2.3](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=112) invokes the walk estimate without specifying how digits are sampled.

The distribution of a random convergent requires a law for the digits. A deterministic sequence need not even have uniform frequencies on the set it visits. For every $n\ge2$, repeating the digits $(1,0,-1,0)$ from infinity produces $(1,\infty,0,\infty)$ in each period. Indeed $s(a)s(0)$ is minus the translation by $a$, so the four-matrix product is the identity. The three visited vertices have frequencies $1/4,1/2,1/4$.

**A sufficient hypothesis.** Take independent uniform digits modulo $n$ and count one time step per digit. If the product so far is $g$, the current point is $g\infty$. The next point $g[b:1]$ runs once through all $n$ neighbors, because $g$ has determinant one and the neighbors of infinity are precisely $[b:1]$. Thus the projected process is the simple random walk. The bounds above apply over all $N$ vertices and imply convergence to the uniform law. The error at any specified vertex is bounded above by $(1-1/N)C^t$. It need not equal $C^t$.

This is a statement about the law of the convergent after $t$ independent uniform residues. Other digit laws require separate arguments.

The [integer check](mixing.py) multiplies the digit matrices independently of the graph and compares every endpoint count from infinity. It also checks the effect of starting the digit index at zero. At 15 the return error after 14 digits even exceeds $3^{-13}$.

Run from this directory with Python 3.9 or newer.

~~~sh
python3 -IB -S mixing.py | diff -u mixing.txt -
~~~
