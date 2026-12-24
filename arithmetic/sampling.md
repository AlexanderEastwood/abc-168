# Can one digit history have a nonzero real limit?

The [real window](window.md) uses a fresh lift at each precision. Here we impose one more condition. The lifts of the three displacement entries themselves must be compatible across sampled precisions. This applies to the chosen block coordinates, not to the underlying group elements.

Take an odd prime $p\equiv3\pmod4$. For strictly increasing depths $n_j$ use moduli $P_j=p^{n_j}$, scales $L_j=P_j^{1/3}$ and safe heights $H_j=\lfloor\sqrt{(P_j-1)/2}\rfloor$. Write $S_j$ for a symmetric integral matrix in the box at level $j$, with

```math
 S_{j+1}\equiv S_j\pmod{P_j}.
```

The congruence and reachability conditions need hold from some index onward. Earlier residue levels still exist by reduction, with no requirement that they pass the box test.

## All consecutive depths

If the lifts stay in the safe boxes at all sufficiently large depths then they are eventually constant. In fact $H_{j+1}+H_j=o(P_j)$ for consecutive depths. Each difference is a multiple of $P_j$ of absolute value less than $P_j$, hence zero. Thus any diverging real scale gives limit zero.

## Exactly which subsequences work?

Define

```math
 d_j=n_{j+1}-3n_j,\qquad
 r_j=P_j/L_{j+1}=p^{-d_j/3}.
```

**Criterion.** A real symmetric matrix $Y$ is the limit of $S_j/L_j$ for some compatible history of reachable displacements if and only if $Y$ is positive semidefinite and

```math
 \operatorname{dist}_\infty(Y,r_j\mathbb Z^3)\longrightarrow0.
```

Here the distance is the maximum entry distance on the three distinct entries. The existence statement allows any prescribed finite prefix of digits. It does not allow specifying an arbitrary infinite history in advance.

**Necessity.** Reachability implies positive semidefiniteness. Suppose $Y$ is nonzero. With $X_j=S_j/L_j$ the differences

```math
 Z_j=(S_{j+1}-S_j)/L_{j+1}=X_{j+1}-(L_j/L_{j+1})X_j
```

lie on the grid and are bounded. They stay away from zero since $L_j/L_{j+1}\le p^{-1/3}$ and $X_j\to Y$. Hence $r_j$ stays bounded. Now $L_j/L_{j+1}=r_j P_j^{-2/3}\to0$, so $Z_j\to Y$. For zero the condition is automatic.

**Sufficiency.** If $Y=0$, take any constant positive semidefinite integral lift of the prescribed finite prefix. Adding a sufficiently large positive multiple of its modulus to each diagonal gives one. For nonzero $Y$ the grid condition forces $r_j$ bounded. Choose positive semidefinite grid points $Z_j\to Y$ as follows. Whenever $Y$ is on the grid choose it exactly. Along all remaining indices $r_j$ must tend to zero, since it takes only finitely many values on each compact subinterval of the positive half-line. Round each entry to the grid and add $r_j I$. The rounding error has operator norm at most $r_j$, so the result is positive semidefinite.

Starting at a large enough depth with a fixed positive semidefinite lift of the finite prefix, set

```math
 S_{j+1}=S_j+L_{j+1}Z_j.
```

The increment is positive semidefinite and integral, with every entry divisible by $P_j$. The normalized recursion is $X_{j+1}=Z_j+(L_j/L_{j+1})X_j$. The coefficient tends to zero, so the sequence is bounded by comparison with a geometric sum and converges to $Y$. Since $H_j/L_j\to\infty$, the matrices eventually fit in the safe boxes. The integral reachability theorem then applies.

The [common calibration](bridge.md) strengthens the existence statement to an additive encoding for every dyadic matrix at once when the spacings tend to zero.

## What the criterion permits

* Every positive semidefinite target occurs precisely when $d_j\to+\infty$. Otherwise a subsequence of grid spacings either diverges or stays constant, excluding some targets.
* If $n_{j+1}=3n_j$, the targets are exactly the integral positive semidefinite matrices.
* If $d_j$ is unbounded below, only zero occurs. Two different finite values recurring infinitely often also force zero if their difference is not divisible by three. The ratio of the two grid spacings is then irrational.

The construction can pass only on atypical histories. For independent uniform digits the probability that the three centered entries lie in the safe box at depth $n$ is $((2H+1)/p^n)^3=O(p^{-3n/2})$. The sum over depths is finite. By a union bound on the tails, almost every digit history visits even the unrestricted safe boxes just finitely often. This is a statement about uniform displacement digits. The physical distribution, if one exists, is unspecified.

[Exact examples](check_sampling.py) · [Expected output](sampling_results.txt)
