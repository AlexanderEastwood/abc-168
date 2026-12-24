# What if the digits are separate labels?

[The joint limit](orders.md) lets every allowed digit change occur at zero real displacement. Can we change the rule so that different labels still distinguish events?

Write $V$ for real symmetric two by two matrices, $V_+$ for the positive semidefinite cone and

```math
 K=\prod_{p\text{ odd}}\operatorname{Sym}_2(\mathbb Z_p).
```

Consider events in $V\times K$ with the product topology. A displacement $(S,k)$ records a real movement and a change of labels. Assume the allowed displacements $C\subset V_+\times K$ contain zero, are closed under addition, are topologically closed and satisfy $C\cap(-C)=\{0\}$. These give a closed translation-invariant partial order projecting to the real future. We have assumed that future for this test.

## A jump is necessary

**Claim.** For each fixed odd modulus $N$ there is some $\epsilon_N>0$ such that any allowed displacement with $\operatorname{tr}(S)\lt\epsilon_N$ leaves the label unchanged modulo $N$. If every allowed displacement splits into finitely many allowed steps of arbitrarily small individual trace, then all allowed displacements preserve every label.

If $(0,k)$ is allowed, all its positive integer multiples are allowed. Along $m=j!$ we have $mk\to0$ since each finite modulus eventually divides $m$. Hence $(m-1)k\to-k$, so $(0,-k)$ is allowed by closedness. Antisymmetry forces $k=0$.

The real matrices with trace tending to zero tend to zero inside $V_+$, since each eigenvalue is between zero and the trace. If the claimed bound failed, take a sequence of such displacements with labels nonzero modulo $N$. Compactness gives a convergent subsequence of labels. Its limit is still nonzero modulo $N$ because this finite test is continuous. This contradicts the preceding paragraph. For the splitting assertion, sum steps small enough for the chosen modulus. Their total label change vanishes modulo $N$. Repeat for every odd modulus.

The argument needs no branch symmetry. Even changing the topology cannot make a continuous path change a continuously readable finite label. The image of an interval in a finite discrete set is constant. A compact metrizable abelian group alone, including a compact solenoid, cannot support a nontrivial closed translation-invariant partial order. Indeed some unbounded positive multiples of every element converge to zero, by taking differences within a convergent subsequence with increasing gaps. The first paragraph of the proof applies again.

## An explicit order that allows jumps

Choose a scale $\lambda>0$. For the $p$ component $k_p$, put

```math
 d(k)=\sup_{p\text{ odd}}p^{-1}\max_{i,j}|(k_p)_{ij}|_p,
 \qquad
 C_\lambda=\{(S,k):S\in V_+,\ \sqrt{\det S}\ge\lambda d(k)\}.
```

Here $|p|_p=1/p$. The function $d$ is an ultrametric norm inducing the product topology. Only finitely many primes matter above any positive threshold. Congruence by any integral matrix of determinant $\pm1$ preserves $d$, since both the matrix and its inverse have integral entries. Congruence preserves the real determinant as well. In particular the three branch moves and their inverses preserve $C_\lambda$.

Closedness and antisymmetry are immediate. For real positive semidefinite $S,T$ we have

```math
 \sqrt{\det(S+T)}\ge\sqrt{\det S}+\sqrt{\det T}.
```

For positive definite $S$, divide by $\sqrt{\det S}$ and denote the eigenvalues of $S^{-1/2}TS^{-1/2}$ by $a,b$. Squaring reduces the assertion to $a+b\ge2\sqrt{ab}$. Approximation gives the singular case. Together with $d(k+l)\le\max(d(k),d(l))$ this proves additivity of the allowed set.

A change detectable modulo $p^n$ costs at least $\lambda p^{-n}$ in $\sqrt{\det S}$, attained by $S=\lambda p^{-n}I$ and one entry $p^{n-1}$ at that prime only. Null displacements cannot change labels. Every allowed jump still fails the arbitrary splitting test above. Taking $\lambda=0$ restores the entire joint preorder and loses antisymmetry. Neither the positive price nor the prime weights follow from the original moves. This is an added order on possible transitions, with no continuous trajectory implementing a jump.

[Exact finite examples](check_labels.py) · [Expected output](labels_results.txt)
