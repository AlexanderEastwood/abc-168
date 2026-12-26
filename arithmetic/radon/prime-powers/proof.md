# Proof of the sharp count and reconstruction rule

Use the [notation and grid](README.md) with $N=p^{r+s}$, $p$ an odd prime, $s\ge1$ and $r\ge0$. Define

$$
D_j=(p+1)p^{j-1},\qquad H_j=\frac{p-1}{2}p^{j-1}\quad(j\ge1),\qquad H_0=1.
$$

We prove that the exact real rank is

$$
R=D_{r+s}+\sum_{k=1}^s D_{r+k}(H_k-H_{k-1}).
$$

## 1. Reduce to a matrix of displacement kernels

Every primitive normal is a unit multiple $u$ of a unique direction $d$ in one of the two normalized charts. Multiplication by $u$ permutes the bins and turns the fixed lag $c p^r$ into $u^{-1}c p^r$. A lag and its negative give equal scores by reindexing. All unit residues modulo $p^s$ occur, represented up to sign by $b+pj$ as in the [decoder](README.md#how-to-reconstruct-the-missing-scores). Hence there are $D_{r+s}H_s$ normalized indices. [Normalization](Normalize.lean) · [Equality of score families](Original.lean)

For an effective lag $h$, expand the square to get

$$
E_{d,h}(I)=\sum_{z,w} I(z)I(w) K_{d,h}(z-w),\qquad
K_{d,h}(x)=2[d\cdot x=0]-[d\cdot x=h]-[d\cdot x=-h].
$$

Brackets denote indicators. The linear map from these even kernels to scores is injective even on binary images. A single lit pixel reads $K(0)$. Two lit pixels at displacement $x\ne0$ read $2K(0)+2K(x)$. The rank thus equals the row rank of $K$ and the rank of its real Gram matrix $G=KK^\top$. [Energy and binary probes](Images.lean)

## 2. Count intersections

For directions $d,d'$ let $e$ be the largest $k\in\{1,\dots,s\}$ for which they agree modulo $p^{r+k}$, or zero if there is no such $k$. A different chart implies a unit determinant. Within a chart the determinant up to sign is the difference of the two slopes. With $g$ its greatest common divisor with $N$, the two line equations for given offsets have $g$ solutions exactly when the offsets agree modulo $g$, and none otherwise. This follows by eliminating the coordinate with unit coefficient.

If $g$ divides $p^r$, all offset pairs are compatible. The weights $2,-1,-1$ sum to zero and the Gram entry vanishes. Otherwise $g=p^{r+e}$. Write $a\sim_e a'$ when the effective lags agree up to sign modulo $p^{r+e}$. The zero offsets match, and the two nonzero offsets match in pairs precisely under this condition. Thus

$$
G_{(d,a),(d',a')}=
\begin{cases}
0 & e=0,\\
p^{r+e}(4+2[a\sim_e a']) & e>0 .
\end{cases}
$$

All diagonal entries are $6N$. Every off-diagonal entry is strictly smaller. This proves distinctness even on binary inputs. [Fiber count](Fiber.lean) · [Gram entries](Gram.lean) · [Distinctness](General.lean)

## 3. Count modes by averaging

Let $U_k$ average directions agreeing modulo $p^{r+k}$ and $V_k$ average lags in the same level-$k$ class. Let $V_0$ average over all lags on one direction. At $k\ge1$ each class in either coordinate has size $w_k=p^{s-k}$. The averages are orthogonal projections, nested in each coordinate and commuting across coordinates. In particular $U_s=V_s=I$.

Write $c_k=p^{r+k}$. Then

$$
G=\sum_{k=1}^s U_k\left(\alpha_k V_0+\beta_k(V_k-V_{k-1})\right),
$$

where $\beta_k=2c_kw_k^2$, $\alpha_1=4c_1w_1 H_s+\beta_1$, and $\alpha_k=4(c_k-c_{k-1})w_k H_s$ for $k>1$. To check an entry, only levels $1$ through $e$ contribute. Each gives the difference between consecutive levels of the Gram formula, taking level zero to be zero. The terms telescope because $c_kw_k=N$. [Residue averages](Averages.lean) · [Layer expansion](Layers.lean)

All these coefficients are positive. On the lag-constant space the positive $k=s$ term alone acts by a positive multiple of the identity, so all $D_{r+s}$ dimensions contribute. On the orthogonal lag difference space for level $k$, only $\beta_k U_k$ acts. Its rank there is $D_{r+k}(H_k-H_{k-1})$. This proves the sum for $R$. The corresponding orthogonal projection is

$$
Q=V_0+\sum_{k=1}^s U_k(V_k-V_{k-1}).
$$

Thus a coefficient vector $a$ on **distinct, normalized scores** describes a vanishing combination exactly when $Qa=0$. Among coefficient vectors describing the same combination, $Qa$ uniquely minimizes the sum of squares. Both claims use one coordinate per distinct score, without repeated primitive queries. [Projector proof](Projectors.lean) · [Trace count](Counts.lean) · [Readouts](Readout.lean)

A decoder with $n$ fixed input coordinates puts all output functions in a linear space of dimension at most $n$, regardless of the encoder. Hence $n\ge R$. A basis suffices. [Real and binary minima](General.lean)

## 4. Count and restore the omitted entries

Every score vector is fixed by $Q$. Therefore at level $k$, the lag average minus its overall mean depends only on the level-$k$ direction class. Indeed $(V_k-V_0)Q$ contains precisely the terms from levels 1 through $k$, each unchanged by $U_k$. Multiplying by $w_k$, the difference of any two class sums is the same on every direction in the class. [Fixed scores](Fixed.lean) · [Recovery identity](Restore.lean)

For a nonzero lift $\ell$, choose $d=p^{k-1}\le\ell<p^k$. The earlier lift $t=\ell\bmod d$ has the same direction modulo $p^{r+k}$. Write $g_0$ for the reference lag class, $g$ for another class, and $a$ for its one omitted member. Suppressing the chart and base, the identity yields

$$
E_{\ell,a}=S_\ell(g_0)+S_t(g)-S_t(g_0)-
\sum_{a'\in g\setminus\{a\}} E_{\ell,a'} .
$$

All terms on the right are stored or already recovered. Induction on $\ell$ gives integer generation. The reference class is kept in full, and lift zero needs no recovery. At each $1\le k<s$, there are $D_{r+k+1}-D_{r+k}$ new lifts over all bases, each omitting $H_k-1$ entries.

$$
\begin{aligned}
M &=\sum_{k=1}^{s-1}(D_{r+k+1}-D_{r+k})(H_k-1)\\
&= D_{r+s}H_s-R\\
&= \tfrac12 p^r(q-1)((p-1)(q-1)-4).
\end{aligned}
$$

The second equality is summation by parts. The last follows by summing the geometric sequences in $p^{k-1}$ and $p^{2(k-1)}$, with $q=p^{s-1}$. The retained subset therefore has exactly $R$ entries. Since it spans a space of that dimension it is linearly independent. Each omitted entry gives a relation with coefficient one at that entry and zero at the other omitted entries after recursively expanding earlier sums. Together these generate all integer relations by elimination.

For $s=1$ the sum is empty. For $s>1$ the remaining zero case requires $(p-1)(q-1)=4$, which forces $p=q=3$. Dividing by $F=p^r(p^2-1)q^2/2$ gives the strict bound $M/F<1/(p+1)$ and the stated limit by comparing leading coefficients.

[Stored subset](Keep.lean) · [Integer generation](Recursive.lean) · [Exact size](KeepCount.lean) · [Closed forms](Closed.lean) · [Transport to original scores](Transport.lean) · [Independence](Main.lean)

The formalization covers the finite identities, rank, integer generation, exceptional cases and strict savings bound. The limit and the final elimination argument for generating all integer relations are mathematical consequences described here. The [comparison with earlier graph spectra](prior-art.md) is separate from the proof.
