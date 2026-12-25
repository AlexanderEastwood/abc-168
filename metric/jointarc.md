# Ten tests distinguish separate and shared implementations

[Exact arithmetic check](check_jointarc.py) · [Results](jointarc_results.txt) · [One-word optimum](finite.md) · [Model](robust.md)

**Result.** For a specified address exchange, each of ten tests admits an implementation with operator error below $0.65$. If the same change of basis has to work for all ten, some error must be at least $2\sin(\pi/7)$, about $0.868$. Target words and phases can always be chosen separately.

Use the odd selection on the fourteen-slot device. Require a **single unitary** $U$ to implement a prescribed exchange of addresses moving the fourfold type, with arbitrary local relabelings of the directions. Each source word may still choose its own target word and global phase, without any consistency requirement. Let $i$ be the unique bit among the first three at the twofold address sent to the fourfold one. Call the remaining indices $j,l$ and put $a=A^{-1}$. Use the palindrome
```math
 w=\mathtt{AAAASaaaaaSaSaaSAAASASAAASaaSaSaaaaaSAAAA},\qquad p=(w_iD_j w_i D_l)^2 .
```
Here $w_i$ uses control $i$ throughout. The [same spelling trick](finite.md) gives a version of $w$ using only forward requests,
```math
 \mathtt{AAAASDAAAAASASAASDAAASASAAASDAASASAAAAASDAAAA}.
```
Thus $p$ takes 184 forward requests, or 168 counting inverses as one. The longest test uses 2024 forward requests. Use the ten indices $K=\{1,2,3,4,5,6,8,9,10,11\}$, all coprime to 49.

For exact assignment of the sectors we have
```math
 \boxed{\displaystyle
 \max_{k\in K}\inf_{h\in\Lambda,\ |z|=1}
 \|UR(p^k)U^*-zR(h)\|_{\rm op}
 \ \ge\ 2\sin(\pi/7).}
```
This gives a lower bound of about 0.868 for uniform matching of all words. It exceeds the [attained distance](finite.md) of about 0.382 for a different test of one word. No optimality is claimed for the new bound.

A [workspace in a prescribed initial state](blank.md) changes this comparison. A [program supplied with the test](program.md) grants a different resource.

## Why a common unitary matters

For unitaries use the angular distance $d(L,M)=2\arcsin(\|L-M\|_{\rm op}/2)$. It is the largest spherical distance between $Lx$ and $Mx$ over unit vectors $x$, viewing the complex Hilbert space as a real space. In particular it satisfies the triangle inequality and is invariant under left and right unitary multiplication.

Suppose all ten tests have chosen phased targets $T_k$ with angular errors less than $2\pi/7$. Write $S=UR(p)U^*$. The targets permute sectors just as $S^k$ does, since disagreement would give orthogonal outputs on some sector. Set $T_0=I$ and $T_{-k}=T_k^*$. Whenever $k,k+1\in K$,
```math
 d(T_{k+1},T_k T_1)
 \le d(T_{k+1},S^{k+1})+d(S^k,T_k)+d(S,T_1)<6\pi/7 .
```
The same comparison holds between $T_8$ and $T_4^2$, which allows the missing index seven to be skipped. We claim that the permutation of the **projective lines modulo 49** at the fourfold type is the same for the two operators in this comparison. Their relative word acts trivially on coarse directions there. Every one of the eight directions occurs as the designated direction of that type in some sector, and every slot of a given type receives the same pair operation. Its matrix modulo seven is therefore scalar, since it fixes both coordinate lines and their sum. Rescaling modulo 49 by a unit gives a matrix $I+7B$, whose seventh power is the identity modulo 49. If this moves even one line, the orbit of that line has length seven. Every line occurs in some record. A record tuple with that line in a hidden slot now has period a multiple of seven. On a cycle of length $7m$ the relative unitary has a rotated set of all $7m$-th roots of unity in its spectrum. Indeed the record permutation is weighted only by signs and a common phase, and its spin part acts independently of the records. Such a spectrum has an eigenphase at angular distance at least $\pi-\pi/(7m)\ge6\pi/7$ from zero. This contradicts the strict angular bound.

Consequently the target line actions at that type are powers $P^k$ of one permutation $P$, also for negative indices. This argument does not assume that the target spin actions or the full target words are powers.

## Estimate the average on the target sector

Choose a source sector fixed by $p$, with the designated direction at the active twofold type equal to the unique fixed direction of the shear. Its assigned target sector $Q$ is fixed by all the $T_k$. Write $d_0=\dim Q$. On coarse directions $P$ fixes one direction and cycles the other seven. By the [seventh-power calculation](robust.md#small-spectral-arcs-on-the-target-sector), every projective line over a moved direction has period 49 under $P$. Take the self-adjoint average
```math
 B=\frac1{20}\sum_{k\in K}(T_k+T_k^*)\big|_Q.
```
For each of the 20 signed indices $k$ the trace of $T_k$ on $Q$ has modulus at most $d_0/512$. Indeed all three hidden directions must lie at the unique fixed point in order to contribute to the trace. Otherwise a hidden line moves since $49$ does not divide $k$. The same trace bound holds for $T_j^* T_k$ at distinct signed indices since $0<|j-k|<49$. Thus
```math
 \frac{|\operatorname{tr}B|}{d_0}\le\frac1{512},\qquad
 \frac{\|B\|_{\mathrm{HS}}^2}{d_0}\le\frac{1+19/512}{20}.
```
Let $E$ project onto any subspace of dimension $D=d_0/7$ inside $Q$. Subtracting $I/7$ from this projection and applying Hilbert–Schmidt Cauchy–Schwarz gives
```math
 \frac{\operatorname{tr}(E B)}D\le\frac1{512}+\frac{\|E-I/7\|_{\mathrm{HS}}\|B\|_{\mathrm{HS}}}D
 \le \frac1{512}+\sqrt{\frac{6(1+19/512)}{20}}<0.560.
```

## The source forces a larger average

Since $DwD=w^{-1}$ by reversal, the [localization formula](robust.md#a-short-localized-operation) shows that $p$ applies $w^4$ at the twofold type alone. On pairs $w$ is the lower shear by 39 modulo 49 and $w^4$ is the lower shear by 9. As 9 is a unit modulo seven, the 21 records with first coordinate zero modulo seven are fixed and the remaining 147 form three 49-cycles on the hidden slot. Indeed in the latter case the second coordinate divided by the first advances by 9 modulo 49. In the former, the pair is unchanged modulo seven and the reciprocal chart is unchanged modulo 49 since the square of the first coordinate vanishes there. The designated record is fixed. The unsigned record eigenspace of eigenvalue one thus has fraction $24/168=1/7$. Take an orthonormal basis there, tensor with a full spin eigenbasis and transport by $U$ to obtain the $x_a$ in $Q$. Use their span for $E$. The sign is constant on this sector by the [canonical sign rule](overlap.md#1-the-full-multiplication-defect-and-an-upper-bound). For any common phase factor $c$ of $S$ on these eigenvectors, replacing $S$ by $c^{-1}S$ and $T_k$ by $c^{-k}T_k$ preserves every angular error and line action. Apply the target average estimate after removing this common factor, including the record sign.

Let $u\ge v\ge0$ be the absolute principal angles of the two plane rotations of $R=\rho(w)^4$. The [integer calculation](check_jointarc.py) gives
```math
 f=\|R-I\|_F^2=8(\sin^2(u/2)+\sin^2(v/2))<511/10^6,\qquad
 u^2+v^2\le\frac{f}{2(1-f/8)}.
```
In particular $u+v\le\sqrt{2(u^2+v^2)}<24/1000$. The angle bound follows from $\arcsin(t)\le t/\sqrt{1-t^2}$ for $0\le t<1$. Up to the removed common phase the two active spinors give angles
```math
 s_a=\frac{\sigma_1+\sigma_2}2 u+\frac{\tau_1+\tau_2}2 v
```
with four independent uniform signs when counting the eigenvectors with multiplicity. Each half-sum of signs is zero with probability $1/2$ and takes each of the values $\pm1$ with probability $1/4$. Since $u\ge v$, conditioning on the first half-sum gives mean absolute value $v/2$ when it vanishes and $u$ otherwise. Averaging over the sixteen sign lists gives
```math
 \mathbb E|s_a|=\frac{2u+v}4\le\frac{\sqrt{5(u^2+v^2)}}4<0.00894,
 \qquad
 \mathbb E s_a^2=\frac{u^2+v^2}2<0.000128.
```

The estimates $\cos(2\pi/7)>31/50$ and $|e^{it}-1|\le|t|$ give
```math
 \operatorname{Re}\langle x_a,T_k x_a\rangle
 \ge \cos(2\pi/7)-|k s_a|.
```
The first estimate follows by the degree-six alternating Taylor bound for cosine at $9/10>2\pi/7$. Averaging over the basis and signed indices gives
```math
 \frac{\operatorname{tr}(E B)}D
 > 0.62-5.9\cdot0.009=0.5669.
```
This contradicts the target bound.

## Inexact sector assignments

Use sector error $\delta<1$ as in the [projection test](robust.md). If the chosen targets have matching sector permutations, [block extraction and polar rounding](finite.md#rounding-an-approximate-sector-assignment) give one exact-sector implementing unitary for all ten comparisons at a cost factor at most $1/\sqrt{1-\delta^2}$. Thus the bound becomes $2\sin(\pi/7)\sqrt{1-\delta^2}$. For $\delta\le\sin(3\pi/28)$ the same bound holds without requiring the matches in advance. A mismatched comparison already gives angular distance at least $\pi/2-2\arcsin\delta\ge2\pi/7$, by normalizing projections onto orthogonal sectors. For uniform matching under $2\delta+\epsilon_{\rm all}<1$, matching is automatic for sufficiently close choices by the earlier projection argument.

These are operator distances in the specified model. They do not impose a physical rule of measurement.

## Different implementations can do strictly better on the same tests

Now fix the transposition of the twofold and fourfold addresses without changing local direction names. Allow a different implementing unitary $U_k$ for each test. We show that **all ten** individual errors can be made less than $0.65$. The target word can be chosen as $q^k$, where
```math
 q=(w_iD_j w_i^{-1}D_l)^2.
```
This word applies $w^4$ just to the fourfold type. Indeed its slot exponent is $b_i(1-(-1)^{b_j})(1-(-1)^{b_l})$. On corresponding sectors the designated signs of $p^k$ and $q^k$ agree up to a global phase by the [single-type sign argument](finite.md#a-finite-target-attains-the-bound).

Each index in $K$ is coprime to 49, so the active record shear by $9k$ has the same periods as the original one. On moving orbits of sectors pair the length-49 record cycles, starting on corresponding sectors and mapping successive basis vectors to each other. This intertwines the unsigned record actions exactly there.

On a fixed sector the active hidden records number one and three respectively. The proportions of tuples fixed are $1/8$ and $1/512$ and all remaining cycles have length 49. In units of $1/3584$ of the sector's record dimension, the multiplicities of the identity root and of each other 49th root are therefore $(512,64)$ in the source and $(80,73)$ in the target. These units are integral since the record dimension is $21^4\,168^{10}$. Pair 80 at the identity root. Divide the extra 432 equally between the two semicircles. On each side match in order, starting the source list with 216 units at zero. Every target index $l=1,\ldots,24$ is paired to a source index $i$ with $l-3\le i\le l$. Indeed $216+64l\ge73l$, while for $l\ge4$ all indices at most $l-4$ are already used since $216+64(l-4)\le73(l-1)$. Mapping the corresponding orthonormal eigenbases costs at most $2\sin(3\pi/49)$ in operator norm.

Independently permute spin factors to send the two active source spinors to two of the four active target spinors. This is allowed since sectors are defined on records alone. On the two matched factors the same slot operation $w^{4k}$ occurs on both sides. Use the same spin lift there. Any overall phase discrepancy is absorbed by the single freely chosen $z$ for that test. The extra two target spinors have phases of absolute value at most $k(|u|+|v|)$ after removing a common phase. By the triangle inequality the error is at most
```math
 2\sin(3\pi/49)+11\cdot24/1000<0.65<2\sin(\pi/7).
```
Here $2\sin(3\pi/49)<6\pi/49<132/343$ and $2\sin(\pi/7)>2\sin(\pi/8)>0.65$. Together with the maximum over the same $K$ in the lower bound, this gives a strict gap between optimizing separately and using one unitary. We claim no exact optimum on either side for these ten tests.
