# Eight requests give a stable obstruction on the fourteen-slot device

Use the odd selection of [the fourteen-slot example](lifts.md). Its four selected types have multiplicities $2,2,2,4$. We use exactly the prescribed record and spinor representation $R$ on all slots. The Hilbert space decomposes into equal-dimensional spaces $V_q$ according to the coarse directions at the four designated slots, with orthogonal projections $P_q$.

Specifically the type bits are $(b_1,b_2,b_3,1)$ for all eight binary triples. Each even-parity type occurs once. The single-bit types 14, 24 and 34 occur twice each, and 1234 occurs four times. We keep one designated direction per odd type. A record consists of a nonzero pair modulo seven up to sign and a compatible projective line modulo 49, as in the [arithmetic construction](../arithmetic/README.md). Use the [canonical phase choice](overlap.md#1-the-full-multiplication-defect-and-an-upper-bound), in which all signs depend only on these designated directions.

Allow any unitary $U$, even one mixing slots, and any permutation $F$ of the summary labels, with projection error
```math
 \max_q\|UP_qU^*-P_{Fq}\|_{\rm op}\le\delta.
```
Write $\epsilon$ for the maximum, over the twelve requests $A,S,D$ on controls $1,2,3,4$, of
```math
 \inf_{h\in\Lambda,\ |z|=1}\|UR(g)U^*-zR(h)\|_{\rm op}.
```
This is one-sided matching. The new requests may be arbitrary words, even with no consistency assumed among the choices of matching words. Assume $2\delta+\epsilon<1$.

**Claim.** If the induced permutation of addresses moves the fourfold type then
```math
 8\epsilon\ \ge\ 2\sin(\pi/98)\sqrt{1-\delta^2}.
```
Thus with exact sectors some single request must incur operator norm error strictly above $1/125$. For the stronger hypothesis of matching every word with the same bound, the corresponding supremum $\epsilon_{\rm all}$ satisfies
```math
 \epsilon_{\rm all}\ \ge\ 2\sin(3\pi/49)\sqrt{1-\delta^2},
 \qquad 2\delta+\epsilon_{\rm all}<1.
```
All six address permutations fixing the fourfold type have exact implementations. These claims depend on the particular model and operator norm. They give no bound for exchanging summary constructions, adding ancillary systems or ignoring the record sectors.

## Why matching the generators is enough to identify the addresses

For each request choose a matching phased word with error $\eta$ arbitrarily close to the infimum, with $2\delta+\eta<1$. Conjugating a projection $P$ by two unitaries $L,M$ gives outputs at distance at most $\|L-M\|$, by centering at $P-I/2$. On comparing the two images of $UP_qU^*$ the triangle inequality gives
```math
 \|P_{F(gq)}-P_{h(Fq)}\|\le 2\delta+\eta<1.
```
The projections agree because distinct sectors are orthogonal. Hence $FHF^{-1}\subseteq H$ for the finite summary image $H$, with equality by cardinality. The [summary normalizer argument](jointticks.md) identifies the address permutation, together with possible independent relabelings of the directions. Exact matches on label indices compose. On operators the error for a chosen word is at most its length times the maximum chosen generator error, by telescoping.

## A short localized operation

If the fourfold address moves, some twofold address must map to it. Let $i$ be the sole bit among the first three set at that twofold type, with the other two indices $j,k$. Subscripts below denote controls. Use
```math
 g=(A_i D_j A_i D_k)^2.
```
At a slot with first three bits $b_i,b_j,b_k$, use $D^2=1$ and $DAD=A^{-1}$. The resulting group element is $A$ raised to
```math
 b_i (1+(-1)^{b_j})(1+(-1)^{b_k}).
```
The fourth bit is always one, so the three displayed bits identify a unique type. Thus the word applies $A^4$ only on the two slots of the desired type, acting trivially elsewhere. Since $A$ sends $(u,v)$ to $(u,2u+v)$, the coarse action fixes just $u=0$ and cycles the seven other directions. It fixes all 21 records over the fixed direction. Indeed when $7\mid u$, the pair is unchanged modulo seven and $u/(v+8u)=u/v$ modulo 49. The other 147 records form three cycles of length 49.

Choose a summary label $q$ with the designated direction at this type fixed by $g$. Then $Fq$ is fixed by the matching product $h$. Put $P'=UP_qU^*$, $Q=P_{Fq}$ and write $d$ for their common rank.

## Large eigenspace on the source sector

On $V_q$ the designated record is fixed and the second, hidden record has a permutation with 21 fixed points and three 49-cycles. The correction phase is constant on this sector since it depends only on the designated directions. Consequently the eigenvalue one of the unsigned record permutation has relative multiplicity $24/168=1/7$. Every other slot is untouched.

The two spin factors both carry the lift of $U_A^4$, where $U_A$ is the root rotation assigned to $A$. The spin eigenphases come in opposite pairs up to a common phase, by the two commuting plane rotations. In the tensor square a single eigenvalue therefore occurs at least four times among sixteen products. This gives an eigenspace of $UR(g)U^*$ in $P'$ of dimension at least $d/28$ for some unit eigenvalue $\lambda$.

## Small spectral arcs on the target sector

On the summary, $h$ acts only at the fourfold address by a permutation with one fixed direction and a seven-cycle. Its three hidden records there all undergo the same coarse permutation. Each record over a moved direction has period divisible by 49. To see this, the corresponding pair matrix modulo seven represents a projective element of order seven. Its eigenvalues coincide since their ratio has seventh power one in characteristic seven. It is nonscalar, so in a suitable basis and after rescaling by a unit it is $I+N$ with $N_{21}=1$ the only nonzero entry. Lift this basis and scaling modulo 49. Write the lifted matrix as $I+N+7B$. Its seventh power modulo 49 is
```math
 I+7N+7\sum_{r=0}^6(I+rN)B(I+(6-r)N)=I+7N.
```
The sum vanishes modulo seven by summing powers of $r$ through degree two. Thus on primitive lines over each moved direction the seventh power advances the slope by seven, giving period seven there. The original line has period 49. Rescaling does not affect these lines, and the line modulo 49 is part of every record.

At most $1/512$ of the record tuples in $Q$ have all three hidden directions fixed. The rest lie in permutation cycles of lengths divisible by 49. The spin action is independent of the record tuple. On a cycle of length $49m$, each spin eigenvalue thus supplies a rotated set of $49m$ equally spaced eigenvalues, even with record signs and a global phase. Indeed the weighted cycle has characteristic polynomial $x^{49m}$ minus the product of its phases. In any **open** arc of angular radius $r\pi/49$ around $\lambda$, at most $rm$ such eigenvalues occur, for integer $1\le r<49$. Counting the exceptional tuples at full weight gives a relative multiplicity bound
```math
 \frac{1}{512}+\frac{511}{512}\frac r{49}.
```
For $r=1$ this is $5/224<1/28$.

Choose a unit vector in the source eigenspace orthogonal to the target arc eigenspace inside $Q$, possible by the strict dimension inequality. Its projection onto $Q$ has norm at least $\sqrt{1-\delta^2}$. Since $Q$ reduces the matching phased unitary, the norm error on this vector is at least $2\sin(\pi/98)\sqrt{1-\delta^2}$ by the spectral theorem. Taking generator errors down to their infima proves the first claim.

## Uniform matching of all words

A [single finite test](finite.md) now gives the same lower bound. It also yields an attained minimum for the transposition in that test. The following independent argument uses powers approaching a limiting rotation.

Consider the powers $g^{1+49\ell}$ for positive integers $\ell$. Their record permutations are exactly that of $g$ because the record cycles have lengths one and 49. Each power still acts only on the same two slots. By the [two-angle calculation](densehopf.md#2-a-rational-assignment-with-dense-image), the two angles of $U_A$ have no nontrivial integer relation modulo $2\pi$. Multiplying both angles by 196 preserves this property. Thus along a subsequence the rotations $U_A^{4+196\ell}$ approach the identity. Their spin implementations approach scalars up to phase by compactness and the scalar commutant of the Clifford matrices. The scalar can depend on the power. The record correction is constant on each fixed sector, since all signs use the retained directions only, and those directions evolve deterministically.

On $P'$ take the image under $U$ of the unsigned record eigenspace of eigenvalue one tensored with the full spin space. This has dimension $d/7$. On this space the transformed operators converge to scalars up to the indicated phases in operator norm. The matching argument applies separately to every word. The matching words have the same action on the summary, since all these powers act there exactly as $g$ does. The target bound for $r=6$ is $445/3584<1/7$. Using this larger arc and subtracting the vanishing scalar approximation error proves the second claim.

The [arithmetic check](check_robust.py) verifies the short word, record periods, lift powers and rational comparisons. The spectral proof is a written argument.

[Reproduced comparisons](robust_results.txt). The bound concerns errors of operators in the specified model. It does not assign a physical duration, energy, or experimental accuracy to a request.
