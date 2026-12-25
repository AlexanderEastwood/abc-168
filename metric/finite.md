# An exact operator distance for a finite routing test

**Result.** In the fourteen-slot example, changing which address has four copies can force a distance of $2\sin(3\pi/49)$, about 0.382, in a single test. A test using 164 forward requests suffices. We first prove the lower bound using a longer word with a particularly simple rotation. We then shorten the test and prove equality as an attained minimum for one specified exchange of addresses.

Use the hypotheses and notation of the [approximate routing test](robust.md). Fix exact sectors and a prescribed permutation of the four addresses that moves the fourfold address. This includes any local relabeling of the eight directions within each address. Let the twofold address sent to the fourfold one have the single set bit $i$ among the first three, and write $j,k$ for the other two indices. The word
```math
 w=(A_i D_j A_i D_k)^{1122}=g^{561}
```
has length 4488 in individual requests. For every unitary $U$ implementing this sector permutation, every control word $h$ and every unit scalar $z$,
```math
 \|UR(w)U^*-zR(h)\|_{\rm op}\ \ge\ 2\sin(3\pi/49).
```
This is a lower bound with one finite source word. It needs no density or limiting sequence and extends to approximate sectors below. The matching upper bound for a transposition also uses finite words. The [exact arithmetic check](check_arctest.py) verifies the angle and rank bounds. [Results](arctest_results.txt).

## A closed source arc

Put $\Delta=2\pi/49$. The localized word acts by $A^{2244}$ on the two active slots and leaves all others unchanged. Since $561$ is coprime to 49, the unsigned record cycles of $g$ are unchanged in length. Take a summary sector fixed by this word, denoted $V_q$ of dimension $d$. Its designated record is fixed while the other record has 21 fixed points and three 49-cycles. Thus for the unsigned record part the eigenvalue one has relative multiplicity $1/7=512/3584$. Each other 49th root has relative multiplicity $1/56=64/3584$. The sign correction is constant on this sector.

Let $u,v$ be the principal angles of the two plane rotations of $\rho(A)^{2244}$. The real parts of $(5+12i)^{2244}$ and $(15+8i)^{2244}$ are positive, and their absolute imaginary-to-real ratios are below $18/1000$ and $94/1000$, respectively, by repeated squaring over the integers. Hence
```math
 |u|+|v|<112/1000<6/49<\Delta.
```
The two active spinors have the same rotation. Up to a common phase, the 16 eigenphases of their tensor product are the sums of two independently chosen phases $(\pm u\pm v)/2$. They all lie strictly between $-\Delta$ and $\Delta$, they are symmetric about zero, and at least four are zero. Thus each weak half, nonpositive and nonnegative, contains at least ten of the sixteen phases.

Around the common phase, the **closed** arc of angular radius $\Delta$ contains the entire contribution of record eigenvalue one. For the adjacent roots $e^{\pm i\Delta}$ it also contains the contributions with spin shift back towards the center, including zero. Its relative spectral dimension is at least
```math
 \frac{512+2(10/16)64}{3584}=\frac{592}{3584}.
```

## An open target arc and the distance

Write $L=UR(w)U^*$ and $M=zR(h)$. If the error is at least one the claimed result holds. Otherwise exact assignment of sectors forces the matching coarse permutation. A mismatch would send some unit vector to orthogonal sectors under $L$ and $M$, giving distance $\sqrt2$. The image sector $Q=V_{Fq}$ is fixed and the target at the fourfold address has one fixed direction and a seven-cycle. The three hidden records give the [target cycle bound](robust.md) with $r=8$. In the **open** arc around the same center of radius $4\Delta$ the relative spectral dimension of $M$ on $Q$ is at most
```math
 \frac1{512}+\frac{511}{512}\frac8{49}=\frac{591}{3584}.
```
Indeed all except at most $1/512$ of the tuples have period divisible by 49. This count permits every spin phase and any action of $h$ on the other slots.

Take a unit vector $x$ in the indicated source spectral subspace, transported to $Q$ by $U$, orthogonal to the indicated target spectral subspace. Let $\lambda$ be the central phase. Use angular distance on the real unit sphere of the complex Hilbert space, with inner product $\operatorname{Re}\langle\cdot,\cdot\rangle$. By the spectral theorem $Lx$ is at angular distance at most $\Delta$ from $\lambda x$ while $Mx$ is at least $4\Delta$ away. The triangle inequality for angular distance gives separation at least $3\Delta$. Converting to chordal distance proves the claim.

## Rounding an approximate sector assignment

The identical finite word gives the bound $2\sin(3\pi/49)\sqrt{1-\delta^2}$ for sector error $\delta<1$ whenever the coarse permutation matches. In the uniform obstruction the hypothesis $2\delta+\epsilon_{\rm all}<1$ ensures this matching for sufficiently close choices, by the [projection inequality](robust.md#why-matching-the-generators-is-enough-to-identify-the-addresses). Here is a general rounding principle that proves the extension.

Let $P_q$ and $Q_q=P_{Fq}$ be source and assigned sector projections of equal rank with $\|UP_qU^*-Q_q\|\le\delta$. Form
```math
 B=\sum_q Q_q U P_q,\qquad c=\sqrt{1-\delta^2}.
```
Each block maps into the assigned sector and has smallest singular value at least $c$, since $\|(I-Q_q)UP_q\|\le\delta$. Thus $B$ is invertible, with polar factor $V$ a unitary sending every source sector exactly to its assigned sector.

For any source and phased target operations $S,T$ with matching sector permutations one has
```math
 \|BS-TB\|\le \|US-TU\|.
```
Indeed, if $S$ sends sector $q$ to $p(q)$ and $T$ sends its assigned sector to the corresponding assigned sector, then
```math
 BS-TB=\sum_q Q_{p(q)}(US-TU)P_q.
```
This block extraction is contractive by orthogonality. The polar factors of $BS$ and $TB$ are $VS$ and $TV$, respectively. Both input operators have smallest singular value at least $c$, so
```math
 \|VS-TV\|\le c^{-1}\|BS-TB\|.
```

For completeness, given invertible matrices $A_1=W_1 H_1$ and $A_2=W_2 H_2$ in polar form, with $H_i\ge cI$, put $X=I-W_1^*W_2$ and $D=A_1-A_2$. Then
```math
 H_1 X+X H_2=W_1^*D-D^*W_2=:Y,\qquad
 X=\int_0^\infty e^{-tH_1}Ye^{-tH_2}\,dt.
```
The identity follows by integrating the negative derivative of $e^{-tH_1}X e^{-tH_2}$. Bounding the integrand by $2\|D\|e^{-2ct}$ proves the displayed inequality.

Apply this to $S=R(w)$ and $T=zR(h)$ and use the exact-sector lower bound for $V$. It follows that
```math
 \|UR(w)U^*-zR(h)\|\ge2\sin(3\pi/49)\sqrt{1-\delta^2}.
```
The same $V$ works for every matching pair simultaneously, without changing the target words or phases. This argument also applies to the estimates on individual requests.

### If the target word does not match the sector permutation

For a prescribed address permutation moving the fourfold type, the finite-word bound holds against **every** phased target word for $0\le\delta\le1/2$, even without assuming a good fit for the generators. Indeed if $S$ and $T$ have mismatched sector actions, choose a unit vector $x$ in a sector where the two assignments disagree. Then $USx$ and $TUx$ are each within angular distance $\arcsin\delta$ of unit vectors in two orthogonal sectors, by normalizing their corresponding projections. Hence
```math
 \|US-TU\|\ge 2\sin(\pi/4-\arcsin\delta)
 \ge 2\sin(\pi/12)>2\sin(3\pi/49).
```
The matching case was proved by rounding. This assumes $F$ is already of the indicated form. For general label permutations use the generator test in [the earlier argument](robust.md) to identify the address permutation first.

## A shorter test using the same arc counts

The same error bound holds for **164 forward requests**, or 132 if inverses cost one request. Write $a=A^{-1}$ and take the palindrome
```math
 p=\mathtt{ASAASaSASaSaSaSAASaSaSaSASaSAASA}.
```
The relations $DAD=A^{-1}$ and $DSD=S=S^{-1}$ give $DpD=p^{-1}$ by reversal. Thus
```math
 w'=(p_i D_j p_i D_k)^2
```
applies $p^4$ to just the two desired slots by the same exponent calculation as for $g$. The subscript applies every letter to the indicated control. Moving $D$ to the right shows that the forward word
```math
 \mathtt{ASAASDASDASDASASASDAASDASASASDASDASDAASA}
```
also represents $p$. This costs forty letters, giving the stated forward length.

The [integer check](check_arctest.py) gives $p$ on pairs modulo 49 as the upper shear by 44. Hence $p^4$ is the upper shear by 29, conjugate by the coordinate swap to a lower shear by 29. Since 29 is a unit modulo seven, this permutes the 168 records with the same cycle counts as before, now fixing the coarse direction $v=0$. Choose a sector with this designated direction. The sign is constant there.

For the root rotation $R=\rho(p)^4$ let $u,v$ be its signed principal rotation angles. The same check gives
```math
 f=\|R-I\|_F^2=8(\sin^2(u/2)+\sin^2(v/2))<14/1000.
```
By $\arcsin t\le t/\sqrt{1-t^2}$ for $0\le t<1$ and Cauchy–Schwarz,
```math
 (|u|+|v|)^2\le\frac{f}{1-f/8}<(6/49)^2 .
```
The lift is a scalar multiple of the spin lift of $R$, whose eigenphases are again $(\pm u\pm v)/2$ up to common phase. Indeed conjugate its two orthogonal rotation planes to coordinate planes by a proper rotation and use the [Clifford formula](spinlift.md). Thus the same closed and open arc argument, including approximate sector rounding, applies unchanged. No shortest length is claimed. [Check output](arctest_results.txt).

## A finite target attains the bound

For the shorter witness $w'$, fix exact sectors and the transposition $F$ exchanging the specified twofold and fourfold addresses without changing their direction labels. Then the lower bound is attained by an actual word,
```math
 h'=(p_i D_j p_i^{-1} D_k)^2,
 \qquad
 \min_{U,z,h}\|UR(w')U^*-zR(h)\|=2\sin(3\pi/49).
```
Here $U$ implements just the sector assignment, $z$ is a unit scalar, and the minimum is for this one source word. The exponent of $p$ in $h'$ at a slot is $b_i(1-(-1)^{b_j})(1-(-1)^{b_k})$. Thus the same $p^4$ acts on the fourfold type alone. By the [canonical rule](overlap.md#1-the-full-multiplication-defect-and-an-upper-bound) both words contribute the very same designated sign on corresponding sectors $q,Fq$, since they have the identical active group component. Other types contribute no direction-dependent sign. In detail, the single-slot signed action multiplied by its spin lift obeys the group relations exactly by [the sign calculation](spinlift.md#2-a-joint-action-with-no-sign-ambiguity). Two spellings of the same element can change the signed record factor only by a constant phase, since their spin implementations differ only by a scalar. An identity component therefore contributes at most a constant. Equivalently, use the fixed section in the canonical rule, where the record sign is evaluated on the net element. The sector labels constrain only the four designated record directions. Spin bases are free. Remove the equal signs on corresponding sectors during the comparison and absorb the ratio of the two overall spin phases in one common $z$, independent of the sector. The moving-sector argument below allows any such choice.

**Moving sectors.** Each moving orbit of labels has length seven. For the upper shear by 29 the moved directions have $v$ a unit, so $u/v$ modulo 49 advances by 29 and has exact period 49. When $v$ vanishes modulo seven the pair is unchanged modulo seven and $v/(u+29v)=v/u$ modulo 49. The lower shear uses the interchanged coordinates. Its record tuples are all in cycles of length 49, because the designated record moves with period 49 and every other record has period dividing 49. Take a spin eigenbasis separately on each side. Pair the resulting cycles arbitrarily over corresponding orbits, starting over $q$ and $Fq$. Each cycle now has a constant spin phase. Map the successive basis vectors of a paired cycle to one another, multiplying the vector of index $j$ by $\exp(2\pi i m j/49)$. Choose $m$ for that pair to bring the phases within $\pi/49$ of each other. This respects the sector assignments throughout and costs at most $2\sin(\pi/98)$.

**Fixed sectors.** Each designated record over the fixed direction is fixed pointwise by the shear. There is one hidden active record on the source and three on the target. With $n=2,4$ active slots the unsigned record tuples are fixed with fraction $8^{1-n}$ and all others have period 49. The multiplicities of the identity root and each other 49th root, per 3584 units, are therefore $(512,64)$ on the source and $(80,73)$ on the target. Indeed a 49-cycle supplies each root once. The fixed-sector dimension $21^4 168^{10}4^{14}$ is divisible by $3584\cdot256$.

Use units of $\Delta=2\pi/49$ and put $x=|u|/\Delta$, $y=|v|/\Delta$, ordered so $x\ge y$. For each root index $i$ and each independent list of $2n$ signs $\sigma_l$, take the entry
```math
 i+jx+ky\pmod {49},\qquad
 j=\frac12\sum_{l=1}^n\sigma_l,\quad
 k=\frac12\sum_{l=n+1}^{2n}\sigma_l.
```
Its weight is the preceding record multiplicity times $256/4^n$. Reduce to $[-24.5,24.5)$, sort each list, and pair by rank with repetitions. The [exact computation](check_arctest.py) verifies every paired difference has absolute value at most three. Exactly 3294 units of 917504 give equality. Mapping the corresponding orthonormal eigenbases into one another thus costs at most $2\sin(3\pi/49)$.

For reproducibility the comparison uses only rational inequalities. From $R=\rho(p)^4$, the sum and sum of squares of the two cosines are $(\operatorname{tr}R-1)/2$ and $(\operatorname{tr}(R^2)+3)/4$. Bracketing the two roots of this quadratic gives
```math
 6191<10000x<6192,\qquad 1736<10000y<1737.
```
The code bounds cosine by its alternating series through degrees ten and eight at the respective bounding arguments. For the bounds on $\pi$ it uses $\pi=16\arctan(1/5)-4\arctan(1/239)$, verified by the tangent addition formula, and alternating series. In units of $1/20000$ of a step, every affine expression above has midpoint $20000i+12383j+3473k$ with error at most $|j|+|k|$. Applying the same rule to differences certifies the branch cut, all sorting comparisons and the final displacement bound, including coincidences.


**The longer witness.** The same finite attainment proof also works for $w=g^{561}$. Take $p=A^{561}$ in both the source and target expressions above. The source expression with this substitution agrees with $g^{561}$ on every type by the exponent formula, hence as a joint operation by the canonical construction. The shear on the twofold and fourfold types is now the original lower shear $A^{2244}$. The [check](check_arctest.py) repeats the fixed-sector matching with cosines given by the real parts of the two rational unit powers. Here $7267<10000x<7268$ and $1392<10000y<1393$, and the midpoint coefficients are $14535$ and $2785$. All pairs are within three steps, with 4888 of the same 917504 units at equality.

This is a minimum for each test separately. A [simultaneous test](jointarc.md) proves a strict gap for ten specified powers. The exact optimum with one unitary for every source word remains open. These assertions concern the prescribed control model and do not imply a physical measurement law.
