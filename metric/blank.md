# A blank workspace needs seven dimensions for approximation and twelve for exact matching

[Arithmetic checks](check_blank.py) · [Output](blank_results.txt) · [Ten tests](jointarc.md) · [Sign convention](overlap.md)

A memory that stores **which test** is being run is one way around the shared-implementation bound. Even a blank workspace helps if only inputs with the workspace initialized are tested. In this second setting the minimum dimension for arbitrarily accurate implementation is exactly **seven**. Exact matching by a finite word needs **twelve** dimensions. At each threshold one encoding works for all ten tests, without knowing the test index. These numbers apply to this model and the specified exchange. They do not explain why the starting records use arithmetic modulo seven or 49.

## Three different experiments

Use the fourteen-slot device and the odd selection from [the ten-test calculation](jointarc.md). Let $H$ be the record and spin space and $V_s$ its sectors indexed by the four designated directions. Fix $F$ exchanging a twofold address with the fourfold address without changing direction names. For the words $p,q$ from that calculation, $p$ applies $w^4$ on the twofold type alone, $q$ applies it on the fourfold type alone. Test the exponents
```math
 K=\{1,2,3,4,5,6,8,9,10,11\}.
```
Use operator norm throughout. The following thresholds refer to a fixed encoding, with freedom to choose a target word and a global phase for each test. The dimension $r$ of the allowed workspace input subspace is one when the workspace starts in a prescribed blank state.

| Requirement for all ten tests | Minimum total workspace dimension | With one blank input |
|---|---:|---:|
| Errors as small as desired | $\lceil 32r/5\rceil$ | 7 |
| Zero error with finite target words | $\lceil512r/45\rceil$ | 12 |

**Full spectator.** Both sets of words act as identity on a finite auxiliary space. Test every input of the enlarged space, requiring the implementing unitary to send $V_s\otimes M$ onto $V_{Fs}\otimes M$. Even allowing it to mix records, spins and auxiliary states, the [common-unitary lower bound](jointarc.md) $2\sin(\pi/7)$ persists. The source eigenspace dimensions and the sector dimensions are multiplied by $\dim M$. The target trace bounds scale by the same factor and the target spectra are repeated. Thus all normalized bounds are unchanged.

**Blank workspace.** Take $M=\mathbb C^d$ initialized to the same pure state for every input. Use any isometry $J:H\to H\otimes M$ with $JV_s\subset V_{Fs}\otimes M$. The apparatus can store information during the test. The error is
```math
 e(J)=\max_{k\in K}\ \inf_{h,\,|z|=1}
 \|JR(p^k)-z(R(h)\otimes I_M)J\|.
```

**Programmable implementation.** The supplied memory state may depend on $k$. This changes the information available to the implementation. [A separate argument](program.md) quantifies this dependence.

For the blank experiment, $J$ extends to an ordinary unitary $W$ on $H\otimes M$ sending each enlarged sector onto its assigned sector. Extend orthonormal bases separately in the sectors so that $W(x\otimes|0\rangle)=Jx$. Decoding with $W^*$ after the target operation is then within the stated error of the intended source output with a blank workspace. This is a norm bound on the whole coherent output, including memory. There is no discarded register.

## Why six blank states are insufficient

Take the test $k=1$. In a sector fixed by $p$, the designated active record is fixed pointwise. The one hidden active record has 21 fixed points and three 49-cycles. The unsigned record eigenvalue one therefore occupies fraction $24/168=1/7$. The sign is constant on this sector. Tensor with the whole spin space. The [angle estimate](jointarc.md#the-source-forces-a-larger-average) places the spectrum on this subspace inside a closed arc of radius $24/1000$ about some unit scalar $\lambda$, since only two spinors are active.

Write $D=\dim V_s$. If the target fails to implement the corresponding coarse permutation there is already error at least $\sqrt2$ somewhere by orthogonality. On a unit input from a sector where the permutations disagree, the two outputs lie in orthogonal sectors. Otherwise $V_{Fs}\otimes M$ is invariant, and at the fourfold address the target has a fixed direction and a seven-cycle on coarse directions. For every target word with this coarse action each of its three hidden records over a moved direction has period divisible by 49, by the [line calculation](robust.md#small-spectral-arcs-on-the-target-sector). Thus in the **open** arc of radius $\pi/49$ about $\lambda$, the [target spectral bound](robust.md#small-spectral-arcs-on-the-target-sector) gives dimension at most
```math
 dD\left(\frac1{512}+\frac{511}{512\cdot49}\right)
 =dD\frac{80}{3584}.
```
The bound counts all exceptional tuples and at most $1/49$ of every other cycle, independently of spins and overall phase.

If $d\le6$, this is strictly less than $D/7$. Choose a unit vector $x$ from the indicated source subspace with $Jx$ orthogonal to the target arc subspace. The angular distance from $\lambda Jx$ to $JR(p)x$ is at most $24/1000$, and to the phased target output at least $\pi/49$, by taking real parts of inner products. The spherical triangle inequality gives
```math
 e(J)\ge 2\sin\!\left(\frac{\pi/49-24/1000}{2}\right)>0.04.
```
The lower bound is about 0.04011. Thus a sequence of errors tending to zero is impossible even with arbitrarily long target words.

## Seven states suffice for arbitrarily small error

First match the **records** of $p$ and $q$. On moving sector orbits, all tuples have period 49 since the designated record does, and every other record has period dividing 49. Pair the source cycles with target cycles starting over corresponding labels, using just one workspace coordinate. On fixed sectors use orthonormal eigenbases of the unsigned permutations. The proportions of fixed tuples are $1/8$ and $1/512$ respectively, with every other period 49. In units of the record sector dimension divided by 3584 the multiplicities are
```math
 \begin{array}{c|rr}
 &1&\text{each other 49th root}\\ \hline
 \text{source}&512&64\\
 \text{target before workspace}&80&73
 \end{array}
```
These units are integral because the record sector dimension is $21^4\,168^{10}$. Since $7\cdot80\ge512$ and $7\cdot73\ge64$, embed each source eigenspace isometrically into its counterpart. The designated signs agree on corresponding sectors by the [canonical rule](finite.md#a-finite-target-attains-the-bound), so this intertwines the signed actions up to one global phase. The spin action is independent of the record state. Extend by the identity on spin factors to obtain a fixed $J$.

Next put the **source spin operation** beside the target record operation. This combination belongs to the closure of phased target words. Here are the details.

1. The [localized rotations](lifts.md#4-reading-multiplicity-from-the-unitary-group) are dense in $\mathrm{SO}(5)$ separately on every type. Raise words supported on one type to $N=2(168!)$. Their permutations become identity, since they are products of slot permutations of order dividing $168!$. Squaring eliminates any remaining record signs, with global scalar phases absorbed separately.
2. Taking powers of order $N$ leaves the rotation image dense. Every proper rotation in five dimensions has a root by dividing the angles of its two invariant planes by $N$. Approximate this root before taking the power. The spin implementations converge up to an overall phase, since implementations of the same Clifford action differ only by a scalar. The allowed global phase absorbs the sign ambiguity of a spin lift.
3. Apply these spin corrections independently to cancel the fourfold spin operation of $q$ and install the twofold spin operation of $p$. All slots of a type get the same correction, exactly as required.

The resulting limiting target $T$ satisfies $(T\otimes I_M)J=JR(p)$ after choosing its global phase. If a phased target word is within $\eta$ of $T$, its power of order $k$ has error at most $k\eta$ against $T^k$ by telescoping. Thus $e(J)=0$ as an infimum. The same fixed $J$ works for every finite family of powers, with the target allowed to depend on the requested accuracy. This proves the dimension threshold for vanishing infimum. The last section excludes attainment by a finite word at dimension seven.

## How much of the workspace must start unused?

The proof gives a sharp tradeoff. Suppose guarantees are required for **every** input in $H\otimes L$, where $L\subset M$ is a specified subspace of dimension $r\ge1$, including superpositions and entangled inputs. Extend source words by $I_L$ and encode this entire subspace isometrically into $H\otimes M$ with the same sector assignment. Then
```math
 \inf_J e(J)=0\qquad\Longleftrightarrow\qquad
 80d\ge512r\qquad\Longleftrightarrow\qquad
 d\ge\left\lceil\frac{32r}{5}\right\rceil .
```
Indeed the lower argument now uses source arc dimension $rD/7$ and the same target bound. When the inequality fails, the same positive error floor holds. Conversely the source multiplicities in the embedding are multiplied by $r$, so the identity-root requirement is exactly $80d\ge512r$. This implies the other-root condition $73d\ge64r$ and the moving-cycle condition $d\ge r$. The spin corrections are unchanged. In particular $r=d$ cannot work, whereas $r=5$ and $d=32$ attain the exact ratio. The criterion uses worst-case error on the full input subspace. Testing a single mixed state with this support under an average error criterion would be a different problem.

The number seven thus comes from rounding a multiplicity ratio in this particular model. The 168-state records, eight directions and periods modulo 49 were already part of the assumptions.

## Twelve blank states give exact finite matching

Keep the actual target word $q$. On moving sectors we must now handle spin phases too. Use a spin eigenbasis on each side. Let $u,v$ denote the two plane angles of the common active rotation as in the ten-test proof. Up to a common phase each active spinor has four angles $(\pm u\pm v)/2$. For $n=2,4$ active slots, the fractions at the formal angle $ju+kv$ are
```math
 f_n(j,k)=4^{-n}\binom n{n/2+j}\binom n{n/2+k}.
```
The largest ratio $f_2/f_4$ on the source support is $16/9$, attained at zero. Coincident angles may keep their separate labels. On moving orbits match whole cycles with the same spin labels. On fixed sectors also match the root labels as above. The maximum multiplicity ratio on fixed sectors is at most
```math
 \frac{512}{80}\frac{16}9=\frac{512}{45}<12.
```
The workspace multiplies all target dimensions by twelve. On a moving sector orbit, the number of 49-cycles before adding spin and workspace is the same on both sides because the two label orbits contain equally many record tuples. Hence enough orthogonal places exist in every case. Moving cycles can be paired starting on the assigned sector with the same spin eigenphase, and the signs match sector by sector. One isometry therefore intertwines $p$ with the actual phased $q$, and their powers, exactly. The last section proves necessity even if the target word can be chosen freely.

This last construction uses the fixed source and target spin actions without independent spin corrections. Its workspace stores information coherently and can be decoded back to blank. Testing only a prepared input subspace is essential. Requiring the same bound on arbitrary workspace inputs restores the full-spectator obstruction.

## Twelve is necessary even when the target word is arbitrary

[Integer checks](check_exactspace.py) · [Output](exactspace_results.txt)

For exact finite matching, with an input workspace subspace of dimension $r$, the threshold is
```math
 45d\ge512r .
```
Sufficiency follows by multiplying the source dimensions in the preceding construction by $r$. For necessity take just $k=1$. Assume an actual target word intertwines exactly, up to a single phase. This is stronger than a vanishing infimum. As before its coarse action is forced, since a mismatch would send at least one sector into an orthogonal sector. We control the multiplicity of any one eigenvalue in a fixed target sector, uniformly over the target word and its phase.

### Two independent source angles

Here $w$ is the explicit palindrome in the [ten tests](jointarc.md), and $\rho$ is the rational root rotation assignment. Write the group of nonzero algebraic numbers modulo roots of unity additively, so multiplication becomes addition. It is a rational vector space since algebraic numbers admit all roots and the quotient is torsion-free. For a rational five-dimensional rotation with eigenvalues $1,\alpha^{\pm1},\beta^{\pm1}$, the span of $[\alpha],[\beta]$ is invariant under every field automorphism fixing the rationals. Its dimension is at most two.

For the source rotation $R=\rho(w)^4$, this span $V$ is two-dimensional and irreducible under the Galois action. To check this, put $x=\alpha+\alpha^{-1}$ and $y=\beta+\beta^{-1}$. The [integer calculation](check_exactspace.py) gives
```math
 x+y=\operatorname{tr}R-1=s/D,\qquad
 x^2+y^2=\operatorname{tr}(R^2)+3,\qquad xy=p/D^2 .
```
It checks $s/D$ is nonintegral and that the following three positive integers are nonsquares,
```math
 L=s^2-4p,\qquad T=(4D^2+p)^2-4D^2s^2,\qquad LT .
```
The roots of $z^2-(s/D)z+p/D^2$ are $x,y$. Thus they are conjugate over the rationals in $K_0=\mathbb Q(\sqrt L)$. Neither $\alpha$ nor $\beta$ can be torsion, since then both would be roots of unity by conjugacy and $x+y$ a rational algebraic integer. The product $(x^2-4)(y^2-4)=T/D^4$ is nonsquare even in $K_0$. Indeed a rational number which is a square in $K_0$ must be either a rational square or $L$ times one, by expanding $(a+b\sqrt L)^2$. The factors are conjugate, so neither is square there. Consequently adjoining their two square roots gives a biquadratic extension of $K_0$, with independent sign changes. In detail, if the second factor became a square after adjoining the first square root, expanding the square in the new quadratic basis would make either that second factor or the product a square in $K_0$. Equivalently there are field automorphisms inverting each of $\alpha,\beta$ while fixing the other. These give linear independence modulo torsion, since subtracting the image of a linear relation under one inversion isolates twice the corresponding summand. They also force an invariant subspace to be a sum of coordinate lines. An extension of the interchange of $x,y$ swaps those lines, proving irreducibility.

### An arbitrary target

In a sector fixed by the source, all sign corrections are constant. Record permutations contribute only roots of unity. Up to a common scalar the spin eigenphases of one slot are the four choices of half-sums with signs of the two plane angles. Thus in the vector space above their differences span that slot's plane-eigenvalue space. Ratios of source sector eigenvalues include $\alpha,\beta$ by varying one active spinor. An exact intertwining isometry forces these same ratios among target eigenvalues, irrespective of any overall phase. Hence the sum of the target slot spaces contains $V$.

All rotations are rational by the specified root assignment. Work in a common finite normal splitting field for the rotation spectra. Its finite Galois group acts on the sum of the target slot spaces, since the classes are generated by elements of this field and only linear combinations over the rationals are taken. The automorphisms used on $V$ above extend to this common splitting field. There is an equivariant projection to $V$, obtained by averaging the conjugates of any rational linear projection onto $V$. At least one target slot has nonzero image under this projection. By irreducibility that image is all of $V$. The slot space has dimension at most two, so it is two-dimensional and maps isomorphically.

The fourfold target rotation has slot-space dimension at least one. Otherwise the rotation has finite order. By [faithfulness](lifts.md#2-faithfulness-before-taking-the-closure) its group element then has finite order, so its integral pair matrix has finite order as well, since the scalar ambiguity is just sign. This matrix induces a seven-cycle on coarse directions and must therefore have order divisible by seven. A finite-order integral two-by-two matrix cannot do so. The matrix is diagonalizable over the complex numbers. If the eigenvalues are real, each equals $1$ or $-1$. Otherwise they are conjugate unit complex numbers with sum an integer strictly between $-2$ and $2$, giving orders $3,4,6$.

On the target spin space the proportion of eigenvalues in **any one class modulo roots of unity**, after removing a global phase, is at most $9/64$. There are two cases.

* If the fourfold slot space has dimension two, its two independent angular labels each contribute four independent signs. The most likely sum has probability $6/16$ per label, giving $(6/16)^2=9/64$. The remaining factors cannot raise the maximum.
* If the fourfold space has dimension one, it lies in the kernel of the equivariant projection to $V$. The slot mapping onto $V$ is a different slot whose four spin classes are distinct under that projection. Freeze all other factors except this one slot and the fourfold type. A prescribed class requires one of the four choices at that slot, of probability at most $1/4$. One nonzero angular label at the fourfold type contributes four independent signs with largest atom $6/16$, even after fixing its other label's signs. This gives at most $3/32$.

### Multiplicity forces the dimension

Write $D_0$ for the sector dimension before adjoining workspace. The source has an eigenvalue with multiplicity at least $rD_0/28$, from the fraction $1/7$ of records at the identity root and at least $1/4$ of spins with zero signed sums. In the target, for a given eigenvalue each record cycle admits contributions from only one spin class modulo roots of unity, and at most one dimension per contributing spin eigenvector in an orthonormal basis. Indeed a cycle of length $m$ supplies $m$ distinct roots of unity, up to the same constant sign on the fixed sector. At most $1/512$ of the tuples can lie outside cycles of length divisible by 49. The multiplicity is therefore at most
```math
 dD_0\left(\frac1{512}+\frac{511}{512\cdot49}\right)\frac9{64}.
```
Comparing with $rD_0/28$ proves the asserted threshold. This obstruction uses exact finite words. The independent rotation adjustments available in the closure need not obey this rational spectral constraint.
